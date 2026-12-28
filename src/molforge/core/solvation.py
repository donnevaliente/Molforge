"""Hydration free energy by alchemical decoupling (ADR-0044).

The cycle (§1): the solute's charges are switched off in water at full vdW, then its vdW interactions with the water
by a soft-core Lennard-Jones (``lj/cut/coul/long/soft``, n = 1, α_LJ = 0.5), and the same charge steps are run for
the lone molecule in the gas phase, because switching the charges off also removes the molecule's own electrostatics::

    ΔG_hyd = ΔG_charges,gas − ΔG_charges,water − ΔG_vdW,water

each ΔG being "off minus on". Its standard state is the same concentration in both phases (FreeSolv's).

* **Solute types.** Every solute atom gets its own LAMMPS atom type (``read_data … extra/atom/types``), so its charge
  can be scaled and ``compute fep`` can perturb it; only the solute–water pairs use the soft-core style, so the
  solute keeps its own Lennard-Jones (decoupling, not annihilation). All pair coefficients are written explicitly,
  Lorentz–Berthelot as GAFF2 mixes them.
* **Windows.** Water: 6 charge states then 12 more vdW states, 18 in all (the charge leg's last state, charges off at
  full vdW, is the vdW leg's first). Gas: the 6 charge states. Each window samples U(neighbour) − U(here) to the
  windows on either side (``compute fep``, k-space and the tail included) and dU/dλ by a 0.001 step for TI.
* **Estimator.** BAR between neighbours (pymbar, MIT) on decorrelated samples, its SE from pymbar; TI beside it;
  the BAR–TI difference and each pair's overlap are checked. Three replicas, each its own box and velocities.
* **Time step.** 1 fs, TIP3P rigid (SHAKE), the solute flexible: SHAKE cannot hold methane's four C–H bonds in one
  cluster, and a 2 fs step needs them held.
"""
from __future__ import annotations

import dataclasses
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

KB_KCAL = 0.0019872043              # kcal/mol/K
CHARGE_STEPS = (1.0, 0.8, 0.6, 0.4, 0.2, 0.0)
VDW_STEPS = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1, 0.05, 0.0)
SOFT = (1, 0.5)                     # n, α_LJ (ADR-0044 §1)
TI_STEP = 0.001
WATER_NUMBER_DENSITY = 0.03343      # molecules/Å³ at 298 K, 0.997 g/cm³
MIN_WATERS = 800                    # ADR-0044 §3
OVERLAP_MIN = 0.03                  # below this, a pair of neighbouring windows needs a window between them
MODULE_VERSION = 1


class SolvationError(ValueError):
    pass


def water_states() -> list[tuple[float, float]]:
    """(charge scale, vdW λ) of the water windows, coupled first."""
    return [(q, 1.0) for q in CHARGE_STEPS] + [(0.0, lam) for lam in VDW_STEPS[1:]]


def gas_states() -> list[tuple[float, float]]:
    return [(q, 1.0) for q in CHARGE_STEPS]


@dataclass
class Settings:
    T: float = 298.15
    P_atm: float = 1.0
    waters: int | None = None       # None: at least MIN_WATERS and 12 Å from the solute to the box edge
    margin_A: float = 12.0
    cutoff: float = 10.0
    # PPPM at MolForge's usual 1e-4: at 1e-5 each sample's three energy recomputations re-set PPPM up, and a step
    # took 23 ms on one core against 13 ms here (methane in 800 TIP3P, 2026-12-13)
    kspace_accuracy: float = 1e-4
    timestep: float = 1.0
    equilibrate_ps: float = 200.0
    production_ps: float = 1000.0
    every: int = 500                # steps between samples (0.5 ps; BAR decorrelates them anyway)
    gas_equilibrate_ps: float = 100.0
    gas_production_ps: float = 5000.0
    gas_box_A: float = 200.0
    gas_cutoff: float = 50.0

    def to_dict(self) -> dict:
        return dataclasses.asdict(self)


# --------------------------------------------------------------------------- the box
def solute_extent(mol) -> float:
    """The largest distance between two of the solute's atoms (Å)."""
    x = np.asarray(mol.atoms["position"], float)
    if len(x) < 2:
        return 0.0
    d = np.sqrt(((x[:, None, :] - x[None, :, :]) ** 2).sum(-1))
    return float(d.max())


def waters_for(mol, cfg: Settings) -> int:
    if cfg.waters:
        return int(cfg.waters)
    L = solute_extent(mol) + 2 * cfg.margin_A
    return max(MIN_WATERS, int(math.ceil(WATER_NUMBER_DENSITY * L ** 3)))


def _type_tables(s) -> dict:
    rows = list(s.types["atom"])
    return {"labels": [r.label for r in rows], "lj": [tuple(r.params[:2]) for r in rows],
            "mass": [float(r.mass) for r in rows]}


def _bonded_include(params_text: str) -> str:
    """The parameter file's bonded coefficients and its fix lines (TIP3P's SHAKE), without the pair coefficients:
    the windows write every pair themselves."""
    keep = [ln for ln in params_text.splitlines()
            if not ln.lstrip().startswith(("pair_coeff", "pair_modify", "pair_style"))]
    return "\n".join(keep) + "\n"


def describe(box, n_solute: int) -> dict:
    """What a window input needs about a written box: the solute's atoms (the first ``n_solute``), their types,
    charges and masses, every type's Lennard-Jones, and the water types."""
    t = _type_tables(box)
    types = np.asarray(box.atoms["type"], int)
    q = np.asarray(box.atoms["charge"], float)
    labels = t["labels"]
    out = {"n_types": len(labels), "labels": labels, "lj": t["lj"], "mass": t["mass"], "n_solute": n_solute,
           "solute_types": [int(v) + 1 for v in types[:n_solute]], "solute_charges": [float(v) for v in q[:n_solute]],
           "solute_masses": [t["mass"][int(v)] for v in types[:n_solute]]}
    if "OW" in labels:
        out["water_types"] = [labels.index("OW") + 1, labels.index("HW") + 1]
    return out


def _lb(a: tuple, b: tuple) -> tuple[float, float]:
    return math.sqrt(a[0] * b[0]), 0.5 * (a[1] + b[1])


def _pair_lines(d: dict, lam: float, soft: bool) -> list[str]:
    """Every pair's coefficients: the solute's own types (added after the box's) with the water types on the soft
    style at λ, the rest plain."""
    n0, ns = d["n_types"], d["n_solute"]
    lj = list(d["lj"]) + [d["lj"][t - 1] for t in d["solute_types"]]
    solute = set(range(n0 + 1, n0 + ns + 1))
    water = set(d.get("water_types", []))
    plain = "lj/cut/coul/long" if soft else ""
    lines = []
    for i in range(1, n0 + ns + 1):
        for j in range(i, n0 + ns + 1):
            e, s = _lb(lj[i - 1], lj[j - 1])
            if soft and ((i in solute and j in water) or (j in solute and i in water)):
                lines.append(f"pair_coeff {i} {j} lj/cut/coul/long/soft {e:.8g} {s:.8g} {lam:g}")
            else:
                lines.append(f"pair_coeff {i} {j} {plain + ' ' if plain else ''}{e:.8g} {s:.8g}")
    return lines


def _ranges(types: list[int]) -> list[str]:
    """Contiguous type ranges as LAMMPS writes them (``3*5``)."""
    ts, out = sorted(set(types)), []
    start = prev = ts[0]
    for t in ts[1:] + [None]:
        if t is not None and t == prev + 1:
            prev = t
            continue
        out.append(f"{start}*{prev}" if prev > start else f"{start}")
        if t is not None:
            start = prev = t
    return out


def _perturbation(d: dict, q: float, lam: float, q2: float, lam2: float, tag: str, water: bool) -> tuple[list, str]:
    """Variables and the ``compute fep`` attributes that take state (q, λ) to (q2, λ2)."""
    n0, ns = d["n_types"], d["n_solute"]
    var, attrs = [], []
    if water and lam2 != lam:
        var.append(f"variable dl_{tag} equal {lam2 - lam:.10g}")
        # compute fep perturbs the pairs I <= J only, so the lower range (the water's types, written before the
        # solute's own) goes first; the other order perturbs nothing and reports ΔU = 0 (found 2026-12-13)
        for wi in _ranges(d["water_types"]):
            for si in _ranges(list(range(n0 + 1, n0 + ns + 1))):
                attrs.append(f"pair lj/cut/coul/long/soft lambda {wi} {si} v_dl_{tag}")
    if q2 != q:
        for i, qi in enumerate(d["solute_charges"]):
            if qi == 0.0:
                continue
            var.append(f"variable dq{i + 1}_{tag} equal {qi * (q2 - q):.10g}")
            attrs.append(f"atom charge {n0 + i + 1} v_dq{i + 1}_{tag}")
    return var, " ".join(attrs)


def _ti_target(x: float) -> float:
    return x - TI_STEP if x > 0 else x + TI_STEP


def window_input(d: dict, k: int, cfg: Settings, seed: int, styles: list[str], water: bool = True) -> str:
    """Window ``k`` of the water leg (``water``) or the gas leg: equilibration then production at its state, every
    ``cfg.every`` steps the energy change to each neighbour and the TI derivative written to samples.txt."""
    states = water_states() if water else gas_states()
    q, lam = states[k]
    n0, ns = d["n_types"], d["n_solute"]
    T = cfg.T
    head = [f"# MolForge (ADR-0044): hydration free energy, {'water' if water else 'gas-phase'} leg, window {k} of "
            f"{len(states) - 1} (charge scale {q:g}, vdW lambda {lam:g})",
            "boundary p p p"]
    for ln in styles:
        key = ln.split()[0]
        if key in ("pair_style", "pair_modify", "kspace_style", "kspace_modify"):
            continue
        head.append(ln)
    n, a = SOFT
    if water:
        head += [f"pair_style hybrid lj/cut/coul/long {cfg.cutoff:g} lj/cut/coul/long/soft {n} {a} 10.0 {cfg.cutoff:g}",
                 "pair_modify tail yes"]
    else:
        head += [f"pair_style lj/cut/coul/cut {cfg.gas_cutoff:g}"]
    head += [f"read_data system.data extra/atom/types {ns}", "include bonded.params"]
    for i in range(ns):
        head.append(f"mass {n0 + i + 1} {d['solute_masses'][i]:.6g}")
        head.append(f"set atom {i + 1} type {n0 + i + 1}")
    head += _pair_lines(d, lam, water)
    if water:
        head.append(f"kspace_style pppm {cfg.kspace_accuracy:g}")
    for i, qi in enumerate(d["solute_charges"]):
        head.append(f"set atom {i + 1} charge {qi * q + 0.0:.10g}")
    eq = int(round(cfg.equilibrate_ps * 1000 / cfg.timestep)) if water else \
        int(round(cfg.gas_equilibrate_ps * 1000 / cfg.timestep))
    prod_ps = cfg.production_ps if water else cfg.gas_production_ps
    prod = int(round(prod_ps * 1000 / cfg.timestep)) // cfg.every * cfg.every
    body = ["neighbor 2.0 bin", "neigh_modify every 1 delay 0 check yes",
            "thermo 1000", "thermo_style custom step temp press vol density pe", "thermo_modify flush yes"]
    if water:
        body += ["minimize 1.0e-4 1.0e-6 1000 10000", "reset_timestep 0",
                 f"velocity all create {T:g} {seed} dist gaussian mom yes rot yes",
                 f"fix md all nvt temp {T:g} {T:g} 100.0", "timestep 0.5", "run 4000", "unfix md",
                 f"fix md all npt temp {T:g} {T:g} 100.0 iso {cfg.P_atm:g} {cfg.P_atm:g} 1000.0",
                 f"timestep {cfg.timestep:g}", f"run {eq}", "reset_timestep 0"]
    else:
        body += [f"velocity all create {T:g} {seed} dist gaussian mom yes rot yes",
                 "fix md all nve", f"fix th all langevin {T:g} {T:g} 100.0 {seed + 1}",
                 f"timestep {cfg.timestep:g}", f"run {eq}", "reset_timestep 0"]
    cols = ["$(step)", "$(vol:%.6f)"]
    tail = "yes" if water else "no"
    for side, other in (("b", k - 1), ("f", k + 1)):
        if not 0 <= other < len(states):
            cols.append("nan")
            continue
        q2, l2 = states[other]
        var, attrs = _perturbation(d, q, lam, q2, l2, side, water)
        body += var + [f"compute fep_{side} all fep {T:g} {attrs} tail {tail}"]
        cols.append(f"$(c_fep_{side}[1]:%.10g)")
    # TI: dU/dq where the charges move (q-leg windows, λ = 1), dU/dλ where the vdW moves (q = 0, water only)
    for tag, active in (("tq", lam == 1.0), ("tl", water and q == 0.0)):
        if not active:
            cols.append("nan")
            continue
        q2, l2 = (_ti_target(q), lam) if tag == "tq" else (q, _ti_target(lam))
        if tag == "tq" and all(qi == 0.0 for qi in d["solute_charges"]):
            cols.append("nan")
            continue
        var, attrs = _perturbation(d, q, lam, q2, l2, tag, water)
        body += var + [f"compute fep_{tag} all fep {T:g} {attrs} tail {tail}"]
        cols.append(f"$(c_fep_{tag}[1]:%.10g)")
    body += [f'fix out all print {cfg.every} "{" ".join(cols)}" file samples.txt screen no '
             'title "# step V(A3) dU_back dU_fwd dU_dq_step dU_dl_step (kcal/mol)"',
             f"run {prod}", "write_data final.data"]
    return "\n".join(head + body) + "\n"


# --------------------------------------------------------------------------- building the runs
def prepare(folder: Path, spec: str, name: str, cfg: Settings | None = None, replicas: int = 3,
            charge_method: str = "resp", seed: int = 2026, log=None, qm_results: Path | None = None,
            only_replicas: list[int] | None = None) -> dict:
    """Type and charge the solute (GAFF2 + ``charge_method``), then for each replica its own TIP3P box (Packmol,
    its own seed) and the 18 water windows; and the gas leg's 6 windows (run here). Returns the plan."""
    from . import workflow as wf
    from .build.packmol import PackError
    from .ff.lammps_params import style_block, write_params
    from .ff.water import tip3p
    from .io.lammps_data import write_data
    from .model.system import Cell
    cfg = cfg or Settings()
    say = log or (lambda m: None)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    mol = wf.molecule_from_spec(spec, name, log=log)
    res = wf.parametrize(mol, charge_method, log=log, workdir=folder / "charges")
    errs = [i.message for i in res.issues if i.severity == "error"]
    if errs or "gaff_type" not in mol.atoms:
        raise SolvationError(f"{name}: GAFF2 typing failed: " + "; ".join(errs)[:400])
    net = mol.net_charge()
    if abs(net) > 1e-3:
        raise SolvationError(f"{name}: net charge {net:+.3f} e; charged solutes need finite-size corrections that "
                             "MolForge does not make (ADR-0044, not covered)")
    n_sol = mol.n_atoms
    n_w = waters_for(mol, cfg)
    plan = {"kind": "solvation", "module_version": MODULE_VERSION, "name": name, "spec": spec,
            "charges": mol.meta.get("charges", {}).get("method", charge_method), "water_model": "TIP3P",
            "n_solute": n_sol, "waters": n_w, "solute_mass": float(sum(_type_tables(mol)["mass"][int(t)]
                                                                       for t in mol.atoms["type"])), "extent_A": solute_extent(mol), "settings": cfg.to_dict(),
            "replicas": {}, "water_windows": len(water_states()), "gas_windows": len(gas_states())}
    # the gas leg: the molecule alone in a large periodic box, cut-off Coulomb over the whole molecule
    g = mol.copy()
    x = np.asarray(g.atoms["position"], float)
    g.atoms["position"] = x - x.mean(0) + cfg.gas_box_A / 2
    g.cell = Cell.orthorhombic(cfg.gas_box_A, cfg.gas_box_A, cfg.gas_box_A)
    gdir = folder / "gas"
    gdir.mkdir(exist_ok=True)
    write_data(g, gdir / "system.data", "full")
    gp = write_params(g, gdir / "system.params")
    gd = describe(g, n_sol)
    for k in range(len(gas_states())):
        w = gdir / f"g{k:02d}"
        w.mkdir(exist_ok=True)
        (w / "system.data").write_bytes((gdir / "system.data").read_bytes())
        (w / "bonded.params").write_text(_bonded_include(Path(gp).read_text(encoding="utf-8")), encoding="utf-8",
                                         newline="\n")
        (w / "in.fep").write_text(window_input(gd, k, cfg, seed + 17 * k + 1, style_block(g), water=False),
                                  encoding="ascii", newline="\n")
        (w / "meta.json").write_text(json.dumps({"kind": "solvation_window", "leg": "gas", "window": k,
                                                 "state": gas_states()[k], "name": name, "T": cfg.T}, indent=1),
                                     encoding="utf-8")
    water = tip3p("water")
    for r in range(1, replicas + 1):
        if only_replicas and r not in only_replicas:
            continue
        rdir = folder / "water" / f"box_r{r}"
        rdir.mkdir(parents=True, exist_ok=True)
        try:
            pr = wf.pack_mixture([(mol, 1), (water, n_w)], 0.9, log=log, workdir=rdir / "pack", seed=seed + 101 * r)
        except PackError as e:
            raise SolvationError(f"{name}: Packmol could not place the solute in {n_w} waters: {e}") from e
        box = pr.system
        el = np.asarray(box.atoms["element"])
        if not np.array_equal(el[:n_sol], np.asarray(mol.atoms["element"])):
            raise SolvationError("the packed box does not start with the solute's atoms")
        write_data(box, rdir / "system.data", "full")
        bp = write_params(box, rdir / "system.params")
        d = describe(box, n_sol)
        bonded = _bonded_include(Path(bp).read_text(encoding="utf-8"))
        st = style_block(box)
        (rdir / "bonded.params").write_text(bonded, encoding="utf-8", newline="\n")
        (rdir / "window.json").write_text(json.dumps({"describe": d, "styles": st}, indent=1), encoding="utf-8")
        for k in range(len(water_states())):
            w = folder / "water" / f"w{k:02d}_r{r}"          # unique names: a bundle keeps the folder's name
            w.mkdir(exist_ok=True)
            (w / "system.data").write_bytes((rdir / "system.data").read_bytes())
            (w / "bonded.params").write_text(bonded, encoding="utf-8", newline="\n")
            (w / "in.fep").write_text(window_input(d, k, cfg, seed + 1000 * r + 7 * k + 3, st, water=True),
                                      encoding="ascii", newline="\n")
            (w / "meta.json").write_text(json.dumps({"kind": "solvation_window", "leg": "water", "window": k,
                                                     "replica": r, "state": water_states()[k], "name": name,
                                                     "T": cfg.T, "waters": n_w, "n_solute": n_sol}, indent=1),
                                         encoding="utf-8")
        plan["replicas"][r] = {"box_A": pr.box_length, "atoms": box.n_atoms, "pack_seed": seed + 101 * r}
        say(f"{name} replica {r}: {n_sol} solute atoms + {n_w} TIP3P ({box.n_atoms} atoms), "
            f"{len(water_states())} windows in {folder / 'water'}")
    (folder / "solvation.json").write_text(json.dumps(plan, indent=1, default=float), encoding="utf-8")
    return plan


def windows_of(folder: Path, leg: str, replica: int | None = None) -> list[Path]:
    """A leg's window folders in order: the gas leg's here, a replica's water windows here or, once a bundle came
    back, in ``results/<bundle>/runs/`` (the copy with an ``.exit`` file wins)."""
    folder = Path(folder)
    if leg == "gas":
        return sorted((folder / "gas").glob("g??"))
    out = []
    for w in sorted((folder / "water").glob(f"w??_r{replica}")):
        back = sorted(folder.glob(f"results/*/runs/{w.name}")) + sorted(folder.glob(f"results/*/*/runs/{w.name}"))
        done = [b for b in back if (b / ".exit").exists()]
        out.append(w if (w / ".exit").exists() or not done else done[-1])
    return out


def perturbs_lambda(text: str) -> bool:
    """Whether an input's ``compute fep`` changes a pair style's λ (the soft-core windows)."""
    return bool(re.search(r"^compute\s+\S+\s+\S+\s+fep\b.*\bpair\s+\S+\s+lambda\b", text, re.M))


def run_window(w: Path, accel: str = "cpu", threads: int = 1) -> float:
    """Run one prepared window here; writes .exit (0 on success). Returns the wall time in seconds.

    A window whose ``compute fep`` changes λ refuses the GPU: this LAMMPS build's ``lj/cut/coul/long/soft/gpu``
    stopped without a message at its first step (2026-12-13, λ = 0.05 and 0), and on 2026-12-28 it gave wrong λ
    perturbations (window 10 of the ethanol pilot: dU 0.033 against the CPU's 0.407 kcal/mol). Windows that
    perturb charges only run there: their dU matched the CPU's to 4e-6 kcal/mol (same check)."""
    import time

    from .engine import lammps
    w = Path(w)
    if accel == "gpu" and perturbs_lambda((w / "in.fep").read_text(encoding="ascii")):
        accel = "omp"
    t0 = time.time()
    res = lammps.run(w, "in.fep", accel=accel, threads=threads, gpu_neigh=False)
    ok = res.returncode == 0 and not res.errors
    (w / ".exit").write_text(f"{0 if ok else (res.returncode or 1)}\n")
    if not ok:
        tail = (w / "log.lammps").read_text(encoding="utf-8", errors="replace").splitlines()[-12:] \
            if (w / "log.lammps").exists() else []
        raise SolvationError(f"LAMMPS failed in {w}: {'; '.join(res.errors) or 'see log.lammps'}\n" + "\n".join(tail))
    return time.time() - t0


def run_parallel(windows: list[Path], parallel: int, log=None) -> dict[str, float]:
    """Run windows here side by side, each on one core (the way a bundle runs them). Returns seconds per window;
    a failed window is reported and the others go on."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    say = log or (lambda m: None)
    out = {}
    with ThreadPoolExecutor(max_workers=max(1, parallel)) as ex:
        futs = {ex.submit(run_window, w, "cpu", 1): w for w in windows}
        for f in as_completed(futs):
            w = futs[f]
            try:
                out[w.name] = f.result()
                say(f"window {w.name}: {out[w.name] / 60:.1f} min, {ms_per_step(w):.2f} ms/step")
            except SolvationError as e:
                say(f"window {w.name} FAILED: {str(e).splitlines()[0]}")
    return out


def steps_per_window(cfg: Settings) -> int:
    """MD steps of one water window: the 0.5 fs warm-up, equilibration and production (the minimisation aside)."""
    return 4000 + int(round((cfg.equilibrate_ps + cfg.production_ps) * 1000 / cfg.timestep))


def time_window(folder: Path, replica: int = 1, accel: str = "cpu", threads: int = 1) -> float:
    """Milliseconds per step of the last (fully decoupled, soft-core) water window here, on ``threads`` core(s):
    2 ps of production after 0.5 ps, ``compute fep`` included. For a bundle's one-core runs, time with one core."""
    folder = Path(folder)
    plan = json.loads((folder / "solvation.json").read_text(encoding="utf-8"))
    box = folder / "water" / f"box_r{replica}"
    info = json.loads((box / "window.json").read_text(encoding="utf-8"))
    cfg = dataclasses.replace(Settings(**plan["settings"]), equilibrate_ps=0.5, production_ps=2.0)
    w = folder / "timing"
    w.mkdir(exist_ok=True)
    (w / "system.data").write_bytes((box / "system.data").read_bytes())
    (w / "bonded.params").write_bytes((box / "bonded.params").read_bytes())
    k = len(water_states()) - 1
    (w / "in.fep").write_text(window_input(info["describe"], k, cfg, 5, info["styles"], water=True),
                              encoding="ascii", newline="\n")
    for f in (".exit", "samples.txt", "log.lammps"):
        (w / f).unlink(missing_ok=True)
    run_window(w, accel=accel, threads=threads)
    ms = ms_per_step(w)
    if ms is None:
        raise SolvationError(f"no LAMMPS loop time in {w / 'log.lammps'}")
    return ms


def ms_per_step(w: Path) -> float | None:
    """Milliseconds per step of a finished window's production run (the last ``Loop time`` in its log)."""
    p = Path(w) / "log.lammps"
    if not p.exists():
        return None
    loops = re.findall(r"Loop time of ([0-9.]+) on \d+ procs for (\d+) steps",
                       p.read_text(encoding="utf-8", errors="replace"))
    if not loops:
        return None
    sec, steps = loops[-1]
    return 1000.0 * float(sec) / max(1, int(steps))


# --------------------------------------------------------------------------- analysis
def read_samples(w: Path, drop: float = 0.0) -> np.ndarray:
    s = np.loadtxt(Path(w) / "samples.txt", comments="#", ndmin=2)
    return s[int(len(s) * drop):]


def _quiet():
    """pymbar prints a banner about JAX (which MolForge does not use) and a general warning on first use: both are
    kept out of MolForge's output."""
    import contextlib
    import io
    stack = contextlib.ExitStack()
    stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
    stack.enter_context(contextlib.redirect_stderr(io.StringIO()))
    return stack


def _pymbar():
    with _quiet():
        import pymbar
        import pymbar.other_estimators
        import pymbar.timeseries
    return pymbar


def _decorrelated(x: np.ndarray) -> np.ndarray:
    timeseries = _pymbar().timeseries
    x = np.asarray(x, float)
    if len(x) < 10 or np.std(x) == 0:
        return x
    with _quiet():
        idx = timeseries.subsample_correlated_data(x)
    return x[idx]


def bar_pair(dU_f: np.ndarray, dU_r: np.ndarray, T: float) -> dict:
    """BAR (pymbar) between two neighbouring windows: ``dU_f`` = U(next) − U(here) sampled here, ``dU_r`` =
    U(here) − U(next) sampled at the next. ΔG (kcal/mol, next minus here), its SE, and the pair's overlap."""
    pm = _pymbar()
    MBAR, other_estimators = pm.MBAR, pm.other_estimators
    beta = 1.0 / (KB_KCAL * T)
    wf_, wr_ = beta * _decorrelated(dU_f), beta * _decorrelated(dU_r)
    with _quiet():
        r = other_estimators.bar(wf_, wr_, compute_uncertainty=True)
    u = np.zeros((2, len(wf_) + len(wr_)))
    u[1, :len(wf_)] = wf_
    u[0, len(wf_):] = wr_
    try:
        with _quiet():
            ov = float(np.real(MBAR(u, np.array([len(wf_), len(wr_)])).compute_overlap()["scalar"]))
    except Exception:
        ov = float("nan")
    return {"dG": float(r["Delta_f"]) / beta, "se": float(r["dDelta_f"]) / beta, "overlap": ov,
            "n": [len(wf_), len(wr_)]}


def _ti(rows: list[np.ndarray], xs: list[float], col: int) -> tuple[float, float]:
    """∫ from the first state to the last of ⟨dU/dx⟩ dx by the trapezoid rule; the SE from decorrelated means."""
    means, ses = [], []
    for s, x in zip(rows, xs):
        dx = _ti_target(x) - x
        v = _decorrelated(s[:, col] / dx)
        means.append(float(np.mean(v)))
        ses.append(float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan"))
    total, var = 0.0, 0.0
    w = np.zeros(len(xs))
    for i in range(len(xs) - 1):
        h = xs[i + 1] - xs[i]
        w[i] += h / 2
        w[i + 1] += h / 2
    total = float(np.dot(w, means))
    var = float(np.dot(w ** 2, np.square(ses)))
    return total, math.sqrt(var)


def leg(rows: list[np.ndarray], states: list[tuple[float, float]], T: float) -> dict:
    """BAR along a chain of windows and TI beside it, split into the charge part (λ = 1) and the vdW part (q = 0)."""
    pairs = [bar_pair(rows[k][:, 3], rows[k + 1][:, 2], T) for k in range(len(rows) - 1)]
    nq = sum(1 for q, lam in states if lam == 1.0)          # charge windows, the last one shared with the vdW leg
    q_bar = pairs[:nq - 1]
    v_bar = pairs[nq - 1:]
    out = {"pairs": pairs,
           "charge": {"bar": sum(p["dG"] for p in q_bar), "bar_se": math.sqrt(sum(p["se"] ** 2 for p in q_bar))},
           "min_overlap": min((p["overlap"] for p in pairs), default=float("nan"))}
    ti_q = _ti(rows[:nq], [s[0] for s in states[:nq]], 4) if np.isfinite(rows[0][0, 4]) else (0.0, 0.0)
    out["charge"].update(ti=ti_q[0], ti_se=ti_q[1])
    if len(states) > nq:
        out["vdw"] = {"bar": sum(p["dG"] for p in v_bar), "bar_se": math.sqrt(sum(p["se"] ** 2 for p in v_bar))}
        ti_l = _ti(rows[nq - 1:], [s[1] for s in states[nq - 1:]], 5)
        out["vdw"].update(ti=ti_l[0], ti_se=ti_l[1])
    out["bar"] = sum(p["dG"] for p in pairs)
    out["bar_se"] = math.sqrt(sum(p["se"] ** 2 for p in pairs))
    return out


def _load_leg(dirs: list[Path], drop: float) -> tuple[list[np.ndarray], list[str]]:
    rows, missing = [], []
    for w in dirs:
        code = (w / ".exit").read_text().strip() if (w / ".exit").exists() else None
        if code != "0" or not (w / "samples.txt").exists():
            missing.append(f"{w.parent.name}/{w.name}: " + (f"exit {code}" if code else "not finished"))
            continue
        rows.append(read_samples(w, drop))
    return rows, missing


def analyse(folder: Path, drop: float = 0.1) -> dict:
    """ΔG_hyd from the gas leg and every replica's water leg (in ``folder`` or a returned bundle's ``runs``).
    Refuses when a window is missing. Writes ``solvation_result.json``."""
    folder = Path(folder)
    plan = json.loads((folder / "solvation.json").read_text(encoding="utf-8"))
    T = plan["settings"]["T"]
    gas_rows, miss = _load_leg(windows_of(folder, "gas"), drop)
    if miss:
        raise SolvationError("gas-phase windows not finished: " + "; ".join(miss))
    gas = leg(gas_rows, gas_states(), T)
    reps, missing = {}, []
    for r in sorted(int(k) for k in plan["replicas"]):
        dirs = windows_of(folder, "water", r)
        rows, miss = _load_leg(dirs, drop)
        if miss or len(rows) != len(water_states()):
            missing += miss or [f"r{r}: {len(rows)} of {len(water_states())} windows"]
            continue
        wl = leg(rows, water_states(), T)
        dg = gas["charge"]["bar"] - wl["bar"]
        ti = gas["charge"]["ti"] - wl["charge"]["ti"] - wl["vdw"]["ti"]
        se_bar = math.sqrt(gas["bar_se"] ** 2 + wl["bar_se"] ** 2)
        se_ti = math.sqrt(gas["charge"]["ti_se"] ** 2 + wl["charge"]["ti_se"] ** 2 + wl["vdw"]["ti_se"] ** 2)
        V = rows[0][:, 1]
        reps[r] = {"dG_hyd": dg, "bar_se": se_bar, "dG_hyd_ti": ti, "ti_se": se_ti,
                   "charge_part": gas["charge"]["bar"] - wl["charge"]["bar"], "vdw_part": -wl["vdw"]["bar"],
                   "water": wl, "density_g_cm3": _density(plan, float(np.mean(V)))}
    if not reps:
        raise SolvationError("no replica has all its water windows: " + "; ".join(missing))
    vals = np.array([v["dG_hyd"] for v in reps.values()])
    n = len(vals)
    out = {"name": plan["name"], "T": T, "replicas": n, "dG_hyd": float(vals.mean()),
           "se": float(vals.std(ddof=1) / math.sqrt(n)) if n > 1 else None,
           "bar_se_mean": float(np.mean([v["bar_se"] for v in reps.values()])),
           "dG_hyd_ti": float(np.mean([v["dG_hyd_ti"] for v in reps.values()])),
           "charge_part": float(np.mean([v["charge_part"] for v in reps.values()])),
           "vdw_part": float(np.mean([v["vdw_part"] for v in reps.values()])),
           "gas": gas, "per_replica": reps, "missing": missing, "drop": drop,
           "labels": {"water": "TIP3P", "charges": plan["charges"], "force_field": "GAFF2",
                      "method": "decoupling: charges off in water and gas, then soft-core vdW off in water; "
                                "BAR (pymbar) between neighbouring windows, TI beside it"},
           "module_version": MODULE_VERSION}
    out["checks"] = checks(out)
    (folder / "solvation_result.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out


def _density(plan: dict, vol_A3: float) -> float:
    return float((plan["waters"] * 18.0154 + plan.get("solute_mass", 0.0)) / 6.02214076e23 / (vol_A3 * 1e-24))


def checks(res: dict) -> list[tuple[str, str, str]]:
    """(level, name, message): BAR against TI per replica, the smallest overlap between neighbours, replica
    scatter against the BAR SE."""
    out = []
    for r, v in res["per_replica"].items():
        d = v["dG_hyd"] - v["dG_hyd_ti"]
        lim = 2 * math.hypot(v["bar_se"], v["ti_se"])
        if abs(d) > lim:
            out.append(("warning", "BAR vs TI", f"replica {r}: BAR {v['dG_hyd']:.2f} and TI {v['dG_hyd_ti']:.2f} "
                                                f"kcal/mol differ by {d:+.2f}, more than twice their combined SE "
                                                f"({lim:.2f}): the windows are too far apart for TI's trapezoid"))
        ov = v["water"]["min_overlap"]
        if np.isfinite(ov) and ov < OVERLAP_MIN:
            k = int(np.nanargmin([p["overlap"] for p in v["water"]["pairs"]]))
            out.append(("warning", "overlap", f"replica {r}: windows {k} and {k + 1} overlap {ov:.3f} "
                                              f"(< {OVERLAP_MIN}): add a window between them"))
    if res.get("se") is not None and res["se"] > 2 * res["bar_se_mean"] / math.sqrt(res["replicas"]):
        out.append(("info", "replica scatter", f"the SE between replicas ({res['se']:.2f}) is more than twice what "
                                               f"the replicas' own BAR SE predicts ({res['bar_se_mean']:.2f}/√"
                                               f"{res['replicas']}): slow solvent or solute motions"))
    if not out:
        out.append(("ok", "windows", "BAR and TI agree and neighbouring windows overlap"))
    return out


def report(res: dict) -> str:
    se = f" ± {res['se']:.2f}" if res.get("se") is not None else " (one replica; BAR SE " \
                                                                  f"{res['bar_se_mean']:.2f})"
    lines = [f"{res['name']}: ΔG_hyd = {res['dG_hyd']:+.2f}{se} kcal/mol at {res['T']:g} K "
             f"({res['replicas']} replica{'s' if res['replicas'] != 1 else ''}; GAFF2 + {res['labels']['charges']}, "
             "TIP3P)",
             f"  charge part {res['charge_part']:+.2f}, vdW part {res['vdw_part']:+.2f}; TI {res['dG_hyd_ti']:+.2f}",
             f"  gas-phase discharging {res['gas']['charge']['bar']:+.3f} ± {res['gas']['bar_se']:.3f} kcal/mol"]
    for r, v in res["per_replica"].items():
        lines.append(f"  replica {r}: {v['dG_hyd']:+.2f} ± {v['bar_se']:.2f} (BAR), TI {v['dG_hyd_ti']:+.2f} ± "
                     f"{v['ti_se']:.2f}; water discharging {v['water']['charge']['bar']:+.2f}, vdW off "
                     f"{v['water']['vdw']['bar']:+.2f}; smallest overlap {v['water']['min_overlap']:.3f}")
    for level, name, msg in res["checks"]:
        lines.append(f"  [{level}] {name}: {msg}")
    return "\n".join(lines)


def predict_se(pilot: dict, replicas: int = 3, inflation: float = 1.5) -> float:
    """The SE a full run would give, from a one-replica pilot's BAR SE: the BAR SE misses slow motions, so it is
    inflated (``inflation``, from the replica scatter seen in ADR-0028's property modules) and divided by √replicas."""
    return float(pilot["bar_se_mean"] * inflation / math.sqrt(replicas))


__all__ = ["Settings", "SolvationError", "analyse", "bar_pair", "checks", "describe", "gas_states", "leg",
           "predict_se", "prepare", "report", "run_window", "water_states", "window_input", "waters_for"]
