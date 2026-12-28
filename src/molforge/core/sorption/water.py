"""TIP3P water's own saturated chemical potential (ADR-0039 §2, caution 3): the reference a relative humidity needs.

A humidity h sets the vapour's fugacity to h times the model's own saturation fugacity, never the experimental vapour
pressure (TIP3P's is not water's). The saturation fugacity comes from the liquid at the same temperature, with the same
pair settings as the uptake runs (GAFF's ``lj/cut/coul/long`` cutoff with the analytic tail, Lorentz–Berthelot mixing,
PPPM): Widom insertions of a rigid TIP3P molecule into bulk TIP3P under NPT at 1 atm,

    βμ_ex = −ln(⟨V e^(−βΔU)⟩ / ⟨V⟩),   f_sat = k_B T (N + 1) / ⟨V e^(−βΔU)⟩

(the NPT Widom formula; the vapour at coexistence is nearly ideal, so f_sat is the model's vapour pressure to within
its second virial correction). ``fix widom`` inserts the molecule with the uniform random orientations ``fix gcmc``
uses, so f_sat goes into ``fix gcmc ... pressure`` with ``fugacity_coeff 1`` unchanged.

The box is TIP3P molecules on a cubic lattice with random orientations (no overlaps, no Packmol), equilibrated in the
same run. Each replica is one core (``fix widom`` with molecules runs on one process under ``full_energy``).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..ff.water import CITATION, SOURCE, TIP3P
from . import analysis

KB_KCAL = analysis.KB_KCAL
R_GAS = 8.314462618
AVOGADRO = analysis.AVOGADRO


@dataclass
class WaterSettings:
    molecules: int = 512             # a cube of n³ on the lattice
    density: float = 0.98            # g/cm³ to start from (NPT finds the model's own)
    cutoff: float = 10.0             # Å: GAFF's (core/ff/gaff.py STYLES), the uptake runs' own
    tail: bool = True                # GAFF's continuum dispersion correction (pair_modify tail yes)
    kspace_accuracy: float = 1e-5
    timestep: float = 2.0            # fs, SHAKE-held water
    equilibrate_ps: float = 200.0
    production_ps: float = 2000.0
    every: int = 100                 # steps between Widom events
    insertions: int = 500            # insertions per event
    pressure_atm: float = 1.0


def _rotation(rng: np.random.Generator) -> np.ndarray:
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def molecule_xyz() -> np.ndarray:
    """O, H, H of one TIP3P molecule about its centre of mass (the model's rigid geometry)."""
    r0, th = TIP3P["bond"][1], math.radians(TIP3P["angle"][1])
    x = np.array([[0.0, 0.0, 0.0], [r0 * math.sin(th / 2), r0 * math.cos(th / 2), 0.0],
                  [-r0 * math.sin(th / 2), r0 * math.cos(th / 2), 0.0]])
    m = np.array([TIP3P["mass"]["OW"], TIP3P["mass"]["HW"], TIP3P["mass"]["HW"]])
    return x - (m[:, None] * x).sum(axis=0) / m.sum()


def write_box(folder: Path, cfg: WaterSettings, seed: int = 1, solute: bool = False) -> dict:
    """``system.data`` (n³ TIP3P molecules on a cubic lattice, random orientations) and ``water.mol``. With
    ``solute`` the first molecule's atoms get their own types (3 = its O, 4 = its H; the same parameters), so an
    alchemical run can switch it off."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    n = round(cfg.molecules ** (1 / 3))
    if n ** 3 != cfg.molecules:
        raise ValueError(f"{cfg.molecules} molecules is not a cube (8, 27, 64, … 512, 729)")
    mass = TIP3P["mass"]["OW"] + 2 * TIP3P["mass"]["HW"]
    L = (cfg.molecules * mass / AVOGADRO / cfg.density * 1e24) ** (1 / 3)
    if L < 2 * cfg.cutoff:
        raise ValueError(f"a {L:.1f} Å box is below twice the {cfg.cutoff:g} Å cutoff: use more molecules")
    rng = np.random.default_rng(seed)
    x0 = molecule_xyz()
    q = [TIP3P["charge"]["OW"], TIP3P["charge"]["HW"], TIP3P["charge"]["HW"]]
    atoms, bonds, angles = [], [], []
    a = L / n
    m = 0
    for i in range(n):
        for j in range(n):
            for k in range(n):
                m += 1
                c = (np.array([i, j, k]) + 0.5) * a
                xyz = x0 @ _rotation(rng).T + c
                base = len(atoms)
                kinds = (3, 4, 4) if solute and m == 1 else (1, 2, 2)
                for s, (t, p) in enumerate(zip(kinds, xyz)):
                    atoms.append(f"{base + s + 1} {m} {t} {q[s]:.4f} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}")
                bonds += [f"{len(bonds) + 1} 1 {base + 1} {base + 2}", f"{len(bonds) + 2} 1 {base + 1} {base + 3}"]
                angles.append(f"{len(angles) + 1} 1 {base + 2} {base + 1} {base + 3}")
    head = ["MolForge: TIP3P water on a lattice (ADR-0039, the model's saturated chemical potential)", "",
            f"{len(atoms)} atoms", f"{len(bonds)} bonds", f"{len(angles)} angles",
            f"{4 if solute else 2} atom types", "1 bond types",
            "1 angle types", "", f"0.0 {L:.6f} xlo xhi", f"0.0 {L:.6f} ylo yhi", f"0.0 {L:.6f} zlo zhi", "",
            "Masses", "", f"1 {TIP3P['mass']['OW']}  # OW", f"2 {TIP3P['mass']['HW']}  # HW",
            *([f"3 {TIP3P['mass']['OW']}  # OW of the solute", f"4 {TIP3P['mass']['HW']}  # HW of the solute"]
              if solute else []), "",
            "Atoms # full", "", *atoms, "", "Bonds", "", *bonds, "", "Angles", "", *angles]
    (folder / "system.data").write_text("\n".join(head) + "\n", encoding="ascii", newline="\n")
    mol = ["# TIP3P water (rigid geometry), " + SOURCE.encode("ascii", "replace").decode(), "", "3 atoms", "2 bonds",
           "1 angles", "", "Coords", "", *[f"{s + 1} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}" for s, p in enumerate(x0)],
           "", "Types", "", "1 1", "2 2", "3 2", "", "Charges", "", *[f"{s + 1} {q[s]:.4f}" for s in range(3)], "",
           "Masses", "", f"1 {TIP3P['mass']['OW']}", f"2 {TIP3P['mass']['HW']}", f"3 {TIP3P['mass']['HW']}", "",
           "Bonds", "", "1 1 1 2", "2 1 1 3", "", "Angles", "", "1 1 2 1 3"]
    (folder / "water.mol").write_text("\n".join(mol) + "\n", encoding="ascii", newline="\n")
    return {"box_A": L, "molecules": cfg.molecules}


def mu_input(T: float, seed: int, cfg: WaterSettings) -> str:
    """NPT TIP3P at T and ``pressure_atm``: equilibration, then production with Widom insertions."""
    eq = int(round(cfg.equilibrate_ps * 1000 / cfg.timestep))
    prod = int(round(cfg.production_ps * 1000 / cfg.timestep)) // cfg.every * cfg.every
    ow, hw = TIP3P["lj"]["OW"], TIP3P["lj"]["HW"]
    lines = ["# MolForge (ADR-0039): TIP3P's excess chemical potential by Widom insertion, NPT",
             "units real", "atom_style full", "boundary p p p",
             f"pair_style lj/cut/coul/long {cfg.cutoff:g}",
             f"pair_modify mix arithmetic{' tail yes' if cfg.tail else ''}",
             "bond_style harmonic", "angle_style harmonic", "special_bonds amber",
             f"kspace_style pppm {cfg.kspace_accuracy:g}",
             "read_data system.data",
             f"pair_coeff 1 1 {ow[0]} {ow[1]}", f"pair_coeff 2 2 {hw[0]} {hw[1]}",
             f"bond_coeff 1 {TIP3P['bond'][0]} {TIP3P['bond'][1]}",
             f"angle_coeff 1 {TIP3P['angle'][0]} {TIP3P['angle'][1]}",
             "molecule h2o water.mol",
             "neighbor 2.0 bin", "neigh_modify every 1 delay 0 check yes",
             f"velocity all create {T:g} {seed} dist gaussian mom yes rot yes",
             "fix shk all shake 1.0e-5 20 0 b 1 a 1",
             f"fix md all npt temp {T:g} {T:g} 100.0 iso {cfg.pressure_atm:g} {cfg.pressure_atm:g} 1000.0",
             "thermo 1000", "thermo_style custom step temp press vol density pe",
             "timestep 0.5", "run 2000",                                # the lattice relaxes gently first
             f"timestep {cfg.timestep:g}", f"run {eq}",
             "reset_timestep 0",
             f"fix w all widom {cfg.every} {cfg.insertions} 0 {seed + 7} {T:g} mol h2o full_energy",
             f'fix out all print {cfg.every} "$(step) $(f_w[1]:%.10g) $(f_w[2]:%.10g) $(vol:%.6f)" '
             'file samples.txt screen no title "# step mu_ex(kcal/mol) <exp(-beta dU)> V(A3)"',
             f"run {prod}",
             "write_data final.data"]
    return "\n".join(lines) + "\n"


def prepare(folder: Path, T: float, seed: int, cfg: WaterSettings | None = None, replica: int = 1) -> dict:
    cfg = cfg or WaterSettings()
    folder = Path(folder)
    box = write_box(folder, cfg, seed)
    (folder / "in.widom").write_text(mu_input(T, seed, cfg), encoding="ascii", newline="\n")
    meta = {"kind": "mu_sat", "sorbate": "tip3p", "framework": "bulk TIP3P", "T": T, "seed": seed,
            "replica": replica, "sorbate_source": SOURCE, "citation": CITATION, **box,
            "settings": cfg.__dict__, "steps": int(round(cfg.production_ps * 1000 / cfg.timestep)),
            "insertions_total": int(round(cfg.production_ps * 1000 / cfg.timestep)) // cfg.every * cfg.insertions}
    (folder / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def saturation(samples: np.ndarray, T: float, molecules: int, blocks: int = 10) -> dict:
    """μ_ex, f_sat (bar) and the liquid density from Widom samples (step, μ_ex per event, ΔU, V), with block SEs.

    Each event's μ_ex is its own −kT ln⟨e^(−βΔU)⟩ over equal numbers of insertions, so e^(−βμ_ex) is that event's
    mean Boltzmann factor; NPT weights it by the volume."""
    beta = 1.0 / (KB_KCAL * T)
    w = analysis.widom_weights(samples[:, 1], samples[:, 2], T)
    V = np.asarray(samples[:, 3], float)
    n = len(w) // blocks * blocks

    def stats(ww, vv):
        vw = float(np.mean(vv * ww))
        mu = -math.log(vw / float(np.mean(vv))) / beta
        f = KB_KCAL * T * (molecules + 1) / vw          # kcal/mol/Å³ -> bar below
        return mu, f

    mu, f = stats(w, V)
    bm, bf = [], []
    for b in np.array_split(np.arange(n), blocks):
        m_, f_ = stats(w[b], V[b])
        bm.append(m_)
        bf.append(f_)
    se_mu = float(np.std(bm, ddof=1) / math.sqrt(blocks))
    kcal_per_A3_to_bar = 4184.0 / AVOGADRO * 1e30 / 1e5
    rho = molecules * (TIP3P["mass"]["OW"] + 2 * TIP3P["mass"]["HW"]) / AVOGADRO / (float(np.mean(V)) * 1e-24)
    out = {"mu_ex_kcal": mu, "mu_ex_se": se_mu, "f_sat_bar": f * kcal_per_A3_to_bar,
           "f_sat_se_bar": f * kcal_per_A3_to_bar * beta * se_mu, "density_g_cm3": rho,
           "events": int(len(w)), "humidity_relative_se": beta * se_mu,
           "blocks_mu": bm, "max_event_share": float(np.max(V * w) / np.sum(V * w))}
    return out


# --------------------------------------------------------------------------- the alchemical route (decoupling)
# Widom insertion of a whole TIP3P molecule into its own liquid converges very slowly (the average is ruled by rare
# insertions into cavities with a good hydrogen-bond orientation), and under full_energy each insertion costs a whole
# energy evaluation: ~10⁷ insertions per ±0.06 kcal/mol were days of core time per replica in the 2026-12-12 pilot.
# The standard alternative takes one molecule's interactions off in stages: its charges (k-space included), then its
# Lennard-Jones by a soft core (Beutler et al. 1994), with BAR (Bennett 1976) between neighbouring windows. Each window
# is an ordinary NPT run of one core. μ_ex is minus the decoupling free energy: the solute's own intramolecular pairs
# are excluded (special_bonds amber, rigid by SHAKE), so its gas-phase leg is zero.

CHARGE_STEPS = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0)
LJ_STEPS = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.0)
SOFT = (2, 0.5)                   # the soft core's n and α_LJ (the LAMMPS FEP package's usual choice)


def windows() -> list[tuple[float, float]]:
    """(charge scale, LJ λ) from fully coupled to fully decoupled: charges off first, then LJ."""
    return [(q, 1.0) for q in CHARGE_STEPS] + [(0.0, l) for l in LJ_STEPS[1:]]


@dataclass
class FepSettings:
    molecules: int = 512
    density: float = 0.98
    cutoff: float = 10.0
    tail: bool = True
    kspace_accuracy: float = 1e-5
    timestep: float = 2.0
    equilibrate_ps: float = 100.0
    production_ps: float = 500.0
    every: int = 100                 # steps between the energy differences written
    pressure_atm: float = 1.0


def fep_input(T: float, seed: int, k: int, cfg: FepSettings) -> str:
    """Window k of ``windows()``: NPT at its (charge scale, LJ λ), writing each sample's U(neighbour) − U(here) to the
    windows before and after (``compute fep``, k-space and the tail included) for BAR."""
    w = windows()
    (q, lam) = w[k]
    qO, qH = TIP3P["charge"]["OW"], TIP3P["charge"]["HW"]
    ow, hw = TIP3P["lj"]["OW"], TIP3P["lj"]["HW"]
    eq = int(round(cfg.equilibrate_ps * 1000 / cfg.timestep))
    prod = int(round(cfg.production_ps * 1000 / cfg.timestep)) // cfg.every * cfg.every
    n, a = SOFT
    lines = ["# MolForge (ADR-0039): TIP3P's excess chemical potential by decoupling one molecule, window "
             f"{k} of {len(w) - 1} (charge scale {q:g}, LJ lambda {lam:g})",
             "units real", "atom_style full", "boundary p p p",
             # the soft core only where it is needed (the solute with the rest); every other pair keeps the fast,
             # tabulated plain style (the soft style alone made each step 3x slower, 2026-12-12)
             f"pair_style hybrid lj/cut/coul/long {cfg.cutoff:g} lj/cut/coul/long/soft {n} {a} 10.0 {cfg.cutoff:g}",
             f"pair_modify mix arithmetic{' tail yes' if cfg.tail else ''}",
             "bond_style harmonic", "angle_style harmonic", "special_bonds amber",
             f"kspace_style pppm {cfg.kspace_accuracy:g}",
             "read_data system.data"]
    eps = {1: ow[0], 2: hw[0], 3: ow[0], 4: hw[0]}
    sig = {1: ow[1], 2: hw[1], 3: ow[1], 4: hw[1]}
    for i in range(1, 5):
        for j in range(i, 5):
            e, s = math.sqrt(eps[i] * eps[j]), (sig[i] + sig[j]) / 2
            if (i <= 2) != (j <= 2):                     # a solute–solvent pair: switched by λ
                lines.append(f"pair_coeff {i} {j} lj/cut/coul/long/soft {e:.6g} {s:.6g} {lam:g}")
            else:
                lines.append(f"pair_coeff {i} {j} lj/cut/coul/long {e:.6g} {s:.6g}")
    lines += [f"bond_coeff 1 {TIP3P['bond'][0]} {TIP3P['bond'][1]}",
              f"angle_coeff 1 {TIP3P['angle'][0]} {TIP3P['angle'][1]}",
              f"set type 3 charge {q * qO + 0.0:.8g}", f"set type 4 charge {q * qH + 0.0:.8g}",
              "neighbor 2.0 bin", "neigh_modify every 1 delay 0 check yes",
              f"velocity all create {T:g} {seed} dist gaussian mom yes rot yes",
              "fix shk all shake 1.0e-5 20 0 b 1 a 1",
              f"fix md all npt temp {T:g} {T:g} 100.0 iso {cfg.pressure_atm:g} {cfg.pressure_atm:g} 1000.0",
              "thermo 1000", "thermo_style custom step temp press vol density pe", "thermo_modify flush yes",
              "timestep 0.5", "run 2000", f"timestep {cfg.timestep:g}", f"run {eq}", "reset_timestep 0"]
    cols = ["$(step)", "$(vol:%.6f)"]
    for side, other in (("b", k - 1), ("f", k + 1)):
        if not 0 <= other < len(w):
            cols.append("nan")
            continue
        q2, l2 = w[other]
        lines += [f"variable dl_{side} equal {l2 - lam:.8g}",
                  f"variable dqO_{side} equal {(q2 - q) * qO + 0.0:.8g}", f"variable dqH_{side} equal {(q2 - q) * qH + 0.0:.8g}",
                  f"compute fep_{side} all fep {T:g} pair lj/cut/coul/long/soft lambda 1*2 3*4 v_dl_{side} "
                  f"atom charge 3 v_dqO_{side} atom charge 4 v_dqH_{side} tail {'yes' if cfg.tail else 'no'}"]
        cols.append(f"$(c_fep_{side}[1]:%.10g)")
    lines += [f'fix out all print {cfg.every} "{" ".join(cols)}" file samples.txt screen no '
              'title "# step V(A3) dU_back(kcal/mol) dU_fwd(kcal/mol)"',
              f"run {prod}", "write_data final.data"]
    return "\n".join(lines) + "\n"


def prepare_fep(folder: Path, T: float, k: int, seed: int, cfg: FepSettings | None = None, replica: int = 1) -> dict:
    cfg = cfg or FepSettings()
    folder = Path(folder)
    box = write_box(folder, WaterSettings(molecules=cfg.molecules, density=cfg.density, cutoff=cfg.cutoff),
                    seed, solute=True)
    (folder / "water.mol").unlink(missing_ok=True)
    (folder / "in.fep").write_text(fep_input(T, seed, k, cfg), encoding="ascii", newline="\n")
    q, lam = windows()[k]
    meta = {"kind": "fep_window", "sorbate": "tip3p", "framework": "bulk TIP3P", "T": T, "seed": seed,
            "replica": replica, "window": k, "windows": len(windows()), "charge_scale": q, "lj_lambda": lam,
            "sorbate_source": SOURCE, "citation": CITATION, **box, "settings": cfg.__dict__}
    (folder / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def bar(w_f: np.ndarray, w_r: np.ndarray) -> float:
    """Bennett's free energy (in kT) between two states from forward works βΔU sampled in the first and reverse
    works βΔU' sampled in the second (Shirts et al. 2003 form, solved by bisection)."""
    w_f, w_r = np.asarray(w_f, float), np.asarray(w_r, float)
    nf, nr = len(w_f), len(w_r)
    M = math.log(nf / nr)

    def g(df):
        a = np.sum(1.0 / (1.0 + np.exp(np.clip(M + w_f - df, -700, 700))))
        b = np.sum(1.0 / (1.0 + np.exp(np.clip(-M + w_r + df, -700, 700))))
        return a - b

    lo = min(-np.max(w_r), np.min(w_f)) - 50.0
    hi = max(-np.min(w_r), np.max(w_f)) + 50.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def decoupling(series: dict[int, np.ndarray], T: float, blocks: int = 5, drop: float = 0.0) -> dict:
    """ΔG of decoupling (kcal/mol) from each window's samples (step, V, dU_back, dU_fwd), BAR between neighbours,
    with a block SE (the production split into ``blocks`` in time, BAR on each block's pairs)."""
    beta = 1.0 / (KB_KCAL * T)
    ks = sorted(series)
    if ks != list(range(len(ks))):
        raise ValueError(f"windows missing: have {ks}")

    def total(sl):
        out = []
        for k in ks[:-1]:
            a, b = series[k], series[k + 1]
            fa = a[sl(len(a)), 3]
            rb = b[sl(len(b)), 2]
            out.append(bar(beta * fa, beta * rb) / beta)
        return out

    full = total(lambda n: slice(int(n * drop), n))
    per_block = []
    for i in range(blocks):
        per_block.append(sum(total(lambda n, i=i: slice(int(n * drop) + (n - int(n * drop)) * i // blocks,
                                                        int(n * drop) + (n - int(n * drop)) * (i + 1) // blocks))))
    se = float(np.std(per_block, ddof=1) / math.sqrt(blocks))
    return {"dG_decouple": float(sum(full)), "dG_se": se, "steps": [float(x) for x in full],
            "blocks": [float(x) for x in per_block]}


def saturation_from_dg(mu_ex: float, mu_se: float, T: float, density_g_cm3: float) -> dict:
    """The model's saturation fugacity from its μ_ex and liquid density: f_sat = ρ k_B T exp(βμ_ex)."""
    beta = 1.0 / (KB_KCAL * T)
    mass = TIP3P["mass"]["OW"] + 2 * TIP3P["mass"]["HW"]
    rho = density_g_cm3 / mass * AVOGADRO * 1e6            # molecules per m³
    f = rho * 1.380649e-23 * T * math.exp(beta * mu_ex) / 1e5
    return {"mu_ex_kcal": mu_ex, "mu_ex_se": mu_se, "f_sat_bar": f, "f_sat_se_bar": f * beta * mu_se,
            "humidity_relative_se": beta * mu_se, "density_g_cm3": density_g_cm3}


# --------------------------------------------------------------------------- planning and analysis
def plan(folder: Path, T: float, replicas: int = 2, cfg: FepSettings | None = None, seed: int = 101) -> list[Path]:
    """Every window × replica as a run folder ``pKK_rR`` (K the window) under ``folder``."""
    cfg = cfg or FepSettings()
    runs = []
    for r in range(1, replicas + 1):
        for k in range(len(windows())):
            d = Path(folder) / f"p{k:02d}_r{r}"
            prepare_fep(d, T, k, seed + 1000 * r + k, cfg, replica=r)
            runs.append(d)
    return runs


def pilot_ms_per_step(folder: Path, T: float, cfg: FepSettings | None = None) -> float:
    """Milliseconds per production step of the slowest kind of window (the last, LJ off), from 1000 steps here."""
    import dataclasses
    import re

    from . import run as sr
    cfg = dataclasses.replace(cfg or FepSettings(), equilibrate_ps=0.5, production_ps=2.0, every=50)
    d = Path(folder)
    prepare_fep(d, T, len(windows()) - 1, 7, cfg)
    sr.execute(d)
    loops = re.findall(r"Loop time of ([0-9.]+) on \d+ procs for (\d+) steps",
                       (d / "log.lammps").read_text(encoding="utf-8", errors="replace"))
    sec, steps = loops[-1]
    return 1000.0 * float(sec) / int(steps)


def hours_per_window(ms_per_step: float, cfg: FepSettings) -> float:
    steps = 2000 + (cfg.equilibrate_ps + cfg.production_ps) * 1000 / cfg.timestep
    return ms_per_step / 1000 * steps / 3600


def analyse(folder: Path, drop: float = 0.1, blocks: int = 5) -> dict:
    """μ_ex and the saturation fugacity from returned window runs (``runs/pKK_rR`` or ``pKK_rR``): BAR over all
    replicas' samples together, the SE from (replica, time block) estimates, the liquid density from the fully
    coupled window. Failed or missing windows are named and the result refused."""
    folder = Path(folder)
    base = folder / "runs" if (folder / "runs").is_dir() else folder
    by: dict[int, dict[int, np.ndarray]] = {}
    failed, T = {}, None
    for d in sorted(base.glob("p??_r*")):
        meta = json.loads((d / "meta.json").read_text(encoding="utf-8"))
        if meta.get("kind") != "fep_window":
            continue
        T = meta["T"]
        code = (d / ".exit").read_text().strip() if (d / ".exit").exists() else None
        if code not in (None, "0") or not (d / "samples.txt").exists():
            failed[d.name] = f"exit {code}" if code else "no samples"
            continue
        s = np.loadtxt(d / "samples.txt", comments="#", ndmin=2)
        if code is None:
            failed[d.name] = f"no .exit ({len(s)} samples)"
            continue
        by.setdefault(int(meta["replica"]), {})[int(meta["window"])] = s
    if failed:
        raise ValueError("windows that did not finish: " + "; ".join(f"{k} {v}" for k, v in failed.items()))
    if not by:
        raise ValueError(f"{folder}: no returned FEP window runs")
    n_w = len(windows())
    for r, ws in by.items():
        if sorted(ws) != list(range(n_w)):
            raise ValueError(f"replica {r} lacks windows {sorted(set(range(n_w)) - set(ws))}")
    reps = {r: decoupling(ws, T, blocks=blocks, drop=drop) for r, ws in by.items()}
    pooled = {k: np.vstack([by[r][k][int(len(by[r][k]) * drop):] for r in by]) for k in range(n_w)}
    allr = decoupling(pooled, T, blocks=1, drop=0.0) if len(by) > 1 else reps[next(iter(reps))]
    ests = [b for r in reps.values() for b in r["blocks"]]
    se = float(np.std(ests, ddof=1) / math.sqrt(len(ests)))
    V = np.concatenate([by[r][0][int(len(by[r][0]) * drop):, 1] for r in by])
    first = json.loads((base / "p00_r1" / "meta.json").read_text(encoding="utf-8"))
    mass = TIP3P["mass"]["OW"] + 2 * TIP3P["mass"]["HW"]
    rho = first["molecules"] * mass / AVOGADRO / (float(np.mean(V)) * 1e-24)
    mu = -allr["dG_decouple"]
    out = saturation_from_dg(mu, se, T, rho)
    out.update(T=T, replicas=len(by), windows=n_w, per_replica={r: -v["dG_decouple"] for r, v in reps.items()},
               steps_kcal=allr["steps"], charge_part=-sum(allr["steps"][:len(CHARGE_STEPS) - 1]),
               lj_part=-sum(allr["steps"][len(CHARGE_STEPS) - 1:]), settings=first["settings"],
               method="decoupling of one TIP3P molecule (charges, then soft-core LJ), BAR between windows")
    (folder / f"water_mu_{T:g}K.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out
