"""Water uptake of a flexible host (ADR-0039 §1, §6; roadmap 7.4): hybrid GCMC/MD.

The host (a crosslinked network or a polymer, any MolForge data file with its parameter include) keeps its own force
field and styles; TIP3P water is added as two atom types, held rigid by SHAKE. ``fix gcmc`` only inserts and deletes
whole water molecules (``fix gcmc`` refuses MC moves with SHAKE), and one ``fix npt`` moves everything, so the host
swells as water comes in. Insertion and deletion alone may run on many cores (ADR-0039 Context 3).

The reservoir is ideal water vapour at a fugacity f. A relative humidity h means f = h · f_sat, with f_sat the model's
own saturation fugacity (``water.py``); the runs are made at fugacities, so the humidity is attached afterwards, from
whatever f_sat is measured, with its SE carried into h.

The pair settings are the host's (GAFF: ``lj/cut/coul/long`` 10 Å, tail, Lorentz–Berthelot), with PPPM at the
accuracy the saturation run used, so the water's chemical potential is measured the same way in the liquid and in
the host.
"""
from __future__ import annotations

import json
import math
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..ff.water import CITATION, SOURCE, TIP3P
from . import analysis

ATM_PER_BAR = 1.0 / 1.01325
WATER_MASS = TIP3P["mass"]["OW"] + 2 * TIP3P["mass"]["HW"]


class UptakeError(ValueError):
    pass


@dataclass
class UptakeSettings:
    T: float = 298.0
    pressure_atm: float = 1.0
    timestep: float = 1.0                # fs (the host's bonds to H are flexible)
    equilibrate_ps: float = 200.0        # NPT of the dry host before any water (its volume: dry.txt)
    production_ps: float = 2000.0        # hybrid GCMC/MD (checkpointed: a drifting run is continued)
    gcmc_every: int = 100                # MD steps between GCMC calls
    exchanges: int = 5                   # insertion/deletion attempts per call (each ~16 MD steps' cost)
    sample: int = 1000                   # steps between samples written
    checkpoint: int = 100000             # steps between checkpoint.data writes
    kspace_accuracy: float = 1e-5        # the saturation run's (water.FepSettings)
    styles: dict = field(default_factory=lambda: {
        "bond_style": "harmonic", "angle_style": "harmonic", "dihedral_style": "fourier",
        "improper_style": "cvff", "pair_style": "lj/cut/coul/long 10.0", "pair_modify": "mix arithmetic tail yes",
        "special_bonds": "amber"})


def _counts(data: Path) -> dict:
    text = Path(data).read_text(encoding="ascii", errors="replace")
    out = {}
    for key in ("atom", "bond", "angle", "dihedral", "improper"):
        m = re.search(rf"^\s*(\d+)\s+{key} types", text, re.M)
        out[key] = int(m.group(1)) if m else 0
    masses = {}
    sec = None
    for ln in text.splitlines():
        s = ln.split("#")[0].strip()
        if not s:
            continue
        w = s.split()
        if w[0][0].isalpha():
            sec = w[0]
            continue
        if sec == "Masses":
            masses[int(w[0])] = float(w[1])
        elif sec == "Atoms":
            out["host_mass"] = out.get("host_mass", 0.0) + masses[int(w[2])]
            out["host_atoms"] = out.get("host_atoms", 0) + 1
    return out


def water_template(folder: Path, ow: int, hw: int, bond: int, angle: int) -> Path:
    r0, th = TIP3P["bond"][1], math.radians(TIP3P["angle"][1])
    x = np.array([[0.0, 0.0, 0.0], [r0 * math.sin(th / 2), r0 * math.cos(th / 2), 0.0],
                  [-r0 * math.sin(th / 2), r0 * math.cos(th / 2), 0.0]])
    m = np.array([TIP3P["mass"]["OW"], TIP3P["mass"]["HW"], TIP3P["mass"]["HW"]])
    x -= (m[:, None] * x).sum(axis=0) / m.sum()
    q = [TIP3P["charge"]["OW"], TIP3P["charge"]["HW"], TIP3P["charge"]["HW"]]
    lines = ["# TIP3P water for fix gcmc (rigid by SHAKE)", "", "3 atoms", "2 bonds", "1 angles", "", "Coords", "",
             *[f"{i + 1} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}" for i, p in enumerate(x)], "",
             "Types", "", f"1 {ow}", f"2 {hw}", f"3 {hw}", "", "Charges", "", *[f"{i + 1} {c:.4f}" for i, c in enumerate(q)],
             "", "Bonds", "", f"1 {bond} 1 2", f"2 {bond} 1 3", "", "Angles", "", f"1 {angle} 2 1 3", "",
             "Shake Flags", "", "1 1", "2 1", "3 1", "", "Shake Atoms", "", "1 1 2 3", "2 1 2 3", "3 1 2 3", "",
             "Shake Bond Types", "", f"1 {bond} {bond} {angle}", f"2 {bond} {bond} {angle}",
             f"3 {bond} {bond} {angle}"]
    p = Path(folder) / "water.mol"
    p.write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
    return p


def uptake_input(c: dict, f_bar: float, seed: int, cfg: UptakeSettings, params: str = "host.params",
                 anchor_mol: int | None = None) -> str:
    """The hybrid GCMC/MD input for a host whose type counts are ``c`` (from ``_counts``), at water fugacity f.

    With ``anchor_mol`` it is a continuation (``continue_run``): it reads ``start.data`` (a returned run's final
    configuration, with its waters, the anchor and the velocities), skips the dry NPT and the anchor's creation,
    and puts the waters already there, all but the anchor molecule, in the exchanged group."""
    ow, hw = c["atom"] + 1, c["atom"] + 2
    bt, at = c["bond"] + 1, c["angle"] + 1
    st = cfg.styles
    eq = int(round(cfg.equilibrate_ps * 1000 / cfg.timestep))
    prod = int(round(cfg.production_ps * 1000 / cfg.timestep)) // cfg.gcmc_every * cfg.gcmc_every
    lines = [f"# MolForge (ADR-0039): water uptake by hybrid GCMC/MD at {cfg.T:g} K, fugacity {f_bar * 1000:.4g} mbar",
             "units real", "atom_style full", "boundary p p p",
             *[f"{k} {st[k]}" for k in ("bond_style", "angle_style", "dihedral_style", "improper_style")
               if c.get(k.split("_")[0], 1) or k in ("bond_style", "angle_style")],
             f"pair_style {st['pair_style']}", f"pair_modify {st['pair_modify']}",
             f"special_bonds {st['special_bonds']}", f"kspace_style pppm {cfg.kspace_accuracy:g}",
             ("read_data start.data" if anchor_mol else
              "read_data host.data extra/atom/types 2 extra/bond/types 1 extra/angle/types 1 "
              "extra/bond/per/atom 2 extra/angle/per/atom 1 extra/special/per/atom 2"),
             f"include {params}",
             f"mass {ow} {TIP3P['mass']['OW']}", f"mass {hw} {TIP3P['mass']['HW']}",
             f"pair_coeff {ow} {ow} {TIP3P['lj']['OW'][0]} {TIP3P['lj']['OW'][1]}   # TIP3P OW",
             f"pair_coeff {hw} {hw} {TIP3P['lj']['HW'][0]} {TIP3P['lj']['HW'][1]}   # TIP3P HW",
             f"bond_coeff {bt} {TIP3P['bond'][0]} {TIP3P['bond'][1]}   # TIP3P O-H (SHAKE)",
             f"angle_coeff {at} {TIP3P['angle'][0]} {TIP3P['angle'][1]}   # TIP3P H-O-H (SHAKE)",
             "molecule h2o water.mol",
             "group host type " + " ".join(str(t) for t in range(1, c["atom"] + 1)),
             # The anchor: fix shake sets a SHAKE angle's H-H distance at each run's setup from the clusters then in
             # the box, and to 0 when there are none (fix_shake.cpp, init(), 29Aug2024), so water inserted after a
             # setup with no water collapses. One TIP3P molecule that interacts with nothing (charges 0, every
             # pair excluded) and is not exchanged keeps a cluster in the box. Its only effects: 6 kinetic degrees
             # of freedom and an ideal-gas pressure kT/V (about 3 atm in a 14 nm3 box, 1e-4 of the volume).
             *(["variable ax equal xlo+0.5*lx", "variable ay equal ylo+0.5*ly", "variable az equal zlo+0.5*lz",
                f"create_atoms 0 single ${{ax}} ${{ay}} ${{az}} mol h2o {seed + 7} units box",
                f"group anchor type {ow} {hw}"] if not anchor_mol else [f"group anchor molecule {int(anchor_mol)}"]),
             "set group anchor charge 0.0",
             "neighbor 2.0 bin", "neigh_modify every 1 delay 0 check yes",
             "neigh_modify exclude group anchor all",
             # the exchanged molecules: fix gcmc adds them here (a continuation starts with the earlier run's)
             *(["group water empty"] if not anchor_mol else
               [f"group wtypes type {ow} {hw}", "group water subtract wtypes anchor"]),
             "variable nw equal count(water)/3",
             *([f"velocity all create {cfg.T:g} {seed} dist gaussian mom yes rot yes"] if not anchor_mol else []),
             "compute mdtemp all temp", "compute_modify mdtemp dynamic/dof yes",
             "compute_modify thermo_temp dynamic/dof yes",
             f"fix shk all shake 1.0e-5 20 0 b {bt} a {at} mol h2o",   # before the barostat (LAMMPS rule)
             f"fix md all npt temp {cfg.T:g} {cfg.T:g} 100.0 iso {cfg.pressure_atm:g} {cfg.pressure_atm:g} 1000.0",
             "fix_modify md temp mdtemp",
             f"timestep {cfg.timestep:g}",
             "thermo 1000", "thermo_style custom step temp press vol density pe v_nw", "thermo_modify flush yes",
             *([f'fix dry all print {cfg.sample} "$(step) $(vol:%.4f) $(density:%.6f)" file dry.txt screen no '
                'title "# step V(A3) density(g/cm3) (dry host, NPT)"',
                f"run {eq}",
                "unfix dry"] if not anchor_mol else []),
             "reset_timestep 0",
             f"fix mc water gcmc {cfg.gcmc_every} {cfg.exchanges} 0 0 {seed + 13} {cfg.T:g} 0.0 0.0 mol h2o "
             f"shake shk pressure {f_bar * ATM_PER_BAR:.8g} fugacity_coeff 1.0 full_energy",
             "run 0 post no",                          # SHAKE and GCMC set up before the samples start
             f'fix out all print {cfg.sample} "$(step) $(v_nw:%.0f) $(vol:%.4f) $(density:%.6f) $(pe:%.6f)" '
             'file samples.txt screen no title "# step N_water V(A3) density(g/cm3) U(kcal/mol)"',
             "dump wat water custom 10000 water.lammpstrj id mol type x y z", "dump_modify wat sort id",
             (f'run {prod} every {cfg.checkpoint} "write_data checkpoint.data nocoeff"'
              if 0 < cfg.checkpoint < prod else f"run {prod}"),
             'print "$(f_mc[3]) $(f_mc[4]) $(f_mc[5]) $(f_mc[6])" file acceptance.txt screen no',
             "write_data final.data nocoeff"]
    return "\n".join(lines) + "\n"


def prepare(folder: Path, data: Path, params: Path, f_bar: float, seed: int, cfg: UptakeSettings | None = None,
            host: str = "", replica: int = 1) -> dict:
    """A run folder: the host's data and parameters copied in, the water template, the input and meta.json."""
    cfg = cfg or UptakeSettings()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copy(data, folder / "host.data")
    shutil.copy(params, folder / "host.params")
    c = _counts(folder / "host.data")
    if "host_mass" not in c:
        raise UptakeError(f"{data}: no atoms read")
    water_template(folder, c["atom"] + 1, c["atom"] + 2, c["bond"] + 1, c["angle"] + 1)
    (folder / "in.gcmc").write_text(uptake_input(c, f_bar, seed, cfg), encoding="ascii", newline="\n")
    meta = {"kind": "uptake", "sorbate": "tip3p", "framework": host or Path(data).stem, "T": cfg.T,
            "fugacity_bar": f_bar, "P_bar": f_bar, "seed": seed, "replica": replica, "host_mass": c["host_mass"],
            "host_atoms": c["host_atoms"], "host_source": str(data), "sorbate_source": SOURCE, "citation": CITATION,
            "settings": {k: v for k, v in cfg.__dict__.items() if k != "styles"}, "styles": cfg.styles,
            "steps": int(round(cfg.production_ps * 1000 / cfg.timestep)), "sample": cfg.sample}
    (folder / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def dry_volume(folder: Path) -> tuple[float, float]:
    """The dry host's volume (Å³) and its SE: the second half of the NPT equilibration before any water."""
    v = _dry_half(folder)
    return float(v.mean()), float(analysis.block_se(v)[0]) if len(v) >= 8 else float("nan")


def _dry_half(folder: Path) -> np.ndarray:
    d = Path(folder) / "dry.txt"
    if not d.exists():
        raise UptakeError(f"{folder}: no dry.txt")
    v = analysis.read_table(d)[:, 1]
    return v[len(v) // 2:]


def anchor_molecule(data: Path, ow: int, hw: int) -> int:
    """The anchor's molecule id in a returned run's data file: the one water (types ow, hw) with zero charges."""
    mols, sec = set(), None
    for ln in Path(data).read_text(encoding="ascii", errors="replace").splitlines():
        w = ln.split("#")[0].split()
        if not w:
            continue
        if w[0][0].isalpha():
            sec = w[0]
            continue
        if sec == "Atoms" and int(w[2]) in (ow, hw) and float(w[3]) == 0.0:
            mols.add(int(w[1]))
    if len(mols) != 1:
        raise UptakeError(f"{data}: expected one zero-charge anchor water, found molecule(s) {sorted(mols)}")
    return mols.pop()


def continue_run(src: Path, dst: Path, production_ps: float, seed: int) -> dict:
    """A run folder that carries a returned uptake run on: its final.data (else its last checkpoint.data) becomes
    start.data, with the waters, the anchor and the velocities; the input is the same with no dry NPT, a new seed
    and ``production_ps`` more; dry.txt (the swelling's reference) is copied, and the earlier samples are kept as
    samples_before.txt, which ``point`` puts in front of the new ones."""
    src, dst = Path(src), Path(dst)
    start = next((src / f for f in ("final.data", "checkpoint.data") if (src / f).exists()), None)
    if start is None:
        raise UptakeError(f"{src} has no final.data or checkpoint.data to continue from")
    meta = json.loads((src / "meta.json").read_text(encoding="utf-8"))
    if meta.get("kind") != "uptake":
        raise UptakeError(f"{src}: not a water-uptake run")
    dst.mkdir(parents=True, exist_ok=True)
    for f in ("host.data", "host.params", "water.mol", "dry.txt"):
        shutil.copy(src / f, dst / f)
    shutil.copy(start, dst / "start.data")
    c = _counts(dst / "host.data")
    mol = anchor_molecule(dst / "start.data", c["atom"] + 1, c["atom"] + 2)
    cfg = UptakeSettings(**{k: v for k, v in meta["settings"].items() if k in UptakeSettings.__dataclass_fields__})
    cfg.styles = meta.get("styles", cfg.styles)
    cfg.production_ps = float(production_ps)
    before = []
    for f in ("samples_before.txt", "samples.txt"):
        if (src / f).exists():
            before += [" ".join(f"{v:.10g}" for v in row) for row in analysis.read_samples(src / f)]
    (dst / "samples_before.txt").write_text("# step N_water V(A3) density(g/cm3) U(kcal/mol), earlier runs\n"
                                            + "\n".join(before) + "\n", encoding="utf-8")
    (dst / "in.gcmc").write_text(uptake_input(c, meta["fugacity_bar"], seed, cfg, anchor_mol=mol),
                                 encoding="ascii", newline="\n")
    meta.update(seed=int(seed), continues=str(src), samples_before=len(before), started_from=start.name,
                anchor_molecule=mol, steps=int(round(cfg.production_ps * 1000 / cfg.timestep)),
                settings={k: v for k, v in cfg.__dict__.items() if k != "styles"},
                production_ps_total=float(meta.get("production_ps_total", meta["settings"]["production_ps"]))
                + cfg.production_ps)
    (dst / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def point(folder: Path, drop: float | None = None) -> dict:
    """One run's uptake: water molecules and wt% (of the dry host) after the production start (at least the first
    25 %, later while N still rises), the swelling against the same run's dry NPT volume, the drift check and the
    insertion and deletion acceptance."""
    folder = Path(folder)
    meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
    s = analysis.read_samples(folder / "samples.txt")
    if (folder / "samples_before.txt").exists() and s.ndim == 2:
        b = analysis.read_samples(folder / "samples_before.txt")
        if b.ndim == 2 and len(b) and b.shape[1] == s.shape[1]:
            s = np.vstack([b, s])
    if s.ndim != 2 or len(s) < 16:
        raise UptakeError(f"{folder}: too few samples ({0 if s.ndim != 2 else len(s)})")
    t0 = analysis.equilibration_start(s[:, 1]) if drop is None else int(len(s) * drop)
    N, V = s[t0:, 1], s[t0:, 2]
    n, se = float(N.mean()), float(analysis.block_se(N)[0])
    wt = 100.0 * WATER_MASS / meta["host_mass"]
    out = {"fugacity_bar": meta["fugacity_bar"], "T": meta["T"], "replica": meta.get("replica", 1),
           "framework": meta.get("framework"), "N_water": n, "N_water_se": se, "wt_percent": n * wt,
           "wt_percent_se": se * wt, "mmol_per_g": n / meta["host_mass"] * 1000.0,
           "volume_A3": float(V.mean()), "drift": analysis.drift(N),
           "production_from": round(t0 / len(s), 3), "samples": int(len(s))}
    try:
        v0, v0_se = dry_volume(folder)
        vs = float(analysis.block_se(V)[0])
        out.update({"dry_volume_A3": v0, "swelling_percent": 100.0 * (out["volume_A3"] / v0 - 1.0),
                    "swelling_percent_se": 100.0 * math.hypot(vs, v0_se) / v0,
                    "dry_reference_equilibrated": analysis.drift(_dry_half(folder))["equilibrated"]})
    except UptakeError:
        pass
    if (folder / "acceptance.txt").exists():
        a = analysis.read_table(folder / "acceptance.txt").ravel()
        if len(a) == 4:
            out["acceptance"] = {"insertion": float(a[1] / a[0]) if a[0] else None,
                                 "deletion": float(a[3] / a[2]) if a[2] else None}
            out["attempts"] = {"insertion": int(a[0]), "deletion": int(a[2])}
    return out


def humidity(points: list[dict], f_sat_bar: float, f_sat_se_bar: float) -> list[dict]:
    """Each point's relative humidity h = f/f_sat with its SE (from f_sat's)."""
    out = []
    for p in points:
        h = p["fugacity_bar"] / f_sat_bar
        out.append({**p, "humidity": h, "humidity_se": h * f_sat_se_bar / f_sat_bar})
    return out


def at_fugacity(points: list[dict], f: float, key: str = "wt_percent") -> tuple[float, float]:
    """The uptake at fugacity f (bar), linear between the bracketing fugacities run (each the mean over its hosts,
    SE as in ``summary``), with the two points' SEs combined; refuses outside the fugacities run."""
    rows = [r for r in summary(points) if key in r]
    fs = [r["fugacity_bar"] for r in rows]
    if not fs or f < fs[0] - 1e-12 or f > fs[-1] + 1e-12:
        raise UptakeError(f"fugacity {f * 1000:.3g} mbar is outside the runs' "
                          + (f"{fs[0] * 1000:.3g}-{fs[-1] * 1000:.3g} mbar" if fs else "(none)"))
    if len(fs) == 1:
        return rows[0][key], rows[0][key + "_se"]
    i = max(0, min(len(fs) - 2, int(np.searchsorted(fs, f)) - 1))
    w = (f - fs[i]) / (fs[i + 1] - fs[i])
    a, b = rows[i], rows[i + 1]
    return a[key] + w * (b[key] - a[key]), math.hypot((1 - w) * a[key + "_se"], w * b[key + "_se"])


def at_humidity(points: list[dict], h: float, f_sat_bar: float, f_sat_se_bar: float = 0.0,
                key: str = "wt_percent") -> tuple[float, float]:
    """The uptake at relative humidity h: at fugacity h·f_sat, its SE combining the runs' own with f_sat's, carried
    in by the uptake's slope (a central difference over ±h·SE(f_sat), one-sided at an end of the runs)."""
    f = h * f_sat_bar
    v, e = at_fugacity(points, f, key)
    df = h * f_sat_se_bar
    if df <= 0:
        return v, e
    lo, hi = min(p["fugacity_bar"] for p in points), max(p["fugacity_bar"] for p in points)
    f1, f2 = max(lo, f - df), min(hi, f + df)
    slope = (at_fugacity(points, f2, key)[0] - at_fugacity(points, f1, key)[0]) / (f2 - f1) if f2 > f1 else 0.0
    return v, math.hypot(e, slope * df)


# --- planning, timing and the returned bundle -------------------------------------------------------------------

FUGACITIES_MBAR = (6.0, 10.0, 15.0, 20.0, 28.0, 38.0, 50.0, 70.0)   # 30-90 % of any TIP3P f_sat, 20-75 mbar
ATTEMPT_STEPS = 16.0    # one full-energy attempt (neighbour list and k-space rebuilt) in MD steps: local, 2026-12-12


def plan(root: Path, hosts: list[tuple[str, Path, Path]], fugacities_mbar=FUGACITIES_MBAR,
         cfg: UptakeSettings | None = None, seed: int = 7100) -> list[Path]:
    """One run per host and fugacity: ``hosts`` are (name, data file, parameter include). Independent networks
    are the replicas (ADR-0039 §6: one network's uptake is one sample of the cure's randomness)."""
    cfg = cfg or UptakeSettings()
    root = Path(root)
    runs = []
    for i, (name, data, params) in enumerate(hosts):
        for k, f in enumerate(sorted(fugacities_mbar)):
            d = root / f"{name}_f{f:g}mbar"
            prepare(d, Path(data), Path(params), f / 1000.0, seed + 100 * i + k, cfg, host=name, replica=i + 1)
            runs.append(d)
    return runs


def hours_per_run(ms_per_step: float, cfg: UptakeSettings | None = None) -> float:
    """Projected wall hours of one run: the dry NPT, then production with its insertion and deletion attempts."""
    cfg = cfg or UptakeSettings()
    eq = cfg.equilibrate_ps * 1000 / cfg.timestep
    prod = cfg.production_ps * 1000 / cfg.timestep
    return ms_per_step * (eq + prod * (1.0 + ATTEMPT_STEPS * cfg.exchanges / cfg.gcmc_every)) / 3.6e6


MIN_FIT_RUNS = 3          # runs of one host needed for its volume-against-water fit
MIN_FIT_SPREAD = 2.0      # and their N_water must span at least this many molecules


def host_fits(points: list[dict]) -> dict[str, dict]:
    """Per host: its runs' mean volume against their mean water count, V = V0 + v_w·N (least squares), so the
    swelling needs no dry reference. Every run of a host starts from the same dry host with the same protocol,
    so a relaxation of the host itself (still densifying, say) moves V0 and not v_w. V0 and v_w with their SEs
    from the fit's residuals; hosts with too few runs or too narrow an N range are left out."""
    by: dict[str, list[dict]] = {}
    for p in points:
        if "volume_A3" in p:
            by.setdefault(p["framework"], []).append(p)
    out = {}
    for h, ps in sorted(by.items()):
        N = np.array([p["N_water"] for p in ps], float)
        V = np.array([p["volume_A3"] for p in ps], float)
        if len(ps) < MIN_FIT_RUNS or np.ptp(N) < MIN_FIT_SPREAD:
            continue
        A = np.vstack([np.ones_like(N), N]).T
        c = np.linalg.lstsq(A, V, rcond=None)[0]
        res = V - A @ c
        cov = (res @ res / (len(N) - 2) if len(N) > 2 else float("nan")) * np.linalg.inv(A.T @ A)
        out[h] = {"runs": len(ps), "V0_A3": float(c[0]), "V0_se_A3": float(math.sqrt(cov[0, 0])),
                  "v_water_A3": float(c[1]), "v_water_se_A3": float(math.sqrt(cov[1, 1])),
                  "v_water_cm3_mol": float(c[1]) * 0.602214076,
                  "v_water_se_cm3_mol": float(math.sqrt(cov[1, 1])) * 0.602214076}
    return out


def add_fit_swelling(points: list[dict], fits: dict[str, dict]) -> list[dict]:
    """Each run's swelling from its host's fit: 100·v_w·N/V0, with the SEs of v_w and N combined."""
    out = []
    for p in points:
        f = fits.get(p["framework"])
        if f:
            v, ve, n, ne, v0 = f["v_water_A3"], f["v_water_se_A3"], p["N_water"], p["N_water_se"], f["V0_A3"]
            p = {**p, "swelling_fit_percent": 100.0 * v * n / v0,
                 "swelling_fit_percent_se": 100.0 * math.hypot(n * ve, v * ne) / v0}
        out.append(p)
    return out


def summary(points: list[dict]) -> list[dict]:
    """Per fugacity: the mean over the hosts (replicas) and its SE, the larger of the spread between hosts and
    the hosts' own SEs combined."""
    by: dict[float, list[dict]] = {}
    for p in points:
        by.setdefault(p["fugacity_bar"], []).append(p)
    rows = []
    for f in sorted(by):
        ps = by[f]
        row = {"fugacity_bar": f, "hosts": len(ps), "not_equilibrated": [p["framework"] for p in ps
                                                                         if not p["drift"]["equilibrated"]],
               "dry_reference_drifting": [p["framework"] for p in ps
                                          if p.get("dry_reference_equilibrated") is False]}
        for key in ("N_water", "wt_percent", "swelling_percent", "swelling_fit_percent"):
            v = [p[key] for p in ps if key in p]
            if not v:
                continue
            e = [p.get(key + "_se", float("nan")) for p in ps if key in p]
            own = math.sqrt(sum(x * x for x in e)) / len(e)
            spread = float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else 0.0
            row[key], row[key + "_se"] = float(np.mean(v)), max(own, spread)
        rows.append(row)
    return rows


def analyse(src: Path, water_mu: Path | None = None, humidities=(0.3, 0.6, 0.9)) -> dict:
    """A returned uptake bundle: every run's point, the per-fugacity summary over the hosts, and, given TIP3P's
    saturation (``water_mu_<T>K.json`` from water-mu-import), each fugacity's humidity and the uptake at
    ``humidities`` with the f_sat SE carried in. Written to ``uptake_results.json`` in ``src``."""
    src = Path(src)
    points, failed = [], {}
    for d in sorted((src / "runs").iterdir()):
        if not (d / "meta.json").exists():
            continue
        try:
            points.append({"run": d.name, **point(d)})
        except (UptakeError, OSError, ValueError, IndexError) as e:
            failed[d.name] = str(e)
    if not points:
        raise UptakeError(f"{src}: no run could be read ({len(failed)} failed)")
    fits = host_fits(points)
    points = add_fit_swelling(points, fits)
    out = {"T": points[0]["T"], "points": points, "failed": failed, "host_fits": fits, "summary": summary(points)}
    if water_mu:
        mu = json.loads(Path(water_mu).read_text(encoding="utf-8"))
        if abs(mu["T"] - out["T"]) > 0.5:
            raise UptakeError(f"the saturation run is at {mu['T']:g} K, the uptake at {out['T']:g} K")
        fs, fse = mu["f_sat_bar"], mu["f_sat_se_bar"]
        out["f_sat_bar"], out["f_sat_se_bar"], out["water_mu_source"] = fs, fse, str(water_mu)
        out["summary"] = [{**r, "supersaturated": r["humidity"] > 1.0} for r in humidity(out["summary"], fs, fse)]
        # above the model's own saturation the vapour would condense: no humidity, so no interpolation through it
        below = [p for p in points if p["fugacity_bar"] <= fs]
        at = {}
        for h in humidities:
            try:
                if not below:
                    raise UptakeError("no run is below TIP3P's saturation fugacity")
                v, e = at_humidity(below, h, fs, fse)
                at[f"{h:.2f}"] = {"wt_percent": v, "wt_percent_se": e}
            except UptakeError as err:
                at[f"{h:.2f}"] = {"error": str(err)}
        out["at_humidity"] = at
    (src / "uptake_results.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out


def plot(res: dict, path: Path) -> list[Path]:
    """Uptake (wt %) against fugacity (and humidity, once f_sat is known): each host's runs as small dots, the
    mean over hosts with its SE as bars. PNG and SVG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    hum = "f_sat_bar" in res
    x = (lambda f: 100 * f / res["f_sat_bar"]) if hum else (lambda f: 1000 * f)
    fig, ax = plt.subplots(figsize=(5.2, 3.8), dpi=150)
    hosts = sorted({p["framework"] for p in res["points"]})
    for k, h in enumerate(hosts):
        ps = sorted((p for p in res["points"] if p["framework"] == h), key=lambda p: p["fugacity_bar"])
        ax.plot([x(p["fugacity_bar"]) for p in ps], [p["wt_percent"] for p in ps], "o", ms=3, alpha=0.5,
                color=f"C{k + 1}", label=h)
    rows = res["summary"]
    sat = [r for r in rows if r.get("supersaturated")]
    rows = [r for r in rows if not r.get("supersaturated")]
    ax.errorbar([x(r["fugacity_bar"]) for r in rows], [r["wt_percent"] for r in rows],
                yerr=[r["wt_percent_se"] for r in rows], fmt="s-", color="C0", ms=5, capsize=3,
                label=f"mean of {len(hosts)} networks")
    if sat:
        ax.axvspan(100, max(x(r["fugacity_bar"]) for r in sat) * 1.05, color="0.92", zorder=0, lw=0)
        ax.errorbar([x(r["fugacity_bar"]) for r in sat], [r["wt_percent"] for r in sat],
                    yerr=[r["wt_percent_se"] for r in sat], fmt="s", mfc="white", color="C0", ms=5, capsize=3,
                    label="above TIP3P's saturation (not a humidity)")
    ax.set_xlabel("relative humidity (%) against TIP3P's own f_sat" if hum else "water fugacity (mbar)")
    ax.set_ylabel("water uptake (wt % of dry network)")
    ax.set_title(f"TIP3P water in the network, {res['T']:g} K", fontsize=10)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    out = []
    for ext in ("png", "svg"):
        q = Path(path).with_suffix("." + ext)
        fig.savefig(q)
        out.append(q)
    plt.close(fig)
    return out
