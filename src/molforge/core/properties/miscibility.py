"""Miscibility: the Flory–Huggins χ from mixing energies (ADR-0042; user 2026-12-12).

* **Intermolecular energy at the bulk conformations:** every frame of a run's last trajectory stage, from its middle
  on, is rerun here (LAMMPS ``rerun``) once whole and once per molecule alone in the same box, the others deleted.
  E_inter = E_total − Σ E_molecule alone. Each chain keeps its conformation, so its intrachain energy (with its own
  periodic images) cancels exactly; the tail correction of the whole box minus each molecule's own is the
  intermolecular part of it. No gas phase is run.
* **CED** = −⟨E_inter⟩ / ⟨V⟩ (J/cm³) per replica, the SE from block averages of the per-frame ratio; replicas
  combined as everywhere (``analysis.stats.combine``).
* **χ:** Δe_mix = φ_A CED_A + φ_B CED_B − CED_blend; B = Δe_mix / (φ_A φ_B); χ = V_ref B / RT, V_ref = √(v_A v_B) of
  the repeat units' molar volumes from the pure melts (or given). χ_δ = V_ref (δ_A − δ_B)² / RT beside it.
  φ by volume from each species' chain count, chain mass and pure-melt density.
* **Labels:** enthalpic (mixing energy) only, no non-combinatorial entropy; the force field's χ; the blend mixed at
  the start, not equilibrated for phase separation.
"""
from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..analysis import stats

AVOGADRO = 6.02214076e23
KCAL_J = 4184.0
R_J = 8.314462618
CACHE = "inter_energy.json"
VERSION = 1


class ChiError(ValueError):
    pass


# ------------------------------------------------------------------------------------------------- the reruns
def settings_lines(protocol_text: str) -> list[str]:
    """The protocol's settings block (styles, data, parameters), without its velocity and thermo lines."""
    m = re.search(r"^#== settings =+\n(.*?)^#== end settings", protocol_text, re.S | re.M)
    if not m:
        raise ChiError("the job's in.protocol has no MolForge settings block")
    drop = re.compile(r"^\s*(velocity|variable\s+T_init|thermo_style|thermo_modify|thermo)\b")
    return [ln for ln in m.group(1).splitlines() if ln.strip() and not drop.match(ln)]


def trajectory(job: Path) -> Path:
    """The run's last stage trajectory (dump.s<k>.lammpstrj with the highest k)."""
    dumps = sorted(job.glob("dump.s*.lammpstrj"), key=lambda p: int(re.search(r"dump\.s(\d+)", p.name).group(1)))
    if not dumps:
        raise ChiError(f"{job}: no trajectory (dump.s<k>.lammpstrj); the χ reruns need the frames")
    return dumps[-1]


def frame_steps(dump: Path) -> list[int]:
    steps, want = [], False
    with open(dump, "rb") as fh:
        for line in fh:
            if want:
                steps.append(int(line))
                want = False
            elif line.startswith(b"ITEM: TIMESTEP"):
                want = True
    return steps


def molecules(data: Path) -> dict[int, float]:
    """Molecule id -> its mass (amu), from the data file."""
    from ..io.lammps_data import read_data
    s = read_data(data)
    mol = np.asarray(s.atoms["mol"], int)
    m = s.masses()
    return {int(k): float(m[mol == k].sum()) for k in np.unique(mol)}


def rerun_input(settings: list[str], dump: str, first: int, keep: int | None) -> str:
    body = list(settings)
    if keep is not None:
        body += [f"group           mf_keep molecule {keep}", "group           mf_gone subtract all mf_keep",
                 "delete_atoms    group mf_gone bond yes compress no"]
    body += ["thermo_style    custom step pe vol", "thermo_modify   norm no flush yes", "thermo          1",
             f"rerun           {dump} first {first} dump x y z ix iy iz box yes"]
    return "\n".join(body) + "\n"


def inter_energy(job: str | Path, threads: int = 4, from_fraction: float = 0.5, log=None) -> dict:
    """E_total, Σ E_alone and E_inter per frame (kcal/mol) and the volume (Å³), from the reruns of one job folder
    (cached in ``inter_energy.json``; a run with the same frames is not repeated)."""
    from ..engine import lammps as engine
    say = log or (lambda m: None)
    job = Path(job)
    cache = job / CACHE
    dump = trajectory(job)
    steps = frame_steps(dump)
    if len(steps) < 8:
        raise ChiError(f"{dump.name}: {len(steps)} frames; at least 8 are needed")
    first = steps[int(len(steps) * from_fraction)]
    if cache.exists():
        c = json.loads(cache.read_text(encoding="utf-8"))
        if c.get("version") == VERSION and c.get("dump") == dump.name and c.get("first") == first:
            return c
    text = (job / "in.protocol").read_text(encoding="utf-8")
    settings = settings_lines(text)
    data_name = next(ln.split()[1] for ln in settings if ln.startswith("read_data"))
    mols = molecules(job / data_name)
    wd = job / "chi_rerun"
    wd.mkdir(exist_ok=True)
    for f in job.iterdir():                          # the data and parameter files the settings name
        if f.is_file() and any(f.name in ln.split() for ln in settings):
            (wd / f.name).write_bytes(f.read_bytes())

    def energies(keep: int | None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        name = "whole" if keep is None else f"mol{keep}"
        (wd / f"in.{name}").write_text(rerun_input(settings, f"../{dump.name}", first, keep), encoding="utf-8",
                                       newline="\n")
        res = engine.run(wd, f"in.{name}", accel="cpu", threads=threads)
        if res.returncode != 0 or res.errors:
            raise ChiError(f"rerun {name} in {wd} failed: {res.errors[:3] or res.returncode}")
        (wd / "log.lammps").replace(wd / f"log.{name}")
        b = [blk for blk in res.parser.blocks if "PotEng" in blk.columns][-1]
        return b.column("Step"), b.column("PotEng"), b.column("Volume")

    say(f"χ reruns of {job.name}: {sum(1 for s in steps if s >= first)} frames, whole and {len(mols)} molecules alone")
    st, e_tot, vol = energies(None)
    alone = np.zeros_like(e_tot)
    for k in mols:
        s_k, e_k, _ = energies(k)
        if len(s_k) != len(st) or np.any(s_k != st):
            raise ChiError(f"rerun of molecule {k} read other frames than the whole box")
        alone += e_k
    out = {"version": VERSION, "dump": dump.name, "first": first, "steps": st.tolist(), "e_total": e_tot.tolist(),
           "e_alone": alone.tolist(), "e_inter": (e_tot - alone).tolist(), "volume": vol.tolist(),
           "molecules": {str(k): v for k, v in mols.items()}}
    cache.write_text(json.dumps(out), encoding="utf-8")
    return out


# ------------------------------------------------------------------------------------------------- CED and χ
def ced_series(inter: dict) -> np.ndarray:
    """Per-frame −E_inter / V in J/cm³."""
    e = np.asarray(inter["e_inter"]) * KCAL_J / AVOGADRO          # J per box
    v = np.asarray(inter["volume"]) * 1e-24                        # cm³
    return -e / v


@dataclass
class Component:
    """One system's runs: its replicas' CED and density, and its molecules' masses."""
    name: str
    ced: stats.GroupStat
    density: stats.GroupStat                         # g/cm³
    masses: dict[int, float]                         # molecule id -> amu (replica 1's data file)

    @property
    def total_mass(self) -> float:
        return sum(self.masses.values())


def component(name: str, inters: list[dict]) -> Component:
    reps, dens = [], []
    for it in inters:
        c = ced_series(it)
        reps.append(stats.replica_stat(c, np.asarray(it["steps"], float), drop_fraction=0.0))
        mass_g = sum(it["molecules"].values()) / AVOGADRO
        d = mass_g / (np.asarray(it["volume"]) * 1e-24)
        dens.append(stats.replica_stat(d, np.asarray(it["steps"], float), drop_fraction=0.0))
    return Component(name, stats.combine(reps), stats.combine(dens),
                     {int(k): float(v) for k, v in inters[0]["molecules"].items()})


def species_counts(blend: Component, a: Component, b: Component, tol: float = 1.0) -> tuple[int, int]:
    """How many of the blend's molecules are A's chains and how many B's, by mass (homopolymer chains of one length
    per component)."""
    ma, mb = np.mean(list(a.masses.values())), np.mean(list(b.masses.values()))
    na = nb = 0
    for m in blend.masses.values():
        if abs(m - ma) <= tol:
            na += 1
        elif abs(m - mb) <= tol:
            nb += 1
        else:
            raise ChiError(f"a molecule of {blend.name} ({m:.1f} amu) is neither {a.name}'s chain ({ma:.1f}) nor "
                           f"{b.name}'s ({mb:.1f})")
    if not na or not nb:
        raise ChiError(f"{blend.name} is not a blend of {a.name} and {b.name}")
    return na, nb


def chi(a: Component, b: Component, blend: Component, T: float, unit_mass: tuple[float, float],
        v_ref: float | None = None) -> dict:
    """χ of one blend against its two pure components. ``unit_mass``: the repeat units' molar masses (g/mol)."""
    na, nb = species_counts(blend, a, b)
    ma, mb = np.mean(list(a.masses.values())), np.mean(list(b.masses.values()))
    va, vb = na * ma / a.density.mean, nb * mb / b.density.mean        # cm³/mol of chains (per mole of box)
    phi_a = va / (va + vb)
    phi_b = 1.0 - phi_a
    de = phi_a * a.ced.mean + phi_b * b.ced.mean - blend.ced.mean
    de_se = math.sqrt((phi_a * a.ced.se) ** 2 + (phi_b * b.ced.se) ** 2 + blend.ced.se ** 2)
    bb, bb_se = de / (phi_a * phi_b), de_se / (phi_a * phi_b)
    vu_a, vu_b = unit_mass[0] / a.density.mean, unit_mass[1] / b.density.mean
    vr = v_ref if v_ref else math.sqrt(vu_a * vu_b)
    rt = R_J * T
    x, x_se = vr * bb / rt, vr * bb_se / rt
    da, db = math.sqrt(a.ced.mean), math.sqrt(b.ced.mean)
    dda = a.ced.se / (2 * da) if a.ced.se == a.ced.se else float("nan")
    ddb = b.ced.se / (2 * db) if b.ced.se == b.ced.se else float("nan")
    xd = vr * (da - db) ** 2 / rt
    xd_se = vr * 2 * abs(da - db) * math.sqrt(dda ** 2 + ddb ** 2) / rt
    n_a_units = round(ma / unit_mass[0])
    n_b_units = round(mb / unit_mass[1])
    chi_c = 0.5 * (1 / math.sqrt(n_a_units * vu_a / vr) + 1 / math.sqrt(n_b_units * vu_b / vr)) ** 2
    return {"blend": blend.name, "n_a": na, "n_b": nb, "phi_a": phi_a, "phi_b": phi_b,
            "ced_blend": blend.ced.mean, "ced_blend_se": blend.ced.se, "delta_e_mix_J_cm3": de,
            "delta_e_mix_se": de_se, "B_J_cm3": bb, "B_se": bb_se, "v_ref_cm3_mol": vr,
            "v_ref_given": bool(v_ref), "T_K": T, "chi": x, "chi_se": x_se,
            "resolved": abs(x) > 2 * x_se, "chi_delta": xd, "chi_delta_se": xd_se, "chi_c": chi_c,
            "above_chi_c": x - 2 * x_se > chi_c}


def chi_delta(a: Component, b: Component, T: float, unit_mass: tuple[float, float],
              v_ref: float | None = None) -> dict:
    """χ from the two pure melts' solubility parameters alone, χ_δ = V_ref (δ_A − δ_B)² / RT: no blend run. Always
    ≥ 0 and enthalpic only (blind to specific interactions); the input DPD needs, for example."""
    vu_a, vu_b = unit_mass[0] / a.density.mean, unit_mass[1] / b.density.mean
    vr = v_ref if v_ref else math.sqrt(vu_a * vu_b)
    rt = R_J * T
    da, db = math.sqrt(a.ced.mean), math.sqrt(b.ced.mean)
    dda = a.ced.se / (2 * da) if a.ced.se == a.ced.se else float("nan")
    ddb = b.ced.se / (2 * db) if b.ced.se == b.ced.se else float("nan")
    xd = vr * (da - db) ** 2 / rt
    xd_se = vr * 2 * abs(da - db) * math.sqrt(dda ** 2 + ddb ** 2) / rt
    return {"T_K": T, "v_ref_cm3_mol": vr, "v_ref_given": bool(v_ref), "delta_a": da, "delta_a_se": dda,
            "delta_b": db, "delta_b_se": ddb, "chi_delta": xd, "chi_delta_se": xd_se}


def predict(a: Component, b: Component, phi_a: float, T: float, unit_mass: tuple[float, float],
            v_ref: float | None = None, replicas: int = 3, target: float = 0.03) -> dict:
    """The SE of χ a blend at volume fraction ``phi_a`` would give with ``replicas`` replicas, from the two pure melts
    alone (ADR-0042 §3: before any blend is built or exported).

    The blend's replica-to-replica SD of the CED is taken as the volume-weighted mean of the pure melts' SDs (the
    blend was not run; the PS/PnBA blends' came out 1.6 (50 %) and 2.4 (25 %) times this). SE(Δe_mix) adds the
    three in quadrature;
    SE(χ) = V_ref SE(Δe_mix) / (φ_A φ_B RT). ``replicas_needed``: replicas of each of the three systems for
    |``target``| > 2 SE(χ), with the SDs as measured."""
    if not 0.0 < phi_a < 1.0:
        raise ChiError(f"φ_A must lie between 0 and 1, not {phi_a}")
    if a.ced.n < 2 or b.ced.n < 2:
        raise ChiError("the prediction needs at least two replicas of each pure melt (their scatter is the input)")
    phi_b = 1.0 - phi_a
    sd_a, sd_b = a.ced.se * math.sqrt(a.ced.n), b.ced.se * math.sqrt(b.ced.n)
    sd_bl = phi_a * sd_a + phi_b * sd_b
    de_se = math.sqrt((phi_a * a.ced.se) ** 2 + (phi_b * b.ced.se) ** 2 + sd_bl ** 2 / replicas)
    vu_a, vu_b = unit_mass[0] / a.density.mean, unit_mass[1] / b.density.mean
    vr = v_ref if v_ref else math.sqrt(vu_a * vu_b)
    k = vr / (R_J * T * phi_a * phi_b)                         # χ per J/cm³ of Δe_mix
    se = k * de_se
    per_rep = math.sqrt((phi_a * sd_a) ** 2 + (phi_b * sd_b) ** 2 + sd_bl ** 2)
    need = math.ceil((2 * k * per_rep / abs(target)) ** 2) if target else None
    return {"phi_a": phi_a, "replicas": replicas, "T_K": T, "v_ref_cm3_mol": vr, "ced_sd_a": sd_a, "ced_sd_b": sd_b,
            "ced_sd_blend_assumed": sd_bl, "delta_e_mix_se": de_se, "chi_se": se, "target": target,
            "smallest_resolved_chi": 2 * se, "resolves_target": bool(target) and abs(target) > 2 * se,
            "replicas_needed": need, "delta_e_mix_at_target_J_cm3": abs(target) * phi_a * phi_b * R_J * T / vr}


def predict_report(a: Component, b: Component, p: dict) -> str:
    verdict = (f"resolves χ = {p['target']:g}" if p["resolves_target"] else
               f"does not resolve χ = {p['target']:g}: about {p['replicas_needed']:,} replicas of each of the three "
               f"systems would, at this box size")
    return (f"pure {a.name}: CED {a.ced.mean:.2f} ± {a.ced.se:.2f} J/cm³ (SD between replicas {p['ced_sd_a']:.2f}, "
            f"{a.ced.n} replicas); pure {b.name}: CED {b.ced.mean:.2f} ± {b.ced.se:.2f} J/cm³ (SD "
            f"{p['ced_sd_b']:.2f}, {b.ced.n} replicas)\n"
            f"blend at φ_{a.name} {p['phi_a']:.2f}, {p['replicas']} replicas, {p['T_K']:g} K, V_ref "
            f"{p['v_ref_cm3_mol']:.1f} cm³/mol: SE(Δe_mix) ≈ {p['delta_e_mix_se']:.2f} J/cm³, SE(χ) ≈ "
            f"{p['chi_se']:.3f}; the smallest χ it resolves (2 SE) ≈ {p['smallest_resolved_chi']:.3f}. "
            f"χ = {p['target']:g} is a mixing energy of {p['delta_e_mix_at_target_J_cm3']:.2f} J/cm³ here, so this "
            f"{verdict}.\n"
            "The blend's scatter is assumed from the pure melts' (it was not run). In the PS/PnBA blends it was "
            "1.6 (50 %) and 2.4 (25 %) times larger, so treat the SE as a lower bound.")


def report(a: Component, b: Component, rows: list[dict]) -> str:
    out = [f"pure {a.name}: CED {a.ced.mean:.2f} ± {a.ced.se:.2f} J/cm³, δ {math.sqrt(a.ced.mean):.3f} MPa^½, "
           f"ρ {a.density.mean:.4f} ± {a.density.se:.4f} g/cm³ ({a.ced.n} replicas)",
           f"pure {b.name}: CED {b.ced.mean:.2f} ± {b.ced.se:.2f} J/cm³, δ {math.sqrt(b.ced.mean):.3f} MPa^½, "
           f"ρ {b.density.mean:.4f} ± {b.density.se:.4f} g/cm³ ({b.ced.n} replicas)"]
    for r in rows:
        verdict = ("resolved" if r["resolved"] else "not resolved (|χ| < 2 SE)")
        out.append(f"{r['blend']}: φ_{a.name} {r['phi_a']:.3f} ({r['n_a']} + {r['n_b']} chains); CED "
                   f"{r['ced_blend']:.2f} ± {r['ced_blend_se']:.2f} J/cm³; Δe_mix {r['delta_e_mix_J_cm3']:+.3f} ± "
                   f"{r['delta_e_mix_se']:.3f} J/cm³; B {r['B_J_cm3']:+.3f} ± {r['B_se']:.3f} J/cm³; "
                   f"χ {r['chi']:+.4f} ± {r['chi_se']:.4f} ({verdict}) at V_ref {r['v_ref_cm3_mol']:.1f} cm³/mol, "
                   f"{r['T_K']:g} K; χ from δ {r['chi_delta']:.4f} ± {r['chi_delta_se']:.4f}; χ_c {r['chi_c']:.4f}")
    out.append("Enthalpic (mixing energy) only: no non-combinatorial entropy. The force field's χ. Each blend was "
               "mixed at the start and not equilibrated for phase separation.")
    return "\n".join(out)


# ------------------------------------------------------------------------------------------------- projects
def project_runs(root: str | Path, group: str | None = None) -> tuple[str, list[Path]]:
    """A project's replica group (the newest whose jobs have a trajectory, or ``group``) and its run folders: a
    cluster job's results/<job>/, or a run on this PC's own job folder."""
    from ..project import Project
    proj = Project.open(Path(root))
    rows = {r["id"]: r for r in proj.jobs()}
    for g in proj.groups():
        if group and g["id"] != group:
            continue
        jobs = [j for j in proj.group(g["id"])["jobs"] if j.get("status") != "cancelled"]
        have = []
        for j in jobs:
            cands = [proj.path("results", j["id"])]
            if j["id"] in rows:
                cands.append(Path(proj.job_dir(rows[j["id"]])))
            f = next((c for c in cands if c.is_dir() and any(c.glob("dump.s*.lammpstrj"))), None)
            if f is not None:
                have.append(f)
        if have:
            return g["id"], have
    raise ChiError(f"{root}: no replica group {group + ' ' if group else ''}with a trajectory (a run here, or "
                   "results/<job>/ copied back from a cluster)")


def unit_mass(root: str | Path) -> float:
    """The repeat unit's molar mass (g/mol) of a homopolymer project built by the copolymer or polymer builder."""
    root = Path(root)
    seq = root / "system" / "sequence.json"
    if seq.is_file():
        from ..build import copolymer as cp
        d = json.loads(seq.read_text(encoding="utf-8"))
        used = {m for c in d["chains"] for m in c["sequence"].split("-")}
        if len(used) != 1:
            raise ChiError(f"{root.name} is not a homopolymer ({sorted(used)}); give the repeat unit's mass")
        t = cp.template(d["spec"]["monomers"][used.pop()])
        return float(sum(t.mol.GetAtomWithIdx(i).GetMass() for i in t.kept()))
    raise ChiError(f"{root.name}: no system/sequence.json to find its repeat unit; give the repeat unit's mass")


def run_temperature(job: Path) -> float:
    """The temperature of the run's last stage (its ``s<k>_T_stop``)."""
    vals = re.findall(r"^variable\s+s\d+_T_stop\s+equal\s+([0-9.eE+-]+)", (job / "in.protocol").read_text(
        encoding="utf-8"), re.M)
    if not vals:
        raise ChiError(f"{job}: no stage temperature in in.protocol; give --temperature")
    return float(vals[-1])
