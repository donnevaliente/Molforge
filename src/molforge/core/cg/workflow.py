"""The coarse-graining steps as folders (ADR-0054): ``prepare`` maps an atomistic run and stores its target
distributions; ``ibi`` iterates the potentials in that folder (resumable); ``final`` runs the converged model.

A CG folder holds ``cg.json`` (the mapping, the source files, the settings), ``target.json`` (the atomistic
distributions), ``start.npz`` (the bead positions of the last frame and its box), and ``ibi/`` (the iterations).
"""
from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path

import numpy as np

from . import distributions as D
from . import ibi
from .mapping import BUILT_IN, Mapping, bead_masses, bead_positions, map_atoms


class CGError(ValueError):
    pass


def _source(job: Path, data: Path | None, dump: Path | None):
    from ..analysis.pipeline.sources import DumpSource
    if dump and data:
        return DumpSource(str(dump), data=str(data))
    from ..analysis.pipeline.presets import source_for
    src = source_for(job)
    if src is None or not isinstance(src, DumpSource):
        raise CGError(f"{job}: no trajectory (a dump file) to coarse-grain; give --dump and --data")
    if src.data is None:
        raise CGError(f"{job}: the trajectory has no data file beside it (the bonds are needed)")
    return src


def load_mapping(name_or_file: str) -> Mapping:
    if name_or_file in BUILT_IN:
        return BUILT_IN[name_or_file]
    p = Path(name_or_file)
    if p.exists():
        return Mapping.from_json(json.loads(p.read_text(encoding="utf-8")))
    raise CGError(f"mapping {name_or_file!r}: one of {', '.join(BUILT_IN)} or a mapping .json file")


def _topology(data: Path):
    from ..analysis.pipeline.sources import Topology
    return Topology.from_data(Path(data))


def prepare(job: Path, out: Path, mapping: str, frames: str = ":", rc: float = 15.0, T: float | None = None,
            data: Path | None = None, dump: Path | None = None, exclude_tangled: bool = False, say=print) -> dict:
    """Map the run's frames ``start:stop:every`` and store the targets in ``out``.

    The atomistic run's first frame is checked for tangles (a ring threaded by a bond, a bond stretched far past its
    length: ``build.tangles``). A tangled run is refused: its locked pair gives an RDF peak no real melt has, and IBI
    turns it into an attractive well that pulls beads together in long CG runs (the PS 2:1 model, 2026-12-24).
    ``exclude_tangled`` instead leaves the pairs between the tangled atoms' beads out of the RDFs, and records them."""
    job, out = Path(job), Path(out)
    src = _source(job, data, dump)
    m = load_mapping(mapping)
    topo_aa = _topology(Path(src.root or ".") / src.data if src.root else Path(src.data))
    beads = map_atoms(m, topo_aa.element, topo_aa.bond_pairs, topo_aa.mol)
    masses = topo_aa.masses[topo_aa.type - 1]
    topo = D.topology(beads)
    n = len(src)
    a, b, c = (frames.split(":") + ["", ""])[:3]
    start, stop, every = int(a) if a else 0, int(b) if b else n, int(c) if c else 1
    if start >= min(stop, n):
        raise CGError(f"frames {frames}: the run has {n} frames")
    first = src.frame(0)
    from ..build import tangles
    tg = tangles.find(first.positions, topo_aa.bond_pairs, topo_aa.element, box=first.cell)
    left_out: list[tuple[int, int]] = []
    if tg:
        if not exclude_tangled:
            raise CGError(f"the atomistic run is tangled: {tg.describe()}. Rebuild the system (the builders now embed "
                          "a tangled chain again), or give --exclude-tangled to leave those beads' pairs out of the "
                          "RDFs")
        groups = [set(r) | set(bd) for r, bd in tg.pierced] + [{i, j} for i, j, _ in tg.stretched]
        for g in groups:
            bs = sorted({int(beads.bead_of[a]) for a in g if beads.bead_of[a] >= 0})
            left_out += [(p, q) for k, p in enumerate(bs) for q in bs[k + 1:]]
        left_out = sorted(set(left_out))
        topo.excluded |= set(left_out)
        say(f"tangled atomistic run ({tg.describe()}): {len(left_out)} bead pair(s) left out of the RDFs")
    L0 = np.diag(first.cell.matrix)
    if rc > 0.5 * L0.min():
        raise CGError(f"pair cutoff {rc} Å is more than half the box ({L0.min():.1f} Å): lower --rc")
    from ..analysis.pipeline.presets import timestep_fs
    from .checks import Tracker
    dt_fs = None
    try:
        dt_fs = timestep_fs(job)
    except Exception:
        dt_fs = None
    acc = D.Accumulator(beads, topo, D.Grids(rdf=(0.0, rc, 0.05)))
    track = Tracker(beads)
    last = None
    for i in range(start, min(stop, n), every):
        fr = src.frame(i)
        L = np.diag(fr.cell.matrix).copy()
        x = bead_positions(beads, fr.positions, masses, m.centre, box=L)
        acc.add(x, L)
        t = (fr.timestep or 0) * dt_fs / 1000 if dt_fs else float(fr.attributes.get("time_ps") or i)
        track.add(x, L, t)
        last = (x, L)
    tgt = acc.result()
    out.mkdir(parents=True, exist_ok=True)
    (out / "target.json").write_text(json.dumps(tgt.to_json()), encoding="utf-8")
    aa = track.summary()
    aa["timestep_fs"] = dt_fs
    aa["density_g_cm3"] = float(bead_masses(beads, masses).sum() / tgt.volume * 1.66053906660)
    (out / "aa_checks.json").write_text(json.dumps(aa), encoding="utf-8")
    np.savez(out / "start.npz", x=last[0], L=last[1])
    rec = {"job": str(job), "data": str(Path(src.root or "") / src.data) if src.root else str(src.data),
           "dump": [str(d) for d in src.dump], "frames": f"{start}:{min(stop, n)}:{every}", "frames_used": tgt.frames,
           "mapping": m.to_json(), "rc": rc, "T": T, "beads": beads.n, "counts": beads.counts,
           "bead_masses": {t: float(np.mean(bead_masses(beads, masses)[np.array(beads.types) == t]))
                           for t in beads.type_names()},
           "bonds": len(topo.bonds), "angles": len(topo.angles), "dihedrals": len(topo.dihedrals),
           "volume_A3": tgt.volume, "bead_density_per_A3": beads.n / tgt.volume,
           "tangled": tg.describe() if tg else None, "rdf_pairs_left_out": [list(p) for p in left_out]}
    (out / "cg.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    say(f"{beads.n} beads ({', '.join(f'{k} {v}' for k, v in beads.counts.items())}) from {len(topo_aa.element)} "
        f"atoms; {tgt.frames} frames; mean volume {tgt.volume:.0f} Å³, density {aa['density_g_cm3']:.4f} g/cm³")
    if aa["rg2"]:
        say(f"  chains: Rg {np.sqrt(aa['rg2']):.2f} Å, end-to-end {np.sqrt(aa['ree2']):.2f} Å (bead positions)")
    for kind in ("bonds", "angles"):
        for k, (xx, p) in getattr(tgt, kind).items():
            say(f"  {kind[:-1]} {k}: mean {(xx * p).sum() / p.sum():.3f}")
    return rec


def _load(folder: Path):
    rec = json.loads((folder / "cg.json").read_text(encoding="utf-8"))
    m = Mapping.from_json(rec["mapping"])
    t = _topology(Path(rec["data"]))
    beads = map_atoms(m, t.element, t.bond_pairs, t.mol)
    masses = bead_masses(beads, t.masses[t.type - 1])
    tgt = D.Dist.from_json(json.loads((folder / "target.json").read_text(encoding="utf-8")))
    st = np.load(folder / "start.npz")
    return rec, beads, masses, tgt, st["x"], st["L"]


def run_ibi(folder: Path, s: ibi.Settings, resume: bool = True, say=print, start_from: int | None = None) -> dict:
    """IBI in ``folder/ibi``; with ``resume`` it continues from the last finished iteration. ``start_from`` = N
    goes back to iteration N instead: its measured potentials are run again as iteration N and the later
    iterations' records are dropped (their folders are overwritten as the fit reaches them)."""
    folder = Path(folder)
    rec, beads, masses, tgt, x0, L0 = _load(folder)
    if s.T is None or s.T <= 0:
        if not rec.get("T"):
            raise CGError("the temperature isn't known: give --T")
        s.T = float(rec["T"])
    s.rc = float(rec["rc"])
    if s.fixed_density and not s.s0_target:
        from .saxs import s0_target
        kt = s0_target(folder, say=say)
        s.s0_target = kt["S0"]
        say(f"compressibility target: S_NN {kt['S0']:.4f} ± {kt['S0_se']:.4f} at q {kt['q']:.3f} Å⁻¹"
            + (f" (κ_T {kt['kappa_T_GPa']:.2f} GPa⁻¹)" if kt.get("kappa_T_GPa") else ""))
    work = folder / "ibi"
    first, state = 0, None
    if start_from is not None:
        sf = work / f"it{start_from:03d}" / "state.json"
        if not sf.exists():
            raise CGError(f"{sf} not found: no iteration {start_from} to go back to")
        hp = work / "ibi.json"
        if hp.exists():
            data = json.loads(hp.read_text(encoding="utf-8"))
            data["iterations"] = [h for h in data["iterations"] if h["iteration"] < start_from]
            data.pop("final_iteration", None)
            hp.write_text(json.dumps(data, indent=1), encoding="utf-8")
        state, first = ibi.load_state(sf), start_from
        say(f"going back to iteration {start_from}")
    elif resume and (work / "ibi.json").exists():
        done = json.loads((work / "ibi.json").read_text(encoding="utf-8"))["iterations"]
        if done:
            last = done[-1]["iteration"]
            nxt = work / f"it{last:03d}" / "next_state.json"
            if nxt.exists():
                state, first = ibi.load_state(nxt), last + 1
            else:
                # the update after the last finished iteration wasn't saved as a next state: redo it
                state, first = ibi.load_state(work / f"it{last:03d}" / "state.json"), last
                done = done[:-1]
            say(f"continuing at iteration {first}")
    out = ibi.run(work, beads, tgt, x0, L0, masses, s, grids=D.Grids(rdf=(0.0, s.rc, 0.05)), say=say,
                  state=state, first=first)
    (folder / "ibi_settings.json").write_text(json.dumps(asdict(s), indent=1), encoding="utf-8")
    aa = json.loads((folder / "aa_checks.json").read_text(encoding="utf-8")) if (folder / "aa_checks.json").exists() \
        else {}
    model = {"ensemble": "fixed density" if s.fixed_density else "constant pressure", "T": s.T,
             "density_g_cm3": aa.get("density_g_cm3"), "volume_A3": tgt.volume,
             "matched": ["structure", "S_NN on the lowest k (compressibility)"] if s.fixed_density
             else ["structure", f"pressure {s.p_target_atm:g} atm"],
             "use": "NVT at the atomistic density only (the pressure isn't matched)" if s.fixed_density
             else "NVT or NPT (the compressibility isn't matched: check with cg-saxs --compare)"}
    (folder / "model.json").write_text(json.dumps(model, indent=1), encoding="utf-8")
    return out


def ensemble_of(folder: Path) -> str:
    """'fixed density' or 'constant pressure' for a fitted CG folder (model.json; older folders: their settings)."""
    folder = Path(folder)
    mp = folder / "model.json"
    if mp.exists():
        return json.loads(mp.read_text(encoding="utf-8")).get("ensemble", "constant pressure")
    st = folder / "ibi_settings.json"
    if st.exists() and json.loads(st.read_text(encoding="utf-8")).get("fixed_density"):
        return "fixed density"
    return "constant pressure"


def refuse_npt(folder: Path) -> None:
    """Raise if a run at constant pressure is asked of a fixed-density model (its pressure isn't matched, so its
    density under NPT would be wrong by however far the pressure is off)."""
    if ensemble_of(folder) == "fixed density":
        raise CGError(f"{folder} is a fixed-density model (structure and compressibility matched, not pressure): "
                      "run it at constant volume at the atomistic density, or use the constant-pressure model")


def missing_terms(st: ibi.State, beads, topo) -> list[str]:
    """The interactions this topology uses that a model has no potential for (a model fitted on another
    system: a bead type, bond, angle or dihedral that system didn't have)."""
    types = sorted(set(beads.type_names()))
    need = [f"pair {'-'.join(sorted((a, b)))}" for i, a in enumerate(types) for b in types[i:]]
    have = {f"pair {'-'.join(sorted(k.split('-')))}" for k in st.pair}
    out = [n for n in need if n not in have]
    for kind, keys, d in (("bond", topo.bond_keys, st.bond), ("angle", topo.angle_keys, st.angle)):
        out += [f"{kind} {k}" for k in sorted(set(keys)) if k not in d]
    if st.dihedral:
        out += [f"dihedral {k}" for k in sorted(set(topo.dihedral_keys)) if k not in st.dihedral]
    return out


def final(folder: Path, s: ibi.Settings, run_ps: float = 1000.0, npt_ps: float = 500.0, say=print,
          potentials: Path | None = None) -> dict:
    """The converged model run longer: NVT at the target volume for the structure, chain dimensions and the
    bead MSD (the time-scaling factor against the atomistic run), then NPT at ``p_target_atm`` for the density.

    ``potentials``: another CG folder whose converged model is run on this folder's system instead (a
    transferability test, e.g. potentials fitted on one epoxy network checked on another). Results then go to
    ``<folder>/transfer/<that folder's name>/checks.json``."""
    from .checks import Tracker, time_scaling
    folder = Path(folder)
    rec, beads, masses, tgt, x0, L0 = _load(folder)
    s.T = s.T if s.T and s.T > 0 else float(rec.get("T") or 0)
    if potentials is not None and rec.get("T"):
        s.T = float(rec["T"])      # the system's own temperature, not the one the model was fitted at
    if not s.T:
        raise CGError("the temperature isn't known: give --T")
    s.rc = float(rec["rc"])
    src = Path(potentials) if potentials is not None else folder
    stf = src / "ibi" / "final_state.json"
    if not stf.exists():
        raise CGError(f"{src}: run cg-ibi first (no ibi/final_state.json)")
    st = ibi.load_state(stf)
    topo = D.topology(beads, dihedrals=s.dihedrals)
    if potentials is not None:
        gaps = missing_terms(st, beads, topo)
        if gaps:
            raise CGError(f"the model in {src} has no potential for " + ", ".join(gaps)
                          + f" (used in {folder}); it can't be run on this system")
    base = folder / "final" if potentials is None else folder / "transfer" / src.name
    L = np.full(3, tgt.volume ** (1 / 3))
    x = ibi.start_positions(beads, x0, L0, L)
    out: dict = {"T": s.T, "potentials": str(src)}
    nvt = base / "nvt"
    s_nvt = ibi.Settings(**{**s.__dict__, "run_ps": run_ps, "dump_ps": max(s.dump_ps, 1.0)})
    ibi.write_inputs(nvt, beads, topo, x, L, masses, st, s_nvt)
    say(f"NVT {run_ps:g} ps at the target volume …")
    ibi.run_lammps(nvt, s_nvt)
    cg = ibi.cg_distributions(nvt, beads, topo, D.Grids(rdf=(0.0, s.rc, 0.05)))
    out["scores"] = ibi.report(tgt, cg)
    out["pressure_atm"] = ibi.mean_pressure(nvt)
    tr = Tracker(beads)
    lohi = ibi._box_lo_hi(nvt / "cg.dump")
    Lb = np.array([b - a for a, b in lohi])
    for ts, xx, _ in ibi.read_cg_dump(nvt / "cg.dump"):
        tr.add(xx, Lb, ts * s.dt_fs / 1000)
    cgs = tr.summary()
    aa = json.loads((folder / "aa_checks.json").read_text(encoding="utf-8"))
    out["chains"] = {"rg_aa": np.sqrt(aa["rg2"]) if aa.get("rg2") else None,
                     "rg_cg": np.sqrt(cgs["rg2"]) if cgs.get("rg2") else None,
                     "ree_aa": np.sqrt(aa["ree2"]) if aa.get("ree2") else None,
                     "ree_cg": np.sqrt(cgs["ree2"]) if cgs.get("ree2") else None}
    out["time_scaling"] = time_scaling((aa["msd_t_ps"], aa["msd_A2"]), (cgs["msd_t_ps"], cgs["msd_A2"]))
    try:                                                      # the compressibility, as cg-ibi --kappa sees it
        from .saxs import kappa_from_s0, s0_target, s_lowest
        kt = s0_target(folder, say=say)
        c0 = s_lowest((xx, Lb) for _t, xx, _ in ibi.read_cg_dump(nvt / "cg.dump"))
        n = beads.n / tgt.volume
        out["kappa"] = {"q": c0["q"], "s0_cg": c0["S0"], "s0_cg_se": c0["S0_se"], "s0_aa": kt["S0"],
                        "s0_aa_se": kt["S0_se"], "cg_GPa": kappa_from_s0(c0["S0"], n, s.T),
                        "aa_GPa": kappa_from_s0(kt["S0"], n, s.T)}
    except Exception as e:                                    # a check that can't run is named, not fatal
        say(f"note: no compressibility check ({e})")
    out["msd_cg"] = {"t_ps": cgs["msd_t_ps"], "A2": cgs["msd_A2"]}
    out["msd_aa"] = {"t_ps": aa["msd_t_ps"], "A2": aa["msd_A2"]}
    out["density_aa"] = aa.get("density_g_cm3")
    out["ensemble"] = "fixed density" if s.fixed_density else "constant pressure"
    if s.fixed_density:
        say("a fixed-density model: no NPT run (its pressure at the atomistic volume is the check)")
        out["density_cg"] = None
    else:
        npt = base / "npt"
        s_npt = ibi.Settings(**{**s.__dict__, "run_ps": npt_ps, "dump_ps": max(s.dump_ps, 5.0)})
        ibi.write_inputs(npt, beads, topo, x, L, masses, st, s_npt, npt_atm=s.p_target_atm)
        say(f"NPT {npt_ps:g} ps at {s.p_target_atm:g} atm …")
        ibi.run_lammps(npt, s_npt)
        out["density_cg"] = ibi.mean_density(npt)
    (base / "checks.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out
