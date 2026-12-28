"""Liquid validation (ADR-0028 §7): the density and the heat of vaporisation of a liquid against measured values,
each with its source. The charge benchmark's analysis (docs/benchmark.md) is this module's.

* **Jobs**: the protocol ``liquid_validation`` (minimise, NVT, NPT until the density settles, production) in a
  bundle; the gas phase, one molecule without a periodic box, runs here (:func:`run_gas_here`, the benchmark's
  ``run_gas_local``; user decision 2026-11-18).
* **Per run**: the density and ⟨E_pot⟩/N of the production (the whole window: the end of the equilibration was
  detected; the standard 25 % drop is reported beside it), ⟨E_pot,gas⟩ of the matching gas run, and
  ΔHvap = ⟨E_pot,gas⟩ − ⟨E_pot,liq⟩/N + RT, **raw**.
* **Group**: mean ± SE over replicas, the deviation and z = (sim − exp) / √(SE² + u²) against the reference, the
  polarisation-corrected ΔHvap beside the raw one where ``scripts/polarisation_correction.py`` has written its
  inputs, and the replicas that reached the NPT cap without settling.
* **References**: the seven benchmark liquids (``core.benchmark.EXPERIMENT``), else the project's
  ``system/references.json`` entry ``liquid``. A value without a source is never compared against.

Reference case: the seven liquids' stored task folders reproduce docs/benchmark.md (tests/test_liquid_validation).
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import stats
from ..protocol.properties import LiquidValidation
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule

KCAL_TO_KJ = 4.184
R_KCAL = 8.314462618 / 4184.0          # kcal/(mol K): R exact in the 2019 SI; LAMMPS real units use 4184 J/kcal
Z_AGREES = 2.0                          # the three-outcome rule's 2 SE (user rule, 2026-11-24)


# --------------------------------------------------------------------------- the reference
def reference(liquid: str, project=None) -> dict | None:
    """``{"name", "T", "rho", "rho_u", "rho_source", "dhvap", "dhvap_T", "dhvap_u", "dhvap_source"}`` (g/cm³, kJ/mol;
    ``*_u`` None when the source states none): one of the benchmark's liquids, else the project's own
    (``system/references.json`` key ``liquid``), else None."""
    from ..benchmark import EXPERIMENT
    liq = EXPERIMENT.get(liquid)
    if liq is not None:
        d0, h0 = liq.density[0], liq.dhvap[0]
        return {"key": liq.key, "name": liq.name, "T": liq.T, "rho": liq.rho_ref(),
                "rho_u": d0.uncertainty / 1000.0 if d0.uncertainty is not None else None,
                "rho_u_basis": getattr(d0, "uncertainty_basis", "") or ("stated by the first source" if
                                                                         d0.uncertainty is not None else ""),
                "rho_source": "; ".join(r.source for r in liq.density), "rho_sources": len(liq.density),
                "dhvap": h0.value, "dhvap_T": h0.T, "dhvap_u": h0.uncertainty, "dhvap_source": h0.source}
    if project is not None:
        from ..protocol import references
        r = references.get(project, "liquid")
        if r and r.get("source"):
            return {"key": liquid or r.get("name", ""), "name": r.get("name", liquid), "T": r.get("T_K"),
                    "rho": r.get("density_g_cm3"), "rho_u": r.get("density_u"), "rho_u_basis": "",
                    "rho_source": r.get("density_source") or r["source"], "rho_sources": 1,
                    "dhvap": r.get("dhvap_kJ_mol"), "dhvap_T": r.get("dhvap_T_K") or r.get("T_K"),
                    "dhvap_u": r.get("dhvap_u"), "dhvap_source": r.get("dhvap_source") or r["source"]}
    return None


# --------------------------------------------------------------------------- one run
def _blocks(log_text: str):
    from ..io.lammps_log import LogParser
    p = LogParser()
    for ln in log_text.splitlines():
        p.feed(ln)
    return p


def gas_result(log_file: Path) -> dict | None:
    """<E_pot> of a finished gas-phase run (kcal/mol), its block SE, how long it sampled."""
    if not log_file.exists() or "MOLFORGE_GAS_DONE" not in log_file.read_text(errors="replace"):
        return None
    text = log_file.read_text(encoding="utf-8", errors="replace")
    gp = _blocks(text)
    g = [b for b in gp.blocks if b.kind == "md" and "PotEng" in b.columns][-1]
    gt = g.column("Time") / 1000.0
    eg = stats.replica_stat(g.column("PotEng"), gt, drop_fraction=0.0)
    out = {"e_gas": eg.to_dict(), "sampled_ps": float(gt[-1] - gt[0]),
           "temperature_mean": float(np.mean(g.column("Temp"))), "log": str(log_file)}
    # LAMMPS's Temp divides by 3N-3 (the centre-of-mass momentum is removed from the count), but the Langevin
    # thermostat acts on all 3N degrees of freedom, so Temp reads high by 3N/(3N-3) (methanol x1.2). Only E_pot
    # enters dHvap. The thermostat temperature, recovered from Temp:
    m = re.search(r"^\s*(\d+) atoms\s*$", text, re.M)
    if m and int(m.group(1)) > 1:
        n = int(m.group(1))
        out["temperature_thermostat"] = out["temperature_mean"] * (3 * n - 3) / (3 * n)
    return out


def gas_dir(root: Path, liquid: str, replica: int) -> Path:
    return Path(root) / f"{liquid}_r{replica}"


def gas_candidates(folder: Path, liquid: str, replica, gas_root: str | Path = "") -> list[Path]:
    """Where a run's gas phase may be: its own ``log.gas``, then ``<gas_root>/<liquid>_r<k>/log.gas``, then the
    project's ``results/gas_local`` beside the run's folder (the benchmark's layout)."""
    folder = Path(folder)
    out = [folder / "log.gas"]
    roots = [Path(gas_root)] if gas_root else []
    roots += [folder.parent / "gas_local", folder.parent.parent / "gas_local"]
    if liquid and replica is not None:
        out += [gas_dir(r, liquid, int(replica)) / "log.gas" for r in roots]
    return out


def molecules_in(folder: Path) -> int | None:
    """The molecule count of the data file the run's input reads (distinct molecule IDs)."""
    from ..io.lammps_data import read_data
    folder = Path(folder)
    for f in (folder / "in.protocol",):
        if f.exists():
            m = re.search(r"^\s*read_data\s+(\S+)", f.read_text(encoding="utf-8", errors="replace"), re.M)
            if m and (folder / m.group(1)).exists():
                s = read_data(folder / m.group(1))
                return int(len(np.unique(s.atoms["mol"]))) if "mol" in s.atoms and s.n_atoms else None
    return None


def liquid_job(folder: Path, run: dict, analysis: dict | None = None, gas_root: str | Path = "") -> dict:
    """One run folder: the density and E_pot,liq of its production, E_pot,gas of its gas run, ΔHvap.
    ``run``: T, n_molecules, liquid, replica (a benchmark task's ``task.json``, or the protocol's settings)."""
    folder = Path(folder)
    a = analysis or {}
    drop = float(a.get("drop_fraction", 0.0))
    out = {"kind": "liquid", "task": dict(run), "problems": []}
    ex = folder / ".molforge_exit"
    out["exit"] = ex.read_text().strip() if ex.exists() else None
    gex = folder / ".molforge_gas_exit"
    out["gas_exit"] = gex.read_text().strip() if gex.exists() else None
    log = folder / "log.lammps"
    if not log.exists():
        out["problems"].append("no log.lammps")
        return out
    lt = log.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"MOLFORGE_EQUILIBRATED step (\d+) time_ps ([\d.eE+-]+)", lt)
    # LAMMPS real units: $(time) is in fs, counted from the start of NPT (reset_timestep after NVT). The marker
    # says time_ps for bundles already exported; the value is converted here.
    out["equilibrated_at_ps"] = float(m.group(2)) / 1000.0 if m else None
    out["equilibration_converged"] = "MOLFORGE_EQUIL_NOT_CONVERGED" not in lt and m is not None
    out["equilibration_blocks"] = [float(x) for x in re.findall(r"MOLFORGE_EQUIL_BLOCK step \d+ density \S+ previous "
                                                                r"\S+ drift (\S+)", lt)]
    if "MOLFORGE_PRODUCTION_DONE" not in lt:
        out["problems"].append("the production run did not finish")
        return out
    p = _blocks(lt)
    md = [b for b in p.blocks if b.kind == "md" and "Density" in b.columns]
    prod = md[-1]
    t = prod.column("Time") / 1000.0
    rho, pe = prod.column("Density"), prod.column("PotEng")
    n_mol = int(run.get("n_molecules") or 0) or molecules_in(folder)
    if not n_mol:
        out["problems"].append("the molecule count is unknown (n_molecules, or a data file with molecule IDs)")
        return out
    out["n_molecules"] = n_mol
    out["production_ps"] = float(t[-1] - t[0])
    used = {"density": stats.replica_stat(rho, t, drop_fraction=drop),
            "e_liq_per_molecule": stats.replica_stat(pe / n_mol, t, drop_fraction=drop)}
    rule = {"density": stats.replica_stat(rho, t), "e_liq_per_molecule": stats.replica_stat(pe / n_mol, t)}
    out["liquid"] = {k: v.to_dict() for k, v in used.items()}
    out["liquid_drop25"] = {k: v.to_dict() for k, v in rule.items()}
    out["production_density_slope_per_ns"] = float(np.polyfit(t, rho, 1)[0] * 1000.0)
    liquid, rep = run.get("liquid", ""), run.get("replica")
    gas = next((g for g in (gas_result(c) for c in gas_candidates(folder, liquid, rep, gas_root or a.get("gas_dir", "")))
                if g is not None), None)
    if gas is not None:
        out["gas"] = gas
        eg = stats.ReplicaStat(**{**gas["e_gas"], "window": tuple(gas["e_gas"]["window"])})
        rt = R_KCAL * float(run["T"])
        el = used["e_liq_per_molecule"]
        dh = eg.mean - el.mean + rt
        se = float(np.hypot(eg.se, el.se))
        out["dhvap_kcal"] = {"mean": dh, "se": se, "RT": rt}
        out["dhvap_kj"] = {"mean": dh * KCAL_TO_KJ, "se": se * KCAL_TO_KJ}
    else:
        out["problems"].append("the gas-phase run did not finish")
    so = ([folder / "screen.liquid"] if (folder / "screen.liquid").exists() else []) + \
        (sorted(folder.parent.glob(f"slurm-*_{run['index']}.out")) if run.get("index") is not None else [])
    txt = "\n".join(s.read_text(errors="replace") for s in so) + lt
    dev = re.search(r"^Device \d+: (.+)$", txt, re.M)
    gpu_prec = (re.search(r"\((\w+) Precision\)", dev.group(1)).group(1).lower()
                if dev and "Precision" in dev.group(1) else None)
    accel = sorted(set(re.findall(r"- Using acceleration for (\S+?):", txt)))
    out["provenance"] = {"device": dev.group(1).strip() if dev else None, "gpu_precision": gpu_prec,
                         "accelerated_styles": accel,
                         "precision": (f"{gpu_prec} (GPU package)" if gpu_prec else
                                       "double (CPU, no GPU package)" if not dev and not accel else "unknown")}
    return out


# --------------------------------------------------------------------------- the group
def _z(sim: float, se: float, ref: float, u: float | None) -> float:
    return (sim - ref) / float(np.hypot(se, u or 0.0))


def polarisation_rows(path: str | Path) -> dict:
    """``liquids`` of a ``scripts/polarisation_correction.py`` result: key -> row with ``E_pol_kJ`` [value, SE]."""
    p = Path(path)
    return json.loads(p.read_text(encoding="utf-8")).get("liquids", {}) if p.is_file() else {}


def liquid_group(results: list[dict], ref: dict | None, polarisation: dict | None = None) -> dict:
    """The replicas of one liquid: mean ± SE, against the reference. The keys of the charge benchmark's row
    (``core.benchmark.summarise``) and the module's comparison."""
    task0 = results[0]["task"] if results else {}
    ok = [t for t in results if "liquid" in t]
    row = {"property": "liquid", "liquid": task0.get("liquid", ""),
           "name": (ref or {}).get("name") or task0.get("liquid", ""), "T": float(task0.get("T", float("nan"))),
           "replicas": len(results), "completed": len(ok),
           "problems": sorted({p for t in results for p in t["problems"]}),
           "equilibrated_at_ps": [t.get("equilibrated_at_ps") for t in results],
           # a benchmark task carries its replica in task.json; a protocol run's is on the result itself
           "not_settled_replicas": [int(t["task"].get("replica") or t.get("replica") or k + 1)
                                    for k, t in enumerate(results)
                                    if "liquid" in t and not t.get("equilibration_converged")],
           "gpu_precision": sorted({t.get("provenance", {}).get("gpu_precision") or "?" for t in ok}),
           "precision": sorted({t.get("provenance", {}).get("precision") or "?" for t in ok}),
           "polarisation_correction": "none (raw ΔHvap)"}
    if ref:
        row.update({"rho_exp": ref["rho"], "dhvap_exp": ref["dhvap"], "dhvap_exp_T": ref["dhvap_T"],
                    "reference": ref})
    dens = [stats.ReplicaStat(**{**t["liquid"]["density"], "window": tuple(t["liquid"]["density"]["window"])})
            for t in ok]
    if dens:
        g = stats.combine(dens)
        row["density"] = {"mean": g.mean, "se": g.se, "per_replica": [d.mean for d in dens]}
        if ref and ref.get("rho"):
            row["density"]["deviation_percent"] = 100 * (g.mean - ref["rho"]) / ref["rho"]
            row["density"]["z"] = _z(g.mean, g.se, ref["rho"], ref.get("rho_u"))
    dhs = [t["dhvap_kj"] for t in ok if "dhvap_kj" in t]
    if dhs:
        vals = np.array([d["mean"] for d in dhs])
        se_b = float(vals.std(ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else float(dhs[0]["se"])
        se_p = float(np.sqrt(sum(d["se"] ** 2 for d in dhs)) / len(dhs))
        mean, se = float(vals.mean()), max(se_b, se_p)
        row["dhvap"] = {"mean": mean, "se": se, "per_replica": vals.tolist()}
        if ref and ref.get("dhvap"):
            row["dhvap"]["deviation_percent"] = 100 * (mean - ref["dhvap"]) / ref["dhvap"]
            row["dhvap"]["z"] = _z(mean, se, ref["dhvap"], ref.get("dhvap_u"))
        egs = [t["gas"]["e_gas"] for t in ok if "gas" in t]
        if egs:                       # as ΔHvap: the larger of the replicas' scatter and their own block SEs
            v = np.array([e["mean"] for e in egs])
            s_b = float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else float(egs[0]["se"])
            s_p = float(np.sqrt(sum(e["se"] ** 2 for e in egs)) / len(egs))
            row["e_gas_kcal"] = {"mean": float(v.mean()), "se": max(s_b, s_p)}
        pol = (polarisation or {}).get(row["liquid"])
        if pol and pol.get("E_pol_kJ"):
            e, e_se = float(pol["E_pol_kJ"][0]), float(pol["E_pol_kJ"][1])
            c = {"mean": mean - e, "se": float(np.hypot(se, e_se)), "E_pol_kJ": [e, e_se]}
            if ref and ref.get("dhvap"):
                c["deviation_percent"] = 100 * (c["mean"] - ref["dhvap"]) / ref["dhvap"]
            row["dhvap_polarisation_corrected"] = c
            row["polarisation_correction"] = ("E_pol = (μ_liq − μ_gas)² / (2α) (Berendsen, Grigera & Straatsma "
                                              "1987), reported beside the raw ΔHvap")
    row["text"] = _text(row)
    return row


def _text(row: dict) -> str:
    bits = [f"{row['name']} at {row['T']:g} K, {row['completed']} of {row['replicas']} replicas"]
    d, h = row.get("density"), row.get("dhvap")
    if d:
        bits.append(f"density {d['mean']:.4f} ± {d['se']:.4f} g/cm³" + (
            f" ({d['deviation_percent']:+.2f} %, z {d['z']:+.0f})" if "z" in d else ""))
    if h:
        bits.append(f"ΔHvap {h['mean']:.2f} ± {h['se']:.2f} kJ/mol raw" + (
            f" ({h['deviation_percent']:+.1f} %, z {h['z']:+.0f})" if "z" in h else ""))
        t_exp = row.get("dhvap_exp_T")
        if "z" in h and t_exp and abs(float(t_exp) - row["T"]) > 2.0:
            bits.append(f"the measured ΔHvap is at {float(t_exp):g} K, not {row['T']:g} K: ΔHvap falls as T rises, "
                        "so the comparison is approximate")
    return "; ".join(bits)


def _outcome(z: float) -> str:
    return "agrees" if abs(z) <= Z_AGREES else "differs"


# --------------------------------------------------------------------------- the gas phase, here
def run_gas_here(molecules: dict, root: Path, T: dict | float | None = None, replicas: int = 3, threads: int = 1,
                 base_seed: int = 4928459, log=None) -> dict:
    """The gas phase of each liquid's replicas on this computer: one molecule, no periodic box, every pair computed,
    Langevin thermostat (``core.benchmark.gas_input``). ``molecules``: key -> typed, charged ``System``; ``T``: K,
    per key or for all (default: the benchmark liquid's temperature). Replica k gets the seed the benchmark's
    ``plan`` gives it, so the seven liquids' runs are the same. A finished run is not repeated. Writes
    ``root/<key>_r<k>/log.gas``; returns {(key, k): gas_result}."""
    from .. import benchmark as bm
    from ..engine import lammps as engine
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    say = log or (lambda m: None)
    seeds = stats.replica_seeds(base_seed, replicas)
    out = {}
    for key, mol in molecules.items():
        temp = T.get(key) if isinstance(T, dict) else T
        if temp is None:
            temp = bm.EXPERIMENT[key].T
        for r in range(replicas):
            d = gas_dir(root, key, r + 1)
            done = gas_result(d / "log.gas")
            if done is None:
                d.mkdir(parents=True, exist_ok=True)
                write_data(bm._gas_system(mol), d / "data.gas", "full")
                write_params(mol, d / "ff.params")
                (d / "in.gas").write_text(bm.gas_input(mol, float(temp), int(seeds[r]) + 101), encoding="utf-8",
                                          newline="\n")
                res = engine.run(d, "in.gas", accel="cpu", threads=threads)
                if res.returncode != 0 or res.errors:
                    raise RuntimeError(f"gas run {d} failed: {res.errors[:3] or res.returncode}")
                if (d / "log.lammps").exists():                     # engine.run names the log log.lammps
                    (d / "log.lammps").replace(d / "log.gas")
                done = gas_result(d / "log.gas")
                if done is None:
                    raise RuntimeError(f"gas run {d} ended without MOLFORGE_GAS_DONE in its log")
                say(f"gas {key} replica {r + 1}: <E_pot> {done['e_gas']['mean']:.4f} ± {done['e_gas']['se']:.4f} "
                    f"kcal/mol over {done['sampled_ps']:.0f} ps")
            out[(key, r + 1)] = done
    return out


# --------------------------------------------------------------------------- the gas phase from the window
GAS_FOLDER = ("jobs", "gas_local")            # beside the project's job folders: gas_candidates looks there


def gas_root(project) -> Path:
    """Where the window runs the gas phase: ``jobs/gas_local`` of the project (``<name>_r<k>/log.gas``)."""
    return Path(project.path(*GAS_FOLDER))


def parse_species(text: str) -> dict[str, int]:
    """``name:count,name:count`` -> {name: count}."""
    out = {}
    for part in str(text).split(","):
        m = re.fullmatch(r"\s*([\w.+-]+)\s*:\s*(\d+)\s*", part)
        if not m:
            raise ValueError(f"species {text!r}: write name:count,name:count")
        out[m.group(1)] = int(m.group(2))
    return out


def gas_species(values: dict) -> dict[str, int | None]:
    """The gas phases a liquid or mixture protocol's settings name: {name: count in the box (None for a pure
    liquid)}."""
    text = str(values.get("species") or "").strip()
    if text:
        return parse_species(text)
    name = str(values.get("liquid") or "").strip()
    if not name:
        raise ValueError("name the liquid in the settings (liquid): its gas phase is stored as <liquid>_r<k>")
    return {name: None}


def gas_molecules(box, values: dict) -> dict:
    """One molecule of each species named by ``values``, cut from the packed ``box`` with its types and charges:
    species in the box's packing order, a mixture's counts checked against the box's."""
    counts = list(((box.meta or {}).get("packing") or {}).get("counts", {}).items())
    if not counts:
        raise ValueError(f"{box.name} has no packing record: the gas phase needs the packed box's molecules")
    want = gas_species(values)
    if len(want) != len(counts):
        raise ValueError(f"the settings name {len(want)} species ({', '.join(want)}); the box holds {len(counts)} "
                         f"({', '.join(f'{n} × {c}' for n, c in counts)})" +
                         ("; give the mixture's species as name:count,..." if len(want) == 1 else ""))
    ids = box.molecule_ids()
    first = {}
    for i, m in enumerate(ids):
        first.setdefault(int(m), i)
    order = sorted(first, key=first.get)
    out, start = {}, 0
    for (name, n_set), (packed, n_box) in zip(want.items(), counts):
        if n_set is not None and n_set != int(n_box):
            raise ValueError(f"species {name}: {n_set} molecules in the settings; the box packed {n_box} of {packed}")
        mol_id = order[start]
        keep = np.flatnonzero(ids == mol_id)
        s = box.copy()
        s.delete_atoms(np.setdiff1d(np.arange(s.n_atoms), keep))
        s.name = name
        s.cell = None
        out[name] = s
        start += int(n_box)
    return out


def gas_status(root: Path, names, replicas: int) -> list[dict]:
    """Each species' gas runs under ``root``: {name, replica, result (None if not run)}."""
    return [{"name": n, "replica": k, "result": gas_result(gas_dir(root, n, k) / "log.gas")}
            for n in names for k in range(1, replicas + 1)]


# --------------------------------------------------------------------------- the module
class LiquidValidationModule(PropertyModule):
    id = "liquid_validation"
    name = "Liquid validation (density and heat of vaporisation)"
    property = "liquid"
    version = "1"
    protocol = LiquidValidation
    cites = ("lammps",)
    analysis_schema: ClassVar[Schema] = {
        "drop_fraction": (0.0, "", "fraction of the production dropped before averaging (0: the whole window, the "
                                   "equilibration end having been detected; the 25 % drop is reported beside it)"),
        "gas_dir": ("", "", "folder of the gas-phase runs (<liquid>_r<replica>/log.gas); empty: the run's own "
                            "log.gas, else results/gas_local"),
        "polarisation": ("", "", "result of scripts/polarisation_correction.py: the corrected ΔHvap is reported "
                                 "beside the raw one"),
    }

    def default_job(self) -> str:
        return "liquid"

    def run_values(self, record: dict) -> dict:
        """A benchmark task folder's ``task.json`` counts as its settings (the runs from before this module)."""
        return {**super().run_values(record), **(record.get("task") or {})}

    def needs(self, run: dict, job: str) -> list[Need]:
        return [Need("log.lammps", "thermo (density, E_pot) every 1 ps, the equilibration and production markers",
                     "1 ps", "the settle_produce stage"),
                Need("log.gas", "⟨E_pot⟩ of one molecule in the gas phase", "1 ps",
                     "the gas phase, run here (Run Gas Phase Here, or run_gas_here)", optional=True)]

    def analyse_run(self, folder, run, job, analysis):
        return liquid_job(folder, run, analysis, analysis.get("gas_dir", ""))

    def summarise(self, project, results, analysis):
        liquid = (results[0].get("task") or {}).get("liquid", "") if results else ""
        pol = polarisation_rows(analysis["polarisation"]) if analysis.get("polarisation") else None
        if pol is None and project is not None and project.path("analysis", "polarisation.json").is_file():
            pol = polarisation_rows(project.path("analysis", "polarisation.json"))
        return liquid_group(results, reference(liquid, project), pol)

    def values(self, g):
        out = []
        if g.get("density"):
            out.append({"name": "density", "value": g["density"]["mean"], "se": g["density"]["se"], "unit": "g/cm³"})
        if g.get("dhvap"):
            out.append({"name": "ΔHvap (raw)", "value": g["dhvap"]["mean"], "se": g["dhvap"]["se"], "unit": "kJ/mol"})
        if g.get("dhvap_polarisation_corrected"):
            c = g["dhvap_polarisation_corrected"]
            out.append({"name": "ΔHvap (polarisation-corrected)", "value": c["mean"], "se": c["se"], "unit": "kJ/mol"})
        return out

    def checks(self, g):
        out, ref = [], g.get("reference")
        if ref is None:
            out.append({"name": "reference", "outcome": "none",
                        "text": "no reference value with a source (a benchmark liquid, or system/references.json "
                                "key liquid): the values are reported without a comparison"})
        for key, name, unit, exp, src in (("density", "density against the reference", "g/cm³", "rho", "rho_source"),
                                          ("dhvap", "ΔHvap against the reference", "kJ/mol", "dhvap", "dhvap_source")):
            v = g.get(key)
            if ref is None or not v or "z" not in v:
                continue
            u = ref.get(f"{exp}_u")
            out.append({"name": name, "outcome": _outcome(v["z"]),
                        "text": f"{v['mean']:.4g} ± {v['se']:.2g} against {ref[exp]:.4g}"
                                + (f" ± {u:.2g}" if u else " (no uncertainty stated: SE alone)") +
                                f" {unit}, {v['deviation_percent']:+.2f} %, z {v['z']:+.1f} ({ref[src]})"})
        if g.get("not_settled_replicas"):
            out.append({"name": "equilibration", "outcome": "warning",
                        "text": f"replica(s) {g['not_settled_replicas']} reached the NPT cap without settling"})
        if g.get("completed", 0) and not g.get("dhvap"):
            out.append({"name": "gas phase", "outcome": "missing",
                        "text": "no finished gas-phase run: ΔHvap needs one per replica (run here)"})
        return out

    def series(self, r):
        blocks = r.get("equilibration_blocks") or []
        if not blocks:
            return {}
        return {"x": "NPT block", "y": "relative change of the block-mean density", "curves": [
            {"name": "equilibration blocks (settled below the tolerance)", "x": list(range(1, len(blocks) + 1)),
             "y": blocks, "style": "points"}]}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        return float(run["T"]), 1                      # the density: NPT

    def scatter_quantities(self, group):
        out = {}
        d, h = group.get("density"), group.get("dhvap")
        if d and len(d.get("per_replica", [])) > 1:
            out["density"] = {"values": d["per_replica"], "thermal_se": None, "unit": "g/cm³"}
        if h and len(h.get("per_replica", [])) > 1:
            out["dhvap"] = {"values": h["per_replica"], "thermal_se": None, "unit": "kJ/mol"}
        return out

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        """The deviation from experiment the validation is to resolve is not known before the run: the check gives
        the SE of the density and the smallest deviation it could resolve, as a percentage of the reference."""
        d = noise.get("density")
        th = d.se(float(run["prod_ns"]) * 1000.0, atoms) if d else None
        v = fz.verdict("density", "g/cm³", None, "", th, fz.replica_scatter(self.id, "density", atoms), replicas,
                       atoms, cost_su)
        ref = reference(run.get("liquid", ""), project)
        if ref and ref.get("rho"):
            v["text"] += f" That is {100 * v['smallest_resolvable'] / ref['rho']:.2g} % of the reference {ref['rho']:.4g}."
        return [v]

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group.get("T"),
                "molecules": sorted({r.get("n_molecules") for r in results if r.get("n_molecules")}) or None,
                "precision": group.get("precision"), "dHvap": "raw" if not group.get(
                    "dhvap_polarisation_corrected") else "raw and polarisation-corrected"}
