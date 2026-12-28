"""Cohesive energy density and the Hildebrand solubility parameter (ADR-0031 §1; user 2026-12-03).

* **Jobs:** liquid validation's (``cohesive_energy`` protocol: minimise, NVT, NPT until the density settles,
  production), and one gas-phase molecule of each species run here (``liquid.run_gas_here``, the same runs ΔHvap uses).
* **Per run:** E_coh = Σᵢ nᵢ⟨E_pot,gas,i⟩ − ⟨E_pot,liq⟩, over the box's molecules; ⟨V⟩ from the box's mass and its
  mean density; CED = E_coh / ⟨V⟩ in J/cm³ (= MPa); δ = √CED in MPa^½. The SE from the block SEs of the liquid's
  energy, each gas run's and the density's.
* **A pure liquid** (``liquid``: its gas phase is ``<liquid>_r<k>``) or **a mixture** (``species``: ``name:count,...``,
  each name's gas phase ``<name>_r<k>``).
* **A crosslinked network is refused** (the protocol): it is one molecule, so CED is not defined for it.
* **Labels:** "raw (no polarisation correction)", and that each gas phase is one isolated molecule at T (its
  intramolecular energy is that molecule's conformations at T).
* **References:** ``system/references.json`` ``cohesive_energy_density`` (``CED_J_cm3`` or ``delta_MPa05``, ``T_K``,
  ``source``). A value without a source is never compared against; MolForge ships none.
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import ClassVar

from ..protocol import references as refs
from ..protocol.properties import CohesiveEnergy
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se
from .liquid import gas_candidates, gas_result, liquid_job, parse_species

AVOGADRO = 6.02214076e23
KCAL_J = 4184.0


def species_of(run: dict, n_molecules: int | None) -> dict[str, int]:
    """name -> molecules in the box: ``species`` (name:count,...) for a mixture, else ``liquid`` with every molecule."""
    text = str(run.get("species") or "").strip()
    if text:
        return parse_species(text)
    name = str(run.get("liquid") or "").strip()
    if not name:
        raise ValueError("name the liquid (its gas phase is <liquid>_r<k>), or the mixture's species")
    return {name: int(n_molecules or 0)}


def box_mass_amu(folder: Path) -> float | None:
    """The total mass of the data file the run's input reads (amu = g/mol)."""
    from ..io.lammps_data import read_data
    f = Path(folder) / "in.protocol"
    if not f.exists():
        return None
    m = re.search(r"^\s*read_data\s+(\S+)", f.read_text(encoding="utf-8", errors="replace"), re.M)
    if not m or not (Path(folder) / m.group(1)).exists():
        return None
    return read_data(Path(folder) / m.group(1)).total_mass_amu()


def cohesive_job(folder: Path, run: dict, analysis: dict) -> dict:
    folder = Path(folder)
    gas_root = analysis.get("gas_dir", "")
    base = liquid_job(folder, run, analysis, gas_root)
    out = {"kind": "cohesive_energy", "task": dict(run), "problems": [p for p in base["problems"]
                                                                       if "gas-phase" not in p]}
    if "liquid" not in base:
        return out
    n = int(base["n_molecules"])
    try:
        sp = species_of(run, n)
    except ValueError as e:
        out["problems"].append(str(e))
        return out
    if sum(sp.values()) != n:
        out["problems"].append(f"the species add up to {sum(sp.values())} molecules; the box has {n}")
        return out
    el = base["liquid"]["e_liq_per_molecule"]
    rho = base["liquid"]["density"]
    e_liq, e_liq_se = el["mean"] * n, el["se"] * n
    gas, missing = {}, []
    for name in sp:
        g = next((x for x in (gas_result(c) for c in gas_candidates(folder, name, run.get("replica"), gas_root))
                  if x is not None), None)
        if g is None:
            missing.append(name)
        else:
            gas[name] = g["e_gas"]
    out.update({"species": sp, "n_molecules": n, "T": float(run["T"]), "density": rho,
                "e_liq_kcal": [e_liq, e_liq_se]})
    if missing:
        out["problems"].append(f"no gas-phase run for {', '.join(missing)} (run it here: liquid.run_gas_here)")
        return out
    mass = box_mass_amu(folder)
    if not mass:
        out["problems"].append("the box's mass is unknown (no data file read by in.protocol)")
        return out
    e_coh = sum(sp[k] * gas[k]["mean"] for k in sp) - e_liq
    e_coh_se = math.sqrt(sum((sp[k] * gas[k]["se"]) ** 2 for k in sp) + e_liq_se ** 2)
    v_cm3_mol = mass / rho["mean"]                       # the box's volume per mole of boxes
    ced = e_coh * KCAL_J / v_cm3_mol                     # J/cm³
    rel = math.hypot(e_coh_se / e_coh if e_coh else 0.0, rho["se"] / rho["mean"])
    out.update({"gas_kcal": gas, "mass_amu": mass, "e_coh_kcal": [e_coh, e_coh_se],
                "e_coh_per_molecule_kcal": [e_coh / n, e_coh_se / n],
                "ced_J_cm3": [ced, abs(ced) * rel],
                "delta_MPa05": [math.sqrt(ced), 0.5 * math.sqrt(ced) * rel] if ced > 0 else [float("nan"), float("nan")]})
    return out


def cohesive_group(results: list[dict], ref: dict | None) -> dict:
    ok = [r for r in results if "ced_J_cm3" in r]
    out = {"property": "cohesive_energy", "n": len(results), "completed": len(ok),
           "problems": sorted({p for r in results for p in r["problems"]}),
           "T": results[0].get("T") if results else None, "species": results[0].get("species") if results else None}
    if not ok:
        out["text"] = "no replica has its liquid and gas phases: " + "; ".join(out["problems"])
        return out
    for k in ("ced_J_cm3", "delta_MPa05"):
        vals = [r[k][0] for r in ok]
        if len(ok) > 1:
            m, se = mean_se(vals)
            se = max(se, math.sqrt(sum(r[k][1] ** 2 for r in ok)) / len(ok))    # scatter or own SEs, the larger
        else:
            m, se = ok[0][k]
        out[k] = [float(m), float(se)]
        out[k + "_per_replica"] = vals
    if ref:
        out["reference"] = ref
        if ref.get("CED_J_cm3") is not None:
            r = float(ref["CED_J_cm3"])
            out["deviation_percent"] = 100 * (out["ced_J_cm3"][0] - r) / r
        elif ref.get("delta_MPa05") is not None:
            r = float(ref["delta_MPa05"])
            out["deviation_percent"] = 100 * (out["delta_MPa05"][0] - r) / r
    out["scatter"] = {"ced": {"values": out["ced_J_cm3_per_replica"], "thermal_se": [r["ced_J_cm3"][1] for r in ok],
                              "unit": "J/cm³"}}
    out["text"] = (f"CED {out['ced_J_cm3'][0]:.0f} ± {out['ced_J_cm3'][1]:.0f} J/cm³, δ {out['delta_MPa05'][0]:.2f} ± "
                   f"{out['delta_MPa05'][1]:.2f} MPa^½ at {out['T']:g} K (raw), {len(ok)} replicas")
    return out


class CohesiveEnergyModule(PropertyModule):
    id = "cohesive_energy"
    name = "Cohesive energy density (liquids and uncured mixtures)"
    property = "cohesive_energy"
    version = "1"
    protocol = CohesiveEnergy
    analysis_schema: ClassVar[Schema] = {
        "drop_fraction": (0.0, "", "fraction of the production dropped before averaging (its equilibration was detected)"),
        "gas_dir": ("", "", "folder of the gas-phase runs (<name>_r<k>/log.gas); empty = the run's own log.gas, else "
                            "the project's jobs/gas_local (Gas phase card, Run Gas Phase Here)"),
    }

    def default_job(self) -> str:
        return "liquid"

    def run_values(self, record: dict) -> dict:
        """The settings, and the replica (its gas runs are <name>_r<replica>) from the job's protocol record."""
        out = {**super().run_values(record), **(record.get("task") or {})}
        if record.get("replica") is not None and out.get("replica") is None:
            out["replica"] = int(record["replica"])
        return out

    def needs(self, run: dict, job: str) -> list[Need]:
        return [Need("log.lammps", "thermo (density, E_pot) every 1 ps, the equilibration and production markers",
                     "1 ps", "the settle_produce stage"),
                Need("log.gas", "⟨E_pot⟩ of one molecule of each species in the gas phase", "1 ps",
                     "the gas phase, run here (liquid.run_gas_here)", optional=True)]

    def analyse_run(self, folder, run, job, analysis):
        return cohesive_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        ref = refs.get(project, "cohesive_energy_density") if project is not None else None
        return cohesive_group(results, ref)

    def values(self, g):
        if "ced_J_cm3" not in g:
            return []
        return [{"name": "CED (raw)", "value": g["ced_J_cm3"][0], "se": g["ced_J_cm3"][1], "unit": "J/cm³"},
                {"name": "δ (raw)", "value": g["delta_MPa05"][0], "se": g["delta_MPa05"][1], "unit": "MPa^½"}]

    def checks(self, g):
        out = [{"name": "what it is", "outcome": "reported",
                "text": "raw (no polarisation correction); each gas phase is one isolated molecule at T, so the "
                        "intramolecular energy is that molecule's conformations at T"}]
        if g.get("problems"):
            out.append({"name": "runs", "outcome": "warning", "text": "; ".join(g["problems"])})
        if g.get("reference"):
            r = g["reference"]
            out.append({"name": "reference", "outcome": "reported",
                        "text": f"{g['deviation_percent']:+.1f} % against {r.get('CED_J_cm3') or r.get('delta_MPa05')} "
                                f"{'J/cm³' if r.get('CED_J_cm3') else 'MPa^½'} at {r['T_K']:g} K ({r['source']})"})
        if g.get("completed") == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one replica: the SE is the run's own, a lower bound"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group.get("T"), "species": group.get("species"),
                "correction": "raw (no polarisation correction)"}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        return float(run["T"]), 1

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        """CED: the liquid's energy over the production, from the pilot's E_pot per atom, relative to E_coh is not
        known before a first run, so the check reports the SE of E_pot,liq per atom and the scatter from the registry;
        the signal is the reference."""
        pe = noise.get("pe_per_atom")
        ref = refs.get(project, "cohesive_energy_density") if project is not None else None
        sig = float(ref["CED_J_cm3"]) if ref and ref.get("CED_J_cm3") is not None else None
        basis = f"measured CED {sig:g} J/cm³ ({ref['source']})" if sig is not None else ""
        v = fz.verdict("CED", "J/cm³", sig, basis, None, fz.replica_scatter(self.id, "ced", atoms), replicas, atoms,
                       cost_su)
        if pe:
            se = pe.se(float(run["prod_ns"]) * 1000.0, atoms)
            v["text"] += (f" The liquid's E_pot per atom averages to ± {se:.2g} kcal/mol over the production (noise "
                          "pilot); with the box's volume, known after the first run, that sets the CED's thermal SE.")
        return [v]
