"""The dioxaborolane vitrimer of ADR-0053: PMMA chains with pendant dioxaborolanes, crosslinked by metathesis with a
bis-dioxaborolane (Röttger et al., Science 356, 62 (2017), PMMA V1).

* **Chains** come from the copolymer builder (ADR-0041): methyl methacrylate and the pendant monomer (a methacrylate
  whose ester carries a 2-phenyl-1,3,2-dioxaborolane on (CH2)4), drawn at random in the paper's ratio (MMA/dioxaborolane
  3.3/1, Table S3), typed and charged from their oligomers. PMMA V1 (Mn 22 kg/mol) is 117 + 36 units: 153 units, 23.5
  mol % pendant, Mn 22.1 kg/mol.
* **Crosslinkers** are 2,2'-(1,4-phenylene)bis(4-methyl-1,3,2-dioxaborolane), 2.2 wt % (16 for 8 such chains).
* **Box:** the chains go in as rigid coils, so they are packed dilute (as ``copolymer.pack``) and compressed by NPT at
  the start of the cure job (``CureSettings.equil_npt``); the cure then runs at that volume.
* **Cure and exchange:** ``recipes.dioxaborolane_metathesis`` (its templates from model compounds, the released
  dioxaborolane removed after the cure).

Needs GAFF2 with an accepted boron set (``molforge boron-fit-accept``)."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..build import copolymer as cp
from ..model.system import System
from . import network as nw
from . import recipes as rc

MMA = "[*:1]CC(C)([*:2])C(=O)OC"
PENDANT_MONOMER = "[*:1]CC(C)([*:2])C(=O)OCCCCC1COB(c2ccccc2)O1"
# PMMA V1 (Table S3): Mn 22 kg/mol, MMA/dioxaborolane 3.3/1, crosslinker 2.2 wt %
V1_UNITS = 153
V1_PENDANT_FRACTION = 36 / 153
V1_CHAINS = 8
V1_CROSSLINKERS = 16
# the exchange runs' activation energy (ADR-0053 d): the measured small-molecule metathesis, not stage 0's gas-phase
# direct path (64.4 kJ/mol from the reactant complex), which is reported beside it
EA_KJ_MOL = 15.9
EA_SOURCE = ("Röttger et al., Science 356, 62 (2017), SI fig. S6: small-molecule dioxaborolane metathesis in bulk, "
             "60-150 °C, 15.9 ± 0.45 kJ/mol")
EA_QM_KJ_MOL = 64.4


def exchange_settings(T: float, prob: float = 0.01, T_ref: float = 400.0, **kw):
    """Exchange settings for the cured network with the measured Ea and its source (rates stay labelled accelerated)."""
    from .exchange import ExchangeSettings
    return ExchangeSettings(T=T, prob=prob, T_ref=T_ref, Ea_kJ_mol=EA_KJ_MOL, Ea_source=EA_SOURCE, **kw)
PACK_ROOM = 1.25          # as copolymer.SPAN_ROOM: the box at least this many times the longest chain's span (+4 Å)


class DioxaborolaneError(ValueError):
    pass


@dataclass
class Built:
    prep: rc.Prepared
    chains: list[cp.CopolymerChain]
    box: System
    report: dict


def chain_spec(chains: int = V1_CHAINS, units: int = V1_UNITS, pendant_fraction: float = V1_PENDANT_FRACTION,
               seed: int = 61453) -> cp.CopolymerSpec:
    if not 0.0 < pendant_fraction < 1.0:
        raise DioxaborolaneError("the pendant fraction is between 0 and 1")
    f = round(pendant_fraction, 4)
    return cp.spec_from_options({"MMA": MMA, "DXB": PENDANT_MONOMER}, units=units, chains=chains,
                                random=f"MMA={1 - f},DXB={f}", seed=seed, name="pmma_dxb")


def pack_density(chains: list[System], others: list[tuple[System, int]], density: float) -> tuple[float, bool]:
    """The density to pack at: ``density`` unless the longest chain spans too much of that box (then dilute)."""
    span = max(float(np.ptp(c.positions, axis=0).max()) for c in chains) + 4.0
    mass = (sum(c.total_mass_amu() for c in chains) + sum(m.total_mass_amu() * n for m, n in others)) * 1.66053906660
    fits = mass / (PACK_ROOM * span) ** 3
    return (fits, True) if fits < density else (density, False)


def build(project, chains: int = V1_CHAINS, units: int = V1_UNITS, pendant_fraction: float = V1_PENDANT_FRACTION,
          crosslinkers: int = V1_CROSSLINKERS, charges: str = "resp", density: float = 1.0, seed: int = 61453,
          pack_seed: int = 1234, log=None, confirm=None, qm_results: dict | None = None,
          workdir: str | Path | None = None, packing: str = "auto", melt_density: float = cp.MELT_DENSITY,
          T: float = 300.0) -> Built:
    """Chains, model compounds and the packed (dilute) box, typed with one network type set. ``qm_results``: QM
    bundles for the copolymer's oligomers (``copolymer.parametrize_copolymer``)."""
    from ..ff.torsion_fit import fits_for
    say = log or (lambda m: None)
    wd = Path(workdir) if workdir else project.path(".molforge", "cache", "dioxaborolane")
    spec = chain_spec(chains, units, pendant_fraction, seed)
    built = cp.build(spec, log=log)
    stats = cp.statistics(spec, built)
    drawn = sum(c.sequence.count("DXB") for c in built) / sum(len(c.sequence) for c in built)
    say(f"chains: {chains} x {units} units, pendant fraction drawn {drawn:.3f} (asked {pendant_fraction:.3f})")
    rep = cp.parametrize_copolymer(spec, built, charges, wd / "chains", log, allow_analogs=True, confirm=confirm,
                                   qm_results=qm_results)
    errors = [i.message for r in rep["typing_results"] for i in r.issues if i.severity == "error"]
    if errors:
        raise DioxaborolaneError("the chains cannot be parametrised: " + "; ".join(errors[:4]))
    prep = rc.prepare(rc.dioxaborolane_metathesis(), charges, wd / "models", log, confirm=confirm,
                      cache=project.path("structures", "react_models"), fits=fits_for(project))
    systems = [c.system for c in built]
    xl = prep.mol["crosslinker"]
    rho, dilute = pack_density(systems, [(xl, crosslinkers)], density)
    ff = rc.network_ff_with(prep, systems, wd / "types")
    box = None
    if dilute and packing != "packmol":
        from .. import tools
        if tools.lammps().ok:
            # the chains placed whole at melt density and pushed apart (ADR-0054, 2026-12-25): a dilute Packmol box
            # lets long chains collapse before NPT compresses it, and the soft push-off also removes the overlaps
            # the chain joins can leave
            from ..build import meltpack
            say(f"the longest chain spans too much of a {density:g} g/cm³ box for Packmol: placing the chains whole "
                f"at {melt_density:g} g/cm³ and pushing them apart (the cure job compresses it by NPT first)")
            try:
                r = meltpack.pack(systems + [xl] * crosslinkers, melt_density, wd / "melt", T=T, seed=pack_seed,
                                  name="pmma_dxb", log=log)
            except meltpack.MeltPackError as e:
                raise DioxaborolaneError(str(e)) from None
            box = r.system
            ff.retype(box)
            box.meta["mixture"] = {"counts": {**{s.name: 1 for s in systems}, xl.name: crosslinkers},
                                   "density_g_cm3": r.density_g_cm3, "seed": pack_seed}
            rho = r.density_g_cm3
        elif packing == "melt":
            raise DioxaborolaneError("--packing melt pushes the chains apart with LAMMPS, which is not installed; use "
                                     "--packing packmol")
        else:
            say("WARNING: LAMMPS not found: the chains are packed by Packmol in a dilute box instead of the melt "
                "placement, and may collapse before NPT compresses it")
    if box is None:
        if dilute:
            say(f"the longest chain spans too much of a {density:g} g/cm³ box: packing at {rho:.3f} g/cm³ (the cure "
                "job compresses it by NPT first)")
        box = nw.mixture([(s, 1) for s in systems] + [(xl, crosslinkers)], rho, ff, seed=pack_seed, name="pmma_dxb",
                         workdir=wd / "pack")
        if dilute:
            box.meta["dilute_melt"] = True
    mass = sum(s.total_mass_amu() for s in systems)
    report = {"chains": chains, "units": units, "pendant_fraction": pendant_fraction, "crosslinkers": crosslinkers,
              "pendant_fraction_drawn": drawn, "sequence_stats": stats, "mn_g_mol": mass / chains,
              "crosslinker_wt_pct": 100 * xl.total_mass_amu() * crosslinkers / (mass + xl.total_mass_amu() * crosslinkers),
              "atoms": box.n_atoms, "pack_density": rho, "dilute": bool(box.meta.get("dilute_melt")), "packing": (box.meta.get("packing") or {}).get("tool", "Packmol"), "chain_charges": {m: h.get("method") for m, h in
                                                                        rep.get("homopolymers", {}).items()}}
    say(f"box: {box.n_atoms} atoms, Mn {report['mn_g_mol'] / 1000:.1f} kg/mol, crosslinker "
        f"{report['crosslinker_wt_pct']:.2f} wt %")
    return Built(prep, built, box, report)


def builder_record(chains: int, units: int, pendant_fraction: float, crosslinkers: int, charges: str, density: float,
                   seed: int, pack_seed: int, packing: str = "auto", melt_density: float = cp.MELT_DENSITY) -> dict:
    """What ``build`` was given, kept with the cure bundle: replica networks are built from it again with their own
    seeds (``export_replica``)."""
    return {"name": "dioxaborolane", "chains": chains, "units": units, "pendant_fraction": pendant_fraction,
            "crosslinkers": crosslinkers, "charges": charges, "density": density, "seed": seed, "pack_seed": pack_seed,
            "packing": packing, "melt_density": melt_density}


def export_replica(project, spec: dict, k: int, profile, res, estimate: str | None = None, su: float | None = None,
                   log=None):
    """Replica ``k``'s network (k >= 2): the same builder with sequence and packing seeds + k − 1, the same cure
    settings with cure seed + k − 1, exported as a cure bundle. Returns (bundle, the seeds used)."""
    from dataclasses import replace

    from . import crosslink as cl
    b = dict(spec["builder"])
    seed, pack = int(b["seed"]) + k - 1, int(b["pack_seed"]) + k - 1
    built = build(project, int(b["chains"]), int(b["units"]), float(b["pendant_fraction"]), int(b["crosslinkers"]),
                  b["charges"], float(b["density"]), seed=seed, pack_seed=pack, log=log,   # the cache: RESP reused
                  packing=b.get("packing", "packmol"), melt_density=float(b.get("melt_density", cp.MELT_DENSITY)))
    cs = cl.CureSettings(**spec["settings"])
    cs = replace(cs, seed=int(cs.seed) + k - 1)
    bundle = rc.export_cure_bundle(project, built.prep, dict(spec.get("counts") or {}), built.report["pack_density"],
                                   profile, res, cs, charge_method=b["charges"], log=log, estimate=estimate, su=su,
                                   box=built.box, builder={**b, "seed": seed, "pack_seed": pack})
    return bundle, {"pack_seed": pack, "cure_seed": int(cs.seed), "sequence_seed": seed}
