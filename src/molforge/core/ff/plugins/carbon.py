"""GAFF2 graphitic carbon, as a surface for interfaces (ADR-0037; user 2026-12-09).

**What it is.** A graphite (001) slab (``build/carbon.py``), every carbon GAFF2's aromatic carbon ``ca`` at charge 0,
with parmchk2's ``ca-ca-ca-ca`` improper as the one accepted analog (labelled), and GAFF1's ``ca`` Lennard-Jones
(user 2026-12-09, after GAFF2's failed the check: ``build.carbon.SURFACE_LJ``). No π polarisation: the label says so.

**Conventions:** GAFF2's (AMBER 1-4 scaling, Lorentz-Berthelot), so it shares a box with a GAFF2 network under one
``special_bonds``. In a box with a network its labels carry the suffix ``_gr`` (the same parameters), so the surface's
types are its own (an aromatic resin's ``ca`` stays the resin's) and it never reacts.

**The gate (ADR-0037 §4).** ``molforge carbon-check`` runs bulk graphite at 298 K with the cell free and writes
``carbon_check.json``: the interlayer spacing and density must be within 2 % of the crystal's. That file is the model
(``load_model``'s ``model``), and a file whose check did not pass is refused, as cellulose without a passing lattice
check is.

**Pristine or oxidised (user 2026-12-09).** Pristine by default ("untreated surface"). ``oxidation`` puts hydroxyl,
carboxyl and epoxide groups on both outer sheets at the densities given (groups per nm² of each face), placed at
random with a seed (``build.carbon_ox``), with charges from ``molforge carbon-charges`` carried in the spec itself so a
bundle rebuilds the same surface. The groups take the surface's suffix too, so they do not react in a cure (labelled).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from .base import Combination, ForceFieldError, ForceFieldPlugin

SUFFIX = "_gr"
STATEMENT = ("GAFF2 for both: the graphite is GAFF2's aromatic carbon (ca) at charge 0 (ADR-0037), so the box has one "
             "set of conventions")
CROSS = "arithmetic (Lorentz-Berthelot) mixing, AMBER 1-4 scaling in the whole box: GAFF2's own"
CONDITIONS = ("accepted on the graphite check (ADR-0037 §4): interlayer spacing and density within 2 % of the "
              "crystal's, with the surface's Lennard-Jones")
REPS_DEFAULT = (6, 10, 4)          # 25.6 × 24.6 Å, four sheets (about 1.0 nm), ADR-0037 §3
VACUUM_A = 30.0


def _verify(members) -> list[str]:
    out = []
    for pid, m in members:
        if pid == "gaff2_carbon" and not (m.meta.get("carbon") or {}).get("check", {}).get("passed"):
            out.append(f"{m.name}: the graphite has no passing carbon check (ADR-0037 §4)")
    return out


def load_check(path) -> dict:
    p = Path(path)
    try:
        rec = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        raise ForceFieldError(f"{p.name}: not a carbon check record ({e})") from None
    if "graphite" not in rec:
        raise ForceFieldError(f"{p.name}: not a carbon check record (no graphite result): run molforge carbon-check")
    return rec


def surface_labels(s, suffix: str = SUFFIX) -> None:
    """Rename every type of ``s`` with ``suffix`` (``ca`` → ``ca_gr``), parameters unchanged."""
    for kind, tt in s.types.items():
        for row in tt.rows:
            parts = [p + suffix for p in row.label.split("-")]
            row.label = "-".join(sorted(parts) if kind == "bond" else parts)
        tt._index = {r.label: i for i, r in enumerate(tt.rows)}
    s.set_column("gaff_type", np.array([str(x) + suffix for x in s.atoms["gaff_type"]], dtype=object))


def oxidation_spec(densities: dict, seed: int, charges_file) -> dict:
    """The ``oxidation`` of a surface spec: the densities, the seed, and the fitted charges of each group present read
    from ``charges_file`` (``molforge carbon-charges``), copied in so the spec alone rebuilds the surface."""
    from ...build import carbon_ox as ox
    dens = {g: float(v) for g, v in densities.items() if float(v) > 0}
    if not dens:
        raise ForceFieldError("oxidation: no group has a density above zero (leave it out for a pristine surface)")
    have = ox.load_charges(charges_file)
    missing = sorted(set(dens) - set(have))
    if missing:
        raise ForceFieldError(f"oxidation: no fitted charges for {missing} in {Path(charges_file).name}: run molforge "
                              "carbon-qm-bundle, then molforge carbon-charges, for each")
    return {"densities": dens, "seed": int(seed),
            "charges": {g: {"charges": have[g]["charges"], "rrms": have[g].get("rrms"), "method": have[g].get("method"),
                            "date": have[g].get("date")} for g in dens}}


def oxidation_record(slab, groups, per_face: dict, oxidation: dict, analogs: set) -> dict:
    """What the oxidised surface is, for its label and the reports."""
    from ...build import carbon_ox as ox
    area = float(slab.cell.matrix[0, 0] * slab.cell.matrix[1, 1]) / 100.0
    got = {g: n / area for g, n in per_face.items() if n}
    ratio = ox.oxygen_ratio(slab)
    parts = ", ".join(f"{g} {d:.2f}" for g, d in got.items())
    epox = [t for t in sorted(analogs) if t in ox.EPOXIDE_ANALOGS]
    label = (f"oxidised both faces ({parts} per nm² of each face; O/C {ratio['O_per_C_outer']:.3f} over the outer "
             f"sheets), seed {oxidation.get('seed', 1)}, group charges RESP HF/6-31G* on coronene model compounds, "
             "groups do not react in the cure"
             + (f", epoxide terms from parmchk2 analogs ({len(epox)}, accepted 2026-12-09)" if epox else ""))
    return {"densities_requested": dict(oxidation.get("densities") or {}), "per_face": dict(per_face),
            "densities": got, "seed": int(oxidation.get("seed", 1)), **ratio, "groups": len(groups),
            "analogs": sorted(analogs), "charges": oxidation.get("charges"), "label": label}


class Gaff2Carbon(ForceFieldPlugin):
    """GAFF2 graphitic carbon (module docstring)."""
    id = "gaff2_carbon"
    name = "GAFF2 graphitic carbon (ca, charge 0)"
    version = "1"
    family = "amber"
    citation = "Trucano and Chen, Nature 258 (1975) 136-137 (the graphite crystal the check compares with)"
    licence = "AmberTools (GAFF2 parameter files distributed with AmberTools)"
    combines_with = (Combination("gaff2", "gaff2_carbon", STATEMENT, CROSS, CONDITIONS, main="gaff2",
                                 verify=_verify),)

    def conventions(self):
        from .amber_family import AMBER_CONVENTIONS
        return AMBER_CONVENTIONS

    def sources(self):
        return []

    def charge_methods(self) -> dict[str, str]:
        return {"zero": "every carbon at charge 0 (graphitic carbon, no π polarisation)"}

    def type(self, system, **options):
        raise NotImplementedError("graphite is built, not typed from a molecule: build.carbon, then load_model()")

    def load_model(self, model: str, reps=REPS_DEFAULT, check: bool = True, oxidation: dict | None = None):
        """A graphite (001) slab, typed and its labels suffixed. ``model``: the ``carbon_check.json`` of a carbon
        check; refused unless that check passed (``check`` False: for tests of the plumbing only). ``reps``:
        (cells along x, cells along y, sheets). ``oxidation``: ``{"densities": {group: per nm² of each face},
        "seed": n, "charges": {group: {role: q}}}`` (``oxidation_spec`` makes it), None for a pristine surface."""
        from ...build import carbon as cb
        rec = load_check(model)
        tested = rec.get("lj", "gaff2")
        if tested != cb.SURFACE_LJ:
            raise ForceFieldError(f"{Path(model).name}: the check tested {cb.LJ_CHOICES.get(tested, tested)} "
                                  f"Lennard-Jones; the surface uses {cb.LJ_CHOICES[cb.SURFACE_LJ]}: rerun molforge "
                                  "carbon-check")
        if check and not rec.get("passed"):
            raise ForceFieldError(f"{Path(model).name}: the carbon check did not pass (ADR-0037 §4): "
                                  + str((rec.get("graphite") or {}).get("text", ""))[:300])
        nx, ny, layers = (int(x) for x in reps)
        slab = cb.graphite(nx, ny, layers, vacuum=VACUUM_A)
        slab.name = f"graphite_001_{layers}sheets"
        ox_rec = None
        if oxidation:
            from ...build import carbon_ox as ox
            try:
                per_face = ox.counts_for(slab, oxidation.get("densities") or {})
                slab, groups = ox.oxidise(slab, per_face, seed=int(oxidation.get("seed", 1)))
                slab.name = f"graphite_001_{layers}sheets_oxidised"
                res = ox.type_oxidised(slab, groups, {g: c["charges"] if "charges" in c else c
                                                      for g, c in (oxidation.get("charges") or {}).items()},
                                       lj=cb.SURFACE_LJ)
            except cb.CarbonError as e:
                raise ForceFieldError(str(e)) from None
            ox_rec = oxidation_record(slab, groups, per_face, oxidation, set(res.analog_terms))
        else:
            res = cb.type_carbon(slab, lj=cb.SURFACE_LJ)
        if not res.ok:
            raise ForceFieldError("; ".join(str(i) for i in res.issues if i.severity == "error")[:600])
        surface_labels(slab)
        slab.meta["forcefield"] = {**slab.meta.get("forcefield", {}), "name": self.name, "plugin": self.id,
                                   "plugin_version": self.version}
        g = rec.get("graphite") or {}
        m = g.get("measured") or {}
        relaxed = [float(m[k][0]) for k in ("a_from_x_A", "a_from_y_A") if k in m]
        slab.meta["carbon"] = {**slab.meta["carbon"], "model": str(model), "reps": [nx, ny, layers],
                               "check": {"passed": bool(rec.get("passed")), "text": g.get("text"),
                                         "date": rec.get("date"),
                                         **({"a_A": sum(relaxed) / len(relaxed)} if relaxed else {})},
                               "a_A": cb.CC * math.sqrt(3.0),
                               "lj": cb.SURFACE_LJ,
                               "label": f"graphite (001), {layers} sheets, "
                                        + (ox_rec["label"] if ox_rec else "pristine (untreated surface)")
                                        + f", GAFF2 ca with {cb.LJ_CHOICES[cb.SURFACE_LJ]} Lennard-Jones, no π "
                                          "polarisation",
                               **({"oxidation": ox_rec} if ox_rec else {})}
        res.system = slab
        return res
