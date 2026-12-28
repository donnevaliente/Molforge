"""GAFF2 cellulose Iβ, as a surface for interfaces (ADR-0032; user 2026-12-03).

**What it is.** GAFF2's own parameters on a crystal of infinite cellulose chains:

- **types and charges:** from a capped cellotetraose cut from the crystal, its two middle residues (RESP with the
  residues constrained to zero by default; ``core/build/cellulose.py``);
- **bonded terms:** GAFF2, through parmchk2 on the oligomer; analog terms only if the preparation allowed them, and
  then listed;
- **conventions:** GAFF2's (AMBER 1-4 scaling, Lorentz-Berthelot), so it shares a box with a GAFF2 network under one
  ``special_bonds``. In a box with a network its labels carry the suffix ``_cel`` (the same parameters), so the
  surface's types are its own and it never reacts.

**The structure** is the user's CIF (Nishiyama, Langan, Chanzy, J. Am. Chem. Soc. 2002, 124, 9074 by default; MolForge
ships no coordinates), with one arrangement of the partly occupied hydroxyl hydrogens (A by default).

**The gate (ADR-0032 §3, user 2026-12-03).** The bulk crystal at 298 K under anisotropic NPT must keep the paper's
cell: each length and the density within 2 %, γ within 2°, and no chain leaving its sheet. A prepared cellulose
without a passing lattice check in its file is refused by ``load_model``.

**The model file** (``load_model``'s ``model``) is the JSON that ``build.cellulose.save_prepared`` writes; ``reps``
is (chain periods along x, lateral periods along y, layers).
"""
from __future__ import annotations

from pathlib import Path

from .base import Combination, ForceFieldError, ForceFieldPlugin

CITATION_STRUCTURE = ("Nishiyama, Langan, Chanzy, J. Am. Chem. Soc. 2002, 124, 9074-9082 (cellulose Iβ, synchrotron "
                      "X-ray and neutron fibre diffraction)")
STATEMENT = ("GAFF2 for both: the cellulose's types, charges and terms are GAFF2's from a capped oligomer "
             "(ADR-0032), so the box has one set of conventions")
CROSS = "arithmetic (Lorentz-Berthelot) mixing, AMBER 1-4 scaling in the whole box: GAFF2's own"
CONDITIONS = "accepted on the lattice check of the bulk crystal (ADR-0032 §3): lengths and density within 2 %, γ within 2°"
FACE_DEFAULT = "110"


def _verify(members) -> list[str]:
    out = []
    for pid, m in members:
        if pid == "gaff2_cellulose" and not (m.meta.get("cellulose") or {}).get("lattice_check", {}).get("passed"):
            out.append(f"{m.name}: the cellulose has no passing lattice check (ADR-0032 §3)")
    return out


class Gaff2Cellulose(ForceFieldPlugin):
    """GAFF2 cellulose Iβ (module docstring)."""
    id = "gaff2_cellulose"
    name = "GAFF2 cellulose Iβ (from a capped oligomer)"
    version = "1"
    family = "amber"
    citation = CITATION_STRUCTURE
    licence = "AmberTools (GAFF2 parameter files distributed with AmberTools); the crystal file is the user's"
    combines_with = (Combination("gaff2", "gaff2_cellulose", STATEMENT, CROSS, CONDITIONS, main="gaff2",
                                 verify=_verify),)

    def conventions(self):
        from .amber_family import AMBER_CONVENTIONS
        return AMBER_CONVENTIONS

    def sources(self):
        return []

    def charge_methods(self) -> dict[str, str]:
        return {"oligomer": "the charges of the prepared oligomer's two middle residues (RESP by default)"}

    def type(self, system, **options):
        raise NotImplementedError("cellulose is built from a crystal: build.cellulose, then load_model()")

    def load_model(self, model: str, reps=(4, 3, 6), face: str | None = None, check: bool = True,
                   charge_set: str | None = None):
        """A slab of the prepared cellulose ``model`` (a JSON path): typed, charged, its labels suffixed. ``reps``:
        (chain periods, lateral periods, layers). Refused without a passing lattice check unless ``check`` is False
        (the lattice check itself). ``charge_set``: a labelled set of the file instead of the residue table's
        charges (ADR-0046 d; None or "default": the table's)."""
        from ...build import cellulose as cel
        from ...build.chain_crystal import chain_slab
        from ..gaff import TypingResult  # noqa: F401  (the result type)
        rec = cel.load_prepared(model)
        lc = rec.get("lattice_check") or {}
        if check and not lc.get("passed"):
            raise ForceFieldError(f"{Path(model).name}: no passing lattice check of the bulk crystal (ADR-0032 §3)"
                                  + (f"; the last one: {lc.get('text')}" if lc else
                                     ": run scripts/cellulose_lattice_check.py"))
        n_c, n_lat, layers = (int(x) for x in reps)
        fc = face or rec.get("face") or FACE_DEFAULT
        slab = chain_slab(cel.crystal_of(rec), fc, layers=layers, n_c=n_c, n_lateral=n_lat,
                          name=f"cellulose_Ib_{fc}")
        try:
            cs = cel.charge_set(rec, charge_set)
        except cel.CelluloseError as e:
            raise ForceFieldError(str(e)) from None
        res = cel.parametrize_crystal(slab, rec["table"], charge_set=cs)
        if not res.ok:
            raise ForceFieldError("; ".join(str(i) for i in res.issues if i.severity == "error")[:600])
        cel.surface_labels(slab)
        slab.meta["forcefield"] = {**slab.meta.get("forcefield", {}), "name": self.name, "plugin": self.id,
                                   "plugin_version": self.version, "structure": CITATION_STRUCTURE}
        slab.meta["cellulose"] = {"model": str(model), "face": fc, "reps": [n_c, n_lat, layers],
                                  "arrangement": rec.get("keep"), "lattice_check": lc,
                                  "charge_set": cs["name"] if cs else cel.DEFAULT_CHARGES,
                                  "label": f"cellulose Iβ ({fc}), dry crystal, infinite chains, hydroxyl arrangement "
                                           f"{rec.get('keep') or '-'}"
                                           + (f"; charges: {cs['label']}" if cs else "")}
        res.system = slab
        return res
