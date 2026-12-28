"""Rigid water models for packing: TIP3P.

Parameters: the original TIP3P (Jorgensen et al. 1983), as tabulated in the LAMMPS manual page
"TIP3P water model" (docs.lammps.org/Howto_tip3p.html, column "TIP3P (original)", read 2026-11-19).
The O-H length (0.9572 Å) and H-O-H angle (104.52°) agree with GAFF2's own entries labelled
``TIP3P_Water`` in the local gaff2.dat v2.2.30 (lines 106 and 1442).

* Types are labelled ``OW`` / ``HW`` (Amber's water types), never GAFF's lowercase types, so water
  never merges with an alcohol's ``oh`` / ``ho`` in a mixed box.
* The model is rigid: ``system.meta["rigid"]`` asks for SHAKE on the O-H bond and H-O-H angle
  types; ``ff/lammps_params.py`` writes the ``fix shake`` line into the parameter include file.
  The bond and angle force constants (450, 55) only matter if the constraint is removed.
* The pair and k-space styles are GAFF's (``lj/cut/coul/long``, PPPM, Lorentz-Berthelot mixing), so
  water packs together with GAFF/GAFF2 molecules; H carries no Lennard-Jones term (epsilon 0).
"""
from __future__ import annotations

import numpy as np

from ..model.system import Provenance, System, TypeRow, TypeTable

SOURCE = ("LAMMPS manual, Howto_tip3p (docs.lammps.org/Howto_tip3p.html), column 'TIP3P (original)', "
          "read 2026-11-19")
CITATION = "Jorgensen, Chandrasekhar, Madura, Impey, Klein, J. Chem. Phys. 79, 926 (1983) (TIP3P)"

TIP3P = {
    "mass": {"OW": 15.9994, "HW": 1.008},           # amu
    "charge": {"OW": -0.834, "HW": 0.417},          # e
    "lj": {"OW": (0.1521, 3.1507), "HW": (0.0, 1.0)},   # (epsilon kcal/mol, sigma Å); H: no LJ
    "bond": (450.0, 0.9572),                          # K kcal/mol/Å², r0 Å (held rigid)
    "angle": (55.0, 104.52),                          # K kcal/mol/rad², theta0 deg (held rigid)
}

MODELS = {"tip3p": "TIP3P (rigid)"}


def tip3p(name: str = "water") -> System:
    """One TIP3P water molecule, typed and charged, ready to pack."""
    from .gaff import STYLES
    p = TIP3P
    prov = Provenance(SOURCE, None, None, CITATION, False, "TIP3P (original); rigid with fix shake")
    r0, th = p["bond"][1], np.radians(p["angle"][1])
    pos = np.array([[0.0, 0.0, 0.0],
                    [r0 * np.sin(th / 2), r0 * np.cos(th / 2), 0.0],
                    [-r0 * np.sin(th / 2), r0 * np.cos(th / 2), 0.0]])
    s = System(name)
    s.add_atoms(["O", "H", "H"], pos, charge=np.array([p["charge"]["OW"], p["charge"]["HW"], p["charge"]["HW"]]))
    s.add_bonds([[0, 1], [0, 2]])
    s.perceive_topology()
    s.types["atom"] = TypeTable([TypeRow("OW", p["lj"]["OW"], "lj", p["mass"]["OW"], prov),
                                 TypeRow("HW", p["lj"]["HW"], "lj", p["mass"]["HW"], prov)])
    s.types["bond"] = TypeTable([TypeRow("OW-HW", p["bond"], "harmonic", provenance=prov)])
    s.types["angle"] = TypeTable([TypeRow("HW-OW-HW", p["angle"], "harmonic", provenance=prov)])
    s.set_column("type", np.array([0, 1, 1], np.int32))
    s.set_column("gaff_type", np.array(["OW", "HW", "HW"], dtype=object))
    s.meta.update({
        "smiles": "O", "styles": dict(STYLES), "water_model": "TIP3P",
        "styles_source": "TIP3P with GAFF's pair, k-space and mixing conventions (see core/ff/water.py)",
        "forcefield": {"name": "TIP3P", "file": SOURCE, "citation": CITATION},
        "charges": {"method": "TIP3P model charges", "note": f"O {p['charge']['OW']}, H {p['charge']['HW']} e; "
                                                            f"{CITATION}"},
        "rigid": [{"model": "TIP3P", "bonds": ["OW-HW"], "angles": ["HW-OW-HW"], "source": SOURCE}],
    })
    return s
