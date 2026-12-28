"""GAFF, GAFF2 and TIP3P as force-field plugins (ADR-0022 §7 step 1): the first plugins, refactored out of
``ff/gaff.py`` and ``ff/water.py`` with byte-identical outputs (tests/test_ff_plugins.py)."""
from __future__ import annotations

from .base import Combination, Conventions, ForceFieldPlugin, Source

# GAFF/AMBER conventions, as MolForge has written them since Phase 1 (ff/gaff.py): bonded styles after moltemplate's
# gaff2.lt (amber2lt.py); Lorentz-Berthelot mixing; AMBER 1-4 scaling (LAMMPS "special_bonds amber": lj 0 0 0.5,
# coul 0 0 0.8333); the hard 10 A cutoff with the tail correction in bulk chosen per box (ff/nonbonded.py).
AMBER_CONVENTIONS = Conventions(
    units="real", atom_style="full", bond_style="harmonic", angle_style="harmonic", dihedral_style="fourier",
    improper_style="cvff", pair_style="lj/cut/coul/long 10.0", mix="arithmetic", special_bonds="amber",
    lj_14=0.5, coul_14=0.8333, kspace_style="pppm 1.0e-4", tail="bulk",
    # the text every parameter file prints as "Style conventions:" (byte-identical outputs, ADR-0022 step 1); the 1-4
    # weights are what LAMMPS's "special_bonds amber" sets (docs.lammps.org/special_bonds.html)
    source=("bonded conventions from moltemplate force_fields/gaff2.lt (amber2lt.py, MIT); non-bonded: AMBER hard "
            "cutoff + continuum dispersion correction (Amber Reference Manual &ewald vdwmeth=1), chosen per box"))

TIP3P_WITH_GAFF = ("TIP3P with GAFF's pair, k-space and mixing conventions (core/ff/water.py); gaff2.dat itself carries "
                   "TIP3P water types (ADR-0022 §4)")


class _Gaff(ForceFieldPlugin):
    family = "amber"
    licence = "AmberTools (GAFF parameter files distributed with AmberTools; see its LICENSE)"
    combines_with = (Combination("gaff2", "tip3p", TIP3P_WITH_GAFF, "GAFF's mixing (arithmetic) and 1-4 scaling"),
                     Combination("gaff", "tip3p", TIP3P_WITH_GAFF, "GAFF's mixing (arithmetic) and 1-4 scaling"))
    dat = ""

    def conventions(self) -> Conventions:
        return AMBER_CONVENTIONS

    def sources(self) -> list[Source]:
        from ... import tools
        try:
            path = str(tools.gaff_file(self.id))
        except Exception:                                  # AmberTools not installed here
            path = ""
        return [Source(self.dat, url=path, bundled=True, licence=self.licence)]

    def requires(self) -> dict:
        r = super().requires()
        r["tools"] = ["antechamber", "parmchk2"]
        return r

    def charge_methods(self) -> dict[str, str]:
        from ..charges import METHODS
        return dict(METHODS)                             # RESP first: the default (docs/phase2.md)

    def default_charge_method(self) -> str:
        from ..charges import DEFAULT_METHOD
        return DEFAULT_METHOD

    def type(self, system, allow_analogs: bool = False, workdir=None, allow_equivalents: bool = True):
        from ..gaff import assign_gaff  # trigonal boron with GAFF2 goes to ff/boron.py (ADR-0053)
        return assign_gaff(system, self.id, allow_analogs=allow_analogs, workdir=workdir,
                           allow_equivalents=allow_equivalents)


class Gaff2(_Gaff):
    id = "gaff2"
    name = "GAFF2"
    version = "2.2.30"
    dat = "gaff2.dat"
    citation = ("Wang, Wolf, Caldwell, Kollman, Case, J. Comput. Chem. 2004, 25, 1157 (GAFF; as requested by the "
                "antechamber README)")


class Gaff(_Gaff):
    id = "gaff"
    name = "GAFF"
    version = "1.81"
    dat = "gaff.dat"
    citation = Gaff2.citation


class Tip3p(ForceFieldPlugin):
    """The rigid TIP3P water model (ff/water.py). A water model, not a typer: it builds its own molecule."""
    id = "tip3p"
    name = "TIP3P"
    version = "1983"
    family = "water"
    licence = "published model parameters"
    citation = "Jorgensen, Chandrasekhar, Madura, Impey, Klein, J. Chem. Phys. 79, 926 (1983) (TIP3P)"
    combines_with = _Gaff.combines_with

    def conventions(self) -> Conventions:
        return AMBER_CONVENTIONS

    def charge_methods(self) -> dict[str, str]:
        return {"tip3p": "TIP3P model charges"}

    def type(self, system, **options):
        raise NotImplementedError("TIP3P is a water model: add water with ff.water.tip3p(), it is not typed")


BUILTIN = (Gaff2, Gaff, Tip3p)
