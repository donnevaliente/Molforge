"""ML and many-body potentials (ADR-0017 Potential Manager, ADR-0022 step 5): the library of potential files
(``library``), their kinds (``kinds``), local ASE runs (``ase_run``); the force-field side is
``ff/plugins/mlip.py``."""
from .kinds import KINDS, PotentialError, guess_kind
from .library import CATALOG, Potential, add, download, from_file, get, list_all

__all__ = ["CATALOG", "KINDS", "Potential", "PotentialError", "add", "download", "from_file", "get", "guess_kind",
           "list_all"]
