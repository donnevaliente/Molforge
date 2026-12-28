"""A packing Packmol cannot finish is refused with what to change (2026-12-17: ten 40-unit natural-rubber chains at
0.5 g/cm³ ended as a traceback after 8 minutes)."""
from types import SimpleNamespace

import pytest

from molforge.core import tools
from molforge.core.build import packmol
from molforge.core.build.packmol import PackError, PackSpec, pack

needs_packmol = pytest.mark.skipif(not tools.packmol().ok, reason="Packmol not installed")


@needs_packmol
def test_a_molecule_larger_than_the_box_is_named(tmp_path):
    from molforge.core.build.rdkit_bridge import from_smiles
    eicosane = from_smiles("C" * 20, "eicosane")
    with pytest.raises(PackError, match="larger than the molecules"):
        pack([PackSpec(eicosane, 8)], box_length=12.0, workdir=tmp_path, timeout=300)


@needs_packmol
def test_an_imperfect_packing_names_the_density_and_the_fix(tmp_path, monkeypatch):
    """Packmol's own words when it gives up (from the natural-rubber log, exit 173)."""
    from molforge.core.build.rdkit_bridge import from_smiles
    out = "  ENDED WITHOUT PERFECT PACKING: \n  The output file:\n    packed.xyz\n  contains the best solution found."
    monkeypatch.setattr(packmol.tools, "run", lambda *a, **k: SimpleNamespace(returncode=173, stdout=out))
    with pytest.raises(PackError, match=r"4 × ethane at 0\.5 g/cm³.*lower density"):
        pack([PackSpec(from_smiles("CC", "ethane"), 4)], density_g_cm3=0.5, workdir=tmp_path)
