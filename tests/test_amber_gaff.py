"""AMBER parsing/matching rules and the GAFF2 → LAMMPS conventions (checked against moltemplate)."""
import re
from pathlib import Path

import pytest

from molforge.core import tools
from molforge.core.ff.amber import lookup_dihedral, lookup_improper, parse_dat
from molforge.core.ff.gaff import _fourier

pytestmark = pytest.mark.amber


@pytest.fixture(scope="module")
def gaff2():
    return parse_dat(tools.gaff_file("gaff2"))


def test_gaff2_file_identity(gaff2):
    assert gaff2.version == "2.2.30"
    assert gaff2.sha256.startswith("2244b58627a8")


def test_specific_dihedral_beats_wildcard(gaff2):
    terms = lookup_dihedral(gaff2, "hc", "c3", "c3", "hc")
    assert terms[0].types == ("hc", "c3", "c3", "hc") and terms[0].line == 12098


def test_wildcard_dihedral_and_fourier(gaff2):
    assert ("br", "c3", "c3", "cl") not in gaff2.dihedrals and ("cl", "c3", "c3", "br") not in gaff2.dihedrals
    terms = lookup_dihedral(gaff2, "br", "c3", "c3", "cl")
    assert terms[0].types == ("X", "c3", "c3", "X")
    assert _fourier(terms) == (1, pytest.approx(1.4 / 9), 3, 0.0)


def test_specific_multiterm_dihedral(gaff2):
    terms = lookup_dihedral(gaff2, "c3", "c3", "os", "c3")
    assert [t.line for t in terms] == [12213, 12214, 12215]
    assert _fourier(terms)[0] == 3


def test_improper_outer_atoms_any_order(gaff2):
    t = lookup_improper(gaff2, "c3", "ca", "ca", "ca")       # parmchk2 name
    assert t.types == ("ca", "ca", "ca", "c3")                # gaff2.dat entry
    t2 = lookup_improper(gaff2, "ca", "ca", "ca", "ha")
    assert t2.types == ("X", "X", "ca", "ha")


def _moltemplate_gaff2() -> Path | None:
    """moltemplate's gaff2.lt, when moltemplate is installed (a development extra here, not a dependency: CI lacks it,
    and importing it at module level stopped every CI test job from collecting, 2026-11-27)."""
    try:
        import moltemplate
    except ImportError:
        return None
    p = Path(moltemplate.__file__).parent / "force_fields" / "gaff2.lt"
    return p if p.exists() else None


MOLTEMPLATE = _moltemplate_gaff2()


@pytest.mark.skipif(MOLTEMPLATE is None, reason="moltemplate not installed")
def test_lammps_conventions_match_moltemplate_for_unchanged_terms(gaff2):
    """Where a term is unchanged between gaff2 versions, our coeffs must equal moltemplate's."""
    lt = MOLTEMPLATE.read_text()
    m = re.search(r"dihedral_coeff @dihedral:X-c3-c3-X fourier (.+?)\s+#", lt)
    ours = _fourier(gaff2.dihedrals[("X", "c3", "c3", "X")])
    theirs = [float(v) for v in m.group(1).split()]
    assert ours[0] == theirs[0] and ours[1] == pytest.approx(theirs[1]) and ours[2] == theirs[2]
    m = re.search(r"improper_coeff @improper:X-X-ca-ha cvff (.+?)\s+#", lt)
    pk, phase, pn = gaff2.impropers[("X", "X", "ca", "ha")].values
    assert [pk, -1 if phase == 180 else 1, pn] == [float(v) for v in m.group(1).split()]
    m = re.search(r"pair_coeff @atom:c3 @atom:c3 lj/charmm/coul/long (\S+) (\S+)", lt)
    rstar, eps = gaff2.nonbonded["c3"].values
    assert eps == pytest.approx(float(m.group(1)))
    assert 2 * rstar / 2 ** (1 / 6) == pytest.approx(float(m.group(2)), rel=1e-12)


def test_ethanol_is_fully_direct(ethanol, tmp_path):
    from molforge.core.ff.gaff import assign_gaff
    from molforge.core.ff.lammps_params import write_params
    r = assign_gaff(ethanol, "gaff2", workdir=tmp_path)
    assert r.ok and not r.analog_terms
    assert list(ethanol.atoms["gaff_type"]) == ["c3", "c3", "oh", "hc", "hc", "hc", "h1", "h1", "ho"]
    txt = write_params(ethanol, tmp_path / "e.params").read_text()
    assert "| ANALOG" not in txt and "WARNING:" not in txt
    assert re.search(r"bond_coeff \d+ 228\.89 1\.5354 .*c3-c3 \| gaff2\.dat v2\.2\.30 \(AmberTools 26\):254", txt)


def test_analogs_require_opt_in_and_are_labelled(tmp_path):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.gaff import assign_gaff
    from molforge.core.ff.lammps_params import write_params
    smi = "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1"  # DGEBA: epoxide torsions need analogs in GAFF2
    s = from_smiles(smi, "dgeba")
    r = assign_gaff(s, "gaff2", workdir=tmp_path / "a")
    assert not r.ok and r.analog_terms
    assert all(i.fix for i in r.issues if i.severity == "error" and "analog" in i.message)
    s2 = from_smiles(smi, "dgeba")
    r2 = assign_gaff(s2, "gaff2", allow_analogs=True, workdir=tmp_path / "b")
    assert r2.ok and {i.severity for i in r2.issues if "analog" in i.message} == {"warning"}
    txt = write_params(s2, tmp_path / "d.params").read_text()
    assert "WARNING:" in txt
    # the label names the SOURCE atom types parmchk2 borrowed from, the target term, and the frcmod line
    assert re.search(r"ANALOG \(penalty [1-9][\d.]*\) from [\w*-]+ via parmchk2, for [\w-]+ \| all\.frcmod "
                     r"\(parmchk2 output from gaff2\.dat v2\.2\.30\):\d+", txt)


def test_zero_penalty_equivalents_are_accepted_by_default_as_info(tmp_path):
    """IPDA: GAFF2 ring carbons (c6) take c3 parameters with parmchk2 penalty 0 -> EQUIVALENT tier,
    accepted by default and reported as info; strict mode (allow_equivalents=False) rejects them."""
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.gaff import assign_gaff
    from molforge.core.ff.lammps_params import write_params
    smi = "CC1(C)CC(N)CC(C)(CN)C1"
    strict = assign_gaff(from_smiles(smi, "ipda"), "gaff2", workdir=tmp_path / "a", allow_equivalents=False)
    assert not strict.ok and strict.equivalent_terms and not strict.analog_terms
    s2 = from_smiles(smi, "ipda")
    r2 = assign_gaff(s2, "gaff2", workdir=tmp_path / "b")
    assert r2.ok and not any(i.severity in ("error", "warning") for i in r2.issues)
    assert any(i.severity == "info" and "equivalent-type" in i.message for i in r2.issues)
    rows = [row for kind in ("dihedral",) for row in s2.types[kind] if row.provenance and row.provenance.analog]
    assert rows and all(row.provenance.tier == "equivalent" and row.provenance.penalty == 0.0 for row in rows)
    txt = write_params(s2, tmp_path / "i.params").read_text()
    assert "NOTE:" in txt and "accepted by default" in txt
    assert "EQUIVALENT (penalty 0.0) from c3-c3-c3-hc via parmchk2, for c3-c6-c3-hc" in txt
    assert "WARNING:" not in txt


def test_high_penalty_analogs_recommend_refit(tmp_path):
    """DGEBA epoxide torsions (penalties 41.9-266): those above 50 carry a refit recommendation."""
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.gaff import REFIT_PENALTY, assign_gaff
    from molforge.core.ff.lammps_params import write_params
    s = from_smiles("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1", "dgeba")
    r = assign_gaff(s, "gaff2", allow_analogs=True, workdir=tmp_path)
    pens = [row.provenance.penalty for k in ("dihedral", "improper") for row in s.types[k]
            if row.provenance and row.provenance.tier == "analog"]
    assert any(p > REFIT_PENALTY for p in pens) and any(0 < p <= REFIT_PENALTY for p in pens)
    refit_msgs = [i for i in r.issues if "recommend a QM torsion refit" in i.message]
    assert r.refit_terms and len(refit_msgs) == len(r.refit_terms)
    low = [i for i in r.issues if "analog estimate" in i.message and "refit" not in i.message]
    assert low and all(i.severity == "warning" for i in low)
    assert "QM torsion refit is recommended" in write_params(s, tmp_path / "d.params").read_text()


def test_a_general_term_analog_names_its_source(tmp_path):
    """Methyl acetate's improper c3-o-c-os comes from parmchk2's general term ("Same as X -X -c -o", capital S);
    the label said "from ?" until 2026-11-22."""
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.gaff import assign_gaff
    s = from_smiles("COC(C)=O", "methyl_acetate")
    r = assign_gaff(s, "gaff2", allow_analogs=True, workdir=tmp_path)
    assert r.ok
    imp = [row for row in s.types["improper"] if row.provenance and row.provenance.tier == "analog"]
    assert imp and all("from ?" not in row.provenance.note for row in imp)
    assert any("X -X -c -o" in row.provenance.note for row in imp)


def test_an_analog_without_a_penalty_needs_the_opt_in_and_is_not_a_crash(ethanol, tmp_path):
    """AmberTools 25's parmchk2 writes "same as c3" for GAFF2's c6 non-bonded line with no penalty (CI 2026-12-03):
    an analog of unknown penalty, refused without the opt-in, labelled with it, never compared with the refit limit."""
    from molforge.core.ff.amber import parse_frcmod
    from molforge.core.ff.gaff import assign_gaff, parametrize_typed
    assign_gaff(ethanol, "gaff2", workdir=tmp_path / "a")
    f = tmp_path / "a" / "all.frcmod"
    text = f.read_text(encoding="latin-1")
    edited = re.sub(r"(?m)^(  c3\s+1\.9069\s+0\.1078)\s*$", r"\1             same as c3", text)
    assert edited != text
    g = tmp_path / "nopen.frcmod"
    g.write_text(edited, encoding="latin-1")
    r = parametrize_typed(ethanol, workdir=tmp_path / "b", frcmod=parse_frcmod(g))
    assert not r.ok and r.analog_terms == ["nonbonded c3"] and not r.refit_terms
    msg = [i.message for i in r.issues if i.severity == "error"]
    assert any("parmchk2 reported no penalty" in m for m in msg), msg
    r = parametrize_typed(ethanol, workdir=tmp_path / "c", frcmod=parse_frcmod(g), allow_analogs=True)
    assert r.ok and r.analog_terms == ["nonbonded c3"]


def test_parmchk2_sees_one_fragment_per_environment_of_a_long_chain_and_gives_the_same_terms(tmp_path, monkeypatch):
    """A long chain goes to parmchk2 as fragments (gaff.parmchk_atoms): parmchk2 took over 10 min for 1,269 atoms,
    3 s for 257 (2026-12-23). The terms must be exactly the whole chain's."""
    from molforge.core.build import polymer as pm
    from molforge.core.ff import gaff
    s = pm.build_chain(pm.PolymerSpec("[*:1]CC(C)([*:2])C(=O)OC", n=12), optimise=False).system
    (tmp_path / "ac").mkdir()
    types = gaff.run_antechamber(s, tmp_path / "ac", "gaff2")
    got = {}
    for tag, lim in (("whole", 10 ** 6), ("fragments", 0)):
        monkeypatch.setattr(gaff, "PARMCHK_DIRECT", lim)
        w = tmp_path / tag
        w.mkdir()
        atoms = gaff.parmchk_atoms(s, types)
        gaff.write_typed_mol2(s, types, w / "typed.mol2", atoms)
        got[tag] = (len(atoms), gaff.run_parmchk2(w))
    assert got["fragments"][0] < got["whole"][0] == s.n_atoms
    a, b = got["whole"][1], got["fragments"][1]
    for attr in ("masses", "bonds", "angles", "dihedrals", "impropers", "nonbonded"):
        assert {k: str(v) for k, v in getattr(a, attr).items()} == {k: str(v) for k, v in getattr(b, attr).items()}, attr
