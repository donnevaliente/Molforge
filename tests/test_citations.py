"""Citations (core.citations): the entries, the rules from a project's records, LAMMPS's and ORCA's own lists, and
the three ways to get the file (molforge cite, File › Export Citations…, citations.bib in job folders and bundles)."""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from molforge.core import citations as cit

FIX = Path(__file__).parent / "fixtures" / "citations"


# --------------------------------------------------------------------------- the entries
# journals whose DOI record has no volume: Dalton Trans. 2008 is cited by year and issue (Crossref, 2026-12-20)
NO_VOLUME = {"cordero2008"}


def test_every_entry_is_wellformed_and_unique():
    keys, dois = set(), set()
    for ref, e in cit.REFS.items():
        assert e.count("{") == e.count("}"), ref
        assert re.match(r"^@(article|misc|inproceedings)\{\w+,\n", e), ref
        key = cit._key(e)
        assert key and key not in keys, ref
        keys.add(key)
        d = cit._doi(e)
        if d:
            assert d not in dois, ref
            dois.add(d)
        assert ref in cit.WHAT
        if e.startswith("@article"):                          # the journal records: every field from the DOI record
            for f in ("author", "title", "journal", "year", "volume", "doi"):
                if f == "volume" and ref in NO_VOLUME:
                    continue
                assert re.search(rf"^\s+{f} = \{{", e, re.M), (ref, f)
    assert len(dois) == len([e for e in cit.REFS.values() if cit._doi(e)])


def test_a_few_entries_against_their_records():
    """Spot checks against the DOI records read on 2026-11-29 (and the antechamber README's request)."""
    assert "pages = {1157--1174}" in cit.REFS["gaff"] and "volume = {25}" in cit.REFS["gaff"]
    assert "Comparison of simple potential functions for simulating liquid water" in cit.REFS["tip3p"]
    assert "doi = {10.1016/j.cpc.2021.108171}" in cit.REFS["lammps"] and "pages = {108171}" in cit.REFS["lammps"]
    assert "PACKMOL: A package for building initial configurations" in cit.REFS["packmol"]
    assert "pages = {e1606}" in cit.REFS["orca5"] and "Version 5.0" in cit.REFS["orca5"]


# --------------------------------------------------------------------------- the rules
GAFF_RESP = {"smiles": "CCO", "optimisation": {"force_field": "UFF", "engine": "Open Babel (isolated worker)"},
             "forcefield": {"name": "GAFF2", "citation": "Wang, Wolf, Caldwell, Kollman, Case, J. Comput. Chem. 2004"},
             "charges": {"method": "RESP HF/6-31G*", "model": "resp"}, "packing": {"tool": "Packmol 21.2.3"}}


def test_a_gaff2_resp_box_names_its_programs_and_methods():
    c = cit.Citations()
    cit.from_meta(c, GAFF_RESP, "system/system.cjson")
    assert set(c.why) == {"rdkit", "etkdg3", "etkdg", "openbabel", "uff", "gaff", "antechamber", "ambertools", "resp",
                          "orca5", "xtb", "gfn2", "packmol"}
    assert not c.notes                                                # GAFF's free-text citation is the GAFF entry
    assert c.why["resp"] == ["RESP charges (system/system.cjson)"]


@pytest.mark.parametrize("meta, want, notes", [
    ({"forcefield": {"name": "OPLS-AA"}}, {"oplsaa", "foyer"}, 0),
    ({"forcefield": {"name": "PCFF"}}, {"pcff", "pcff2"}, 0),
    ({"forcefield": {"name": "COMPASS"}}, {"compass"}, 0),
    ({"forcefield": {"name": "PCFF-IFF"}, "iff_model": {"file": "x.car"}}, {"iff", "pcff", "pcff2"}, 0),
    ({"forcefield": {"name": "TIP3P"}}, {"tip3p"}, 0),
    ({"forcefield": {"name": "MACE-OFF24 (medium)", "kind": "mace", "citation": "Kovács et al., MACE-OFF: …"}},
     {"mace", "mace_design", "maceoff"}, 0),
    ({"forcefield": {"name": "MACE-MP-0b3 (medium)", "kind": "mace", "citation": "… arXiv:2401.00096 (MACE-MP)"}},
     {"mace", "mace_design", "macemp"}, 0),
    ({"forcefield": {"name": "my model", "kind": "mace", "citation": "Doe et al. 2026"}}, {"mace", "mace_design"}, 1),
    ({"forcefield": {"name": "Tersoff (SiC.tersoff)", "kind": "tersoff", "citation": "Tersoff 1989"}}, set(), 1),
    ({"forcefield": {"name": "uma-s-1p2p1", "kind": "fairchem", "citation": ""}}, {"uma"}, 0),
    ({"forcefield": {"name": "my fine-tune", "kind": "fairchem", "citation": "Doe 2027"}}, set(), 1),
    ({"charges": {"model": "chelpg"}}, {"chelpg", "orca5"}, 0),
    ({"charges": {"model": "gasteiger"}}, {"gasteiger", "rdkit"}, 0),
    ({"import": {"file": "x.pdb", "reader": "Open Babel (separate process): …"}}, {"openbabel"}, 0),
    ({"import": {"file": "x.cif", "reader": "ASE"}, "smiles": "C"}, {"ase"}, 0),       # read, not embedded
    ({"polymer": {"repeat": "[*:1]OCC[*:2]"}}, {"rdkit", "etkdg3", "etkdg"}, 0),
    ({"crosslink": {"engine": "bond/react", "recipe": "r", "citations": ["Smith 2020"]}}, {"bondreact", "reacter"}, 1),
    ({"crosslink": {"engine": "loop", "recipe": "r"}}, set(), 0),                    # MolForge's own loop
    ({"forcefields": {"combination": "Doe et al. (the GAFF2 + X combination)"}}, set(), 1),
])
def test_other_records(meta, want, notes):
    c = cit.Citations()
    cit.from_meta(c, meta, "x")
    assert set(c.why) == want and len(c.notes) == notes


def test_qm_levels():
    assert [r for r, _ in cit.level_refs("HF-3c TightSCF")] == ["hf3c"]
    assert [r for r, _ in cit.level_refs("r2SCAN-3c TightSCF")] == ["r2scan3c"]
    assert [r for r, _ in cit.level_refs("XTB2")] == ["xtb", "gfn2"]
    assert cit.level_refs("B3LYP D3BJ def2-TZVP") == []                # ORCA's own .bibtex lists these after the run


# --------------------------------------------------------------------------- the programs' own lists
def test_lammps_log_block_is_read_and_merged_by_its_doi():
    c = cit.Citations()
    cit.from_lammps_log(c, "Step Temp\n" + (FIX / "log_29Aug2024_cite_block.txt").read_text(encoding="utf-8"),
                        "jobs/x/log.lammps")
    assert list(c.why) == ["typelabel"] and not c.external        # its DOI line pairs it with the Gissinger 2024 entry
    assert c.why["typelabel"] == ["listed by LAMMPS in jobs/x/log.lammps"]


def test_a_lammps_entry_without_a_known_doi_is_kept_as_written():
    block = ("CITE-CITE-CITE-CITE\n\nYour simulation uses code contributions which should be cited:\n\n"
             "- fix foo: https://doi.org/10.9999/foo.1\n\n@Article{Foo25,\n author = {A. Foo},\n title = {Foo},\n"
             " journal = {J. Foo},\n year = 2025\n}\n\nCITE-CITE-CITE-CITE\n")
    c = cit.Citations()
    cit.from_lammps_log(c, block, "log.lammps")
    (key,) = c.external
    entry, why = c.external[key]
    assert key == "Foo25" and "doi = {10.9999/foo.1}" in entry and why == ["listed by LAMMPS in log.lammps"]


def test_orca_lists_are_merged_and_deduplicated():
    text = (FIX / "orca_6.0.1_opt.bibtex").read_text(encoding="utf-8")
    c = cit.Citations()
    cit.from_bibtex(c, text, "listed by ORCA in a/opt.bibtex")
    cit.from_bibtex(c, text, "listed by ORCA in a/p00.bibtex")
    assert "orca5" in c.why                                            # ORCA's RN204 is the Neese 2022 entry
    assert len(c.external) == 8 and all(len(r) == 2 for _, r in c.external.values())
    assert "RN204" not in c.external


# --------------------------------------------------------------------------- the file
def test_the_bibtex_file_says_what_each_entry_was_used_for():
    c = cit.Citations()
    cit.from_meta(c, GAFF_RESP, "system/system.cjson")
    c.note("Smith 2020, the reaction", "recipe r")
    text = c.bibtex("the MolForge project p")
    assert text.startswith("% Citations for the MolForge project p, written by MolForge.")
    assert "%   Smith 2020, the reaction  [recipe r]" in text
    assert "% used for: RESP charges (system/system.cjson)\n@article{Bayly1993," in text
    assert len(cit._entries(text)) == len(c) == 13


# --------------------------------------------------------------------------- a project, its jobs and bundles
def _ethanol(tmp_path):
    from .test_cli_commands import _ethanol_project
    return _ethanol_project(tmp_path)


@pytest.mark.packmol
def test_cite_command_on_a_project(tmp_path):
    from .test_cli_commands import _ok
    proj = _ethanol(tmp_path)
    out = _ok(["cite", proj.root])
    bib = proj.root / "citations.bib"
    assert bib.exists() and "references written to" in out and "Martinez2009: Packmol" in out
    text = bib.read_text(encoding="utf-8")
    for key in ("Thompson2022", "Wang2004", "Gasteiger1980", "Martinez2009", "RDKit"):
        assert f"{{{key}," in text, key
    assert "Bayly1993" not in text                                     # Gasteiger here, not RESP
    shown = _ok(["cite", proj.root, "--show"])
    assert shown.strip() == text.strip()
    _ok(["cite", proj.root, "-o", tmp_path / "refs" / "p.bib"])
    assert (tmp_path / "refs" / "p.bib").read_text(encoding="utf-8") == text


@pytest.mark.packmol
def test_a_staged_job_carries_its_citations_inside_its_input_hash(tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.project import git_tree_sha1
    proj = _ethanol(tmp_path)
    st = __import__("molforge.core.session", fromlist=["load"]).load(proj)
    job = proj.stage_job("ethanol", wf.job_inputs(st.files))
    text = (job.dir / "citations.bib").read_text(encoding="utf-8")
    assert "{Thompson2022," in text and "{Martinez2009," in text and "this job's input files" in text
    assert git_tree_sha1(job.dir) == job.input_hash


@pytest.mark.packmol
@pytest.mark.lammps
def test_a_local_run_adds_what_lammps_listed(tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.session import load
    proj = _ethanol(tmp_path)
    job, r, v = wf.run_local(proj, load(proj).files, accel="cpu", threads=1)
    assert v.ok and r is not None and r.returncode == 0
    log = (job.dir / "log.lammps").read_text(encoding="utf-8")
    assert "CITE-CITE-CITE" in log                                     # no -nocite any more
    text = (job.dir / "citations.bib").read_text(encoding="utf-8")
    assert "% used for: listed by LAMMPS in this job's log.lammps" in text and "{Gissinger2024," in text
    c = cit.for_project(proj)
    assert any("listed by LAMMPS in jobs/" in w for w in c.why["typelabel"])


def test_saved_pipelines_name_their_libraries(tmp_path):
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", "p")
    (proj.root / "analysis").mkdir(exist_ok=True)
    (proj.root / "analysis" / "analysis_rdf.py").write_text(
        "from molforge.core.analysis.pipeline import *\nsource = LammpsDump(path='x.lammpstrj')\n"
        "pipeline = Pipeline(source, [RDF(cutoff=8.0), FreeVolume()])\n", encoding="utf-8")
    c = cit.for_project(proj)
    assert c.why["freud"] == ["the Radial distribution function modifier (analysis/analysis_rdf.py)",
                              "the Free volume modifier (analysis/analysis_rdf.py)"]
    assert "scipy" in c.why and "lammps" not in c.why                  # no protocol, no job: no LAMMPS


def test_qm_bundle_writers_name_orca_and_the_level(tmp_path):
    c = cit.of(("orca5", "x"), *cit.level_refs("HF-3c"))
    p = cit.write_job(None, tmp_path, "the bundle b", c)
    text = p.read_text(encoding="utf-8")
    assert "{Neese2022," in text and "{Sure2013," in text and "Thompson2022" not in text   # no LAMMPS input here


def test_write_job_never_fails_the_job(tmp_path, monkeypatch):
    monkeypatch.setattr(cit, "for_job", lambda *a, **k: 1 / 0)
    assert cit.write_job(None, tmp_path) is None


# --------------------------------------------------------------------------- the window
@pytest.mark.gui
@pytest.mark.packmol
def test_file_export_citations(qtbot, tmp_path):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    proj = _ethanol(tmp_path)
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    assert any(a.text() == "Export Citations…" for a in w.actions_registry)
    assert w.export_citations(str(tmp_path / "x.bib"), modal=False) is None            # no project open yet
    w.open_path(proj.root)
    d = w.export_citations(str(tmp_path / "x.bib"), modal=False)
    assert d is not None and (tmp_path / "x.bib").exists()
    from PySide6.QtWidgets import QPlainTextEdit
    shown = d.findChild(QPlainTextEdit).toPlainText()
    assert "Thompson2022: LAMMPS" in shown and "Martinez2009: Packmol" in shown
    d.close()


def test_a_cure_log_lists_gpu_and_bond_react_papers_each_under_its_feature():
    """A real cure on the GPU package (2026-11-29): each '- feature:' line names its DOIs; the bond/react and
    type-label entries merge with the checked ones, the GPU package's are kept as LAMMPS wrote them."""
    c = cit.Citations()
    cit.from_lammps_log(c, (FIX / "log_29Aug2024_cure_gpu_bondreact.txt").read_text(encoding="utf-8"), "cure/log.lammps")
    assert {"typelabel", "bondreact", "reacter"} <= set(c.why)
    assert {"Brown11", "Brown12", "Brown13", "Trung15", "Trung17", "Nikolskiy19"} <= set(c.external)
    assert not {"Gissinger17", "Gissinger20"} & set(c.external)          # merged into Gissinger2017/2020
    assert any("REACTER" in cit._title(e) for e, _ in c.external.values())   # the 2024 REACTER paper: its own
    assert "Trung17: GPU-Accelerated Tersoff Potentials" in "\n".join(c.summary())
