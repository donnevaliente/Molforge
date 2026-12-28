"""Phase 1.5: reopening a project restores molecule, box, typing, protocol and run history from files."""
from __future__ import annotations

import json

import numpy as np
import pytest

from molforge.core import session
from molforge.core import workflow as wf
from molforge.core.ff.lammps_params import write_params
from molforge.core.io.cjson import from_dict, read_cjson, to_dict
from molforge.core.io.lammps_data import write_data
from molforge.core.project import Project

pytestmark = [pytest.mark.amber, pytest.mark.packmol]


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    root = tmp_path_factory.mktemp("proj")
    proj = Project.create(root, "restore")
    mol = wf.build_molecule("CCO", "ethanol", steps=200)
    res = wf.parametrize(mol, "gasteiger", workdir=proj.path(".molforge", "cache", "ff"))
    box = wf.pack_box(mol, 20, 0.6, workdir=proj.path(".molforge", "cache", "packmol"))
    info = {"count": 20, "density": 0.6, "box_length": box.box_length, "min_d": box.min_distance}
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=100, npt_steps=100)
    files = wf.write_project_files(proj, mol, box.system, prot, typing=res, box_info=info)
    originals = {f: f.read_bytes() for f in (files.data, files.params, files.protocol)}
    return proj, mol, box.system, res, files, originals


def test_cjson_round_trip_is_lossless(built):
    _, mol, box, *_ = built
    for s in (mol, box):
        t = from_dict(json.loads(json.dumps(to_dict(s))))
        assert t.n_atoms == s.n_atoms and list(t.atoms) == list(s.atoms)
        for k in s.atoms:
            assert np.array_equal(t.atoms[k], s.atoms[k]), k
        for k in s.topology:
            for c in s.topology[k]:
                assert np.array_equal(t.topology[k][c], s.topology[k][c]), (k, c)
        for kind in s.types:
            assert [(r.label, r.params, r.style, r.mass, r.provenance) for r in t.types[kind]] == \
                   [(r.label, r.params, r.style, r.mass, r.provenance) for r in s.types[kind]]
        assert (t._next_uid, t._next_bond_uid) == (s._next_uid, s._next_bond_uid)


def test_cjson_standard_part_reads_without_the_extension(built):
    """What Avogadro 2 sees: elements, coordinates, bonds (and our reader accepts plain CJSON)."""
    _, mol, *_ = built
    d = to_dict(mol)
    d.pop("molforge")
    s = from_dict(d)
    assert np.array_equal(s.elements, mol.elements) and np.allclose(s.positions, mol.positions)
    assert np.array_equal(s.topology["bonds"]["atoms"], mol.topology["bonds"]["atoms"])


def test_reopen_restores_state_and_regenerates_identical_files(built, tmp_path):
    proj, mol, box, res, files, originals = built
    st = session.load(Project.open(proj.root))
    assert st.molecule is not None and st.molecule.name == "ethanol"
    assert list(st.molecule.atoms["gaff_type"]) == list(mol.atoms["gaff_type"])
    assert st.typing is not None and st.typing.ok and st.typing.system is st.molecule
    assert [str(i) for i in st.typing.issues] == [str(i) for i in res.issues]
    assert st.box is not None and st.box.n_atoms == box.n_atoms and st.box_info["count"] == 20
    assert st.protocol is not None and len(st.protocol.stages()) == 3
    assert st.files is not None and st.files.data == files.data and st.files.protocol == files.protocol
    assert st.protocol.to_script().encode() == originals[files.protocol]
    assert write_data(st.box, tmp_path / "d", "full").read_bytes() == originals[files.data]
    assert write_params(st.box, tmp_path / "p").read_bytes() == originals[files.params]
    # regenerating in place changes nothing: no new commit (the commit is skipped as "nothing to commit")
    head = proj.git("rev-parse", "HEAD").stdout.strip()
    wf.write_project_files(proj, st.molecule, st.box, st.protocol, typing=st.typing, box_info=st.box_info)
    assert proj.git("rev-parse", "HEAD").stdout.strip() == head
    assert proj.git("status", "--porcelain").stdout.strip() == ""
    assert st.modified == []


def test_open_refuses_non_projects(tmp_path):
    with pytest.raises(FileNotFoundError):
        Project.open(tmp_path)
    assert not (tmp_path / ".git").exists() and not (tmp_path / "molforge.toml").exists()


def test_hand_edited_derived_file_is_detected(built):
    proj, *_ , files, originals = built
    try:
        files.params.write_bytes(originals[files.params] + b"# my edit\n")
        assert session.modified_derived(proj) == ["forcefield/ethanol.params"]
    finally:
        files.params.write_bytes(originals[files.params])
    assert session.modified_derived(proj) == []


def test_jobs_of_a_dead_session_become_interrupted(built):
    proj, *_ , files, _ = built
    job = proj.stage_job("ethanol", {"in.protocol": files.protocol})
    job.update("running", "local gpu")
    con = proj._db()
    con.execute("UPDATE jobs SET owner_pid=?, owner_host=? WHERE id=?", (4_000_000, "elsewhere", job.id))
    con.commit()
    live = proj.stage_job("ethanol", {"in.protocol": files.protocol})   # owned by this (alive) process
    live.update("running", "local gpu")
    assert Project.open(proj.root).jobs()  # opening runs the recovery
    status = {j["id"]: j["status"] for j in proj.jobs()}
    assert status[job.id] == "interrupted" and status[live.id] == "running"
    row = next(j for j in proj.jobs() if j["id"] == live.id)
    assert not row["job_dir"].startswith(("/", "C:", "c:")) and proj.job_dir(row) == live.dir


def test_cluster_jobs_are_never_interrupted_by_closing_the_gui(built):
    """A cluster job keeps running when MolForge closes: reopening lists it for a scheduler check."""
    proj, *_ , files, _ = built
    job = proj.stage_job("ethanol", {"in.protocol": files.protocol}, backend="slurm")
    job.update("running", "sbatch 123", owner_pid=4_000_000, owner_host="elsewhere", scheduler_id="123")
    reopened = Project.open(proj.root)
    row = next(j for j in reopened.jobs() if j["id"] == job.id)
    assert row["status"] == "running"
    assert job.id in [j["id"] for j in reopened.pending_cluster_jobs()]
    assert job.id not in session.load(reopened).interrupted


def test_molecule_cjson_carries_types_and_provenance(built):
    proj, mol, *_ = built
    s = read_cjson(proj.path("structures", "ethanol.cjson"))
    rows = list(s.types["bond"])
    assert rows and all(r.provenance and r.provenance.line for r in rows)
