"""ADR-0050 step A3: a protocol on a fairchem model (UMA) as lmp_fc stages. These tests check the stage inputs, the
config and the driver's checks without fairchem; tests/test_fairchem.py runs the chain with lmp_fc on the tiny model."""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from molforge.core.potentials import (
    fc_chain,
    fc_run,  # the job's driver (standard library only)
)
from molforge.core.protocol.script import Protocol, Settings
from molforge.core.protocol.stages import RawBlock

CTX = {"units": "metal", "atom_style": "atomic", "type_elements": "O H"}
DATA = """water box

6 atoms
2 atom types

0 6 xlo xhi
0 6 ylo yhi
0 6 zlo zhi

Atom Type Labels

1 O
2 H

Masses

1 15.999  # O
2 1.008  # H

Atoms  # atomic

1 1 1.0 1.0 1.0 0 0 0
2 2 1.96 1.0 1.0 0 0 0
3 2 0.76 1.93 1.0 0 0 0
4 1 4.0 4.0 4.0 0 0 0
5 2 4.96 4.0 4.0 0 0 1
6 2 3.76 4.93 4.0 0 0 0
"""


def _protocol(*stages, final=True) -> str:
    p = Protocol(name="t", settings=Settings(styles=["units           metal", "atom_style      atomic",
                                                     "boundary        p p p"], data_file="data.w",
                                             params_file="w.potential.in", T_init=300.0), ctx=dict(CTX))
    for kind, kw in stages:
        p.add(kind, **kw)
    if final:
        p.blocks.append(RawBlock("# final state\nwrite_data      final.data nocoeff"))
    return p.to_script()


def _pot(stress=False):
    return SimpleNamespace(name="tiny", sha256="0" * 64,
                           extra={"trained": {"omol": ["energy", "forces"] + (["stress"] if stress else [])}})


def test_each_md_stage_is_its_own_input_with_its_state_written_by_its_run():
    text = _protocol(("minimize", {"maxiter": 50}), ("nvt", {"steps": 100, "dump_every": 10}),
                     ("nvt", {"steps": 200, "dump_every": 0}))
    st = fc_chain.steps(text, CTX, "data.w", stress_trained=False)
    assert [s["kind"] for s in st] == ["minimize", "md", "md"]
    m, a, b = st
    assert m["data_in"] == "data.w" and m["data_out"] == "data.s1" and m["steps"] == 50
    assert m["fmax_eV_A"] == pytest.approx(1e-8 * 0.0433641)
    ta, tb = a["text"].splitlines(), b["text"].splitlines()
    assert "read_data       data.s1" in ta and "velocity" in a["text"]                  # after the minimisation
    assert "read_restart    restart.s2" in tb and "velocity" not in b["text"]          # the state carries on
    assert ta[-1] == 'run             ${s2_steps} every ${s2_steps} "write_restart restart.s2"'
    assert tb[-1] == ('run             ${s3_steps} every ${s3_steps} "write_restart restart.s3" '
                      '"write_data final.data nocoeff"')
    for t in (ta, tb):
        code = [ln for ln in t if ln and not ln.startswith("#")]
        assert sum(ln.startswith("run") for ln in code) == 1 and code[-1].startswith("run")   # nothing after the run
        assert not any(ln.startswith(("unfix", "undump", "pair_style", "minimize")) for ln in code)
        assert "variable        fc_pe equal f_ext_fc" in t
        assert "thermo_modify   colname v_fc_pe PotEng colname v_fc_etotal TotEng format float %.6f flush yes" in t
        assert not any(" press" in ln for ln in t if ln.startswith("thermo_style"))       # no virial in NVT
    assert "log             log.s2.lammps" in ta and "dump            s2_dump" in a["text"]


def test_npt_needs_a_trained_stress_and_prints_the_pressure_when_it_has_one():
    text = _protocol(("nvt", {"steps": 10}), ("npt", {"steps": 10}))
    with pytest.raises(fc_chain.FcChainError, match="no trained stress"):
        fc_chain.steps(text, CTX, "data.w", stress_trained=False)
    st = fc_chain.steps(text, CTX, "data.w", stress_trained=True)
    thermo = next(ln for ln in st[1]["text"].splitlines() if ln.startswith("thermo_style"))
    assert " press " in f" {thermo} " and st[1]["npt"]


def test_an_nve_stage_continues_the_nvt_with_its_velocities():
    st = fc_chain.steps(_protocol(("nvt", {"steps": 10}), ("nve", {"steps": 20, "timestep": 0.5})), CTX, "data.w",
                        stress_trained=False)
    t = st[1]["text"]
    assert "read_restart    restart.s1" in t and "velocity" not in t and "fix             s2_int all nve" in t
    assert "colname v_fc_etotal TotEng" in t and " press " not in t


def test_what_cannot_run_under_lmp_fc_is_refused():
    with pytest.raises(fc_chain.FcChainError, match="raw LAMMPS block"):
        p = Protocol.from_script(_protocol(("nvt", {"steps": 10}), final=False), CTX)
        p.blocks.append(RawBlock("fix extra all momentum 100 linear 1 1 1"))
        fc_chain.steps(p.to_script(), CTX, "data.w", False)
    with pytest.raises(fc_chain.FcChainError, match="before the MD stages"):
        fc_chain.steps(_protocol(("nvt", {"steps": 10}), ("minimize", {})), CTX, "data.w", False)
    with pytest.raises(fc_chain.FcChainError, match="no MD stage"):
        fc_chain.steps(_protocol(("minimize", {})), CTX, "data.w", False)
    with pytest.raises(fc_chain.FcChainError, match="metal units"):
        fc_chain.steps(_protocol(("nvt", {"steps": 10})).replace("units           metal", "units           real"),
                       {**CTX, "units": "real"}, "data.w", False)


def test_the_config_names_the_local_checkpoint_task_charge_spin_and_precision():
    t = fc_chain.config_text(fc_chain.FcOptions("omol", -1, 2, "fp32", "cuda"), "uma-s-1p2p1.pt")
    assert 'path: "uma-s-1p2p1.pt"' in t and "task_name: omol" in t and "charge: -1" in t and "spin: 2" in t
    assert "tf32: false" in t and "merge_mole: true" in t and "auto_add_default_untrained_tasks: false" in t
    assert "execution_mode" not in t and "pretrained_checkpoint_path_from_name" not in t
    t2 = fc_chain.config_text(fc_chain.FcOptions("omol", 0, 1, "tf32", "cpu", "general"), "m.pt")
    assert "tf32: true" in t2 and "device: cpu" in t2 and 'execution_mode: "general"' in t2
    assert "activation_checkpointing: false" in t and "activation_checkpointing: false" in t2


def test_activation_checkpointing_is_automatic_by_the_box_s_atoms(tmp_path):
    """ADR-0050 A6 (2026-12-22): UMA-S 1.2.1 in TF32 on an A100-40GB fit 3,072 atoms without checkpointing, not 4,608."""
    said = []
    for n, want in ((3072, False), (3073, True)):
        d = tmp_path / f"data.{n}"
        d.write_text(f"LAMMPS data file\n\n{n} atoms\n2 atom types\n", encoding="utf-8")
        o = fc_chain.FcOptions("omol", 0, 1, "tf32", "cuda")
        assert o.activation_checkpointing is None                       # automatic unless asked
        assert fc_chain.resolve_checkpointing(o, d, said.append).activation_checkpointing is want
        forced = fc_chain.FcOptions("omol", 0, 1, "tf32", "cuda", None, not want)
        assert fc_chain.resolve_checkpointing(forced, d).activation_checkpointing is (not want)   # a choice stands
    assert "3,072 atoms" in said[0] and "off" in said[0] and "on (automatic" in said[1]
    assert fc_chain.data_atoms(tmp_path / "data.3073") == 3073


def test_activation_checkpointing_is_a_run_option_recorded_in_the_config():
    """The A6 pilot (2026-12-20): UMA-S 1.2.1 in TF32 ran out of memory on an A100-40GB at 6,144 atoms without it."""
    o = fc_chain.FcOptions("omol", 0, 1, "tf32", "cuda", None, True)
    assert "activation_checkpointing: true" in fc_chain.config_text(o, "m.pt")
    from molforge.core.remote.speeds import fc_kind_of
    assert fc_kind_of("tf32", True) == "fairchem-tf32-ckpt" and fc_kind_of("fp32") == "fairchem-fp32"


def test_write_puts_the_chain_the_driver_and_the_worker_in_the_job(tmp_path):
    (tmp_path / "data.w").write_text(DATA, encoding="utf-8")
    inc = tmp_path / "w.potential.in"
    inc.write_text("# Potential: tiny (fairchem (UMA)), sha256 " + "0" * 64 + "\n# Types: 1=O 2=H; written by MolForge\n", encoding="utf-8")
    (tmp_path / "tiny.pt").write_bytes(b"x")
    files = fc_chain.write(tmp_path / "job", _protocol(("minimize", {}), ("nvt", {"steps": 10})), CTX,
                           tmp_path / "data.w", inc, tmp_path / "tiny.pt", _pot(),
                           fc_chain.FcOptions("omol", 0, 1))
    assert set(files) == {"molforge_fc.yaml", "stage.s2.in", "fc_chain.json", "fc_run.py", "ase_worker.py"}
    chain = json.loads(files["fc_chain.json"].read_text())
    assert chain["type_elements"] == ["O", "H"] and chain["checkpoint"] == str(tmp_path / "tiny.pt")
    assert [s["name"] for s in chain["steps"]] == ["s1", "s2"] and "text" not in chain["steps"][1]
    assert fc_chain.run_command() == "python -I fc_run.py fc_chain.json"


def test_the_driver_converts_the_data_file_for_ase_and_back(tmp_path):
    d = tmp_path / "data.w"
    d.write_text(DATA, encoding="utf-8")
    fc_run.data_to_extxyz(d, ["O", "H"], tmp_path / "a.extxyz")
    lines = (tmp_path / "a.extxyz").read_text().splitlines()
    assert lines[0] == "6" and 'Lattice="6.0 0 0 0.0 6.0 0 0.0 0.0 6.0"' in lines[1]
    assert lines[2].split()[0] == "O" and lines[3].split()[0] == "H"
    moved = lines[:2] + [f"{ln.split()[0]} {float(ln.split()[1]) + 0.1} {ln.split()[2]} {ln.split()[3]}" for ln in lines[2:]]
    (tmp_path / "b.extxyz").write_text("\n".join(moved) + "\n", encoding="utf-8")
    fc_run.extxyz_into_data(d, tmp_path / "b.extxyz", tmp_path / "data.out")
    out = (tmp_path / "data.out").read_text()
    assert "1 1 1.100000 1.000000 1.000000 0 0 0" in out and "5 2 5.060000 4.000000 4.000000 0 0 0" in out
    assert out.split("Atoms")[0] == DATA.split("Atoms")[0]                       # header, labels and masses kept


def test_the_driver_fails_a_stage_on_a_traceback_or_a_frozen_energy(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    log = ["Step Time Temp PotEng KinEng TotEng", "0 0 300 -1.5 0.2 -1.3", "5 0.0025 301 -1.4 0.1 -1.3",
           "10 0.005 302 -1.45 0.15 -1.3", "Loop time of 1 on 1 procs for 10 steps with 6 atoms"]
    Path("log.s2.lammps").write_text("\n".join(log) + "\n", encoding="utf-8")
    step = {"log": "log.s2.lammps", "restart": "restart.s2"}
    assert fc_run.check_md(step, "ok") == "no restart.s2 at the end of the run"
    Path("restart.s2").write_bytes(b"r")
    assert fc_run.check_md(step, "ok") is None
    assert "traceback" in fc_run.check_md(step, "...\nTraceback (most recent call last):\n  ...")
    oom = fc_run.check_md(step, "Traceback (most recent call last):\ntorch.OutOfMemoryError: CUDA out of memory.")
    assert "ran out of memory" in oom and "--fc-activation-checkpointing" in oom
    frozen = [log[0]] + [f"{k} 0 300 0 0.2 0.2" for k in range(0, 15, 5)]
    Path("log.s2.lammps").write_text("\n".join(frozen) + "\n", encoding="utf-8")
    assert "stays at 0.0" in fc_run.check_md(step, "ok")


def test_a_fairchem_system_exports_as_a_bundle_of_lmp_fc_stages(tmp_path, monkeypatch):
    from molforge.core import workflow as wf
    from molforge.core.potentials import library
    from molforge.core.potentials.kinds import LMP_FC_MARK
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.profile import ClusterProfile, LammpsEnv, LammpsInstall
    from molforge.core.remote.scheduler import Resources
    p = ClusterProfile(alias="mock", host="login.example.edu", user="alice", home="/home/alice",
                       workdir="/work/alice/molforge", scheduler="slurm", lammps=LammpsInstall(exe="lmp"),
                       gpu_partitions=["gpu"], partitions=[{"name": "single", "default": True}], su_per_gpu_hour=64.0)
    p.set_env(LammpsEnv("fairchem", "conda", LammpsInstall(exe="lmp", packages=["PYTHON", "MOLECULE"],
                                                           styles={"fix": ["external", "nvt", "npt"],
                                                                   "atom": ["atomic"]}),
                        conda_prefix="/work/alice/molforge/envs/fairchem", conda_exe="/c/bin/conda"))
    p.save()
    proj = Project.create(tmp_path / "proj", "uma")
    data = proj.path("system", "data.w")
    data.write_text(DATA, encoding="utf-8")
    inc = proj.path("forcefield", "w.potential.in")
    inc.write_text(f"# Potential: tiny (fairchem (UMA)), sha256 {'a' * 64}\n# File: tiny.pt sha256 {'a' * 64}\n"
                   f"# Types: 1=O 2=H; written by MolForge\n{LMP_FC_MARK}\n")
    proj.path("forcefield", "tiny.pt").write_bytes(b"x")
    proto = proj.path("protocol", "in.w")
    proto.write_text(_protocol(("minimize", {}), ("nvt", {"steps": 10})), encoding="utf-8")
    pot = SimpleNamespace(name="tiny", sha256="a" * 64, files={"file": "tiny.pt"},
                          extra={"datasets": ["omol"], "trained": {"omol": ["energy", "forces"]}})
    monkeypatch.setattr(library, "get", lambda sha, missing_ok=False: pot)
    monkeypatch.setattr(wf, "project_protocol_ctx", lambda project: dict(CTX))  # the box the protocol was written for
    pf = wf.ProjectFiles(data, inc, proto, proj.path("structures"))
    assert fc_chain.potential_of_files(pf) is pot
    with pytest.raises(wf.NoLocalRoute, match="lmp_fc"):
        wf.check_local_route(pf)
    res = Resources(partition="gpu", gpus=1, cpus_per_task=4, walltime_min=60, account="acct", env="fairchem")
    with pytest.raises(fc_chain.FcChainError, match="GPU"):
        rb.export_files(proj, pf, p, res.__class__(**{**res.__dict__, "gpus": 0}), "w")
    opts = fc_chain.options_for(pot, None, -1, 2)
    out = rb.export_files(proj, pf, p, res, "w", fairchem=opts)
    folder = out[0].folder
    job = (folder / "job.slurm").read_text()
    assert "python -I fc_run.py fc_chain.json" in job and "lmp -in in.protocol" not in job
    assert "conda activate /work/alice/molforge/envs/fairchem" in job and "--gres=gpu:1" in job
    for f in ("molforge_fc.yaml", "stage.s2.in", "fc_chain.json", "fc_run.py", "ase_worker.py", "data.w",
              "w.potential.in", "in.protocol"):
        assert (folder / f).exists(), f
    assert not (folder / "tiny.pt").exists()            # the job reads the cluster's one copy
    ck = f"/work/alice/molforge/checkpoints/{'a' * 64}.pt"
    cfg = (folder / "molforge_fc.yaml").read_text()
    assert "charge: -1" in cfg and "spin: 2" in cfg and f'path: "{ck}"' in cfg
    assert json.loads((folder / "fc_chain.json").read_text())["checkpoint"] == ck
    readme = (folder / "README.txt").read_text()
    assert "fairchem model (ADR-0050 step A3)" in readme and "s1 (ASE minimisation), s2 (lmp_fc)" in readme
    assert "not in this bundle" in readme and f"alice@login.example.edu:{ck}" in readme
    row = next(j for j in proj.jobs() if j["id"] == out[0].job.id)
    assert json.loads(row["provenance"])["fairchem"]["options"]["charge"] == -1


class _FakeSession:
    """What upload_checkpoint and submit_bundle ask of a session: run, put, makedirs (no network)."""
    def __init__(self, sizes=None):
        self.sizes, self.cmds, self.puts = dict(sizes or {}), [], []

    def run(self, cmd, login=True, timeout=120):
        self.cmds.append(cmd)
        if cmd.startswith("stat"):
            path = cmd.split()[3].strip("'")
            return SimpleNamespace(stdout=str(self.sizes.get(path, "")), stderr="", exit_status=0)
        return SimpleNamespace(stdout="", stderr="", exit_status=0)

    def put(self, local, remote):
        self.puts.append((Path(local).name, str(remote)))

    def makedirs(self, remote):
        pass


def test_the_checkpoint_is_uploaded_once_under_its_sha256(tmp_path):
    ck = tmp_path / "uma.pt"
    ck.write_bytes(b"12345")
    pot = SimpleNamespace(name="uma", sha256="b" * 64, path=lambda role: ck)
    prof = SimpleNamespace(alias="c", workdir="/work/alice/molforge")
    dest = f"/work/alice/molforge/checkpoints/{'b' * 64}.pt"
    s = _FakeSession()
    got, sent = fc_chain.upload_checkpoint(s, prof, pot)
    assert (str(got), sent) == (dest, True)
    assert s.puts == [("uma.pt", dest + ".part")] and any(c.startswith("mv -f") and c.endswith(dest) for c in s.cmds)
    s2 = _FakeSession({dest: 5})                         # the same size is there: not sent again
    assert fc_chain.upload_checkpoint(s2, prof, pot)[1] is False and s2.puts == []
    with pytest.raises(fc_chain.FcChainError, match="job area"):
        fc_chain.cluster_checkpoint(SimpleNamespace(alias="c", workdir=""), "b" * 64)


def test_the_driver_refuses_a_missing_or_changed_checkpoint(tmp_path):
    import hashlib
    ck = tmp_path / "m.pt"
    chain = {"checkpoint": str(ck), "checkpoint_sha256": hashlib.sha256(b"model").hexdigest()}
    assert "upload-checkpoint" in fc_run.check_checkpoint(chain)
    ck.write_bytes(b"other")
    assert "not " + chain["checkpoint_sha256"] in fc_run.check_checkpoint(chain)
    ck.write_bytes(b"model")
    assert fc_run.check_checkpoint(chain) is None


def test_submit_bundle_uploads_a_fairchem_bundle_s_checkpoint_first(tmp_path, monkeypatch):
    from molforge.core.potentials import library
    from molforge.core.remote import bundle as rb
    folder = tmp_path / "b"
    folder.mkdir()
    rb.ensure_checkpoint(folder, "c", _FakeSession())    # not a fairchem bundle: nothing
    (folder / "fc_chain.json").write_text(json.dumps({"checkpoint_sha256": "c" * 64}), encoding="utf-8")
    monkeypatch.setattr(library, "get", lambda sha, missing_ok=False: None)
    with pytest.raises(FileNotFoundError, match="Potential Manager"):
        rb.ensure_checkpoint(folder, "c", _FakeSession())
    ck = tmp_path / "uma.pt"
    ck.write_bytes(b"x")
    pot = SimpleNamespace(name="uma", sha256="c" * 64, path=lambda role: ck)
    monkeypatch.setattr(library, "get", lambda sha, missing_ok=False: pot)
    monkeypatch.setattr(rb.ClusterProfile, "load", classmethod(lambda cls, a: SimpleNamespace(alias=a, workdir="/w")))
    s = _FakeSession()
    rb.ensure_checkpoint(folder, "c", s)
    assert s.puts == [("uma.pt", f"/w/checkpoints/{'c' * 64}.pt.part")]
