"""Phase 2 remote layer against the in-process mock cluster (mock-verified; see tests/mock_cluster.py)."""
from __future__ import annotations

import json
from pathlib import Path, PurePosixPath
from types import SimpleNamespace

import pytest

from molforge.core.project import Project, git_tree_sha1
from molforge.core.remote import detect, jobs, keys, scheduler, secrets
from molforge.core.remote.connection import HostKeyChanged, HostKeyRejected, LoopThread, RemoteSession
from molforge.core.remote.profile import ClusterProfile, known_hosts_file, list_profiles

from .mock_cluster import FIXTURES, MockCluster, ScriptedPrompter

pytestmark = pytest.mark.remote


@pytest.fixture
def cluster(tmp_path):
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    yield c
    LoopThread.get().run(c.stop())


@pytest.fixture
def pbs_cluster(tmp_path):
    c = MockCluster(tmp_path / "pbs", scheduler="pbs")
    LoopThread.get().run(c.start())
    yield c
    LoopThread.get().run(c.stop())


def _profile(c: MockCluster, **kw) -> ClusterProfile:
    return ClusterProfile(alias=kw.pop("alias", "mock"), host="127.0.0.1", port=c.port, user=c.user,
                          auth=kw.pop("auth", "password"), scheduler=c.scheduler, **kw)


def _session(c, prompter=None, **kw):
    return RemoteSession(_profile(c, **kw), prompter or ScriptedPrompter())


# --------------------------------------------------------------------------- parsers
def test_slurm_parsers():
    from .mock_cluster import SINFO_NODES, SINFO_PARTS
    parts = detect.parse_slurm_partitions(SINFO_PARTS)
    assert [p["name"] for p in parts] == ["cpu", "gpu", "debug"] and parts[0]["default"]
    assert parts[0]["timelimit_min"] == 2880 and parts[2]["timelimit_min"] == 30
    assert parts[1]["gpus_per_node"] == 4 and parts[1]["gpu_types"] == ["a100"] and parts[1]["memory_mb"] == 512000
    assert detect.parse_slurm_gpu_partitions(SINFO_NODES) == ["gpu"]
    assert detect.parse_version("slurm 23.11.4") == "23.11.4"


def test_module_parser_lmod_and_tcl():
    from .mock_cluster import LMOD_AVAIL
    m = detect.parse_modules(LMOD_AVAIL)
    assert m["lammps"] == ["lammps/2Aug2023-gpu", "lammps/29Aug2024-kokkos-cuda"]
    assert m["cuda"] == ["cuda/11.8", "cuda/12.2"] and m["amber"] == ["ambertools/23"] and "gromacs" not in str(m)
    tcl = "-------- /usr/share/Modules/modulefiles --------\n/usr/share/modulefiles:\nlammps/23Jun2022\nopenmpi/4.1.1\n"
    assert detect.parse_modules(tcl) == {"lammps": ["lammps/23Jun2022"], "mpi": ["openmpi/4.1.1"]}


def test_lammps_help_parser_on_real_output():
    li = detect.parse_lammps_help((FIXTURES / "lmp_h_29Aug2024_windows.txt").read_text())
    assert li.version.startswith("29 Aug 2024") and "KSPACE" in li.packages and "MOLECULE" in li.packages
    assert {"gpu", "kokkos", "omp"} <= set(li.accelerators) and li.gpu_api == "opencl" and not li.kokkos_gpu
    assert "lj/cut/coul/long" in li.styles["pair"] and "pppm/disp" in li.styles["kspace"]
    assert "fourier" in li.styles["dihedral"] and "npt" in li.styles["fix"]


def test_pbs_parsers():
    q = detect.parse_pbs_queues("Queue  Max\n----- ---\nworkq 0 3 yes\ngpuq 0 1 yes\n")
    assert [x["name"] for x in q] == ["workq", "gpuq"]
    assert detect.parse_pbsnodes_gpus("g001\n     resources_available.ngpus = 4\nc001\n     state = free\n") == {"g001": 4}


# --------------------------------------------------------------------------- host keys
def test_host_key_trust_on_first_use_then_silent(cluster):
    p = ScriptedPrompter()
    s = _session(cluster, p)
    assert s.run("true").ok
    assert len(p.host_prompts) == 1 and p.host_prompts[0][3].startswith("SHA256:")
    s.close()
    p2 = ScriptedPrompter()
    s2 = _session(cluster, p2)
    assert s2.run("true").ok and p2.host_prompts == []          # remembered in MolForge's known_hosts
    s2.close()
    assert str(cluster.port) in known_hosts_file().read_text()


def test_rejected_and_changed_host_keys_never_connect(cluster):
    with pytest.raises(HostKeyRejected):
        _session(cluster, ScriptedPrompter(accept_host=False)).run("true")
    other = keys.asyncssh.generate_private_key("ssh-ed25519").export_public_key("openssh").decode().strip()
    known_hosts_file().parent.mkdir(parents=True, exist_ok=True)
    known_hosts_file().write_text(f"[127.0.0.1]:{cluster.port} {other}\n")
    p = ScriptedPrompter()
    with pytest.raises(HostKeyChanged):
        _session(cluster, p).run("true")
    assert p.host_prompts == []                                  # a changed key is refused, never offered


# --------------------------------------------------------------------------- MFA, multiplexing
def test_mfa_prompts_are_relayed_verbatim_and_asked_once_per_session(cluster):
    p = ScriptedPrompter()
    s = _session(cluster, p)
    for _ in range(5):
        assert s.run("true").ok
    s.makedirs(f"{cluster.home}/a/b")
    assert s.exists(f"{cluster.home}/a/b")
    assert p.kbdint_prompts == [["Password: ", "Passcode or option (1-3): "]]
    assert cluster.kbdint_logins == 1                            # one Duo prompt for commands + SFTP
    s.close()


def test_wrong_passcode_fails(cluster):
    with pytest.raises(Exception):
        _session(cluster, ScriptedPrompter(passcode="000000")).run("true")


# --------------------------------------------------------------------------- keys
def test_generate_install_and_verify_key(cluster, _isolated_home):
    p = ScriptedPrompter()
    path, pub = keys.generate("mock", passphrase="pp")
    assert path.exists() and pub.startswith("ssh-ed25519 ")
    assert secrets.get("mock", "key-passphrase") == "pp" and _isolated_home.store   # keyring, not a file
    s = _session(cluster, p)
    assert keys.install(s, pub) is True
    assert keys.install(s, pub) is False                          # idempotent
    ak = cluster.local(cluster.home) / ".ssh" / "authorized_keys"
    assert ak.read_text().count("ssh-ed25519") == 1
    s.close()
    prof = _profile(cluster, auth="key", key_path=str(path))
    n = cluster.kbdint_logins
    assert keys.verify_key_login(prof, ScriptedPrompter(passphrase=None)) is True
    assert cluster.kbdint_logins == n                             # no MFA was needed for the key login
    with pytest.raises(FileExistsError):
        keys.generate("mock")


def test_key_only_verification_fails_without_installed_key(cluster):
    path, _ = keys.generate("other")
    prof = _profile(cluster, alias="other", auth="key", key_path=str(path))
    assert keys.verify_key_login(prof, ScriptedPrompter()) is False


# --------------------------------------------------------------------------- detection + profile
def test_detection_fills_a_profile_and_it_round_trips_without_secrets(cluster):
    s = _session(cluster)
    prof = detect.detect(s, s.profile)
    assert prof.scheduler == "slurm" and prof.scheduler_version == "23.11.4"
    assert [x["name"] for x in prof.partitions] == ["cpu", "gpu", "debug"] and prof.gpu_partitions == ["gpu"]
    assert prof.modules["lammps"][0] == "lammps/2Aug2023-gpu"
    # the newest release, a GPU build because the cluster has GPU partitions
    assert prof.lammps.module_lines == ["module load lammps/29Aug2024-kokkos-cuda"] and prof.lammps.launcher == "srun"
    assert "lj/cut/coul/long" in prof.lammps.styles["pair"]
    assert prof.home == "/home/alice" and prof.workdir == "/scratch/alice/molforge"
    secrets.put(prof.alias, "password", "S3cr3t-XYZ")
    path = prof.save()
    text = path.read_text()
    assert "S3cr3t-XYZ" not in text and '"secret"' not in text and "123456" not in text
    again = ClusterProfile.load("mock")
    assert again.lammps.styles == prof.lammps.styles and again.partitions == prof.partitions
    assert [p.alias for p in list_profiles()] == ["mock"]
    s.close()


def test_pbs_detection(pbs_cluster):
    s = _session(pbs_cluster)
    prof = detect.detect(s, s.profile)
    assert prof.scheduler == "pbs" and prof.scheduler_version == "2022.1.1"
    assert [x["name"] for x in prof.partitions] == ["workq", "gpuq"] and prof.lammps.launcher == "mpirun"
    s.close()


# --------------------------------------------------------------------------- job scripts
def _detected(c):
    s = _session(c)
    prof = detect.detect(s, s.profile)
    return s, prof


def test_rendered_slurm_script(cluster):
    s, prof = _detected(cluster)
    res = scheduler.Resources(account="hpc_alloc_A", partition="gpu", ntasks=1, cpus_per_task=8, gpus=1, walltime_min=90)
    text = scheduler.render_script(prof, res, "eth anol")
    assert "\r" not in text and text.startswith("#!/bin/bash\n")
    assert "#SBATCH --partition=gpu" in text and "#SBATCH --gres=gpu:1" in text and "#SBATCH --time=01:30:00" in text
    assert "module load lammps/29Aug2024-kokkos-cuda" in text and "#SBATCH --job-name=eth_anol" in text
    assert "srun lmp -in in.protocol -log log.lammps -sf gpu -pk gpu 1" in text   # cluster LAMMPS, not local
    assert 'echo "$rc" > .molforge_exit' in text
    s.close()


def test_compatibility_check_blocks_missing_styles(cluster):
    s, prof = _detected(cluster)
    prof.lammps.styles["pair"] = [x for x in prof.lammps.styles["pair"] if x != "lj/cut/coul/long"]
    issues = scheduler.check_compatibility("pair_style lj/cut/coul/long 10.0\nkspace_style pppm 1e-4\n", prof)
    assert issues == [("error", f"pair style 'lj/cut/coul/long' is not in the cluster's LAMMPS environment 'module' (lmp {prof.lammps.version})")]
    assert scheduler.required_styles("pair_style hybrid lj/cut 10.0 morse 5.0\nfix 1 all npt temp 1 1 1\n") == \
        {"pair": {"lj/cut", "morse"}, "fix": {"npt"}}
    s.close()


# --------------------------------------------------------------------------- end to end
def _project(tmp_path) -> tuple[Project, dict]:
    proj = Project.create(tmp_path / "proj", "remote")
    files = {}
    for name, text in (("in.protocol", "units real\natom_style full\npair_style lj/cut/coul/long 10.0\n"
                                        "pair_modify mix arithmetic tail yes\nkspace_style pppm 1.0e-4\n"
                                        "read_data data.x\nfix 1 all npt temp 298 298 100 iso 1 1 1000\nrun 1000\n"),
                       ("data.x", "LAMMPS data (test)\n")):
        p = proj.path("protocol" if name.startswith("in") else "system", name)
        p.write_text(text, encoding="utf-8", newline="\n")
        files[name] = p
    return proj, files


def test_submit_monitor_fetch_slurm(cluster, tmp_path):
    s, prof = _detected(cluster)
    proj, files = _project(tmp_path)
    res = scheduler.Resources(account="hpc_alloc_A", partition="gpu", gpus=1, cpus_per_task=4, walltime_min=30)
    job = jobs.submit(proj, files, prof, s, res, "ethanol")
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    assert row["status"] == "submitted" and row["scheduler_id"] == "1001" and row["backend"] == "slurm"
    assert row["remote_dir"] == f"/scratch/alice/molforge/proj/{job.id}"
    assert (job.dir / "job.slurm").exists() and git_tree_sha1(job.dir) == job.input_hash   # script is hashed
    prov = json.loads(row["provenance"])
    assert prov["nonbonded"]["tail"] == "yes" and prov["cluster"] == "mock"
    up = cluster.local(row["remote_dir"])
    assert sorted(p.name for p in up.iterdir()) == ["citations.bib", "data.x", "in.protocol", "job.slurm"]
    assert b"\r" not in (up / "job.slurm").read_bytes()
    seen = []
    tail = jobs.LogTail(s, row)
    statuses = []
    for _ in range(4):
        row = next(j for j in proj.jobs() if j["id"] == job.id)
        statuses.append(jobs.refresh(proj, s, row).status)
        tail.poll(on_thermo=lambda blk, r: seen.append(r))
    assert statuses[:3] == ["pending", "running", "completed"]
    assert len(seen) > 20                                          # live thermo rows streamed over SFTP
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    dest = jobs.fetch(proj, s, row)
    assert (dest / "log.lammps").exists() and (dest / ".molforge_exit").read_text().strip() == "0"
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    assert row["results_dir"] == f"results/{job.id}" and json.loads(row["summary"])["final_density"] > 0.7
    s.close()


def test_status_falls_back_to_exit_marker_when_sacct_is_disabled(cluster, tmp_path):
    cluster.sacct_enabled = False
    s, prof = _detected(cluster)
    proj, files = _project(tmp_path)
    job = jobs.submit(proj, files, prof, s, scheduler.Resources(account="hpc_alloc_A"), "x")
    for _ in range(4):
        row = next(j for j in proj.jobs() if j["id"] == job.id)
        upd = jobs.refresh(proj, s, row)
    assert upd.status == "completed" and upd.info["source"] == "exit marker"
    s.close()


def test_incompatible_input_is_not_uploaded(cluster, tmp_path):
    s, prof = _detected(cluster)
    proj, files = _project(tmp_path)
    files["in.protocol"].write_text("pair_style lj/cut/coul/long 10.0\npair_modify tail yes shift yes\n")
    with pytest.raises(jobs.CompatibilityError):
        jobs.submit(proj, files, prof, s, scheduler.Resources(account="hpc_alloc_A"), "bad")
    assert not cluster.local("/scratch").exists() and proj.jobs() == []
    s.close()


def test_reopen_asks_the_scheduler_instead_of_marking_interrupted(cluster, tmp_path):
    s, prof = _detected(cluster)
    proj, files = _project(tmp_path)
    job = jobs.submit(proj, files, prof, s, scheduler.Resources(account="hpc_alloc_A"), "x")
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    jobs.refresh(proj, s, row)                                    # pending
    s.close()                                                     # "MolForge closes"
    reopened = Project.open(proj.root)
    assert next(j for j in reopened.jobs() if j["id"] == job.id)["status"] == "pending"
    s2 = _session(cluster)
    s2.profile = prof
    seen = []
    for _ in range(4):
        seen += [u.status for u in jobs.refresh_all(reopened, lambda alias: s2)]
    assert seen == ["running", "completed"] and reopened.pending_cluster_jobs() == []
    s2.close()


def test_cancel(cluster, tmp_path):
    s, prof = _detected(cluster)
    proj, files = _project(tmp_path)
    job = jobs.submit(proj, files, prof, s, scheduler.Resources(account="hpc_alloc_A"), "x")
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    jobs.cancel(proj, s, row)
    assert cluster.commands[-1] == "bash -lc 'scancel 1001'"
    s.close()


def test_pbs_submit_and_finish(pbs_cluster, tmp_path):
    s, prof = _detected(pbs_cluster)
    proj, files = _project(tmp_path)
    job = jobs.submit(proj, files, prof, s, scheduler.Resources(account="hpc_alloc_A", partition="workq", ntasks=4), "x")
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    assert row["scheduler_id"] == "1001.pbs01" and (job.dir / "job.pbs").exists()
    assert "mpirun -np 4 lmp" in (job.dir / "job.pbs").read_text()
    sts = []
    for _ in range(4):
        row = next(j for j in proj.jobs() if j["id"] == job.id)
        sts.append(jobs.refresh(proj, s, row).status)
    assert sts[:3] == ["pending", "running", "completed"]        # the finished job is read with qstat -x
    s.close()


def test_remote_paths_are_posix(cluster, tmp_path):
    _, prof = _detected(cluster)
    proj, _ = _project(tmp_path)
    d = jobs.remote_dir(prof, proj, "J1")
    assert isinstance(d, PurePosixPath) and str(d) == "/scratch/alice/molforge/proj/J1"
    assert "\\" not in str(d) and Path


# --------------------------------------------------------------------------- timeouts and concurrency
def test_a_slow_human_is_not_cut_off_by_the_network_timeout(cluster):
    """connect_timeout bounds only TCP + key exchange; the person may take longer to answer MFA."""
    import time as _t

    class Slow(ScriptedPrompter):
        def ask_kbdint(self, *a):
            _t.sleep(1.5)
            return super().ask_kbdint(*a)

    s = RemoteSession(_profile(cluster), Slow(), connect_timeout=0.5)
    assert s.run("true").ok
    s.close()


def test_simultaneous_first_calls_sign_in_once(cluster):
    p = ScriptedPrompter()
    s = _session(cluster, p)
    loop = LoopThread.get()
    futs = [loop.submit(s.arun("true")) for _ in range(3)] + [loop.submit(s.aexists("/home/alice"))]
    assert all(f.result(30) for f in futs[:3]) and futs[3].result(30)
    assert cluster.kbdint_logins == 1 and len(p.kbdint_prompts) == 1 and len(p.host_prompts) == 1
    s.close()


def test_replica_group_submit_and_fetch_summarises(cluster, tmp_path):
    """Property protocols go to the cluster as a replica group; fetching updates the group's mean ± SE."""
    from molforge.core import workflow as wf
    s, prof = _detected(cluster)
    proj, files = _project(tmp_path)
    pf = files["in.protocol"]
    pf.write_text(pf.read_text().replace("read_data data.x\n", "read_data data.x\nvelocity all create 298 4928459 "
                                         "mom yes rot yes dist gaussian\n"), encoding="utf-8", newline="\n")
    pfiles = wf.ProjectFiles(files["data.x"], files["data.x"], pf, proj.path("structures"))
    assert wf.default_replicas(pf.read_text()) == 3
    jobs_ = jobs.submit_files(proj, pfiles, prof, s, scheduler.Resources(account="hpc_alloc_A"), "eth", replicas=3)
    rows = [next(j for j in proj.jobs() if j["id"] == jb.id) for jb in jobs_]
    gid = rows[0]["group_id"]
    assert gid and all(r["group_id"] == gid for r in rows) and [r["replica"] for r in rows] == [1, 2, 3]
    remote_inputs = [cluster.local(r["remote_dir"]).joinpath("in.protocol").read_text() for r in rows]
    assert [wf.protocol_seed(t) for t in remote_inputs] == proj.group(gid)["seeds"]
    for _ in range(4):
        for r in rows:
            jobs.refresh(proj, s, next(j for j in proj.jobs() if j["id"] == r["id"]))
    for r in rows:
        jobs.fetch(proj, s, next(j for j in proj.jobs() if j["id"] == r["id"]))
    summ = proj.group(gid)["summary"]
    assert summ["n_completed"] == 3 and summ["mean"] > 0.7 and "3 replicas" in summ["text"]
    s.close()


@pytest.mark.parametrize("text,expected", [
    ("login.example.edu", (None, "login.example.edu", None)),
    (" alice@login.example.edu ", ("alice", "login.example.edu", None)),
    ("login.example.edu:2222", (None, "login.example.edu", 2222)),
    ("ssh://bob@login.example.edu:2200", ("bob", "login.example.edu", 2200)),
    ("ssh -p 2222 alice@login.example.edu", ("alice", "login.example.edu", 2222)),
    ("ssh -i ~/.ssh/key -l carol login.example.edu", ("carol", "login.example.edu", None)),
])
def test_host_field_accepts_what_people_paste(text, expected):
    from molforge.core.remote.profile import parse_destination
    assert parse_destination(text) == expected


def test_unresolvable_host_gives_a_plain_message(monkeypatch):
    monkeypatch.delenv("MOLFORGE_OFFLINE")            # ".invalid" never resolves (RFC 2606): nothing is reached
    from molforge.core.remote.connection import HostNotFound
    from molforge.core.remote.profile import host_problem, lookup_problem
    assert host_problem("https://login.example.edu/") and host_problem("my cluster") and not host_problem("10.0.0.5")
    msg = lookup_problem("no-such-host.invalid")
    assert "no-such-host.invalid" in msg and "VPN" in msg and lookup_problem("127.0.0.1") is None
    s = RemoteSession(ClusterProfile(alias="x", host="no-such-host.invalid", user="u", auth="password"),
                      ScriptedPrompter())
    with pytest.raises(HostNotFound, match="cannot find a host named 'no-such-host.invalid'"):
        s.connect(timeout=30)


def test_detection_on_a_recorded_real_cluster_with_intel_mpi(tmp_path):
    """Replays a real SLURM cluster's recorded probe outputs (anonymised: tests/fixtures/remote/
    real_slurm_intelmpi_probes.json). There, `lmp_mpi -h` aborts in MPI_Init on the login node,
    because the Intel MPI module points at Slurm's PMI2, and there is no `lmp`. Detection must still
    find LAMMPS, pick the newest GPU build for the GPU partitions, and choose a job folder."""
    rec = json.loads((FIXTURES / "real_slurm_intelmpi_probes.json").read_text(encoding="utf-8"))
    replay = {r["command"]: (r["stdout"], r["stderr"], r["exit"]) for r in rec[:5]}   # paths, sinfo, modules
    c = MockCluster(tmp_path / "real", recorded=replay, intel_mpi_login_abort=True, lmp_exes=("lmp_mpi",),
                    gpu_module_markers=("cuda",), workdirs=("/scratch/{user}", "/work/{user}"))
    LoopThread.get().run(c.start())
    try:
        s, prof = _session(c), _profile(c)
        detect.detect(s, prof)
        assert prof.scheduler == "slurm" and prof.gpu_partitions == ["gpu", "gpu4"]
        gpu_mod = "module load lammps/29Aug2024/intel-2021.5.0-cuda-11.2.0-intel-mpi-2021.5.1"
        cpu_mod = "module load lammps/29Aug2024/intel-2021.5.0-intel-mpi-2021.5.1"
        # the GPU build cannot start on the login node (no libcuda): styles come from the CPU build of the
        # same release, which CPU-only jobs use; GPU jobs load the GPU build
        assert prof.lammps.module_lines == [gpu_mod] and prof.lammps.exe == "lmp_mpi" and prof.lammps.styles
        assert "gpu" in prof.lammps.accelerators and prof.lammps_cpu.module_lines == [cpu_mod]
        assert any("GPU driver" in n for n in prof.notes) and any("MPI start-up bypassed" in n for n in prof.notes)
        assert prof.workdir == "/work/alice/molforge"            # work before scratch (purged), never home
        gpu_job = scheduler.render_script(prof, scheduler.Resources(account="hpc_alloc_A", partition="gpu", gpus=1), "x")
        cpu_job = scheduler.render_script(prof, scheduler.Resources(account="hpc_alloc_A", partition="single"), "x")
        assert gpu_mod in gpu_job and "-sf gpu -pk gpu 1" in gpu_job and cpu_mod in cpu_job and "cuda" not in cpu_job
        prof.save()
        again = ClusterProfile.load(prof.alias)
        assert again.lammps_cpu.module_lines == [cpu_mod] and again.lammps.module_lines == [gpu_mod]
        s.close()
    finally:
        LoopThread.get().run(c.stop())


def test_lammps_help_parser_on_a_real_linux_intel_mpi_build():
    """`lmp -h` of a real cluster's LAMMPS 29Aug2024 update 4 (Linux, Intel MPI; anonymised)."""
    li = detect.parse_lammps_help((FIXTURES / "lmp_h_29Aug2024u4_linux_intelmpi.txt").read_text(encoding="utf-8"))
    assert li.version.startswith("29 Aug 2024") and {"MOLECULE", "KSPACE", "REACTION"} <= set(li.packages)
    assert "omp" in li.accelerators and "lj/cut/coul/long" in li.styles["pair"] and "pppm" in li.styles["kspace"]
    assert "bond/react" in li.styles["fix"]


def test_job_folder_prefers_a_work_area_over_scratch():
    assert detect.prefer_work(["/scratch/a", "/work/a"]) == ["/work/a", "/scratch/a"]
    assert detect.prefer_work(["/scratch/a", "/project/a", "/work/a"], "/work/a")[0] == "/work/a"
    assert detect.prefer_work(["/lustre/scratch/a"]) == ["/lustre/scratch/a"] and detect.is_scratch("/gpfs/scratch/a")
    assert not detect.is_scratch("/work/scratchy")


def test_offline_mode_refuses_real_hosts_but_not_the_mock(cluster, monkeypatch):
    """Tests and automated runs set MOLFORGE_OFFLINE, so no code path can reach a real cluster."""
    import os

    from molforge.core.remote.connection import OfflineMode
    assert os.environ.get("MOLFORGE_OFFLINE") == "1"                 # set for the whole test run (conftest)
    prof = ClusterProfile(alias="real", host="login.example.edu", user="alice", auth="key", scheduler="slurm")
    s = RemoteSession(prof, ScriptedPrompter())
    with pytest.raises(OfflineMode, match="not connecting to login.example.edu"):
        s.run("true")
    ok = _session(cluster)
    assert ok.run("echo hi", login=False) is not None                # loopback (the mock) still works
    ok.close()


def _qm_folder(tmp_path, account="alloc_A"):
    folder = tmp_path / "qm-bundle"
    folder.mkdir()
    acct = f"#SBATCH --account={account}\n" if account else ""
    (folder / "job.slurm").write_text(f"#!/bin/bash\n#SBATCH --job-name=qm\n{acct}echo 0 > .molforge_exit\n",
                                      encoding="utf-8", newline="\n")
    (folder / "plan.json").write_text('{"molecule": "m"}', encoding="utf-8")
    (folder / "cand_xtb1.xyz").write_text("1\n\nH 0 0 0\n", encoding="utf-8")
    (folder / "README.txt").write_text("read me", encoding="utf-8")
    (folder / "submit.sh").write_text("sbatch job.slurm", encoding="utf-8")
    return folder


def test_a_qm_job_is_submitted_from_its_folder_and_fetched_with_its_outputs(cluster, tmp_path):
    s, prof = _detected(cluster)
    proj, _ = _project(tmp_path)
    folder = _qm_folder(tmp_path)
    with pytest.raises(ValueError, match="allocation"):                   # the account is always named
        jobs.submit_folder(proj, folder, prof, s, scheduler.Resources(), "qm_x")
    with pytest.raises(ValueError, match="does not name the account"):    # and it is the one in the script
        jobs.submit_folder(proj, folder, prof, s, scheduler.Resources(account="other"), "qm_x")
    qm = {"kind": "resp", "molecule": "m", "n_atoms": 1, "elements_sha": "ab"}
    job = jobs.submit_folder(proj, folder, prof, s, scheduler.Resources(account="alloc_A"), "qm_x", {"qm": qm})
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    assert row["status"] == "submitted" and jobs.qm_of(row) == qm
    assert json.loads(row["provenance"])["resources"]["account"] == "alloc_A"
    up = cluster.local(row["remote_dir"])
    assert sorted(p.name for p in up.iterdir()) == ["cand_xtb1.xyz", "job.slurm", "plan.json"]   # no README
    for _ in range(4):
        row = next(j for j in proj.jobs() if j["id"] == job.id)
        jobs.refresh(proj, s, row)
    (up / "opt_energies.txt").write_text("xtb1 -1.0\n")                   # what ORCA's steps leave behind
    (up / "opt_xtb1.out").write_text("ORCA TERMINATED NORMALLY\n")
    (up / "opt_xtb1.inp").write_text("! HF\n")
    (up / "final.data").write_text("not a QM output\n")
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    assert row["status"] == "completed"
    dest = jobs.fetch(proj, s, row)
    got = {p.name for p in dest.iterdir()}
    assert {"plan.json", "opt_energies.txt", "opt_xtb1.out", "cand_xtb1.xyz", ".molforge_exit"} <= got
    assert "opt_xtb1.inp" not in got and "final.data" not in got
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    assert json.loads(row["summary"]) == {"qm": "resp"}
    s.close()


def test_submit_qm_stages_its_bundle_as_a_job_and_records_the_sus(cluster, tmp_path, monkeypatch):
    """User 2026-12-03: Submit QM to Cluster writes the bundle (the xtb search runs here), stages it as a project job
    that names the molecule, submits it and records its projected SUs; the bundle folder is not left behind."""
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import qmbundle
    from molforge.core.remote import allocations
    s, prof = _detected(cluster)
    proj, _ = _project(tmp_path)
    eth = from_smiles("CCO", "ethanol")
    folder = _qm_folder(tmp_path)
    zp = tmp_path / "qm-bundle.zip"
    zp.write_bytes(b"zip")
    est = SimpleNamespace(seconds=1800.0, low=900.0, high=3600.0)          # what the SU projection reads
    monkeypatch.setattr(qmbundle, "export_qm", lambda *a, **k: qmbundle.QmBundle("qm-ethanol-1", folder, zp, "", est,
                                                                                {}))
    with pytest.raises(ValueError, match="allocation"):
        qmbundle.submit_qm(proj, eth, prof, s, scheduler.Resources(ntasks=8))
    job = qmbundle.submit_qm(proj, eth, prof, s, scheduler.Resources(ntasks=8, account="alloc_A"))
    row = next(j for j in proj.jobs() if j["id"] == job.id)
    qm = jobs.qm_of(row)
    assert qmbundle.belongs_to(qm, eth) and not qmbundle.belongs_to(qm, from_smiles("CCCO", "propanol"))
    assert qm["su_projected"] == 4.0 and qm["bundle_id"] == "qm-ethanol-1"             # 8 cores x 0.5 h
    assert not folder.exists() and not zp.exists()
    charge = next(c for c in allocations.load()["charges"] if c["job"] == job.id)
    assert charge["allocation"] == "alloc_A" and charge["projected"] == 4.0
    assert any(r["id"] == job.id for r in proj.pending_cluster_jobs())            # the Jobs page follows it
    s.close()
