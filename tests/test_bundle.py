"""Job bundles, Import results and Clone as new job: the cluster workflow with no connection.

The bundle's two scripts are run here under a real bash with stand-ins for the scheduler commands
(``sbatch``, ``srun``, ``module``, ``nvidia-smi``) and for LAMMPS, so the test follows the same path
a person follows: export, "upload", ``bash submit.sh``, the job script runs, copy back, import.
"""
from __future__ import annotations

import json
import os
import shutil
import socket
import subprocess
import zipfile
from pathlib import Path

import pytest

from molforge.core import workflow as wf
from molforge.core.project import Project, git_tree_sha1
from molforge.core.remote import bundle, detect, jobs
from molforge.core.remote.profile import ClusterProfile
from molforge.core.remote.scheduler import Resources

FIX = Path(__file__).parent / "fixtures" / "remote"
BASH = shutil.which("bash")
needs_bash = pytest.mark.skipif(BASH is None, reason="needs bash to run the bundle's scripts")


def _profile(**kw) -> ClusterProfile:
    li = detect.parse_lammps_help((FIX / "lmp_h_29Aug2024u4_linux_intelmpi.txt").read_text(encoding="utf-8"))
    li.exe, li.launcher, li.module_lines = "lmp_mpi", "srun", ["module load lammps/29Aug2024/cuda"]
    li.accelerators = sorted({*li.accelerators, "gpu"})          # inferred from the module name, as on a real cluster
    return ClusterProfile(alias="mock", host="login.example.edu", user="alice", auth="key",
                          key_path="C:/Users/alice/.ssh/id_ed25519", scheduler="slurm",
                          workdir="/work/alice/molforge", lammps=li, **kw)


def _project(tmp_path) -> tuple[Project, wf.ProjectFiles]:
    proj = Project.create(tmp_path / "proj", "bundle")
    text = ("units real\natom_style full\npair_style lj/cut/coul/long 10.0\npair_modify mix arithmetic tail yes\n"
            "kspace_style pppm 1.0e-4\nread_data data.x\ninclude x.params\nvelocity all create 298.0 4928459\n"
            "fix 1 all npt temp 298 298 100 iso 1 1 1000\nrun 1000\n")
    paths = {}
    for folder, name, body in (("protocol", "in.x", text), ("system", "data.x", "LAMMPS data (test)\n"),
                               ("forcefield", "x.params", "# params\n")):
        p = proj.path(folder, name)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(body, encoding="utf-8", newline="\n")
        paths[folder] = p
    return proj, wf.ProjectFiles(paths["system"], paths["forcefield"], paths["protocol"], proj.path("structures"))


RES = Resources(account="hpc_alloc_A", partition="gpu", gpus=1, walltime_min=10)


def test_bundle_contents_and_no_network(tmp_path, monkeypatch):
    def no_network(*a, **k):
        raise AssertionError("a job bundle must not open a connection")
    monkeypatch.setattr(socket, "create_connection", no_network)
    monkeypatch.setattr(socket, "getaddrinfo", no_network)
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, _profile(), RES, "x")
    names = sorted(p.name for p in b.folder.iterdir())
    assert names == [".molforge_inputs.json", "README.txt", "citations.bib", "data.x", "in.protocol", "job.slurm",
                     "submit.sh", "x.params"]
    sent = json.loads((b.folder / ".molforge_inputs.json").read_text())       # ADR-0056 B2: what was sent
    assert set(sent) == set(names) - {".molforge_inputs.json", "README.txt"}
    assert "umask 077" in (b.folder / "submit.sh").read_text()                 # ADR-0056 E1: owner-only on the cluster
    for script in ("job.slurm", "submit.sh"):
        assert b"\r" not in (b.folder / script).read_bytes()         # sbatch and bash reject CRLF
    with zipfile.ZipFile(b.zip) as z:
        assert sorted(z.namelist()) == [f"{b.job.id}/{n}" for n in names]
        assert b"\r" not in z.read(f"{b.job.id}/job.slurm")
    row = next(j for j in proj.jobs() if j["id"] == b.job.id)
    assert row["status"] == "exported" and row["remote_dir"] == f"/work/alice/molforge/{b.job.id}"
    assert git_tree_sha1(b.job.dir) == row["input_hash"]             # the snapshot is what is in the bundle
    assert proj.pending_cluster_jobs() == []                         # reopening never asks a scheduler about it
    job = (b.folder / "job.slurm").read_text(encoding="utf-8")
    assert "#SBATCH --partition=gpu" in job and "#SBATCH --gres=gpu:1" in job and "#SBATCH --time=00:10:00" in job
    assert "srun lmp_mpi -in in.protocol -log log.lammps -sf gpu -pk gpu 1" in job    # citations go into the log
    assert "@article{Thompson2022," in (b.folder / "citations.bib").read_text(encoding="utf-8")
    assert "nvidia-smi" in job and "else srun -n 1 lmp_mpi -h; fi > molforge_lmp_help.txt" in job


def test_readme_has_exact_commands_and_no_placeholders(tmp_path):
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, _profile(), RES, "x")
    text = (b.folder / "README.txt").read_text(encoding="utf-8")
    rdir = f"/work/alice/molforge/{b.job.id}"
    assert "<" not in text and ">" not in text                       # nothing a shell reads as redirection
    for want in ('alice@login.example.edu "mkdir -p /work/alice/molforge"',
                 "alice@login.example.edu:/work/alice/molforge/",
                 f'"cd {rdir} && bash -l submit.sh"', """"bash -lc 'squeue -u alice'\"""", f"{rdir}/.molforge_exit",
                 f"alice@login.example.edu:{rdir} ", "import-results", b.job.id,
                 "C:/Users/alice/.ssh/id_ed25519"):
        assert want in text, want
    assert str(proj.path("results")) in b.commands["sync"] and str(b.folder) in b.commands["upload"]
    assert b.folder.is_absolute() and proj.path("results").is_dir()
    assert not b.commands["sync"].rstrip('"').endswith(("\\", "/"))      # a backslash would escape the quote
    prof = _profile(port=2222, jump=[{"host": "gate.example.edu", "user": "bob"}])
    so, co, target = bundle.ssh_target(prof)
    assert "-p 2222" in so and "-P 2222" in co and "-J bob@gate.example.edu" in so and target == "alice@login.example.edu"


def test_replica_bundles_form_a_group(tmp_path):
    proj, pf = _project(tmp_path)
    out = bundle.export_files(proj, pf, _profile(), Resources(account="hpc_alloc_A", partition="single"), "x", replicas=3)
    seeds = {next(ln for ln in (b.folder / "in.protocol").read_text().splitlines() if ln.startswith("velocity"))
             for b in out}
    assert len(out) == 3 and len(seeds) == 3
    rows = [j for j in proj.jobs() if j["group_id"]]
    assert len(rows) == 3 and len({r["group_id"] for r in rows}) == 1


def test_incompatible_input_is_not_exported(tmp_path):
    proj, pf = _project(tmp_path)
    pf.protocol.write_text(pf.protocol.read_text().replace("lj/cut/coul/long", "nosuch/style"), newline="\n")
    with pytest.raises(jobs.CompatibilityError):
        bundle.export_files(proj, pf, _profile(), RES, "x")
    assert not proj.path("bundles").exists() or not any(proj.path("bundles").iterdir())


# --------------------------------------------------------------------------- run the scripts for real
def _shims(d: Path, lmp_rc: int = 0, gpu_package: bool = True, no_timeout: bool = False) -> dict:
    """Stand-ins on PATH for the scheduler, the module system and LAMMPS. ``no_timeout``: a node without GNU
    ``timeout``, as macOS (2026-11-28: the CI's macOS runner has none)."""
    d.mkdir()
    help_text = (FIX / "lmp_h_29Aug2024u4_linux_intelmpi.txt").read_text(encoding="utf-8")
    if gpu_package:
        help_text = help_text.replace("Installed packages:\n\n", "Installed packages:\n\nGPU ", 1)
    (d / "lmp_help.txt").write_text(help_text, encoding="utf-8", newline="\n")
    shutil.copy(FIX / "log_ethanol_npt_trimmed.lammps", d / "log.txt")
    here = d.as_posix()
    scripts = {
        "sbatch": 'echo "$@" > sbatch_args.txt\necho "4242;cluster"\n',
        "srun": 'if [ "$1" = "-n" ]; then shift 2; fi\nexec "$@"\n',
        "nvidia-smi": 'echo "|   0  Tesla V100S-PCIE-32GB      On  | 00000000:3B:00.0 Off |"\n',
        "lmp_mpi": f'for a in "$@"; do if [ "$a" = "-h" ]; then cat "{here}/lmp_help.txt"; exit 0; fi; done\n'
                   f'cp "{here}/log.txt" log.lammps\n'
                   # like the real GPU package: the acceleration lines go to the screen (the scheduler's
                   # output file in a batch job), not to log.lammps
                   + ('echo "- Using acceleration for lj/cut/coul/long:"\n'
                      'echo "Device 0: Tesla V100S-PCIE-32GB, 80 CUs, 32/32 GB, 1.6 GHZ (Mixed Precision)"\n'
                      if gpu_package else "")
                   + ('echo "ERROR: Package gpu command without GPU package installed (src/input.cpp:1)" '
                      '>> log.lammps\n' if lmp_rc else "")
                   + f"exit {lmp_rc}\n",
    }
    for name, body in scripts.items():
        (d / name).write_text("#!/bin/bash\n" + body, encoding="utf-8", newline="\n")
        os.chmod(d / name, 0o755)
    hide = ('timeout() { echo "timeout: command not found" >&2; return 127; }\n'
            'command() { if [ "$1" = "-v" ] && [ "$2" = "timeout" ]; then return 1; fi; builtin command "$@"; }\n'
            "export -f timeout command\n") if no_timeout else ""
    (d / "env.sh").write_text('module() { if [ "$1" = "list" ]; then echo "Currently Loaded: lammps/29Aug2024/cuda"; fi; }\n'
                              "export -f module\n" + hide, encoding="utf-8", newline="\n")
    return {**os.environ, "PATH": f"{here}{os.pathsep}{os.environ['PATH']}", "BASH_ENV": (d / "env.sh").as_posix()}


def _bash(cwd: Path, env: dict, *args) -> subprocess.CompletedProcess:
    return subprocess.run([BASH, *args], cwd=cwd, env=env, capture_output=True, text=True, timeout=120)


def _roundtrip(tmp_path, **shim_kw):
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, _profile(), RES, "x")
    env = _shims(tmp_path / "bin", **shim_kw)
    remote = tmp_path / "work" / b.job.id                             # "scp -r" of the bundle folder
    shutil.copytree(b.folder, remote)
    for script in ("submit.sh", "job.slurm"):
        assert _bash(remote, env, "-n", script).returncode == 0, script
    return proj, b, env, remote


@needs_bash
def test_export_submit_run_copy_back_import(tmp_path):
    proj, b, env, remote = _roundtrip(tmp_path)
    r = _bash(remote, env, "submit.sh", "hpc_alloc")
    assert r.returncode == 0 and "Submitted job 4242" in r.stdout, r.stderr
    assert (remote / ".molforge_jobid").read_text().strip() == "4242"
    assert (remote / "sbatch_args.txt").read_text().split() == ["--parsable", "--account=hpc_alloc", "job.slurm"]
    again = _bash(remote, env, "submit.sh")
    assert again.returncode == 1 and "Already submitted as job 4242" in again.stdout      # never twice by accident
    run = _bash(remote, env, "job.slurm")                             # what the scheduler would run
    assert run.returncode == 0
    (remote / "slurm-4242.out").write_text(run.stdout + run.stderr)  # SLURM keeps the job's screen output
    assert "Using acceleration" not in (remote / "log.lammps").read_text()
    assert (remote / ".molforge_exit").read_text().strip() == "0"
    assert (remote / ".molforge_status").read_text().strip() == "completed"      # never left at "running"
    assert "Tesla V100S" in (remote / "molforge_env.txt").read_text()
    # copied back the way scp -r into an existing results/<id>/ nests it: results/<id>/<id>/
    dest = proj.path("results", b.job.id)
    dest.mkdir(parents=True)
    shutil.copytree(remote, dest / b.job.id)
    out = bundle.import_results(proj, b.job.id)
    assert out["status"] == "completed" and (dest / "log.lammps").exists() and not (dest / b.job.id).exists()
    row = next(j for j in proj.jobs() if j["id"] == b.job.id)
    summ = json.loads(row["summary"])
    assert row["status"] == "completed" and row["scheduler_id"] == "4242" and row["finished"]
    assert row["results_dir"] == f"results/{b.job.id}" and summ["final_density"] > 0.7
    msgs = " | ".join(m for _, m in out["checks"])
    assert "GPU package the profile inferred" in msgs and "Tesla V100S" in msgs
    assert "LAMMPS ran lj/cut/coul/long on the GPU (Tesla V100S" in msgs           # read from slurm-4242.out
    assert all(sev == "ok" for sev, _ in out["checks"])


@needs_bash
def test_the_build_is_read_on_a_node_without_timeout(tmp_path):
    """``timeout 120 lmp -h`` on a node without GNU timeout (macOS) wrote "command not found" instead of the build's
    help, and Import Results could not tell which packages the build has."""
    proj, b, env, remote = _roundtrip(tmp_path, no_timeout=True)
    assert _bash(remote, env, "job.slurm").returncode == 0
    assert "Installed packages" in (remote / "molforge_lmp_help.txt").read_text()
    out = bundle.import_results(proj, b.job.id, source=remote)
    assert out["status"] == "completed" and "GPU package the profile inferred" in " | ".join(m for _, m in out["checks"])


@needs_bash
def test_import_reports_a_missing_gpu_package(tmp_path):
    """The profile only inferred the GPU package from the module name; if the build lacks it the job
    fails, and Import results says exactly that."""
    proj, b, env, remote = _roundtrip(tmp_path, lmp_rc=1, gpu_package=False)
    assert _bash(remote, env, "job.slurm").returncode == 1
    assert (remote / ".molforge_status").read_text().strip() == "failed: exit code 1"
    out = bundle.import_results(proj, b.job.id, source=remote)
    assert out["status"] == "failed" and "Package gpu command" in out["info"]["lammps_error"]
    assert ("error", "the profile assumed the GPU package, but this LAMMPS build does not have it.") in out["checks"]


def test_import_before_the_job_ended_and_with_nothing(tmp_path):
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, _profile(), RES, "x")
    with pytest.raises(bundle.NoResults, match="Copy the job folder back"):
        bundle.import_results(proj, b.job.id)
    dest = proj.path("results", b.job.id)
    dest.mkdir(parents=True)
    lines = (FIX / "log_ethanol_npt_trimmed.lammps").read_text().splitlines(keepends=True)
    (dest / "log.lammps").write_text("".join(lines[: len(lines) // 2]))
    (dest / ".molforge_status").write_text("running\n")
    out = bundle.import_results(proj, b.job.id)
    assert out["status"] == "running" and "not ended" in out["info"]["source"]
    assert proj.pending_cluster_jobs() == []          # still the user's to run: no scheduler query on reopen
    (dest / "slurm-9.out").write_text("slurmstepd: error: *** JOB 9 ON n1 CANCELLED AT 2026 DUE TO TIME LIMIT ***\n")
    assert bundle.import_results(proj, b.job.id)["status"] == "timeout"
    with pytest.raises(KeyError):
        bundle.import_results(proj, "nope")


# --------------------------------------------------------------------------- clone
def test_clone_job_makes_an_editable_copy(tmp_path):
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, _profile(), RES, "x")
    pf.data.write_text("LAMMPS data (edited since)\n", newline="\n")          # the project moved on
    new = wf.clone_job(proj, b.job.id)
    assert new.protocol.name == "in.x-copy" and new.params == pf.params       # identical params are reused
    assert new.data.name == "data.x-x-copy" and new.data.read_text() == "LAMMPS data (test)\n"
    text = new.protocol.read_text()
    assert "read_data data.x-x-copy\n" in text and "include x.params\n" in text
    assert pf.data.read_text() == "LAMMPS data (edited since)\n"              # nothing overwritten
    assert git_tree_sha1(b.job.dir) == b.job.input_hash                       # the snapshot is untouched
    assert wf.clone_job(proj, b.job.id).protocol.name == "in.x-copy2"
    (b2,) = bundle.export_files(proj, new, _profile(), RES, "x-copy")         # and the copy is a runnable job
    assert (b2.folder / "data.x-x-copy").exists()


@needs_bash
def test_job_script_finds_module_when_the_batch_shell_is_not_a_login_shell(tmp_path):
    """`ssh host "bash submit.sh"` and sbatch do not always give a login shell. The job script must
    load the cluster's environment itself when `module` is missing, before the module lines."""
    proj, b, env, remote = _roundtrip(tmp_path)
    text = (remote / "job.slurm").read_text()
    assert text.index("type module") < text.index("module load") < text.index("set -u")
    profile = tmp_path / "profile.sh"                    # stands in for the cluster's /etc/profile
    profile.write_text('module() { echo "module $*" >> module_calls.txt; }\n', newline="\n")
    (remote / "job.slurm").write_text(text.replace("/etc/profile", profile.as_posix()), newline="\n")
    bare = {k: v for k, v in env.items() if k != "BASH_ENV"}          # no `module` function inherited
    assert _bash(remote, bare, "job.slurm").returncode == 0
    assert "module load lammps/29Aug2024/cuda" in (remote / "module_calls.txt").read_text()
    assert (remote / ".molforge_exit").read_text().strip() == "0"
    sub = (remote / "submit.sh").read_text()
    assert "type sbatch" in sub and "/etc/profile" in sub
    no_sbatch = {**bare, "PATH": bare["PATH"].split(os.pathsep, 1)[1]}       # without the stand-in sbatch
    (remote / "submit.sh").write_text(sub.replace("/etc/profile", "/nonexistent/profile"), newline="\n")
    r = _bash(remote, no_sbatch, "submit.sh")
    assert r.returncode == 127 and "sbatch was not found" in r.stdout and not (remote / ".molforge_jobid").exists()



REFUSAL = ("sbatch: error: 776.07 SUs available in hpc_alloc_A\n"
           "sbatch: error: 3072.00 SUs estimated for this job.\n"
           "sbatch: error: Allocation does not have enough SUs.\n"
           "sbatch: error: Batch job submission failed: Unspecified error")


@needs_bash
@pytest.mark.parametrize("where", ["stdout", "stderr"])
def test_a_refused_submission_is_reported_and_never_recorded_as_a_job(tmp_path, where):
    """2026-12-04: the cluster's sbatch refused a job for lack of SUs; submit.sh wrote the refusal to
    .molforge_jobid and said "Submitted job sbatch: error: ...". Whether the refusal comes on stdout with
    status 0 (as there) or on stderr with status 1, nothing is recorded and the scheduler's words are shown."""
    proj, b, env, remote = _roundtrip(tmp_path)
    redirect = "" if where == "stdout" else " >&2"
    body = "".join(f'echo "{ln}"{redirect}\n' for ln in REFUSAL.splitlines())
    (tmp_path / "bin" / "sbatch").write_text(body + ("exit 1\n" if where == "stderr" else ""), newline="\n")
    r = _bash(remote, env, "submit.sh", "hpc_alloc_A")
    assert r.returncode == 1 and not (remote / ".molforge_jobid").exists()
    assert "Allocation does not have enough SUs" in r.stdout and "nothing was submitted" in r.stdout
    assert "Submitted job" not in r.stdout
    # a warning beside the number still submits, and the warning is shown
    (tmp_path / "bin" / "sbatch").write_text('echo "sbatch: warning: memory not set" >&2\necho "5151;cluster"\n',
                                             newline="\n")
    r = _bash(remote, env, "submit.sh")
    assert r.returncode == 0 and "Submitted job 5151" in r.stdout and "memory not set" in r.stdout
    assert (remote / ".molforge_jobid").read_text().strip() == "5151"


def test_a_refusal_left_by_an_older_submit_script_is_not_imported_as_the_job_number(tmp_path):
    from molforge.core.ff import qmbundle
    d = tmp_path / "qm-x-1"
    d.mkdir()
    (d / "plan.json").write_text("{}")
    (d / ".molforge_jobid").write_text(REFUSAL + "\n")
    with pytest.raises(FileNotFoundError, match="never run.*Allocation does not have enough SUs"):
        qmbundle.read_results(d)


ACCEPTED = ("sbatch: 11942.29 SUs available in hpc_alloc_B\n"
            "sbatch: 48.00 SUs estimated for this job.\n"
            "sbatch: lua: Submitted job 4343\n"
            "4343\n")


def test_the_job_number_is_read_past_the_schedulers_su_lines():
    """2026-12-04: on the user's cluster sbatch --parsable prints its SU check before the number, and an older
    submit.sh kept all of it in .molforge_jobid. The number is read from it; a refusal has none."""
    assert bundle.job_number(ACCEPTED) == "4343"
    assert bundle.job_number("4242;cluster\n") == "4242"
    assert bundle.job_number("123.pbs-server\n") == "123.pbs-server"
    assert bundle.job_number(REFUSAL) is None


@needs_bash
def test_the_schedulers_su_lines_are_shown_and_the_number_kept(tmp_path):
    proj, b, env, remote = _roundtrip(tmp_path)
    (tmp_path / "bin" / "sbatch").write_text("".join(f'echo "{ln}"\n' for ln in ACCEPTED.splitlines()),
                                             newline="\n")
    r = _bash(remote, env, "submit.sh")
    assert r.returncode == 0 and "Submitted job 4343\n" in r.stdout and "48.00 SUs estimated" in r.stdout
    assert "squeue -j 4343" in r.stdout and (remote / ".molforge_jobid").read_text().strip() == "4343"


def test_a_running_qm_job_from_an_older_submit_script_is_not_called_never_run(tmp_path):
    from molforge.core.ff import qmbundle
    d = tmp_path / "qm-x-2"
    d.mkdir()
    (d / "plan.json").write_text("{}")
    (d / ".molforge_jobid").write_text(ACCEPTED)
    with pytest.raises(FileNotFoundError, match="has not ended"):
        qmbundle.read_results(d)

def test_the_readme_says_what_the_scheduler_may_hold_at_submission():
    held = bundle.held_line(Resources(account="hpc_alloc_A", partition="workq", ntasks=32, walltime_min=2880))
    assert "32 cores x 48.0 h = 1,536.0 core-hours" in held and "more if it charges whole nodes" in held
    assert "2 GPU(s) x 3.0 h = 6.0 GPU-hours" in bundle.held_line(Resources(account="hpc_alloc_A", gpus=2, walltime_min=180))
    assert "Held:" in bundle.charge_lines(_profile(), RES, "1 SU")

@needs_bash
def test_the_continuation_script_is_valid_shell():
    from molforge.core.protocol import checkpoint as ck
    r = subprocess.run([BASH, "-n"], input=ck.CONTINUE_SH, capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    assert "nothing was submitted" in ck.CONTINUE_SH

def test_gpu_use_is_read_from_the_scheduler_output():
    """The user's ethanol bundle (2026-11-18, anonymised): the GPU package wrote its acceleration lines to
    the screen, which SLURM kept in slurm-<id>.out; log.lammps has none. Import Results must still see them."""
    d = FIX / "gpu_job_ethanol"
    assert "Using acceleration" not in (d / "log.lammps").read_text()
    row = {"provenance": json.dumps({"resources": {"gpus": 1}, "lammps": {"accelerators": ["gpu", "omp"]}}),
           "lammps_version": "29 Aug 2024 - Update 4"}
    checks = bundle.diagnostics(d, row)
    msgs = [m for _, m in checks]
    assert all(sev == "ok" for sev, _ in checks), checks
    assert "LAMMPS ran pppm and lj/cut/coul/long on the GPU (NVIDIA A100-PCIE-40GB" in " | ".join(msgs)
    assert "GPU seen by the job: NVIDIA A100-PCIE-40GB" in msgs


@needs_bash
def test_a_job_killed_by_the_scheduler_says_so(tmp_path):
    """Wall time or scancel: SLURM sends TERM to the job. The LAMMPS stand-in delivers it to the job script
    (its parent: srun execs it); the script records exit 143 and why."""
    proj, b, env, remote = _roundtrip(tmp_path)
    shim = tmp_path / "bin" / "lmp_mpi"
    shim.write_text('#!/bin/bash\nfor a in "$@"; do if [ "$a" = "-h" ]; then exit 0; fi; done\n'
                    'kill -TERM $PPID\nsleep 1\nexit 0\n', encoding="utf-8", newline="\n")
    r = _bash(remote, env, "job.slurm")
    assert r.returncode == 143, (r.stdout, r.stderr)
    assert (remote / ".molforge_exit").read_text().strip() == "143"
    assert (remote / ".molforge_status").read_text().strip().startswith("failed: terminated by the scheduler")


def test_readme_names_the_allocation_and_the_projected_sus(tmp_path):
    """User request 2026-11-22: every bundle names its account explicitly and shows its projected SUs."""
    proj, pf = _project(tmp_path)
    res = Resources(partition="single", ntasks=16, walltime_min=60, account="hpc_test_2026")
    files = {pf.data.name: pf.data, pf.params.name: pf.params, "in.protocol": pf.protocol}
    b = bundle.export(proj, files, _profile(), res, "x", estimate="96 SUs (6 h x 16 cores)")
    text = (b.folder / "README.txt").read_text(encoding="utf-8")
    job = (b.folder / "job.slurm").read_text(encoding="utf-8")
    assert "#SBATCH --account=hpc_test_2026" in job and "#SBATCH --ntasks=16" in job
    assert "Charged to: allocation hpc_test_2026" in text and "Projected:  96 SUs (6 h x 16 cores)" in text
    assert "<" not in text and ">" not in text
    from molforge.core.remote.scheduler import MissingAccount
    with pytest.raises(MissingAccount):                # no account: refused, never the cluster's default (2026-12-06)
        bundle.export_files(proj, pf, _profile(), Resources(partition="single"), "x")
    (b2,) = bundle.export_files(proj, pf, _profile(), RES, "x")
    assert "no SU estimate" in (b2.folder / "README.txt").read_text(encoding="utf-8")


def test_readme_shows_the_running_total_of_the_allocation(tmp_path):
    """User request 2026-11-22: the running total per allocation in each bundle README (balance as given, MolForge's
    bundles since then, actual use where known)."""
    from molforge.core.remote import allocations
    allocations.set_balance("hpc_test_2026", 1000.0, "2026-11-22", "2027-04-01")
    allocations.record("earlier-job", "hpc_test_2026", 6.0, "pilot", date="2026-11-22")
    allocations.set_actual("earlier-job", 5.3)
    proj, pf = _project(tmp_path)
    res = Resources(partition="single", ntasks=16, walltime_min=60, account="hpc_test_2026")
    files = {pf.data.name: pf.data, pf.params.name: pf.params, "in.protocol": pf.protocol}
    b = bundle.export(proj, files, _profile(), res, "x", estimate="50 SUs", su=50.0)
    text = (b.folder / "README.txt").read_text(encoding="utf-8")
    assert "1,000.00 SUs on 2026-11-22" in text and "55.3 SUs (2 bundles, 1 still projected)" in text
    assert "about 944.7 SUs left" in text and "other members' use is not counted" in text
    s = allocations.summary("hpc_test_2026")
    assert s["committed"] == pytest.approx(55.3) and allocations.summary("nobody") is None


def test_a_balance_read_later_the_same_day_leaves_out_that_mornings_charges(tmp_path):
    """2026-12-27: a job charged in the morning was counted again against a balance read that afternoon, which
    already held it. Charges carry the time; a balance with a time counts only what came after it."""
    from molforge.core.remote import allocations
    allocations.record("morning-job", "hpc_day", 249.3, "dpd", date="2026-12-27T02:00:00")
    allocations.set_actual("morning-job", 249.3)
    allocations.record("old-style", "hpc_day", 10.0, "x", date="2026-12-27")      # an older record, date only
    allocations.set_balance("hpc_day", 141.52, "2026-12-27T15:00:00")
    allocations.record("pilot", "hpc_day", 6.1, "pilot", date="2026-12-27T16:00:00")   # after the balance
    s = allocations.summary("hpc_day")
    assert s["committed"] == pytest.approx(6.1) and s["left"] == pytest.approx(135.42)
    assert "141.52 SUs on 2026-12-27 15:00" in allocations.readme_line("hpc_day")


def test_readme_carries_job_notes(tmp_path):
    """Job-specific instructions (for example continuing from a checkpoint) go into README.txt."""
    proj, pf = _project(tmp_path)
    files = {pf.data.name: pf.data, pf.params.name: pf.params, "in.protocol": pf.protocol}
    notes = "To continue:  bash -l continue.sh\n\n    cd {remote_dir}"
    b = bundle.export(proj, files, _profile(), RES, "x", notes=notes)
    text = (b.folder / "README.txt").read_text(encoding="utf-8")
    assert f"    cd {b.remote_dir}" in text and "{remote_dir}" not in text
    assert "Notes for this job" in text and "    " not in text.split("Notes for this job")[1].splitlines()[1]
    assert "To continue:  bash -l continue.sh" in text and text.index("Notes for") < text.index("Files in this bundle")


def test_a_protocol_bundle_projects_its_sus_from_measured_speeds(tmp_path, monkeypatch):
    """A plain protocol's bundle names its projected SUs when the speed registry has runs of about this size
    (2026-12-12: the README said "no SU estimate was made")."""
    from molforge.core.protocol import script
    from molforge.core.remote import speeds
    proj, pf = _project(tmp_path)
    monkeypatch.setattr(script.Protocol, "simulated_time_ps", lambda self: 2400.0)
    pf.protocol.write_text(pf.protocol.read_text(encoding="utf-8").replace("run 1000\n", ""), encoding="utf-8")
    monkeypatch.setattr(speeds, "atoms_in_data", lambda p: 5000)
    monkeypatch.setattr(speeds, "lookup", lambda cluster, cores, kind, atoms: speeds.Speed(
        48.0, 10, "median of 10 measured md run(s) on 16 cores"))
    said = []
    res = Resources(account="hpc_alloc_A", partition="single", ntasks=16, walltime_min=60)
    (b,) = bundle.export_files(proj, pf, _profile(), res, "x", log=said.append)
    readme = (b.folder / "README.txt").read_text(encoding="utf-8")
    hours = 2.4 / 48.0 * 24 + 3 / 60
    assert f"{hours * 16:.1f} SUs per job" in readme and "48.0 ns/day" in readme
    assert any("below the projected" in m for m in said)              # 60 min asked, about 75 projected
    monkeypatch.setattr(speeds, "lookup", lambda *a: None)
    (b,) = bundle.export_files(proj, pf, _profile(), res, "y")
    assert "no SU estimate was made" in (b.folder / "README.txt").read_text(encoding="utf-8")


def test_no_projection_when_a_raw_block_runs_md(tmp_path, monkeypatch):
    """The test project's protocol is all raw text with a run line: MolForge cannot read its length."""
    from molforge.core.remote import speeds
    proj, pf = _project(tmp_path)
    monkeypatch.setattr(speeds, "lookup", lambda *a: speeds.Speed(48.0, 10, "median"))
    said = []
    (b,) = bundle.export_files(proj, pf, _profile(), Resources(account="hpc_alloc_A", partition="single", ntasks=16),
                               "x", log=said.append)
    assert "no SU estimate was made" in (b.folder / "README.txt").read_text(encoding="utf-8")
    assert any("raw block" in m for m in said)


def test_withdraw_bundle_cancels_the_job_and_takes_it_off_the_ledger(tmp_path):
    """Exported bundles the user decides not to submit (blend75, 2026-12-13): cancelled with the reason, their projected
    SUs off the ledger; a job that ran keeps its actual SUs on it."""
    from typer.testing import CliRunner

    from molforge import cli
    from molforge.core.remote import allocations
    proj, pf = _project(tmp_path)
    out = bundle.export_files(proj, pf, _profile(), Resources(account="hpc_alloc_A", partition="single"), "x", replicas=2)
    ids = [b.job.id for b in out]
    for j in ids:
        allocations.record(j, "hpc_alloc_A", 10.0)
    r = CliRunner().invoke(cli.app, ["withdraw-bundle", str(proj.root), ids[0], "--reason", "not needed"])
    assert r.exit_code == 0, r.output
    assert "10.0 SUs off hpc_alloc_A" in r.output
    assert {c["job"] for c in allocations.load()["charges"]} == {ids[1]}
    assert {j["id"]: j["status"] for j in proj.jobs()}[ids[0]] == "cancelled"
    again = CliRunner().invoke(cli.app, ["withdraw-bundle", str(proj.root), ids[0]])
    assert again.exit_code == 2 and "cancelled" in again.output
    allocations.set_actual(ids[1], 3.0)
    with pytest.raises(ValueError, match="it ran"):
        allocations.withdraw(ids[1])


def test_a_fairchem_run_is_recorded_per_precision_and_priced_per_gpu_hour(tmp_path, monkeypatch):
    """The UMA gate (2026-12-20): its stages were too short for the MD minimum and recorded on 16 procs, while the
    lookup asked for 1, and the projection charged core hours. Now: kind fairchem-<precision>, one process, a
    1000-step minimum, and the profile's SU per GPU hour."""
    from types import SimpleNamespace

    from molforge.core.potentials.kinds import LMP_FC_MARK
    from molforge.core.protocol import script
    from molforge.core.remote import speeds
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    job = tmp_path / "job"
    job.mkdir()
    (job / "fc_chain.json").write_text(json.dumps({"options": {"precision": "tf32"}}), encoding="utf-8")
    (job / "log.s2.lammps").write_text(
        "Loop time of 194.576 on 16 procs for 4000 steps with 384 atoms\n\n"
        "Performance: 0.888 ns/day, 27.024 hours/ns, 20.558 timesteps/s, 7.894 katom-step/s\n", encoding="utf-8")
    shutil.copy(job / "log.s2.lammps", job / "log.lammps")             # the joined log is not counted twice
    (e,) = speeds.harvest("mock", job, "j1")
    assert (e["kind"], e["cores"], e["ns_per_day"]) == ("fairchem-tf32", 1, 0.888)
    assert speeds.lookup("mock", 1, "fairchem-fp32", 384) is None

    proj, pf = _project(tmp_path)
    pf.params.write_text(LMP_FC_MARK + "\n", encoding="utf-8")
    monkeypatch.setattr(script.Protocol, "simulated_time_ps", lambda self: 1000.0)
    pf.protocol.write_text(pf.protocol.read_text(encoding="utf-8").replace("run 1000\n", ""), encoding="utf-8")
    monkeypatch.setattr(speeds, "atoms_in_data", lambda p: 384)
    res = Resources(account="hpc_alloc_A", partition="gpu", gpus=1, cpus_per_task=16, walltime_min=2000)
    est, su = bundle.md_estimate(_profile(su_per_gpu_hour=64.0), res, pf, fairchem=SimpleNamespace(precision="tf32"))
    hours = 1.0 / 0.888 * 24 + 3 / 60
    assert su == pytest.approx(hours * 64.0) and "64 SU per GPU hour" in est
    said = []
    assert bundle.md_estimate(_profile(su_per_gpu_hour=64.0), res, pf, said.append) == (None, None)   # FP32: none
    assert any("fairchem-fp32" in m for m in said)
    assert bundle.md_estimate(_profile(), res, pf, said.append,
                              fairchem=SimpleNamespace(precision="tf32")) == (None, None)
    assert any("per GPU hour" in m for m in said)
