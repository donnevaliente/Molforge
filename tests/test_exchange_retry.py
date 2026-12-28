"""An exchange hold that stops on a lost bond continues inside its job from the newest checkpoint with new exchange
seeds (user 2026-12-27): the job script's loop, retry.sh's decisions, and the analysis's report."""
from __future__ import annotations

import shutil
import subprocess

import pytest

from molforge.core.properties import runfiles as rf
from molforge.core.protocol import checkpoint as ck
from molforge.core.remote import bundle as rb

BASH = shutil.which("bash")


def test_the_job_line_becomes_a_retry_loop():
    text = rb.retry_loop("srun lmp_mpi -in in.protocol -log log.lammps")
    lines = text.split("\n")
    assert lines[0] == "srun lmp_mpi -in in.protocol -log log.lammps" and lines[-1] == "(exit $rc)"
    assert 'srun lmp_mpi -in "in.retry.$molforge_try" -log "log.retry.$molforge_try.lammps"' in text
    assert '"$molforge_try" -lt 3' in text and rb.MAX_RETRIES == ck.MAX_RETRIES
    with pytest.raises(ValueError):
        rb.retry_loop("srun lmp_mpi -in in.speed -log log.lammps")


TEMPLATE = """# MolForge continuation template for hold x640: continue.sh fills in @CKPT@, @STEP@ and @END@.
# end_step 1000000
# steps_per_ns 1000000
# last 1
# extendable {ext}
read_data       @CKPT@
reset_timestep  @STEP@
fix             rxn all bond/react stabilization yes statted 0.03 &
                react a all 10 2.0 4.3 a_pre a_post a.map prob 0.01 9308 stabilize_steps 100 &
                react b all 10 2.0 4.3 b_pre b_post b.map prob 0.0065 9315 stabilize_steps 100
variable s2_prob equal 0.01
run             @END@ upto
"""


def _job(tmp_path, ext=1, error="ERROR on proc 14: Bond atoms 5267 5291 missing on proc 14 at step 432935"):
    d = tmp_path / "job"
    d.mkdir(parents=True)
    (d / "retry.sh").write_text(ck.RETRY_SH, encoding="utf-8", newline="\n")
    (d / "cont_x640.in").write_text(TEMPLATE.format(ext=ext), encoding="utf-8", newline="\n")
    (d / "ckpt_x640_400000.data").write_text("x", encoding="utf-8")
    (d / "log.lammps").write_text(f"Step Temp\n{error}\n", encoding="utf-8", newline="\n")
    return d


def _retry(d, n=0):
    env = {"PATH": subprocess.run([BASH, "-c", "echo $PATH"], capture_output=True, text=True).stdout.strip()}
    return subprocess.run([BASH, "retry.sh", str(n)], cwd=d, capture_output=True, text=True, env=env)


@pytest.mark.skipif(BASH is None, reason="needs bash")
def test_a_lost_bond_continues_from_the_newest_checkpoint_with_new_seeds(tmp_path):
    d = _job(tmp_path)
    r = _retry(d)
    assert r.returncode == 0, r.stdout + r.stderr
    text = (d / "in.retry.1").read_text(encoding="utf-8")
    assert "read_data       ckpt_x640_400000.data" in text and "reset_timestep  400000" in text
    assert "run             1000000 upto" in text
    assert "prob 0.01 10308 " in text and "prob 0.0065 10315 " in text and "variable s2_prob equal 0.01" in text
    (rec,) = rf.retries(d)
    assert rec.startswith("retry 1: from ckpt_x640_400000.data (step 400000), exchange seeds +1000")
    # no new error since: the job stops (a crash that wrote nothing is not retried on an old error)
    assert _retry(d, 1).returncode != 0
    with open(d / "log.lammps", "a", encoding="utf-8", newline="\n") as f:
        f.write("ERROR on proc 3: Bond atoms 1 2 missing on proc 3 at step 450001\n")
    r = _retry(d, 1)
    assert r.returncode == 0 and "prob 0.01 11308 " in (d / "in.retry.2").read_text(encoding="utf-8")
    assert len(rf.retries(d)) == 2


@pytest.mark.skipif(BASH is None, reason="needs bash")
def test_other_stops_are_not_retried(tmp_path):
    assert _retry(_job(tmp_path / "a", error="ERROR: Unrecognized pair style 'x'")).returncode != 0
    assert _retry(_job(tmp_path / "b", ext=0)).returncode != 0          # not in an exchange hold
    d = _job(tmp_path / "c")
    (d / "ckpt_x640_400000.data").unlink()
    assert _retry(d).returncode != 0 and not (d / "in.retry.1").exists()  # no checkpoint yet
    assert rf.retries(tmp_path / "a" / "job") == []


@pytest.mark.skipif(BASH is None, reason="needs bash")
def test_the_job_loop_runs_the_retry_and_ends_on_its_exit_code(tmp_path):
    d = _job(tmp_path, error="")
    (d / "fake_lmp.sh").write_text(
        'log="$4"\n'
        'if [ "$2" = "in.protocol" ]; then echo "ERROR on proc 1: Bond atoms 3 4 missing on proc 1 at step 5" >> "$log";'
        ' exit 1; fi\n'
        'echo "ran $2" >> "$log"; exit 0\n', encoding="utf-8", newline="\n")
    script = "set -u\n" + rb.retry_loop("bash fake_lmp.sh -in in.protocol -log log.lammps") + "\necho rc=$?\n"
    (d / "job.sh").write_text(script, encoding="utf-8", newline="\n")
    r = subprocess.run([BASH, "job.sh"], cwd=d, capture_output=True, text=True)
    assert r.stdout.strip().endswith("rc=0"), r.stdout + r.stderr
    assert (d / "log.retry.1.lammps").read_text(encoding="utf-8").strip() == "ran in.retry.1"
    assert len(rf.retries(d)) == 1
