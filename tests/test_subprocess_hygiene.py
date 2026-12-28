"""Child processes (2026-11-28, from the full-suite sweep): no pipe left open, no child left running when the caller
fails, no stall when a child writes much to a pipe that is read only at the end."""
import json
import subprocess
import sys
import textwrap
import threading

import numpy as np
import pytest


def _spy_popen(monkeypatch, module, script):
    """Every Popen in ``module`` runs ``script`` with this Python instead; the started processes are kept."""
    real = subprocess.Popen
    started = []

    def fake(cmd, *a, **k):
        p = real([sys.executable, str(script)], *a, **k)
        started.append(p)
        return p

    monkeypatch.setattr(module.subprocess, "Popen", fake)
    return started


def test_a_failing_thermo_callback_stops_lammps(tmp_path, monkeypatch):
    from molforge.core import tools
    from molforge.core.engine import lammps as eng
    script = tmp_path / "fake_lmp.py"
    script.write_text(textwrap.dedent("""
        import sys, time
        print("Step Temp PotEng", flush=True)
        for i in range(100000):
            print(f"{i} 300.0 -1.0", flush=True)
            time.sleep(0.01)
    """))
    monkeypatch.setattr(tools, "lammps", lambda: tools.Tool("lammps", tmp_path / "fake_lmp.py"))
    started = _spy_popen(monkeypatch, eng, script)

    def on_line(line):
        if line.startswith("3 "):
            raise RuntimeError("the plot failed")

    with pytest.raises(RuntimeError, match="the plot failed"):
        eng.run(tmp_path, accel="cpu", on_line=on_line)
    p = started[0]
    assert p.poll() is not None                     # stopped, not left running unread
    assert p.stdout.closed


def test_the_optimiser_does_not_stall_on_a_chatty_worker(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    from molforge.core import tools
    from molforge.core.build import optimize as opt
    from molforge.core.build.rdkit_bridge import from_smiles
    s = from_smiles("O", "water")
    pos = np.asarray(s.atoms["position"], float) + 0.01
    script = tmp_path / "fake_ob.py"
    done = {"done": True, "positions": pos.tolist(), "energy": -1.5, "unit": "kcal/mol", "converged": True,
            "force_field": "uff"}
    script.write_text(textwrap.dedent(f"""
        import sys
        sys.stdin.read()
        sys.stderr.write("Open Babel warning: a long line of text\\n" * 30000)   # about 1 MB, more than any pipe holds
        sys.stderr.flush()
        print({json.dumps(json.dumps({"step": 0, "energy": -1.0, "positions": pos.tolist()}))}, flush=True)
        print({json.dumps(json.dumps(done))}, flush=True)
    """))
    monkeypatch.setattr(tools, "ob_worker_cmd", lambda: ["unused"])
    started = _spy_popen(monkeypatch, opt, script)
    out = {}
    t = threading.Thread(target=lambda: out.setdefault("r", opt.optimize(s)), daemon=True)
    t.start()
    t.join(60)
    if t.is_alive():
        for p in started:
            p.kill()
        pytest.fail("optimize stalled: the worker blocked on a full stderr pipe")
    r = out["r"]
    assert r.energy == -1.5 and r.converged and np.allclose(s.atoms["position"], pos)
    assert started[0].poll() is not None and started[0].stdout.closed


def test_a_worker_without_a_result_reports_its_stderr(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    from molforge.core import tools
    from molforge.core.build import optimize as opt
    from molforge.core.build.rdkit_bridge import from_smiles
    script = tmp_path / "dead_ob.py"
    script.write_text("import sys\nsys.stdin.read()\nsys.stderr.write('openbabel: no force field uff\\n')\n")
    monkeypatch.setattr(tools, "ob_worker_cmd", lambda: ["unused"])
    _spy_popen(monkeypatch, opt, script)
    with pytest.raises(opt.OptimizeError, match="no force field uff"):
        opt.optimize(from_smiles("O", "water"))
