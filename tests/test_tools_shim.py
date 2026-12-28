"""parmchk2 -a Y runs system("cp -f all.frcmod ANTECHAMBER.FRCMOD"); on Windows without a Unix tool folder on PATH
that failed every typing (user report 2026-11-20). MolForge's cp.cmd shim makes it work with no cp on PATH."""
import os
import shutil

import pytest

from molforge.core import tools


@pytest.mark.amber
@pytest.mark.skipif(os.name != "nt", reason="the shim is for Windows' cmd.exe")
def test_typing_works_without_cp_on_path(tmp_path, monkeypatch):
    from molforge.core import workflow as wf
    keep = [d for d in os.environ["PATH"].split(os.pathsep)
            if d and not (os.path.exists(os.path.join(d, "cp.exe")) or os.path.exists(os.path.join(d, "cp")))]
    monkeypatch.setenv("PATH", os.pathsep.join(keep))
    tools.amberhome.cache_clear()
    try:
        assert shutil.which("cp") is None
        assert (tools.shim_dir() / "cp.cmd").exists()
        m = wf.build_molecule("CCO", "ethanol", steps=50)
        r = wf.parametrize(m, "gasteiger", workdir=tmp_path / "ff")
        assert r.ok and (tmp_path / "ff" / "all.frcmod").exists()
    finally:
        tools.amberhome.cache_clear()


@pytest.mark.skipif(os.name != "nt", reason="Windows power request")
def test_keep_awake_requests_and_releases():
    """Local calculations ask Windows not to sleep while they run (two ORCA runs were killed by sleep, 2026-11-20)."""
    with tools.keep_awake() as k:
        assert k.on
    r = tools.run(["cmd", "/c", "exit", "0"])
    assert r.returncode == 0
