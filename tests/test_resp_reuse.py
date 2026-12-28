"""RESP reruns take ORCA runs that already finished in the work folder, and only those (no ORCA needed here)."""
from pathlib import Path

import numpy as np
import pytest

from molforge.core.ff import resp

SYMS = ["O", "H", "H"]
XYZ = np.array([[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]])
BOGUS = Path("C:/no/such/orca.exe")


def _finished(wd: Path, keywords: str, xyz=XYZ, normal: bool = True) -> None:
    """A run as _run_orca leaves it: the input it writes, an output, a wavefunction."""
    lines = [f"! {keywords}", "%pal nprocs 4 end", "* xyz 0 1"]
    lines += [f"{s:2s} {x:16.10f} {y:16.10f} {z:16.10f}" for s, (x, y, z) in zip(SYMS, xyz)]
    (wd / "qm.inp").write_text("\n".join(lines + ["*", ""]), encoding="utf-8")
    (wd / "qm.out").write_text("... FINAL SINGLE POINT ENERGY -76.0\n" +
                               ("****ORCA TERMINATED NORMALLY****\n" if normal else "aborted\n"), encoding="utf-8")
    (wd / "qm.gbw").write_bytes(b"gbw")


def test_an_identical_finished_run_is_taken_without_running_orca(tmp_path):
    _finished(tmp_path, "HF 6-31G* TightSCF")
    resp.REUSED.clear()
    out = resp._run_orca(BOGUS, tmp_path, "qm", "HF 6-31G* TightSCF", SYMS, XYZ, 0, 1, 4, 60)
    assert "TERMINATED NORMALLY" in out and resp.REUSED == [tmp_path.name]


def test_a_run_finished_on_other_cores_is_taken(tmp_path):
    """ORCA gives the same energy, charges and geometry (to 1e-9 Å) on 1 and 8 cores (ethanol, ethyl acetate,
    2026-12-27); small molecules now run on fewer cores than the results already on users' disks."""
    _finished(tmp_path, "HF 6-31G* TightSCF")
    resp.REUSED.clear()
    assert "TERMINATED NORMALLY" in resp._run_orca(BOGUS, tmp_path, "qm", "HF 6-31G* TightSCF", SYMS, XYZ, 0, 1, 8, 60)
    assert resp.REUSED == [tmp_path.name]


@pytest.mark.parametrize("change", ["keywords", "geometry", "abnormal", "no_gbw", "charge"])
def test_anything_else_is_run_again(tmp_path, change):
    _finished(tmp_path, "HF 6-31G* TightSCF Opt" if change == "keywords" else "HF 6-31G* TightSCF",
              XYZ + (1e-3 if change == "geometry" else 0.0), normal=change != "abnormal")
    if change == "no_gbw":
        (tmp_path / "qm.gbw").unlink()
    resp.REUSED.clear()
    with pytest.raises(Exception):                       # it tries to run the (missing) ORCA
        resp._run_orca(BOGUS, tmp_path, "qm", "HF 6-31G* TightSCF", SYMS, XYZ,
                       *((1, 2) if change == "charge" else (0, 1)), 4, 60)
    assert resp.REUSED == []
    assert not (tmp_path / "qm.out").exists()            # the old output is gone: it was not this input's


def test_group_lines_that_look_like_a_molecule_header_are_left_alone():
    """A charge group ending in the last atom gives the line "1 3" for a 3-atom molecule, which reads like a block's
    "charge natoms" header; only the nmol blocks are edited (2026-12-12, a 55-atom cross-trimer)."""
    from molforge.core.ff import resp
    text = ("Resp charges\n\n &cntrl\n\n nmol = 1,\n ihfree = 1,\n\n &end\n    1.0\nmolecule\n    0    3\n"
            "    6    0\n    1    0\n    1    2\n    2   0.000\n    1    1    1    2\n    1   0.000\n    1    3\n")
    out = resp.untie_groups(text, [([0, 1], 0.0), ([2], 0.0)], 3)
    assert out.splitlines()[-1] == "    1    3" and out.splitlines()[-3] == "    1    1    1    2"
    assert out.splitlines()[13] == "    1    0"                         # atom 3 no longer tied across groups
    tied = resp.tie_atoms(text, [[0, 1]], 3)
    assert tied.splitlines()[-1] == "    1    3" and tied.splitlines()[12] == "    1    1"


def test_reused_runs_leave_no_timing(tmp_path, monkeypatch):
    """A run read back in milliseconds is not an HF optimisation timing: it is neither recorded nor fitted
    (2026-12-12: 0.0 s per cycle made the estimate's fit take the log of zero)."""
    import json

    from molforge.core.ff import qmcost
    monkeypatch.setattr(qmcost, "history_file", lambda: tmp_path / "qm_timings.json")
    qmcost.record(400, 8, 0.2, 30)
    assert not (tmp_path / "qm_timings.json").exists()
    qmcost.record(400, 8, 300.0, 30)
    (tmp_path / "qm_timings.json").write_text(json.dumps(
        [*json.loads((tmp_path / "qm_timings.json").read_text()), {"nbf": 432, "nprocs": 8, "s_per_cycle": 0.0,
                                                                    "cycles": 39}]))
    assert qmcost.load_history() == [(400, 8, 10.0)]


def _trajectory(wd: Path, frames) -> None:
    text = ""
    for k, f in enumerate(frames):
        text += f"{len(SYMS)}\nCoordinates from ORCA-job qm E -76.0{k}\n"
        text += "".join(f"  {s} {x:.8f} {y:.8f} {z:.8f}\n" for s, (x, y, z) in zip(SYMS, f))
    (wd / "qm_trj.xyz").write_text(text, encoding="utf-8")


def _stopped(wd: Path, keywords="HF 6-31G* TightSCF Opt") -> None:
    """An optimisation stopped by the timeout: its input and trajectory, no output (ORCA's stdout is written at the
    end)."""
    (wd / "qm.inp").write_text(resp._orca_input(keywords, SYMS, XYZ, 0, 1, 4), encoding="utf-8")
    _trajectory(wd, [XYZ, XYZ + 0.01, XYZ + 0.02])


def _ran(monkeypatch):
    seen = []

    def fake(cmd, cwd, env, timeout):
        seen.append(Path(cwd, "qm.inp").read_text(encoding="utf-8"))
        Path(cwd, "qm.gbw").write_bytes(b"gbw")

        class R:
            stdout = "FINAL SINGLE POINT ENERGY -76.1\n****ORCA TERMINATED NORMALLY****\n"
        return R()
    monkeypatch.setattr(resp.tools, "run", fake)
    return seen


def test_a_stopped_optimisation_continues_from_its_last_geometry(tmp_path, monkeypatch):
    """2026-12-24: a 128-atom HF/6-31G* optimisation (PMMA V1's DXB trimer) neared the 6 h limit; a rerun continues
    from the trajectory's last frame instead of the start, and the finished run is reused on later reruns."""
    _stopped(tmp_path)
    seen = _ran(monkeypatch)
    resp.REUSED.clear()
    resp.RESUMED.clear()
    resp._run_orca(BOGUS, tmp_path, "qm", "HF 6-31G* TightSCF Opt", SYMS, XYZ, 0, 1, 4, 60, resume=True)
    assert resp.RESUMED == [tmp_path.name]
    assert seen[0] == resp._orca_input("HF 6-31G* TightSCF Opt", SYMS, XYZ + 0.02, 0, 1, 4)
    assert (tmp_path / "qm.origin").read_text(encoding="utf-8") == resp._orca_input(
        "HF 6-31G* TightSCF Opt", SYMS, XYZ, 0, 1, 4)
    (tmp_path / "qm.out").write_text("****ORCA TERMINATED NORMALLY****\n", encoding="utf-8")
    resp._run_orca(BOGUS, tmp_path, "qm", "HF 6-31G* TightSCF Opt", SYMS, XYZ, 0, 1, 4, 60, resume=True)
    assert resp.REUSED == [tmp_path.name] and len(seen) == 1


@pytest.mark.parametrize("case", ["no_resume", "other_input", "other_molecule"])
def test_a_trajectory_is_only_resumed_for_the_same_optimisation(tmp_path, monkeypatch, case):
    _stopped(tmp_path, "HF 6-31G* TightSCF Opt" if case != "other_input" else "HF 6-31G* TightSCF Opt Freq")
    if case == "other_molecule":
        (tmp_path / "qm_trj.xyz").write_text("3\nx\n  N 0 0 0\n  H 1 0 0\n  H 0 1 0\n", encoding="utf-8")
    seen = _ran(monkeypatch)
    resp.RESUMED.clear()
    resp._run_orca(BOGUS, tmp_path, "qm", "HF 6-31G* TightSCF Opt", SYMS, XYZ, 0, 1, 4, 60,
                   resume=case != "no_resume")
    assert resp.RESUMED == [] and seen[0] == resp._orca_input("HF 6-31G* TightSCF Opt", SYMS, XYZ, 0, 1, 4)
    assert not (tmp_path / "qm.origin").exists()
