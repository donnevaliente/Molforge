"""RESP charge groups with symmetry equivalences (found by manual chapter 13's PEO example, 2026-11-29).

The oligomer CH3O-(CH2CH2O)3-CH3 (methyl and methoxy caps) is symmetric, so respgen made atoms of different charge
groups equivalent; with the groups "first unit + cap = 0" and "middle unit = 0" the constraints contradicted each
other and resp returned charges summing to -0.025 e. The fixture is that fit's real input (resp1.in, resp2.in, the
ESP of its conformer)."""
from __future__ import annotations

import gzip
import shutil
from pathlib import Path

import numpy as np
import pytest

from molforge.core import tools
from molforge.core.ff.resp import read_qout, untie_groups

FIX = Path(__file__).parent / "fixtures" / "resp_groups"
GROUPS = [(list(range(0, 11)), 0.0), (list(range(11, 18)), 0.0)]      # 0-based: head unit + cap, middle unit
N = 30


def _ivary(text: str) -> dict[int, int]:
    lines = text.splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.split() == ["0", str(N)])
    return {k: int(lines[i + k].split()[1]) for k in range(1, N + 1)}


def _block(k: int) -> int:
    return next((g for g, (atoms, _) in enumerate(GROUPS) if k - 1 in atoms), -1)


@pytest.mark.parametrize("name", ["resp1.in", "resp2.in"])
def test_no_equivalence_crosses_a_group(name):
    before = _ivary((FIX / name).read_text())
    assert any(v > 0 and _block(v) != _block(k) for k, v in before.items())        # what respgen wrote
    after = _ivary(untie_groups((FIX / name).read_text(), GROUPS, N))
    assert not any(v > 0 and _block(v) != _block(k) for k, v in after.items())
    for k, v in before.items():                    # frozen atoms stay frozen; equivalences inside a group stay
        if v < 0:
            assert after[k] == v
        elif v > 0 and _block(v) == _block(k):
            assert after[k] == v


def test_the_fit_now_meets_every_constraint(tmp_path):
    if not tools.amberhome().ok:
        pytest.skip("AmberTools resp not available")
    for f in ("resp1.in", "resp2.in"):
        (tmp_path / f).write_text(untie_groups((FIX / f).read_text(), GROUPS, N), newline="\n")
    with gzip.open(FIX / "mol.esp.gz", "rb") as src, open(tmp_path / "mol.esp", "wb") as dst:
        shutil.copyfileobj(src, dst)
    resp = tools.amber_bin("resp")
    env = tools.amberhome().env
    for args in ([resp, "-O", "-i", "resp1.in", "-o", "resp1.out", "-p", "resp1.pch", "-t", "resp1.chg", "-e",
                  "mol.esp"],
                 [resp, "-O", "-i", "resp2.in", "-o", "resp2.out", "-p", "resp2.pch", "-q", "resp1.chg", "-t",
                  "resp2.chg", "-e", "mol.esp"]):
        assert tools.run(args, cwd=tmp_path, env=env, timeout=120).returncode == 0
    q = read_qout(tmp_path / "resp2.chg", N)
    assert abs(q.sum()) < 1e-4 and abs(q[:11].sum()) < 1e-4 and abs(q[11:18].sum()) < 1e-4
    assert abs(q[18:].sum()) < 1e-4                                       # so the tail unit + cap is neutral too
    assert np.all(np.abs(q) < 1.5)


def test_atoms_are_tied_across_classes_and_frozen_atoms_are_left_alone():
    """``tie_atoms`` (cellulose's identical middle residues, 2026-12-05): a tie merges respgen's own classes, every
    member points at the class's lowest atom, frozen atoms stay frozen and a frozen/fitted mix is refused."""
    from molforge.core.ff.charges import ChargeError
    from molforge.core.ff.resp import tie_atoms
    s1 = _ivary(tie_atoms((FIX / "resp1.in").read_text(), [[12, 13], [14, 15]], N))
    assert s1[14] == 13 and s1[13] == 0 and s1[16] == 15 and s1[15] == 0          # 1-based in resp's input
    assert s1[19] == 12 and s1[26] == 5                                           # respgen's own ties kept
    s2 = _ivary(tie_atoms((FIX / "resp2.in").read_text(), [[14, 7]], N))
    members = [8, 9, 15, 16, 17, 18, 24, 25]               # H7's class and H14's class, merged
    assert s2[8] == 0 and all(s2[k] == 8 for k in members[1:])
    assert s2[5] == -99 and s2[12] == -99                  # the ether oxygens stay frozen in stage 2
    with pytest.raises(ChargeError, match="freezes the others"):
        tie_atoms((FIX / "resp2.in").read_text(), [[11, 12]], N)                  # O frozen, C fitted


def test_a_fit_with_tied_atoms_gives_them_one_charge(tmp_path):
    if not tools.amberhome().ok:
        pytest.skip("AmberTools resp not available")
    from molforge.core.ff.resp import tie_atoms
    ties = [[12, 13], [14, 15]]
    for f in ("resp1.in", "resp2.in"):
        (tmp_path / f).write_text(tie_atoms(untie_groups((FIX / f).read_text(), GROUPS, N), ties, N), newline="\n")
    with gzip.open(FIX / "mol.esp.gz", "rb") as src, open(tmp_path / "mol.esp", "wb") as dst:
        shutil.copyfileobj(src, dst)
    resp = tools.amber_bin("resp")
    env = tools.amberhome().env
    for args in ([resp, "-O", "-i", "resp1.in", "-o", "resp1.out", "-p", "resp1.pch", "-t", "resp1.chg", "-e",
                  "mol.esp"],
                 [resp, "-O", "-i", "resp2.in", "-o", "resp2.out", "-p", "resp2.pch", "-q", "resp1.chg", "-t",
                  "resp2.chg", "-e", "mol.esp"]):
        assert tools.run(args, cwd=tmp_path, env=env, timeout=120).returncode == 0
    for chg in ("resp1.chg", "resp2.chg"):
        q = read_qout(tmp_path / chg, N)
        assert abs(q[12] - q[13]) < 1e-4 and abs(q[14] - q[15]) < 1e-4, chg
    assert abs(q.sum()) < 1e-4 and abs(q[:11].sum()) < 1e-4 and abs(q[11:18].sum()) < 1e-4
