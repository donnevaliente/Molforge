"""RESP's cost question is skipped when every planned HF run is already finished in the work folder (a copied
cache): resp.all_cached."""
from types import SimpleNamespace

import numpy as np

from molforge.core.ff import resp
from molforge.core.model.system import System


def _finish(wd, base, text):
    wd.mkdir(parents=True, exist_ok=True)
    (wd / f"{base}.inp").write_text(text, encoding="utf-8")
    (wd / f"{base}.gbw").write_bytes(b"x")
    (wd / f"{base}.out").write_text("... ****ORCA TERMINATED NORMALLY****", encoding="utf-8")


def test_all_cached(tmp_path):
    s = System("w")
    s.add_atoms([8, 1, 1], np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]], float))
    syms = s.symbols()
    cands = [SimpleNamespace(label=f"xtb{i}", xyz=s.positions + 0.01 * i) for i in range(1, 5)]
    sp = [resp._orca_input("HF 6-31G* TightSCF", syms, c.xyz, 0, 1, 8) for c in cands]
    opt = [resp._orca_input("HF 6-31G* TightSCF Opt", syms, c.xyz, 0, 1, 8) for c in cands]
    assert not resp.all_cached(s, cands, 2, tmp_path, 0, 1, 8)
    for c, t in zip(cands, sp):
        _finish(tmp_path / f"hf_{c.label}", "sp", t)
    _finish(tmp_path / "hf_xtb2", "qm", opt[1])
    assert not resp.all_cached(s, cands, 2, tmp_path, 0, 1, 8)       # one optimisation of two
    _finish(tmp_path / "hf_xtb4", "qm", opt[3])
    assert resp.all_cached(s, cands, 2, tmp_path, 0, 1, 8)
    assert resp.all_cached(s, cands, 2, tmp_path, 0, 1, 4)           # another core count: the same calculation
    assert not resp.all_cached(s, cands, 2, tmp_path, 1, 2, 8)       # another charge is not
