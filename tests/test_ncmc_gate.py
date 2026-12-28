"""The NCMC detailed-balance gate as cluster bundles (ADR-0049, user 2026-12-17: four chains on the cluster)."""
import json
import pickle
import zipfile

import numpy as np
import pytest

from molforge.core.react import ncmc
from molforge.core.react import ncmc_gate as gate


def _dmds_box():
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.model.system import Cell
    from molforge.core.react import network as nw
    from molforge.core.react import reaction as rx
    m = from_smiles("CSSC", "dmds")
    wf.parametrize(m, "gasteiger")
    t = rx.build_template(rx.DISULFIDE_METATHESIS, [m, m], [m, m])
    ff = nw.build_ff([m])
    s = m.copy()
    s.replicate_molecule(m, [m.positions + np.array([0.0, 3.6, 0.0])])
    s.cell = Cell.orthorhombic(30.0, 30.0, 30.0)
    s.positions[:] += 15.0 - s.positions.mean(axis=0)
    ff.retype(s)
    return s, t, ff


@pytest.mark.amber
def test_source_zip_and_input_round_trip(tmp_path):
    z = gate.source_zip(tmp_path / gate.SOURCE)
    names = zipfile.ZipFile(z).namelist()
    assert "molforge/core/react/ncmc.py" in names and "molforge/__init__.py" in names
    assert not any(n.startswith(("molforge/gui/", "molforge/render/")) or "__pycache__" in n for n in names)
    s, t, ff = _dmds_box()
    ts = ncmc.TypeSet.from_ff(ff, [s])
    ns = ncmc.NCMCSettings(attempts=3, warmup_steps=100)
    gate.write_input(tmp_path / gate.INPUT, s, [t], ts, ns, [1, 2])
    back = pickle.loads((tmp_path / gate.INPUT).read_bytes())
    assert back["seeds"] == [1, 2] and back["settings"].warmup_steps == 100
    key, tt, mp = ncmc.moves(back["box"], back["templates"])[0]
    new = ncmc.swapped(back["box"], tt, mp, back["typeset"])        # retyping without AmberTools
    assert len(new.topology["bonds"]["atoms"]) == len(s.topology["bonds"]["atoms"])


def test_projected_hours():
    ns = ncmc.NCMCSettings(attempts=125, segment_steps=500, protocol_steps=20000, warmup_steps=50000)
    h = gate.projected_hours(ns, 2.0, 1.2)
    assert abs(h - ((50000 + 125 * 500) * 2.0 + 125 * 20000 * 3.2) / 3.6e6) < 1e-9


def test_combine_pools_the_chains(tmp_path):
    rng = np.random.default_rng(3)
    for k in (1, 2):
        d = tmp_path / f"chain{k}" / "ncmc_run"
        d.mkdir(parents=True)
        rows = [{**ncmc.Attempt(i, [0, 1], 4, 1, 4, 1, 0.0, float(rng.normal(1.0, 0.5)), 1e-5).__dict__,
                 "shadow": 0.0} for i in range(20)]
        name = "ncmc.json" if k == 1 else "ncmc_progress.json"      # a chain stopped at its wall time
        (d / name).write_text(json.dumps({"attempts": rows, "notes": [], "wall_s": 1.0}))
    out = gate.combine([tmp_path / "chain1", tmp_path / "chain2", tmp_path / "missing"], 400.0)
    assert out["attempts"] == 40 and [c["attempts"] for c in out["chains"]] == [20, 20, 0]
    assert out["chains"][1]["source"] == "ncmc_progress.json" and "jarzynski_lhs" in out["stats"]


@pytest.mark.amber
def test_export_chains_writes_one_job_per_chain(tmp_path):
    from molforge.core.project import Project
    from molforge.core.remote import buildenv
    from tests.test_cluster_envs import _profile
    p = _profile()
    p.save()
    buildenv.write_kit(buildenv.BuildSpec("ncmc", "python-cpu", accelerator="none"), p, "acct")
    s, t, ff = _dmds_box()
    ts = ncmc.TypeSet.from_ff(ff, [s])
    proj = Project.create(tmp_path / "gate", git=False)
    ns = ncmc.NCMCSettings(attempts=125, warmup_steps=50000)
    with pytest.raises(gate.GateError, match="planned"):     # submitted before the build, the chains failed in seconds
        gate.export_chains(proj, s, [t], ts, ns, p, "ncmc", "acct")
    e = p.env("ncmc")
    e.planned, e.python = False, {"lammps_lib": "20260930", "lammps_lib_styles": {"dihedral fourier": False}}
    p.set_env(e)
    with pytest.raises(gate.GateError, match="fourier"):
        gate.export_chains(proj, s, [t], ts, ns, p, "ncmc", "acct")
    e.python["lammps_lib_styles"]["dihedral fourier"] = True
    p.set_env(e)
    bs = gate.export_chains(proj, s, [t], ts, ns, p, "ncmc", "acct", chains=2, cores=8, walltime_h=6.0)
    assert len(bs) == 2
    for k, b in enumerate(bs, 1):
        files = {f.name for f in b.folder.iterdir()}
        assert {gate.INPUT, gate.SOURCE, gate.CHAIN_PY, gate.END_IN, "job.sh"} <= files or \
            {gate.INPUT, gate.SOURCE, gate.CHAIN_PY, gate.END_IN} <= files
        job = next(f for f in b.folder.iterdir() if f.suffix in (".sh", ".slurm") and f.name != "submit.sh")
        text = job.read_text()
        assert "#SBATCH --account=acct" in text and "#SBATCH --cpus-per-task=8" in text
        assert f"python {gate.CHAIN_PY} {k} 8" in text and "MOLFORGE_LAMMPS" in text and "mpirun" not in text
        assert "conda activate" in text


GUARD = '''import importlib.abc, sys
ALLOW = {"numpy", "scipy", "rdkit", "lammps", "molforge", "sitecustomize", "usercustomize"}
class Guard(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        top = name.split(".")[0]
        if top in sys.stdlib_module_names or top in ALLOW or top.startswith("_"):
            return None
        raise ModuleNotFoundError(f"No module named {name!r} (not in the cluster's ncmc-python environment)")
sys.meta_path.insert(0, Guard())
'''


def test_the_chain_s_code_needs_only_the_cluster_environment_s_packages(tmp_path):
    """The first chains on the cluster (2026-12-17) stopped in seconds: plugin discovery imported the cluster
    profile, which imported tomli_w, absent from the python-cpu environment (numpy, scipy, RDKit, LAMMPS's module).
    The chain's imports and the force-field plugin lookup run here with everything else refused. Optional imports
    that numpy, scipy or RDKit try and skip (cython, pyPgSQL, charset_normalizer) are refused too, as there."""
    import os
    import subprocess
    import sys
    from pathlib import Path
    guard = tmp_path / "guard"
    guard.mkdir()
    (guard / "sitecustomize.py").write_text(GUARD, encoding="utf-8")
    src = Path(gate.__file__).parents[3]
    code = ("from molforge.core.react import ncmc, ncmc_gate\n"
            "from molforge.core.engine import lammps_worker\n"
            "from molforge.core.ff import plugins\n"
            "plugins.get(plugins.DEFAULT_ID).conventions()\n"
            "print('imports ok')\n")
    env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(guard), str(src)]), "MOLFORGE_OFFLINE": "1"}
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, timeout=300,
                       stdin=subprocess.DEVNULL)
    assert r.returncode == 0 and "imports ok" in r.stdout, r.stderr[-2000:]
