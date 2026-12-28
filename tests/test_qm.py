"""QM hand-off (Phase 5.3, docs/phase5.md): readers checked on real program output, the ORCA round trip against a
direct ORCA run, job bundles, regions cut from cured networks with link hydrogens, training sets."""
import gzip
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from molforge.core.qm import result as R

FIX = Path(__file__).parent / "fixtures"
G16 = FIX / "qm"


# --------------------------------------------------------------------------- Gaussian (cclib's real G16 outputs)
def test_gaussian_frequency_job_hessian_and_gradient_are_consistent():
    g = R.read_gaussian_log(G16 / "g16_dvb_ir.out.gz")
    assert g.normal and g.n_atoms == 20 and g.charge == 0 and g.multiplicity == 1
    assert g.method == "RB3LYP/STO-3G (Freq)"
    assert g.energy == pytest.approx(-382.308266602, abs=1e-9)
    assert len(g.frequencies) == 54 and g.frequencies[0] == pytest.approx(53.1981)
    # the parsed Hessian gives the printed frequencies (an independent check of the archive parse)
    f = R.frequencies_from_hessian(g.hessian, g.symbols, g.hessian_geometry)
    assert np.abs(f - np.array(g.frequencies)).max() < 0.01
    # the archive's gradient is minus the printed forces (read here by a separate, plain parse)
    text = gzip.open(G16 / "g16_dvb_ir.out.gz", "rt").read()
    blk = text[text.rfind("Forces (Hartrees/Bohr)"):].splitlines()[3:23]
    forces = np.array([[float(v) for v in ln.split()[2:5]] for ln in blk])
    assert np.allclose(g.gradient, -forces, atol=1e-8)
    assert abs(g.charges["mulliken"].sum()) < 1e-4


def test_gaussian_optimisation_steps_and_training_frames(tmp_path):
    g = R.read_gaussian_log(G16 / "g16_dvb_gopt.out.gz")
    assert g.normal and len(g.steps) == 5 and all(s.energy is not None and s.gradient is not None for s in g.steps)
    e = [s.energy for s in g.steps]
    assert e[-1] == pytest.approx(-382.308266602, abs=1e-9) and e[-1] <= e[0]
    assert np.abs(g.steps[-1].gradient).max() < np.abs(g.steps[0].gradient).max()      # converging
    n = R.write_extxyz([g], tmp_path / "train.xyz")
    lines = (tmp_path / "train.xyz").read_text().splitlines()
    assert n == 5 and lines[0] == "20"
    m = re.search(r"energy=(-?\d+\.\d+)", lines[1])
    assert float(m.group(1)) == pytest.approx(e[0] * R.HARTREE_EV, rel=1e-12)
    fx = float(lines[2].split()[4])                      # first atom's force x, eV/Å
    assert fx == pytest.approx(-g.steps[0].gradient[0, 0] * R.HARTREE_EV / R.BOHR, abs=1e-9)
    back = R.QMResult.from_dict(json.loads(json.dumps(g.to_dict())))
    assert np.allclose(back.steps[2].gradient, g.steps[2].gradient) and back.method == g.method


def test_fchk_parser_on_the_documented_layout(tmp_path):
    """A SYNTHETIC formatted checkpoint in the documented layout (values not physical): it checks the parser's
    handling of headers, arrays and the triangle, not Gaussian's numbers. A real file is still needed (§5.3)."""
    f = tmp_path / "h2.fchk"
    f.write_text("H2 test\nSP        RHF                                                         STO-3G\n"
                 "Number of atoms                            I                2\n"
                 "Charge                                     I                0\n"
                 "Multiplicity                               I                1\n"
                 "Atomic numbers                             I   N=           2\n           1           1\n"
                 "Current cartesian coordinates              R   N=           6\n"
                 "  0.00000000E+00  0.00000000E+00  0.00000000E+00  0.00000000E+00  0.00000000E+00\n"
                 "  1.40000000E+00\n"
                 "Total Energy                               R     -1.11000000000000E+00\n"
                 "Cartesian Gradient                         R   N=           6\n"
                 "  0.0  0.0 -1.0E-02  0.0  0.0  1.0E-02\n"
                 "Cartesian Force Constants                  R   N=          21\n"
                 + "  ".join(f"{k + 1}.0" for k in range(21)) + "\n"
                 "Mulliken Charges                           R   N=           2\n  0.0  0.0\n")
    r = R.read_fchk(f)
    assert r.symbols == ["H", "H"] and r.charge == 0 and r.multiplicity == 1
    assert r.geometry[1, 2] == pytest.approx(1.4 * R.BOHR) and r.energy == pytest.approx(-1.11)
    assert r.gradient[1, 2] == pytest.approx(0.01)
    assert r.hessian[5, 0] == 16.0 and r.hessian[0, 5] == 16.0 and r.hessian[1, 1] == 3.0
    assert "not yet checked" in r.notes[0]


# --------------------------------------------------------------------------- ORCA round trip
WATER = [("O", (0.0, 0.0, 0.1173)), ("H", (0.0, 0.7572, -0.4692)), ("H", (0.0, -0.7572, -0.4692))]


@pytest.mark.orca
def test_orca_round_trip_matches_a_direct_orca_run(tmp_path):
    """Export to QM (MolForge's input, its ORCA run, its reader) against ORCA run directly on a hand-written input:
    the same energies, geometry, frequencies and charges."""
    from molforge.core.qm import orca as qo
    from molforge.core.react.barriers import orca as run_orca
    sym = [s for s, _ in WATER]
    xyz = np.array([x for _, x in WATER])
    job = qo.QMJob(kind="optfreq", level="hf", charge=0, multiplicity=1, nprocs=2)
    mine = qo.run_here(job, sym, xyz, tmp_path / "mine", "water")
    direct_inp = ("! HF 6-31G* TightSCF Opt Freq CHELPG Hirshfeld\n%pal nprocs 2 end\n* xyz 0 1\n"
                  + "".join(f"{s} {x:.4f} {y:.4f} {z:.4f}\n" for s, (x, y, z) in WATER) + "*\n")
    out = run_orca(direct_inp, tmp_path / "direct", "direct")
    ref = R.read_orca(tmp_path / "direct" / "direct.out")
    assert mine.normal and ref.normal and "ORCA TERMINATED NORMALLY" in out
    assert mine.energy == pytest.approx(ref.energy, abs=1e-9)
    final = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", out)[-1]           # plain parse of the output
    assert mine.energy == pytest.approx(float(final), abs=1e-12)
    assert np.allclose(mine.geometry, ref.geometry, atol=1e-6)
    assert mine.frequencies == ref.frequencies and len(mine.frequencies) == 3
    for k in ("mulliken", "loewdin", "hirshfeld", "chelpg"):
        assert np.allclose(mine.charges[k], ref.charges[k], atol=1e-6) and abs(mine.charges[k].sum()) < 1e-3
    f = R.frequencies_from_hessian(mine.hessian, mine.symbols, mine.hessian_geometry, mine.hessian_masses)
    assert np.abs(f - np.array(mine.frequencies)).max() < 0.2                          # cm-1
    assert mine.gradient is not None and np.abs(mine.gradient).max() < 1e-4            # converged
    assert R.write_extxyz([mine], tmp_path / "w.xyz") == len([s for s in mine.steps if s.gradient is not None])


@pytest.mark.orca
def test_a_qm_bundle_runs_its_own_script_and_imports(tmp_path, monkeypatch):
    """The bundle's job script is run as the cluster would (bash), here, then read back with import_bundle."""
    bash = shutil.which("bash")
    if bash is None:
        pytest.skip("no bash on this machine")
    from molforge.core import tools
    from molforge.core.project import Project
    from molforge.core.qm import orca as qo
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    orca_dir = Path(tools.orca().require()).parent
    posix = subprocess.run([bash, "-c", f'cygpath -u "{orca_dir}" 2>/dev/null || echo "{orca_dir.as_posix()}"'],
                           capture_output=True, text=True).stdout.strip()
    prof = ClusterProfile(alias="mycluster", host="login.hpc.example.edu", user="you", scheduler="slurm",
                          workdir="/work/you/molforge", qm_setup=[f'export PATH="{posix}:$PATH"'])
    prof.save()
    proj = Project.create(tmp_path / "proj", git=False)
    sym = [s for s, _ in WATER]
    xyz = np.array([x for _, x in WATER])
    job = qo.QMJob(kind="engrad", level="hf")
    b = qo.export_bundle(proj, job, sym, xyz, "water", prof,
                         Resources(partition="workq", ntasks=1, walltime_min=30, account="hpc_alloc_A"))
    readme = (b["folder"] / "README.txt").read_text()
    assert "hpc_alloc_A" in readme and "at most 0.5 SU" in readme and "! HF 6-31G* TightSCF EnGrad" in readme
    run = proj.path("results", b["id"])
    shutil.copytree(b["folder"], run)
    r = subprocess.run([bash, "job.slurm"], cwd=run, capture_output=True, text=True, timeout=600)
    assert (run / ".molforge_exit").read_text().strip() == "0", r.stdout + r.stderr
    got = qo.import_bundle(proj, b["id"])
    here = qo.run_here(job, sym, xyz, tmp_path / "here", "water")
    assert got.energy == pytest.approx(here.energy, abs=1e-9)
    assert np.allclose(got.gradient, here.gradient, atol=1e-8)
    assert qo.results_dir(proj).joinpath(f"{b['id']}.json").exists()


# --------------------------------------------------------------------------- regions cut from cured networks
def _data(path: Path, tmp: Path):
    from molforge.core.io.lammps_data import read_data
    if path.suffix == ".gz":
        q = tmp / path.stem
        q.write_bytes(gzip.open(path).read())
        path = q
    return read_data(path)


def _check_closed(src, reg):
    """Every atom taken from the structure keeps all its bonds (to region atoms or to a link hydrogen on the cut
    side), each cut is C–C between sp3 carbons, and the link hydrogens sit 1.09 Å from their carbon."""
    nb_src = src.neighbors()
    s = reg.system
    nb = s.neighbors()
    for k, a in enumerate(reg.atoms):
        assert len(nb[k]) == len(nb_src[a]), f"atom {a} lost a bond"
    z = src.atoms["element"]
    for k, (i, j) in enumerate(reg.links):
        assert z[i] == 6 and z[j] == 6 and len(nb_src[i]) == 4 and len(nb_src[j]) == 4
        h = len(reg.atoms) + k
        c = reg.atoms.index(i)
        assert s.atoms["element"][h] == 1 and np.linalg.norm(s.positions[h] - s.positions[c]) == pytest.approx(1.09)
    assert "formal_charge" in s.atoms and int(s.atoms["formal_charge"].sum()) == reg.charge


def test_regions_around_reacted_sites_of_an_epoxy_amine_network(tmp_path):
    from molforge.core.qm.region import cut_region, reacted_atoms
    before = _data(FIX / "eventlog_cure" / "data.in", tmp_path)
    after = _data(FIX / "eventlog_cure" / "out.data.gz", tmp_path)
    sites = reacted_atoms(before, after)
    assert len(sites) == 62
    z = after.atoms["element"]
    cn = [s for s in sites if sorted((z[s[0]], z[s[1]])) == [6, 7]][:6]       # the new C–N bonds of the cure
    assert cn
    for site in cn:
        reg = cut_region(after, list(site), radius=4.0)
        assert reg.charge == 0 and reg.multiplicity == 1 and not reg.other_charges
        assert abs(reg.md_charge) < 0.2 and reg.links
        _check_closed(after, reg)
        assert set(site) <= set(reg.atoms)


def test_regions_around_exchanged_disulfides_keep_aromatic_rings_whole(tmp_path):
    from molforge.core.qm.region import cut_region, reacted_atoms
    before = _data(FIX / "weld_network" / "data.weld.gz", tmp_path)
    after = _data(FIX / "weld_network" / "weld_on.data.gz", tmp_path)
    sites = reacted_atoms(before, after)
    z = after.atoms["element"]
    assert len(sites) == 6 and all(z[i] == 16 and z[j] == 16 for i, j in sites)
    reg = cut_region(after, list(sites[2]), radius=3.0)
    assert reg.charge == 0 and not reg.other_charges
    assert (reg.system.topology["bonds"]["order"] == 1.5).sum() >= 12                   # two aromatic rings, whole
    i, j = (reg.atoms.index(a) for a in sites[2])
    assert frozenset((i, j)) in {frozenset(map(int, b)) for b in reg.system.topology["bonds"]["atoms"]}   # S–S kept
    _check_closed(after, reg)


def test_a_region_from_an_analysis_frame(tmp_path):
    from molforge.core.analysis.pipeline.frame import Bonds, Frame
    from molforge.core.model.elements import SYMBOL
    from molforge.core.qm.region import cut_region, system_from_frame
    after = _data(FIX / "eventlog_cure" / "out.data.gz", tmp_path)
    pairs = np.asarray(after.topology["bonds"]["atoms"], int)
    fr = Frame({"position": after.positions, "element": np.array([SYMBOL[int(k)] for k in after.atoms["element"]],
                                                                  dtype=object),
                "charge": after.atoms["charge"], "id": np.arange(1, after.n_atoms + 1)},
               Bonds(np.sort(pairs, axis=1), np.zeros(len(pairs), np.int64), "test"), after.cell)
    s = system_from_frame(fr)
    reg = cut_region(s, [0], radius=3.0)
    ref = cut_region(after, [0], radius=3.0)
    assert reg.atoms == ref.atoms and reg.charge == ref.charge


def test_the_command_line(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    run = CliRunner()
    r = run.invoke(app, ["qm", "read", str(G16 / "g16_dvb_ir.out.gz"), "--json", str(tmp_path / "ir.json")])
    assert r.exit_code == 0 and "54 frequencies, 0 imaginary" in r.output
    r = run.invoke(app, ["qm", "region", str(FIX / "eventlog_cure" / "out.data.gz"), "--before",
                         str(FIX / "eventlog_cure" / "data.in"), "--site", "2", "--radius", "4",
                         "--out", str(tmp_path / "r.xyz")])
    assert r.exit_code == 0 and "62 reacted bonds" in r.output and "charge +0" in r.output, r.output
    assert (tmp_path / "r.xyz").read_text().splitlines()[1].startswith("region charge=0")
    r = run.invoke(app, ["qm", "extxyz", str(tmp_path / "t.xyz"), str(tmp_path / "ir.json"),
                         str(G16 / "g16_dvb_gopt.out.gz")])
    assert r.exit_code == 0 and "6 frames written" in r.output, r.output


def test_orca_inputs_are_ascii_whatever_the_level_label():
    """The wB97X-D3 level's label has a Greek omega; ORCA reads ASCII (regression, 2026-11-28)."""
    from molforge.core.qm import orca as qo
    text = qo.orca_input(qo.QMJob(kind="engrad", level="wb97x"), ["H", "H"], np.array([[0, 0, 0], [0, 0, 0.74]]))
    text.encode("ascii")
    assert "# Energy and gradient at wB97X-D3/def2-TZVP" in text and "! wB97X-D3 def2-TZVP TightSCF EnGrad" in text
