"""CP2K bundles (ADR-0045): inputs, a project-job bundle, the output reader on both of CP2K's layouts, and Import
Results writing dft_report.json. The outputs are written here in CP2K's format; no CP2K runs in the tests."""
from __future__ import annotations

import json
import shutil

import numpy as np
import pytest
from ase.build import bulk, fcc111, molecule

from molforge.core.dft import bundle as dftb
from molforge.core.dft import cp2k
from molforge.core.remote import bundle as rb
from molforge.core.remote.scheduler import Resources

from .test_bundle import _profile, _project

RES = Resources(account="hpc_alloc_A", partition="single", ntasks=16, walltime_min=30)
SETUP = ["module load cp2k/2024.1"]


def _si():
    return bulk("Si", "diamond", a=5.431, cubic=True)


def test_gamma_input_uses_ot_and_a_kpoint_input_diagonalises():
    si = _si()
    k = cp2k.write_input(si, "cell")
    assert "RUN_TYPE CELL_OPT" in k and "STRESS_TENSOR ANALYTICAL" in k and "SCHEME MONKHORST-PACK 5 5 5" in k
    assert "&DIAGONALIZATION" in k and "&OT" not in k and "TYPE DFTD3(BJ)" in k and "PERIODIC XYZ" in k
    assert k.count("&KIND Si") == 1 and "BASIS_SET DZVP-MOLOPT-SR-GTH" in k and "POTENTIAL GTH-PBE" in k
    assert len([ln for ln in k.splitlines() if ln.strip().startswith("Si ")]) == 8
    assert "FULL_GRID" not in k                                     # k and -k are one point (time reversal)
    big = si.repeat((4, 4, 4))                                      # 21.7 Å edges: Γ only
    g = cp2k.write_input(big, "energy", cp2k.Settings(d3=False))
    assert "&OT" in g and "&KPOINTS" not in g and "DFTD3" not in g and "RUN_TYPE ENERGY_FORCE" in g


def test_inputs_refuse_what_cp2k_cannot_do():
    m = molecule("H2O")
    with pytest.raises(ValueError, match="no cell"):
        cp2k.write_input(m, "energy")
    m.center(vacuum=6.0)
    m.pbc = False
    assert "PERIODIC NONE" in cp2k.write_input(m, "relax") and "STRESS_TENSOR" not in cp2k.write_input(m, "energy")
    with pytest.raises(ValueError, match="periodic in all three"):
        cp2k.write_input(m, "cell")
    with pytest.raises(ValueError, match="task"):
        cp2k.write_input(_si(), "md")


OLD = """ CP2K| version string:                                          CP2K version 9.1
 CP2K| Data directory path                    /opt/cp2k/share/data
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:              -31.580000000000000

 ATOMIC FORCES in [a.u.]

 # Atom   Kind   Element          X              Y              Z
      1      1      Si          0.00100000     0.00000000    -0.00200000
      2      1      Si         -0.00100000     0.00000000     0.00200000
 SUM OF ATOMIC FORCES           0.00000000     0.00000000     0.00000000     0.00000000

 STRESS TENSOR [GPa]

                     X               Y               Z
  X        -1.00000000      0.00000000      0.00000000
  Y         0.00000000     -1.00000000      0.00000000
  Z         0.00000000      0.00000000     -1.00000000

  1/3 Trace(stress tensor):  -1.00000000E+00
  *** SCF run NOT converged ***
  PROGRAM ENDED AT                 2026-12-13 10:00:00.000
"""

NEW = """ CP2K| version string:                                       CP2K version 2024.1
 ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]           -31.600000000000000
 ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]           -31.610000000000000
 FORCES| Atomic forces [hartree/bohr]
 FORCES| Atom x y z |f|
 FORCES|      1  1.00000000E-04  0.00000000E+00  0.00000000E+00  1.00000000E-04
 FORCES|      2 -1.00000000E-04  0.00000000E+00  0.00000000E+00  1.00000000E-04
 FORCES| Sum  0.00000000E+00  0.00000000E+00  0.00000000E+00  0.00000000E+00
 STRESS| Analytical stress tensor [GPa]
 STRESS|                        x                   y                   z
 STRESS|      x        2.00000000E-01      0.00000000E+00      0.00000000E+00
 STRESS|      y        0.00000000E+00      2.00000000E-01      0.00000000E+00
 STRESS|      z        0.00000000E+00      0.00000000E+00      2.00000000E-01
 *** GEOMETRY OPTIMIZATION COMPLETED ***
  PROGRAM ENDED AT                 2026-12-13 10:00:00.000
"""


def test_output_reader_on_both_layouts(tmp_path):
    (tmp_path / "a.out").write_text(OLD)
    d = cp2k.read_output(tmp_path / "a.out")
    assert d["data_directory"] == "/opt/cp2k/share/data"
    assert d["version"] == "CP2K version 9.1" and d["energy_eV"] == pytest.approx(-31.58 * cp2k.HARTREE_EV)
    assert np.allclose(d["forces_eV_A"][0], [0.001 * cp2k.HA_BOHR_EV_A, 0, -0.002 * cp2k.HA_BOHR_EV_A])
    assert d["pressure_GPa"] == pytest.approx(-1.0) and d["scf_not_converged"] == 1 and d["ended_normally"]
    (tmp_path / "b.out").write_text(NEW)
    d = cp2k.read_output(tmp_path / "b.out")
    assert d["version"] == "CP2K version 2024.1" and len(d["energies_eV"]) == 2
    assert d["energy_eV"] == pytest.approx(-31.61 * cp2k.HARTREE_EV) and d["optimisation_converged"]
    assert d["max_force_eV_A"] == pytest.approx(1e-4 * cp2k.HA_BOHR_EV_A) and d["pressure_GPa"] == pytest.approx(0.2)
    assert d["scf_not_converged"] == 0 and d["abort"] is None and d["data_directory"] is None


def test_bundle_is_a_project_job_and_import_writes_the_report(tmp_path):
    proj, _ = _project(tmp_path)
    b = dftb.export(proj, [("run", _si())], "cell", _profile(), RES, SETUP, title="si_cell")
    row = next(j for j in proj.jobs() if j["id"] == b["job"])
    assert row["status"] == "exported" and rb.is_bundle(row) and row["remote_dir"].endswith(b["job"])
    names = {f.name for f in b["folder"].iterdir()}
    assert {"job.slurm", "submit.sh", "README.txt", "run.inp", "structure_run.extxyz", "dft_plan.json"} <= names
    job = (b["folder"] / "job.slurm").read_text()
    assert "#SBATCH --account=hpc_alloc_A" in job and "#SBATCH --ntasks=16" in job and "module load cp2k/2024.1" in job
    assert 'srun "$CP2K" -i "$inp"' in job and ".molforge_exit" in job and "for inp in run.inp" in job
    assert "\r" not in job and "\r" not in (b["folder"] / "submit.sh").read_text()
    readme = (b["folder"] / "README.txt").read_text()
    assert "at most 8.0" in readme and "hpc_alloc_A" in readme and "submit-bundle" in readme
    # the job ran: its outputs and the restart file of the relaxed cell come back
    dest = proj.path("results", b["job"])
    shutil.copytree(b["folder"], dest)
    (dest / "run.out").write_text(NEW)
    relaxed = _si()
    relaxed.set_cell(relaxed.cell * 1.01, scale_atoms=True)
    _write_restart(dest / "run-1.restart", relaxed)
    (dest / ".molforge_exit").write_text("0\n")
    (dest / ".molforge_elapsed").write_text("900\n")
    got = rb.import_results(proj, b["job"])
    assert got["status"] == "completed"
    rep = json.loads((dest / "dft_report.json").read_text())
    lat = rep["runs"]["run"]["lattice"]
    assert lat["a"]["diff_pct"] == pytest.approx(1.0, abs=1e-6) and lat["volume"]["diff_pct"] == pytest.approx(3.0301)
    assert (dest / "final_run.extxyz").exists() and got["summary"]["su_actual"] == pytest.approx(4.0)


def _write_restart(path, atoms):
    """The parts of a CP2K restart file that ASE's reader takes: the cell and the coordinates."""
    c = np.asarray(atoms.cell, float)
    coords = "\n".join(f"         {s} {x:.10f} {y:.10f} {z:.10f}"
                       for s, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.positions))
    path.write_text(f""" &FORCE_EVAL
   &SUBSYS
     &CELL
       A     {c[0][0]:.10f} {c[0][1]:.10f} {c[0][2]:.10f}
       B     {c[1][0]:.10f} {c[1][1]:.10f} {c[1][2]:.10f}
       C     {c[2][0]:.10f} {c[2][1]:.10f} {c[2][2]:.10f}
       PERIODIC XYZ
     &END CELL
     &COORD
{coords}
     &END COORD
   &END SUBSYS
 &END FORCE_EVAL
""")


def test_binding_bundle_runs_three_and_reports_the_binding_energy(tmp_path):
    proj, _ = _project(tmp_path)
    slab = fcc111("Cu", (2, 2, 3), vacuum=8.0)
    mol = molecule("CO")
    mol.set_cell(slab.cell)
    mol.pbc = slab.pbc
    mol.translate(slab.positions[-1] + [0, 0, 2.0] - mol.positions[0])
    cpx = slab + mol
    with pytest.raises(ValueError, match="complex, slab and molecule"):
        dftb.export(proj, [("slab", slab), ("complex", cpx), ("molecule", mol)], "binding", _profile(), RES, SETUP)
    b = dftb.export(proj, [("complex", cpx), ("slab", slab), ("molecule", mol)], "binding", _profile(), RES, SETUP)
    assert "for inp in complex.inp slab.inp molecule.inp" in (b["folder"] / "job.slurm").read_text()
    assert "PROJECT slab" in (b["folder"] / "slab.inp").read_text()
    dest = proj.path("results", b["job"])
    shutil.copytree(b["folder"], dest)
    for name, e in (("complex", -100.05), ("slab", -90.0), ("molecule", -10.0)):
        (dest / f"{name}.out").write_text(NEW.replace("-31.610000000000000", f"{e / cp2k.HARTREE_EV:.15f}"))
    (dest / ".molforge_exit").write_text("0\n")
    rb.import_results(proj, b["job"])
    rep = json.loads((dest / "dft_report.json").read_text())
    assert rep["binding"]["energy_eV"] == pytest.approx(-0.05, abs=1e-9)


def test_a_missing_output_is_a_warning_not_a_crash(tmp_path):
    proj, _ = _project(tmp_path)
    b = dftb.export(proj, [("run", _si())], "energy", _profile(), RES, SETUP)
    dest = proj.path("results", b["job"])
    shutil.copytree(b["folder"], dest)
    (dest / ".molforge_exit").write_text("1\n")
    got = rb.import_results(proj, b["job"])
    assert got["status"] == "failed"
    rep = json.loads((dest / "dft_report.json").read_text())
    assert rep["runs"]["run"] == {"missing": "run.out"} and "ended before this run" in rep["warnings"][0]


def test_bundle_refuses_without_account_or_setup(tmp_path):
    from molforge.core.remote.scheduler import MissingAccount
    proj, _ = _project(tmp_path)
    with pytest.raises(MissingAccount):
        dftb.export(proj, [("run", _si())], "energy", _profile(), Resources(ntasks=16), SETUP)
    with pytest.raises(ValueError, match="available on the cluster"):
        dftb.export(proj, [("run", _si())], "energy", _profile(), RES, [])


def test_a_run_that_never_started_is_explained_from_the_scheduler_output(tmp_path):
    proj, _ = _project(tmp_path)
    b = dftb.export(proj, [("run", _si())], "energy", _profile(), RES, SETUP)
    dest = proj.path("results", b["job"])
    shutil.copytree(b["folder"], dest)
    (dest / "run.out").write_text("")
    (dest / "slurm-1.out").write_text("INFO:    Mounting image with FUSE.\nlibmpifort.so.12  MPI_INIT_THREAD  Unknown\n"
                                      "forrtl: severe (174): SIGSEGV, segmentation fault occurred\n")
    (dest / ".molforge_exit").write_text("174\n")
    rb.import_results(proj, b["job"])
    w = json.loads((dest / "dft_report.json").read_text())["warnings"]
    assert any("container" in x and "MPI_INIT" in x and "--launcher" in x for x in w)


def test_launcher_and_command_are_written_as_asked(tmp_path):
    proj, _ = _project(tmp_path)
    b = dftb.export(proj, [("run", _si())], "energy", _profile(), RES, SETUP, launcher="mpirun")
    assert 'mpirun -np 16 "$CP2K"' in (b["folder"] / "job.slurm").read_text()
    b = dftb.export(proj, [("run", _si())], "energy", _profile(), RES, SETUP, launcher="none", exe="cp2k")
    job = (b["folder"] / "job.slurm").read_text()
    assert "CP2K=cp2k\n" in job and '    "$CP2K" -i "$inp"' in job and "srun" not in job
    assert "Launch:   (the command itself) cp2k" in (b["folder"] / "README.txt").read_text()


DATA = """LAMMPS data (test)

3 atoms
2 atom types

0.0 10.0 xlo xhi
0.0 10.0 ylo yhi
0.0 10.0 zlo zhi

Masses

1 15.999
2 1.008

Atoms # full

1 1 1 -0.8 5.0 5.0 5.0 0 0 0
2 1 2 0.4 5.96 5.0 5.0 0 0 0
3 1 2 0.4 4.76 5.93 5.0 0 0 0
"""


def _dump(path, n_frames):
    out = []
    for k in range(n_frames):
        out += [f"ITEM: TIMESTEP\n{1000 * k}\nITEM: NUMBER OF ATOMS\n3\nITEM: BOX BOUNDS pp pp pp\n",
                "0 10\n0 10\n0 10\nITEM: ATOMS id type x y z\n",
                # file order differs from id order: the frames must be matched by id
                f"3 2 4.76 5.93 {5.0 + 0.01 * k}\n1 1 5.0 5.0 5.0\n2 2 5.96 5.0 5.0\n"]
    path.write_text("".join(out))


def test_frames_from_a_dump_get_elements_by_id_and_come_back_as_training_data(tmp_path):
    from molforge.core.dft import common as dc
    (tmp_path / "data.w").write_text(DATA)
    _dump(tmp_path / "d.lammpstrj", 6)
    fr = dc.frames_from_dump(tmp_path / "d.lammpstrj", tmp_path / "data.w", every=2, max_frames=2)
    assert len(fr) == 2 and fr[0].get_chemical_symbols() == ["O", "H", "H"]
    assert fr[1].info["timestep"] == 2000 and fr[1].positions[2][2] == pytest.approx(5.02)
    proj, _ = _project(tmp_path)
    parts = [(f"frame_{k + 1:04d}", a) for k, a in enumerate(fr)]
    with pytest.raises(ValueError, match="frame_NNNN"):
        dftb.export(proj, [("run", fr[0])], "frames", _profile(), RES, SETUP)
    b = dftb.export(proj, parts, "frames", _profile(), RES, SETUP)
    assert "for inp in frame_0001.inp frame_0002.inp" in (b["folder"] / "job.slurm").read_text()
    dest = proj.path("results", b["job"])
    shutil.copytree(b["folder"], dest)
    (dest / "frame_0001.out").write_text(NEW.replace("FORCES|      2", "FORCES|      2").replace(
        " FORCES| Sum", " FORCES|      3  0.0  0.0  1.0E-04  1.0E-04\n FORCES| Sum"))
    (dest / ".molforge_exit").write_text("143\n")                     # the second frame never ran
    rb.import_results(proj, b["job"])
    rep = json.loads((dest / "dft_report.json").read_text())
    assert rep["frames"]["written"] == 1 and rep["frames"]["of"] == 2
    from ase.io import read
    back = read(str(dest / "dft_frames.extxyz"), index=":")
    assert len(back) == 1 and back[0].info["REF_energy"] == pytest.approx(-31.61 * cp2k.HARTREE_EV)
    assert back[0].arrays["REF_forces"].shape == (3, 3)


def test_a_cif_with_partly_occupied_sites_is_read_with_the_arrangement_asked(tmp_path):
    import typer

    from molforge.cli import _dft_atoms
    from tests.test_chain_crystal import pe_rows, write_cif
    rows = pe_rows()
    h = [r for r in rows if r[0] == "H00a"][0]
    f = write_cif(tmp_path / "dis.cif", rows + [("H00aB", "H", h[2] + 0.01, h[3] + 0.01, h[4])],
                  {"H00a": 0.6, "H00aB": 0.4}, {"H00a": "A", "H00aB": "B"})
    at = _dft_atoms(f, 8.0, "A")
    assert len(at) == 24 and at.pbc.all() and at.cell.any()
    with pytest.raises(typer.Exit):                   # no arrangement chosen: refused with the reason, not a traceback
        _dft_atoms(f, 8.0)


def test_relax_first_runs_the_positions_then_the_cell_from_them(tmp_path):
    proj, _ = _project(tmp_path)
    b = dftb.export(proj, [("run", _si())], "cell", _profile(), RES, SETUP, relax_first=True)
    job = (b["folder"] / "job.slurm").read_text()
    assert "for inp in relax.inp run.inp" in job
    pre, cell = (b["folder"] / "relax.inp").read_text(), (b["folder"] / "run.inp").read_text()
    assert "RUN_TYPE GEO_OPT" in pre and "EXT_RESTART" not in pre
    assert "RUN_TYPE CELL_OPT" in cell and "RESTART_FILE_NAME relax-1.restart" in cell and "RESTART_POS .TRUE." in cell
    assert "RESTART_DEFAULT .FALSE." in cell                       # the cell and everything else as written
    assert [r["task"] for r in b["runs"]] == ["relax", "cell"]
    with pytest.raises(ValueError, match="only before a cell relaxation"):
        dftb.export(proj, [("run", _si())], "energy", _profile(), RES, SETUP, relax_first=True)


# CP2K 2022.1's RESP output (qs_resp.F, atomic_charges.F formats), for a water molecule in a box
RESP_OUT = """ CP2K| version string:                                          CP2K version 2022.1
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:              -17.168472345678901

 STARTING RESP FIT

  Number of explicit constraints:                                             0
  Number of explicit restraints:                                              0
  Constrain total charge                                                      T
  Restrain heavy atoms                                                        F
  Number of fitting points found:                                       184512

 RESP charges:
  Type |   Atom   |    Charge

  RESP       1  O     -0.661204
  RESP       2  H      0.330602
  RESP       3  H      0.330602
  Total             0.000000

  Root-mean-square (RMS) error of RESP fit:                         1.23456E-03
  Relative root-mean-square (RRMS) error of RESP fit:               5.43210E-02

  PROGRAM ENDED AT                 2026-12-14 08:00:00.000
"""


def test_charges_input_fits_repeat_charges_with_xyz_periodicity():
    w = molecule("H2O")
    w.center(vacuum=8.0)
    w.pbc = False                                                   # a molecule in its box: CP2K still needs XYZ
    k = cp2k.write_input(w, "charges")
    assert "RUN_TYPE ENERGY" in k and "RUN_TYPE ENERGY_FORCE" not in k and "PERIODIC XYZ" in k
    assert "USE_REPEAT_METHOD" in k and "AUTO_VDW_RADII_TABLE UFF" in k and "AUTO_RMAX_SCALE 100" in k
    assert "STRIDE 2 2 2" in k and "&PROGRAM_RUN_INFO ON" in k and k.index("&PROPERTIES") < k.index("&END FORCE_EVAL")
    assert "STRESS_TENSOR" not in k
    slab = fcc111("Al", (2, 2, 3), vacuum=8.0)
    top = [i + 1 for i in range(len(slab)) if slab.positions[i, 2] > slab.positions[:, 2].max() - 0.1]
    s = cp2k.write_input(slab, "charges", cp2k.Settings(resp={"sampling": "slab", "slab_atoms": top,
                                                              "equal": [top], "repeat": False, "stride": 1}))
    assert "&SLAB_SAMPLING" in s and f"ATOM_LIST {' '.join(map(str, top))}" in s and "RANGE 3 5" in s
    assert "EQUAL_CHARGES" in s and "USE_REPEAT_METHOD" not in s and "STRIDE 1 1 1" in s
    with pytest.raises(ValueError, match="slab sampling needs"):
        cp2k.write_input(slab, "charges", cp2k.Settings(resp={"sampling": "slab"}))
    with pytest.raises(ValueError, match="equal-charge group"):
        cp2k.write_input(w, "charges", cp2k.Settings(resp={"equal": [[1, 9]]}))


def test_charges_are_read_with_the_fit_errors_and_reported_by_element(tmp_path):
    d = cp2k._resp(RESP_OUT)
    assert d["symbols"] == ["O", "H", "H"] and d["charges"] == pytest.approx([-0.661204, 0.330602, 0.330602])
    assert d["rrms"] == pytest.approx(0.0543210) and d["points"] == 184512 and abs(d["total"]) < 1e-9
    proj, _ = _project(tmp_path)
    w = molecule("H2O")
    w.center(vacuum=8.0)
    b = dftb.export(proj, [("run", w)], "charges", _profile(), RES, SETUP, title="water_repeat")
    dest = proj.path("results", b["job"])
    shutil.copytree(b["folder"], dest)
    (dest / "run.out").write_text(RESP_OUT)
    (dest / ".molforge_exit").write_text("0\n")
    rb.import_results(proj, b["job"])
    rep = json.loads((dest / "dft_report.json").read_text())
    c = rep["charges"]
    assert c["by_element"]["H"]["mean"] == pytest.approx(0.330602) and c["by_element"]["O"]["n"] == 1
    assert c["settings"] == {} and not rep["warnings"]
    lines = dftb.summary_lines(rep)
    assert any("RRMS 0.0543" in ln for ln in lines) and any("H +0.331" in ln for ln in lines)


def test_a_sum_constraint_writes_coefficients_and_turns_equal_groups_into_pair_rows():
    """CP2K 2022.1 keeps one EQUAL_CHARGES flag for every CONSTRAINT section, so beside a sum constraint an equal group
    is written as q_first - q_k = 0 rows; without one, as EQUAL_CHARGES (ADR-0046, oxidised graphite)."""
    from molforge.core.dft import cp2k
    plain = "\n".join(cp2k.resp_block({"equal": [[1, 2, 3]]}, 6))
    assert plain.count("EQUAL_CHARGES") == 1 and "ATOM_COEF" not in plain
    both = "\n".join(cp2k.resp_block({"equal": [[1, 2, 3]], "sums": [{"atoms": [4, 5, 6], "target": 0.0}]}, 6))
    assert "EQUAL_CHARGES" not in both and both.count("ATOM_COEF 1.0 -1.0") == 2
    assert "ATOM_LIST 1 2\n" in both and "ATOM_LIST 1 3\n" in both
    assert "ATOM_LIST 4 5 6\n        ATOM_COEF 1.0 1.0 1.0\n        TARGET 0" in both
    with pytest.raises(ValueError, match="distinct atoms"):
        cp2k.resp_block({"sums": [{"atoms": [4, 4], "target": 0.0}]}, 6)
