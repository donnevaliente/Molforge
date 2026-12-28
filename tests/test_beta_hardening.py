"""Faults found by the pre-beta sweeps (2026-12-26): damaged project files, programs that could not be cancelled,
console windows over the installed app, files Open Babel read for ever, command-line errors shown as tracebacks."""
import json
import os
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import numpy as np
import pytest

from molforge.core import session, tools
from molforge.core.project import Project


# ---- project files ------------------------------------------------------------------------------------------------
def _saved(tmp_path, ethanol):
    p = Project.create(tmp_path / "p", git=False)
    session.save(p, ethanol)
    return p


def test_a_structure_cut_short_is_named_and_the_rest_still_opens(tmp_path, ethanol):
    p = _saved(tmp_path, ethanol)
    f = next((p.root / "structures").glob("*.cjson"))
    whole = f.read_bytes()
    f.write_bytes(whole[:200])
    with pytest.raises(session.DamagedProjectFile, match="structures/ethanol.cjson"):
        session.load(p)
    st = session.load(p, damaged_ok=True)
    assert st.molecule is None and len(st.damaged) == 1 and "ethanol.cjson" in st.damaged[0]
    assert f.read_bytes() == whole[:200]                 # left as it is


@pytest.mark.parametrize("content", [b"", b"{\"molec", b"[1, 2]", b"\xff\xfe\x00bad"])
def test_a_damaged_session_file_does_not_stop_a_project_opening(tmp_path, ethanol, content):
    p = _saved(tmp_path, ethanol)
    p.path(".molforge", "session.json").write_bytes(content)
    assert session.load(p).molecule.n_atoms == 9


def test_an_interrupted_save_keeps_the_old_file(tmp_path, monkeypatch):
    from molforge.core.io import atomic
    f = tmp_path / "a.json"
    atomic.write_text(f, "old")

    def full(_):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(atomic.os, "fsync", full)
    with pytest.raises(OSError):
        atomic.write_text(f, "new")
    assert f.read_text() == "old" and [q.name for q in tmp_path.iterdir()] == ["a.json"]


def test_a_project_folder_can_be_moved_once_its_jobs_were_read(tmp_path):
    import gc
    gc.disable()                                       # nothing may depend on when the collector runs
    try:
        p = Project.create(tmp_path / "p", git=False)
        p.jobs()
        p.recover_interrupted()
        (tmp_path / "p").rename(tmp_path / "q")
    finally:
        gc.enable()


# ---- programs ------------------------------------------------------------------------------------------------------
def _alive(pid):
    if os.name == "nt":
        out = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True).stdout
        return str(pid) in out
    return os.path.exists(f"/proc/{pid}") if os.path.isdir("/proc") else subprocess.run(
        ["ps", "-p", str(pid)], capture_output=True).returncode == 0


_PARENT = textwrap.dedent("""
    import subprocess, sys, time
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    open(sys.argv[1], "w").write(str(p.pid))
    time.sleep(60)
""")


@pytest.mark.parametrize("how", ["cancel", "timeout"])
def test_stopping_a_program_stops_what_it_started(tmp_path, monkeypatch, how):
    """ORCA's MPI ranks: a killed parent left them running and holding the pipe, so run() did not come back."""
    monkeypatch.setattr(tools, "POLL_S", 0.3)
    note = tmp_path / "pid"
    t0 = time.monotonic()
    cmd = [sys.executable, "-c", _PARENT, note]
    if how == "cancel":
        with tools.cancellable(note.exists), pytest.raises(tools.RunCancelled):
            tools.run(cmd)
    else:
        with pytest.raises(subprocess.TimeoutExpired):
            tools.run(cmd, timeout=4)
    assert time.monotonic() - t0 < 30
    pid = int(note.read_text() or 0) if how == "timeout" else 0
    time.sleep(0.5)
    assert not pid or not _alive(pid)


def test_cancel_reaches_a_lammps_run_that_prints_nothing(tmp_path, monkeypatch):
    from molforge.core.engine import lammps as eng
    script = tmp_path / "silent.py"
    script.write_text("import time\ntime.sleep(60)\n")
    monkeypatch.setattr(tools, "lammps", lambda: tools.Tool("lammps", script))
    real = subprocess.Popen
    monkeypatch.setattr(eng.subprocess, "Popen", lambda cmd, *a, **k: real([sys.executable, str(script)], *a, **k))
    t0 = time.monotonic()
    r = eng.run(tmp_path, accel="cpu", cancel=lambda: time.monotonic() - t0 > 1)
    assert r.cancelled and time.monotonic() - t0 < 20


@pytest.mark.skipif(os.name != "nt", reason="Windows consoles")
def test_a_process_without_a_console_starts_programs_without_one(tmp_path):
    out = tmp_path / "flags.json"
    code = textwrap.dedent(f"""
        import json, subprocess
        from molforge.core import tools
        seen = []
        real = subprocess.Popen.__init__
        def spy(self, *a, **k):
            seen.append(k.get("creationflags", 0))
            real(self, *a, **k)
        subprocess.Popen.__init__ = spy
        applies = tools.hide_child_consoles() and tools.hide_child_consoles()
        subprocess.run(["cmd", "/c", "echo hi"], capture_output=True)
        subprocess.run(["cmd", "/c", "echo hi"], capture_output=True, creationflags=subprocess.DETACHED_PROCESS)
        open({str(out)!r}, "w").write(json.dumps([applies, seen]))
    """)
    # the base interpreter: a venv's python.exe is a launcher, which would give the real one a console
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}
    subprocess.run([sys._base_executable, "-c", code], creationflags=subprocess.DETACHED_PROCESS, timeout=120,
                   check=True, env=env)
    applies, seen = json.loads(out.read_text())
    assert applies and seen == [subprocess.CREATE_NO_WINDOW, subprocess.DETACHED_PROCESS]


def test_a_text_file_is_refused_not_read_for_ever(tmp_path):
    from molforge.core.io.importers import StructureImportError, read_structure
    f = tmp_path / "notes.txt"
    f.write_text("this is not a structure\nat all\n")
    t0 = time.monotonic()
    with pytest.raises(StructureImportError):
        read_structure(f)
    assert time.monotonic() - t0 < 60


# ---- the command line ---------------------------------------------------------------------------------------------
def _main(monkeypatch, capsys, *args):
    from molforge import cli
    monkeypatch.setattr(sys, "argv", ["molforge", *map(str, args)])
    with pytest.raises(SystemExit) as e:
        cli.main()
    return e.value.code, capsys.readouterr().err


def test_a_folder_given_as_a_file_is_said_in_words(tmp_path, monkeypatch, capsys):
    code, err = _main(monkeypatch, capsys, "xrd", tmp_path)
    assert code == 3 and "is a folder; this command needs a file" in err and "Traceback" not in err


def test_a_file_given_as_a_project_is_said_in_words(tmp_path, monkeypatch, capsys):
    f = tmp_path / "a.txt"
    f.write_text("x")
    code, err = _main(monkeypatch, capsys, "new", f)
    assert code == 3 and "is a file; this command needs a folder" in err


def test_an_unknown_cluster_is_refused_before_any_work(tmp_path, monkeypatch, capsys):
    code, err = _main(monkeypatch, capsys, "barriers-export", tmp_path / "new", "--cluster", "nope", "--account", "a")
    assert code == 2 and "no cluster profile" in err
    assert not (tmp_path / "new").exists()               # nothing was created for a command that cannot finish


# ---- structures without an answer -----------------------------------------------------------------------------------
def test_a_region_with_no_bond_orders_is_refused_in_time():
    """CaSO4: sulfate oxygens bonded to calcium close no valence, and RDKit's search had no end."""
    import numpy as np

    from molforge.core.model import System
    from molforge.core.qm.region import RegionError, cut_region
    # a 2 x 2 x 2 rock-salt-like Ca/S net bridged by oxygens: 8 metals, 12 bridging O
    g = np.array([[i, j, k] for i in range(2) for j in range(2) for k in range(2)], float)
    z = [20 if int(p.sum()) % 2 else 16 for p in g]
    pos, bonds = [p * 3.2 for p in g], []
    for a in range(8):
        for b in range(a + 1, 8):
            if np.abs(g[a] - g[b]).sum() == 1:
                z.append(8)
                bonds += [(a, len(z) - 1), (b, len(z) - 1)]
                pos.append((pos[a] + pos[b]) / 2)
    s = System("net")
    s.add_atoms(np.array(z), np.array(pos))
    s.add_bonds(bonds)
    t0 = time.monotonic()
    try:
        cut_region(s, [0], radius=6.0)
    except RegionError:
        pass
    assert time.monotonic() - t0 < 60


def test_a_whole_number_power_in_a_script_does_not_run_away():
    from molforge.core.protocol.signature import _Vars
    v = _Vars()
    assert v.evaluate("9^9^9") is None
    assert v.evaluate("1e-5*2") == 2e-5 and v.evaluate("round(7/2)+2^3") == 12


def test_region_sampling_stops_early_when_nothing_can_be_cut(monkeypatch):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.qm import labelling
    tries = []

    def refuse(*a, **k):
        tries.append(1)
        raise labelling.RegionError("no charge closes it")
    monkeypatch.setattr(labelling, "cut_region", refuse)
    with pytest.raises(labelling.QMJobError, match="no charge closes it"):
        labelling.sample_regions([from_smiles("CCO", "e")], 50)
    assert len(tries) == labelling.GIVE_UP


def test_the_branch_is_read_without_starting_git(tmp_path):
    from molforge.core.project import Project
    p = Project.create(tmp_path / "p")
    (p.root / ".git").mkdir(exist_ok=True)
    (p.root / ".git" / "HEAD").write_text("ref: refs/heads/feature/x\n")
    assert p.branch() == "feature/x"


def test_a_smiles_too_large_says_so(monkeypatch):
    from molforge.core.build import rdkit_bridge as rb

    def full(*a, **k):
        raise MemoryError
    monkeypatch.setattr(rb.AllChem, "EmbedMolecule", full)
    with pytest.raises(ValueError, match="too many to build"):
        rb.from_smiles("CCO")
    assert rb.n_atoms_of("CCO") == 9 and rb.n_atoms_of("C(") == 0


def test_jobs_can_be_read_while_another_process_writes(tmp_path):
    import sqlite3
    import time

    from molforge.core.project import Project
    p = Project.create(tmp_path / "p")
    p.jobs()
    con = sqlite3.connect(p.path(".molforge", "jobs.sqlite"))
    con.execute("BEGIN IMMEDIATE")
    t = time.monotonic()
    assert p.jobs() == []
    assert time.monotonic() - t < 2
    con.close()


def test_an_old_job_database_is_still_brought_up_to_date(tmp_path):
    import sqlite3

    from molforge.core.project import SCHEMA_V, Project
    p = Project.create(tmp_path / "p")
    p.jobs()
    con = sqlite3.connect(p.path(".molforge", "jobs.sqlite"))
    con.execute("ALTER TABLE jobs DROP COLUMN replica")
    con.execute("UPDATE schema_version SET v = 2")
    con.commit()
    con.close()
    p.jobs()
    con = sqlite3.connect(p.path(".molforge", "jobs.sqlite"))
    assert "replica" in {r[1] for r in con.execute("PRAGMA table_info(jobs)")}
    assert con.execute("SELECT v FROM schema_version").fetchone() == (SCHEMA_V,)
    con.close()


@pytest.mark.parametrize("name", ["PEO/water", "50:50 mix", "A*B?", "../../evil", "con", "a b #1", "é", "水", " ", "",
                                  "$(run)", "name.", "-in", "x" * 300, "two\nlines", 'q"uote', "_x_ y_", "nul.x"])
def test_a_structure_name_works_in_files_and_scripts(name, tmp_path):
    import re

    from molforge.core.model.system import System, file_safe
    n = System(name).name
    assert re.fullmatch(r"[A-Za-z0-9_+(),=-][A-Za-z0-9._+(),=-]{0,80}", n) and file_safe(n) == n
    f = tmp_path / f"{n}.params"
    f.write_text("x")
    assert f.parent == tmp_path and f.read_text() == "x"


def test_ordinary_names_are_kept():
    from molforge.core.model.system import System
    for n in ("ethanol", "C2H6O", "poly_3mer", "ethanol_x150", "TIP3P-water", "DGEBA+IPDA", "a.b", "_probe"):
        assert System(n).name == n


def test_a_box_imports_in_a_time_that_grows_with_its_size(tmp_path):
    """900 atoms took 2.6 s and 9000 many minutes; the CIF of an MD box gives what ASE's own reading gives."""
    import time

    import ase.io
    import numpy as np
    from ase import Atoms

    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.io import importers as im
    s = from_smiles("CCO", "e")
    n = 7
    grid = np.array([[i, j, k] for i in range(n) for j in range(n) for k in range(n)], float) * 7.0
    pos = (grid[:, None] + s.positions[None] - s.positions.mean(0) + 3.5).reshape(-1, 3)
    a = Atoms(s.symbols() * n ** 3, positions=pos, cell=[7.0 * n] * 3, pbc=True)
    t = time.monotonic()
    for f in ("box.xyz", "box.cif"):
        ase.io.write(tmp_path / f, a)
        r = im.read_structure(tmp_path / f)
        assert r.combined.n_atoms == 9 * n ** 3 and len(r.molecules) == n ** 3
        assert {row["smiles"] for row in r.rows} == {"CCO"}
    assert time.monotonic() - t < 60


def test_a_cif_with_a_site_listed_twice_is_still_sorted_out(tmp_path):
    from molforge.core.io import importers as im
    f = tmp_path / "twice.cif"
    f.write_text("data_x\n_cell_length_a 10\n_cell_length_b 10\n_cell_length_c 10\n_cell_angle_alpha 90\n"
                 "_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 1'\nloop_\n"
                 "_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n"
                 "_atom_site_fract_z\nO1 O 0 0 0\nO2 O 1.0 0 0\nH1 H 0.096 0 0\nH2 H -0.024 0.093 0\n")
    assert im._p1_cif(f) is None
    assert im.read_structure(f).combined.n_atoms == 3


def test_a_damaged_ledger_is_named_and_kept(tmp_path, monkeypatch):
    from molforge.core.remote import allocations
    p = tmp_path / "allocations.json"
    p.write_text('{"allocations": {')
    monkeypatch.setattr(allocations, "_path", lambda: p)
    with pytest.raises(ValueError, match="ledger"):
        allocations.record("j", "a", 1.0)
    assert p.read_text() == '{"allocations": {'


def test_the_installed_command_goes_through_main():
    """It named the bare Typer app: no readable errors, no log, a throttled process outside the packaged build."""
    import tomllib
    p = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text(encoding="utf-8"))
    assert p["project"]["scripts"]["molforge"] == "molforge.cli:main"


@pytest.mark.parametrize("args", [
    ["slice", "{d}", "--density", "nan"], ["slice", "{d}", "--count", "0"], ["slice", "{d}", "--temperature", "-1"],
    ["carbon", "graphite", "--layers", "0"], ["cg-dpd", "{d}", "--chi", "inf", "--v-ref", "100"],
    ["cg-dpd", "{d}", "--chi", "1", "--v-ref", "0"], ["cg-dpd", "{d}", "--chi", "1", "--v-ref", "100", "--seed", "-1"],
    ["finetune", "build", "{d}", "{d}", "--valid", "2"]])
def test_an_impossible_number_is_refused_before_any_work(args, tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    d = tmp_path / "p"
    r = CliRunner().invoke(app, [a.replace("{d}", str(d)) for a in args])
    assert r.exit_code == 2 and "must be" in r.output.replace("\n", " ") or "not a number" in r.output
    assert not d.exists()


def test_every_options_own_default_passes_the_number_check():
    import typer

    from molforge.cli import app
    from molforge.cli_checks import CheckedCommand, problem

    def walk(c):
        for x in getattr(c, "commands", {}).values():
            yield from walk(x)
        if not hasattr(c, "commands"):
            yield c
    n = 0
    for c in walk(typer.main.get_command(app)):
        assert isinstance(c, CheckedCommand), c.name
        for p in c.params:
            n += 1
            assert problem(p.name, p.default, p.default) is None
    assert n > 500
    assert problem("density", 0.7) is None and problem("pressure", -100.0) is None and problem("frame", -1) is None


def test_sizes_no_desktop_can_build_are_refused_at_once(tmp_path):
    from molforge.core.build import packmol, polymer
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.cg import dpd
    with pytest.raises(packmol.PackError, match="too many to pack"):
        packmol._check_inputs([packmol.PackSpec(from_smiles("O", "water"), 10_000_000)], 1.0, None)
    with pytest.raises(polymer.PolymerError, match="use fewer units"):
        polymer._graph(polymer.PolymerSpec("[*:1]OCC[*:2]", 1_000_000), 1_000_000)
    blend = dpd.Blend([dpd.Component("A", 10, 0.5), dpd.Component("B", 10, 0.5)], box=(1e6, 1e6, 1e6))
    with pytest.raises(dpd.DPDError, match="smaller --box"):
        dpd.build(tmp_path / "d", blend)


def test_random_seeds_lammps_would_stop_at_are_refused():
    """LAMMPS: 'Illegal velocity create seed argument: 0', and fix langevin's at most 900,000,000."""
    from molforge.cli_checks import problem
    assert problem("seed", 0, 1) and problem("seed", 900_000_001, 1)
    assert not problem("seed", 61453, 1) and not problem("seed", 0, 0)
    from molforge.gui.views.property_panel import PropertySession
    s = PropertySession.__new__(PropertySession)
    s.values = {"seed": 0}
    assert "seed" in s.problem()


def test_a_region_is_not_tried_with_an_odd_number_of_electrons(monkeypatch):
    from rdkit.Chem import rdDetermineBonds

    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.qm.region import cut_region
    tried, real = [], rdDetermineBonds.DetermineBondOrders
    monkeypatch.setattr(rdDetermineBonds, "DetermineBondOrders",
                        lambda m, charge=0, **k: (tried.append(charge), real(m, charge=charge, **k))[1])
    r = cut_region(from_smiles("CCO", "e"), [0], radius=6.0)
    assert r.charge == 0 and tried == [0, -2, 2]


def test_regions_cut_in_the_worker_are_the_ones_cut_here(tmp_path):
    import gzip
    from pathlib import Path

    from molforge.core.io.lammps_data import read_data
    from molforge.core.model import System
    from molforge.core.qm import labelling, sample_worker
    q = tmp_path / "out.data"
    q.write_bytes(gzip.open(Path(__file__).parent / "fixtures" / "eventlog_cure" / "out.data.gz").read())
    net = read_data(q)
    here, there = labelling.sample_regions([net], 4, radius=3.0), sample_worker.sample(net, 4, 3.0)
    assert len(here) == len(there) == 4
    for a, b in zip(here, there, strict=True):
        assert a.symbols() == b.symbols() and a.name == b.name
        np.testing.assert_allclose(a.positions, b.positions, atol=1e-6)
        np.testing.assert_array_equal(a.topology["bonds"]["order"], b.topology["bonds"]["order"])
        assert json.loads(json.dumps(a.meta["region"], default=int)) == json.loads(json.dumps(b.meta["region"], default=int))
    with pytest.raises(labelling.QMJobError, match="no atom of elements"):
        s = System("ar")
        s.add_atoms(np.array([18]), np.zeros((1, 3)))
        sample_worker.sample(s, 1, 3.0)


def test_building_a_chain_in_the_background_lets_the_window_run():
    """RDKit's ``ForceField.Minimize`` holds Python's lock: no other thread runs until it ends."""
    import threading

    from rdkit import Chem
    from rdkit.Chem import AllChem, rdForceFieldHelpers

    from molforge.core.build.rdkit_bridge import minimise
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(c1ccccc1)" * 14 + "C"))
    AllChem.EmbedMolecule(mol, randomSeed=1, useRandomCoords=True)
    other = Chem.Mol(mol)

    def field(m):
        f = rdForceFieldHelpers.MMFFGetMoleculeForceField(m, rdForceFieldHelpers.MMFFGetMoleculeProperties(m))
        f.MMFFAddTorsionConstraint(0, 1, 8, 9, False, 60.0, 60.0, 1e4)
        return f
    f, beats, stop = field(mol), [time.perf_counter()], threading.Event()

    def beat():
        while not stop.is_set():
            time.sleep(0.005)
            beats.append(time.perf_counter())
    th = threading.Thread(target=beat)
    th.start()
    t0 = time.perf_counter()
    minimise(f, 300)
    took = time.perf_counter() - t0
    stop.set()
    th.join()
    assert max(np.diff(beats)) < max(0.3 * took, 0.1), took
    field(other).Minimize(maxIts=300)
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), other.GetConformer().GetPositions())


def test_the_builders_use_no_minimiser_that_stops_the_window():
    src = Path(__file__).resolve().parents[1] / "src" / "molforge" / "core" / "build"
    for name in ("chainwalk.py", "copolymer.py", "polymer.py", "network.py"):
        if (src / name).exists():
            assert ".Minimize(" not in (src / name).read_text(encoding="utf-8"), name


@pytest.mark.skipif(os.name != "nt", reason="job objects are a Windows feature")
@pytest.mark.parametrize("call", ["tools.run([sys.executable, '-c', w], timeout=300)",
                                  "tools.run_helper([sys.executable, '-c', w], input='', text=True, timeout=300)"])
def test_a_helper_ends_with_a_window_that_crashes(call):
    import psutil
    code = ("import sys\nfrom molforge.core import tools\nw = 'import time; time.sleep(120)'\n"
            f"print('go', flush=True)\n{call}")
    p = subprocess.Popen([sys.executable, "-c", code], stdout=subprocess.PIPE, text=True)
    p.stdout.readline()
    below, t0 = [], time.monotonic()
    while not any("sleep(120)" in " ".join(q.cmdline()) and "molforge" not in " ".join(q.cmdline()) for q in below):
        assert time.monotonic() - t0 < 30
        time.sleep(0.3)
        below = psutil.Process(p.pid).children(recursive=True)
    time.sleep(1.0)
    helper = [q for q in psutil.Process(p.pid).children(recursive=True) if "molforge" not in " ".join(q.cmdline())
              and "sleep(120)" in " ".join(q.cmdline())]
    for q in [q for q in below if "molforge" in " ".join(q.cmdline())] + [psutil.Process(p.pid)]:
        q.kill()                                    # not the helper: only the process that waits for it
    p.stdout.close()
    p.wait()
    _, left = psutil.wait_procs(helper, timeout=10)
    for q in left:
        q.kill()
    assert helper and not left


def test_small_molecules_run_orca_on_fewer_cores(monkeypatch):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import qmcost
    monkeypatch.setattr(qmcost, "_QM_CORES", 8)
    n = {smi: qmcost.nprocs_for(from_smiles(smi, "m").elements) for smi in ("O", "CCO", "CCOC(C)=O", "CCCCOC(C)=O")}
    assert n == {"O": 1, "CCO": 1, "CCOC(C)=O": 4, "CCCCOC(C)=O": 8}
    assert qmcost.nprocs_for([35, 6]) == 8                      # bromine: no 6-31G* count here
    monkeypatch.setattr(qmcost, "_QM_CORES", 2)                 # the user's number is the most it takes
    assert qmcost.nprocs_for(from_smiles("CCOC(C)=O", "m").elements) == 2
    # a small molecule's timing on 1 core does not make a large one look costlier or cheaper
    mol = [6] * 10 + [1] * 22
    a = qmcost.estimate(mol, 0, 2, 8, history=[(54, 8, 2.5)]).seconds
    assert qmcost.estimate(mol, 0, 2, 8, history=[(54, 1, 2.5)]).seconds == pytest.approx(a)


def test_an_orca_result_is_reused_whatever_the_cores(tmp_path):
    from molforge.core.ff import resp
    a, b = (resp._orca_input("HF 6-31G* TightSCF", ["He"], np.zeros((1, 3)), 0, 1, n) for n in (8, 1))
    (tmp_path / "sp.inp").write_text(a, encoding="utf-8")
    (tmp_path / "sp.gbw").write_text("x")
    (tmp_path / "sp.out").write_text("ORCA TERMINATED NORMALLY")
    assert a != b and resp._finished(tmp_path, "sp", b)
    assert resp._finished(tmp_path, "sp", b.replace("0.0000000000", "0.1000000000", 1)) is None
