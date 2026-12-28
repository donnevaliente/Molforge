"""Local ASE runs of ML potentials (ADR-0022 step 5; user 2026-11-24: single point, relax, short MD): MolForge writes
the structure and a job file, and ``ase_worker.py`` runs in the MACE environment (MACE, EAM) or the fairchem
environment (fairchem checkpoints, UMA; ADR-0050) as a separate process.

Every run folder keeps its record (``run.json``): the potential (name, sha256, licence and its acceptance), the
device, the dtype, the task and its parameters, and the result.
"""
from __future__ import annotations

import json
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .. import tools
from ..model.system import System
from .kinds import PotentialError

WORKER = Path(__file__).with_name("ase_worker.py")
TASKS = ("single", "relax", "md")


ENVIRONMENTS = {"fairchem": tools.fairchem}        # ASE route -> environment; every other route: the MACE one


def _call(job: dict, workdir: Path, timeout: float, route: str = "mace") -> dict:
    exe = ENVIRONMENTS.get(route, tools.mace)().require()
    # the worker runs with cwd=workdir: a relative workdir (a project opened as "workspace/x") would be read against
    # itself and its job file not found (2026-11-26)
    workdir = Path(workdir).resolve()
    job = {**job, "workdir": str(workdir), "result": str(workdir / "result.json")}
    (workdir / "job.json").write_text(json.dumps(job, indent=1), encoding="utf-8")
    r = tools.run([exe, "-I", str(WORKER), str(workdir / "job.json")], cwd=workdir, timeout=timeout)
    (workdir / "worker.log").write_text(r.stdout + "\n" + r.stderr, encoding="utf-8")
    if r.returncode != 0 or not (workdir / "result.json").exists():
        tail = (r.stderr or r.stdout)[-1500:]
        raise PotentialError(f"the ASE worker failed (exit {r.returncode}): {tail}")
    return json.loads((workdir / "result.json").read_text(encoding="utf-8"))


def inspect_mace(model: Path) -> dict:
    wd = Path(tempfile.mkdtemp(prefix="molforge_inspect_"))
    return _call({"action": "inspect", "model": str(Path(model).resolve())}, wd, 300)


def inspect_fairchem(model: Path) -> dict:
    wd = Path(tempfile.mkdtemp(prefix="molforge_inspect_"))
    return _call({"action": "inspect", "kind": "fairchem", "model": str(Path(model).resolve())}, wd, 900, "fairchem")


def fairchem_options(potential, model: dict | None, task: str, params: dict) -> dict:
    """The fairchem task, total charge and spin multiplicity of a run, checked. The task defaults to the
    checkpoint's only one, else ``omol`` when it has it; charge and spin (``omol`` only) to 0 and 1. A pressure or
    cell run on a task whose stress was not trained is refused (ADR-0050 ⚑ b, 2026-12-19: NVT at a given density)."""
    from .kinds import Fairchem
    model = dict(model or {})
    tasks = Fairchem.tasks_of(potential)
    t = model.get("task") or (tasks[0] if len(tasks) == 1 else "omol" if "omol" in tasks else None)
    if t not in tasks:
        raise PotentialError(f"{potential.name}: choose its task ({', '.join(tasks)})" if t is None else
                             f"{potential.name} has no task {t!r} ({', '.join(tasks)})")
    charge, spin = model.get("charge", 0), model.get("spin", 1)
    if isinstance(charge, bool) or int(charge) != charge or isinstance(spin, bool) or int(spin) != spin:
        raise PotentialError(f"the total charge and spin multiplicity are integers (got {charge!r}, {spin!r})")
    if int(spin) < 1:
        raise PotentialError(f"spin is the spin multiplicity 2S + 1, at least 1 (got {spin})")
    pressure = (task == "md" and params.get("ensemble") == "npt") or (task == "relax" and params.get("cell"))
    if pressure and "stress" not in Fairchem.trained(potential, t):
        raise PotentialError(f"{potential.name}'s {t} task has no trained stress: fairchem would compute one from the "
                             "energy, which was never fitted to periodic stresses. Run NVT at a density from "
                             "elsewhere (experiment, or a GAFF2 NPT run) or relax the positions only (ADR-0050 ⚑ b)")
    return {"task": t, "charge": int(charge), "spin": int(spin)}


def write_extxyz(s: System, path: Path) -> None:
    """Extended XYZ for ASE: positions, symbols, the cell and periodicity (no charges or topology: an ML potential
    has none)."""
    sym = s.symbols()
    pos = np.asarray(s.positions, float)
    head = f"{len(sym)}\n"
    if s.cell is not None:
        lat = " ".join(f"{x:.10f}" for x in np.asarray(s.cell.matrix, float).ravel())
        head += f'Lattice="{lat}" Properties=species:S:1:pos:R:3 pbc="T T T"\n'
    else:
        head += 'Properties=species:S:1:pos:R:3 pbc="F F F"\n'
    body = "".join(f"{e} {x:.10f} {y:.10f} {z:.10f}\n" for e, (x, y, z) in zip(sym, pos))
    Path(path).write_text(head + body, encoding="utf-8")


@dataclass
class AseResult:
    task: str
    energy_eV: float
    max_force_eV_A: float
    rows: list[dict]
    seconds: float
    folder: Path
    record: dict
    final: System | None = None


def run(system: System, potential, task: str = "single", *, params: dict | None = None, device: str = "cuda",
        dtype: str | None = None, workdir: str | Path | None = None, timeout: float = 24 * 3600,
        model: dict | None = None) -> AseResult:
    """``task``: ``single``, ``relax`` (``params``: fmax, steps, cell, optimizer) or ``md`` (ensemble nvt|npt, T,
    steps, timestep_fs, every, friction_per_fs; P_bar, taut_fs, taup_fs for npt). ``dtype``: float64 for single points
    and relaxations (MACE's advice), float32 for MD, unless given; float32 for fairchem (its models' own precision;
    float64 is its numerical-check mode). ``model``: a fairchem run's ``task``, ``charge`` and ``spin``
    (``fairchem_options``)."""
    from ..ff.plugins.mlip import check_system
    if task not in TASKS:
        raise ValueError(f"task {task!r}: one of {TASKS}")
    route = potential.kind_obj.ase_route
    if route is None:
        raise PotentialError(f"{potential.name} ({potential.kind_obj.title}) has no local ASE route: run it in LAMMPS")
    problems = [m for sev, m in check_system(system, potential) if sev == "error"]
    if problems:
        raise PotentialError("; ".join(problems))
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_ase_"))
    wd.mkdir(parents=True, exist_ok=True)
    write_extxyz(system, wd / "input.extxyz")
    fc = fairchem_options(potential, model, task, params or {}) if route == "fairchem" else None
    dtype = dtype or ("float32" if task == "md" or fc else "float64")
    main = next(iter(potential.files))
    job = {"action": "run", "kind": potential.kind, "model": str(potential.path(main)), "device": device,
           "dtype": dtype, "task": task, "params": params or {}, "structure": str(wd / "input.extxyz")}
    if fc:
        job["fairchem"] = fc
    res = _call(job, wd, timeout, route)
    record = {"potential": {"name": potential.name, "sha256": potential.sha256, "kind": potential.kind,
                            "source": potential.source, "citation": potential.citation, "licence": potential.licence,
                            "licence_accepted": potential.licence_accepted},
              "engine": f"ASE (local, {'fairchem' if fc else 'MACE'} environment)", "device": device, "dtype": dtype,
              "task": task, "params": params or {}, "result": {k: v for k, v in res.items() if k != "forces_eV_A"}}
    if fc:
        record["fairchem"] = {**fc, "inference_settings": "single_point_fp64" if dtype == "float64" else
                              "single_point"}
    (wd / "run.json").write_text(json.dumps(record, indent=1), encoding="utf-8")
    final = None
    if (wd / "final.extxyz").exists():
        final = system.copy()
        lines = (wd / "final.extxyz").read_text(encoding="utf-8").splitlines()
        n = int(lines[0])
        final.atoms["position"] = np.array([[float(x) for x in ln.split()[1:4]] for ln in lines[2: 2 + n]])
        if "cell" in res and system.cell is not None:
            from ..model.system import Cell
            final.cell = Cell(np.array(res["cell"], float), np.array(system.cell.origin, float))
    return AseResult(task, res["energy_eV"], res["max_force_eV_A"], res["rows"], res["seconds"], wd, record, final)
