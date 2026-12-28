"""The charge benchmark (user request 2026-11-16, specified 2026-11-18): liquid density and enthalpy of
vaporisation of seven liquids with GAFF2 + RESP, against experiment, as one cluster job array.

Per liquid and replica (one array task, its own folder):

* **Gas phase** (CPU, run on this computer by ``run_gas_local``: a GPU cannot speed up one molecule, and
  locally it costs no allocation; user decision 2026-11-18): one molecule, no periodic box (``boundary s s s``), every
  nonbonded pair computed directly (``lj/cut/coul/cut`` with a cutoff longer than the molecule),
  a Langevin (stochastic) thermostat with ``fix nve``; 100 ps, then ``GAS_NS`` of sampling.
* **Liquid** (CPU partition, 8 cores per task; user decision 2026-11-18 after the speed tests: the CPU
  partition charges per core and 8-core runs cost a third of the GPU per ns): ``N_MOLECULES`` molecules packed at 90 % of the experimental density;
  minimisation, 20 ps NVT, then NPT (Nosé-Hoover, 1 atm) for at least ``EQUIL_MIN_NS``, continued in
  blocks of ``BLOCK_PS`` until two consecutive block-mean densities differ by less than ``EQUIL_TOL``
  (at most ``EQUIL_MAX_NS``), then ``PROD_NS`` of production. The equilibration criterion is
  MolForge's own choice, not taken from a publication.
* **Enthalpy of vaporisation**, raw: ΔHvap = <E_pot,gas> − <E_pot,liq>/N + RT. **No polarisation
  correction is applied.** E_pot,liq includes the long-range dispersion tail correction (the bulk
  default ``pair_modify tail yes``) and PPPM electrostatics.

Statistics follow ``analysis/stats.py`` (block-averaged SE per replica, 3 replicas, mean ± SE). The
production window is used whole, because the equilibration end was detected beforehand; the standard
rule (drop the first 25 %) is reported next to it as a check.

Reference values are only those read in the cited sources (2026-11-18); ``EXPERIMENT`` gives each
with where it was read.
"""
from __future__ import annotations

import json
import re
import shlex
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from .analysis import stats
from .ff import nonbonded as nb
from .ff.lammps_params import style_block, write_params
from .io.lammps_data import write_data
from .model.system import Cell, System

N_MOLECULES = 500
REPLICAS = 3
# EQUIL_MAX_NS: 3 ns (user decision 2026-11-18, to bound the cost; a box not settled by then is flagged)
EQUIL_MIN_NS, EQUIL_MAX_NS, BLOCK_PS, EQUIL_TOL = 1.0, 3.0, 250, 1e-3
PROD_NS = 2.0
GAS_EQUIL_PS, GAS_NS = 100, 5.0
TIMESTEP_FS = 1.0
THERMO_EVERY = 1000                     # steps between thermo lines (1 ps)
R_KCAL = 8.314462618 / 4184.0          # kcal/(mol K): R exact in the 2019 SI; LAMMPS real units use 4184 J/kcal
KCAL_TO_KJ = 4.184


@dataclass
class Ref:
    value: float
    unit: str
    T: float
    uncertainty: float | None
    source: str                       # the publication
    read_at: str                      # where the value was read
    uncertainty_basis: str = ""       # when the uncertainty is not the source's own: how it was taken


@dataclass
class Liquid:
    key: str
    name: str
    smiles: str
    T: float                          # K, the temperature of the simulation (the experiments' temperature)
    density: list[Ref]
    dhvap: list[Ref]                  # first entry = the reference value used; others = other measurements
    notes: list[str] = field(default_factory=list)

    def rho_ref(self) -> float:
        """g/cm3: the mean of the listed measurements at the simulation temperature."""
        return float(np.mean([r.value for r in self.density])) / 1000.0


_NIST = "NIST Chemistry WebBook, SRD 69, phase change data (ΔvapH° table / individual data points), read 2026-11-18"
_TML = "NIST TRC ThermoML archive (trc.nist.gov/ThermoML), data file of the article, read 2026-11-18"
_MS = "Majer, V.; Svoboda, V. Enthalpies of Vaporization of Organic Compounds: A Critical Review and Data Compilation. " \
      "Blackwell, Oxford, 1985"
_GONZ = "González, B.; Domínguez, A.; Tojo, J. J. Chem. Eng. Data 2004, 49, 1590-1596 (doi:10.1021/je0342825)"
_CHEN = "Chen, H.-W.; Tu, C.-H. J. Chem. Eng. Data 2005, 50, 1262-1269 (doi:10.1021/je050010l)"

EXPERIMENT: dict[str, Liquid] = {l.key: l for l in [
    Liquid("methanol", "methanol", "CO", 298.15,
           [Ref(787.2, "kg/m3", 298.15, 0.47, _GONZ, _TML)],
           [Ref(37.83, "kJ/mol", 298.15, None, _MS, _NIST),
            Ref(37.43, "kJ/mol", 298.15, 0.02, "Polak, J.; Benson, G. C. J. Chem. Thermodyn. 1971, 3, 235-242 "
                "(calorimetry)", _NIST)],
           ["the NIST WebBook fluid-property calculator gives 786.33 kg/m3 at 298.15 K and 0.101325 MPa (the page "
            "read did not state the equation of state it uses)"]),
    Liquid("ethanol", "ethanol", "CCO", 298.15,
           [Ref(785.46, "kg/m3", 298.15, 0.47, _GONZ, _TML), Ref(785.17, "kg/m3", 298.15, 0.23, _CHEN, _TML)],
           [Ref(42.46, "kJ/mol", 298.15, None, _MS, _NIST),
            Ref(42.26, "kJ/mol", 298.15, 0.02, "Polak, J.; Benson, G. C. J. Chem. Thermodyn. 1971, 3, 235-242 "
                "(calorimetry)", _NIST)]),
    Liquid("acetone", "acetone", "CC(C)=O", 298.15,
           [Ref(785.47, "kg/m3", 298.15, 0.23, _CHEN, _TML),
            Ref(784.1, "kg/m3", 298.15, 1.2, "Deenadayalu, N.; Bhujrajh, P. J. Chem. Eng. Data 2008, 53, 1098-1102 "
                "(doi:10.1021/je700648c)", _TML)],
           [Ref(31.27, "kJ/mol", 298.15, None, _MS, _NIST),
            Ref(31.3, "kJ/mol", 298.15, None, "Ambrose, Ellender, et al. 1975 (as listed by NIST)", _NIST)]),
    Liquid("ethyl_acetate", "ethyl acetate", "CCOC(C)=O", 298.15,
           [Ref(894.43, "kg/m3", 298.15, 0.31, _GONZ, _TML)],
           [Ref(35.69, "kJ/mol", 298.15, None, _MS, _NIST),
            Ref(35.6, "kJ/mol", 298.15, 0.1, "Svoboda, V.; Uchytilová, V.; Majer, V.; Pick, J. Collect. Czech. Chem. "
                "Commun. 1980, 45, 3233-3240 (calorimetry)", _NIST),
            Ref(35.1, "kJ/mol", 298.15, 0.2, "Wadsö, I. et al. Acta Chem. Scand. 1966, 20, 544-552 (calorimetry)",
                _NIST)]),
    Liquid("dimethyl_disulfide", "dimethyl disulfide", "CSSC", 303.15,
           [Ref(1051.14, "kg/m3", 303.15, None, "Mahdoui, N. B.; Artigas, H.; Lafuente, C.; Hichri, M. et al. J. Chem. "
                "Eng. Data 2017, 62, 2037-2043 (doi:10.1021/acs.jced.7b00078)", _TML)],
           [Ref(38.2, "kJ/mol", 303.0, None, "Scott, D. W.; Finke, H. L.; Gross, M. E.; Guthrie, G. B.; Huffman, H. M. "
                "J. Am. Chem. Soc. 1950, 72, 2424-2430", _NIST),
            Ref(37.9, "kJ/mol", 298.15, None, _MS, _NIST),
            Ref(37.8, "kJ/mol", 298.15, 0.1, "Kusano, K. Thermochim. Acta 1985, 88, 109-120 (calorimetry)", _NIST)],
           ["simulated at 303.15 K: the only measured liquid density found (and read) is at 303.15 K, and NIST lists a "
            "ΔvapH at 303 K"]),
    Liquid("diethylamine", "diethylamine", "CCNCC", 298.15,
           [Ref(699.33, "kg/m3", 298.15, 0.7, "Magalhães, J. G.; Torres, R. B.; Volpe, P. L. O. J. Chem. Thermodyn. "
                "2008, 40, 1402-1417 (doi:10.1016/j.jct.2008.05.003)", _TML),
            Ref(699.3, "kg/m3", 298.15, 1.0, "Almasi, M.; Nasim, H. J. Chem. Thermodyn. 2015, 89, 1-6 "
                "(doi:10.1016/j.jct.2015.04.017)", _TML)],
           [Ref(31.47, "kJ/mol", 298.15, None, _MS, _NIST),
            Ref(31.2, "kJ/mol", 298.15, 0.1, "Wadsö, I. et al. Acta Chem. Scand. 1969, 23, 2061-2064 (calorimetry)",
                _NIST)]),
    Liquid("benzophenone_imine", "benzophenone imine", "N=C(c1ccccc1)c1ccccc1", 298.15,
           [Ref(1080.0, "kg/m3", 298.15, 5.0, "Sigma-Aldrich product data, 1.08 g/mL at 25 °C (lit.), as quoted by "
                "several supplier listings", "web search results, 2026-11-18 (supplier pages, not a measurement paper)",
                "not stated by the source: half a unit in the last of its 3 significant figures (1.08 g/mL), as "
                "docs/benchmark.md took it (2026-11-20)")],
           [Ref(75.7, "kJ/mol", 298.15, 1.0, "Verevkin, S. P.; Morgenthaler, J.; Rüchardt, C. J. Chem. Thermodyn. 1997, "
                "29, 1175-1183 (doi:10.1006/jcht.1997.0242), transpiration 308-338 K", _NIST)],
           ["the imine: the only liquid imine found with a measured vaporisation enthalpy that could be read; its "
            "density is a supplier value with 3 significant figures, the weakest reference of the set"]),
]}


# --------------------------------------------------------------------------- inputs
def _styles(s: System) -> list[str]:
    return nb.apply_to_styles(style_block(s), nb.choose(s, "auto"))


def liquid_input(box: System, T: float, seed: int, data: str = "data.liquid", params: str = "ff.params") -> str:
    blk = int(BLOCK_PS * 1000 / TIMESTEP_FS)
    n_min = int(EQUIL_MIN_NS * 1e6 / TIMESTEP_FS)
    extra = int(round((EQUIL_MAX_NS - EQUIL_MIN_NS) * 1000 / BLOCK_PS))
    prod = int(PROD_NS * 1e6 / TIMESTEP_FS)
    lines = ["# MolForge charge benchmark: liquid (see molforge/core/benchmark.py)", *_styles(box),
             f"read_data       {data}", f"include         {params}", "neighbor        2.0 bin",
             "neigh_modify    delay 0 every 1 check yes",
             "thermo_style    custom step time temp press pe ke etotal density vol", "thermo_modify   flush yes",
             f"thermo          {THERMO_EVERY}", "min_style       cg", "minimize        1e-6 1e-8 5000 50000", "reset_timestep  0",
             f"velocity        all create {T!r} {seed} mom yes rot yes dist gaussian", f"timestep        {TIMESTEP_FS!r}",
             f"fix             int all nvt temp {T!r} {T!r} 100.0", "run             20000", "unfix           int",
             "reset_timestep  0",
             f"# NPT equilibration: at least {EQUIL_MIN_NS} ns, then {BLOCK_PS} ps blocks until two consecutive block-mean",
             f"# densities differ by less than {EQUIL_TOL:g} (relative), at most {EQUIL_MAX_NS} ns",
             f"fix             int all npt temp {T!r} {T!r} 100.0 iso 1.0 1.0 1000.0",
             "variable        rho equal density",
             f"fix             blocks all ave/time 10 {blk // 10} {blk} v_rho",
             "variable        blockmean equal f_blocks",
             f"run             {n_min}",
             "variable        prev equal ${blockmean}",
             f"variable        k loop {extra}",
             "label           equil",
             f"run             {blk}",
             "variable        cur equal ${blockmean}",
             "variable        drift equal abs(v_cur-v_prev)/(v_prev+1.0e-20)",   # no 0/0 in a dry run (-skiprun)
             'print           "MOLFORGE_EQUIL_BLOCK step $(step) density ${cur} previous ${prev} drift ${drift}"',
             f'if              "${{drift}} < {EQUIL_TOL:g}" then "jump SELF equilibrated"',
             "variable        prev equal ${cur}",
             "next            k",
             "jump            SELF equil",
             'print           "MOLFORGE_EQUIL_NOT_CONVERGED step $(step)"',
             "label           equilibrated",
             'print           "MOLFORGE_EQUILIBRATED step $(step) time_ps $(time)"',
             "unfix           blocks",
             "# production",
             f"run             {prod}",
             'print           "MOLFORGE_PRODUCTION_DONE step $(step)"',
             "write_data      final.data nocoeff", ""]
    return "\n".join(lines)


def gas_input(mol: System, T: float, seed: int, data: str = "data.gas", params: str = "ff.params") -> str:
    from .ff.plugins import conventions_of  # the force field's mixing rule (ADR-0022 §2)
    span = float(np.ptp(mol.positions, axis=0).max()) if mol.n_atoms else 1.0
    cut = max(50.0, 4.0 * span + 20.0)
    keep = [ln for ln in style_block(mol) if ln.split()[0] not in ("pair_style", "pair_modify", "kspace_style",
                                                                 "kspace_modify")]
    n_eq, n = int(GAS_EQUIL_PS * 1000 / TIMESTEP_FS), int(GAS_NS * 1e6 / TIMESTEP_FS)
    lines = ["# MolForge charge benchmark: one molecule in the gas phase (no periodic box; every pair computed)",
             *keep[:2], "boundary        s s s", *keep[2:],
             f"pair_style      lj/cut/coul/cut {cut:.1f}", f"pair_modify     mix {conventions_of(mol).mix}",
             f"read_data       {data}", f"include         {params}", "neighbor        2.0 nsq",
             "neigh_modify    delay 0 every 1 check yes",
             "thermo_style    custom step time temp pe ke etotal", "thermo_modify   flush yes norm no",
             f"thermo          {THERMO_EVERY}", "min_style       cg", "minimize        1e-8 1e-10 5000 50000", "reset_timestep  0",
             f"velocity        all create {T!r} {seed} mom yes rot yes dist gaussian", f"timestep        {TIMESTEP_FS!r}",
             "fix             nve all nve", f"fix             lang all langevin {T!r} {T!r} 100.0 {seed + 1}",
             f"run             {n_eq}", 'print           "MOLFORGE_GAS_EQUILIBRATED"',
             f"run             {n}", 'print           "MOLFORGE_GAS_DONE"', ""]
    return "\n".join(lines)


def _gas_system(mol: System) -> System:
    g = mol.copy()
    g.atoms["position"] = g.positions - g.positions.mean(axis=0) + 50.0
    g.cell = Cell.orthorhombic(100.0, 100.0, 100.0)
    return g


@dataclass
class Task:
    index: int                        # 1-based array index
    liquid: str
    replica: int
    T: float
    seed: int
    pack_seed: int


def write_task(folder: Path, task: Task, mol: System, box: System, gas: bool = False) -> list[Path]:
    """The files of one array task (a flat set, prefixed ``tNN.``, unpacked into ``tNN/`` by the job). ``gas``:
    the gas-phase run goes into the job too (by default it runs on this computer, ``run_gas_local``)."""
    p = f"t{task.index:02d}."
    out = [write_data(box, folder / f"{p}data.liquid", "full"), write_params(box, folder / f"{p}ff.params")]
    inputs = [(f"{p}in.protocol", liquid_input(box, task.T, task.seed))]
    if gas:
        out.append(write_data(_gas_system(mol), folder / f"{p}data.gas", "full"))
        inputs.append((f"{p}in.gas", gas_input(mol, task.T, task.seed + 101)))
    for name, text in inputs:
        (folder / name).write_text(text, encoding="utf-8", newline="\n")
        out.append(folder / name)
    (folder / f"{p}task.json").write_text(json.dumps({**asdict(task), "n_molecules": N_MOLECULES,
                                                      "molecule_atoms": mol.n_atoms,
                                                      "charges": mol.meta.get("charges", {}),
                                                      "smiles": EXPERIMENT[task.liquid].smiles}, indent=1),
                                          encoding="utf-8", newline="\n")
    out.append(folder / f"{p}task.json")
    return out


# --------------------------------------------------------------------------- the array job
def array_script(profile, res, job_name: str, n_tasks: int, project_root: Path | None = None,
                 max_parallel: int | None = None, gas: bool = False) -> str:
    """A SLURM job array from the profile's own job script: each task unpacks its files into ``tNN/`` and
    runs the gas phase (CPU, no accelerator flags) and then the liquid (the profile's GPU flags) there."""
    from .remote import scheduler as sch
    if profile.scheduler != "slurm":
        raise ValueError("the benchmark job array is written for SLURM (the user's cluster); PBS is not supported yet")
    li = sch.install_for(profile, res)
    launch = {"srun": ["srun"], "mpirun": ["mpirun", "-np", str(res.ntasks)]}.get(li.launcher, [])
    gas_cmd = " ".join(shlex.quote(x) for x in [*launch, li.exe or "lmp", "-in", "in.gas", "-log", "log.gas",
                                                 "-nocite"])
    liquid = sch.run_command(profile, res, "in.protocol")
    run = ((f"{gas_cmd} > gas.out 2>&1\nrc_gas=$?\necho \"$rc_gas\" > .molforge_gas_exit\n" if gas else "rc_gas=0\n")
           + f"{liquid} > screen.liquid 2>&1")
    text = sch.render_script(profile, res, job_name, project_root, "in.protocol", diagnostics=True)
    old = sch.run_command(profile, res, "in.protocol")
    assert text.count(old) == 1
    text = text.replace(old, run)
    text = text.replace("rc=$?\n", 'rc=$?\nif [ "$rc" -eq 0 ] && [ "$rc_gas" -ne 0 ]; then rc=$rc_gas; fi\n', 1)
    arr = f"#SBATCH --array=1-{n_tasks}" + (f"%{max_parallel}" if max_parallel else "")
    text = text.replace("#SBATCH --output=slurm-%j.out", f"{arr}\n#SBATCH --output=slurm-%A_%a.out")
    unpack = ('cd "${SLURM_SUBMIT_DIR:-$PWD}"\n'
              '# array task: its own folder, made from the files prefixed with its number\n'
              'T=$(printf "t%02d" "${SLURM_ARRAY_TASK_ID:?this is an array job: submit it with sbatch}")\n'
              'mkdir -p "$T"\nfor f in "$T".*; do cp -f "$f" "$T/${f#"$T".}"; done\ncd "$T"\n')
    assert text.count('cd "${SLURM_SUBMIT_DIR:-$PWD}"\n') == 1
    return text.replace('cd "${SLURM_SUBMIT_DIR:-$PWD}"\n', unpack)


# --------------------------------------------------------------------------- analysis
def _blocks(log_text: str):
    from .properties.liquid import _blocks as b
    return b(log_text)


def gas_result(log_file: Path) -> dict | None:
    """<E_pot> of a finished gas-phase run (kcal/mol); the liquid-validation module's (ADR-0028 §7)."""
    from .properties.liquid import gas_result as g
    return g(log_file)


def gas_dir(root: Path, liquid: str, replica: int) -> Path:
    return Path(root) / f"{liquid}_r{replica}"


def analyse_task(folder: Path, gas_root: Path | None = None) -> dict:
    """One task folder copied back: density and E_pot,liq from the production run, E_pot,gas (from the task
    folder, or from the local gas run under ``gas_root``), ΔHvap. The liquid-validation module's analysis
    (``properties.liquid.liquid_job``; ADR-0028 §7), with the task's ``task.json`` as its run settings."""
    from .properties.liquid import liquid_job
    task = json.loads((Path(folder) / "task.json").read_text(encoding="utf-8"))
    return liquid_job(folder, task, None, gas_root or "")


def summarise(results: Path, gas_root: Path | None = None) -> dict:
    """Every task folder under ``results`` (the copied-back job folder): per liquid, mean ± SE over replicas,
    against experiment (``properties.liquid.liquid_group``). ``gas_root``: the local gas-phase runs
    (``run_gas_local``)."""
    from .properties.liquid import liquid_group, reference
    tasks = [analyse_task(d, gas_root) for d in sorted(results.glob("t[0-9][0-9]")) if (d / "task.json").exists()]
    rows = {}
    for key in EXPERIMENT:
        mine = [t for t in tasks if t["task"]["liquid"] == key]
        if mine:
            rows[key] = liquid_group(mine, reference(key))
    return {"liquids": rows, "tasks": tasks}


# --------------------------------------------------------------------------- the bundle
def plan(replicas: int = REPLICAS, base_seed: int = 4928459, liquids: list[str] | None = None) -> list[Task]:
    seeds = stats.replica_seeds(base_seed, replicas)
    out, k = [], 0
    for key, liq in EXPERIMENT.items():
        if liquids and key not in liquids:
            continue
        for r in range(replicas):
            k += 1
            out.append(Task(k, key, r + 1, liq.T, int(seeds[r]), 1000 + r + 1))
    return out


def export_bundle(project, molecules: dict[str, System], profile, res, replicas: int = REPLICAS,
                  max_parallel: int | None = None, n_molecules: int = N_MOLECULES, log=None,
                  liquids: list[str] | None = None, validate: bool = True, gas: bool = False,
                  estimate: str | None = None, su: float | None = None):
    """Pack every box here and write the benchmark as one SLURM job array bundle (``remote/bundle.py``
    conventions: inputs, job script, submit.sh, README.txt, zip). No connection is made. Returns the Bundle."""
    import shutil

    from .build.packmol import PackSpec, pack
    from .remote import jobs as rj
    say = log or (lambda m: None)
    from .fsutil import fresh_dir
    stage = fresh_dir(project.path(".molforge", "cache", "benchmark_bundle"))
    tasks = plan(replicas, liquids=liquids)
    files: dict[str, Path] = {}
    for t in tasks:
        mol = molecules[t.liquid]
        if "charge" not in mol.atoms or "gaff_type" not in mol.atoms:
            raise ValueError(f"{t.liquid} has no force field; run the prepare step first")
        rho0 = 0.9 * EXPERIMENT[t.liquid].rho_ref()
        box = pack([PackSpec(mol, n_molecules)], density_g_cm3=rho0, seed=t.pack_seed,
                   name=f"{t.liquid}_x{n_molecules}", workdir=stage / "pack" / f"t{t.index:02d}").system
        for p in write_task(stage, t, mol, box, gas=gas):
            files[p.name] = p
        say(f"task {t.index:02d}: {t.liquid} replica {t.replica}, {box.n_atoms} atoms, packed at {rho0:.3f} g/cm3")
    for name in ("in.protocol", "in.gas") if gas else ("in.protocol",):   # every style must be in the cluster build
        issues = rj.check_compatibility((stage / f"t01.{name}").read_text(encoding="utf-8"), profile)
        for s, m in issues:
            say(f"{s}: {m}")
        if any(s == "error" for s, _ in issues):
            raise rj.CompatibilityError(issues)
    if validate:                                            # a dry run of every task here, before the cluster sees it
        from . import tools
        from .engine import lammps as engine
        if tools.lammps().ok:
            for t in tasks:
                d = stage / "validate" / f"t{t.index:02d}"
                d.mkdir(parents=True)
                p = f"t{t.index:02d}."
                for f in stage.glob(f"{p}*"):
                    shutil.copy2(f, d / f.name[len(p):])
                for name in ("in.protocol", "in.gas") if gas else ("in.protocol",):
                    v = engine.validate(d, name)
                    if not v.ok:
                        raise ValueError(f"task {t.index:02d} ({t.liquid}) {name} fails a LAMMPS dry run: {v.errors[:3]}")
            say(f"every input of the {len(tasks)} tasks passed a LAMMPS dry run (-skiprun) here")
    script = array_script(profile, res, f"{project.name}-benchmark", len(tasks), project.root, max_parallel, gas)
    (stage / "job.slurm").write_text(script, encoding="utf-8", newline="\n")
    (stage / "tasks.json").write_text(json.dumps([asdict(t) for t in tasks], indent=1), encoding="utf-8",
                                      newline="\n")
    files |= {"job.slurm": stage / "job.slurm", "tasks.json": stage / "tasks.json"}
    from .ff.plugins import plugin_id_of
    prov = {"bundle": True,
            "benchmark": {"liquids": [t.liquid for t in tasks][::replicas], "replicas": replicas,
                          "forcefields": sorted({plugin_id_of(molecules[t.liquid]) for t in tasks}),
                          "n_molecules": n_molecules,
                          "protocol": {"equil_min_ns": EQUIL_MIN_NS, "equil_max_ns": EQUIL_MAX_NS, "block_ps": BLOCK_PS,
                                       "equil_tol": EQUIL_TOL, "prod_ns": PROD_NS, "gas_ns": GAS_NS,
                                       "timestep_fs": TIMESTEP_FS},
                          "gas_phase": "in the job" if gas else "on the user's computer (run_gas_local)",
                          "polarisation_correction": "none"},
            "lammps_gpu_precision_expected": ("mixed (the GPU package build of job 900001 reported Mixed Precision); "
                                              "each task records its own device line on import") if res.gpus else
                                             "none: CPU build, double precision (no GPU package)",
            "liquid_runs_on": (f"GPU ({res.gpus} per task)" if res.gpus else
                               f"CPU ({res.ntasks * res.cpus_per_task} cores per task, partition {res.partition})")}
    where = "on the GPU" if res.gpus else f"on {res.ntasks * res.cpus_per_task} CPU cores"

    def readme_more(text, cmds, rdir, root, job_id, ssh):
        return _array_readme(text, cmds, tasks, rdir, root, job_id, ssh, where, gas)

    return write_bundle(project, "benchmark", files, profile, res, prov, f"charge benchmark, {len(tasks)} array tasks",
                        readme_more, {"status.sh": STATUS_SH}, log, estimate=estimate, su=su)


def write_bundle(project, name: str, files: dict[str, Path], profile, res, prov: dict, title: str, readme_more,
                 extra: dict[str, str], log=None, submit_text: str | None = None, estimate: str | None = None,
                 su: float | None = None):
    """Stage ``files`` (which include the job script ``job.slurm``) as a job and write its bundle folder:
    submit.sh, README.txt (``readme_more`` adds to it), ``extra`` text files, and a zip. No connection."""
    import shutil
    import zipfile
    from pathlib import PurePosixPath

    from .remote import bundle as rb
    from .remote.scheduler import backend, install_for
    say = log or (lambda m: None)
    job = project.stage_job(name, files, backend=profile.scheduler)
    if not profile.workdir:
        raise ValueError(f"profile {profile.alias} has no remote work directory")
    rdir = PurePosixPath(profile.workdir) / job.id
    inst = install_for(profile, res)
    prov = {**prov, "resources": res.__dict__, "cluster": profile.alias,
            "lammps": {"exe": inst.exe, "modules": inst.module_lines, "accelerators": inst.accelerators}}
    job.update("staged", f"for {profile.alias}", profile=profile.alias, host=profile.host, remote_dir=str(rdir),
               lammps_version=inst.version, provenance=prov)
    root = project.root.resolve()
    folder = root / "bundles" / job.id
    folder.mkdir(parents=True, exist_ok=True)
    (root / "results").mkdir(exist_ok=True)
    for f in sorted(job.dir.iterdir()):
        if f.is_file():
            shutil.copy2(f, folder / f.name)
    for fname, text in extra.items():
        (folder / fname).write_text(text, encoding="utf-8", newline="\n")
    lines, queue = backend(profile.scheduler).bundle_submit()
    (folder / "submit.sh").write_text(submit_text or rb.SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue,
                                                                         submit_exe=backend(profile.scheduler).submit_exe),
                                      encoding="utf-8", newline="\n")
    cmds = rb.commands(profile, job.id, folder, root / "results", str(rdir))
    if su is not None:                          # the running total per allocation in every README (2026-11-22)
        from .remote import allocations
        allocations.record(job.id, res.account, su, name)
    text = rb.readme(profile, title, job.id, res, cmds, root, str(rdir), "job.slurm", estimate)
    so, _, target = rb.ssh_target(profile)
    text = readme_more(text, cmds, rdir, root, job.id, f"ssh {so} {target}".replace("  ", " "))
    (folder / "README.txt").write_text(text, encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    zp = root / "bundles" / f"{job.id}.zip"
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(folder.iterdir()):
            z.write(f, f"{job.id}/{f.name}")
    job.update("exported", f"bundle for {profile.alias}", command=cmds["submit"], provenance=prov)
    say(f"job {job.id}: bundle written to {folder}; see README.txt")
    return rb.Bundle(job, folder, zp, str(rdir), cmds)


STATUS_SH = """#!/bin/bash
# Each array task: folder, exit code (0 = success), status. Written by MolForge.
cd "$(dirname "$0")"
for d in t[0-9][0-9]; do
    [ -d "$d" ] || { echo "$d  not started"; continue; }
    echo "$d  exit=$(cat "$d/.molforge_exit" 2>/dev/null || echo -)  $(cat "$d/.molforge_status" 2>/dev/null)"
done
"""


def _array_readme(text: str, cmds: dict, tasks: list[Task], rdir, root: Path, job_id: str, ssh: str,
                  where: str = "on the GPU", gas: bool = False) -> str:
    watch = (f"    {cmds['queue']}\n    {ssh} \"tail -n 5 {rdir}/t01/log.lammps\"\n\n"
             f"Each task has its own folder (t01 ... t{len(tasks):02d}). The job array has ended when every task\n"
             "has an exit code; this prints each task's exit code and status (0 means success):\n\n"
             f"    {ssh} \"cd {rdir} && bash status.sh\"")
    start = text.index("3. Watch it")
    end = text.index("4. Copy the results back")
    text = (text[:start] + "3. Watch it\n\n" + watch + "\n\nIf a task ends at once or with an error, this shows why:\n\n"
            + f"    {ssh} \"tail -n 30 {rdir}/slurm-*_1.out {rdir}/t01/gas.out {rdir}/t01/screen.liquid\"\n\n"
            + text[end:])
    a = text.index(f"In MolForge: Jobs, select job {job_id}, then Fetch Results")
    b = text.index("    molforge import-results", a)
    new = ("Then analyse them (in a terminal in the MolForge folder), or ask Claude to:\n\n"
           f"    python scripts/charge_benchmark.py {root} analyse {job_id}\n\n"
           "Fetch Results (or Import Results, if you copied the folder) on the Jobs page updates the job\n"
           "record as usual:\n\n"
           "    molforge import-results")
    text = text[:a] + new + text[b + len("    molforge import-results"):]
    rows = "\n".join(f"t{t.index:02d}  {t.liquid:20s} replica {t.replica}  T = {t.T} K" for t in tasks)
    what = ("first the gas-phase molecule (CPU, log.gas, gas.out), then the liquid box " if gas else
            "the liquid box ")
    return text + (f"\nThis bundle is a job array\n--------------------------\nOne submission runs {len(tasks)} tasks; "
                   f"each runs in its own folder tNN/ (made from the files tNN.*):\n{what}{where} (log.lammps, "
                   "screen.liquid). Each task\nwrites its own .molforge_exit and .molforge_status."
                   + ("" if gas else " The gas phase ran on the PC beforehand.")
                   + f"\n\n{rows}\n")


# --------------------------------------------------------------------------- the pilot (timing) run
PILOT = {"EQUIL_MIN_NS": 0.02, "BLOCK_PS": 10, "EQUIL_MAX_NS": 0.04, "PROD_NS": 0.03, "GAS_EQUIL_PS": 5,
         "GAS_NS": 0.1, "THERMO_EVERY": 100}


class lengths:
    """Use other protocol lengths inside a ``with`` block (the pilot run)."""

    def __init__(self, **values):
        self.values, self.old = values, {}

    def __enter__(self):
        g = globals()
        for k, v in self.values.items():
            self.old[k] = g[k]
            g[k] = v
        return self

    def __exit__(self, *a):
        globals().update(self.old)
        return False


def performance(folder: Path) -> dict:
    """ns/day of the liquid NPT and of the gas phase, from a task folder (LAMMPS "Performance:" lines)."""
    out = {}
    for name, f in (("liquid", folder / "log.lammps"), ("gas", folder / "log.gas")):
        if f.exists():
            perf = re.findall(r"Performance: ([\d.]+) ns/day", f.read_text(errors="replace"))
            out[name] = float(perf[-1]) if perf else None
    return out


def cost_projection(perf: dict, n_tasks_per_liquid: int = REPLICAS, su_per_gpu_hour: float | None = None) -> dict:
    """Hours per task (liquid on the GPU, then the gas on the CPU) for the full protocol, shortest (1 ns
    equilibration) and longest (EQUIL_MAX_NS), from measured ns/day."""
    liq, gas = perf.get("liquid"), perf.get("gas")
    if not liq:
        return {}
    gh = (GAS_EQUIL_PS / 1000 + GAS_NS) / gas * 24 if gas else 0.0
    lo = (0.02 + EQUIL_MIN_NS + PROD_NS) / liq * 24 + gh
    hi = (0.02 + EQUIL_MAX_NS + PROD_NS) / liq * 24 + gh
    out = {"hours_per_task": [round(lo, 2), round(hi, 2)], "gas_hours": round(gh, 2),
           "hours_all_replicas": [round(lo * n_tasks_per_liquid, 1), round(hi * n_tasks_per_liquid, 1)]}
    if su_per_gpu_hour:
        out["su_all_replicas"] = [round(x * su_per_gpu_hour) for x in out["hours_all_replicas"]]
    return out


# --------------------------------------------------------------------------- gas phase on this computer
def run_gas_local(molecules: dict[str, System], root: Path, replicas: int = REPLICAS, threads: int = 1,
                  log=None, base_seed: int = 4928459) -> dict:
    """Every gas-phase run (liquid x replica, the seeds of ``plan``) on this computer's CPU, into
    ``root/<liquid>_r<k>/``. A finished run is not repeated. Returns {(liquid, replica): gas_result}."""
    from .engine import lammps as engine
    say = log or (lambda m: None)
    out = {}
    for t in plan(replicas, base_seed, liquids=list(molecules)):
        d = gas_dir(root, t.liquid, t.replica)
        done = gas_result(d / "log.gas")
        if done is None:
            d.mkdir(parents=True, exist_ok=True)
            mol = molecules[t.liquid]
            write_data(_gas_system(mol), d / "data.gas", "full")
            write_params(mol, d / "ff.params")
            (d / "in.gas").write_text(gas_input(mol, t.T, t.seed + 101), encoding="utf-8", newline="\n")
            r = engine.run(d, "in.gas", accel="cpu", threads=threads)
            if r.returncode != 0 or r.errors:
                raise RuntimeError(f"gas run {d} failed: {r.errors[:3] or r.returncode}")
            if (d / "log.lammps").exists():                     # engine.run names the log log.lammps
                (d / "log.lammps").replace(d / "log.gas")
            done = gas_result(d / "log.gas")
            if done is None:
                raise RuntimeError(f"gas run {d} ended without MOLFORGE_GAS_DONE in its log")
            say(f"gas {t.liquid} replica {t.replica}: <E_pot> {done['e_gas']['mean']:.4f} +- {done['e_gas']['se']:.4f} "
                f"kcal/mol over {done['sampled_ps']:.0f} ps, {r.wall_s:.0f} s")
        out[(t.liquid, t.replica)] = done
    return out


# --------------------------------------------------------------------------- speed tests (budget options)
SPEED_PS = 50
SPEED_LIQUIDS = ("methanol", "diethylamine")          # the fastest and the slowest box of the pilot
SPEED_GPU_CASES = {                                    # name: (MPI ranks, OpenMP threads, suffix, concurrent copies)
    "g1c1": (1, 1, "gpu", 1),                          # the pilot's configuration
    "g1t4": (1, 4, "hybrid", 1),                       # more CPU for what the GPU package leaves on the CPU
    "g4r1": (4, 1, "gpu", 1),                          # four MPI ranks sharing the GPU
    "share3": (1, 4, "hybrid", 3),                     # option (i): three replicas at once on one GPU
}
# Round 2 (after job 944660-2: 64 SU per GPU hour with up to 16 cores free, 1 SU per core hour on the CPU
# partition; GPU sharing slower; 4 threads helped): more threads per GPU, and fewer cores per CPU run.
SPEED_GPU_CASES_2 = {"g1t8": (1, 8, "hybrid", 1), "g1t16": (1, 16, "hybrid", 1)}
SPEED_CPU_CORES_2 = (8, 16, 32)


def speed_input(protocol_text: str, T: float, steps: int) -> str:
    """NPT from a pilot task's final state: the pilot input's styles and parameters, ``steps`` of MD."""
    head = protocol_text.split("thermo_style", 1)[0].replace("read_data       data.liquid", "read_data       final.data")
    return head + "\n".join(["thermo_style    custom step time temp press pe density", "thermo_modify   flush yes",
                             "thermo          1000", f"timestep        {TIMESTEP_FS!r}",
                             f"fix             int all npt temp {T!r} {T!r} 100.0 iso 1.0 1.0 1000.0",
                             f"run             {steps}", ""])


def _speed_body(exe: str, cases: dict, liquids, cpu_ranks: int | None = None) -> str:
    lmp = f"{exe} -in in.speed -log log.lammps -nocite"
    sfx = {"gpu": "-sf gpu -pk gpu 1", "hybrid": "-sf hybrid gpu omp -pk gpu 1 -pk omp {t}", "cpu": ""}
    lines = ["fails=0",
             'prep () { mkdir -p "$1"; for f in final.data ff.params in.speed; do cp -f "$2.$f" "$1/$f"; done; }']
    for liq in liquids:
        if cpu_ranks:
            lines += [f'prep "{liq}.cpu{cpu_ranks}" {liq}',
                      f'(cd "{liq}.cpu{cpu_ranks}" && OMP_NUM_THREADS=1 srun -n {cpu_ranks} -c 1 {lmp} > screen.txt 2>&1)'
                      " || fails=$((fails+1))"]
            continue
        for name, (ranks, threads, suffix, copies) in cases.items():
            flags = sfx[suffix].format(t=threads)
            if copies == 1:
                lines += [f'prep "{liq}.{name}" {liq}',
                          f'(cd "{liq}.{name}" && OMP_NUM_THREADS={threads} srun --overlap -n {ranks} -c {threads} '
                          f"{lmp} {flags} > screen.txt 2>&1) || fails=$((fails+1))"]
            else:
                for k in range(1, copies + 1):
                    lines += [f'prep "{liq}.{name}_{k}" {liq}',
                              f'(cd "{liq}.{name}_{k}" && OMP_NUM_THREADS={threads} srun --overlap -n {ranks} '
                              f"-c {threads} {lmp} {flags} > screen.txt 2>&1) &"]
                lines += ["wait || fails=$((fails+1))"]
    lines += ['echo "cases failed: $fails"', '[ "$fails" -eq 0 ]']
    return "\n".join(lines)


SPEED_SUBMIT_SH = """#!/bin/bash
# Submits the three speed-test jobs once. Each sbatch prints its SU estimate; it is kept in .molforge_jobid.
if ! type sbatch >/dev/null 2>&1; then
    [ -r /etc/profile ] && . /etc/profile
fi
cd "$(dirname "$0")"
LOCKLINES
if [ -s .molforge_jobid ]; then
    echo "Already submitted: $(tail -n 1 .molforge_jobid). Delete .molforge_jobid to submit again."
    exit 1
fi
for j in JOBS; do
    echo "== $j" >> .molforge_jobid
    sbatch ${1:+--account="$1"} "$j" >> .molforge_jobid 2>&1
done
cat .molforge_jobid
"""


def export_speed_bundle(project, pilot: Path, profile, account: str, cpu_partition: str = "single", log=None,
                        round_: int = 1):
    """Speed tests for the budget options, as one bundle of several jobs (no connection is made).
    Round 1: GPU (1 GPU, 16 cores): the pilot configuration, more threads, 4 ranks per GPU, 3 replicas per GPU;
    CPU (one 64-core node): MPI only; probe (all 4 GPUs of a node, 2 minutes): only its SU estimate matters.
    Round 2: GPU (1 GPU, 16 cores) with 8 and 16 threads; CPU runs on 8, 16 and 32 cores, each its own job
    (its SU estimate shows whether the CPU partition charges per core)."""
    from .fsutil import fresh_dir
    from .remote import scheduler as sch
    from .remote.scheduler import Resources
    stage = fresh_dir(project.path(".molforge", "cache", "speed_bundle"))
    files: dict[str, Path] = {}
    for liq in SPEED_LIQUIDS:
        d = next(x for x in sorted(pilot.glob("t[0-9][0-9]"))
                 if json.loads((x / "task.json").read_text(encoding="utf-8"))["liquid"] == liq)
        task = json.loads((d / "task.json").read_text(encoding="utf-8"))
        for src, dst in (("final.data", "final.data"), ("ff.params", "ff.params")):
            (stage / f"{liq}.{dst}").write_bytes((d / src).read_bytes())
        (stage / f"{liq}.in.speed").write_text(speed_input((d / "in.protocol").read_text(encoding="utf-8"),
                                                           float(task["T"]), int(SPEED_PS * 1000 / TIMESTEP_FS)),
                                               encoding="utf-8", newline="\n")
        files |= {f"{liq}.{n}": stage / f"{liq}.{n}" for n in ("final.data", "ff.params", "in.speed")}
    if round_ == 1:
        gpu_cases = SPEED_GPU_CASES
        jobs = {"job_gpu.slurm": (Resources(partition="gpu", nodes=1, ntasks=4, cpus_per_task=4, gpus=1,
                                            walltime_min=60), None),
                "job_cpu.slurm": (Resources(partition=cpu_partition, nodes=1, ntasks=64, cpus_per_task=1, gpus=0,
                                            walltime_min=30), 64),
                "job_probe.slurm": (Resources(partition="gpu", nodes=1, ntasks=1, cpus_per_task=64, gpus=4,
                                              walltime_min=2), "probe")}
    else:
        gpu_cases = SPEED_GPU_CASES_2
        jobs = {"job_gpu.slurm": (Resources(partition="gpu", nodes=1, ntasks=1, cpus_per_task=16, gpus=1,
                                            walltime_min=30), None)}
        for n in SPEED_CPU_CORES_2:
            jobs[f"job_cpu{n}.slurm"] = (Resources(partition=cpu_partition, nodes=1, ntasks=n, cpus_per_task=1,
                                                   gpus=0, walltime_min=40), n)
    for name, (res, mode) in jobs.items():
        res.account = account                         # every job script names its allocation
        sch.require_account(res, "speed test")
        li = sch.install_for(profile, res)
        if li.launcher != "srun":
            raise ValueError("the speed tests are written for srun")
        text = sch.render_script(profile, res, f"{project.name}-{name.split('.')[0]}", project.root, "in.speed",
                                 diagnostics=mode is None)        # the GPU job only: one molforge_env.txt
        old = sch.run_command(profile, res, "in.speed")
        body = ("nvidia-smi -L; echo 0" if mode == "probe" else
                _speed_body(li.exe or "lmp", gpu_cases, SPEED_LIQUIDS, cpu_ranks=mode))
        assert text.count(old) == 1
        text = text.replace(old, body).replace("#SBATCH --output=slurm-%j.out",
                                               f"#SBATCH --output=slurm-{name.split('.')[0]}-%j.out")
        (stage / name).write_text(text, encoding="utf-8", newline="\n")
        files[name] = stage / name
    names = list(jobs)
    (stage / "job.slurm").write_text(f"# This bundle has {len(names)} jobs: {', '.join(names)}; submit.sh submits "
                                     "them.\n", encoding="utf-8", newline="\n")
    files["job.slurm"] = stage / "job.slurm"
    prov = {"bundle": True, "speed_test": {"round": round_, "liquids": list(SPEED_LIQUIDS), "ps": SPEED_PS,
                                           "gpu_cases": gpu_cases, "cpu_partition": cpu_partition,
                                           "jobs": names, "pilot": pilot.name}}
    words = {3: "three", 4: "four"}.get(len(names), str(len(names)))

    def readme_more(text, cmds, rdir, root, job_id, ssh):
        a = text.index("2. Submit the job")
        b = text.index("4. Copy the results back")
        probe = (" The probe job only\nasks for a whole GPU node for 2 minutes, to show what such a request is "
                 "charged." if "job_probe.slurm" in names else "")
        mid = (f"2. Submit the {words} jobs (one command)\n\n"
               f"    {ssh} \"cd {rdir} && bash -l submit.sh\"\n\n"
               f"It prints each job's number and its SU estimate (also kept in .molforge_jobid).{probe}\n\n"
               "3. Watch them\n\n"
               f"    {cmds['queue']}\n\n"
               "They have all ended when the queue no longer lists them; each writes .molforge_exit when it ends:\n\n"
               f"    {ssh} \"cat {rdir}/.molforge_exit {rdir}/.molforge_status\"\n\n")
        return text[:a] + mid + text[b:]

    b = write_bundle(project, "speed-tests" if round_ == 1 else "speed-tests-2", files, profile,
                     jobs["job_gpu.slurm"][0], prov,
                     f"speed tests for the benchmark budget (round {round_}, {len(names)} jobs)", readme_more, {}, log,
                     submit_text=SPEED_SUBMIT_SH.replace("JOBS", " ".join(names))
                     .replace("LOCKLINES\n", __import__("molforge.core.remote.guard", fromlist=["LOCK_SH"]).LOCK_SH))
    return b


def speed_report(folder: Path) -> dict:
    """ns/day of every case of a copied-back speed bundle, and each job's SU estimate (from .molforge_jobid)."""
    out = {"cases": {}, "su_estimates": {}}
    jid = folder / ".molforge_jobid"
    if jid.exists():
        cur = None
        for ln in jid.read_text(errors="replace").splitlines():
            m = re.match(r"== (\S+)", ln)
            if m:
                cur = m.group(1)
            m = re.search(r"([\d.]+) SUs estimated", ln)
            if m and cur:
                out["su_estimates"][cur] = float(m.group(1))
    for d in sorted(p for p in folder.iterdir() if p.is_dir() and "." in p.name):
        liq, case = d.name.split(".", 1)
        perf = re.findall(r"Performance: ([\d.]+) ns/day", (d / "log.lammps").read_text(errors="replace")) \
            if (d / "log.lammps").exists() else []
        base = case.split("_")[0]
        rec = out["cases"].setdefault(liq, {}).setdefault(base, {"ns_day": [], "processes": 0})
        rec["processes"] += 1
        if perf:
            rec["ns_day"].append(float(perf[-1]))
    for liq, cases in out["cases"].items():
        for case, rec in cases.items():
            rec["aggregate_ns_day"] = float(sum(rec["ns_day"])) if rec["ns_day"] else None
            rec["complete"] = len(rec["ns_day"]) == rec["processes"]
    return out
