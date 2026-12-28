"""MACE on the cluster, checked against this PC (user, 2026-11-25): the same model on the same box, a single point
through local ASE (float64) and through each cluster LAMMPS environment, energies and forces compared.

* :func:`test_box`: a small organic liquid (8 ethanol + 40 water, 192 atoms) packed by Packmol; the cell (about
  12.4 Å) is wider than twice MACE-OFF24's 6 Å cutoff, and the packed contacts give forces of a few eV/Å.
* :func:`reference`: the ASE single point, float64 (MACE's advice for single points), forces kept.
* :func:`export`: one job bundle per environment. The job converts the model on the node, with that
  environment's torch (``create_lammps_model --dtype float64``, ``--format=mliap`` for the ML-IAP route), then runs
  ``run 0`` and dumps the forces. The GPU flags are the MACE docs' for each route.
* :func:`compare`: on Import Results, the energy per atom and the largest and RMS force difference, against
  :data:`TOLERANCE`.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from ..model.system import System

TOLERANCE = {"energy_eV_per_atom": 1e-5, "force_max_eV_A": 1e-4}   # float64 on both sides
COUNTS = (("ethanol", "CCO", 8), ("water", "O", 40))
DENSITY = 0.95
EXPECTED_MIN = 10            # conversion (imports torch, compiles) + model load + run 0, per job
WALL_MIN = 30
ROUTE_FLAGS = {              # MACE docs: libtorch "-k on g 1 -sf kk"; ML-IAP adds "-pk kokkos newton on neigh half"
    "libtorch": ["-k", "on", "g", "1", "-sf", "kk"],
    "mliap": ["-k", "on", "g", "1", "-sf", "kk", "-pk", "kokkos", "newton", "on", "neigh", "half"],
}


def test_box(seed: int = 20261125, workdir=None) -> System:
    from ..build.packmol import PackSpec, pack
    from ..build.rdkit_bridge import from_smiles
    specs = [PackSpec(from_smiles(smi, name), n) for name, smi, n in COUNTS]
    box = pack(specs, density_g_cm3=DENSITY, seed=seed, name="mace-validation", workdir=workdir).system
    box.name = "mace_validation"
    return box


def assign(system: System, pot) -> System:
    from ..ff.plugins.mlip import Potential as Plugin
    problems = [m for s, m in Plugin().assign(system, pot) if s == "error"]
    if problems:
        raise ValueError("; ".join(problems))
    return system


def reference(system: System, pot, folder: Path, device: str = "cuda") -> dict:
    """The local ASE single point (float64), written to ``folder/reference.json`` with the forces."""
    from . import ase_run
    folder = Path(folder)
    r = ase_run.run(system, pot, "single", device=device, dtype="float64", workdir=folder / "ase")
    full = json.loads((r.folder / "result.json").read_text(encoding="utf-8"))
    ref = {"energy_eV": r.energy_eV, "forces_eV_A": full["forces_eV_A"], "n_atoms": system.n_atoms,
           "symbols": system.symbols(), "engine": r.record["engine"], "device": device, "dtype": "float64",
           "potential": r.record["potential"], "seconds": r.seconds}
    (folder / "reference.json").write_text(json.dumps(ref), encoding="utf-8")
    return ref


def _route(env) -> str:
    from .kinds import Mace
    r = Mace.route_of(env.lammps)
    if r is None:
        raise ValueError(f"the cluster environment '{env.name}' has no MACE route (packages: "
                         f"{', '.join(env.lammps.packages) or 'unknown'})")
    return r


def job_inputs(system: System, pot, env, folder: Path, gpus: int = 1) -> tuple[dict, list[str], list[str], str]:
    """The job's files, its steps before LAMMPS (the model conversion), its accelerator flags, and the route."""
    from ..ff.plugins.mlip import write_lammps
    folder = Path(folder)
    route = _route(env)
    # both MACE routes run on KOKKOS on the GPU, which refuses a data file's type labels ("Label maps are currently
    # not supported with Kokkos", the user's first validation job, 2026-11-25); potential.in names the types
    w = write_lammps(system, pot, folder, build=env.lammps, build_label=f"the cluster environment '{env.name}'",
                     type_labels=False)
    head = [ln for ln in w["header"] if not ln.startswith("atom_style")]
    script = ["# MolForge MACE validation: one single point, energy and forces (compared with local ASE on import)",
              head[0], "atom_style      atomic", "atom_modify     map yes", "newton          on", *head[1:],
              "thermo_style    custom step pe", "thermo_modify   format float %20.12f",
              "dump            f all custom 1 forces.dump id type fx fy fz",
              "dump_modify     f sort id format float %22.14g",
              "run             0", 'print           "MOLFORGE_PE $(pe:%.12f)"', ""]
    (folder / "in.validate").write_text("\n".join(script), encoding="utf-8", newline="\n")
    model = next(iter(pot.files.values()))
    heads = [h for h in (pot.extra or {}).get("heads", []) if h]
    conv = (f"python -m mace.cli.create_lammps_model {model} --dtype float64"
            + (" --format=mliap" if route == "mliap" else "") + (f" --head {heads[-1]}" if len(heads) > 1 else "")
            + " < /dev/null > convert.log 2>&1")
    files = {"in.validate": folder / "in.validate", w["data"].name: w["data"], w["include"].name: w["include"],
             **{p.name: p for p in w["files"]}}
    return files, [conv], (ROUTE_FLAGS[route] if gpus else []), route


def export(project, profile, env_names: list[str], pot, account: str, partition: str = "", log=None,
           device: str = "cuda") -> dict:
    """The reference (once) and one bundle per environment. Returns the reference and the bundles."""
    from ..remote import bundle
    from ..remote.scheduler import Resources
    say = log or (lambda m: None)
    if not account:
        raise ValueError("name the allocation the validation is charged to")
    # one folder per potential: two potentials validated in one project keep their own reference (and box files)
    base = project.path("validation", "mace", pot.sha256[:12])
    base.mkdir(parents=True, exist_ok=True)
    system = assign(test_box(workdir=base / "packmol"), pot)
    ref = reference(system, pot, base, device)
    say(f"local ASE: {ref['energy_eV']:.6f} eV for {ref['n_atoms']} atoms ({ref['seconds']:.1f} s, {device}, float64)")
    part = partition or profile.gpu_partition()
    out = []
    for name in env_names:
        env = profile.env(name)
        folder = base / f"inputs_{name}"
        files, pre, flags, route = job_inputs(system, pot, env, folder)
        res = Resources(partition=part, nodes=1, ntasks=1, cpus_per_task=16, gpus=1, walltime_min=WALL_MIN,
                        account=account, env=name)
        su = profile.su(EXPECTED_MIN / 60, 16, 1)
        cap = profile.su(WALL_MIN / 60, 16, 1)
        est = (f"about {su:.1f} SU (1 GPU with 16 cores for about {EXPECTED_MIN} min at "
               f"{profile.su_per_gpu_hour:g} SU per GPU hour; the {WALL_MIN}-min limit caps it at {cap:.0f} SU)"
               if su is not None else None)
        notes = (f"MACE validation, route {route} in the environment '{name}'. The job first converts the model on the "
                 f"GPU node (convert.log), then runs one single point (log.lammps, forces.dump). Import Results "
                 f"compares them with the local ASE reference ({ref['energy_eV']:.6f} eV, {ref['n_atoms']} atoms).")
        rec = {"mace_validation": {"reference": (base / "reference.json").relative_to(project.root).as_posix(),
                                   "route": route, "env": name, "tolerance": TOLERANCE,
                                   "potential": ref["potential"], "n_atoms": ref["n_atoms"],
                                   "local_energy_eV": ref["energy_eV"]}}
        slug = re.sub(r"[^A-Za-z0-9]+", "-", pot.name).strip("-")[:40]
        b = bundle.export(project, files, profile, res, f"mace-validate-{name}-{slug}", input_file="in.validate", log=log,
                          estimate=est, su=su, notes=notes, record=rec, pre_commands=pre, flags=flags)
        out.append({"env": name, "route": route, "bundle": b, "su": su, "cap": cap})
        say(f"{name} ({route}): bundle {b.job.id} at {b.folder}")
    return {"reference": ref, "bundles": out, "folder": base}


# --------------------------------------------------------------------------- comparison (on Import Results)
def read_dump_forces(path: Path) -> tuple[np.ndarray, np.ndarray]:
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.startswith("ITEM: ATOMS"))
    cols = lines[i].split()[2:]
    rows = np.array([[float(x) for x in ln.split()] for ln in lines[i + 1:] if ln.strip()])
    ids = rows[:, cols.index("id")].astype(int)
    f = rows[:, [cols.index("fx"), cols.index("fy"), cols.index("fz")]]
    order = np.argsort(ids)
    return ids[order], f[order]


def compare(dest: Path, rec: dict) -> dict:
    """The cluster run in ``dest`` against the local reference that ``rec`` names (project-relative)."""
    dest = Path(dest)
    root = dest.parent.parent
    ref = json.loads((root / rec["reference"]).read_text(encoding="utf-8"))
    text = (dest / "log.lammps").read_text(encoding="utf-8", errors="replace")
    m = re.findall(r"^MOLFORGE_PE\s+(\S+)", text, re.M)
    if not m:
        raise ValueError("log.lammps has no MOLFORGE_PE line: the single point did not finish")
    e = float(m[-1])
    ids, f = read_dump_forces(dest / "forces.dump")
    fr = np.asarray(ref["forces_eV_A"], float)
    if len(ids) != len(fr):
        raise ValueError(f"forces.dump has {len(ids)} atoms, the reference {len(fr)}")
    d = f - fr
    n = ref["n_atoms"]
    out = {"route": rec.get("route"), "env": rec.get("env"), "n_atoms": n,
           "energy_lammps_eV": e, "energy_ase_eV": ref["energy_eV"], "energy_diff_eV": e - ref["energy_eV"],
           "energy_diff_eV_per_atom": (e - ref["energy_eV"]) / n,
           "force_max_diff_eV_A": float(np.abs(d).max()), "force_rms_diff_eV_A": float(np.sqrt((d ** 2).mean())),
           "force_max_eV_A": float(np.abs(fr).max()), "tolerance": rec.get("tolerance", TOLERANCE)}
    tol = out["tolerance"]
    out["passed"] = bool(abs(out["energy_diff_eV_per_atom"]) <= tol["energy_eV_per_atom"]
                         and out["force_max_diff_eV_A"] <= tol["force_max_eV_A"])
    conv = dest / "convert.log"
    if conv.exists():
        out["convert_log_tail"] = conv.read_text(encoding="utf-8", errors="replace")[-600:]
    (dest / "mace_validation.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def verdict(res: dict) -> str:
    return (f"{'PASSED' if res['passed'] else 'FAILED'} ({res['route']}, {res['env']}): energy differs by "
            f"{res['energy_diff_eV_per_atom']:.2e} eV/atom, forces by at most {res['force_max_diff_eV_A']:.2e} eV/Å "
            f"(RMS {res['force_rms_diff_eV_A']:.2e}; largest force {res['force_max_eV_A']:.2f} eV/Å)")
