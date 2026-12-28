"""Runs in the MACE environment (``tools.mace()``) or, for fairchem checkpoints, the fairchem environment
(``tools.fairchem()``); never imported by MolForge: ``python ase_worker.py job.json``.

Tasks:

- ``inspect``: a MACE model's atomic numbers, cutoff (``r_max``), dtype and class;
- ``run``: a single point, a relaxation (positions, or positions and cell) or short MD (NVT Langevin, NPT Berendsen) of
  an extended-XYZ structure with a MACE model or an EAM file, writing ``result.json``, the trajectory and a log.

Standalone on purpose: it imports only ASE, torch and mace or fairchem-core from its own environment.
"""
import json
import sys
import time
from pathlib import Path


def _calculator(job):
    kind, model = job["kind"], job["model"]
    if kind == "mace":
        from mace.calculators import MACECalculator
        return MACECalculator(model_paths=model, device=job.get("device", "cuda"),
                              default_dtype=job.get("dtype", "float64"))
    if kind == "fairchem":
        # fairchem-core 2.27.0 needs an inference mode: single_point (FP32, no TF32, any checkpoint and structure) or
        # single_point_fp64; the MD modes need UMA Nitro (uma-s-1p2p1 only) and TF32 (ADR-0050 question c)
        from fairchem.core.calculate.ase_calculator import FAIRChemCalculator
        from fairchem.core.units.mlip_unit import load_predict_unit
        mode = "single_point_fp64" if job.get("dtype") == "float64" else "single_point"
        if job.get("execution_mode"):          # fairchem's backend, when the caller names one (ADR-0050 A3)
            from dataclasses import replace

            from fairchem.core.units.mlip_unit.api.inference import NAME_TO_INFERENCE_SETTING
            mode = replace(NAME_TO_INFERENCE_SETTING[mode], execution_mode=job["execution_mode"])
        pu = load_predict_unit(model, inference_settings=mode, device=job.get("device", "cuda"))
        return FAIRChemCalculator(pu, task_name=job["fairchem"]["task"])
    if kind in ("eam", "eam/alloy", "eam/fs"):
        from ase.calculators.eam import EAM
        return EAM(potential=model, form={"eam": "eam", "eam/alloy": "alloy", "eam/fs": "fs"}[kind])
    raise SystemExit(f"no ASE route for {kind}")


def inspect_fairchem(job):
    """A fairchem checkpoint: its model and backbone, cutoff, element embedding size, force mode, its datasets (tasks)
    with the properties trained (its task config) and served (the predictor's, which adds untrained ones)."""
    import importlib.metadata as md

    import torch
    from fairchem.core.units.mlip_unit import load_predict_unit
    from omegaconf import OmegaConf
    ck = torch.load(job["model"], map_location="cpu", weights_only=False)

    def plain(x):
        return OmegaConf.to_container(x, resolve=True) if OmegaConf.is_config(x) else x
    mc = plain(ck.model_config)
    bb = plain(mc.get("backbone", {})) or {}
    trained = {}
    for t in plain(ck.tasks_config) or []:
        t = plain(t)
        for ds in t.get("datasets", []):
            trained.setdefault(ds, []).append(t.get("property"))
    pu = load_predict_unit(job["model"], inference_settings="single_point", device="cpu")
    served = {ds: [t.property for t in ts] for ds, ts in pu.dataset_to_tasks.items()}
    return {"model_id": mc.get("model_id"), "backbone": bb.get("model"), "cutoff": bb.get("cutoff"),
            "max_num_elements": bb.get("max_num_elements"), "direct_forces": bool(bb.get("direct_forces")),
            "datasets": sorted(served), "trained": trained, "served": served,
            "fairchem_core": md.version("fairchem-core"), "torch": torch.__version__}


def inspect(job):
    if job.get("kind") == "fairchem":
        return inspect_fairchem(job)
    import torch
    m = torch.load(job["model"], map_location="cpu", weights_only=False)
    z = [int(x) for x in m.atomic_numbers]
    dtype = str(next(m.parameters()).dtype).replace("torch.", "")
    return {"atomic_numbers": z, "r_max": float(m.r_max), "dtype": dtype, "model": type(m).__name__,
            "heads": list(getattr(m, "heads", []) or [])}


def run(job):
    import numpy as np
    from ase.io import read, write
    wd = Path(job["workdir"])
    atoms = read(job["structure"])
    if job.get("fairchem"):                    # the omol task's total charge and spin multiplicity
        atoms.info["charge"] = int(job["fairchem"]["charge"])
        atoms.info["spin"] = int(job["fairchem"]["spin"])
    atoms.calc = _calculator(job)
    task, p = job["task"], job.get("params", {})
    t0 = time.time()
    rows = []
    gpu = job.get("device", "cpu") == "cuda"
    if gpu:
        import torch
        torch.cuda.reset_peak_memory_stats()

    def snapshot(step):
        e = float(atoms.get_potential_energy())
        row = {"step": step, "energy_eV": e}
        if task == "md":
            row["temperature_K"] = float(atoms.get_temperature())
            row["volume_A3"] = float(atoms.get_volume()) if atoms.pbc.all() else None
        rows.append(row)

    traj = wd / "trajectory.extxyz"
    if traj.exists():
        traj.unlink()
    if task == "single":
        snapshot(0)
        write(traj, atoms)
    elif task == "relax":
        from ase.optimize import BFGS, FIRE
        target = atoms
        if p.get("cell"):
            from ase.filters import FrechetCellFilter
            target = FrechetCellFilter(atoms)
        opt = {"fire": FIRE, "bfgs": BFGS}[p.get("optimizer", "fire")](target, logfile=str(wd / "relax.log"))
        n = [0]

        def obs():
            snapshot(n[0])
            write(traj, atoms, append=True)
            n[0] += 1
        opt.attach(obs, interval=int(p.get("every", 1)))
        converged = bool(opt.run(fmax=float(p.get("fmax", 0.05)), steps=int(p.get("steps", 500))))
        rows[-1]["converged"] = converged
    elif task == "md":
        from ase import units
        from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
        T = float(p.get("T", 300.0))
        MaxwellBoltzmannDistribution(atoms, temperature_K=T, rng=np.random.default_rng(int(p.get("seed", 1234))))
        Stationary(atoms)
        dt = float(p.get("timestep_fs", 1.0)) * units.fs
        if p.get("ensemble", "nvt") == "nvt":
            from ase.md.langevin import Langevin
            dyn = Langevin(atoms, dt, temperature_K=T, friction=float(p.get("friction_per_fs", 0.01)) / units.fs,
                           logfile=str(wd / "md.log"), rng=np.random.default_rng(int(p.get("seed", 1234)) + 1))
        else:
            from ase.md.nptberendsen import NPTBerendsen
            dyn = NPTBerendsen(atoms, dt, temperature_K=T, pressure_au=float(p.get("P_bar", 1.0)) * units.bar,
                               taut=float(p.get("taut_fs", 100.0)) * units.fs,
                               taup=float(p.get("taup_fs", 1000.0)) * units.fs,
                               compressibility_au=float(p.get("compressibility_per_bar", 4.57e-5)) / units.bar,
                               logfile=str(wd / "md.log"))
        every = int(p.get("every", 10))
        n = [0]

        def obs():
            snapshot(n[0] * every)
            write(traj, atoms, append=True)
            n[0] += 1
        dyn.attach(obs, interval=every)
        dyn.run(int(p.get("steps", 1000)))
    else:
        raise SystemExit(f"unknown task {task}")
    forces = atoms.get_forces()
    out = {"task": task, "rows": rows, "seconds": round(time.time() - t0, 3), "n_atoms": len(atoms),
           "energy_eV": float(atoms.get_potential_energy()), "max_force_eV_A": float(np.abs(forces).max()),
           "forces_eV_A": forces.tolist()}
    if atoms.pbc.all():
        try:
            out["stress_eV_A3"] = [float(x) for x in atoms.get_stress()]
        except Exception as e:              # a calculator without stress
            out["stress_error"] = str(e)
        out["cell"] = atoms.cell.array.tolist()
    if gpu:
        import torch
        out["gpu_peak_MiB"] = round(torch.cuda.max_memory_allocated() / 2**20, 1)
    import importlib.metadata as md
    out["versions"] = {}
    for dist in ("torch", "ase", "mace-torch", "fairchem-core"):
        try:
            out["versions"][dist] = md.version(dist)
        except md.PackageNotFoundError:
            pass
    write(wd / "final.extxyz", atoms)
    return out


def main():
    job = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    res = {"inspect": inspect, "run": run}[job["action"]](job)
    Path(job["result"]).write_text(json.dumps(res), encoding="utf-8")


if __name__ == "__main__":
    main()
