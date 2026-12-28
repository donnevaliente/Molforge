"""CP2K job bundles as project jobs (ADR-0045 §2–4): the same bundle folder, ``submit.sh``, ``.molforge_jobid`` and
exit marker as a LAMMPS bundle, so ``molforge submit-bundle``, ``jobs --bundles`` and ``fetch`` handle them, and Import
Results reads the CP2K outputs into a report (``dft_report.json``). MolForge makes no connection here.

A job holds one or more CP2K runs, one after another: a single structure, or for a binding energy the complex, the
slab and the molecule. The ``charges`` task (ADR-0046) fits periodic REPEAT charges and reports them by atom and
element. Each run is ``<name>.inp`` with its own CP2K project name, so their files do not collide.
"""
from __future__ import annotations

import json
import re
import shutil
import tempfile
import zipfile
from pathlib import Path, PurePosixPath

import numpy as np

from . import common, cp2k

JOB = """#!/bin/bash
{header}
# MolForge CP2K job (ADR-0045). The set-up lines come from the bundle's --setup.
cd "${{{submit_dir}:-$PWD}}"
molforge_start=$(date +%s)
trap 'echo 143 > .molforge_exit; echo "failed: terminated by the scheduler (wall time or cancel)" > .molforge_status; exit 143' TERM
echo running > .molforge_status
export OMP_NUM_THREADS=1
{setup}
{find}
if [ -z "$CP2K" ]; then
    echo 127 > .molforge_exit; echo "failed: no cp2k executable after the set-up lines" > .molforge_status; exit 127
fi
{{ echo "exe: $CP2K"; echo "host: $(hostname)"; module list 2>&1; echo "CP2K_DATA_DIR: ${{CP2K_DATA_DIR:-}}"
  for f in BASIS_MOLOPT GTH_POTENTIALS dftd3.dat; do
      [ -n "${{CP2K_DATA_DIR:-}}" ] && [ -f "$CP2K_DATA_DIR/$f" ] && sha256sum "$CP2K_DATA_DIR/$f"
  done; }} > molforge_cp2k_env.txt 2>&1
rc=0
for inp in {inputs}; do
    echo "$(date +%H:%M:%S) $inp" >> molforge_progress.txt
    {launch} "$CP2K" -i "$inp" -o "${{inp%.inp}}.out" || {{ rc=$?; break; }}
done
# the parameter files CP2K actually read: its output names the data folder (CP2K_DATA_DIR is often unset)
d=$(grep -h -m1 "Data directory path" *.out 2>/dev/null | head -1 | awk '{{print $NF}}')
if [ -n "$d" ]; then
    {{ echo "data directory (from the output): $d"
      for f in BASIS_MOLOPT GTH_POTENTIALS dftd3.dat; do [ -f "$d/$f" ] && sha256sum "$d/$f"; done; }} >> molforge_cp2k_env.txt 2>&1
fi
echo $(( $(date +%s) - molforge_start )) > .molforge_elapsed
echo "$rc" > .molforge_exit
if [ "$rc" -eq 0 ]; then echo completed > .molforge_status; else echo "failed: exit code $rc" > .molforge_status; fi
exit $rc
"""


LAUNCHERS = ("srun", "mpirun", "none")


def _launch(profile, res, launcher: str | None = None) -> str:
    """How CP2K is started: ``srun`` (SLURM's own), ``mpirun -np N`` (the MPI's own), ``none`` (the command itself
    starts its processes, as some container wrappers do), or any other command line given as is."""
    launcher = launcher or ("srun" if profile.scheduler == "slurm" else "mpirun")
    if launcher == "srun":
        return "srun"
    if launcher == "mpirun":
        return f"mpirun -np {res.ntasks}"
    if launcher == "none":
        return ""
    return launcher


def _readme(profile, job_id: str, title: str, res, cmds: dict, root: Path, rdir: str, script: str, su: float,
            runs: list[dict], setup: list[str], launch: str = "srun", exe: str | None = None) -> str:
    lines = "\n".join(f"    {r['input']:<20} {r['task']:<7} {r['n_atoms']} atoms, k-points {r['kpoints']}" for r in runs)
    return f"""MolForge CP2K bundle (ADR-0045)
================================

Job:      {job_id}   ({title})
Cluster:  {profile.alias}   ({profile.user}@{profile.host}, {profile.scheduler.upper()})
Request:  partition {res.partition or '(cluster default)'}, 1 node, {res.ntasks} MPI tasks, wall time {res.walltime_min} min
Account:  {res.account}
SUs:      at most {su:.1f} ({res.ntasks} cores x the {res.walltime_min} min asked for); no measured CP2K speed yet,
          the first run measures it
Set-up:   {'; '.join(setup)}
Launch:   {launch or '(the command itself)'} {exe or 'cp2k.psmp / cp2k.popt / cp2k'}
Runs in:  {rdir}

CP2K runs, one after another:
{lines}

MolForge does not connect to the cluster for this job unless you ask it to. Either

    molforge submit-bundle {cmds['project']} {job_id}
    molforge jobs {cmds['project']} --bundles
    molforge fetch {cmds['project']} {job_id}

or by hand:

    {cmds['mkdir']}
    {cmds['upload']}
    {cmds['submit']}
    {cmds['sync']}
    molforge import-results {cmds['project']} {job_id}

Import Results reads every CP2K output into dft_report.json: energies, forces, stress, convergence, and for a
relaxation the final structure against the starting one.

Files
-----
{script:<20}the job script
submit.sh            submits it once and writes the job number to .molforge_jobid
*.inp                the CP2K inputs (MolForge wrote them; edit before submitting if you need to)
structure_*.extxyz   the starting structures
dft_plan.json        what MolForge asked for, read back at import

The basis set, pseudopotentials and D3 parameters are CP2K's own (BASIS_MOLOPT, GTH_POTENTIALS, dftd3.dat in its
data folder); the job records their checksums in molforge_cp2k_env.txt.
"""


def export(project, parts: list[tuple[str, object]], task: str, profile, res, setup: list[str],
           cfg: cp2k.Settings | None = None, title: str | None = None, log=None, launcher: str | None = None,
           exe: str | None = None, relax_first: bool = False) -> dict:
    """Write a CP2K bundle as a project job. ``parts``: (name, ASE atoms) per CP2K run: one for ``energy``,
    ``relax`` or ``cell``; for ``binding`` three, named complex, slab and molecule (single points).
    ``relax_first`` (``cell`` only): relax the positions in the given cell first, then the cell from there, in
    the same job (a structure whose positions are far from a minimum, such as an X-ray file's riding hydrogens,
    would otherwise drive the cell with forces that have nothing to do with the lattice). ``setup``: the
    shell lines that make CP2K available on the cluster (for example ``module load cp2k/2024.1``). ``launcher``:
    see ``_launch``; ``exe``: the CP2K command (default: the first of cp2k.psmp, cp2k.popt, cp2k on PATH)."""
    from ..remote import allocations
    from ..remote import bundle as rb
    from ..remote.scheduler import backend, require_account
    say = log or (lambda m: None)
    require_account(res, "CP2K bundle")
    if not setup:
        raise ValueError("give the line(s) that make CP2K available on the cluster, for example "
                         "\"module load cp2k/2024.1\" (MolForge cannot look this up without connecting)")
    if not profile.workdir:
        raise ValueError(f"profile {profile.alias} has no remote work directory; set it in the cluster form")
    if task == "binding":
        if [n for n, _ in parts] != ["complex", "slab", "molecule"]:
            raise ValueError("a binding energy needs three structures: complex, slab and molecule")
        run_task = "energy"
    elif task == "frames":                            # single points on MD frames, one after another
        if not parts or not all(n.startswith("frame_") for n, _ in parts):
            raise ValueError("frames: one or more structures named frame_NNNN")
        run_task = "energy"
    else:
        if len(parts) != 1:
            raise ValueError(f"task {task}: one structure")
        run_task = task
    if relax_first and task != "cell":
        raise ValueError("relax first: only before a cell relaxation (--task cell)")
    if relax_first:
        parts = [("relax", parts[0][1]), (parts[0][0], parts[0][1])]
    cfg = cfg or cp2k.Settings()
    be = backend(profile.scheduler)
    title = title or f"cp2k_{task}"
    runs = []
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        files = {}
        for k, (name, at) in enumerate(parts):
            inp = f"{name}.inp"
            t = "relax" if relax_first and k == 0 else run_task
            src = "relax-1.restart" if relax_first and k == 1 else None
            (td / inp).write_text(cp2k.write_input(at, t, cfg, project=name, positions_from=src), encoding="utf-8",
                                  newline="\n")
            st = f"structure_{name}.extxyz"
            from ase.io import write
            write(str(td / st), at, format="extxyz")
            files[inp], files[st] = td / inp, td / st
            runs.append({"name": name, "input": inp, "task": t, "n_atoms": len(at),
                         **({"positions_from": src} if src else {}),
                         "kpoints": "x".join(map(str, cp2k.mesh_for(at, cfg))),
                         "cell": np.asarray(at.cell, float).tolist(), "formula": at.get_chemical_formula()})
        plan = {"code": "cp2k", "task": task, "settings": cfg.to_dict(), "runs": runs, "setup": list(setup),
                "title": title, "launch": _launch(profile, res, launcher), "exe": exe}
        (td / "dft_plan.json").write_text(json.dumps(plan, indent=1), encoding="utf-8")
        files["dft_plan.json"] = td / "dft_plan.json"
        header = "\n".join(be.qm_header(f"{project.name}-{title}"[:64], res))
        script = JOB.format(header=header, submit_dir=be.workdir_var or "PWD", setup="\n".join(setup),
                            inputs=" ".join(r["input"] for r in runs), launch=_launch(profile, res, launcher),
                            find=(f"CP2K={exe}" if exe else
                                  "CP2K=$(command -v cp2k.psmp || command -v cp2k.popt || command -v cp2k || true)"))
        (td / be.script_name).write_text(script, encoding="utf-8", newline="\n")
        files[be.script_name] = td / be.script_name
        job = project.stage_job(title, files, backend=profile.scheduler)
    rdir = str(PurePosixPath(profile.workdir) / job.id)
    root = project.root.resolve()
    folder = root / "bundles" / job.id
    folder.mkdir(parents=True, exist_ok=True)
    (root / "results").mkdir(exist_ok=True)
    for f in sorted(job.dir.iterdir()):
        if f.is_file():
            shutil.copy2(f, folder / f.name)
    lines, queue = be.bundle_submit()
    (folder / "submit.sh").write_text(rb.SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue, submit_exe=be.submit_exe)
                                      .replace("log.lammps", "molforge_progress.txt"), encoding="utf-8", newline="\n")
    cmds = rb.commands(profile, job.id, folder, root / "results", rdir)
    cmds["project"] = rb._q(root)
    su = res.ntasks * res.walltime_min / 60.0
    allocations.record(job.id, res.account, round(su, 2), f"CP2K {task}: {title}")
    (folder / "README.txt").write_text(_readme(profile, job.id, title, res, cmds, root, rdir, be.script_name, su,
                                               runs, list(setup), plan["launch"], exe),
                                       encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    zp = root / "bundles" / f"{job.id}.zip"
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(folder.iterdir()):
            z.write(f, f"{job.id}/{f.name}")
    prov = {"bundle": True, "resources": res.__dict__, "cluster": profile.alias, "dft": plan}
    job.update("exported", f"CP2K bundle for {profile.alias}", profile=profile.alias, host=profile.host,
               remote_dir=rdir, command=cmds["submit"], provenance=prov)
    say(f"job {job.id}: CP2K bundle written to {folder}; at most {su:.1f} SU on {res.account}")
    return {"job": job.id, "folder": folder, "zip": zp, "remote_dir": rdir, "su": su, "runs": runs}


def analyse(dest: Path, plan: dict) -> dict:
    """Read every CP2K output of a returned job into ``dft_report.json`` (beside the outputs) and return it."""
    dest = Path(dest)
    report = {"code": "cp2k", "task": plan["task"], "settings": plan.get("settings"), "runs": {}, "warnings": []}
    env = dest / "molforge_cp2k_env.txt"
    if env.exists():
        report["environment"] = env.read_text(encoding="utf-8", errors="replace")[:4000]
    for r in plan["runs"]:
        out = dest / (Path(r["input"]).stem + ".out")
        if not out.exists():
            report["runs"][r["name"]] = {"missing": out.name}
            report["warnings"].append(f"{r['name']}: no {out.name} (the job ended before this run)")
            continue
        d = cp2k.read_output(out)
        if d["version"] is None and d["energy_eV"] is None:          # CP2K never got going: say why if we can
            report["warnings"].append(f"{r['name']}: " + startup_failure(dest, out))
        if d["scf_not_converged"]:
            report["warnings"].append(f"{r['name']}: the SCF did not converge {d['scf_not_converged']} time(s)")
        if d["abort"]:
            report["warnings"].append(f"{r['name']}: CP2K stopped: {d['abort']}")
        if r["task"] in ("relax", "cell"):
            if d["optimisation_max_steps"]:
                report["warnings"].append(f"{r['name']}: the optimisation stopped at its step limit, not converged")
            fin = cp2k.final_structure(dest, r["name"])
            if fin is not None:
                d["final_cell"] = np.asarray(fin.cell, float).tolist()
                d["lattice"] = common.compare_lattices(np.asarray(fin.cell, float), np.asarray(r["cell"], float))
                from ase.io import write
                write(str(dest / f"final_{r['name']}.extxyz"), fin, format="extxyz")
        if len(d.get("energies_eV") or []) > 200:      # a long optimisation: its first and last 100 energies
            d["energies_eV"] = d["energies_eV"][:100] + d["energies_eV"][-100:]
        report["runs"][r["name"]] = d
    if plan["task"] == "frames":                      # DFT energies and forces for a MACE fine-tune (ADR-0027)
        from ase.calculators.singlepoint import SinglePointCalculator
        from ase.io import read
        frames = []
        for r in plan["runs"]:
            d = report["runs"].get(r["name"]) or {}
            st = dest / f"structure_{r['name']}.extxyz"
            if d.get("energy_eV") is None or d.get("forces_eV_A") is None or not st.exists():
                continue
            at = read(str(st))
            at.calc = SinglePointCalculator(at, energy=d["energy_eV"], forces=np.asarray(d["forces_eV_A"], float))
            frames.append(at)
        if frames:
            n = common.write_training_frames(frames, dest / "dft_frames.extxyz")
            report["frames"] = {"written": n, "of": len(plan["runs"]), "file": "dft_frames.extxyz",
                                "note": "REF_energy (eV) and REF_forces (eV/Å), MACE's keys"}
    if plan["task"] == "charges":                     # periodic REPEAT/RESP charges (ADR-0046)
        r0 = plan["runs"][0]
        d = report["runs"].get(r0["name"]) or {}
        q = d.get("resp")
        if not q:
            report["warnings"].append(f"{r0['name']}: no RESP charges in the output")
        else:
            if len(q["charges"]) != r0["n_atoms"]:
                report["warnings"].append(f"{r0['name']}: {len(q['charges'])} charges for {r0['n_atoms']} atoms")
            by_el: dict = {}
            for el, c in zip(q["symbols"], q["charges"]):
                by_el.setdefault(el, []).append(c)
            report["charges"] = {
                **q, "settings": (plan.get("settings") or {}).get("resp"),
                "by_element": {el: {"n": len(v), "mean": float(np.mean(v)), "min": float(min(v)),
                                    "max": float(max(v))} for el, v in sorted(by_el.items())},
                "note": ("charges fitted by CP2K's RESP module to the periodic PBE electrostatic potential; "
                         "REPEAT functional (Campañá 2009) unless the settings say otherwise. RRMS as Campañá's "
                         "eq 17: sqrt(sum (V_QM - V_q)^2 / sum V_QM^2) over the fit points")}
    if plan["task"] == "binding":
        e = {k: (report["runs"].get(k) or {}).get("energy_eV") for k in ("complex", "slab", "molecule")}
        if all(v is not None for v in e.values()):
            b = common.Binding(e["complex"], e["slab"], e["molecule"])
            report["binding"] = {"energy_eV": b.energy_eV, "energy_kcal_mol": b.energy_kcal,
                                 "note": "E(complex) − E(slab) − E(molecule), each in the same cell; no counterpoise"}
    (dest / "dft_report.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    return report


def startup_failure(dest: Path, out: Path) -> str:
    """Why a CP2K run wrote nothing (or no banner), from the scheduler's output: the signatures seen on clusters."""
    from ..remote.bundle import scheduler_outputs
    tail = ""
    for f in scheduler_outputs(dest):
        tail += f.read_text(encoding="utf-8", errors="replace")
    head = f"{out.name} is {'empty' if out.stat().st_size == 0 else 'without a CP2K banner'}: CP2K stopped before it began. "
    if "MPI_INIT" in tail or "MPI_Init" in tail:
        why = ("Every process crashed while starting MPI (MPI_INIT). The launcher and the MPI of this CP2K build do "
               "not match: a container's CP2K usually needs its own launch command (see `module help` for the "
               "module), and a native build needs the launcher its MPI expects. Re-export with --launcher.")
        if "Mounting image" in tail:
            why = "This CP2K runs in a container (the job mounted an image). " + why
        return head + why
    if re.search(r"command not found|No such file or directory", tail):
        return head + "The scheduler output reports a missing command or file: " + _last(tail)
    return head + ("The scheduler output ends: " + _last(tail) if tail else "There is no scheduler output.")


def _last(text: str, n: int = 4) -> str:
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    return " | ".join(lines[-n:])


def summary_lines(report: dict) -> list[str]:
    """The report in a few lines, for the terminal and the Jobs page."""
    out = []
    items = list(report["runs"].items())
    if len(items) > 6:                                # many frames: the first three, then a count
        done = sum(1 for _, d in items if d.get("energy_eV") is not None)
        out.append(f"{len(items)} runs, {done} with an energy; the first three:")
        items = items[:3]
    for name, d in items:
        if "missing" in d:
            out.append(f"{name}: no output")
            continue
        s = f"{name}: E = {d['energy_eV']:.6f} eV" if d.get("energy_eV") is not None else f"{name}: no energy"
        if d.get("max_force_eV_A") is not None:
            s += f", largest force {d['max_force_eV_A']:.4f} eV/Å"
        if d.get("pressure_GPa") is not None:
            s += f", pressure {d['pressure_GPa']:.3f} GPa"
        out.append(s)
        lat = d.get("lattice")
        if lat:
            out.append("  lattice vs start: " + ", ".join(
                f"{k} {v['value']:.4f} ({v['diff_pct']:+.2f} %)" for k, v in lat.items() if k in ("a", "b", "c", "volume")))
    if report.get("frames"):
        f = report["frames"]
        out.append(f"frames: {f['written']} of {f['of']} written to {f['file']} with DFT energies and forces")
    if report.get("charges"):
        c = report["charges"]
        out.append(f"charges: {len(c['charges'])} atoms, total {c['total']:+.4f} e, RRMS "
                   + (f"{c['rrms']:.4f}" if c.get("rrms") is not None else "not printed")
                   + (f", {c['points']} fit points" if c.get("points") else ""))
        out.append("  by element: " + ", ".join(f"{el} {v['mean']:+.3f} ({v['min']:+.3f} to {v['max']:+.3f}, "
                                                 f"n {v['n']})" for el, v in c["by_element"].items()))
    if report.get("binding"):
        b = report["binding"]
        out.append(f"binding energy: {b['energy_eV']:.4f} eV ({b['energy_kcal_mol']:.2f} kcal/mol)")
    out += [f"warning: {w}" for w in report.get("warnings", [])]
    return out
