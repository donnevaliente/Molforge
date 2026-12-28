"""The NCMC detailed-balance gate (ADR-0049) as cluster jobs (user 2026-12-17: four independent chains of 125
attempts, 8 cores each, so this PC stays free).

The box is prepared here (RESP charges, packing, minimisation and equilibration, which need AmberTools and ORCA) and
pickled with the templates, the network's ``ncmc.TypeSet`` (retyping by label: no AmberTools on the cluster) and the
settings. Each chain's job unpacks MolForge's own source (shipped with the bundle, so the cluster runs exactly this
version), warms the box up with its own seed, runs its attempts and writes ``ncmc_run/ncmc.json`` (and
``ncmc_progress.json`` every 10 attempts, so a job stopped at its wall time still leaves its attempts). The jobs need
a LAMMPS environment with the Python module and EXTRA-MOLECULE (``dihedral_style fourier``), numpy, scipy and RDKit:
the build helper's ``python-cpu`` route. ``combine`` pools the chains' attempts into ``ncmc.balance_stats``.

The pickle is MolForge's own file, read only by the job MolForge wrote for it, with the same source.
"""
from __future__ import annotations

import json
import pickle
import zipfile
from dataclasses import fields, replace
from pathlib import Path

from . import ncmc

INPUT = "ncmc_input.pkl"
SOURCE = "molforge_src.zip"
CHAIN_PY = "run_ncmc_chain.py"
END_IN = "in.ncmc_end"
SKIP_DIRS = {"gui", "render", "__pycache__"}

CHAIN_SCRIPT = '''"""One chain of the NCMC detailed-balance gate (written by MolForge, ncmc_gate.py)."""
import pickle
import sys
from pathlib import Path

from molforge.core.react import ncmc

chain, threads = int(sys.argv[1]), int(sys.argv[2])
inp = pickle.loads(Path("{input}").read_bytes())
ns = inp["settings"]
ns.seed = inp["seeds"][chain - 1]


def say(msg):
    print(msg, flush=True)


say(f"chain {{chain}}: {{ns.attempts}} attempts, seed {{ns.seed}}, {{threads}} threads")
out = ncmc.run_ncmc(inp["box"], inp["templates"], inp["typeset"], "ncmc_run", ns, log=say, accel="omp",
                    threads=threads)
st = out.stats()
say(f"chain {{chain}} done: {{st['accepted']}} of {{len(out.attempts)}} accepted, wall {{out.wall_s:.0f}} s")
'''


class GateError(ValueError):
    pass


def source_zip(dest: Path) -> Path:
    """MolForge's package (no GUI or rendering) as a zip, unpacked by each job."""
    pkg = Path(__file__).resolve().parents[2]                  # .../molforge
    dest = Path(dest)
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(pkg.rglob("*")):
            rel = f.relative_to(pkg.parent)
            if f.is_dir() or SKIP_DIRS & set(rel.parts[1:]) or f.suffix in (".pyc", ".pyo"):
                continue
            z.write(f, rel.as_posix())
    return dest


def write_input(path: Path, box, templates, typeset: ncmc.TypeSet, settings: ncmc.NCMCSettings, seeds: list[int],
                record: dict | None = None) -> Path:
    if not isinstance(typeset, ncmc.TypeSet):
        raise GateError("the cluster retypes by label: pass the network's ncmc.TypeSet, not the NetworkFF")
    data = {"box": box, "templates": templates, "typeset": typeset, "settings": settings, "seeds": list(seeds),
            "record": record or {}}
    Path(path).write_bytes(pickle.dumps(data, protocol=pickle.HIGHEST_PROTOCOL))
    return Path(path)


def projected_hours(settings: ncmc.NCMCSettings, ms_per_step: float, ms_callback: float) -> float:
    """One chain's wall hours: the warm-up and segments at ``ms_per_step`` (LAMMPS on the job's cores), the
    protocols at ``ms_per_step + ms_callback`` (the worker's switched terms, one Python thread, every step)."""
    md = settings.warmup_steps + settings.attempts * settings.segment_steps
    prot = settings.attempts * settings.protocol_steps
    return (md * ms_per_step + prot * (ms_per_step + ms_callback)) / 3.6e6


def export_chains(project, box, templates, typeset: ncmc.TypeSet, settings: ncmc.NCMCSettings, profile, env: str,
                  account: str, chains: int = 4, cores: int = 8, walltime_h: float = 6.0, partition: str = "single",
                  base_seed: int = 2027, estimate: str = "", record: dict | None = None, log=None) -> list:
    """One bundle per chain (``remote.bundle.export``): the chain runs before the job's LAMMPS step, which only prints
    that it ended. Seeds: ``base_seed + 1000 * k``. Returns the bundles."""
    import tempfile

    from ..remote import bundle as rb
    from ..remote.scheduler import Resources
    say = log or (lambda m: None)
    if cores not in (1, 2, 4, 8, 16):
        raise GateError("cores per chain: 1, 2, 4, 8 or 16")
    e = profile.env(env)
    if e.name != env:
        raise GateError(f"profile {profile.alias} has no LAMMPS environment '{env}': write its kit with molforge cluster "
                        "env-build --route python-cpu --accelerator none")
    if e.planned:            # the chains failed in seconds when submitted before the build (2026-12-17)
        raise GateError(f"the environment '{env}' is planned, not built: build it with its kit and import its probe "
                        f"(molforge cluster env-import {profile.alias} ...) before exporting the chains")
    if e.python and (not e.python.get("lammps_lib") or not (e.python.get("lammps_lib_styles") or {}).get(
            "dihedral fourier")):
        raise GateError(f"the probe of '{env}' found no working LAMMPS library with dihedral_style fourier in its Python "
                        "environment (EXTRA-MOLECULE)")
    seeds = [base_seed + 1000 * k for k in range(1, chains + 1)]
    out = []
    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        write_input(d / INPUT, box, templates, typeset, settings, seeds, record)
        source_zip(d / SOURCE)
        (d / CHAIN_PY).write_text(CHAIN_SCRIPT.format(input=INPUT), encoding="utf-8", newline="\n")
        (d / END_IN).write_text('# MolForge NCMC gate: the chain ran before this step (chain.out); this only checks\n'
                                '# that the job\'s LAMMPS starts.\nprint "NCMC chain finished"\n', encoding="ascii",
                                newline="\n")
        files = {n: d / n for n in (INPUT, SOURCE, CHAIN_PY, END_IN)}
        su = profile.su(walltime_h, cores)
        for k in range(1, chains + 1):
            res = Resources(partition=partition, ntasks=1, cpus_per_task=cores, walltime_min=int(walltime_h * 60),
                            account=account, env=env)
            pre = ['python -c "import zipfile; zipfile.ZipFile(\'molforge_src.zip\').extractall(\'mfsrc\')"',
                   f'env PYTHONPATH="$PWD/mfsrc" MOLFORGE_OFFLINE=1 MOLFORGE_LAMMPS="$(command -v lmp)" '
                   f'python {CHAIN_PY} {k} {cores} > chain.out 2>&1']
            notes = (f"NCMC detailed-balance gate (ADR-0049), chain {k} of {chains}: {settings.attempts} attempts, "
                     f"{settings.protocol_steps * settings.timestep / 1000:g} ps switch, seed {seeds[k - 1]}. "
                     f"{estimate}")
            b = rb.export(project, files, profile, res, f"ncmc-gate-chain{k}", input_file=END_IN, log=say,
                          estimate=estimate or None, su=su, notes=notes, pre_commands=pre, flags=[],
                          record={"ncmc_gate": {"chain": k, "chains": chains, "seed": seeds[k - 1],
                                                "settings": json.loads(json.dumps(settings.__dict__)),
                                                **(record or {})}})
            out.append(b)
    return out


def load_attempts(path: Path) -> list[ncmc.Attempt]:
    names = {f.name for f in fields(ncmc.Attempt)}
    rows = json.loads(Path(path).read_text(encoding="utf-8")).get("attempts", [])
    return [ncmc.Attempt(**{k: v for k, v in r.items() if k in names}) for r in rows]


def combine(folders: list[Path], T: float, block: int = 10) -> dict:
    """The chains' attempts pooled (``ncmc_run/ncmc.json``, else the progress file of a chain stopped early) and the
    gate's statistics over all of them."""
    per, pooled = [], []
    for f in folders:
        f = Path(f)
        src = next((p for p in (f / "ncmc_run" / "ncmc.json", f / "ncmc_run" / "ncmc_progress.json") if p.exists()),
                   None)
        if src is None:
            per.append({"folder": f.name, "attempts": 0, "source": None})
            continue
        at = load_attempts(src)
        doc = json.loads(src.read_text(encoding="utf-8"))
        per.append({"folder": f.name, "source": src.name, "attempts": len(at),
                    "accepted": sum(a.accepted for a in at), "notes": doc.get("notes", []),
                    "wall_s": doc.get("wall_s")})
        pooled += at
    if not pooled:
        raise GateError("no attempts in any chain's results")
    return {"chains": per, "attempts": len(pooled), "stats": ncmc.balance_stats(pooled, T, block),
            "check_start_max": max(abs(a.check_start) for a in pooled),
            "check_end_max": max((abs(a.check_end) for a in pooled if a.check_end is not None), default=None)}


def with_chain_settings(settings: ncmc.NCMCSettings, attempts: int, warmup_steps: int) -> ncmc.NCMCSettings:
    return replace(settings, attempts=attempts, warmup_steps=warmup_steps)
