"""Fine-tuning a MACE foundation model on the project's QM data (Phase 5.4; docs/phase5.md).

Three steps, each its own function:

1. ``build_training_set``: QM results (``core.qm.result.QMResult``: imported outputs, labelling runs over structures
   sampled from MD or cut from networks, the Si/B path files) to ``train.xyz``, ``valid.xyz`` and ``test.xyz`` in
   MACE's extended XYZ convention (``REF_energy`` in eV, ``REF_forces`` in eV/Å). It refuses what would make a
   wrong model: frames at different levels of theory, charged or open-shell frames (MACE's foundation models have no
   charge input), frames without forces. Duplicate geometries are dropped. Frames of one source file (the steps of
   one optimisation are correlated) go to one split only.
2. ``export_bundle``: a job bundle with one GPU job per seed, each running ``mace_run_train`` in the cluster profile's
   MACE environment from the foundation model (copied into the bundle: compute nodes often cannot download). It
   names its allocation and projects its SUs from the wall time (the request's upper bound).
3. ``import_bundle``: each seed's model into the Potential Manager (the foundation's licence carried over: a
   fine-tune of an ASL model is an ASL model), its logged test errors, and the same errors recomputed here on
   ``test.xyz`` with this PC's MACE, as MACE defines them (RMSE of E per atom in meV, RMSE of F in meV/Å, relative
   F RMSE in %).

Flags are those of ``mace_run_train`` as read from mace-torch 0.3.17's argument parser (the cluster kit pins
0.3.16); each job records the versions it ran with.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import re
import shutil
import subprocess
from dataclasses import asdict, dataclass, field
from pathlib import Path, PurePosixPath

import numpy as np

from ..qm.result import BOHR, HARTREE_EV, QMResult

# ORCA keywords that say what to compute or print, not the level: left out when frames are compared by level
_NOT_LEVEL = {"opt", "tightopt", "verytightopt", "looseopt", "freq", "numfreq", "engrad", "numgrad", "neb-ts",
              "neb", "scan", "chelpg", "hirshfeld", "mulliken", "loewdin", "tightscf", "verytightscf", "normalscf",
              "loosescf", "sp", "printbasis", "largeprint", "miniprint", "nopop", "keepdens", "irc"}


class FineTuneError(ValueError):
    pass


def level_of(r: QMResult) -> str:
    """The level of theory of a result, comparable across its job kinds (an ORCA 'Opt Freq' and an 'EnGrad' at the
    same method and basis agree)."""
    if r.program.startswith("Gaussian"):
        return r.method.split(" (")[0].upper()
    return " ".join(sorted(t for t in r.method.split() if t.lower() not in _NOT_LEVEL)).upper()


@dataclass
class TrainingSet:
    folder: Path
    counts: dict                       # split -> frames
    elements: list[str]
    level: str
    sources: dict                      # split -> source files
    skipped: dict = field(default_factory=dict)
    sha256: str = ""

    def summary(self) -> str:
        return (f"{sum(self.counts.values())} frames ({', '.join(f'{k} {v}' for k, v in self.counts.items())}) at "
                f"{self.level}; elements {', '.join(self.elements)}"
                + ("; skipped " + ", ".join(f"{v} {k}" for k, v in self.skipped.items() if v) if any(
                    self.skipped.values()) else ""))


def _source_name(r: QMResult) -> str:
    """A result's file with its folder: labelling runs write many ``s012/job.out``."""
    p = Path(r.path)
    return f"{p.parent.name}/{p.name}" if p.parent.name else p.name


def _frame_lines(r: QMResult, k: int) -> list[str]:
    s = r.steps[k]
    f = -s.gradient * HARTREE_EV / BOHR
    head = (f"Properties=species:S:1:pos:R:3:REF_forces:R:3 REF_energy={s.energy * HARTREE_EV:.10f} "
            f'config_type=Default source="{_source_name(r)}#{k}" pbc="F F F"')
    rows = [f"{sym:2s} {x[0]:16.10f} {x[1]:16.10f} {x[2]:16.10f} {g[0]:16.10f} {g[1]:16.10f} {g[2]:16.10f}"
            for sym, x, g in zip(r.symbols, s.geometry, f, strict=True)]
    return [str(r.n_atoms), head, *rows]


def build_training_set(results: list[QMResult], folder: Path, valid: float = 0.1, test: float = 0.1,
                       seed: int = 20261128) -> TrainingSet:
    """Write ``train.xyz``, ``valid.xyz``, ``test.xyz`` and ``manifest.json`` into ``folder``."""
    if not results:
        raise FineTuneError("no QM results to train on")
    levels = {}
    for r in results:
        levels.setdefault(level_of(r), []).append(_source_name(r))
    if len(levels) > 1:
        raise FineTuneError("the results are at different levels of theory; a model trained on a mix learns none of "
                            "them: " + "; ".join(f"{lv}: {', '.join(v[:3])}{'…' if len(v) > 3 else ''}"
                                                 for lv, v in levels.items()))
    bad = [Path(r.path).name for r in results if (r.charge or 0) != 0 or (r.multiplicity or 1) != 1]
    if bad:
        raise FineTuneError(f"charged or open-shell results ({', '.join(bad[:5])}): MACE's foundation models have no "
                            "charge or spin input; leave them out")
    skipped = {"without forces": 0, "duplicate geometries": 0}
    groups: dict[str, list[tuple[QMResult, int]]] = {}
    seen: set[str] = set()
    for r in results:
        for k, s in enumerate(r.steps):
            if s.energy is None or s.gradient is None:
                skipped["without forces"] += 1
                continue
            key = hashlib.sha1(("".join(r.symbols) + np.round(s.geometry, 6).tobytes().hex()).encode()).hexdigest()
            if key in seen:
                skipped["duplicate geometries"] += 1
                continue
            seen.add(key)
            groups.setdefault(str(Path(r.path).resolve()), []).append((r, k))
    frames = sum(len(v) for v in groups.values())
    if frames < 3:
        raise FineTuneError(f"{frames} frames with energies and forces: too few for a training, validation and "
                            "test set")
    rng = np.random.default_rng(seed)
    names = sorted(groups)
    rng.shuffle(names)
    split: dict[str, list] = {"test": [], "valid": [], "train": []}
    want = {"test": max(1, round(test * frames)), "valid": max(1, round(valid * frames))}
    if len(names) >= 3:                                   # whole sources per split: correlated frames stay together
        for n in names:
            dest = next((k for k in ("test", "valid") if sum(len(groups[x]) for x in split[k]) < want[k]
                         and len(split[k]) < len(names) - 2), "train")
            split[dest].append(n)
        frames_of = {k: [f for n in v for f in groups[n]] for k, v in split.items()}
        srcs = {k: [f"{Path(n).parent.name}/{Path(n).name}" for n in v] for k, v in split.items()}
    else:                                                  # one or two sources: frames are split one by one
        allf = [f for n in names for f in groups[n]]
        order = rng.permutation(len(allf))
        nt, nv = want["test"], want["valid"]
        frames_of = {"test": [allf[i] for i in order[:nt]], "valid": [allf[i] for i in order[nt:nt + nv]],
                     "train": [allf[i] for i in order[nt + nv:]]}
        srcs = {k: sorted({_source_name(r) for r, _ in v}) for k, v in frames_of.items()}
    if not frames_of["train"]:
        raise FineTuneError("nothing left for the training set: add results or lower the test and validation shares")
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    h = hashlib.sha256()
    for k in ("train", "valid", "test"):
        text = "\n".join(ln for r, i in frames_of[k] for ln in _frame_lines(r, i)) + "\n"
        (folder / f"{k}.xyz").write_text(text, encoding="ascii", newline="\n")
        h.update(text.encode())
    elements = sorted({s for r in results for s in r.symbols})
    ts = TrainingSet(folder, {k: len(frames_of[k]) for k in ("train", "valid", "test")}, elements,
                     next(iter(levels)), srcs, skipped, h.hexdigest())
    (folder / "manifest.json").write_text(json.dumps({**{k: v for k, v in asdict(ts).items() if k != "folder"},
                                                      "seed": seed, "valid": valid, "test": test,
                                                      "programs": sorted({r.program for r in results})}, indent=1),
                                          encoding="utf-8")
    return ts


# --------------------------------------------------------------------------- the fine-tune bundle
@dataclass
class FineTuneSpec:
    foundation: str                         # sha256 of a MACE potential in the library
    name: str = "finetune"
    seeds: list = field(default_factory=lambda: [1, 2, 3])
    max_epochs: int = 200
    batch_size: int = 8
    e0s: str = "estimated"                  # MACE's --E0s: estimated (least squares from the training set),
                                            # average, foundation, or a dict
    multihead: bool = False                 # needs a replay set for a non-Materials-Project foundation
    pt_train_file: str = ""                 # the replay set's path on the cluster (multihead only)
    lr: float | None = None                 # None: MACE's default
    default_dtype: str = "float64"

    def args(self, seed: int, data: str = "../data") -> list[str]:
        a = [f"--name={self.name}_seed{seed}", f"--seed={seed}", "--foundation_model=../foundation.model",
             f"--train_file={data}/train.xyz", f"--valid_file={data}/valid.xyz", f"--test_file={data}/test.xyz",
             "--energy_key=REF_energy", "--forces_key=REF_forces", f"--E0s={self.e0s}",
             f"--multiheads_finetuning={self.multihead}", "--device=cuda", f"--default_dtype={self.default_dtype}",
             f"--batch_size={self.batch_size}", f"--valid_batch_size={self.batch_size}",
             f"--max_num_epochs={self.max_epochs}", "--save_cpu"]
        if self.multihead:
            if not self.pt_train_file:
                raise FineTuneError("multihead fine-tuning needs the foundation's replay set (pt_train_file)")
            if self.e0s == "average":
                raise FineTuneError("MACE refuses E0s=average for multihead fine-tuning")
            a.append(f"--pt_train_file={self.pt_train_file}")
        if self.lr is not None:
            a.append(f"--lr={self.lr}")
        return a


JOB = """#!/bin/bash
# MolForge MACE fine-tune: {name}, seed {seed}
# mace_run_train from {foundation} on {frames} frames ({level}). MolForge reads the model and the log back.
{header}
cd "${{{submit_dir}:-$PWD}}"
if ! type module >/dev/null 2>&1; then
    [ -r /etc/profile ] && . /etc/profile
fi
{setup}
fail() {{ echo "$2" | tee train_error.txt; echo "$1" > .molforge_exit; exit "$1"; }}
command -v mace_run_train >/dev/null 2>&1 || fail 127 "mace_run_train is not on PATH after the set-up lines"
python -c "import mace, torch, importlib.metadata as m; print('mace-torch', m.version('mace-torch')); print('torch', torch.__version__, 'cuda', torch.cuda.is_available())" > molforge_env.txt 2>&1
echo running > .molforge_status
start=$(date +%s)
mace_run_train {args} > train.out 2>&1
rc=$?
echo $(( $(date +%s) - start )) > .molforge_elapsed
echo "$rc" > .molforge_exit
if [ "$rc" -eq 0 ]; then echo completed > .molforge_status; else echo "failed: see train.out" > .molforge_status; fi
exit $rc
"""


def export_bundle(project, ts: TrainingSet, spec: FineTuneSpec, profile, res, env: str = "", log=None) -> dict:
    """The fine-tune bundle in ``<project>/bundles/ft-<name>-<stamp>/``: ``data/``, ``foundation.model``, one folder
    and job script per seed, ``submit.sh`` (submits every seed), ``README.txt``. ``res.gpus`` defaults to 1."""
    from ..ff.qmbundle import _header
    from ..remote import allocations
    from ..remote import bundle as rb
    from ..remote.scheduler import Resources, backend, env_for, setup_lines
    from .library import get
    say = log or (lambda m: None)
    if not res.account:
        raise FineTuneError("name the allocation the fine-tune is charged to")
    if profile.su_per_gpu_hour is None:
        raise FineTuneError(f"profile {profile.alias} has no SU rate per GPU hour: set it in the cluster form so the "
                            "bundle can show its cost")
    pot = get(spec.foundation, missing_ok=True)
    if pot is None or pot.kind != "mace":
        raise FineTuneError("choose a MACE model from the Potential Manager as the foundation")
    for s in spec.seeds:
        spec.args(int(s))                                 # checks the multihead settings
    res = Resources(**{**asdict(res), "gpus": max(1, int(res.gpus or 1))})
    be = backend(profile.scheduler)
    slug = re.sub(r"[^A-Za-z0-9_.-]", "_", spec.name)[:40]
    bid = f"ft-{slug}-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    root = project.root.resolve()
    folder = root / "bundles" / bid
    (folder / "data").mkdir(parents=True)
    for k in ("train", "valid", "test"):
        shutil.copy2(ts.folder / f"{k}.xyz", folder / "data" / f"{k}.xyz")
    shutil.copy2(ts.folder / "manifest.json", folder / "data" / "manifest.json")
    model_file = pot.path(next(iter(pot.files)))
    shutil.copy2(model_file, folder / "foundation.model")
    env_obj = env_for(profile, Resources(env=env))
    setup = setup_lines(env_obj)
    frames = sum(ts.counts.values())
    for s in spec.seeds:
        d = folder / f"seed_{int(s)}"
        d.mkdir()
        header, submit_dir = _header(profile, res, f"{bid[:56]}-s{int(s)}")
        (d / be.script_name).write_text(JOB.format(
            name=spec.name, seed=int(s), foundation=pot.name, frames=frames, level=ts.level, header=header,
            submit_dir=submit_dir, setup="\n".join(setup) or "# (no set-up lines: mace_run_train must be on PATH)",
            args=" \\\n    ".join(spec.args(int(s)))), encoding="utf-8", newline="\n")
    from ..remote.guard import LOCK_SH
    lines, queue = be.bundle_submit()
    submit = ("#!/bin/bash\n# Submits one job per seed (MolForge fine-tune bundle). $1: the allocation (optional).\n"
              "set -e\ncd \"$(dirname \"$0\")\"\n"
              f"command -v {be.submit_exe} >/dev/null || {{ echo '{be.submit_exe} not found: run this on the "
              "cluster'; exit 1; }\n"
              + LOCK_SH +
              "for d in seed_*; do\n    if [ -s \"$d/.molforge_jobid\" ]; then echo \"$d: already submitted as job "
              "$(cat \"$d/.molforge_jobid\"); skipped\"; continue; fi\n    (\n    cd \"$d\"\n    "
              + lines.replace("\n", "\n    ")
              + "\n    echo \"$id\" > .molforge_jobid\n    echo \"Submitted $d as job $id\"\n    )\ndone\n"
              f"echo \"Check the queue:  {be.queue_command(profile.user)}\"\n")
    (folder / "submit.sh").write_text(submit, encoding="utf-8", newline="\n")
    hours = res.walltime_min / 60.0
    per_seed = hours * res.gpus * profile.su_per_gpu_hour
    cap = per_seed * len(spec.seeds)
    est = (f"at most {cap:.0f} SU ({len(spec.seeds)} seed(s) × {res.gpus} GPU × {res.walltime_min} min at "
           f"{profile.su_per_gpu_hour:g} SU per GPU hour; a job that ends sooner costs less)")
    rdir = str(PurePosixPath(profile.workdir) / bid)
    plan = {"id": bid, "spec": asdict(spec), "foundation": {"sha256": pot.sha256, "name": pot.name,
                                                            "licence": pot.licence, "restricted": pot.restricted},
            "training_set": {**{k: v for k, v in asdict(ts).items() if k != "folder"}},
            "cluster": profile.alias, "env": env, "remote_dir": rdir, "account": res.account, "gpus": res.gpus,
            "walltime_min": res.walltime_min, "projected_su": cap,
            "created": _dt.datetime.now().isoformat(timespec="seconds")}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1), encoding="utf-8")
    allocations.record(bid, res.account, cap, f"MACE fine-tune {spec.name}")
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    so, _co, target = rb.ssh_target(profile)
    cmds["tail"] = f'ssh {so} {target} "tail -n 5 {rdir}/seed_*/train.out"'.replace("  ", " ")
    cmds["done"] = f'ssh {so} {target} "cat {rdir}/seed_*/.molforge_exit"'.replace("  ", " ")
    readme = f"""MolForge MACE fine-tune bundle
==============================

Foundation:   {pot.name} ({pot.licence}{', use restricted' if pot.restricted else ''})
Training set: {ts.summary()}
Seeds:        {', '.join(str(s) for s in spec.seeds)} (one job each)
Request:      partition {res.partition or '(default)'}, {res.gpus} GPU, wall time {res.walltime_min} min per seed
Environment:  {env or '(the profile default)'}
{rb.charge_lines(profile, res, est)}

mace_run_train options (each seed's job script has them in full):
    {' '.join(a for a in spec.args(int(spec.seeds[0])) if not a.startswith(('--name', '--seed')))}

MolForge does not connect to the cluster. Run these yourself:

1. Upload:    {cmds['mkdir']}
              {cmds['upload']}
2. Submit:    {cmds['submit']}
3. Watch:     {cmds['queue']}
              {cmds['tail']}
              finished when every seed prints a number (0 = success): {cmds['done']}
4. Copy back: {cmds['sync']}
5. In MolForge: Force Field › Import Fine-Tuned Model…, or  molforge finetune import "{root}" {bid}
"""
    (folder / "README.txt").write_text(readme, encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    from .. import citations  # citations.bib: MACE, which this bundle trains
    citations.write_job(None, folder, f"the MolForge fine-tune bundle {bid}", citations.of(
        ("mace", "fine-tuning the MACE model (this bundle)"), ("mace_design", "fine-tuning the MACE model")))
    say(f"fine-tune bundle {bid} written; {est}")
    return {"id": bid, "folder": folder, "su": cap, "estimate": est, "commands": cmds}


# --------------------------------------------------------------------------- import
_ROW = re.compile(r"^\|\s*(\S+)\s*\|\s*([-\d.]+)\s*\|\s*([-\d.]+)\s*\|\s*([-\d.]+)\s*\|")


def logged_test_errors(text: str) -> dict | None:
    """The last 'Error-table on TEST' of a mace_run_train log: per config_type, RMSE E (meV/atom), RMSE F (meV/Å)
    and relative F RMSE (%)."""
    i = text.rfind("Error-table on TEST")
    if i < 0:
        return None
    out = {}
    for ln in text[i:].splitlines()[1:12]:
        m = _ROW.match(ln.strip())
        if m:
            out[m.group(1)] = {"rmse_e_mev_atom": float(m.group(2)), "rmse_f_mev_a": float(m.group(3)),
                               "rel_f_pct": float(m.group(4))}
    return out or None


EVAL = r"""
import json, sys
import numpy as np
from ase.io import read
from mace.calculators import MACECalculator
model, xyz, device = sys.argv[1], sys.argv[2], sys.argv[3]
calc = MACECalculator(model_paths=model, device=device, default_dtype="float64")
de, df, fr = [], [], []
for at in read(xyz, ":"):
    e_ref, f_ref = at.info["REF_energy"], at.arrays["REF_forces"]
    at.calc = calc
    de.append((at.get_potential_energy() - e_ref) / len(at))
    df.append(at.get_forces() - f_ref)
    fr.append(f_ref)
de, df, fr = np.array(de), np.concatenate(df), np.concatenate(fr)
rmse_f = float(np.sqrt(np.mean(df ** 2)))
print(json.dumps({"rmse_e_mev_atom": float(np.sqrt(np.mean(de ** 2))) * 1000, "rmse_f_mev_a": rmse_f * 1000,
                  "rel_f_pct": rmse_f / float(np.sqrt(np.mean(fr ** 2))) * 100, "frames": len(de)}))
"""


def evaluate_here(model: Path, xyz: Path, device: str = "cuda", timeout: float = 3600) -> dict:
    """The model's errors on ``xyz`` with this PC's MACE (float64), as MACE's PerAtomRMSE table defines them."""
    from .. import tools
    py = tools.mace().require()
    r = subprocess.run([str(py), "-I", "-c", EVAL, str(model), str(xyz), device], capture_output=True, encoding="utf-8", errors="replace",
                       timeout=timeout, env=tools.foreign_python_env())
    if r.returncode != 0:
        raise FineTuneError(f"MACE evaluation failed: {(r.stderr or r.stdout)[-600:]}")
    return json.loads([ln for ln in r.stdout.splitlines() if ln.startswith("{")][-1])


def _seed_model(d: Path, name: str) -> Path | None:
    for cand in (f"{name}_stagetwo.model", f"{name}.model"):
        p = d / cand
        if p.exists():
            return p
    found = sorted(p for p in d.glob("*.model") if "compiled" not in p.name and "foundation" not in p.name)
    return found[-1] if found else None


def import_bundle(project, bid: str, source: Path | None = None, device: str = "cuda", log=None) -> dict:
    """Read a finished fine-tune bundle copied back into ``results/<id>/`` (or from ``source``): per seed the model
    (added to the Potential Manager), its logged test errors and the same errors recomputed here."""
    from ..remote import allocations
    from ..remote.profile import ClusterProfile
    from .library import add
    say = log or (lambda m: None)
    plan = json.loads((project.root / "bundles" / bid / "plan.json").read_text(encoding="utf-8"))
    dest = project.path("results", bid)
    if source is not None and Path(source).resolve() != dest.resolve():
        shutil.copytree(source, dest, dirs_exist_ok=True)
    if (dest / bid).is_dir() and not any(dest.glob("seed_*")):
        for f in (dest / bid).iterdir():
            shutil.move(str(f), dest / f.name)
    test = dest / "data" / "test.xyz"
    if not test.exists():
        test = project.root / "bundles" / bid / "data" / "test.xyz"
    spec, fnd = plan["spec"], plan["foundation"]
    out = {"id": bid, "seeds": [], "problems": []}
    used = 0.0
    for s in spec["seeds"]:
        d = dest / f"seed_{int(s)}"
        name = f"{spec['name']}_seed{int(s)}"
        row = {"seed": int(s)}
        ex = d / ".molforge_exit"
        if not ex.exists() or ex.read_text().strip() != "0":
            row["problem"] = f"seed {s} did not finish: {(d / 'train_error.txt').read_text().strip() if (d / 'train_error.txt').exists() else 'no exit code 0'}"
            out["problems"].append(row["problem"])
            out["seeds"].append(row)
            continue
        model = _seed_model(d, name)
        logs = sorted(d.glob("logs/*.log")) + [d / "train.out"]
        logged = next((t for t in (logged_test_errors(p.read_text(errors="replace")) for p in logs if p.exists())
                       if t), None)
        if model is None:
            row["problem"] = f"seed {s}: no model file in {d}"
            out["problems"].append(row["problem"])
            out["seeds"].append(row)
            continue
        pot = add([model], "mace", name=name,
                  source=f"fine-tuned from {fnd['name']} ({fnd['sha256'][:12]}) by MolForge bundle {bid}",
                  licence=fnd["licence"], restricted=fnd["restricted"], accept=True,
                  trusted_why=f"trained by MolForge bundle {bid} from {fnd['name']}")
        row.update(model=str(model), potential=pot.sha256, logged=logged)
        try:
            row["here"] = evaluate_here(model, test, device)
        except Exception as e:
            row["problem"] = f"seed {s}: recomputing the test errors here failed: {e}"
            out["problems"].append(row["problem"])
        el = d / ".molforge_elapsed"
        if el.exists():
            used += float(el.read_text().split()[0]) / 3600.0
        out["seeds"].append(row)
        say(f"seed {s}: {pot.label()}; logged {logged}; here {row.get('here')}")
    if used:
        try:
            prof = ClusterProfile.load(plan["cluster"])
            allocations.set_actual(bid, used * plan["gpus"] * (prof.su_per_gpu_hour or 0))
        except Exception as e:
            out["problems"].append(f"actual SUs not recorded: {e}")
    (dest / "molforge_import.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def agree(logged: dict | None, here: dict | None) -> bool:
    """The recomputed errors agree with the logged table to its printed precision (one decimal, rounding allowed;
    the log's config_type rows are compared with the all-frame value when there is one row)."""
    if not logged or not here:
        return False
    row = next(iter(logged.values())) if len(logged) == 1 else logged.get("Default")
    if row is None:
        return False
    return all(abs(row[k] - here[k]) <= 0.051 + 1e-3 * abs(row[k]) for k in ("rmse_e_mev_atom", "rmse_f_mev_a"))
