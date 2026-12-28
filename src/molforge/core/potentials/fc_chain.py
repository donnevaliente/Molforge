"""fairchem models (UMA) in LAMMPS through fairchem-lammps' ``lmp_fc``, one input per stage (ADR-0050 step A3).

``lmp_fc`` (fairchem-lammps 0.4.0, GPL-2.0: MolForge runs it, never imports it) reads one LAMMPS input, runs every line
that does not start with ``run``, then adds ``fix ext_fc all external pf/callback 1 1`` (the model's forces and energy)
and runs the ``run`` lines. Read from its source (the 0.4.0 wheel, 2026-12-19) and tried on this PC's LAMMPS:

- a protocol's stages cannot share one input: each stage is its own input, and the state passes by restart file;
- a stage's state is written by its run (``run N every N "write_restart ..."``): a ``write_restart`` line after the
  run would execute before it, and an ``unfix`` after the run would remove the integrator before the run starts;
- ``minimize`` would execute before the fix exists, with no forces at all: a minimisation stage runs instead through
  fairchem's ASE calculator (MolForge's ``ase_worker``: FIRE, positions only) on the same node, in the same job;
- the fix's energy is not part of LAMMPS's ``pe`` (lmp_fc never sets ``fix_modify energy yes``): each stage reads it
  as ``f_ext_fc`` through a variable and names that column PotEng (``thermo_modify colname``), TotEng = KinEng + PotEng,
  so logs read back as usual;
- the virial is set only when the box changes, so the pressure is printed in NPT stages only;
- elements are found from the type masses (within 0.1 u of ASE's): the data file keeps true masses.

The job runs ``fc_run.py`` (MolForge's, stdlib only), which runs the steps in order and fails the job on a non-zero exit,
a Python traceback in lmp_fc's output (fairchem issue #2384: an exception in the force callback leaves LAMMPS running
on stale forces with exit status 0), a missing restart, or a potential energy that never changes.
"""
from __future__ import annotations

import json
import re
import shutil
from dataclasses import asdict, dataclass
from pathlib import Path, PurePosixPath

from .library import PotentialError

HERE = Path(__file__).parent
CONFIG_NAME = "molforge_fc"                 # molforge_fc.yaml, lmp_fc's -cn
CHAIN_JSON = "fc_chain.json"
DRIVER = "fc_run.py"
EV_PER_KCAL_MOL = 0.0433641                 # stages' force tolerances are in kcal/mol/Å (stages.UNIT_FACTORS)

# fairchem-core 2.27.0 InferenceSettings for MolForge's two precisions (ADR-0050 ⚑ c: FP32 for the validation runs,
# TF32 for production once an NVE run in TF32 conserves energy). Merged experts (one composition, task, charge and spin
# per run, as in MD), no torch.compile, no UMA Nitro (it serves uma-s-1p2p1 on A100-class GPUs only; fairchem's "md"
# modes turn it on). auto_add_default_untrained_tasks off: MolForge never asks for a property the task was not
# trained on, so an untrained stress cannot slip into a run. Activation checkpointing (fairchem's own default, "will
# dramatically decrease the memory footprint especially for large number of atoms (i.e. 10k+) at a slight cost to
# inference speed") is automatic unless a run asks for it on or off: on above AUTO_CKPT_MAX_ATOMS. UMA-S 1.2.1 in TF32
# on an A100-40GB (ADR-0050 A6, water): without it 10.0 katom-step/s at 1,536 atoms and 10.8 at 3,072, out of memory at
# 4,608 and 6,144; with it a flat 2.9 katom-step/s from 1,536 to 24,576 atoms (2026-12-20/22).
PRECISIONS = {
    "fp32": {"tf32": False},
    "tf32": {"tf32": True},
}
_COMMON = {"merge_mole": True, "compile": False, "internal_graph_gen_version": 2,
           "external_graph_gen": False, "auto_add_default_untrained_tasks": False}
STAGE_KINDS = ("minimize", "nvt", "npt", "nve")
AUTO_CKPT_MAX_ATOMS = 3072        # the largest box measured to run without activation checkpointing (A100-40GB)


class FcChainError(PotentialError):
    """A protocol that cannot be run as lmp_fc stages."""


@dataclass
class FcOptions:
    """What the model is told about the system: its task, total charge and spin multiplicity (``omol``; other tasks
    take neither), the precision and the device."""
    task: str
    charge: int = 0
    spin: int = 1
    precision: str = "fp32"
    device: str = "cuda"
    # fairchem's backend: None lets fairchem choose (on an NVIDIA GPU with Triton, its fast GPU kernels for UMA-S);
    # "general" works everywhere (this PC: Windows has no Triton). Recorded in the job either way.
    execution_mode: str | None = None
    # fairchem's activation checkpointing: much less GPU memory for large boxes, about 3.5x slower (see _COMMON);
    # None: automatic, decided from the box's atoms when the job is written (resolve_checkpointing)
    activation_checkpointing: bool | None = None


def options_for(pot, task: str | None = None, charge: int = 0, spin: int = 1, precision: str = "tf32",
                device: str = "cuda", execution_mode: str | None = None,
                activation_checkpointing: bool | None = None) -> FcOptions:
    """The task (default: the checkpoint's only one, else ``omol``), charge and spin checked as for a local run
    (``ase_run.fairchem_options``); tasks other than ``omol`` run at charge 0 and spin 0, as fairchem's do."""
    from .ase_run import fairchem_options
    o = fairchem_options(pot, {"task": task, "charge": charge, "spin": spin}, "single", {})
    if precision not in PRECISIONS:
        raise FcChainError(f"precision {precision!r}: one of {', '.join(PRECISIONS)}")
    if "forces" not in trained(pot, o["task"]):
        raise FcChainError(f"{pot.name}'s {o['task']} task has no trained forces")
    if o["task"] != "omol":
        o["charge"], o["spin"] = 0, 0
    return FcOptions(o["task"], o["charge"], o["spin"], precision, device, execution_mode,
                     None if activation_checkpointing is None else bool(activation_checkpointing))


def data_atoms(data: Path) -> int:
    """The atom count in a LAMMPS data file's header."""
    with open(data, encoding="utf-8", errors="replace") as f:
        for _ in range(40):
            m = re.match(r"\s*(\d+)\s+atoms\s*$", f.readline())
            if m:
                return int(m.group(1))
    raise FcChainError(f"{Path(data).name}: no atom count in its header")


def resolve_checkpointing(opts: FcOptions | None, data: Path, say=None) -> FcOptions | None:
    """Automatic activation checkpointing (``None``) made definite for this box: on above AUTO_CKPT_MAX_ATOMS."""
    if opts is None or opts.activation_checkpointing is not None:
        return opts
    n = data_atoms(data)
    on = n > AUTO_CKPT_MAX_ATOMS
    if say:
        say(f"activation checkpointing {'on' if on else 'off'} (automatic: {n:,} atoms; on above "
            f"{AUTO_CKPT_MAX_ATOMS:,}, the largest box measured to fit an A100-40GB without it)")
    from dataclasses import replace
    return replace(opts, activation_checkpointing=on)


def trained(pot, task: str) -> list[str]:
    from .kinds import Fairchem
    return Fairchem.trained(pot, task)


def config_text(opts: FcOptions, checkpoint: str) -> str:
    """lmp_fc's Hydra config, written by MolForge: the local checkpoint (never a download; fairchem's docs warn against
    configs from elsewhere, since Hydra instantiates ``_target_``), the task, charge and spin always given (0.4.0's
    packaged config defaults ``spin: 0``, fairchem issue #2242)."""
    s = {**_COMMON, **PRECISIONS[opts.precision],
         "activation_checkpointing": bool(getattr(opts, "activation_checkpointing", False))}
    if opts.execution_mode:
        s["execution_mode"] = opts.execution_mode
    lines = ["# lmp_fc config written by MolForge (ADR-0050 step A3)",
             "predict_unit:",
             "  _target_: fairchem.core.units.mlip_unit.load_predict_unit",
             f"  path: {json.dumps(checkpoint)}",
             f"  device: {opts.device}",
             "  inference_settings:",
             "    _target_: fairchem.core.units.mlip_unit.api.inference.InferenceSettings",
             *[f"    {k}: {json.dumps(v)}" for k, v in s.items()],
             'lmp_in: "stage.in"',
             f"task_name: {opts.task}",
             f"charge: {int(opts.charge)}",
             f"spin: {int(opts.spin)}"]
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------- stages
_FINAL_RAW = ["write_data final.data nocoeff"]
_AFTER_RUN = ("unfix", "undump")


def _code(lines: list[str]) -> list[str]:
    return [re.sub(r"\s+", " ", ln.split("#", 1)[0]).strip() for ln in lines if ln.split("#", 1)[0].strip()]


def _thermo(keywords: str, npt: bool) -> tuple[str, str]:
    out = []
    for k in keywords.split():
        if k == "pe":
            out.append("v_fc_pe")
        elif k == "etotal":
            out.append("v_fc_etotal")
        elif k == "press" and not npt:
            continue                       # no virial without a box change (lmp_fc): a kinetic-only pressure misleads
        else:
            out.append(k)
    if "v_fc_pe" not in out:
        out.insert(1, "v_fc_pe")
    return " ".join(out), "thermo_modify   colname v_fc_pe PotEng colname v_fc_etotal TotEng format float %.6f flush yes"


def steps(protocol_text: str, ctx: dict, data_name: str, stress_trained: bool) -> list[dict]:
    """The protocol as lmp_fc steps: ``{"name", "kind": "minimize"|"md", ...}``, an MD step with its input text."""
    from ..protocol.script import Protocol, Settings
    from ..protocol.stages import RawBlock
    p = Protocol.from_script(protocol_text, ctx)
    if not isinstance(p.settings, Settings):
        raise FcChainError("the protocol's settings block was edited by hand, so MolForge cannot write it as lmp_fc "
                           "stages; restore it (Protocol › Reset settings) or keep the edit out of that block")
    st_set: Settings = p.settings
    head = [ln for ln in st_set.styles if ln.split()[0] in ("units", "atom_style", "boundary", "dimension")]
    if not any(ln.split()[0] == "units" for ln in head) or "metal" not in " ".join(head):
        raise FcChainError("an lmp_fc stage runs in metal units; this protocol's settings are not")
    out: list[dict] = []
    blocks = list(p.blocks)
    final = False
    for b in blocks:
        if isinstance(b, RawBlock):
            if _code(b.text.split("\n")) == _FINAL_RAW:
                final = True
                continue
            raise FcChainError("the protocol has a raw LAMMPS block, which cannot be split into lmp_fc stages (every "
                               "line but `run` would execute before the model's forces exist): " +
                               " / ".join(_code(b.text.split("\n"))[:3]))
        if not b.enabled:
            continue
        if b.kind not in STAGE_KINDS:
            raise FcChainError(f"stage {b.id} ({b.title}) cannot run under lmp_fc yet: a UMA protocol takes "
                               f"{', '.join(STAGE_KINDS)} stages (ADR-0050 step A3)")
        if b.kind == "npt" and not stress_trained:
            raise FcChainError(f"stage {b.id} is NPT, but the model's task has no trained stress: run NVT at a "
                               "density from elsewhere (experiment, or a GAFF2 NPT run of the same system) and record "
                               "its source (ADR-0050 ⚑ b, 2026-12-19)")
        if b.kind == "minimize":
            out.append({"name": b.id, "kind": "minimize", "title": b.name,
                        "fmax_eV_A": float(b.params["ftol"]) * EV_PER_KCAL_MOL, "steps": int(b.params["maxiter"])})
            continue
        out.append({"name": b.id, "kind": "md", "title": b.name, "stage": b})
    if not any(s["kind"] == "md" for s in out):
        raise FcChainError("the protocol has no MD stage to run under lmp_fc")
    prev_data, prev_restart, velocities = data_name, None, False
    for k, s in enumerate(out):
        if s["kind"] == "minimize":
            if prev_restart is not None:
                raise FcChainError(f"stage {s['name']} minimises after an MD stage; under lmp_fc a minimisation "
                                   "can only come before the MD stages")
            s["data_in"], s["data_out"] = prev_data, f"data.{s['name']}"
            prev_data = s["data_out"]
            continue
        b = s.pop("stage")
        body = b.body(ctx)
        runs = [i for i, ln in enumerate(body) if ln.startswith("run")]
        if len(runs) != 1:
            raise FcChainError(f"stage {b.id} has {len(runs)} run lines; an lmp_fc stage has one")
        after = _code(body[runs[0] + 1:])
        if any(ln.split()[0] not in _AFTER_RUN for ln in after):
            raise FcChainError(f"stage {b.id} has commands after its run, which lmp_fc would execute first")
        last = k == len(out) - 1
        restart = f"restart.{s['name']}"
        writes = [f'"write_restart {restart}"'] + (['"write_data final.data nocoeff"'] if last and final else [])
        thermo, colname = _thermo(st_set.thermo_keywords, b.kind == "npt")
        lines = [f"# MolForge stage {b.id}: {b.kind} \"{b.name}\", run by lmp_fc (ADR-0050 step A3); the model's forces",
                 "# come from fix ext_fc, which lmp_fc adds after every line but the run",
                 *head,
                 (f"read_data       {prev_data}" if prev_restart is None else f"read_restart    {prev_restart}"),
                 f"log             log.{s['name']}.lammps",
                 "variable        fc_pe equal f_ext_fc",
                 "variable        fc_etotal equal ke+v_fc_pe",
                 f"thermo_style    custom {thermo}", colname]
        if not velocities:
            lines += [f"variable T_init equal {st_set.T_init!r}       # K",
                      f"velocity        all create ${{T_init}} {st_set.seed} mom yes rot yes dist gaussian"]
            velocities = True
        lines += body[:runs[0]]
        lines.append(f"run             ${{{b.id}_steps}} every ${{{b.id}_steps}} " + " ".join(writes))
        s.update(input=f"stage.{s['name']}.in", text="\n".join(lines) + "\n", log=f"log.{s['name']}.lammps",
                 restart=restart, npt=b.kind == "npt")
        prev_restart = restart
    return out


def type_elements(include_text: str) -> list[str]:
    """The element of each atom type, from the include's ``# Types: 1=O 2=H`` line (``mlip.write_lammps``)."""
    m = re.search(r"^# Types: (.+?);", include_text, re.M)
    if not m:
        raise FcChainError("the potential include has no '# Types:' line; rewrite it from the Force Field page")
    return [t.split("=", 1)[1] for t in m.group(1).split()]


def write(folder: Path, protocol_text: str, ctx: dict, data: Path, include: Path, checkpoint, pot,
          opts: FcOptions) -> dict[str, Path]:
    """The job's lmp_fc files in ``folder``: a config, one input per MD stage, the chain the driver reads, the driver,
    and (for a minimisation) MolForge's ASE worker. Returns them by name; the data file and include travel as before.
    ``checkpoint``: the model file as the job sees it (on a cluster, the one copy under the job area,
    :func:`cluster_checkpoint`); the driver checks its sha256 before the first step."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    sts = steps(protocol_text, ctx, data.name, "stress" in trained(pot, opts.task))
    files: dict[str, Path] = {}

    def put(name: str, text: str) -> None:
        (folder / name).write_text(text, encoding="utf-8", newline="\n")
        files[name] = folder / name
    put(f"{CONFIG_NAME}.yaml", config_text(opts, str(checkpoint)))
    for s in sts:
        if s["kind"] == "md":
            put(s["input"], s.pop("text"))
    chain = {"molforge": "ADR-0050 step A3", "config": CONFIG_NAME, "lmp_fc": "lmp_fc", "options": asdict(opts),
             "checkpoint": str(checkpoint), "checkpoint_sha256": pot.sha256, "potential": pot.name,
             "type_elements": type_elements(include.read_text(encoding="utf-8")), "steps": sts}
    put(CHAIN_JSON, json.dumps(chain, indent=1))
    shutil.copy2(HERE / "fc_run.py", folder / DRIVER)
    files[DRIVER] = folder / DRIVER
    if any(s["kind"] == "minimize" for s in sts):
        shutil.copy2(HERE / "ase_worker.py", folder / "ase_worker.py")
        files["ase_worker.py"] = folder / "ase_worker.py"
    return files


def run_command(python: str = "python") -> str:
    """The job's command: the driver, in the fairchem environment's Python (``-I``: nothing from the job folder is
    imported by accident)."""
    return f"{python} -I {DRIVER} {CHAIN_JSON}"


def potential_of_files(pf):
    """The fairchem potential a protocol's files run on (``workflow.ProjectFiles`` or a job's files by name), or
    None when its include is not a fairchem one."""
    from . import library
    from .kinds import LMP_FC_MARK
    inc = pf.params if hasattr(pf, "params") else next((p for p in pf.values() if p.name.endswith(".potential.in")),
                                                      None)
    if inc is None or not Path(inc).exists():
        return None
    text = Path(inc).read_text(encoding="utf-8")
    if LMP_FC_MARK not in text:
        return None
    m = re.search(r"sha256 ([0-9a-f]{64})", text.splitlines()[0])
    pot = library.get(m.group(1), missing_ok=True) if m else None
    if pot is None:
        raise FcChainError(f"{Path(inc).name} names a fairchem potential that is not in this PC's Potential Manager")
    return pot


CHECKPOINTS = "checkpoints"


def cluster_checkpoint(profile, sha256: str) -> PurePosixPath:
    """Where a cluster keeps a model checkpoint: one copy under the job area, named by its sha256, uploaded once
    (``molforge submit-bundle`` or ``molforge cluster upload-checkpoint``) instead of with every bundle."""
    if not profile.workdir:
        raise FcChainError(f"cluster {profile.alias} has no job area set (its profile's working directory)")
    return PurePosixPath(profile.workdir) / CHECKPOINTS / f"{sha256}.pt"


def upload_checkpoint(session, profile, pot, log=None) -> tuple[PurePosixPath, bool]:
    """Put ``pot``'s checkpoint in the cluster's one copy, over the person's own sign-in, unless a file of the same
    size is there already (the job checks the full sha256 before it starts). Written under a temporary name and
    renamed, so a job never reads half a file. Returns (the path, whether it was uploaded)."""
    import shlex
    say = log or (lambda m: None)
    local = pot.path("file")
    dest = cluster_checkpoint(profile, pot.sha256)
    size = local.stat().st_size
    r = session.run(f"stat -c %s {shlex.quote(str(dest))} 2>/dev/null || true")
    if r.stdout.strip() == str(size):
        say(f"{pot.name}: already on {profile.alias} ({dest})")
        return dest, False
    say(f"{pot.name}: uploading {size / 1e6:.0f} MB to {profile.alias}:{dest}")
    session.makedirs(dest.parent)
    part = dest.with_name(dest.name + ".part")
    session.put(local, part)
    r = session.run(f"mv -f {shlex.quote(str(part))} {shlex.quote(str(dest))}")
    if r.exit_status:
        raise FcChainError(f"could not put the checkpoint in place on {profile.alias}: {r.stderr.strip()[-300:]}")
    return dest, True


def checkpoint_commands(profile, sha256: str, local: Path) -> list[str]:
    """The commands that put the checkpoint ``local`` on the cluster by hand (scp; the README shows them)."""
    from ..remote.bundle import _q, ssh_target
    so, co, target = ssh_target(profile)
    dest = cluster_checkpoint(profile, sha256)
    return [f"ssh {so} {target} \"mkdir -p {dest.parent}\"".replace("ssh  ", "ssh "),
            f"scp {co} {_q(local)} {target}:{dest}".replace("scp  ", "scp ")]


def prepare(project, files: dict[str, Path], input_file: str, opts: FcOptions | None, gpus: int,
            profile=None) -> dict | None:
    """A job's files as a fairchem job, or None when its potential is not a fairchem model: the chain's files (written
    under the project's cache), the command, a provenance record and README notes. With ``profile`` the job reads the
    cluster's one copy of the checkpoint (:func:`cluster_checkpoint`) and ``drop`` names the checkpoint, which then
    stays out of the bundle."""
    import hashlib
    pot = potential_of_files(files)
    if pot is None:
        return None
    inc = next(p for p in files.values() if p.name.endswith(".potential.in"))
    ckpt = files.get(pot.files["file"]) or inc.parent / pot.files["file"]
    if not ckpt.exists() and hasattr(pot, "path"):
        ckpt = pot.path("file")                       # the Potential Manager's copy (projects do not copy it)
    data = next((p for n, p in files.items() if n.startswith("data.")), None)
    if data is None:
        raise FcChainError("a fairchem job needs its data file")
    if not ckpt.exists():
        raise FcChainError(f"the checkpoint {pot.files['file']} is not in this PC's Potential Manager: import it again")
    opts = resolve_checkpointing(opts or options_for(pot), data)
    if opts.device == "cuda" and gpus < 1:
        raise FcChainError("the model runs on the GPU (device cuda): ask for one GPU in the job's resources")
    from .. import workflow as wf
    proto = files[input_file]
    key = hashlib.sha256(proto.read_bytes() + json.dumps(asdict(opts), sort_keys=True).encode()).hexdigest()[:16]
    folder = project.path(".molforge", "cache", "fc_chain", key)
    where = cluster_checkpoint(profile, pot.sha256) if profile is not None else ckpt.name
    out = write(folder, proto.read_text(encoding="utf-8"), wf.project_protocol_ctx(project), data, inc, where, pot,
                opts)
    chain = json.loads((folder / CHAIN_JSON).read_text(encoding="utf-8"))
    names = [f"{s['name']} ({'ASE minimisation' if s['kind'] == 'minimize' else 'lmp_fc'})" for s in chain["steps"]]
    record = {"potential": pot.name, "sha256": pot.sha256, "options": asdict(opts), "steps": names,
              "checkpoint": str(where), "fairchem_lammps": "lmp_fc, run as a separate program"}
    notes = ("fairchem model (ADR-0050 step A3)\n"
             f"  Model:      {pot.name} (sha256 {pot.sha256[:12]}), task {opts.task}, charge {opts.charge}, "
             f"spin {opts.spin}, {opts.precision.upper()}, {opts.device}"
             f"{', activation checkpointing' if opts.activation_checkpointing else ''}\n"
             f"  Steps:      {', '.join(names)}\n"
             "  Each MD stage is its own lmp_fc run (fc_run.py runs them in order): lmp_fc runs every line but `run`\n"
             "  before it adds the model's forces, so the stages cannot share one input. A stage fails the job on a\n"
             "  Python traceback, an unchanging potential energy or a missing restart. Results: log.lammps (the\n"
             "  stages joined), log.<stage>.lammps, fc_chain_result.json.")
    drop = []
    if profile is not None:
        drop = [n for n, p in files.items() if Path(p).name == ckpt.name]
        hand = "\n".join("    " + c for c in checkpoint_commands(profile, pot.sha256, ckpt.resolve()))
        notes += ("\n\n  The model checkpoint is not in this bundle. The job reads the cluster's one copy,\n"
                  f"    {where}\n"
                  "  and checks its sha256 before it starts. molforge submit-bundle (or Submit in the window) uploads\n"
                  "  it the first time; molforge cluster upload-checkpoint does it on its own. By hand:\n" + hand)
    return {"files": out, "command": run_command(), "record": record, "notes": notes, "options": opts,
            "drop": drop}
