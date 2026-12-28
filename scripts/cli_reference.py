"""Write the manual's command-line reference (docs/manual/11-command-line.md) from MolForge's own commands.

Each command's definition, usage line and option table come from the Typer app in molforge.cli, so they cannot drift
from the code. The examples and variations come from docs/manual-src/cli-notes.md, one section per command.

    .venv\\Scripts\\python.exe scripts\\cli_reference.py            write the chapter
    .venv\\Scripts\\python.exe scripts\\cli_reference.py --check    exit 1 if it is out of date or a command has no notes
"""
from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
CHAPTER = ROOT / "docs" / "manual" / "11-command-line.md"
NOTES = ROOT / "docs" / "manual-src" / "cli-notes.md"

# the chapter's sections, in order: (title, what they are for, the commands in them)
SECTIONS = [
    ("Set-up and plugins", "the programs MolForge runs, new projects, plugins",
     ["doctor", "tools status", "tools install", "tools install-pack", "new", "plugins list", "plugins enable",
      "plugins disable", "trusted", "report"]),
    ("Building systems", "molecules, crystals and surfaces, boxes, polymers and networks (Chapters 3, 5, 6)",
     ["slice", "import", "crystal", "cleave", "morphology", "stack", "carbon", "carbon-check", "polymer", "copolymer",
      "copolymer-check", "copolymer-check-bundle", "crosslink", "dioxaborolane-network",
      "import-cure", "adopt-final"]),
    ("Force fields and charges", "RESP on a cluster, the penalty audit, fitted terms, Si/B barriers, UFF 1-4 scaling (Chapter 4)",
     ["qm-bundle", "import-qm", "cellulose-qm-bundle", "cellulose-prepare", "carbon-qm-bundle", "carbon-charges", "cellulose-bond-fit", "cellulose-ring-bundle",
      "cellulose-ring-import", "audit", "fit-export", "fit-import", "fit-accept", "boron-fit-export", "boron-fit-import", "boron-fit-accept", "barriers-export",
      "barriers-import", "barriers-followup", "uff-scaling-check", "dft-bundle", "dft-score", "cellulose-charge-set", "potential-assign"]),
    ("Running jobs", "here, on a cluster, property protocols, and bringing the results back (Chapters 7, 8)",
     ["run", "property smoke", "property run", "property export", "jobs", "bundle", "submit", "submit-bundle", "fetch",
      "import-results", "withdraw-bundle", "clone"]),
    ("Clusters and their LAMMPS builds", "profiles and environments (§1.9, §8.5)",
     ["cluster add", "cluster detect", "cluster record", "cluster list", "cluster env-list", "cluster env-probe",
      "cluster env-import", "cluster env-survey", "cluster env-from-survey", "cluster env-default",
      "cluster env-build", "cluster upload-checkpoint", "cluster clean", "mace-validate"]),
    ("Analysis and citations", "density, saved pipelines, images and videos, scattering (Chapter 9), property modules, what to cite",
     ["analyze", "analyse", "render", "frames", "nve-drift", "xrd", "fibre", "debye", "sq", "sorption", "sorption-import", "sorption-continue", "sorption-sitemap", "water-mu", "water-mu-import", "water-uptake", "water-uptake-import", "water-uptake-continue", "gas-transport", "gas-transport-import", "gas-transport-arrhenius", "henry", "chi", "chi-check", "solvation", "solvation-export", "solvation-analyse", "property list", "property analyse", "property gas", "property check", "conservation", "cite"]),
    ("QM hand-off", "ORCA jobs, QM outputs, regions cut from MD structures",
     ["qm read", "qm region", "qm export", "qm import", "qm extxyz"]),
    ("MACE fine-tuning", "labels, training sets, fine-tune bundles",
     ["finetune labels", "finetune labels-import", "finetune build", "finetune export", "finetune import"]),
    ("Coarse-graining", "bead mappings, target distributions, iterative Boltzmann inversion (ADR-0054)",
     ["cg-target", "cg-ibi", "cg-check", "cg-saxs", "cg-melt", "cg-ppa", "cg-backmap", "cg-dpd", "cg-dpd-report"]),
]

INTRO = r"""# 11. Command-line reference

Everything MolForge does in the window it can also do from a terminal: build and pack a box, write bundles, submit,
fetch, analyse and render. This chapter defines every command, lists its arguments and options with their defaults,
and gives examples and the common variations.

The definitions and option tables are generated from MolForge itself (`scripts/cli_reference.py`), so they match the
version you have. `molforge COMMAND --help` prints the same table in the terminal.

## 11.1 Calling MolForge from a terminal

| How you installed MolForge | The program |
|---|---|
| The Windows installer | `molforge-cli.exe` in `%LOCALAPPDATA%\Programs\MolForge` |
| From the source (Chapter 1, "From the source") | `molforge` in the environment's `Scripts` folder |

The installer adds its folder to your PATH (the task **Add MolForge to your PATH**, ticked by default; uninstalling
removes it again), so in a terminal opened after the installation `molforge-cli` works from any folder:

```
molforge-cli --help
molforge-cli slice C:\MolForge\projects\ethanol_box --smiles CCO --no-run
```

The examples in this manual write `molforge`, the name from the source install. With the installed MolForge type
`molforge-cli` instead, or define `molforge` as a short name for it:

```
# PowerShell (put the line in your $PROFILE to keep it)
Set-Alias molforge molforge-cli

# Command Prompt
doskey molforge=molforge-cli $*
```

If you untick the task, call the program by its full path, `%LOCALAPPDATA%\Programs\MolForge\molforge-cli.exe`.

Conventions in this chapter:

- `DIRECTORY` is a project folder. Commands that build something (`slice`, `polymer`, `crosslink`) create it when it
  does not exist; the others need an existing project.
- An option written `--x/--no-x` is a switch: give one form or the other. A *repeatable* option is given once per
  value (`--species CCO:100 --species tip3p:400`).
- *required* in the default column means the command stops without it.
- Paths can be relative to the folder you are in. Quote anything with spaces or shell characters: SMILES with
  brackets, `[*:1]OCC[*:2]`, are safest in double quotes.
- Commands that sign in to a cluster (`cluster add`, `cluster detect`, `cluster record`, `submit`, `fetch`,
  `jobs --refresh`) use your cluster profile and ask for your password or MFA code when the cluster needs it. Every
  other command works without a connection; bundles are folders you copy and submit yourself.

### Exit codes

Scripts can test the result of every command:

| Code | Meaning |
|---|---|
| 0 | done |
| 1 | nothing to do, or you declined (no Density column to plot; a plugin not enabled) |
| 2 | the input was refused: a malformed option, a file MolForge cannot read, typing errors that need an opt-in |
| 3 | the work was refused and nothing was written: a program it needs is missing, an assumed charge to confirm, a bundle or render that could not be made, a submission the cluster refused |
| 4 | a guard stopped it: the QM estimate is above `--max-qm-minutes`, or a property protocol on preview (Gasteiger) charges |
| 5 | the simulation ran and failed: LAMMPS stopped with an error (the message and the job's log are printed), or no replica of a group completed |

### Environment variables

| Variable | Effect |
|---|---|
| `MOLFORGE_LAMMPS`, `MOLFORGE_ORCA`, `MOLFORGE_XTB`, `MOLFORGE_PACKMOL` | the full path of that program, when MolForge should not look for it itself |
| `MOLFORGE_TOOLS` | the folder where Tools Setup and `tools install` put programs (default `%LOCALAPPDATA%\MolForge\tools` for the installed MolForge) |
| `MOLFORGE_QM_CORES` | the most cores ORCA and xtb use on this computer (the Force Field page's **Cores for QM on this computer**) |
| `MOLFORGE_HOME` | MolForge's own folder: cluster profiles, plugin approvals, caches (default `~\.molforge`) |
| `MOLFORGE_PLUGIN_DIR` | the drop-in folder for plugin files (default `~\.molforge\plugins`) |
| `MOLFORGE_POTENTIAL_DIR` | the Potential Manager's library (default `~\.molforge\potentials`) |
| `MOLFORGE_FETCH_MAX_GB` | the most a fetch copies per job, in GB (default 20; `fetch --max-gb` sets it for one command; §14.4) |
| `MOLFORGE_MANUAL_HTML` | the folder Help › User Manual builds the manual's web pages in (default `~\.molforge\cache\manual`) |
| `MOLFORGE_OFFLINE` | `1`: refuse every connection to another computer (no cluster sign-in); bundles still work |
| `MOLFORGE_ISOLATED` | `1`: this run gets a new MolForge home, key folder and in-memory credential store, with the guard on; for trying the examples without touching your own cluster profiles, allocations and keys |
| `MOLFORGE_HOME_GUARD` | `1`: anything that reaches your own `~\.molforge`, `~\.ssh` or credential store stops with an error; set by `MOLFORGE_ISOLATED`, the tests and the documentation scripts |
"""


# meanings for arguments and options whose help text the command does not give (the same names mean the same thing
# in every command)
FALLBACK = {
    "directory": "the project folder",
    "job_id": "the job's id, as `molforge jobs` lists it",
    "bundle_id": "the bundle's id: its folder name under `bundles/`",
    "bundle": "the bundle's id: its folder name under `bundles/`",
    "alias": "the cluster profile's name",
    "path": "the structure file",
    "out": "the file or folder to write",
    "inputs": "the files (or folders) to read",
    "threads": "CPU threads LAMMPS uses",
    "accel": "gpu | omp | cpu",
    "job_dir": "a job folder (`jobs/<job id>`) or a results folder",
    "target": "a job folder, or with --pipeline the project folder",
    "partition": "the scheduler's partition (queue); empty: the cluster's default",
    "nodes": "nodes per job",
    "ntasks": "MPI tasks (or cores) per job",
    "cpus_per_task": "threads per MPI task",
    "gpus": "GPUs per job",
    "account": "the allocation the job is charged to (named in the job script)",
    "cores": "cores per QM job",
    "hours": "wall time per job, in hours",
    "seed": "random seed (the same seed gives the same result)",
    "nvt_ps": "NVT warm-up length (ps)",
    "npt_ps": "NPT length (ps)",
    "protocol": "the protocol file in `protocol/` (default: the only one)",
    "poses": "starting poses per pathway for the xtb path search",
    "dumps": "also download the trajectory (dump) files",
    "valid": "fraction of the frames in the validation set",
    "test": "fraction of the frames in the test set",
    "seeds": "comma-separated seeds; one GPU job per seed",
    "epochs": "maximum training epochs",
    "batch": "batch size",
    "host": "the login node's host name",
    "user": "your user name on the cluster",
    "port": "the SSH port",
    "lammps_module": "the module to probe for LAMMPS",
    "nprocs": "cores ORCA uses here",
    "cluster": "the cluster profile's name",
    "env": "the cluster's LAMMPS (or MACE) environment; empty: the profile's default",
    "name": "a name for what is made",
    "what": "what to read or install (see below)",
    "file": "the file to read",
    "data": "the structure: a LAMMPS data file (.gz too)",
    "folder": "the build folder on the cluster",
    "survey_output": "the survey's output file, copied back",
    "probe_output": "the probe's output file, copied back",
    "training_set": "the folder `finetune build` wrote",
}


@dataclass
class Param:
    name: str
    flags: str
    kind: str                       # "argument" or "option"
    type: str
    default: str
    help: str


@dataclass
class Command:
    path: str                       # "slice", "cluster add"
    help: str
    params: list[Param] = field(default_factory=list)


def _type_name(p) -> str:
    ann = getattr(getattr(p, "type_descriptor", None), "annotation", None)
    name = getattr(ann, "__name__", str(ann or ""))
    return {"str": "text", "int": "integer", "float": "number", "Path": "path", "bool": "", "list": "text"}.get(
        name, name)


def _default(p) -> str:
    if p.param_type_name == "argument":
        return "required" if p.required else "optional"
    if p.required:
        return "required"
    d = p.default
    if getattr(p, "is_flag", False):
        return "`" + (p.opts[0] if d else (p.secondary_opts[0] if p.secondary_opts else "off")) + "`"
    if p.multiple:
        return "repeatable"
    if d is None or d == "" or d == []:
        return "—"
    if isinstance(d, float) and d == int(d):
        d = int(d) if abs(d) >= 1 or d == 0 else d
    return f"`{d}`"


def commands() -> list[Command]:
    import click
    import typer

    from molforge.cli import app
    root = typer.main.get_command(app)
    ctx = click.Context(root)
    out: list[Command] = []

    def walk(c, path):
        if hasattr(c, "list_commands"):
            for n in c.list_commands(ctx):
                walk(c.get_command(ctx, n), [*path, n])
            return
        cmd = Command(" ".join(path), " ".join((c.help or "").split()))
        for p in c.get_params(ctx):
            if p.name == "help":
                continue
            if p.param_type_name == "argument":
                flags = p.name.upper() + (" …" if p.nargs == -1 else "")
            else:
                flags = "/".join(p.opts + p.secondary_opts)
            cmd.params.append(Param(p.name, flags, p.param_type_name,
                                    "" if getattr(p, "is_flag", False) else _type_name(p),
                                    _default(p), " ".join((p.help or FALLBACK.get(p.name, "")).split())))
        out.append(cmd)
    walk(root, [])
    return out


def notes() -> dict[str, str]:
    text = NOTES.read_text(encoding="utf-8")
    parts = re.split(r"^## (.+?)\s*$", text, flags=re.M)
    return {parts[k].strip(): parts[k + 1].strip() for k in range(1, len(parts), 2)}


def _text(s: str) -> str:
    """Help text as Markdown prose: ``<job id>`` would be read as an HTML tag (Qt's viewer then hides the rest of the
    page), so angle brackets outside code are escaped."""
    parts = re.split(r"(`[^`]*`)", s)
    return "".join(x if x.startswith("`") else x.replace("<", "&lt;").replace(">", "&gt;") for x in parts)


def _cell(s: str) -> str:
    return _text(s).replace("|", "\\|")


def usage(c: Command) -> str:
    args = [p.flags for p in c.params if p.kind == "argument"]
    opts = " [OPTIONS]" if any(p.kind == "option" for p in c.params) else ""
    return f"molforge {c.path} {' '.join(args)}{opts}".replace("  ", " ").strip()


def render(cmds: list[Command], nts: dict[str, str]) -> str:
    by = {c.path: c for c in cmds}
    lines = [INTRO]
    # the index: every command, its definition's first sentence, by task
    lines += ["## 11.2 Every command", "", "| Command | What it does |", "|---|---|"]
    for title, _, names in SECTIONS:
        lines.append(f"| **{title}** | |")
        for n in names:
            first = re.split(r"(?<=\.)\s", by[n].help, maxsplit=1)[0]
            slug = "molforge-" + n.replace(" ", "-")
            lines.append(f"| [`{n}`](#{slug}) | {_cell(first)} |")
    lines.append("")
    for k, (title, purpose, names) in enumerate(SECTIONS, start=3):
        lines += [f"## 11.{k} {title}", "", purpose[0].upper() + purpose[1:] + ".", ""]
        for n in names:
            c = by[n]
            lines += [f"### `molforge {n}`", "", _text(c.help), "", "```", usage(c), "```", ""]
            if c.params:
                lines += ["| Argument or option | Type | Default | Meaning |", "|---|---|---|---|"]
                for p in c.params:
                    flag = f"`{p.flags}`"
                    lines.append(f"| {flag} | {p.type} | {p.default} | {_cell(p.help) or '—'} |")
                lines.append("")
            lines += [nts[n], ""]
    return "\n".join(lines).rstrip() + "\n"


def check(cmds, nts) -> list[str]:
    names = {c.path for c in cmds}
    listed = [n for _, _, ns in SECTIONS for n in ns]
    problems = [f"command without notes in {NOTES.name}: {n}" for n in sorted(names - set(nts))]
    problems += [f"notes for a command that does not exist: {n}" for n in sorted(set(nts) - names)]
    problems += [f"command in no section of scripts/cli_reference.py: {n}" for n in sorted(names - set(listed))]
    problems += [f"section lists an unknown command: {n}" for n in listed if n not in names]
    return problems


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    cmds, nts = commands(), notes()
    problems = check(cmds, nts)
    if problems:
        print("\n".join(problems))
        return 1
    text = render(cmds, nts)
    if a.check:
        if not CHAPTER.exists() or CHAPTER.read_text(encoding="utf-8") != text:
            print(f"{CHAPTER.relative_to(ROOT)} is out of date: run scripts/cli_reference.py")
            return 1
        return 0
    CHAPTER.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {CHAPTER.relative_to(ROOT)}: {len(cmds)} commands")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
