# 10. Projects and files

A MolForge project is an ordinary folder. Everything MolForge knows about your work is in files there: the molecule,
the box, the force field, the protocol, every job's inputs and outputs. There is no hidden model behind them. This
chapter describes the folder, what MolForge restores when you open it again, what happens when you edit its files
yourself, and the git history it keeps.

## 10.1 A project is a folder

- **File › New Project…** (Ctrl+N): choose an empty folder. MolForge adds its sub-folders and `molforge.toml`, and
  starts a git repository there (§10.5).
- **File › Open Project…** (Ctrl+O): choose a project folder. MolForge restores where you left it (§10.3).
- **A folder that is not a project** (it has no `molforge.toml`) is turned into one only after you confirm. Files
  already in it are left untouched:

  ![Opening a folder that is not a project](img/pf-01-not-a-project.png)

  **Yes** adds MolForge's folders and `molforge.toml` and starts the git repository; **Cancel** leaves the folder as
  it was and opens nothing.
- From a terminal, `molforge new DIRECTORY` makes an empty project, and every `molforge` command that works on a
  project takes its folder as its first argument (Chapter 11).

`molforge.toml` holds the project's name, the time it was created and its units (`real`). It holds no settings
that change a result and no secrets: cluster profiles and credentials are kept outside projects (§10.7).

## 10.2 The folder layout

```
my_project/
  molforge.toml                 name, creation time, units
  citations.bib                 File › Export Citations… (§13.14)
  structures/
    <name>.cjson                the working molecule: coordinates, types, charges and their provenance
    <name>.mol                  the same molecule as an MDL molfile (for other programs)
    react_models/               a network's reaction templates (Chapter 6)
  system/
    system.cjson                the packed or cured box: the structure of record
    data.<name>                 the LAMMPS data file, made from system.cjson and the force field
    data.<name>.units           which precursor each atom came from, beside a cured network's data file
    networks/net<k>/            replica networks built here for a property protocol (§7.8)
    references.json             reference values with their sources (§7.8)
  forcefield/
    <name>.params               the force-field coefficients, a LAMMPS include file
  protocol/
    in.<name>                   the system's protocol (Chapter 7)
    property/<protocol>/in.<job>  a property protocol job you edited
  jobs/<job id>/                every job's exact inputs and its output (§8.4)
  bundles/<job id>/ and .zip    job bundles for a cluster (§8.7)
  results/<job id>/             results brought back from a cluster (§8.8)
  analysis/
    analysis_<name>.py          saved analysis pipelines (§9.7)
    exports/, renders/          exported tables, figures, images and videos (§9.10)
    noise/                      noise pilots for the feasibility check (§7.8)
  .molforge/                    MolForge's own records (below)
  .git/                         the project's history (§10.5)
```

Not every project has every folder: `bundles/` appears with the first bundle, `system/networks/` with the first
replica network.

**`.molforge/`** holds what MolForge needs besides your files:

| File | What it is |
|---|---|
| `session.json` | Which molecule, box and protocol are the current ones, and the packing settings |
| `generated.json` | The SHA-256 of each derived file as MolForge last wrote it, to notice your edits (§10.4) |
| `jobs.sqlite` | The job database: every job and replica group, its status and history, where it ran, its summary |
| `cache/` | Working folders: smoke tests, builds and cures in progress, local runs being staged, remembered analysis results |

`cache/` is not in the git history. Deleting it while MolForge is closed loses no result; what it held is made again
when it is needed (a smoke test runs again, an analysis is computed again).

## 10.3 Opening a project again

**File › Open Project…** restores the project from its files:

- **The molecule** from `structures/<name>.cjson`, with its force-field assignment and the issues it had.
- **The box** from `system/system.cjson`, with the packing settings.
- **The protocol** from `protocol/in.<name>`, read back into stages; raw blocks stay as they are (§7.4).
- **The job history** from `.molforge/jobs.sqlite`.

Which files are current comes from `.molforge/session.json`. Without it (a project copied without `.molforge`, for
example), MolForge takes the only `.cjson` in `structures/` and the only `in.*` in `protocol/`; with more than one it
takes none, and you open them yourself.

Then it checks three things, and says what it found in the **Log**:

- **Jobs that were running here when MolForge last closed** without finishing are marked *interrupted*: the process
  that ran them is gone. Their folders keep everything they wrote.
- **Cluster jobs that were not finished** are checked with their scheduler at once, because they kept running
  while MolForge was closed. Jobs you exported as bundles are not: you run those yourself, and MolForge never contacts
  a cluster for them unless you ask.
- **Derived files edited outside MolForge** are listed (§10.4).

MolForge opens on the page where you are likely to continue: Analyze when a run has finished, Jobs when the protocol
is ready to run, and otherwise Protocol, Force Field or Build.

![A project opened again, with its data file edited outside MolForge](img/pf-02-reopened.png)

| | |
|---|---|
| 1 | **The Log**: what was restored (the molecule, the box, the protocol and its stages), then what MolForge found. Here the data file was edited by hand since MolForge wrote it. |
| 2 | **The page it opened on**: Analyze, because the project's last run had finished. The run is open there, as you left it. |

## 10.4 Editing files outside MolForge

You can edit any file in the project, on MolForge's **Code** page (Ctrl+E) or in any other editor. What MolForge then
does depends on whether the file is a *source* (MolForge reads it back) or *derived* (MolForge makes it from the
sources and will not write over your edit without asking).

![The Code page, with the protocol being edited](img/pf-03-code-page.png)

| | Control | What it does |
|---|---|---|
| 1 | **Project files** | The project folder as it is on disk. Click a file to open it (files over 5 MB are not opened). |
| 2 | **The file** | The open file's place in the project, and **● modified** until you save. |
| 3 | **The editor** | Plain text, with LAMMPS commands, variables and comments coloured. |
| 4 | **Save File** | Writes the file (the top bar's button on this page). Nothing is written until you press it. |

| File | Kind | When you edit it |
|---|---|---|
| `protocol/in.<name>` | source | Read back into stages: values you change update the inspector; commands you change become raw blocks, kept as written (§7.4) |
| `analysis/analysis_<name>.py` | source | Read back by **Open Saved** on Analyze; code MolForge cannot read back still runs as written (§9.7) |
| `structures/<name>.cjson`, `system/system.cjson` | source | Read the next time the project opens |
| `system/data.<name>` | derived from `system.cjson` and the force field | Kept. MolForge lists it as edited when the project opens, and asks before making it again |
| `forcefield/<name>.params` | derived from the force-field assignment | The same |
| `structures/<name>.mol` | derived from the molecule | The same |
| `jobs/<job id>/*` | a job's inputs: locked | Never changed. To run a variant, clone the job (§8.4) |

**The protocol while MolForge is open.** The Protocol page loads `protocol/in.<name>` again when the file changed on
disk: when you switch to the page, and when you come back to MolForge from another program. The page then says, for
a protocol `in.network`, "Reloaded protocol/in.network: it was changed outside this page". If you changed something
on the page before it noticed, that change is not written over the file; the page says so and shows the file's
version. Save in your editor first, then come back to MolForge.

![The NPT stage's length changed in the file, read back by the Protocol page](img/pf-04-reloaded.png)

| | |
|---|---|
| 1 | The message: the file was changed outside the page and has been read again. |
| 2 | The stages as read from the file: the NPT stage is now 200 ps (the file's `s3_steps` went from 100000 to 200000). |
| 3 | The selected stage's settings, with the new value. |
| 4 | The file as it is on disk. |

**Derived files.** MolForge records the SHA-256 of each derived file it writes, in `.molforge/generated.json`. When
the project opens, a file whose bytes differ is listed in the Log: "*file* was edited outside MolForge; it will not be
overwritten without asking". **Create Density Protocol** makes the data file, the parameter file and the molfile
again, so it first lists the ones you edited and asks:

![Create Density Protocol with an edited data file](img/pf-05-overwrite.png)

**Discard** makes them again (your version stays in the git history), **Cancel** keeps your files and leaves the
protocol as it was.

**A data or parameter file you edited is used as it is**: a job copies the files in the project, edited or not, and
its folder keeps that copy. The molecule and the box in MolForge do not change with it, so the Build and Force Field
pages show the structure as it was. To make an edit part of the structure itself, change the structure in MolForge
(or edit its `.cjson`) instead.

## 10.5 The git history

A new project is a git repository. MolForge commits the whole project at these moments, with these messages:

| When | Commit message |
|---|---|
| **Create Density Protocol** writes the system's files | `<name>: structure, data file, GAFF2 parameters and protocol` |
| A job is staged: run here, submitted, or exported as a bundle | `Stage job <job id> (<job name>) input <input hash>` |
| A job is cloned as a new protocol | `Clone job <job id> as protocol in.<name>` |
| `molforge import` reads a structure into the project | `<name>: imported from <file>` |

So the inputs of every job are in the history, even after you change the files: the job's record keeps the commit,
and the input hash is the git hash of the job's input folder (§8.4).

- **What is committed:** everything in the project except what `.gitignore` leaves out: `.molforge/cache/`, LAMMPS
  dumps and restart files in `jobs/` and `results/`, and `__pycache__/`. The job database (`.molforge/jobs.sqlite`) is
  committed with the rest.
- **Who commits:** your own git name and e-mail when git has them; otherwise the commits say `MolForge
  <molforge@localhost>`.
- **Line endings:** the repository has `core.autocrlf` off, so a job's files stay byte for byte as they ran and
  their hash still matches.
- **Your own commits** work as usual: commit whenever you like, from a terminal (**Run › New Terminal on This PC**,
  Ctrl+Alt+T, opens one in the project folder) or any git program. MolForge's next commit simply follows yours.
- **Looking back:** `git log --oneline` lists the commits, and `git show <commit>:protocol/in.<name>` prints a file
  as it was. `git diff <commit> -- forcefield/` shows what changed in the force field since then.
- **Without git** installed, a project is made without a repository, and MolForge does not commit. Jobs still copy
  their inputs into their folders and record their input hashes.

MolForge never pushes the history anywhere, and never rewrites it.

## 10.6 Moving, copying and sharing a project

- **Moving or renaming the folder** is safe while MolForge is closed. The job database stores job folders relative
  to the project, so the history and every result follow the folder.
- **Copying a project** gives an independent copy with the same history. A cluster job that was still running is
  then known to both copies; bring its results back into one of them.
- **Sharing a project with someone** works by copying the folder (or cloning its repository). It contains no
  passwords, keys or cluster profiles. It does name the clusters, accounts and remote folders its jobs used, in
  the job database and in each bundle's `job.slurm` and README.
- **Disk space:** trajectories are the large files. They are in `jobs/<job id>/` and `results/<job id>/`, outside
  the history; delete the ones you no longer need. `.molforge/cache/` can go too (§10.2).

## 10.7 What MolForge keeps outside projects

MolForge's own folder, `~\.molforge` (or `MOLFORGE_HOME`, Chapter 11), holds what belongs to you rather than to one
project:

| In `~\.molforge` | What it is |
|---|---|
| `clusters/` | Cluster profiles and their LAMMPS environments (§8.5); keys and remembered passwords are in Windows Credential Manager |
| `allocations.json` | The SU ledger: each bundle's projected SUs per allocation, replaced by the actual SUs when its results come back (§8.9) |
| `speeds.json`, `qm_timings.json` | Measured speeds, used to cost jobs (§8.9) |
| `noise.json` | The noise registry: the scatter between replicas of every analysed group (§7.8) |
| `plugins/`, `plugins.json` | Plugin files and which ones you enabled (Chapter 12) |
| `potentials/` | The Potential Manager's library of ML potentials |
| `cache/manual/` | The user manual's web pages (Help › User Manual) |
| `logs/` | MolForge's own logs |

None of it is needed to open a project, and a project never refers to it by path.

## 10.8 In the window and on the command line

| In the window | On the command line |
|---|---|
| **File › New Project…** | `molforge new myproj` (the commands that build something, such as `slice`, also create the folder) |
| **File › Open Project…** | every command takes the project folder as its first argument (`molforge jobs myproj`) |
| **File › Import Structure…** | `molforge import mymolecule.mol2 --directory myproj` |
| the **Code** page, **Save File** | any editor; `molforge run myproj` stages the files as they are, edited or not, and runs them |
| the Log's *edited outside MolForge* warnings | the window only; `git status` in the project shows the same files |
| **Jobs**: the job history | `molforge jobs myproj` (`--refresh` asks each cluster's scheduler) |
| **Jobs › Clone as New Job** | `molforge clone myproj JOB_ID --name variant` |
| **File › Export Citations…** | `molforge cite myproj` |
| **Run › New Terminal on This PC** | any terminal in the project folder; `git log --oneline`, `git show`, `git diff` as in §10.5 |

[Chapter 11](11-command-line.md) has every command with its options.
