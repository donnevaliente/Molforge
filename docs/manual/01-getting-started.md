# 1. Getting started

This chapter takes one system from nothing to a result: liquid ethanol–water, 60 ethanol and 150 water molecules,
whose density you measure at 298 K and 1 atm. You run it first on this PC, then send the same job to a cluster.
It takes about half an hour, most of it waiting for the charge calculation and the MD.

[1.1 Install](#11-install) · [1.2 Start MolForge and make a project](#12-start-molforge-and-make-a-project) ·
[1.3 Build the molecule](#13-build-the-molecule) · [1.4 Force field and charges](#14-force-field-and-charges) ·
[1.5 Pack the box](#15-pack-the-box) · [1.6 The protocol](#16-the-protocol) · [1.7 Run on this PC](#17-run-on-this-pc) ·
[1.8 Look at the result](#18-look-at-the-result) · [1.9 The same job on a cluster](#19-the-same-job-on-a-cluster) ·
[1.10 What you have on disk](#110-what-you-have-on-disk) ·
[1.11 In the window and on the command line](#111-in-the-window-and-on-the-command-line)

## 1.1 Install

MolForge runs on Windows 10 and 11 (64-bit). Run **MolForge-0.5.0-setup.exe**. It installs for you alone, needs no
administrator rights, and puts MolForge in `%LOCALAPPDATA%\Programs\MolForge` with a Start menu entry.
It also adds that folder to your PATH, so `molforge-cli` (MolForge's command line, Chapter 11) works in any
terminal you open afterwards; untick **Add MolForge to your PATH** if you do not want that.

**Windows SmartScreen.** MolForge 0.x is not code-signed, so Windows says *Windows protected your PC* the first time.
Choose **More info**, then **Run anyway**. The installer and the files it installs are the ones built from MolForge's
source; signing comes with version 1.0.

**The programs MolForge runs.** The installer carries MolForge, Packmol and the Python libraries it uses. The other
programs it drives are fetched on first start by **Window › Tools Setup…**, which opens by itself while one that
MolForge needs is missing:

| Program | What it is for | How MolForge gets it |
|---|---|---|
| AmberTools programs (antechamber, parmchk2, resp…) | GAFF2 typing, RESP charges | a 1.2 MB pack built by MolForge from the AmberTools 26 source; **Install from File…** with the pack you were given |
| Open Babel 3.1 | geometry clean-up, file formats | downloaded (conda-forge), every package pinned |
| xtb 6.7 | conformer searches before RESP | downloaded (conda-forge), every package pinned |
| Ketcher 3.18 | the 2D sketcher (optional) | downloaded, checksum-checked |
| MACE, foyer (optional) | ML potentials here; OPLS-AA typing | downloaded on request (about 6 GB and 1.6 GB) |
| **LAMMPS** | runs the MD | install it yourself: **Open Website** goes to the official Windows installer (MolForge is tested with 29 Aug 2024) |
| **ORCA** | the QM behind RESP charges | install it yourself (free for academic use, with registration); MolForge finds it in `C:\ORCA_*` |
| **LigParGen 3** (optional) | OPLS-AA typing with 1.14\*CM1A-LBCC charges (§4.11) | install it yourself from [jorgensenresearch.com/ligpargen/download](https://jorgensenresearch.com/ligpargen/download) (free; you accept the BOSS licence); MolForge finds it in `C:\Program Files\LigParGen` |

Every download is checked against the checksum pinned in MolForge before anything is installed. Everything goes into
`%LOCALAPPDATA%\MolForge\tools`. Each program keeps its own licence, shown in Tools Setup; none of the GPL programs
is part of the installer.

From a terminal, `molforge-cli tools status` lists the same, and `molforge-cli tools install` installs what is
missing.

### On Linux and macOS

**Linux (x86_64).** Unpack **MolForge-0.5.0-linux-x86_64.tar.gz** and run `./install.sh` in the folder it makes. It
installs for you alone, without root, into `~/.local/share/molforge/app`. It adds a MolForge entry to your
applications menu and puts `molforge` (the window) and `molforge-cli` in `~/.local/bin`. `./uninstall.sh` removes
it and keeps your projects, settings and tools. The package needs glibc 2.34 or newer (RHEL 9, Ubuntu 22.04,
Debian 12 and later; `README-LINUX.txt` in the archive names the version) and the usual desktop libraries, which
it does not carry.

**macOS (Apple Silicon, macOS 15 Sequoia or newer).** Open **MolForge-0.5.0-macos-arm64.dmg** and drag MolForge into Applications. MolForge
0.x is not signed, so the first time macOS refuses to open it: Control-click MolForge in Applications, choose
**Open**, then **Open** again.

Tools Setup works as on Windows, with these differences:

| Program | How MolForge gets it on Linux and macOS |
|---|---|
| **LAMMPS** | downloaded: conda-forge's LAMMPS 29 Aug 2024 (serial CPU build), pinned. It is built without the REACTION and FEP packages, so **curing, welding, bond exchange and solvation free energies do not run with it**. For those, use the next row, or set `MOLFORGE_LAMMPS` to a LAMMPS of your own |
| **LAMMPS 29Aug2024 built here** (optional) | compiled on your computer by Tools Setup (**Build**) or `molforge-cli tools install lammps-build`: the same LAMMPS release as the Windows installer, from its pinned source, with conda-forge's compilers from the pinned lock file and LAMMPS's own *most* package set, which adds REACTION, FEP, QEQ and DRUDE (no GPU or KOKKOS). It needs about 1 GB of compilers and 5 minutes on 12 cores (longer on fewer); once built, MolForge uses it instead of conda-forge's LAMMPS. The build log is `lammps-build/build.log` in the tools folder |
| AmberTools programs | downloaded: conda-forge's AmberTools 26.0, pinned (no pack file needed) |
| **ORCA** | install it yourself from the ORCA Forum (below), then put `orca` on your PATH or set `MOLFORGE_ORCA` |
| **LigParGen 3** (optional) | install it yourself from [jorgensenresearch.com/ligpargen/download](https://jorgensenresearch.com/ligpargen/download); MolForge finds the macOS app in `/Applications`, otherwise put `ligpargen` on your PATH or set `MOLFORGE_LIGPARGEN` |

Tools go into `~/.local/share/molforge/tools`.

### Installing ORCA

MolForge does not ship ORCA. ORCA's licence does not allow anyone else to pass it on, so you get it from its
authors. ORCA is free for academic and personal use; commercial use needs a licence from FACCTs.

**Do you need it?** You need ORCA on this PC for:
- RESP and CHELPG charges, the defaults for GAFF2 (§4.4);
- **Export to QM…**, region QM and fitting a term to a QM scan (§4.9);
- labelling structures for MACE fine-tuning (§4.13).

Even when the heavy QM runs on a cluster, MolForge does the last single point and the ESP fit with the ORCA on this
PC (§4.7). Without ORCA you can still:
- use force fields that carry their own charges (OPLS-AA, PCFF, INTERFACE FF minerals, COMPASS files);
- open systems that already have charges;
- use Gasteiger charges to preview a build.

**Getting it:**

1. Register on the **ORCA Forum**, [orcaforum.kofo.mpg.de](https://orcaforum.kofo.mpg.de), and accept the end-user
   licence agreement. The forum sends a verification e-mail; log in once after confirming it.
2. In the forum's **Downloads**, choose the Windows 64-bit installer. MolForge is tested with **ORCA 6.0.1**. A newer
   6.x should work, and `molforge doctor` prints the version it finds.
3. Run the installer. Keep its default folder, `C:\ORCA_6.0.1`: MolForge looks for `C:\ORCA_*\orca.exe` by itself.
   If you install elsewhere, either set the environment variable `MOLFORGE_ORCA` to the full path of `orca.exe`
   (§11.1), or put the folder on your PATH.
4. For QM on more than one core, ORCA on Windows runs through **Microsoft MPI**. Install it from Microsoft's
   [Microsoft MPI page](https://learn.microsoft.com/en-us/message-passing-interface/microsoft-mpi) (the runtime,
   `msmpisetup.exe`). **Cores for QM on this computer** (§4.6) sets how many cores ORCA uses.
5. Restart MolForge, or reopen **Window › Tools Setup…**. ORCA should show a tick with its path; `molforge-cli
   doctor` shows the same.

**On a cluster**, MolForge uses the cluster's own ORCA. Ask your cluster's support for the line that loads it (often
`module load orca/<version>`). You enter it once as the **ORCA set-up line** for that cluster (§4.7).

**ORCA's documentation:**
- the manual for the version MolForge is tested with, the
  [ORCA 6.0 Manual](https://www.faccts.de/docs/orca/6.0/manual/) (with a PDF);
- the [current manual](https://www.faccts.de/docs/orca/current/);
- the [ORCA tutorials](https://www.faccts.de/docs/orca/tutorials/);
- the program's home page, [faccts.de/orca](https://www.faccts.de/orca/).

MolForge writes ORCA's input for you, and every input stays in the job folder, so you can read it next to the manual.
Questions about ORCA itself go to the ORCA Forum.

**When you publish:** a paper that uses ORCA results, including RESP charges fitted from them, should cite ORCA as
its authors ask. **File › Export Citations…** includes it (§13.14).

### Installing LAMMPS

**Open Website** in Tools Setup goes to the official Windows packages,
[packages.lammps.org/windows.html](https://packages.lammps.org/windows.html). MolForge is tested with the 29 Aug 2024
stable release. The LAMMPS manual is at [docs.lammps.org](https://docs.lammps.org). If LAMMPS is not where the
installer puts it, set `MOLFORGE_LAMMPS` to the full path of `lmp.exe`.

For clusters you also need **Git for Windows** on this PC (it provides Git Bash, which MolForge's local terminal
uses) and an account on the cluster. MolForge brings no cluster settings of its own: you describe your cluster once
(section 1.9).

### From the source

Developers run MolForge from a checkout instead. In PowerShell, in the MolForge folder:

```powershell
uv venv .venv --python 3.12
uv pip install --python .venv\Scripts\python.exe -r requirements-lock.txt
uv pip install --python .venv\Scripts\python.exe -e ".[gui,remote,dev]"
.venv\Scripts\python.exe scripts\bootstrap_tools.py all
.venv\Scripts\molforge.exe doctor
```

`bootstrap_tools.py` builds or downloads the same programs into the checkout's `tools/`, by checksum, with the
compilers it needs. `scripts/build_installer.py` makes the Windows installer, and `scripts/build_package.py` makes
the Linux and macOS packages on those systems (it needs gfortran for Packmol).

## 1.2 Start MolForge and make a project

Start **MolForge** from the Start menu (from a source checkout: `.venv\Scripts\molforge-gui.exe`). The loading
screen says what it is loading; the first start takes longer.

Everything you do belongs to a **project**, a folder that MolForge fills with subfolders and keeps under git, so
every change is recorded. Choose **File › New Project…** (Ctrl+N) and pick an empty folder. (You can also give the
folder on the command line: `MolForge.exe C:\path\to\my_first_project`.)

![A new, empty project](img/gs-01-new-project.png)

The window has five areas: the sidebar (1), the toolbar (2–5), the thermodynamic path (6), the page with its
inspector (7, 8), and the bottom panel (9).

| | |
|---|---|
| 1 | **The sidebar** switches between the six pages, in the order you use them: **Build**, **Force Field**, **Protocol**, **Jobs**, **Analyze** and **Code** (Ctrl+1 to Ctrl+6). |
| 2 | The project's name and the page. |
| 3 | A search field for every command (Ctrl+K). |
| 4 | The number of running tasks. |
| 5 | The page's main action, the blue button (Ctrl+Return runs it). Here **Optimize Geometry**, which waits for a molecule. |
| 6 | **The thermodynamic path**: the temperature and pressure of each protocol stage, once there is a protocol. |
| 7 | **The page**. |
| 8 | Its **inspector**, with the page's settings. |
| 9 | **The bottom panel** (Ctrl+J): the **Log**, where MolForge writes what it did, and the **Terminal**. |

Long steps (charges, packing, MD) run in the background: the window stays usable, the task counter shows them, and
**Window › Activity** lets you cancel one.

## 1.3 Build the molecule

On the **Build** page, type the SMILES `CCO` and the name `ethanol`, then press **Build Molecule**. MolForge makes a
3D structure with hydrogens. Press **Optimize Geometry** (the blue button) for a quick UFF clean-up; the plot on the
right shows the energy falling as it converges.

![Ethanol built and optimised](img/gs-02-build.png)

| | |
|---|---|
| 1 | **Library…**: common molecules ready to use. |
| 2 | The SMILES. |
| 3 | The molecule's name; its files are named after it. |
| 4 | **Build Molecule**: a 3D structure with hydrogens. |
| 5 | **Import…**: a structure file. |
| 6 | **Sketch…**: the 2D sketcher. |
| 7 | The molecule (§2.8 for the mouse). |
| 8 | **Optimize Geometry**: a quick UFF clean-up. |
| 9 | The energy falling as the optimisation converges. |
| 10 | The final UFF energy. |

The **Library…** list has common molecules ready to use. [Chapter 3](03-building-molecules.md) covers the other ways in: the 2D sketcher
(**Sketch…**), drawing in 3D (**Draw**), and importing a file (**Import…**: pdb, xyz, mol, sdf, mol2, cml, cif,
cjson, LAMMPS data files, and ORCA or Gaussian outputs).

The geometry here only needs to be reasonable: the force field, not UFF, describes the molecule in the simulation,
and the RESP step below optimises its own conformers.

## 1.4 Force field and charges

Open the **Force Field** page and press **Assign Force Field**. The defaults are the ones to use:

- **Force field: GAFF2** (gaff2.dat v2.2.30). Atom types come from antechamber; every bonded parameter is looked up
  in gaff2.dat, and each one carries the line it came from.
- **Charges: RESP HF/6-31G\*** of the lowest-energy conformer. MolForge searches conformers with xtb, optimises the
  best ones at HF/6-31G\* in ORCA, computes the electrostatic potential on Merz–Kollman points, and fits two-stage
  RESP with AmberTools resp. All of it runs on this PC.

RESP is the expensive step. Ethanol takes a few minutes. For larger molecules MolForge first estimates the time, and
when it is more than five minutes it asks: **Run Here**, **Run on a Cluster (Export QM Job Bundle)…** ([Chapter 4](04-force-fields.md#46-what-it-costs-and-where-it-runs)), or
**Cancel**.

![Ethanol typed with GAFF2 and RESP charges](img/gs-03-forcefield.png)

| | |
|---|---|
| 1 | The summary: the counts of each kind of term, and how the charges were made (program versions, conformers, fit quality). |
| 2 | The tabs: every atom type, bond, angle, dihedral and improper type with its parameters and source. |
| 3 | Each atom's GAFF2 type and charge. |
| 4 | **Force field**: GAFF2. |
| 5 | **Charges**: RESP HF/6-31G\*. |
| 6 | **Accept equivalent-type substitutions** and |
| 7 | **Allow analog parameters**: the policy below. |
| 8 | The **Validation** card says whether the molecule is ready: here every parameter comes straight from gaff2.dat. |
| 9 | Its messages, if any. |
| 10 | **Assign Force Field**. |

**When a parameter is missing.** GAFF2 does not cover every combination of atom types. MolForge then follows a fixed
policy:

| parmchk2 penalty | What MolForge does |
|---|---|
| 0 (an equivalent type, e.g. ring carbon c6 → c3) | Accepted by default and labelled EQUIVALENT (**Accept equivalent-type substitutions** turns this off). |
| 1–50 (an analog estimate) | Refused until you opt in with **Allow analog parameters**; then accepted with a warning and labelled ANALOG. |
| above 50 | As above, and MolForge recommends fitting the term to a QM scan. |

When terms are refused, MolForge stops before computing any charges and offers **Apply Suggested Opt-in and
Reassign**. Every analog term stays labelled in the parameter file, so you always know which numbers are estimates.
[Chapter 4](04-force-fields.md#43-when-gaff2-has-no-parameter-the-policy) explains the policy and how to fit a term.

## 1.5 Pack the box

Back on **Build**, press **Pack Box…**. The dialog starts with the current molecule. Use **Add Species › Water
(TIP3P)** to add rigid TIP3P water, then set the counts: 60 ethanol, 150 water.

![The Pack Box dialog](img/gs-04-pack-dialog.png)

| | |
|---|---|
| 1 | The species and their counts. |
| 2 | **Add Species**: here **Water (TIP3P)**. |
| 3 | **Remove**: takes the selected species out of the box. |
| 4 | **Box size** by **Density**: here the default 0.7 g/cm³. Packing a little below the expected density makes Packmol's job easy, and the NPT stage finds the real density. |
| 5 | Or by **Edge length**. |
| 6 | **Minimum distance**: Packmol's tolerance between molecules (2.0 Å). |
| 7 | **Seed**: the same seed gives the same box. |
| 8 | **Force field, new species** and |
| 9 | **Charges, new species**: what MolForge uses for a species added here that has no force field yet (it types it before packing). Water models keep their own parameters. |
| 10 | The totals: molecules, atoms, the box edge and the density. |
| 11 | **Pack Box**. |

Press **Pack Box**.

![The packed box](img/gs-05-box.png)

| | |
|---|---|
| 1 | The 3D view switches to **Box**. |
| 2 | The box, with its periodic cell. |
| 3 | Its edge, density and the closest distance between molecules across the periodic boundaries. |

## 1.6 The protocol

Open **Protocol** and press **Create Density Protocol**. MolForge writes three project files: the LAMMPS data file
(`system/data.ethanol`), the parameters (`forcefield/ethanol.params`) and the input script (`protocol/in.ethanol`).
The default density protocol is:

1. energy minimisation;
2. NVT warm-up, 20 ps at 298.15 K;
3. NPT density equilibration, 100 ps at 298.15 K and 1 atm (thermodynamic output every 500 steps, a trajectory frame
   every 1000);

followed by a short block that writes the final structure.

![The density protocol](img/gs-06-protocol.png)

| | |
|---|---|
| 1 | The stages; select one to edit its settings in the inspector. |
| 2 | **Long-range dispersion**: how the Lennard-Jones tail is treated (for a homogeneous liquid, the analytic tail correction). |
| 3 | **Create Density Protocol**. |
| 4 | The LAMMPS input itself. It and the stages stay in step: change a setting and the script changes; edit the script and the stages follow. Lines MolForge does not recognise are kept exactly as you wrote them. |
| 5 | The selected stage's settings: here the NPT stage. |
| 6 | The **Validation** card. |
| 7 | **Validate Protocol**. |

Press **Validate Protocol**. MolForge runs LAMMPS with `-skiprun`, which reads the whole input, the data and the
parameters without running any MD, and reports errors and warnings in the **Validation** card.

## 1.7 Run on this PC

Open **Jobs**. Under **Run On**, **This PC** is selected:

- the accelerator: **GPU** (the LAMMPS GPU package), **CPU (OpenMP)** or **Serial**, and the number of **Threads**;
- **Replicas**: independent runs that differ only in their velocity seed. A protocol that measures a property
  (density, Tg, a modulus) starts at **3** replicas, and the result is their mean ± standard error.

Press **Run Locally**. The temperature and density plot as the run goes, the LAMMPS output scrolls underneath, and the
job appears in **Job history**. **Cancel Job** stops it.

![A run in progress](img/gs-07-jobs-running.png)

| | |
|---|---|
| 1, 2 | The temperature and the density as the run goes. |
| 3 | The LAMMPS output. |
| 4 | **Job history**. |
| 5 | **Run On**: **This PC**. |
| 6 | The accelerator. |
| 7 | **Threads**. |
| 8 | **Replicas**. |
| 9 | **Cancel Job**. |
| 10 | **Run Locally**. |

MolForge refuses to run replicas of a property protocol on **Gasteiger** charges, which it computes only for quick
previews: a property you report must come from RESP (or CHELPG) charges.

*The pictures in this chapter come from a shortened run (2 ps NVT, 10 ps NPT) so that they can be made in minutes.
The default 120 ps is the minimum for a meaningful density; [Chapter 8](08-running-jobs.md#83-replicas-and-statistics) discusses run length and convergence.*

## 1.8 Look at the result

When the runs finish, MolForge opens **Analyze** on the last one.

![The density of the last replica and of the group](img/gs-08-analyze.png)

| | |
|---|---|
| 1 | **Four Views**: the trajectory from the top, front, left and in perspective. |
| 2 | The trajectory. |
| 3 | **Play**, |
| 4 | or drag the slider. |
| 5 | The density over time; the dashed line is this run's mean. |
| 6 | **Results**: the final value, **this run**'s mean with a block-averaged standard error (the first 25 % of the production stage is dropped as equilibration), and the **replica group**: the mean ± standard error over the replicas, which is the number to report. |
| 7 | **Export Results**: the density as CSV, with lines recording where it came from, and as a figure (PNG and SVG), into `analysis/exports/` in the project. The job's own folder is not changed. |
| 8 | **Pipeline**: more analysis, such as an RDF, an MSD, crosslink density, free volume, images and videos of the trajectory. Chapter 9 explains it. |

## 1.9 The same job on a cluster

### Describe your cluster once

Choose **Run › Add Cluster…** (or **Add Cluster…** in the **Run On** list on the Jobs page).

![Add Cluster: the connection](img/gs-09-add-cluster.png)

| | |
|---|---|
| 1 | **Name**: the short name you will use for the cluster. |
| 2 | **Host**: the login node. |
| 3 | **Port**. |
| 4 | **User name**. |
| 5 | **Jump host**, if you reach the cluster through a gateway. |
| 6 | **Scheduler**: SLURM or PBS, or detected. |
| 7 | **Continue**. |

1. **Connection**: a short **Name** you will use for the cluster, the login node's **Host**, your **User name**,
   a **Jump host** if you reach the cluster through a gateway, and the **Scheduler** (SLURM or PBS; MolForge can
   detect it). Press **Continue**.
2. **Authentication**: MolForge recommends creating a new ed25519 key for itself and installing it on the cluster.
   You can instead use an existing key, the SSH agent, or a password with MFA every time. You sign in once
   (password and, if your cluster uses it, Duo or another one-time code); one-time codes are never stored, and a key's
   passphrase or a password you choose to remember goes to Windows Credential Manager. Press **Connect and Detect**.

   ![Add Cluster: authentication](img/gs-10-add-cluster-auth.png)

   | | |
   |---|---|
   | 1 | A new ed25519 key for MolForge, installed on the cluster (recommended). |
   | 2 | An existing private key, |
   | 3 | the SSH agent, |
   | 4 | or a password with MFA every session. |
   | 5 | The existing key's file. |
   | 6 | An optional passphrase for the new key. |
   | 7 | **Remember my password in Windows Credential Manager**. |
   | 8 | **Connect and Detect**. |

   **What MolForge keeps, and where.** **Add Cluster…** stores the host, your user name, the scheduler, and your key
   or a password with MFA:
   - the profile itself is a readable file, `~/.molforge/clusters/<name>.toml`, and holds no secret;
   - the key MolForge creates, a key's passphrase, and a password you ask it to remember go to Windows Credential
     Manager, and stay there until you remove them there;
   - one-time codes (Duo and the like) are never stored; you type them each time you sign in.

3. **Review**: MolForge signs in and *reads* what the cluster offers, changing nothing: the scheduler and its
   partitions, the LAMMPS modules, and for the one you pick, its version, packages and accelerators. Check the
   **Remote work folder** (where jobs run), the **LAMMPS module** and the **Launcher**, then press **Save Cluster**.
   If the cluster has several LAMMPS builds, pick another module and press **Detect Again with This Module**.

### Several LAMMPS builds: environments

The module MolForge detected is the cluster's first LAMMPS environment, `module`. Others are added in **Run ›
Clusters… › LAMMPS Environments…**:
- a conda environment (its path and the `lmp` in it);
- a custom binary (its path, and the modules and variables it needs);
- a build kit that MolForge writes for you.

MolForge never connects to find out what such a build contains. Instead:
1. **Write Probe Script…** writes a read-only script. You run it on the cluster, as a short GPU job if it is a CUDA
   build.
2. **Import Probe Output…** reads what it printed: the packages and styles, the version and git commit, the MPI it
   loads and whether `srun` can start it (otherwise jobs use `mpirun`), the CUDA architecture and the Python
   packages.

**A build kit** (**New Build Kit…**, or `molforge cluster env-build`) builds LAMMPS with MACE through ML-IAP, from
the pins of a build that passed MolForge's MACE validation: LAMMPS at a fixed commit, torch for CUDA 13.0, and the
matching mace-torch and cuEquivariance. Choose the **Toolchain**:
- **Cluster modules** (recommended on a cluster). The compiler, MPI and CUDA come from the cluster's modules. Give the
  compiler module; the MPI module defaults to the one loaded at login, and CUDA to the profile's CUDA 13 module.
- **Conda only**, for a machine without modules, such as a fresh Linux or WSL. Everything comes from conda-forge,
  with MPICH for MPI, so it is meant for one node.

The paths, account, host and modules are filled in from your cluster profile when the kit is written. A kit holds
scripts and environment files only. Its build script downloads the LAMMPS source and compiles it where you run it, so
no LAMMPS program is ever shipped. Each kit includes LAMMPS's licence notice (`LAMMPS-NOTICE.txt`) and the GPLv2 text
(`LAMMPS-LICENSE.txt`).

On **Jobs**, the **LAMMPS** field chooses the environment; the job is checked against that build's packages and
styles. A conda job script activates the environment by its path. It unloads only the modules that conflict with it,
never everything. Each run records the environment, including a hash of its `conda env export`.

### Two ways to send a job

On **Jobs**, pick your cluster in **Run On**. The inspector shows the request: **Partition**, **Nodes**, **MPI
tasks**, **CPUs per task**, **GPUs**, **Wall time** and **Account**, and under them what MolForge knows about the
cluster's LAMMPS.

![The Jobs page with a cluster selected](img/gs-11-jobs-cluster.png)

| | |
|---|---|
| 1 | **Run On**: your cluster. |
| 2 | **LAMMPS**: the cluster's LAMMPS environment (below). |
| 3–9 | **Partition**, **Nodes**, **MPI tasks**, **CPUs per task**, **GPUs**, **Wall time** and **Account**, the allocation the job is charged to. The account is required: every job script MolForge writes names it. |
| 10 | What MolForge knows about that LAMMPS: its version, module and accelerators, and the work folder. |
| 11 | **Export Job Bundle**. |
| 12 | **Submit to *cluster***. |
| 13 | **Refresh Cluster Jobs**. |
| 14 | **Fetch Results**. |

- **Submit to *cluster*** (the blue button). MolForge connects with your credentials, uploads the job, submits it,
  checks its state every 30 seconds while the window is open (and again when you reopen the project), and downloads
  the results when it ends. **Refresh Cluster Jobs** asks again now; **Fetch Results** downloads by hand.
- **Export Job Bundle**. MolForge makes no connection at all. It writes a folder in `bundles/` with the inputs, the
  job script (`job.slurm`), `submit.sh`, and a `README.txt` with the exact commands to upload, submit, watch the job
  and copy the results back. You run those commands yourself.
  When they're running, **Check Bundle Jobs** and **Fetch Finished Jobs** on the Jobs page sign in and do the
  watching and copying back for you, for bundles you submitted by hand too (§8.7).

![A job bundle written to bundles/](img/gs-12-bundle-exported.png)

| | |
|---|---|
| 1 | One bundle per replica, *exported*. |
| 2 | Where they were written, and the steps that follow. |

### Running the bundle's commands: the This PC terminal

The bundle's commands start on your PC (`scp` the folder up, `ssh` to submit), so they belong in a terminal on this
PC, not in a shell on the cluster. **Run › New Terminal on This PC** (Ctrl+Alt+T) opens Git Bash in the project
folder. In it, your clusters' names from MolForge work as `ssh` host names, with the same key, port and jump host:

```bash
scp -r bundles/<job id> mycluster:/work/you/molforge/
ssh mycluster "cd /work/you/molforge/<job id> && bash -l submit.sh"
```

Windows paths such as `C:\Users\...` in the README's commands are converted for Git Bash automatically. Password and
Duo prompts appear in the terminal as usual.

![The This PC terminal](img/gs-13-terminal.png)

| | |
|---|---|
| 1 | The terminal's tab in the bottom panel. |
| 2 | Git Bash in the project folder. |

**Run › New Terminal…** (Ctrl+Shift+T) instead opens a shell *on* a cluster, for work there (`squeue`, editing a job
script, looking at output).

### Bring the results back

When the job has ended (the README's watch command prints the exit code; 0 means success), either let MolForge
fetch it or copy it yourself:

- **Fetch Results** (job selected) signs in with your cluster profile, copies the job's folder into the project's
  `results/<job id>/` and imports it. Fetching again copies only the files that changed, so you can also look at a
  run that is still going. Checkpoints (`ckpt_*.data`) stay on the cluster, where `continue.sh` needs them;
  `molforge fetch <project> <job id> --checkpoints` copies them as well.
- **Fetch Finished Jobs** does the same for every job bundle of the project whose run has ended, signing in once
  per cluster. Jobs still running are listed and left alone. In a terminal: `molforge fetch <project>`.
- **Import Results** is for a folder you copied back yourself with the README's last command.

MolForge signs in only when you press one of the Fetch buttons. Importing reads the scheduler output and the
LAMMPS log, records whether the job completed, failed or ran out of wall time (with the reason, when it can find
one), and opens the result in **Analyze** like a local run. For a property protocol it also runs the analysis.

![The bundle's results imported](img/gs-14-imported.png)

| | |
|---|---|
| 1 | The job, now *completed*, with its final density. |
| 2 | **Fetch Results**. |
| 3 | **Fetch Finished Jobs**. |
| 4 | **Import Results**. |
| 5 | The import's result. |
| 6 | The Log: the LAMMPS build that ran the job on the compute node. |

### Measuring a property: property protocols

On **Protocol**, the **Property protocol** menu (under Create Density Protocol) offers ready-made protocols for the
current system: **Glass transition (cooling scan)**, **Stress relaxation (step strain)** and, for a network with
exchange reactions, **Exchange rate against temperature**. Choose one and:

1. Set its values in the form in the inspector (temperatures, rates, hold lengths), and the number of replicas
   (3 by default). The jobs appear as stages and script; pick a job above the editor to see or edit it. Your edits
   are kept for that job; your system's own protocol is not changed.
2. Read the **Preflight** panel. It checks the charges, the temperature against the system's Tg (a relaxation
   protocol needs one: run the Tg scan first, or enter a value with its source), the replicas' networks, the smoke
   test, and the cost on the chosen cluster and allocation. Anything marked ✕ must be fixed first; ⚑ asks you to
   confirm.
3. For a crosslinked network, each replica needs its own network. **Replica networks** builds the missing ones here
   or as cure bundles for the cluster.
4. Press **Run Smoke Test** (each job runs here in a few seconds to minutes, all lengths scaled down), then
   **Run Locally** or **Export Bundles**. The smoke test also runs by itself before a run or export if it has not
   passed for the current script.

When the results come back (Fetch Results), MolForge analyses them: Tg with its fits, or the stress plateaus with
the two-strain check first, or the exchange rate at each temperature with its Arrhenius fit. Every exchange run is
also checked for network conservation (the same atoms, types, bonds and net charge after the exchange);
**Analyze › Network Conservation Report** lists them per mechanism.

**Welding of two slabs.** The **Welding** protocol asks whether exchange reactions bond two pieces of a network
together. It runs on a *weld stack*: in **Build › Crosslinked Network**, set **Form** to **Weld stack**.
- **The stack:** MolForge packs and cures two slabs of the counts you give, each on its own between repulsive walls,
  so no bond is cut. It then stacks them in a box that is periodic along z. That gives two interfaces and no vacuum.
- **The jobs:** each replica runs two jobs from the same stack, exchange off and exchange on. Each job closes the gaps
  (pressure along z only; the slabs keep their in-plane cell), holds at the temperature while it records the density
  profile of each slab, then pulls the stack apart along z.
- **The results:** exchange on is compared with exchange off, replica by replica, on four measures:
  - the bonds across the interfaces, per nm²;
  - the interdiffusion width and overlap;
  - the pull's peak stress;
  - the work of separation.

  Each measure gets one of three outcomes: *welds*, *inconclusive* or *fail*. A check comes first: with exchange
  off, no bond may cross an interface. Each pull also reports where the stack broke, at an interface or inside a
  slab.
- **The replicas:** each needs its own stack. **Replica networks** builds them here, or exports two slab cure
  bundles per replica; the stack is made when both are back.

## 1.10 What you have on disk

```
my_first_project/
  molforge.toml        the project
  structures/          molecules (ethanol.cjson)
  system/              the box: data.ethanol, system.cjson
  forcefield/          ethanol.params, every line with its source
  protocol/            in.ethanol, the LAMMPS input
  jobs/<job id>/       local runs: a hash-locked copy of the inputs, log.lammps, dump files, density.csv
  bundles/<job id>/    job bundles for a cluster
  results/<job id>/    cluster results copied or fetched back
  analysis/            exports
  .molforge/           MolForge's state and caches (not under git)
```

Each job keeps an exact copy of the inputs it ran with, so a result can always be traced to its files. The project is
a git repository: MolForge commits the inputs each time it starts a job, so the history shows what every job ran
with. **File › Reveal Project Folder** opens the folder in Explorer. You can edit
any file outside MolForge; it notices, and it never overwrites an edited file without asking. The **Code** page edits
them inside MolForge.

## 1.11 In the window and on the command line

Every step of this chapter also runs from a terminal; `molforge slice` does sections 1.3 to 1.7 in one command.

| In the window | On the command line |
|---|---|
| **File › New Project…** | `molforge new my_first_project` |
| **Build Molecule**, **Assign Force Field**, **Pack Box…**, **Create Density Protocol** | `molforge slice my_first_project --species CCO:60 --species tip3p:150 --no-run` |
| the box's density, the protocol's lengths | `--density 0.7 --nvt-ps 20 --npt-ps 100` |
| **Run Locally** (accelerator, threads, replicas) | `molforge run my_first_project --accel gpu --threads 4 --replicas 3` |
| the density plot and its CSV | `molforge analyze my_first_project/jobs/JOB_ID` |
| **Run › Add Cluster…** | `molforge cluster add mycluster --host login.hpc.example.edu --user you` |
| **Export Job Bundle** | `molforge bundle my_first_project --cluster mycluster --walltime 60 --account hpc_alloc_A` |
| **Submit to *cluster*** | `molforge submit my_first_project --cluster mycluster --walltime 60 --account hpc_alloc_A` |
| **Fetch Results**, **Fetch Finished Jobs** | `molforge fetch my_first_project JOB_ID`, `molforge fetch my_first_project` |
| **Import Results** | `molforge import-results my_first_project JOB_ID` |
| **Job history** | `molforge jobs my_first_project` |

[Chapter 11](11-command-line.md) lists every command and option.

Next: Chapter 2 tours the window in detail. To go straight to your own system, [Chapter 3](03-building-molecules.md) (molecules), Chapter 4 (force
fields and charges) and [Chapter 6](06-reactions-and-networks.md) (reactions and networks) are the ones to read.
