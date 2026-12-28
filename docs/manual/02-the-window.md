# 2. The window

This chapter is the reference for MolForge's window: what each part is, every menu command and what it does, the
keyboard shortcuts, and the ways to reach the same command (menu, keyboard, the command palette, the command line, the
Python console). The chapters after it explain the work itself; this one tells you where everything is.

Contents: [2.1 The parts of the window](#21-the-parts-of-the-window) ·
[2.2 The pages](#22-the-pages) · [2.3 Menus](#23-menus) · [2.4 Keyboard shortcuts](#24-keyboard-shortcuts) ·
[2.5 The command palette](#25-the-command-palette) · [2.6 Background tasks](#26-background-tasks-activity) ·
[2.7 Undo and redo](#27-undo-and-redo) · [2.8 The 3D views](#28-the-3d-views) ·
[2.9 Dialogs that open on their own](#29-dialogs-that-open-on-their-own) ·
[2.10 One command, five ways](#210-one-command-five-ways)

## 2.1 The parts of the window

![The window on the Build page, Chapter 1's box open](img/wn-01-window.png)

| | Part | What it is | Show or hide |
|---|---|---|---|
| 1 | **Rail** (the sidebar) | the six pages, in the order of the work: Build, Force Field, Protocol, Jobs, Analyze, Code. Ctrl+1 … Ctrl+6 switch to them. | **View › Hide Sidebar** (Ctrl+Alt+S) |
| 2 | **Project and page** | the project's name and the page you are on | always shown |
| 3 | **Search commands…** | opens the command palette (§2.5); Ctrl+K | always shown |
| 4 | **Activity** | the count of background tasks; click it for the list (§2.6) | always shown |
| 5 | **Primary action** | the next step on the page you are on. Its label changes with the page (table in §2.2). Ctrl+Return presses it. | always shown |
| 6 | **Thermodynamic path** | a strip showing the protocol's temperature against time, stage by stage. While a job runs here, the measured temperature is drawn over it. Click a stage to open it on the Protocol page. | **View › Hide Thermodynamic Path** |
| 7 | **The page** | here the Build page's 3D view, with its controls above it | |
| 8 | **Inspector** | the right-hand column of a page: the settings of what is selected (the molecule, a stage, a modifier, a job's resources) | **View › Hide Inspector** (Ctrl+Alt+I) |
| 9 | **Bottom panel** | **Log**: everything MolForge did and every warning, in order. **Terminal**: shells on this PC or on a cluster (§8.10). | **View › Hide Bottom Panel** (Ctrl+J); **Run › Maximize Terminal** (Ctrl+Alt+M) gives the terminal the whole window |
| 10 | **Status bar** | on the left, short messages that do not need to stay (a file saved, a task's result); on the right, the project's folder, its git branch and the LAMMPS in use | always shown |

The window's text follows the system's text size. **View › Zoom In** (Ctrl++), **Zoom Out** (Ctrl+-) and **Actual
Size** (Ctrl+0) change MolForge's size only. Light and dark appearance follow Windows' setting.

## 2.2 The pages

Each page is one step of the work. Pages fill as the project gets further: the Protocol page needs a box, Analyze
needs a run.

| Page | What it holds | Primary action | Chapter |
|---|---|---|---|
| **Build** | the molecule or the box in 3D. Above the view: the SMILES field and name, the **Library…** list, **Build Molecule**, **Import…**, **Sketch…**, **New Drawing**, and **Navigate** / **Draw** for drawing in 3D. **Molecule** / **Box** switches between the current molecule and the packed box. The inspector: the molecule's composition, geometry optimisation (**Force field**, **Max steps**), **Pack Box…** and **New Network…**. With nothing built, the page offers **Use Ethanol**, **Draw in 3D**, **Import File…** and **Sketch in 2D…**. | **Optimize Geometry** | 3, 5, 6 |
| **Force Field** | the atom types and parameters of the current molecule: tabs **Atoms**, **Atom types**, **Bonds**, **Angles**, **Dihedrals**, **Impropers**, each row with its source and, for estimated terms, its penalty. The inspector: **Force field** (GAFF2, OPLS-AA, PCFF, COMPASS, INTERFACE FF, or an ML potential), **Charges**, the opt-ins (**Accept equivalent-type substitutions**, **Allow analog parameters**), **Cores for QM on this computer**, **Submit QM to Cluster…**, **Export QM Job Bundle…** and **Finish from QM Results…** | **Assign Force Field** | 4 |
| **Protocol** | the stages on the left (**+ Minimize**, **+ NVT**, **+ NPT**, **+ Plugin Stage**, **Remove Stage**; drag to reorder), the LAMMPS input in the middle, and the selected stage's settings in the inspector. **Create Density Protocol**, **Delete Protocol…**, **Long-range dispersion**, and **Property protocol** (density, Tg, stress relaxation, exchange rate, welding). | **Validate Protocol** | 7 |
| **Jobs** | where to run (**This PC**, a cluster, or **Add Cluster…**), the hardware (**GPU**, **CPU (OpenMP)**, **Serial**, **Threads**), **Replicas**, a cluster job's resources and **Export Job Bundle**; the running job's **LAMMPS output** and **Cancel Job**; the **Job history** with **Refresh Cluster Jobs**, **Fetch Results**, **Fetch Finished Jobs** and **Import Results** | **Run Locally**, or **Submit to *cluster*** when a cluster is chosen | 8 |
| **Analyze** | the run's frames in one or four 3D views with a frame slider and **Play** / **Pause**; the pipeline of modifiers (**Add Modifier**, **Presets**, **Save Pipeline…**, **Open Saved**; per modifier **Compute**, **Cancel**, **Move Up**, **Move Down**, **Remove**); a modifier's results as **Plot** and **Table**; **One View**, **Four Views**, **Render Image…**, **Render Video…** | **Export Results** | 9 |
| **Code** | the project's files on the left, the selected file in an editor on the right. What you save here is what MolForge uses (§7.4). | **Save File** | 7, 10 |

## 2.3 Menus

Every command in the menus is also in the command palette (§2.5); one list feeds both. A menu command that needs
something first (a molecule, a box, a project) says so in the log rather than doing nothing.

### File

![The File menu](img/wn-02-menu-file.png)

| Command | Shortcut | What it does |
|---|---|---|
| **New Project…** | Ctrl+N | Choose an empty folder; MolForge adds its sub-folders and a git repository and opens it. |
| **Open Project…** | Ctrl+O | Open a project folder and restore where you left it: the molecule, the box, the force-field assignment, the protocol, the job history. Cluster jobs that were unfinished are checked at once. A folder that is not a project is turned into one only after you confirm. |
| **Import Structure…** | Ctrl+I | Read a structure file (PDB, XYZ, MOL/SDF, MOL2, CML, CIF, Chemical JSON, ORCA or Gaussian output, LAMMPS data, and formats from enabled plugins) as the current molecule (§3.5). |
| **Import QM Result…** | | Read an ORCA output, a Gaussian log or a formatted checkpoint, or a QM bundle copied back into `results/` (choose its `job.out`), and show its summary. **Open Geometry as Molecule** makes its geometry the current molecule; **Save Training Set…** writes it as extended XYZ for MACE. |
| **Save File** | Ctrl+S | Save the file open on the Code page. |
| **Reveal Project Folder** | | Open the project's folder in File Explorer. |
| **Export Citations…** | | Write a BibTeX file of the papers to cite for what the project used (its force fields, charges, the programs that built, packed and cured it, LAMMPS, ORCA, the analysis libraries), each with a comment saying what it was used for, and list them ([§13.14](13-examples.md#1314-citing-what-you-used)). |
| **Quit** | Alt+F4 | Close MolForge. Jobs running on a cluster keep running; MolForge asks their scheduler when you open the project again. |

### Edit

![The Edit menu](img/wn-03-menu-edit.png)

| Command | Shortcut | What it does |
|---|---|---|
| **Undo** | Ctrl+Z | Undo the last change to the molecule (§2.7). |
| **Redo** | Ctrl+Y | Redo it. |
| **Settings…** | | The programs MolForge found, with their paths. To install what is missing, use **Window › Tools Setup…**. |

### View

![The View menu](img/wn-04-menu-view.png)

| Command | Shortcut | What it does |
|---|---|---|
| **Hide Sidebar** | Ctrl+Alt+S | Hide or show the rail of pages. |
| **Hide Bottom Panel** | Ctrl+J | Hide or show the Log and Terminal. |
| **Hide Thermodynamic Path** | | Hide or show the temperature strip. |
| **Hide Inspector** | Ctrl+Alt+I | Hide or show the inspector column on every page. |
| **Zoom In**, **Zoom Out**, **Actual Size** | Ctrl++, Ctrl+-, Ctrl+0 | MolForge's text and controls larger or smaller. |
| **Show Build** … **Show Code** | Ctrl+1 … Ctrl+6 | Go to that page. |
| **Command Palette…** | Ctrl+K | Search every command by name (§2.5). |

The menu names change to **Show Sidebar**, **Show Inspector** and so on while a part is hidden.

### Build

![The Build menu](img/wn-05-menu-build.png)

| Command | What it does | See |
|---|---|---|
| **Build Molecule from SMILES** | The SMILES in the Build page's field as a 3D molecule (RDKit ETKDG, then MMFF94). | §3.2 |
| **New Drawing** | An empty molecule to draw in 3D. | §3.4 |
| **2D Sketcher…** | Draw in 2D (Ketcher); the drawing comes back as a 3D molecule. | §3.3 |
| **Add Hydrogens** | Hydrogens on every atom that has room for them. | §3.4 |
| **Clean Up Geometry** | Relax a drawing with MMFF94 (UFF when MMFF94 has no parameters). | §3.4 |
| **Optimize Geometry** | Optimise the molecule with the inspector's force field and step limit. | §3.6 |
| **Pack Box…** | Choose species, counts and the density, then pack the box with Packmol. | Chapter 5 |
| **Import Typed Structure (.car/.mdf)…** | Read a structure whose atoms already carry PCFF or COMPASS types (Materials Studio files). | §4.11 |
| **Import LigParGen Output…** | Read a folder of LigParGen files made elsewhere as an OPLS-AA molecule; its terms are checked against your local BOSS tables, or imported labelled unchecked only if you ask. | §4.11 |
| **Crystal…** | Read a crystal (CIF, POSCAR, extended XYZ): its space group, kind and molecules; a supercell or an orthogonal cell. A molecular crystal is typed per molecule. | §3.9 |
| **Cleave Surface…** | Cut the crystal along (h k l): the terminations, what each cuts and its polarity, then the slab. | §3.9 |
| **Powder Pattern of a Crystal…** | The powder X-ray (or neutron) pattern of the open crystal, with its peak table, cell refinement and size and strain, in its own window. | §9.13 |
| **Stack Layers…** | Stack slabs along z, their lateral cells matched by surface supercells with the strain shown. | §3.9 |
| **Copolymer…** | Copolymer chains from several monomers (random, terminal model, alternating, block, gradient, explicit, graft), each chain its own sequence, typed, charged and packed. | §3.7 |
| **Mesoscale (Coarse-Graining)…** | The coarse-graining steps (targets, IBI fit, checks, scattering, big melts, entanglements, back to atoms, DPD blends) in one window: each step's form is its `molforge cg-*` command's options, and the window shows the command it runs. | §13.26 |
| **Carbon Nanostructure…** | Graphene, graphite (bulk or a (001) slab) or a single- or multi-walled nanotube, periodic, typed GAFF2 `ca` at charge 0. | §3.9 |
| **INTERFACE FF Model…** | A mineral or surface model from INTERFACE FF's library. | §4.12 |
| **Build Interface…** | Pack molecules against a surface: the open slab, cellulose Iβ or graphite (001). | §4.12 |
| **Use Structure as Box** | Use the current structure (a periodic crystal, a typed structure) as the box, without packing. | §3.8 |
| **Export to QM…** | The current molecule as an ORCA job, run here or written as a bundle. | §2.10, Chapter 11 `qm export` |
| **Export Box Region to QM…** | A region of the box around atoms you choose, capped with hydrogen link atoms, as an ORCA job. | Chapter 11 `qm region` |
| **Sample and Label Box Regions…** | Cut neutral regions around random atoms of the box and label them with energies and forces, for MACE fine-tuning. | Chapter 11 `finetune labels` |

### Force Field

![The Force Field menu](img/wn-06-menu-forcefield.png)

| Command | What it does | See |
|---|---|---|
| **Assign Force Field** | Type the molecule and compute its charges with the inspector's settings. | §4.1 |
| **Allow Analog Parameters** | Tick the opt-in to parmchk2's estimated terms (penalty > 0), then assign again. | §4.3 |
| **Install Force Field Data…** | Download a force field's data after reading its terms (OPLS-AA, PCFF, COMPASS, INTERFACE FF). | §4.11 |
| **Potential Manager…** | The ML and many-body potentials: import your own files, download a listed model, see each one's licence and checksum. | §4.13 |
| **Penalty Audit…** | Every estimated term, how often it acts, and the plans to fit it from QM (**Fit Term**). | §4.12 |
| **Fine-Tune MACE Model…** | A training set from the project's QM results, then a fine-tune bundle (one GPU job per seed). | Chapter 11 `finetune` |
| **Import Fine-Tuned Model…** | Read a finished fine-tune bundle: the models go into the Potential Manager with their test errors. | Chapter 11 `finetune import` |
| **Submit QM to Cluster…** | Send RESP's QM steps to a cluster, charged to the allocation you name; the Jobs page follows the job and the charges finish here when it is fetched. | §4.7 |
| **Export QM Job Bundle…** | The same QM steps as a bundle you take to the cluster yourself. | §4.7 |
| **Finish from QM Results…** | Finish the charges from a QM bundle copied back into `results/`. | §4.7 |

### Protocol

![The Protocol menu](img/wn-07-menu-protocol.png)

| Command | Shortcut | What it does |
|---|---|---|
| **Create Density Protocol** | | Minimise, NVT warm-up, NPT: the protocol Chapter 1 uses. |
| **Delete Protocol…** | | Removes the system's protocol file (kept in git history); the data and parameters stay. |
| **Add Minimize Stage**, **Add NVT Stage**, **Add NPT Stage**, **Add NVE Stage** | | Add a stage at the end of the protocol (drag it in the stage list to move it). |
| **Validate (Dry Run)** | | Let LAMMPS read the script and run zero steps here, so mistakes show before a job is queued (§7.7). |
| **Show Code** | Ctrl+E | Go to the Code page. |

### Run

![The Run menu](img/rj-05-run-menu.png)

| Command | Shortcut | What it does |
|---|---|---|
| **Run Locally** | | Stage the protocol as a job and run it on this PC. |
| **Cancel Job** | | Stop the job running here. |
| **Run with ML Potential Here (ASE)…** | | A single point, relaxation or short MD with an ML potential through ASE on this PC (§4.13). |
| **Submit to Cluster** | Ctrl+Shift+Return | Submit to the cluster chosen on the Jobs page (or the first one; **Add Cluster…** when there is none). |
| **Refresh Cluster Jobs** | Ctrl+R | Ask each cluster's scheduler about the unfinished jobs. |
| **Fetch Results** | | Download the selected job's results and import them. |
| **Fetch Finished Jobs** | | Download and import every finished job bundle of the project. |
| **New Terminal…** | Ctrl+Shift+T | A shell on a cluster, in the bottom panel. |
| **New Terminal on This PC** | Ctrl+Alt+T | A shell here, in the project's folder (§1.9). |
| **Maximize Terminal** | Ctrl+Alt+M | The terminal fills the window; again to restore. |
| **Add Cluster…** | | Describe a cluster once: host, user, key, then auto-detection (§1.9). |
| **Clusters…** | | The saved cluster profiles and their LAMMPS environments. |

### Analyze

![The Analyze menu](img/wn-08-menu-analyze.png)

| Command | What it does |
|---|---|
| **Open Job Folder…** | Open a run (a job folder or a results folder) on the Analyze page. |
| **Add Modifier ›** | The modifiers by group (General, Polymer & Network, and groups from enabled plugins). |
| **Presets ›** | Replace the pipeline with a ready one (§9.5). |
| **Compute Selected Modifier**, **Compute All**, **Cancel Computation** | Compute whole-trajectory modifiers in the background. |
| **Save Pipeline…** | Save the pipeline as a script in `analysis/`, which `molforge analyse` runs without the window. |
| **Export Results** | Every result as CSV with provenance lines, and figures as PNG and SVG. |
| **One View**, **Four Views** | The active view alone, or Top, Front, Left and Perspective. |
| **Render Image…**, **Render Video…**, **Cancel Rendering** | The active view as a PNG, or a frame range as MP4, WebP or GIF (§9.8). |
| **Property Modules ›** | Apply a property module to the open folder, with its analysis, report and curves in the Property panel (§9.11): **Glass transition (cooling scan)**, **Stress relaxation (step strain, exchange off and on)**, **Exchange rate against temperature**, **Welding of two slabs (exchange off and on; pull test)**, **Liquid validation (density and heat of vaporisation)**, **Tensile test (Young's modulus, Poisson's ratio, yield)**, **Elastic constants (finite ± strains)**, **Shape-memory cycle (fixity and recovery, exchange off and on)**, **Work of adhesion (surface–matrix interaction energy)**, **Interfacial shear strength (spring-driven sliding)**, **Thermal expansion (equilibrium NPT at each temperature)**, **Cohesive energy density (liquids and uncured mixtures)**, **Self-diffusion (liquids)**, **Ionic conductivity (electrolytes)**, **Shear viscosity (liquids, time-decomposition method)**, **Thermal conductivity (rNEMD; Green–Kubo for liquids)**, **Dielectric constant (dipole fluctuations; liquids and uncured mixtures)**, **Surface tension (liquid slab, Kirkwood–Buff)**, **Creep (constant tensile stress, recovery)**, **Thermal degradation (ReaxFF)**, **Sorption (GCMC)** (opens by itself on a sorption folder), **Gas transport (S, D, P)** (opens by itself on a returned gas-transport bundle). |
| **Powder Pattern…** | Open the powder pattern window (§9.13) for a crystal file, or compare it with a measured pattern. |
| **Network Conservation Report** | For exchange (vitrimer) runs: did each analysed hold keep its network? |
| **Export Region to QM…** | A region of the current frame around the selected atoms, as an ORCA job. |

### Window

![The Window menu](img/wn-09-menu-window.png)

| Command | Shortcut | What it does |
|---|---|---|
| **Minimize** | Ctrl+M | Minimise the window. |
| **Activity** | | The background tasks, with **Cancel** for each (§2.6). |
| **Python Console** | | IPython in the window's own process: work on the open project from code (Chapter 12). |
| **Plugins…** | | Plugins found, enabled or not, what each adds; enable or disable them (Chapter 12). |
| **Tools Setup…** | | The programs MolForge runs: found or not, licence, how it gets them, **Install** (§1.1). |

### Help

![The Help menu](img/wn-10-menu-help.png)

| Command | Shortcut | What it does |
|---|---|---|
| **User Manual** | F1 | This manual, as web pages in your default browser. They stay open on their own, beside MolForge or after it closes, with a search box and the chapter's sections in the sidebar. |
| **Report a Problem…** | | A zip to send when something goes wrong: your note, MolForge's version, your system, the programs it found, the plugins and its log. A preview shows every file first. Cluster settings, SSH files and allocations are never included, and your home folder and user name are replaced. |
| **About MolForge** | | Version, licence, plugin API version. |
| **Command Palette…** | | As Ctrl+K. |
| **Run Primary Action** | Ctrl+Return | Press the toolbar's primary action button. |

## 2.4 Keyboard shortcuts

| Keys | Command |
|---|---|
| Ctrl+K | Command palette |
| Ctrl+Return | The page's primary action |
| Ctrl+1 … Ctrl+6 | Build, Force Field, Protocol, Jobs, Analyze, Code |
| Ctrl+N, Ctrl+O | New Project, Open Project |
| Ctrl+I | Import Structure |
| Ctrl+S | Save File (Code page) |
| Ctrl+Z, Ctrl+Y | Undo, Redo |
| Ctrl+E | Show Code |
| Ctrl+Shift+Return | Submit to Cluster |
| Ctrl+R | Refresh Cluster Jobs |
| Ctrl+Shift+T, Ctrl+Alt+T | New Terminal (cluster), New Terminal on This PC |
| Ctrl+Alt+M | Maximize or restore the terminal |
| Ctrl+J | Bottom panel |
| Ctrl+Alt+S, Ctrl+Alt+I | Sidebar, Inspector |
| Ctrl++, Ctrl+-, Ctrl+0 | Zoom in, out, actual size |
| Ctrl+M | Minimise |
| F1 | User Manual |
| Alt+F4 | Quit |

## 2.5 The command palette

![The command palette with `qm exp` typed](img/wn-11-palette.png)

Ctrl+K (or a click on **Search commands…** in the toolbar) lists every menu command. Type part of a name and press
Return to run the first match, or use the arrow keys to choose. Each word you type must appear in the command's name;
the words can be in any order and need not be whole. A command that cannot run yet is shown greyed.

| You type | You get |
|---|---|
| `pack` | Pack Box… |
| `qm exp` | Export to QM…, Export Box Region to QM…, Export Region to QM… |
| `term` | New Terminal…, New Terminal on This PC, Maximize Terminal |
| `fetch` | Fetch Results, Fetch Finished Jobs |
| `render vid` | Render Video… |

The palette lists the shortcut beside each command, so it is also the quickest way to learn them.

## 2.6 Background tasks (Activity)

Long work runs in the background so the window keeps responding: typing and charges, packing, a local job, a
modifier's computation, a render, a fetch. **Activity** in the toolbar counts them (`◔ 2 tasks`); click it, or
**Window › Activity**, for the list. Each running task has **Cancel**, and the last finished ones say how they ended.
A task's messages also go to the Log.

Cancel asks the task to stop; it stops as soon as it can and says so in the Log. A cancelled job keeps its folder
and is marked cancelled in the job history.

## 2.7 Undo and redo

**Edit › Undo** (Ctrl+Z) and **Redo** (Ctrl+Y) step through the changes to the current molecule: atoms drawn or
deleted, bonds, hydrogens added, Clean Up, an optimisation, and edits made from the Python console with
`mf.edit(...)`. A new molecule (Build Molecule, Import, a new drawing) starts its own history.

What was made *from* the molecule can stop matching it after an undo, so MolForge drops it and says so in the Log:
the force-field assignment (when the molecule no longer carries its types) and the packed box. Assign and pack again
after you are done editing.

Files are not part of the undo history. The project is a git repository, and MolForge commits the project each
time it stages a job (the commit message starts "Stage job"), so the inputs of every job can be found again in its history even after
you change the files ([§10.5](10-projects-and-files.md#105-the-git-history)).

## 2.8 The 3D views

The views on Build and Analyze work the same way when **Navigate** is on (the default):

| Mouse | Result |
|---|---|
| left drag | rotate |
| Shift + left drag, or middle drag | move (pan) |
| wheel, or right drag up and down | zoom |
| Ctrl + left drag | spin around the line of sight |

**Draw** on the Build page turns the left button into the drawing tool (§3.4); the right button then rotates.

On Analyze, **Four Views** shows Top, Front, Left and Perspective together; the view you clicked last is the active
one, which **Render Image…** and **Render Video…** use.

## 2.9 Dialogs that open on their own

| Dialog | When | What to do |
|---|---|---|
| **Tools Setup** | the installed MolForge starts and an essential program (AmberTools, Open Babel, xtb, LAMMPS) is missing | **Install Missing Essentials**, then install LAMMPS from its own installer (**Open Website**) |
| **New Plugins** | MolForge found a plugin that you have not enabled or disabled yet | read its name and path; enable it only if you trust its source (Chapter 12) |
| **Not a MolForge Project** | you opened a folder without `molforge.toml` | **Yes** makes it a project (its files stay as they are) |
| Cluster sign-in | a command needs the cluster and your key is not enough | your password and MFA code go to the cluster only; MolForge does not keep them |
| **Something Went Wrong** | MolForge hit an error it did not expect | **Show Details** for the traceback; **Report a Problem…** to save it in a report. Errors that follow while it is open are counted in the same dialog |

Everything the Activity log shows, and every unexpected error, is also written to `molforge.log` in the `logs`
folder of `%USERPROFILE%\.molforge` (Windows) or `~/.molforge` (Linux and macOS). If MolForge closes by itself, the
last lines of `crash.log` in the same folder say where. **Help › Report a Problem…** packs both.

## 2.10 One command, five ways

Most of MolForge can be reached in several ways. Exporting the current molecule to ORCA is one example:

| Way | How |
|---|---|
| Menu | **Build › Export to QM…** |
| Keyboard | Ctrl+K, type `qm exp`, Return |
| Command line | `molforge qm export myproj --kind sp --level hf --here` (Chapter 11) |
| Python console | `mf.run(...)` with MolForge's ORCA functions (§12.3) |
| A bundle for the cluster | the same dialog with a cluster chosen, or `molforge qm export myproj --cluster mycluster --account hpc_alloc_A` |

And running the Chapter 1 density path:

| Way | How |
|---|---|
| The window | Build › **Use Ethanol** → Force Field › **Assign Force Field** → Build › **Pack Box…** → Protocol › **Create Density Protocol** → Jobs › **Run Locally** |
| Keyboard | Ctrl+1 … Ctrl+4 to move through the pages, Ctrl+Return for each page's primary action |
| Command line | `molforge slice myproj --smiles CCO --count 200` |
| Python console | `mf.build("CCO", "ethanol")`, then `t = mf.pack([(molecule, 200)], density=0.7); mf.wait(t)` |
