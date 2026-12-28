# 9. Analysis

**Analyze** opens a run's trajectory as a *pipeline*: a source at the top, then modifiers applied one after another,
the way OVITO works. Per-frame modifiers change each frame (select atoms, colour them, count neighbours); whole-trajectory
modifiers read every frame and give tables (an RDF, an MSD, the gel point). Every table exports to CSV with its
provenance, every plot to PNG and SVG, and a pipeline saves as a short Python file that runs without the window.

Everything runs on this PC, on files already there: a local run, or a cluster run after **Fetch Results**. Nothing
long runs in the window itself: frames are read and modifiers computed in the background, with progress in
**Activity** and a **Cancel** button.

## 9.1 Opening a run

When a run finishes, or you choose one in **Jobs**, Analyze opens it. **Analyze › Open Job Folder…** opens any folder
with LAMMPS output, inside a project or not.

MolForge picks the source from the files in the folder:

| The folder has | Source | Frames |
|---|---|---|
| `dump.<stage>.lammpstrj` (text or `.gz`) or `dump.<stage>.nc` (NetCDF) | **Dump source** | one per dump step |
| a cure: `bonds.cure.dump` and `reactions.cure.json`, no atom dump | **Topology source** | one per bond-dump step, on the data file's positions |
| only `log.lammps` | **Log source** | none: thermo columns only |

- **Topology** (types, masses, charges, molecules, elements) comes from the run's input data file, matched by atom ID,
  so a dump needs only `id`, positions and whatever else you want.
- **Bonds** come from the run's bond dumps when it wrote them (cures and bond-exchange holds do), else from the data
  file. Between two bond dumps a frame shows the earlier one's bonds, marked as carried forward.
- **Restarts** are joined: `dump.prod.lammpstrj` and its continuation `dump.prod.c50000.lammpstrj` are one trajectory,
  and the stopped run's frames after the restart step are dropped.
- **Precursor molecules.** After a cure, LAMMPS's `mol` holds the connected networks. The original monomers are in a
  file beside the data file, `<data>.units`, and appear as the column `mol0`.

When a run with a density opens, the **Time series (thermo)** modifier is computed at once from `log.lammps`, and the
**Results** card shows the final density, this run's mean with its block-averaged standard error, and the replica
group ([Chapter 8](08-running-jobs.md#83-replicas-and-statistics)).

![A density run open in Analyze](img/gs-08-analyze.png)

## 9.2 The pipeline

![The Analyze page with an RDF computed](img/an-01-rdf.png)

| | Control | What it does |
|---|---|---|
| 1 | **One View**, **Four Views** | One viewport or four (§9.8). |
| 2 | **Render Image…**, **Render Video…** | The active view as a PNG or a video (§9.8). |
| 3 | **The view's title** | Its menu: the view direction, Zoom All, cell, bonds, atom size (§9.8). |
| 4 | **The viewport** | The frame on the slider, after every per-frame modifier. Drag to rotate, right-drag or the wheel to zoom, middle-drag to pan. |
| 5 | **Play** and the slider | Steps through the frames (Space plays and stops); drag the slider to a frame. |
| 6 | **The frame** | Its number, its timestep and its time. |
| 7 | **Plot**, **Table**, **Property** | The selected modifier's results as a plot or a table; **Property** shows a property module's curves (§9.11). |
| 8 | **Table** | Which of the modifier's tables (an RDF has one, a gel point several). |
| 9 | **Plot** | Which column is plotted. |
| 10 | **The plot** | Against the table's first column. |
| 11 | **The source** | The source card (§9.1) with its frame count. Select it to see what was read. |
| 12 | **The switch** | Turns a modifier off (its input passes through) or on. |
| 13 | **The state** | Done (with its time), Cached, Computing with its progress, Not computed, Cancelled, Error, or Off. |
| 14 | **Add Modifier** | Inserts a modifier below the selected card. |
| 15 | **Presets** | Replaces the pipeline with a ready one (§9.5). |
| 16 | **Save Pipeline…** | Writes the pipeline as a Python file (§9.7). |
| 17 | **Open Saved** | A menu of the project's saved pipelines. |
| 18 | **Settings** | The selected card's settings (below). |
| 19 | **Export Results** | Every computed table and figure, with provenance (§9.6). The Results card has the same button. |

The **Pipeline** card lists the source and the modifiers, top to bottom. Each card has an on/off switch, its kind
(*per frame* or *whole trajectory*), and its state: **Done 12 ms**, **Cached**, **Computing 40%**, **Not computed**,
**Cancelled**, **Error** (the message is in the card's tooltip and under the pipeline), or **Off**.

- **Add Modifier** inserts below the selected card. **Move Up**, **Move Down** and **Remove** act on the selected one.
- **Settings** shows the selected modifier's settings. A value that does not make sense shows a message under the
  field and changes nothing.
- **Editing recomputes from that modifier down.** Each frame is cached after each modifier, so a change to the third
  modifier reuses what the first two did. Turning a modifier off passes its input through.
- Per-frame modifiers run on the frame you look at. Whole-trajectory modifiers wait for **Compute** (or **Analyze ›
  Compute All**); while one computes, its card shows the progress and **Cancel** stops it.
- **Results are remembered.** A whole-trajectory result is saved in the project's `.molforge/cache/analysis/`
  (MolForge's own settings folder for a run outside a project). Opening the same run with the same settings shows it
  as **Cached** without computing again. A changed file or setting computes again. The folder keeps to 2 GB, oldest
  first; deleting it is always safe.

Below the Pipeline card are the selected card's **Settings** and the **Results** card:

![The Settings and Results cards](img/an-05-settings.png)

| | Control | What it does |
|---|---|---|
| 1 | **The selected card** | Whose settings these are. |
| 2 | **A setting** | One row per setting. A value that does not make sense shows a message under the form and changes nothing. |
| 3 | **Compute** | Computes a whole-trajectory modifier. |
| 4 | **Cancel** | Stops it; the card shows **Cancelled**. |
| 5 | **Move Up** | Moves the selected modifier up one place. Everything from there down computes again. |
| 6 | **Move Down** | Down one place. |
| 7 | **Remove** | Takes the selected modifier out. |
| 8 | **The result** | What the selected result was computed on: here the bins, the frames, the grouping and how distances were binned. For a density run, the final density, the mean with its standard error, and the replica group. |
| 9 | **Export Results** | As in the top bar (§9.6). |

## 9.3 Modifiers

**Add Modifier** has two groups:

![Add Modifier: General (left) and Polymer & Network (right)](img/an-06-add-modifier.png)

### General

| Modifier | Kind | What it gives |
|---|---|---|
| **Select** | per frame | the atoms for which an expression is true (§9.4), as the column `selection`; **Invert** selects the others |
| **Assign colour** | per frame | a colour for the selected atoms (all atoms when nothing is selected), shown in the viewports and renders |
| **Compute property** | per frame | a new column from an expression, e.g. `sqrt(x**2 + y**2)` |
| **Coordination** | per frame | neighbours within a cutoff, optionally of given elements or types |
| **Clusters** | per frame | clusters by bonds or by a cutoff, numbered by size; a table of sizes and masses |
| **Bonds from distances** | per frame | bonds perceived from interatomic distances, replacing the frame's bonds; for runs without a bond list (ML potentials) |
| **Molecules by formula** | whole trajectory | molecules of each formula over time, and the molecules formed and lost between frames |
| **Radial distribution function** | whole trajectory | g(r) and n(r), total and per pair, averaged over frames |
| **Mean squared displacement** | whole trajectory | MSD against lag time per group, and D from a linear fit |
| **Density and composition profile** | whole trajectory | mass density, number density and fractions along x, y or z |
| **Time series** | whole trajectory | any expression per frame, e.g. `mean(coordination)` or `count(selection)` |
| **Time series (thermo)** | whole trajectory | columns of `log.lammps` against time |
| **Scattering: S(q), G(r), powder pattern** | whole trajectory | X-ray or neutron S(q) with each pair's share and G(r); or a crystal frame's powder pattern |

Definitions, written into every export:
- **RDF:** g(r) = pairs in the shell / ((N_A N_B − N_AB) / V × shell volume), with no self pairs. This is
  MDAnalysis's normalisation; OVITO's same-species partials are (N_A − 1)/N_A of these.
- **MSD:** averaged over time origins (by default chosen so at most about 20 are held in memory) for lags up to half
  the frames. Positions are unwrapped with image flags, with `xu yu zu`, or else by minimum-image steps between
  frames. D = slope / 6, fitted from 20 % to 80 % of the longest lag (**Fit from**, **Fit to**), in Å²/ps and
  m²/s.
- **Profile:** slabs are fractions of the cell, so they follow a box that changes under NPT or a pull.
- **Scattering** (ADR-0038):
  - **S(q)** is the Faber–Ziman total, S(q) = 1 + [I(q)/N − ⟨w²⟩] / ⟨w⟩², from every element pair's partial,
    weighted by X-ray form factors f(q) or neutron coherent lengths (Sears 1992; **Deuterate** H for neutrons). It
    tends to 1 at large q. For a molecular box it rises well above 1 at the first peak, because below the size of a
    molecule each molecule scatters as one unit.
  - **Route** `direct` (the default) sums exactly on the box's own reciprocal lattice, using up to **K per shell**
    k-vectors in each shell (500 by default). The noise falls as one over the square root of that number, and it
    also averages away over frames. Route `rdf` Fourier-transforms the partial g(r) to half the box with a Lorch
    window: faster, smoother, and labelled.
  - q below 2π/L of the box is not reported: a box says nothing about longer distances. The SE comes from block
    averages over frames (at least 4 frames).
  - Each `share_A-B` column is that pair's part of S(q) − 1, so a peak can be assigned. **G(r)** is
    (2/π) ∫ q [S(q) − 1] sin(qr) dq over the reported q, broadened by the cut at **Q max**.
  - **Mode** `powder` treats the first frame of the range as a crystal and draws its X-ray powder pattern (for a
    crystal file, the **Powder Pattern** window of §9.13 has more options) (pymatgen,
    kinematic, Lorentz-polarisation, no Debye–Waller) with pseudo-Voigt peaks of **Fwhm** (the full width at half maximum, ° 2θ), or of a
    Scherrer crystallite size (**Size nm**). It also lists every peak with its 2θ, q, d and hkl.
  - In S(q) mode the modifier also gives the **lab curve**: the box's intensity against 2θ at **Wavelength**, over
    **Two theta from**–**to**, as a diffractometer records it from an amorphous sample. The curve is
    ⟨w²⟩ + ⟨w⟩²(S − 1) per atom, with the X-ray polarisation factor. Lay it over a measured diffractogram of a glass
    or a liquid; the amorphous halo of an epoxy sits near 2θ ≈ 19° with Cu Kα. No absorption, Compton scattering or
    instrument background is included.
  - **Measured**: a two-column file (2θ for a powder pattern; q, or 2θ with **Measured x** `two_theta` against the
    lab curve, for S(q)) drawn beside the result after least-squares scaling, with R_wp over the shared range.
    This is not a Rietveld fit.
  - The command-line versions are `molforge xrd` and `molforge sq` (Chapter 11).

- **Bonds from distances** (ADR-0050): atoms i and j are bonded when 0.4 Å ≤ d ≤ r_i + r_j + 0.45 Å, with the
  covalent radii of Cordero et al. (2008). This is Open Babel's rule (`ConnectTheDots`). Open Babel then also
  removes an atom's longest bonds above its maximum valence; MolForge does not, since in a reactive run a briefly
  over-coordinated atom is part of what you are measuring. **Tolerance** and **Min distance** can be changed. The
  bonds are labelled `perceived (distance)` in every result that uses them. If the frame had bonds from a data
  file, the attributes `bonds matching`, `bonds extra` and `bonds missing` compare the two. On four GAFF2 runs
  (424 frames of P(S-co-nBA), EC/DMC, MMA and PEO), the perceived bonds equalled the topology in every frame.
  Put it first in the pipeline for a run on an ML potential (UMA, MACE): **Clusters** (by bonds), the network
  modifiers and **Molecules by formula** then use its bonds.
- **Molecules by formula**: the bonded clusters of each formula (Hill order: C, H, then alphabetical) in each frame
  of the range. **Top** keeps the most frequent formulas as columns and sums the rest as `other` (0 keeps all). The
  `changes` table counts the molecules formed and lost since the previous frame analysed, which is how reactions
  show up in a reactive run. The counts follow the frames' bonds, so the spacing of the frames limits what is seen:
  a molecule that forms and breaks between two frames is not counted.

A cutoff of half the box or more is refused (it would count an atom's own images).

### Polymer & Network

| Modifier | Kind | What it gives |
|---|---|---|
| **Crosslink density** | per frame | elastically effective junctions and strands, ν in mol/m³ and M_c, the percolation of the largest network |
| **Loops and dangling ends** | per frame | primary and secondary loops, dangling material and the cycle rank ξ |
| **Gel point** | whole trajectory | the conversion at the peak of the reduced weight-average size, the percolation conversion, and Flory–Stockmayer's prediction for the functionalities you give |
| **Radius of gyration** | whole trajectory | Rg per molecule (or per strand), its mean and distribution |
| **Free volume** | whole trajectory | the fractional free volume for a probe radius, cavity sizes, and a grid convergence check |
| **Bond-exchange events** | whole trajectory | exchange events per bond type, the fraction of original bonds intact, and a KWW fit |
| **Density against T (cooling scan)** | whole trajectory | the density at each temperature step of a Tg run, as the Tg analysis takes it |

How the network modifiers count:
- **Units** are the precursor molecules (`mol0`); a hydrogen bonded to one unit belongs to it.
- **Effective junctions** have at least three independent paths to the network after dangling ends are pruned
  (Scanlan–Case). A loop is counted once and flagged. ν = strands / (N_A V), M_c = ρ / ν, and ν = E′/3RT compares with
  DMA on the rubbery plateau.
- **Percolation** follows each bond's image shift, so a network that wraps the box in x only reports x.
- **Gel point** needs the functionalities for Flory–Stockmayer: **F a**, **F b** and the stoichiometric **Ratio**
  (for an epoxy–amine cure, 2 and 4).

![A cure's crosslink density and gel point](img/an-04-gel-point.png)

| | |
|---|---|
| 1 | **Topology source**: a cure with bond dumps and no atom dump. Its frames are the bond-dump steps on the data file's positions. |
| 2 | **Crosslink density**, per frame. |
| 3 | **Gel point**, whole trajectory, selected. |
| 4 | Its settings: the frames, and **F a**, **F b** and **Ratio** for Flory–Stockmayer. |
| 5 | The reduced weight-average size against the step. It peaks at the gel point and falls once the largest molecule is left out. |

- **Free volume** uses Bondi radii and a grid (0.5 Å by default). The first frame is also computed at half the
  spacing, and a change above 1 % is flagged (**Check every frame** does it for every frame). The standard error over
  frames is reported.

## 9.4 Expressions

Select, Compute property and Time series take expressions:

- columns: `type`, `mol`, `mol0`, `id`, `mass`, `charge`, `element`, `type_label`, any column a modifier above added
  (`coordination`, `cluster`, `selection`…), `x y z` and `xu yu zu`;
- per frame: `timestep`, `time_ps`, `n_atoms`, `volume`, `lx`, `ly`, `lz`;
- `+ - * / // % **`, comparisons, `in [...]`, `and`, `or`, `not`;
- functions: `abs sqrt exp log log10 sin cos tan arcsin arccos arctan arctan2 floor ceil round minimum maximum where
  clip`; in a time series also `mean sum min max std median count`.

Examples: `element == "O" and z > 20`, `type in [1, 3]`, `mol0 == 5`, `count(selection)`.

Expressions are read, never executed as Python: anything outside this list is refused with a message.

## 9.5 Presets

**Presets** replaces the pipeline with a ready one for the open run:

- **Density and thermo**: density, temperature and pressure from `log.lammps`.
- **Free volume against T**: for a Tg run, the density and the free volume at each temperature step. It needs atom
  snapshots from the cooling scan: set the scan stage's **dump ps** (off by default) before the run.

## 9.6 Results and export

Selecting a card shows its results under the viewports: **Plot** (choose the table and the column) and **Table**.

**Export Results** (the blue button) writes every computed table and figure to `analysis/exports/<pipeline or run>/`
in the project; job folders are never written to. Each CSV starts with comment lines that record the source files
and their sizes, the pipeline's hash, MolForge's version, the units, where the bonds came from, and each modifier's
settings and definition. Figures are PNG at 300 dpi and SVG.

**Export Frames…** writes whole frames of the run as extended XYZ for a fine-tune (ADR-0050), to
`analysis/exports/frames/<run>_frames.extxyz` with a `.json` record beside it. The dialog sets the rule:

- **count**: N frames evenly spaced, the first and last of the window included;
- **every**: every Nth frame;
- **random**: N frames drawn with a **Seed** (the same seed gives the same frames).

**From frame** and **To frame** set the window, for example to skip equilibration. Each frame's info line holds
`charge` and `spin` (the keys fairchem reads; spin is the multiplicity), the run, frame, timestep and time, and the
potential and task that made it. The charge and spin come from the run's fairchem chain when it has one, otherwise
from the dialog. No energies or forces are written: the frames are meant to be labelled (by ORCA, for example), not
to train on the model's own predictions. The per-frame modifiers above it in the pipeline are applied first. The
same export on the command line is `molforge frames` (Chapter 11).

A property protocol's job also shows its **Property** card beside Results and a **Property** tab beside Plot and
Table (§9.11).

## 9.7 Saving a pipeline and running it without the window

**Save Pipeline…** writes `analysis/analysis_<name>.py`. It is ordinary Python that calls MolForge, readable and
editable; **Open Saved** reads it back. A file you edited into something MolForge cannot read back (a loop, a
variable) still runs as written, and Analyze says so.

Run it without the window, for example on a cluster's login node after copying the project:

```
molforge analyse PROJECT_FOLDER NAME
```

It writes every result to `results/analysis/NAME/` (or `--out FOLDER`).

## 9.8 Viewports, images and videos

**Four Views** shows Top, Front, Left and Perspective (z up, as in OVITO); **One View** shows the active one (accent
border) alone. Click a view to make it active. Each view's title is a menu:

![A view's menu](img/an-07-view-menu.png)

- **View**: Top, Bottom, Front, Back, Left, Right, Perspective or Ortho;
- **Zoom All**: fit the atoms and the cell again;
- **Show Cell**, **Show Bonds**, **Atom Size** (per view);
- **Maximize**: show this view alone.

Drag to rotate, right-drag or the wheel to zoom, middle-drag to pan. All views show the same frame: a pipeline edit
or a new frame reaches every one.

![Oxygen atoms selected and coloured, four views](img/an-02-four-views.png)

| | |
|---|---|
| 1 | **Four Views**. |
| 2 | A view's title, with its menu. |
| 3 | The active view, with the accent border: the one renders draw. |
| 4 | **Select** with the expression `element == "O"` (§9.4). |
| 5 | **Assign colour**: the selected atoms in orange, in every view. |
| 6 | Select's settings: **Expression** and **Invert**. |

**Render Image…** draws the active view as a PNG:

![The Render Image dialog](img/an-08-render-image.png)

| | Field | What it does |
|---|---|---|
| 1 | **Viewport** | Which view is drawn (the active one at first). |
| 2 | **Size** | 1080p, 720p, 4K, a 4:3 print size, or your own width × height in pixels. |
| 3 | **Resolution (dpi)** | Recorded in the PNG for print; it changes no pixel. |
| 4 | **Background** | The view's colour, white, or transparent. |
| 5 | **Fit the camera to the atoms** | Zooms to the image's own shape (Zoom All). |
| 6 | **File** | In `analysis/renders/` by default; **Choose…** picks another. |
| 7 | **The note** | The pixels and the printed size in cm at that dpi. |
| 8 | **Render** | Draws it in the background. |

**Render Video…** draws a frame range with a fixed camera:

![The Render Video dialog](img/an-03-render-video.png)

| | Field | What it does |
|---|---|---|
| 1 | **Format** | MP4 (H.264), Animated WebP or GIF (below). |
| 2 | **Viewport** | Which view is drawn. |
| 3 | **Frames** | The first and the last frame. |
| 4 | **every** | Every n-th frame. |
| 5 | **Frame rate (fps)** | Frames per second of the video. |
| 6 | **Resolution** | 720p by default; 1080p, 4K or your own. |
| 7 | **Background** | As for an image. |
| 8 | **Keep the PNG frames** | Keeps the lossless frames beside the video. |
| 9 | **File** | In `analysis/renders/` by default. |
| 10 | **The estimate** | The expected file size, the frames and the length. |
| 11 | **Render** | Draws it in the background. |

- **MP4 (H.264)** is the default. It needs `ffmpeg` on your PATH (from ffmpeg.org; MolForge does not install it) and
  plays in PowerPoint, browsers and journal submission systems. Without ffmpeg the dialog says so and uses
  **Animated WebP**. **GIF** is there when something accepts nothing else: it is several times larger and has 256
  colours.
- The dialog shows the estimated file size before rendering. For a busy 1,000-atom scene at 720p and 15 fps, 120
  frames (8 s) came to 5.4 MB as MP4, 9.5 MB as WebP and 48 MB as GIF.
- **Keep the PNG frames** keeps the lossless frames beside the video (`<name>_frames/`); otherwise they are deleted.
- For a small, clear video: a plain background, a fixed camera, 10–15 frames per second, and 720p for slides and the
  web (1080p has 2.25 times the pixels).

Renders go to `analysis/renders/` in the project and run in the background; **Analyze › Cancel Rendering** stops
one and leaves no files.

Without the window:

```
molforge render JOB_FOLDER --image frame.png --frame 20 --view top --size 1920x1080
molforge render JOB_FOLDER --video run.mp4 --every 2 --fps 15
molforge render PROJECT_FOLDER --pipeline NAME --video run.mp4
```

## 9.9 Large trajectories and NetCDF

- **Streaming.** A source keeps an index of where each frame starts (saved as `<dump>.mfidx` beside the dump), never
  the frames. Whole-trajectory modifiers read one frame at a time. Frames are cached in memory up to 1 GB, the least
  recently used going first.
- **NetCDF.** A protocol stage can write its trajectory as NetCDF instead of text: turn on **dump netcdf** in the
  stage ([Chapter 7](07-protocols.md#76-trajectory-output-and-netcdf)). The file is binary (single precision) and
  is read by slices. It needs a LAMMPS built with the NETCDF package; MolForge refuses to submit such a protocol to a
  cluster whose LAMMPS lacks it, and the cluster build helper can add the package. NetCDF holds no element names;
  Analyze takes them from the data file.
- **Speed.** On a 4,000-atom, 1,000-frame dump (124 MB) on the development PC: an RDF over every frame took 49 s;
  moving the slider to a frame already read and drawing it took 14 ms (18 ms at the 95th percentile); reading a frame
  for the first time took 9 ms.
- **RDF precision.** For speed the RDF counts pairs with freud's histogram, which measures distances in single
  precision: a pair within about 0.00001 Å of a bin edge can land in the next bin, a change of about 1e-4 in g(r).
  **Exact** measures every distance in double precision (several times slower: 465 ms a frame against 49 ms here).

## 9.10 Where things are

```
my_project/
  analysis/
    analysis_<name>.py     saved pipelines
    exports/<name>/        Export Results: CSV and figures
    renders/               images and videos
  .molforge/cache/analysis/  remembered results (safe to delete)
  results/analysis/<name>/   molforge analyse output
```

## 9.11 Property modules

Each property protocol's analysis is a **property module**. It owns:
- the jobs and the files they must leave;
- the analysis and its settings;
- the labels that define the result: the cooling rate of a Tg, the temperature, the atom and replica counts, the
  charges;
- the report and what to cite.

**Opening a property protocol's job** (from Jobs, or **Open Job Folder…** on a job of the project) shows its module:

- **The Property card**, beside Results:
  - **Version**: the group's result shown. The import-time result is always listed, and each re-analysis is a
    version beside it.
  - **The version lines:** which version is shown and why, how many exist, and the spread of each headline value
    across them.
  - **The report:** the group's checks first, then the values with their SEs, then the labels.
  - **Analysis settings:** the fit ranges of a Tg, the plateau window of a stress, and so on.
- **The Property tab:** the run's curves and fits. These are the specific volume against T with the bilinear fit,
  σ(t) of each hold with its plateau, the fraction of partnerships intact over time, and a liquid's settling blocks.

| Button | What it does |
|---|---|
| **Re-analyse Group** | Every completed job of the group again, with the settings in the form. It costs no simulation and is saved as the next version (`analysis/properties/<group>/<n>.json`). The import-time result is never replaced. |
| **Export Property Result…** | The version shown as JSON and CSV, with the version lines, and `citations.bib` |

**Any folder:** **Analyze › Property Modules**, then a module, applies it to the open folder, outside any group (a
run made by hand, or imported). The run settings are read from the folder's `in.protocol` where its stages carry
them. A folder that lacks a file the module reads is refused, and the refusal names the file and the setting that
writes it.

### Sorption isotherms

A GCMC isotherm (`molforge sorption`, Chapter 11) is not a protocol's job: it is one folder per pressure and
replica (`p00_r1`, `p00_r2`, …), made on this PC or returned from the cluster as a bundle. **Open Job Folder…** on
a returned bundle (the folder holding `runs/`) or on a local isotherm folder opens the **Sorption (GCMC)** module
by itself. With no trajectory to show, the curves get most of the centre, and the inspector opens at the card.

![The Sorption module on CH₄ in silicalite-1 at 308 K, beside TraPPE-zeo's own isotherm](img/an-09-sorption-ch4.png)

1. **The Property tab.**
2. **The isotherm:** the replicas combined per pressure, with SE bars. Reference isotherms are drawn as open
   squares. The pressure axis is logarithmic when the points span two decades.
3. **The module and the folder.** A folder alone has no versions.
4. **The report:**
   - the equilibration check first: a point whose replicas still drift between the run's halves is named, and
     `molforge sorption-continue` carries it on;
   - a framework model whose values are not yet checked against their source;
   - then per pressure: the loading ± SE, the isosteric heat, and the difference from each reference in %
     (interpolated on log P and log loading, inside the reference's range).

**References:** every `reference*.csv` in the folder, or the file the **reference** setting names. A reference is a
CSV with a `P_bar` column and one of `mol_per_kg`, `per_cell` or `density_mol_L` (optionally `*_se`). A
`# label: …` line names its source.

| Setting | What it does |
|---|---|
| **loading** | `mol_per_kg`, `per_cell`, `excess_mol_per_kg` (needs the helium pore volume) or `density_mol_L` (a gas box); `auto` takes the reference's unit, else mol/kg |
| **reference** | a reference CSV; empty: every `reference*.csv` in the folder |
| **show** | `isotherm`; `q_st`, the isosteric heat per pressure; or `site_map`, where the molecules sit |
| **map pressure** | the site map's pressure: `lowest`, `highest` or one of the runs' pressures |
| **map axis** | the site map's view: along the unit cell's `a`, `b` or `c` |

**Re-analyse** applies the module again with these settings; it runs no simulation.

![show = q_st: the isosteric heat per pressure, with its SE](img/an-10-sorption-qst.png)

1. **The Property tab.**
2. **The isosteric heat** from the fluctuations of N and U at each pressure. They are taken inside each of the run's
   checkpoint chunks, so an energy offset between chunks cannot enter.
3. **show**, set to `q_st`.
4. **Re-analyse.**

**The site map.** With `show = site_map`, every molecule's centre from the runs at one pressure is folded into one
unit cell and copied by the crystal's symmetry. The symmetry operations come from the framework itself, so a P1 file
gets them too. The centres are then smoothed into a density and drawn projected along the chosen axis. The
framework's T atoms are white dots, and the densest sites are numbered. The report lists each site's fractional
position, its multiplicity in the cell and the molecules within 1.5 Å of it per unit cell. Runs save 200
configurations each (`sites.lammpstrj`, the sorbate's atoms only); runs from older versions give their final
configuration and last checkpoint, which shows where molecules sit, but the report warns that the populations are
rough.

![show = site_map: CO₂ in silicalite-1 at 305 K and 1 bar, viewed along b](img/an-11-sorption-sitemap.png)

1. **The Property tab.**
2. **The map:** molecules per Å² seen down b. The straight channels run along b, so they appear as the round
   spots at (a, c) = (0, ½) and (½, 0). Site 1, the densest at 1 bar, lies on such a channel's axis, midway
   between two channel intersections. Site 2 lies in the y = ¾ mirror plane, which holds the sinusoidal channels.
3. **show**, set to `site_map`; **map pressure** and **map axis** below it.
4. **Re-analyse.**

`molforge sorption-sitemap FOLDER` writes the same map for every pressure: a Gaussian cube file (with the
framework, for VMD or OVITO), the sites as CSV, and the three projections as PNG and SVG.

### Gas transport in polymers

A returned `molforge gas-transport` bundle (Chapter 11) is not a protocol's job either. **Open Job Folder…** on it
(the folder holding `runs/`) opens the **Gas transport (S, D, P)** module by itself. It reads the bundle as
`molforge gas-transport-import` does:

- **S**, the solubility, from Widom insertion of each gas into the polymer's saved frames, in cm³(STP) cm⁻³ bar⁻¹.
  MolForge computes the insertions itself on the returned frames, `gas-transport-import` once, 1,000,000 per frame
  (`--insertions`): LJ with the tail term and Ewald for charged gases, the same force field as LAMMPS, which it
  matches on the same placements to 0.002 kcal/mol. LAMMPS's `fix widom` rebuilds its neighbour list for every
  insertion (about 34 ms each on a cluster core), so a job could afford only a few thousand per frame, too few in a
  dense polymer, where a gas's solubility comes from rare cavities. Bundles from older versions ran LAMMPS's Widom
  in the job; `--widom cluster` reads those samples. The panel reads whichever the import left;
- **D**, the diffusion coefficient, from the gas molecules' centre-of-mass MSD, only where a decade of lag time has a
  log–log slope within 0.1 of 1 above 50 Å². Otherwise it is "not determined", and the report gives the slope and
  MSD the run reached;
- **P** = S × D in Barrer, given only when every replica's D is determined, and the selectivities.

Each is the mean over the replicas with the SE between them.

**D from higher temperatures.** When the polymer is too slow for D to be reached at the temperature you want
(natural rubber at 298 K in 10 ns), run the same box at higher temperatures with `--T 350 --npt-ps 1000` (NPT at
that temperature first, the box then set to its mean volume) and extrapolate with
`molforge gas-transport-arrhenius RESULT_350 RESULT_400 --at 298 --s-from RESULT_298`. Each D carries the SE of its
gas molecules' own D's; the fit gives D at 298 K with its SE and E_a, and P = S × D with S from the 298 K run. The
result is labelled as extrapolated: two temperatures cannot test that the dependence is Arrhenius.

| Setting | What it does |
|---|---|
| **show** | `msd`: each gas's MSD for one replica, log–log, with the fitted window dashed (slope 1 there); `parity`: MolForge against the reference, log–log, with the line of equality |
| **quantity** | the parity plot's quantity: `P`, `S` or `D` |
| **replica** | the replica whose MSD is drawn |
| **reference** | a reference CSV; empty: every `reference*.csv` in the folder |

A reference CSV has a `gas` column and any of `S`, `D_cm2_s` and `P_barrer`, in MolForge's units; an empty field
is a value the source does not give. A `# label: …` line names the source. The report puts the difference from each
reference in % beside each value, and the reference's selectivity beside MolForge's.

From a terminal: `molforge property list`, `molforge property analyse` and, before a run, the feasibility check `molforge property check` (Chapter 11).

## 9.12 In the window and on the command line

The command line runs saved pipelines and renders; a pipeline is built in the window, or written by hand as the
Python file **Save Pipeline…** writes.

| In the window | On the command line |
|---|---|
| **Save Pipeline…**, then **Compute** and **Export Results** | `molforge analyse myproj NAME` (results in `results/analysis/NAME/`, or `--out FOLDER`) |
| **Render Image…** on a frame | `molforge render JOB_FOLDER --image frame.png --frame 20 --view top --size 1920x1080 --dpi 300` |
| **Background** transparent | `--transparent`, or `--background white` |
| **Render Video…** | `molforge render JOB_FOLDER --video run.mp4 --start 1 --stop 200 --every 2 --fps 15` (the suffix picks MP4, WebP or GIF) |
| **Keep the PNG frames** | `--keep-frames` |
| a view's **Show Cell**, **Show Bonds**, **Atom Size** | `--no-cell`, `--no-bonds`, `--atom-size 0.8` |
| a render through a saved pipeline (selections, colours) | `molforge render myproj --pipeline NAME --video run.mp4` |
| **Export Frames…** (rule, window, charge, spin) | `molforge frames JOB_FOLDER --count 200 --frames 100:` (`--rule every --every 20`, `--rule random --seed 1`, `--charge`, `--spin`) |
| **Jobs › Import Results** on a job copied back | `molforge import-results myproj JOB_ID` |
| the **Property** card: **Re-analyse Group** with settings | `molforge property analyse myproj GROUP --set NAME=VALUE` |
| **Export Property Result…** | `molforge property analyse myproj GROUP --version N --export FOLDER` |
| **Analyze › Property Modules** on a folder | `molforge property analyse myproj RUN_FOLDER --module NAME` (`molforge property list` names the modules) |
| **Open Job Folder…** on a sorption bundle | `molforge property analyse myproj BUNDLE_FOLDER --module sorption`, or `molforge sorption-import myproj BUNDLE_ID` (the table, CSV and figure) |
| **Add Modifier**, **Presets**, the viewports and slider | the window only (or the Python console, Chapter 12) |

`molforge analyse --help` and `molforge render --help` list every option; [Chapter 11](11-command-line.md) has them
with examples.

## 9.13 Powder patterns of crystals

**Analyze › Powder Pattern…** (also **Build › Powder Pattern of a Crystal…**) opens a window for the powder pattern
of a crystal file. Use it to:
- check a structure against a measured pattern
- see how far the force field's relaxed cell has moved
- estimate crystallite size and strain

It doesn't need a project. The window stays open beside the main one.

**To draw a pattern:**
1. Choose the **Crystal**: a CIF, POSCAR or extended XYZ file.
2. Pick the **Radiation** and **Wavelength**. Cu Kα1 is the usual laboratory tube. For neutrons, tick **H as D** if
   the sample was deuterated.
3. Set the **2θ range** and press **Calculate**. The plot shows the pattern with the hkl of the strongest peaks. The
   table lists every peak: 2θ, d, q, hkl, multiplicity and intensity relative to the strongest. Sort it by any
   column.

**To make it look like your instrument and sample**, change any of these and press **Calculate** again:

| Setting | What it does | When to use it |
|---|---|---|
| **Add Kα2** | adds the Kα2 line at half Kα1's intensity | an unmonochromated Cu tube: peaks above ~40° show as doublets |
| **Instrument width** | a constant FWHM, or Caglioti's FWHM² = U tan²θ + V tanθ + W | Caglioti when you have your instrument's U, V, W (from a standard such as Si or LaB₆) |
| **Lorentzian fraction η** | the peak shape, 0 Gaussian to 1 Lorentzian | match the measured peak tails |
| **Crystallite size** | Scherrer broadening, K λ / (L cos θ) | nanocrystals, cellulose fibrils |
| **Microstrain ε** | broadening 4 ε tan θ | cold-worked or strained crystals |
| **Zero shift** | moves every peak by the same 2θ | a sample-height or alignment offset |
| **Debye–Waller** | weakens high-angle peaks: from the CIF's U or B values, or per element (e.g. `C=1.5, O=2`) | warm crystals, or to match measured high-angle intensities |
| **Preferred orientation** and **March–Dollase r** | strengthens one family of planes: r below 1 for plates lying with that normal towards the beam, above 1 for needles | films, pressed fibres, drawn polymers (e.g. `0 0 1`) |

Size, strain and the instrument width are added in quadrature (a Gaussian approximation).

**To compare two crystals**, choose the second one under **Compare with**: the force field's relaxed cell, a
polymorph, or the same crystal at another temperature. It's drawn over the first, and the status line lists the
shifts of the strongest peaks by hkl. A peak that moves to lower 2θ means that spacing got larger.

**To compare with a measured pattern**, choose the file under **Measured**: two columns, 2θ and intensity (`.xy`,
`.xye`, `.csv`). It's scaled onto the simulated pattern, and R_wp is reported. Two buttons then work on it:
- **Refine Cell** fits the lattice parameters to the measured peak positions. It keeps the crystal system (a cubic
  cell stays cubic) and fits a zero shift too. The result is each parameter's change in %. Use it to see how far the
  force field's cell is from the sample's. It fits positions only, so it's not a Rietveld refinement.
- **Size and Strain** fits the measured peaks and separates crystallite size from microstrain by Williamson–Hall,
  after removing the instrumental width set above. Set the instrument width from a standard first, or the size comes
  out too small.

**What to look at:**
- Peaks at the wrong angles: the cell differs. Compare the relaxed cell, or refine.
- Peaks at the right angles with the wrong heights: the arrangement in the cell differs, or the sample has preferred
  orientation.
- Broad peaks: small crystallites or strain.

**To keep the results**, use **Copy Table** (paste into a spreadsheet), **Export Curves CSV…**, **Export Peak
Table…** and **Export Plot…** (PNG at 2,000 px wide, or SVG).

From a terminal, `molforge xrd` does the same (Chapter 11), e.g.
`molforge xrd sample.cif --ka2 --b-from-cif --compare relaxed.cif --measured measured.xy --refine`.

**Amorphous and semicrystalline samples.** For an amorphous box, the **Scattering** modifier's lab curve (§9.3) gives
the pattern of a glass or a liquid. A semicrystalline sample's pattern is the crystal's peaks plus that halo. Two
measures of crystallinity are available from the console (`molforge.core.analysis.powder`):
- `crystallinity` splits a measured pattern into the crystal's pattern and an amorphous halo (one from an MD box of
  the same polymer) and gives the crystalline fraction by area.
- `segal_index` gives cellulose's empirical index, (I₂₀₀ − I_am)/I₂₀₀ (Segal et al. 1959).


**Oriented samples (fibres).** A fibre, a drawn film or a stretched rubber is not a powder: its crystallites share a
direction, and the rings break into arcs. `molforge fibre crystal.cif --axis "0 0 1" --spread 8` draws the
pattern on a flat detector, with the crystal's [u v w] along the fibre and a Gaussian tilt σ about it. It also
writes the equator and meridian cuts and each reflection's angle to the axis, and prints Herman's orientation factor
of the spread, so σ can be matched to a measured one. For cellulose Iβ, (200), (1-10) and (110) lie on the equator,
(004) on the meridian. The Ewald sphere is exact, so a well-aligned fibre loses reflections close to its axis.

**Finite objects (nanoparticles, clusters, single molecules).** Without a periodic cell, the Debye equation gives
the orientationally averaged pattern from the atoms' distances alone: `molforge debye particle.xyz`, or
`molforge debye si.cif --sphere 5` for a 5 nm particle cut from a crystal. A 5 nm silicon particle's peaks sit
within 0.06° of the Bragg angles, and their widths follow the particle size as Scherrer's equation says.
