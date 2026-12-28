# ADR-0026: The analysis pipeline as built in Phase 4: sources, topology over time, modifier set, network metrics

**Status:** Accepted 2026-11-26, with the user's answers (*Decisions* at the end). It builds ADR-0011, which stays in
force except where this ADR's ovito decision amends it.

## Context

ADR-0011 fixed the shape of the pipeline:
- a copy-on-write `Frame`;
- `Pipeline(source, modifiers)`, with a cache per modifier prefix;
- a top-down UI;
- a readable `analysis/analysis_<name>.py`;
- back ends from ovito, freud, MDAnalysis and networkx.

Phase 4 builds it (user, 2026-11-25). The scope is an OVITO-style stack:
- general modifiers: select, colour, RDF, MSD, coordination, clusters;
- the polymer and network modifiers OVITO lacks: crosslink density, gel point, loops and dangling ends, Rg, free
  volume, bond-exchange events;
- NetCDF dumps, caching on worker threads, and every result to CSV or a figure.

The SFTP browser and remote streaming are out of scope.

What exists today:
- a text `dump custom` reader with a byte-offset index (`io/lammps_dump.py`);
- the Phase 1 Analyze view (playback and a density plot);
- per-protocol analyses (`protocol/analysis.py`);
- bond dumps of the dynamic bonds during exchange stages (`react/exchange.py`).

## Decision

### 1. Topology over time

- **Bonds are a property of the frame, not of the source.** A frame's bonds come from the first of:
  1. **the reaction event log.** `fix bond/react ... file <name>` (LAMMPS 10Dec2025 or later) writes each reaction
     as it starts: the timestep, the reaction name, and every site atom's ID, type and coordinates. The atoms come in
     LAMMPS's local order, not template order. So the rebuild matches each site's current bonds to the reaction's
     pre-reaction template (a subgraph match on bonds and types), then applies the post-reaction template's bonds.
     Starting from the data file the run began with, this gives the bonds at every timestep.
  2. **a bond dump** at that timestep (`dump local`);
  3. **the nearest earlier bond dump**, marked as carried forward;
  4. **the data file** the trajectory started from.

  Every bond-dependent result says which source it used.
- **Event log against bond dumps.** When a run has both, the rebuilt bonds are compared with every bond dump. Any
  difference is reported, and the dump wins.
- **Cures write both, by default.**
  - A full bond dump every 2 ps (a setting from 1 to 5 ps), which can be turned off.
  - The event log, where the LAMMPS build supports it. The cluster's module LAMMPS (29Aug2024) does not; our MACE
    builds (develop, 2026) do.
- **Storage:** for a 4,000-atom network, about 0.06 MB per bond-dump frame, so about 10 MB per default 320 ps cure at
  2 ps (5 MB at 5 ps, 20 MB at 1 ps). A 32,000-atom network needs about 8× that. The export README states the
  projection for each cure.
- **The data file supplies what dumps lack:** atom types and their labels, masses, molecule IDs (the precursor units
  of §3), charges, and the dynamic-bond types that ADR-0021's recipes declare.

### 2. Sources

| Source | Reader | Notes |
|---|---|---|
| LAMMPS `dump custom`, text and `.gz` | ours (extended) | **Streamed:** only the requested frame is parsed; a 100k–1M-atom trajectory never sits in memory whole (§4). The frame index is saved beside the dump (`<dump>.mfidx`, keyed by size and mtime). Restart continuations (`*.c<k>.*`, ADR-0023) are joined into one trajectory, and duplicate timesteps are dropped from the earlier part. |
| LAMMPS `dump netcdf` (AMBER convention) | `netCDF4` (MIT; the wheel bundles libnetcdf and HDF5, both BSD-style) | **New dependency.** Read by slices, so frames are never read whole. Which NetCDF format LAMMPS writes is checked against a real file before the reader is written. Protocols keep writing text dumps by default; NetCDF output is opt-in. The MACE build kit gains the NETCDF package as an option (ADR-0024). |
| LAMMPS data file | ours (existing) | One frame with its topology. Also the topology for the dumps above. |
| Bond dumps (`dump local`), bond/react event logs (JSON) | ours | Frames of bonds (§1). |
| XYZ / extXYZ | ASE | Positions only. |
| H5MD | not in Phase 4 | |

### 3. Modifiers

All modifiers implement MolForge's `Modifier` interface (ADR-0011). There are two kinds.

**Per-frame modifiers** run in a `QThreadPool`.

**Whole-trajectory modifiers** are ADR-0008 `Task`s. They give progress and partial results and can be cancelled.

**General modifiers:**

| Modifier | Kind | Back end (shipped), and the development-only cross-check |
|---|---|---|
| Select | per frame | Ours. Selects by type label, molecule, region, slice or expression. |
| Assign colour | per frame | Ours. A visual element; it changes no data. |
| Compute property | per frame | Ours. A NumPy expression. |
| RDF (total and partial) | per frame, averaged | freud. Cross-checked against ovito and MDAnalysis. |
| Coordination | per frame | freud. Cross-checked against ovito. |
| Clusters | per frame | By bonds: SciPy connected components. By cutoff: `cKDTree`. Cross-checked against ovito. |
| MSD | whole trajectory | Ours, on unwrapped positions, with optional removal of the centre-of-mass drift. Cross-checked against MDAnalysis. |
| Density and composition profiles | per frame, averaged | Ours. Replaces the Phase 1 density plot and generalises the weld profiles. |
| Time series | whole trajectory | Global attributes and `log.lammps` thermo columns. |

**Polymer and network modifiers** (native MolForge code):

- **Unit graph.** Each node is one precursor molecule, taken from the molecule IDs of the data file the cure started
  from. Each edge is a bond between two units. Each edge stores its periodic image shift, computed from the minimum
  image of the bond vector. At the atom level, every substituted ring carbon would count as a junction; the unit
  graph avoids that.
- **Infinite network.** A cluster is the infinite network if it percolates: it connects to its own periodic image,
  meaning some cycle in it has a non-zero net image shift. The percolation check, and the directions it percolates
  in, is reported with every network result.
- **Elastically effective junctions** (Scanlan–Case).
  1. Prune dangling branches to the 2-core of the percolating cluster.
  2. In what remains, a unit is a junction if it has at least three independent paths to the network. A primary loop
     (a strand from a unit back to itself) adds no path. Several strands to the same neighbouring junction (secondary
     loops) count as one path.
  3. Units that fall below three become strand segments. The pruning repeats until nothing changes.

  Loops are counted once each, and flagged.

| Modifier | Definition | Output |
|---|---|---|
| Crosslink density | ν is the elastically effective strands per volume, in mol/m³. This is the quantity DMA reports from the rubbery plateau (ν = E′/3RT, affine). M_c = ρ/ν. Where the recipe labels exist (ADR-0019), the count of reacted crosslinker sites is reported beside it; the difference measures the network defects. | ν (mol/m³), M_c (g/mol), the junction-functionality histogram, the elastically effective fraction, the reacted-site count, the percolation check |
| Gel point | Needs bonds per frame (§1). The gel point is the peak, against conversion, of the weight-average cluster size with the largest cluster left out. The conversion at which the largest cluster first percolates is reported beside it, and so is Flory–Stockmayer's prediction for the recipe's functionalities. | Conversion at the gel point, the percolation conversion, gel fraction against time, both curves |
| Loops and dangling ends | Primary and secondary loops (each counted once and flagged), dangling strands, and the cycle rank ξ = strands − junctions + components, all from the reduction above. | Counts and fractions, with ξ |
| Rg | Per molecule or per strand, from unwrapped positions, mass-weighted. | The distribution and the mean, against time |
| Free volume | Probe insertion on a grid against Bondi radii, using `cKDTree`. The fractional free volume, with a scan over probe radii (0 to 1.5 Å) and a cavity-size distribution. **Every result states its definition:** the radii set, the probe radius and the grid spacing. **Grid convergence:** each result is also computed at half the grid spacing, and the difference is reported; above 1% of FFV it is flagged. **Frames:** results are averaged over the frames chosen, with the standard error. Group-contribution FFV is left out. | FFV(r_probe) ± SE, the cavity histogram, the convergence check |
| Bond-exchange events | Bond sets compared frame to frame (or taken from the event log). An event is one broken plus one formed dynamic bond at the same site. Generalises `exchange_topology`. | Events against time, events per site per ns, KWW of the intact fraction |

**Ready-made pipelines (presets):**
- **"Density and thermo":** the Phase 1 view's playback and density plot.
- **"Free volume against T":** for Tg runs. FFV at each temperature step of a Tg protocol, from its dumps, beside the
  density against T. If a Tg run wrote no dumps, the preset says so and points to the Tg stage's dump setting.

### 4. Memory, cache and results

- **Streaming.**
  - A source holds the frame index, never the frames.
  - The in-memory cache is an LRU with a memory budget (default 1 GB, a setting). It counts the bytes of every cached
    frame and result.
  - Whole-trajectory modifiers read frames one at a time.
  - The large-system test (§3 of `docs/phase4.md`) measures peak memory on 100k and 1M atoms and reports it.
- **Cache key:** `(source hash, hash of modifiers[:i], frame)`. Whole-trajectory results also go to a disk cache in
  `.molforge/cache/analysis/<key>.npz`. Editing modifier *i* invalidates the cache from *i* onwards.
- **Every table** can be exported to CSV. The first comment lines record:
  - the source files and their sizes;
  - the pipeline's hash and the MolForge version;
  - the units;
  - the topology source (§1);
  - each modifier's definition settings (for free volume: the radii, the probe and the grid).
- **Every plot** is exported as PNG at 300 dpi and as SVG.
- **Headless:** a saved pipeline (`analysis/analysis_<name>.py`) runs with `molforge analyse PROJECT NAME`.

### 5. The Analyze view, rendering and viewports

- **The Analyze view is replaced by the pipeline view.**
  - **Left:** the pipeline, top-down, with an on/off switch, status and time on each card. Add Modifier is grouped
    into General and Polymer & Network.
  - **Centre:** the viewport and the time slider.
  - **Right:** settings, and tables and plots with Export.
- **Old projects keep working.** An old project, its `results/` reports and any `analysis/` files open in the new view
  (a test covers it). Today no project has a saved analysis: the Phase 1 view never saved one.
- **Rendering and viewports:**
  - rendered images of the viewport at a chosen size;
  - videos over a frame range;
  - several viewports at once, OVITO-style (for example top, front and perspective), each with its own camera and
    visual elements on the same pipeline.

  Videos are written as a PNG sequence, which always works, and as animated WebP or GIF through Pillow. MP4 is
  written only through an `ffmpeg` already on the user's PATH: MolForge never ships an FFmpeg build (licence, ADR-0016).

### 6. ovito: development and tests only

ovito is never shipped: it moves from the runtime dependencies to the development group in `pyproject.toml`. It is
used only in the cross-check tests of §3.

This amends ADR-0011. The ovito-only analyses that ADR listed (CNA, PTM, DXA, Wigner–Seitz) are not offered. None is
in the Phase 4 scope; if one is wanted later, it needs a shipped back end of its own.

## Alternatives

- **The ovito pipeline as the engine.** Rejected:
  - its frames have no notion of bonds that change from LAMMPS bond dumps or event logs;
  - it would tie saved pipelines to ovito's API;
  - ovito is now development-only.
- **MDAnalysis as the trajectory layer.** Rejected for the same topology reason. It stays a cross-check.
- **Gel point from positions (distance criteria) when there are no bond dumps.** Rejected: it would invent bonds that
  LAMMPS never formed.
- **Crosslink density from atoms of degree three or more.** Rejected: substituted ring carbons and branched side
  groups would count as junctions.

## Consequences

- **Dependencies:** `netCDF4` (MIT) is added. `ovito` moves to the `dev` extra in `pyproject.toml`
  (development-only; the project has no lockfile). The third-party licence list is updated.
- **Protocols:**
  - cures write a full bond dump every 2 ps by default (opt-out), and the bond/react event log where LAMMPS supports
    it;
  - the README states the storage;
  - NetCDF output becomes an opt-in dump format.
- **The MACE build kit** gains the NETCDF package as an option.
- **Tests:** the cross-checks of §3; known-answer networks; Flory–Stockmayer on random A2 + B3 networks; an event-log
  rebuild against bond dumps; grid convergence for free volume; a large-system streaming test with memory reported.
- **Performance target:** a 4,000-atom, 1,000-frame dump. Scrubbing a cached frame takes under 50 ms; per-frame RDF
  over the whole trajectory takes under a minute on this PC.

## Decisions (user, 2026-11-26)

1. **NetCDF:** add the netCDF4 reader. Text dumps stay the protocol default, and NetCDF output is opt-in. Add LAMMPS's
   NETCDF package as an option in the MACE build kit.
2. **Crosslink density:** unit-based, plus the reacted-site count from the recipe labels where available.
   - Report per volume (mol/m³), so it compares with DMA (ν = E′/3RT on the rubbery plateau).
   - Count only elastically effective junctions (at least three independent paths to the network after pruning
     dangling ends). Count loops once, and flag them.
   - The infinite network is a cluster that percolates (connects to its own periodic image).
   - The gel point is the peak of the weight-average cluster size excluding the largest cluster, with the percolation
     check reported.
3. **Free volume:** as proposed. State the definition (Bondi radii, probe radius) with every result, check grid
   convergence, and average over frames. Add a "free volume against T" preset for Tg runs.
4. **Bond dumps during cures:** on by default at a coarse interval (every 1–5 ps), with the storage per cure stated,
   and opt-out. Where bond/react can log each reaction event, rebuild the bonds per frame from the starting topology
   and the event log, and keep the dumps as a cross-check. (Checked: the `file` keyword, LAMMPS 10Dec2025 or later.)
5. **Analyze view:** replace it with the pipeline view, keep a "Density and thermo" preset, and make sure old
   projects' saved analyses still open.
6. **Also:**
   - rendering images and videos, and multiple viewports, are in the plan (`docs/phase4.md`, stage 4.5);
   - a large-system streaming test at 100k–1M atoms, with memory reported;
   - ovito is development- and test-only, never shipped.
7. **Videos (confirmed):** FFmpeg stays external. MolForge writes PNG sequences and animated WebP itself; MP4 is
   written only through an `ffmpeg` already on PATH.

## Amendment (stage 4.3, 2026-11-27): bond vectors in the cure's bond dump

- **What changed.** The cure's full bond dump also carries each bond's minimum-image vector (`compute bond/local dx
  dy dz`).
- **Why.** The percolation check of §3 needs bond vectors at the same timestep, and a cure writes no atom
  trajectory. Image flags cannot replace them: a cycle's net shift only adds up from vectors taken at one time.
- **Storage.** The vectors roughly double §1's figures:
  - a 4,000-atom network is about 0.13 MB per frame, about 20 MB per default 320 ps cure at 2 ps;
  - a 32,000-atom network is about 170 MB.

  The README states the projection for each cure, as before. Measured: 21.4 KB per frame for 770 bonds, against a
  projected 22.6 KB.
- **ID format.** IDs are written `%.0f`, because LAMMPS's default `%g` rounds IDs of a million or more.
- **The event log** is read as built from the LAMMPS source (`docs/phase4.md` §6). Its types are post-reaction
  types. Sites still held are listed again (repeats are dropped). An unterminated file is read up to its last
  complete step.

## Amendment (stage 4.5, 2026-11-27): where rendering lives

- **A `molforge.render` package.** It sits beside `core` and `gui`, uses VTK and never Qt. A second import contract
  enforces that, and `core` still imports neither. Images and videos therefore render headless (`molforge render`,
  tests, a worker thread) from the same scene code the GUI's viewports draw. A viewport, a rendered image and a video
  frame look alike.
- **ffmpeg stays a separate program** (Decision 7). MolForge runs the `ffmpeg` found on PATH and links nothing.
  libx264 (GPL) is used only inside that program, never shipped or linked. Without it, MP4 is greyed out with the
  reason, and Animated WebP is the default.
- **x264 preset `medium`.** CRF 18 as decided; on the measured frames, `medium` is 35 % faster than `slow` at the same
  SSIM, for a 3.7 % larger file (`docs/phase4.md` §8).
- **Viewports share one scene.** Each has its own camera and visual elements. Cameras and layouts last for the
  session; saving them with a pipeline is not part of 4.5.

## Amendment (stage 4.6, 2026-11-27): NetCDF as found, the RDF's speed, the disk cache

- **NetCDF.** The reader follows a real file from LAMMPS 30 Sep 2026 (`docs/phase4.md` §9). The timestep comes
  from `time` and the run's timestep, never from the thermo `Step`, which repeats between thermo steps. Protocols
  write NetCDF only with the stage's `dump_netcdf`, and the pre-submit check now covers dump styles.
- **RDF binning.** To meet the performance target (1,000 frames of 4,000 atoms under a minute: 49 s), the RDF counts
  pairs with freud's C++ histogram, which bins float32 distances. A pair within about 1e-5 Å of an edge may fall
  into the next bin. The float64 pair-by-pair path of stage 4.2 stays as the `exact` setting, and the cross-checks
  still pass.
- **Disk cache.** As §4 says, in `<project>/.molforge/cache/analysis/`. The key adds a format version and MolForge's
  version; the files are arrays with a JSON header (no pickles), kept to 2 GB.
