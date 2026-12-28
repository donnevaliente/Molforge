# 1. Architecture

## The layers

| Layer | Package | Rule |
|---|---|---|
| Core | `molforge.core` | no Qt; everything MolForge does is reachable from here (CLI, console, tests, plugins) |
| Plugin API | `molforge.api` | the one module a plugin imports; no Qt; a façade over core (ADR-0027) |
| Rendering | `molforge.render` | VTK, headless; no Qt |
| GUI | `molforge.gui` | PySide6; one view per page; calls core in background tasks |
| CLI | `molforge.cli` | the `molforge` command (Typer); thin wrappers over core |

The "no Qt" rules are import-linter contracts in `pyproject.toml`, checked in CI: a core module that imports the GUI
fails the build. Anything the window can do, a script can do.

## The project folder is the source of truth (ADR-0005)

A project is a folder, under git:

| Path | Holds |
|---|---|
| `molforge.toml` | the project's identity and settings |
| `structures/`, `system/` | molecules, boxes, prepared surfaces (JSON and LAMMPS data) |
| `forcefield/` | typing results, parameters, charges, with their provenance |
| `protocol/` | protocols (stages and their settings) |
| `jobs/` | one folder per job run here (inputs and outputs) |
| `.molforge/` | the job database (`jobs.sqlite`) and caches |
| `bundles/` | job bundles exported for a cluster |
| `results/` | job folders copied back |
| `analysis/` | analysis outputs and reports |

Every step commits to the project's git repository, so the history of a project is its log. Caches under
`.molforge/cache/` can be deleted; nothing there is the only copy of anything.

## How a job travels

1. **Build** (`core.build`): molecules, polymers, crystals, interfaces → a `System` (`core.model.system`).
2. **Force field** (`core.ff`): a `ForceFieldPlugin` types the system and assigns every parameter, each with its
   provenance tier (direct, equivalent, analog, refit recommended); charges come from a named method (RESP, CHELPG,
   Gasteiger…), never applied implicitly.
3. **Box** (`core.build.packmol`): Packmol packs the species at a target density.
4. **Protocol** (`core.protocol`): stages (minimise, NVT, NPT, cure, exchange, the property stages…) render a LAMMPS
   input; each stage's settings are LAMMPS variables named `<stage id>_<setting>`, so the script and the Protocol page
   edit the same thing.
5. **Run** here (`core.engine.lammps`) or on a cluster: a **bundle** (`core.remote.bundle`) is a folder with the
   inputs, a job script for the profile's scheduler (`Backend`), `submit.sh`, a README with the exact commands and
   the SUs it will cost. MolForge never connects to the cluster on its own; the user runs the commands (or **Submit
   to Cluster** for RESP).
6. **Import** (`core.remote.bundle.import_results`): the copied-back folder is checked (status, LAMMPS errors, GPU
   use), its timings feed the speed registry, and a property job is analysed by its module.
7. **Analyse** (`core.analysis.pipeline`): sources and modifiers, OVITO-style, cached per frame; or a property
   module's group summary (mean ± SE over replicas, ADR-0028).

## Provenance and the rules behind it

- **No invented parameters.** A parameter comes from a published source, an equivalent type, an analog (labelled,
  with its penalty), or a fit to QM that MolForge ran and recorded. Anything else is refused with the reason.
- **Every number has its uncertainty and its method.** Property results carry their SE, the number of replicas, the
  route and the checks that ran; a single replica's SE is labelled a lower bound.
- **Every bundle names its account** and shows its projected SUs; the ledger (`core.remote.allocations`) replaces the
  projection with actual use on import.

## Where the code lives

- `core/build/`: polymers, chain crystals, cellulose, interfaces, Packmol, the draw tool's model.
- `core/ff/`: force-field plugins (`plugins/`), GAFF typing, RESP (`resp.py`), conformers, QM cost model, fits.
- `core/react/`: reactions, crosslinking, `fix bond/react` templates, bond exchange, barriers.
- `core/protocol/`: stages, protocols, export, checkpoints, the property stages.
- `core/properties/`: one module per property (ADR-0028), feasibility, re-analysis.
- `core/analysis/`: the pipeline (ADR-0026), sources, modifiers, network analysis.
- `core/remote/`: cluster profiles, schedulers (`Backend`), bundles, the SU ledger, the speed registry.
- `core/qm/`: QM export and import (ORCA, Gaussian), regions cut from MD, labelling for MACE.
- `core/potentials/`: the Potential Manager: the potential library and its kinds (MACE, fairchem/UMA, ReaxFF and
  other many-body files), local ASE runs, MACE fine-tuning, and fairchem jobs as chained `lmp_fc` stages
  (`fc_chain.py`, ADR-0050).
- `core/sorption/`: grand-canonical Monte Carlo on rigid hosts, water uptake of flexible ones, and gas solubility and
  diffusion in polymers with MolForge's own Widom insertion (ADR-0039, ADR-0047).
- `core/dft/`: periodic DFT hand-off to CP2K and the scoring of charge sets against its electrostatic potential
  (ADR-0045, ADR-0046).
- `core/solvation.py`: hydration free energy by alchemical decoupling (ADR-0044).
- `core/plugins/`: discovery, approval and registration of plugins.
- `gui/`: the window (`mainwindow.py`), pages (`views/`), the console, the terminal.
