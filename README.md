<p align="center"><img src="docs/img/molforge-lockup-light.png" alt="MolForge: build, simulate and watch molecules in one place" width="600"></p>

# MolForge

A desktop molecular dynamics suite covering **build → force field → simulate → submit → analyse**, GUI first. Every
action writes readable LAMMPS, scheduler and Python files you can edit, and everything the window does can be done
from the command line, the built-in Python console or a plugin. Free and open source (BSD-3-Clause).

**Status:** 0.5.0, in beta with lab members. Packages for Windows (installer), Linux (x86_64, glibc 2.34 or newer)
and macOS (Apple Silicon, macOS 15 or newer). Plugin API v1 becomes stable at 1.0.

## What it does

- **Build:** molecules from SMILES or the 2D sketcher, polymers and copolymers (alternating, block, gradient, random, graft),
  crosslinked networks cured with `fix bond/react`, molecular and inorganic crystals, cellulose Iβ, graphene,
  graphite and nanotubes, surfaces and interfaces, packed boxes and electrolytes.
- **Force fields:** GAFF2 with RESP charges from ORCA (conformer search, QM cost estimate, fits to QM when GAFF2
  lacks a term), OPLS-AA, PCFF and IFF, UFF and DREIDING with QEq, and potential files: MACE and fairchem (UMA) ML
  potentials, ReaxFF. Every parameter has its source; nothing is invented.
- **Reactions:** curing, dynamic bond exchange in vitrimers, welding.
- **Properties,** each a protocol (the jobs, replicas, a feasibility check before SUs are spent, a smoke test) and a
  module (analysis, checks, mean ± SE): Tg, stress relaxation, exchange kinetics, welding, tensile test, elastic
  constants, shape memory, creep, work of adhesion, interfacial shear strength, thermal expansion, cohesive energy
  density, self-diffusion, viscosity, thermal conductivity, dielectric constant, surface tension, liquid validation,
  sorption (GCMC), gas solubility, diffusion and permeability in polymers, ionic conductivity, thermal degradation
  (ReaxFF). Also: Flory–Huggins χ, hydration free energy, simulated X-ray and neutron scattering, crystal
  morphology, and periodic DFT hand-off to CP2K.
- **Clusters:** a job becomes a bundle with a SLURM or PBS script, the exact commands and its projected SUs on the
  allocation it names. You submit and fetch; MolForge never connects on its own. Measured speeds size later runs, and
  an SU ledger tracks each allocation.
- **Analysis:** an OVITO-style pipeline of sources and modifiers (RDF, MSD, clusters, crosslink density,
  free volume, bonds by distance…), video export, and property reports with their checks.

## Install

See [1.1 Install](docs/manual/01-getting-started.md#11-install) in the manual: the Windows installer, the Linux and
macOS packages, and the programs MolForge drives (LAMMPS and ORCA are installed by you; the others by **Window ›
Tools Setup…**).

From a checkout (Windows, PowerShell; everything installs inside the repo):

```powershell
uv venv .venv --python 3.12
uv pip install --python .venv\Scripts\python.exe -r requirements-lock.txt
uv pip install --python .venv\Scripts\python.exe -e ".[gui,remote,dev]"
.venv\Scripts\python.exe scripts\bootstrap_tools.py all     # pixi + xtb, gfortran, Packmol, AmberTools (checksummed)
.venv\Scripts\molforge.exe doctor
.venv\Scripts\molforge-gui.exe
```

## Documentation

| Document | Purpose |
|---|---|
| [docs/manual/](docs/manual/README.md) | **User manual** (also Help › User Manual, F1): start with [1. Getting started](docs/manual/01-getting-started.md); worked examples in [13](docs/manual/13-examples.md) |
| [docs/developer/](docs/developer/README.md) | Developer guide: architecture, plugins, force-field plugins, property modules, contributing |
| [docs/api/](docs/api/index.md) | Plugin API v1 reference (built with Sphinx from `molforge.api`) |
| [docs/adr/](docs/adr/0000-index.md) | Architecture decision records: each feature's method, defaults and the decisions behind it |
| [docs/roadmap.md](docs/roadmap.md) | What is done and what comes next |
| [docs/DEVELOPMENT-RECORD.md](docs/DEVELOPMENT-RECORD.md) | Where the development notes cited in comments and records are |
| [docs/beta.md](docs/beta.md) | For beta testers: installing, reporting a problem, known limitations |
| [docs/release-notes.md](docs/release-notes.md) | What changed since the last release, by theme |
| [CHANGELOG.md](CHANGELOG.md) | Every change |
| [docs/design-system.md](docs/design-system.md) | UI tokens and components |

## Layout

```
src/molforge/core   Qt-free library: model, io, build, ff, react, protocol, properties, analysis, remote, qm, dft,
                    potentials, sorption, plugins
src/molforge/api    the plugin API (v1)
src/molforge/render headless VTK rendering
src/molforge/gui    PySide6 window: Build, Force Field, Protocol, Jobs, Analyze, Code
src/molforge/cli.py the molforge command line (molforge --help)
scripts/            tool bootstrap, installers and packages, manual screenshots, references
tests/              pytest and pytest-qt
```

## Licence

BSD-3-Clause ([LICENSE](LICENSE)). The programs MolForge drives keep their own licences, shown in Tools Setup; no
GPL program is part of MolForge's packages.
