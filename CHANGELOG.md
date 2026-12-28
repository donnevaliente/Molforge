# Changelog

All notable changes to MolForge are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Fixed 2026-12-26: before the beta (branch `beta-hardening`)
Found by sweeping every window command, button and field, every command-line command, and the force fields, with
missing, damaged, empty and extreme input.
- The window no longer freezes while a long chain is built (up to 2 minutes; the chains are the same to the last bit)
  or while box regions are sampled (up to 50 s).
- Windows: Open Babel, ORCA and the other helpers end with MolForge when it crashes or is ended from the Task Manager;
  one left behind kept a core busy for three hours. LAMMPS runs still finish.
- Build › Mesoscale: a step that cannot start no longer stays "running"; closing MolForge asks about it and stops it with
  its LAMMPS; the working folder follows the project opened; MolForge's own warnings are shown in its log.
- ORCA uses 1 core for molecules up to about ethanol's size and at most 4 up to ethyl acetate's (faster, above all on a
  busy PC); **Cores for QM on this computer** is the most it takes. Results already computed are reused.
- Random seeds LAMMPS would stop at (0, or above 899,000,000) are refused before anything is built, as are boxes,
  chains, DPD boxes and supercell searches too large for a desktop computer; more options of the newer commands
  (`cg-dpd`, `cg-ibi`, `cg-backmap`, `stack`, `chi`) have their numbers checked.
- **Submit Bundle** asked nothing before submitting to the cluster. Every **Property Modules**, modifier and preset
  menu command, and several others (Export to QM, import buttons), failed or did nothing.
- A molecule name with a space, `#`, `/`, `:` or a non-ASCII letter ("My Molecule (1).pdb") gave files that LAMMPS or
  Windows could not use, and `../` wrote outside the project. Names are made file-safe (`System.name`).
- The window no longer stands still for long polymer chains, large SMILES or large imports. Importing 9,000 atoms takes
  about 10 s instead of many minutes; saving a 30,000-atom box 0.8 s instead of 3.7 s.
- Cancel and closing the window stop the programs MolForge started; closing asks first while work is running.
- Project files are written whole or not at all; a damaged one is named and the rest of the project opens. The job
  database can be read while another process writes, and no longer locks the project folder.
- Property protocol forms say what is wrong with a value instead of raising an unexpected error.
- The installed app opened a console window for every program it started. **Install…** on the Force Field page opens
  Tools Setup.
- Command line: every number is checked before a command starts (`slice --density nan` ran ORCA first); an unknown
  cluster and path problems are said in words; the pip-installed `molforge` has the same error handling as
  `molforge-cli`.
- Importing a `.txt` file, or a crystal whose bond orders have no solution, no longer runs for ever.
- Test tools: `scripts/gui_sweep.py`, `scripts/cli_sweep.py`, `scripts/cli_numbers.py`.

### Added 2026-12-22: thermal degradation with ReaxFF (ADR-0052, roadmap 8.10)
- Property protocol **Thermal degradation (ReaxFF)** (`reaxff_pyrolysis`) for a box assigned to a ReaxFF potential,
  following Li et al. 2021 (*Comput. Theor. Chem.* 1200, 113240): ReaxFF minimisation, NPT at 300 K and 0 atm for
  110 ps, then a heating ramp (one job) or isothermal holds (one job per temperature, 1,400–2,100 K by default, the
  velocities drawn at the hold's temperature), 0.25 fs. Holds run under Nosé–Hoover or LAMMPS's quantum thermal bath
  (`thermostat=qtb`, Li's setting: damping 200 fs, cutoff 0.6 fs⁻¹, 100 bins).
- Its module: molecule counts by class (inorganic, C1, C2, C3, C4+), the largest cluster's and the C4+ species' mean
  carbons, the residual mass β (molecules with at least `volatile_below_C` carbons, 6 by default), when each product
  first appears; for a ramp the temperatures where β falls to 95 % and 50 %; for holds the end of the first stage
  t_m, the first-order k fitted as Li did, and Ea and A over 1,400–2,100 K. A project reference `reaxff_pyrolysis`
  (Ea) is compared against.
- `molforge potential-assign` puts a project's box on an imported potential file (ReaxFF's `ffield`, for one) and
  writes its potential, data and protocol files.
- ReaxFF runs are a speed kind of their own (`reaxff`), recognised from `pair_style reaxff`; the speed pilot holds
  6 ps at the hottest temperature with the production timestep and thermostat.
- `molforge property export --env` and the Property panel's **LAMMPS** field pick the cluster's LAMMPS environment;
  the cluster build kit can include the QTB package.
- Fixed before release, from a rehearsal on a cured network: species bond orders are averaged over the last 5 fs
  (LAMMPS stops neighbour-list rebuilds while it averages, which had been the whole 100 fs output interval at up to
  3,000 K); a run folder analysed on its own is read from the stage that ran, not the protocol's defaults; t_m is
  not placed at a run's start.

### Added 2026-12-22: MolForge's own Widom, Arrhenius D, and published intermolecular potentials
- **Widom insertion computed by MolForge** (`core/sorption/widom_np.py`) on a gas-transport bundle's returned
  frames: LJ with the tail term, Ewald for charged gases, overlap screening (100 kT), 1,000,000 insertions per frame
  by default, seconds per frame. Matches LAMMPS's `compute group/group` on the same placements to 0.002 kcal/mol (CO₂)
  and 0.00001 (CH₄). It is now the default: `gas-transport` no longer runs LAMMPS's `fix widom` in the job (`--widom
  cluster` keeps it), and `gas-transport-import` computes the solubilities (`--widom`, `--insertions`).
- `gas-transport --npt-ps`: NPT of the polymer at the run's temperature first, the box then set to its mean volume.
  D's SE from the gas molecules' own D's. `molforge gas-transport-arrhenius`: D at another temperature from runs at
  higher ones, with its SE and E_a, and P with the S of a run at that temperature; labelled as extrapolated.
- `molforge morphology --intermolecular FILE.mfinter.toml` (a published A/C or σ/ε set with charges, geometric
  mixing) and `--lattice as-given` (the CIF's structure, nothing minimised, as HABIT).

### Added 2026-12-22: electrolytes and ionic conductivity (ADR-0051)
- **Ion parameter files** (`*.mfparams.toml`): a published ion set written out with its source, every atom's
  position, charge, σ and ε, and the force field whose conventions it follows. Read as
  `--species FILE.mfparams.toml#NAME:COUNT`; refused when charges do not add up, types repeat with different values
  or a polyatomic species is not rigid.
- **Rigid ions:** every stage integrates them with `fix rigid/small` beside the usual fix on the other atoms
  (`npt … dilate all` under pressure); minimisations hold them.
- **--ion-charge-scaling** (opt-in): the ions' charges × ζ, stated in every run's parameter file and in the report.
  **--non-native-charges** on `molforge slice` gives a solvent RESP charges under a force field with type charges.
- **Ionic conductivity** protocol and property module: σ from the Einstein–Helfand slope of the collective charge
  displacement, beside Nernst–Einstein σ_NE and the ionicity σ/σ_NE, mean ± SE over replicas, in mS/cm.

### Added 2026-12-22: crystal morphology on the measured cell
- `molforge morphology --attachment --lattice measured` keeps the CIF's cell and minimises only the positions,
  reporting the pressure the force field leaves in it. Polar slices report their depolarisation term 2πμ_n²/v.

### Added 2026-12-21: Linux and macOS packages (roadmap 6.8)
- `scripts/build_package.py` builds `MolForge-<version>-linux-x86_64.tar.gz` (with `install.sh`, per user, no root)
  and `MolForge-<version>-macos-arm64.dmg` from the same PyInstaller spec as the Windows installer, with the same
  self-test. Unsigned.
- Tools Setup on Linux and macOS installs LAMMPS (conda-forge's 29 Aug 2024 serial CPU build, labelled: no REACTION
  package, so curing, welding and bond exchange need a LAMMPS of your own) and AmberTools 26.0 from the pinned
  `tools/pixi.lock`, which now covers linux-64 and osx-arm64; pixi itself is pinned per platform.
- The Linux package carries no libraries of the build machine's own system and leaves out Qt's GTK 3 theme and CUPS
  printing plugins: it needs glibc 2.34 or newer (RHEL 9, Ubuntu 22.04, Debian 12 and later), set by PySide6's Qt,
  not the build machine's 2.43. Its README names the floor measured from the bundled files.

### Added 2026-12-22: LAMMPS built here (Linux, macOS)
- Tools Setup › **LAMMPS 29Aug2024 built here** (`molforge tools install lammps-build`) compiles LAMMPS on this
  computer from the pinned release source (stable_29Aug2024_update3, sha256-checked) with conda-forge's compilers from
  the pinned lock file (new pixi environment `lammps-build`) and LAMMPS's own *most* package set: REACTION, FEP, QEQ
  and DRUDE, which conda-forge's LAMMPS lacks, so curing, welding, bond exchange and solvation free energies run on
  Linux and macOS. VORONOI and MACHDYN are left out (CMake would download more code; MolForge uses neither), as are
  libcurl, PNG, JPEG and FFmpeg. Once built it is used before conda-forge's LAMMPS. Five minutes on 12 cores in WSL.
- CI no longer runs the whole matrix for a change to the hand-started packaging workflows only.

### Changed 2026-12-22: the macOS package needs macOS 15 or newer
- The first .dmg from CI (626 MB, self-test passed) opened only on macOS 26: PySide6 6.12's macOS wheels are tagged
  macOS 14 but their bindings are built for macOS 26, and Packmol was compiled for the runner's own macOS. On macOS,
  MolForge now takes PySide6 6.11 (bindings for macOS 15), Packmol is built for macOS 15, the app states 15.0 as its
  minimum, and `scripts/build_package.py` reads every bundled Mach-O file's minimum and refuses a package that asks
  for more (user, 2026-12-22: macOS 15 and newer).

### Changed 2026-12-22: UMA activation checkpointing automatic (ADR-0050 A6)
- A fairchem (UMA) job turns activation checkpointing on only above 3,072 atoms, the largest box measured to fit an
  A100-40GB without it (UMA-S 1.2.1, TF32, water: 3,072 atoms at 10.8 katom-step/s, 4,608 out of memory; with
  checkpointing 2.9 katom-step/s at every size). It is decided from the data file before the cost is projected. Save
  GPU memory (Automatic, Off, On) and `--fc-activation-checkpointing/--no-fc-activation-checkpointing` force it.

### Fixed 2026-12-22: the macOS build and asyncssh 2.25
- asyncssh 2.25 imports its key modules with importlib, which PyInstaller cannot follow; the installed app failed its
  self-test with "No module named 'asyncssh.sk_eddsa'". The spec now collects every asyncssh module.

### Fixed 2026-12-21: `doctor` with a LAMMPS that has no Python module
- `molforge doctor` and the capability checks read the LAMMPS build from `lmp -h` (version, MPI, accelerator
  packages, installed packages and styles) when the LAMMPS found has no Python module for MolForge's Python, as with
  the conda-forge LAMMPS that Tools Setup installs on Linux and macOS. Before, they failed.
- The macOS build of Packmol links GCC's quad-precision library statically and refuses a binary that needs libraries
  outside macOS itself.

### Fixed 2026-12-21: Packmol built for this PC's processor
- Packmol's makefile defaults to `-march=native`, so the Packmol in the Windows installer used AVX2 and FMA
  instructions and would stop with an illegal instruction on processors without them. It is now built for the
  generic x86-64 target (on Linux and macOS with GCC's runtime linked in).

### Fixed 2026-12-21: job numbers of multi-job bundles
- The `submit.sh` of sorption, gas-transport and uptake bundles kept everything `sbatch --parsable` printed as the job
  number; on a cluster whose sbatch prints its SU check first, `submit-bundle` then reported "submitted 0 of 1"
  for a job that was queued. It now keeps only the number, and the job-number file an older script left is read.

### Fixed 2026-12-21: gas transport in polymers (ADR-0047 pilot)
- Gas molecules are placed with a 2.2 Å clearance and 100,000 tries each; the job stops with the counts when a gas
  falls short (LAMMPS only warns), and the polymer is minimised around the held gases. The first pilot had placed
  9 of 40 molecules and no CO₂.
- D is taken from the MSD relative to the polymer's centre of mass, which each run now records (`host_com.txt`): the
  pilot's gases drifted together with the box by ~50 Å, which made the MSD look super-diffusive.
- A replica with too few Widom frames keeps its D and reports S as not determined; `gas-transport` refuses an export
  with fewer than 20 frames; `gas-transport-import` names the reason when no replica can be read.
- S comes from frames of the polymer alone (1 ns NVT before the gases go in, `--host-ps`): the second pilot took
  them from the gas run with the gases removed, and the cavities they left gave 99 % of CH₄'s Boltzmann factor (S 10–18×
  the measured values).
- A Widom step whose insertions all failed (LAMMPS reports μ_ex 0 and a mean Boltzmann factor of 0) now weighs 0, not
  1, in every Widom result (polymer gases, framework Henry coefficients and void fractions, water saturation).

### Changed 2026-12-21: fairchem runs default to TF32; activation checkpointing option
- Exported fairchem (UMA) runs default to TF32: its 50 ps NVE check with UMA-S 1.2.1 drifted −0.0003 meV/atom/ps.
  FP32 stays available for validation runs.
- `--fc-activation-checkpointing` (**Save GPU memory** in the lmp_fc dialog) turns on fairchem's activation
  checkpointing for large boxes: without it UMA-S 1.2.1 ran out of memory on an A100-40GB at 6,144 atoms. A stage that
  runs out of GPU memory now says so and names the option. Such runs are timed separately in the speed registry.

### Added 2026-12-20: NVE stage and energy-drift check (ADR-0050 gates)
- An **NVE** protocol stage (constant energy, continues the previous stage's velocities); **+ NVE** on the Protocol
  page and **Add NVE Stage** in the menu.
- `molforge nve-drift JOB` gives the drift of the total energy per atom (meV/atom/ps) and its fluctuation, from the
  NVE stage's log.
- UMA-S 1.2.1 passes the A2 gate: MolForge's ASE single point equals fairchem's own calculator to 3e-7 eV.
- Chained fairchem stages print thermo to 1e-6 eV (it was 0.01 eV). Projects on a fairchem model no longer copy the
  checkpoint into `forcefield/`.
- UMA gate on the cluster (A100, 128 waters, 384 atoms): the ASE-to-LAMMPS hand-off agrees to 3 µeV in FP32; TF32 runs
  2.1 times faster (0.90 ns/day) with the total energy's fluctuation about 2 % of the kinetic energy's.
- The example plugin's stage is now **NVE/limit** (`fix nve/limit`, each atom's step capped; entry point `nve_limit`)
  instead of NVE, which MolForge now has as its own stage; a plugin stage of a built-in kind is refused.

### Added 2026-12-20: citations for UMA and for imported potentials
- Runs on a UMA checkpoint cite the UMA paper (Wood et al. 2025, arXiv:2506.23971) in `citations.bib`, the entry
  as the model card writes it.
- **Edit Citation…** in the Potential Manager sets the citation of a potential whose file states none.

### Fixed 2026-12-20
- Fairchem (UMA) runs were never added to the speed registry, and their SU projection charged core hours. They are
  now recorded per precision and priced at the cluster profile's SU per GPU hour.

### Added 2026-12-20: frames for a fine-tune (ADR-0050 step A5)
- **Export Frames…** in Analyze and `molforge frames` write a run's frames as extended XYZ. The rule is set per
  export: N frames evenly spaced, every Nth, or N at random with a seed, from a window of frames.
- Each frame records its charge and spin (the keys fairchem reads), the run, frame, timestep and time, and the
  potential that made it. A `.json` record lists the rule and the frames. No energies or forces are written.

### Added 2026-12-20: bonds from distances and molecules by formula in Analyze (ADR-0050 step A4)
- **Bonds from distances** perceives each frame's bonds from interatomic distances (Open Babel's rule:
  0.4 Å ≤ d ≤ r_i + r_j + 0.45 Å, Cordero 2008 covalent radii), for runs on ML potentials that have no bond list.
  The bonds are labelled `perceived (distance)`. When the frame had topology bonds, the two are compared.
- **Molecules by formula** counts the molecules of each formula over time, and the molecules formed and lost
  between frames.
- On four GAFF2 runs (424 frames), the perceived bonds equal the topology in every frame.

### Added 2026-12-19: fairchem models in LAMMPS on the cluster (ADR-0050 step A3)
- A protocol on a fairchem checkpoint exports as a bundle that runs fairchem's `lmp_fc`: one input per stage, the
  state passed by restart file, and a minimisation before the MD through fairchem's ASE calculator. The stage logs are
  joined into one `log.lammps`, with the model's energy under `PotEng` and `TotEng`.
- **Jobs › Export Bundle** asks for the model task, total charge, spin multiplicity and precision (FP32 by default,
  or TF32). `molforge bundle` takes `--fc-task`, `--fc-charge`, `--fc-spin`, `--fc-precision` and
  `--fc-execution-mode`.
- The job fails on a Python traceback, a non-finite or frozen energy, or a missing restart file.
  `fc_chain_result.json` names the step that failed.
- Refused, with the reason: NPT on a task without a trained stress, raw LAMMPS blocks, type masses that differ from
  the element's, a job without a GPU, and local LAMMPS runs of such a protocol.
- The checkpoint stays out of the bundle: each cluster keeps one copy, `<job area>/checkpoints/<sha256>.pt`, which
  the job checks before it starts. `molforge submit-bundle` uploads it the first time, and
  `molforge cluster upload-checkpoint` does it on its own.

### Fixed 2026-12-19: water-uptake swelling and humidities (ADR-0039 part 9)
- `water-uptake-import` fits each host's runs as volume against water count, so swelling no longer depends on a dry
  NPT reference that may still be compacting. It also prints the volume water adds per molecule (Å³ and cm³/mol).
  The swelling against the dry run is kept, starred when its reference was still drifting.
- With `--water-mu`, fugacities above TIP3P's own saturation are labelled. They are drawn open on a grey band in
  the figure and left out of the uptake at 30, 60 and 90 % RH.

### Added 2026-12-19: fairchem checkpoints (UMA) in the Potential Manager (ADR-0050 step A2)
- **Import Files…** takes a fairchem checkpoint (`.pt`): UMA, and fairchem's eSEN and AllScAIP models. MolForge asks
  for its licence and lists its tasks, each with the properties trained and those fairchem adds without training.
- **Run with ML Potential Here (ASE)…** runs it in its own environment (`bootstrap_tools.py fairchem`: torch 2.13.0
  and fairchem-core 2.27.0), with the model task, total charge and spin multiplicity. NPT and cell relaxations on a
  task without a trained stress are refused, pending ADR-0050 question b.
- `scripts/make_tiny_fairchem_checkpoint.py` builds a tiny random checkpoint for the tests, since UMA's weights are
  gated.

### Fixed 2026-12-19: tools bootstrap
- `bootstrap_tools.py` no longer drops the Open Babel environment from `tools/pixi.toml` when it installs another
  environment. Its pixi installs and checks no longer inherit the uv venv's `PYTHONHOME`, which broke packages built
  from source.

### Added 2026-12-18: the fairchem cluster environment for UMA (ADR-0050 step A1)
- `molforge cluster env-build --route fairchem --accelerator none` (and New Build Kit in the GUI) writes the kit
  for running UMA through fairchem-lammps' `lmp_fc`. It contains LAMMPS as a CPU shared library with its Python
  module, without MPI, plus torch 2.13.0 for CUDA 13.0, fairchem-core 2.27.0 and fairchem-lammps 0.4.0, all pinned.
  It gets its own environment because fairchem-core needs numpy below 2.5. The kit holds no model weights.
- The probe runs on a GPU node. It reports the fairchem versions and checks, without weights, that `lmp_fc` is on
  PATH and that the fairchem functions it calls take the arguments MolForge will pass. What stops an environment
  from running UMA is listed in the environment's notes (`envprobe.fairchem_problems`).

### Added 2026-12-17: the NCMC detailed-balance gate on the cluster (ADR-0049)
- The gate runs as four independent chains of 125 attempts, one bundle each
  (`scripts/ncmc_detailed_balance.py --cluster`), pooled with `scripts/ncmc_gate_combine.py`. Each chain unpacks
  MolForge's own source from its bundle and saves its attempts every 10, so a chain stopped at its wall time keeps
  them.
- After a swap, the chains retype by label from the network's type tables (`ncmc.TypeSet`). No AmberTools is needed
  on the cluster. The result is the same as the AmberTools typing, impropers and left-out zero-barrier dihedrals
  included.
- `molforge cluster env-build --route python-cpu --accelerator none` writes the kit for the chains' environment:
  LAMMPS as a shared library with its Python module and EXTRA-MOLECULE, without MPI. Its probe runs on a CPU node
  and checks that the library starts with `dihedral fourier` and `fix external`.
- Export refuses an environment that is planned but not yet built and probed.

### Fixed 2026-12-17: cluster accounting and checks
- A job that fails before LAMMPS starts now records its elapsed time. The ledger's actual SUs now count every core a
  job held (tasks × threads per task × nodes), not MPI tasks only.
- Builders warn when a periodic cell is narrower than twice the pair cutoff. In such a cell LAMMPS drops real
  intermolecular pairs: the images of bonded neighbours.

### Changed 2026-12-17: `gas-transport` includes O₂ by default
- TraPPE O₂ passed its liquid-density check (−0.6 % at 90.157 K, −0.9 % at 110.08 K against NIST; ADR-0047), so
  `--gases` defaults to `co2,ch4,n2,o2`.

### Added 2026-12-17: `molforge morphology --attachment` (ADR-0048)
- The attachment-energy habit of a molecular crystal. The molecules are typed with GAFF2 and the crystal is relaxed
  at 0 K (strain against the CIF reported, with a warning above 2 %). E_att = E_latt − E_slice is computed for every
  whole-molecule cut of each face's d_eff slice, from LAMMPS single points. The cut with the smallest |E_att| sets
  the growth rate. Slices sit in a tall periodic cell with the Yeh–Berkowitz dipole term added by hand, since LAMMPS
  refuses its slab correction in the triclinic cells that oblique faces need. `molforge cleave`'s slab builder now
  takes a thickness thinner than one period. Bulk cells and slices are repeated to at least 24 Å each way, because a
  narrower cell makes LAMMPS drop real intermolecular pairs, the images of bonded neighbours. The cell is relaxed
  by alternating position minimisation with pressure-scaled strain, since `fix box/relax` stalled with the
  positions unrelaxed.

### Added 2026-12-17: `molforge morphology`, crystal habit by BFDH (ADR-0048)
- The face families of largest interplanar spacing after the space group's reflection conditions, found from the
  crystal's own symmetry operations, then the Wulff shape they make, with each family's share of the surface and
  the aspect ratio. Writes a JSON report, the shape as OBJ, and a PNG. Checked on NaCl, graphite, α-quartz and urea.
  Attachment energies follow once the urea paper is in.

### Added 2026-12-17: Submit Bundle on the Jobs page
- A job exported as a bundle can be submitted from the window: select its row and click **Submit Bundle**. MolForge
  shows the account and SUs from the bundle before it uploads it and runs `submit.sh`, as `molforge submit-bundle`.

### Added 2026-12-17: the Gas transport module in the Property panel (ADR-0047)
- **Open Job Folder…** on a returned gas-transport bundle shows S, D, P and the selectivities with each reference's
  difference, the MSD of each gas (log–log, fitted window dashed) or a parity plot against a reference CSV. The
  Property panel's plots take a logarithmic y axis.

### Added 2026-12-17: `gas-transport --shake-h`
- SHAKE on the polymer's bonds to hydrogen with 2 fs steps, half the MD's cost; off by default (ADR-0047 keeps
  1 fs until the choice is made). A gas source's '§' or dash no longer stops the LAMMPS input from being written.
- Each gas's Widom frames are split over the replica's cores (cores ÷ gases parts, read back in frame order), so
  no core sits idle after the MD; the projected hours count it.

### Fixed 2026-12-17: replica melts share their charges
- `molforge polymer` builds the 3-unit oligomer its charges come from with a fixed seed (the default, 61453), so
  boxes built with different `--seed` get the same charges and the second box's RESP comes from the cache. Before, a
  new seed started a new RESP with its own conformers. Builds at the default seed are unchanged.

### Fixed 2026-12-17: packing failures say what to change
- When Packmol cannot pack the box, `molforge polymer` and `molforge box` now say so in one line, naming the
  molecules and density and suggesting a lower packing density, instead of a traceback. A molecule larger than the box
  is named with its size.

### Changed 2026-12-17: GAFF2 alkene impropers GAFF2 doesn't list are left out, not estimated
- An improper on a `c2` carbon with no GAFF2 term is now left out (Info, "left out", and `dropped_impropers` in the
  force-field record), as tleap does with plain GAFF2, instead of parmchk2's analog. A vinyl group or a
  trisubstituted C=C such as natural rubber's no longer needs `--allow-analogs`. Rebuilding a model that accepted
  these analogs before gives it fewer impropers.

### Added 2026-12-17: TraPPE O₂ (Zhang and Siepmann 2006) in the gas library
- Rigid three-site oxygen with a massless centre charge, as in the paper; for gas transport in polymers (ADR-0047).

### Added 2026-12-17: gas solubility, diffusion and permeability in polymers (ADR-0047, roadmap 7.4 and 7.5)
- `molforge gas-transport` bundles, per replica polymer box, an NVT run with rigid TraPPE gas molecules (D from
  their MSD) and Widom insertion of each gas into the saved polymer frames (S, Henry's law), in one job;
  `molforge gas-transport-import` gives S, D, P = S·D in Barrer and the selectivities. D only in the checked
  diffusive regime, else "not determined" with the slope and MSD reached.
- Bundles can give each run several cores (`cores_per_run`, 1, 2, 4 or 8) and their own command line.

### Fixed 2026-12-17: `molforge fetch PROJECT BUNDLE` on a bundle still running
- A named multi-job bundle whose runs have not ended is copied as a snapshot and no longer imported or marked
  fetched, so a later `molforge fetch` (named or not) imports it once the runs end. Naming a bundle again also
  forgets an earlier import.

### Added 2026-12-17: `molforge water-uptake-continue` (ADR-0039 §6)
- Carries returned water-uptake runs on from their final configuration (waters, the anchor and velocities), with no
  second dry NPT; the dry volume and the earlier samples come along, and `water-uptake-import` reads the whole
  history. The 12 December epoxy-network bundle had water still entering after 2 ns (0.5 wt % at 6 mbar to
  2.0 ± 0.4 wt % at 70 mbar, lower bounds); its 24 runs are continued for 4 ns.

### Added 2026-12-17: `dft-bundle --resp-sum ATOMS=TARGET` (ADR-0046)
- Holds a set of atoms' charges to a sum in the periodic fit, exactly (CP2K's linear constraint), e.g. an oxidised
  graphite group and its sheet carbon neutral, as the coronene models' HF fits have it.
- CP2K 2022.1 keeps one `EQUAL_CHARGES` flag for every constraint section, so beside a sum constraint MolForge
  writes each equal-charge group as the pair rows q₁ − q_k = 0 that CP2K would build itself.

### Fixed 2026-12-17: periodic charges with slab sampling looked inside the slab on its lower face (ADR-0046)
- CP2K's SLAB_SAMPLING takes points on one side of each listed atom only (`SURF_DIRECTION Z`: above), and it keeps
  points near other atoms. MolForge wrote a single Z section, so for a slab's bottom face the points lay 3–5 Å
  *into* the slab, through the next sheet; the pristine graphite fit gave ±5,300 e.
- `dft-bundle --task charges --resp-sampling slab` now writes one section per face: atoms above the slab's middle
  get Z, those below −Z.
- `dft-score` now scores slab-sampled jobs too, from the sections in the job's own input: on the graphite job it
  picks CP2K's 40,500 points and reproduces CP2K's RRMS (0.5634).

### Added 2026-12-16: a second, labelled charge set for prepared cellulose (ADR-0046 d)
- `molforge cellulose-charge-set PROJECT RESULTS` adds a CP2K charges job's crystal charges to the prepared file:
  atoms matched to the crystal's, a mean per residue atom name, shifted to a neutral residue, stored with the job,
  the fit's RRMS and the `dft-score` scores.
- Build Interface's cellulose rows gain **Charges**: the file's own (the default) or a labelled set. The slab's
  charge label names the set; a cure's surface takes it as `"charge_set"`.

### Added 2026-12-16: `molforge dft-score`, charge sets scored on a periodic DFT potential (ADR-0046)
- A CP2K charges job now also writes its Hartree potential (`V_HARTREE_CUBE`, stride 1, or more for a cube over
  4 million points). `molforge dft-score PROJECT JOB --charges NAME=FILE` reports each charge set's RRMS against
  that potential:
  - on CP2K's fit points, with the best constant offset (REPEAT);
  - with the charges as CP2K's periodic RESP treats them (Gaussians of width 11.249 Å⁻², no G = 0 term).
- CP2K's own fit is scored first, and its RRMS must reproduce the one CP2K printed. "No charges" gives the scale.
- Why: in a dense molecular crystal, the per-atom comparison of periodic and fragment charges is ill posed. The fit
  sees only the voids, and buried atoms' charges are not determined (cellulose Iβ: the same atom differed by up to
  0.29 e between the two chains).

### Added 2026-12-13: `molforge property gas`
- The gas phase of a finished liquid validation or CED group from the command line, for ΔHvap: one molecule from the
  packed box per replica, `log.gas` into each job folder, then a re-analysis. It also works for a group whose
  `liquid` setting was left empty, which the window's Run Gas Phase Here refuses.

### Fixed 2026-12-13: a group whose summary failed at import is analysed, not shown empty
- `molforge property analyse PROJECT GROUP` on a group whose import-time summary crashed now makes a re-analysis
  with the module's defaults (or shows the newest one, if there is one) and says why. `--version 0` shows the empty
  import-time result as such.

### Fixed 2026-12-13: liquids that shrink a lot while settling no longer stop with "Out of range atoms"
- The settle-then-produce stage (liquid validation, cohesive energy) ran its minimum NPT period as one LAMMPS
  `run`. PPPM sizes its grid stencil for the box at the start of a run, so a liquid packed well below its density
  (UFF tetramethylsilane shrank by 39 % within the first nanosecond) left atoms outside the stencil and LAMMPS
  stopped. The period now runs in `block_ps` pieces, each setting PPPM up again; it can come out up to one block
  longer than `min_ns`. Found on the UFF liquids (ADR-0043): the same run with Ewald, which has no grid, ran
  clean past a million steps.
- The noise pilot (the feasibility check's 100 ps sample) runs its settling and its sampling in pieces of at most
  10 ps for the same reason: UFF trimethyl borate stopped in it on export (2026-12-14).
- 2026-12-16: block-length (250 ps) pieces were not short enough. Six of twelve UFF liquid jobs on the cluster
  (HMDSO, ethanol, D4) stopped 15–122 ps into the stage; D4 went from 0.74 to 0.91 g/cm³ in 15 ps. Every block,
  in the minimum period and after it, now runs in pieces of at most 10 ps, as the noise pilot does; the block
  averages are unchanged (`fix ave/time` carries across runs). The D4 replica that stopped, rerun here, stopped
  at 18 ps with the old input and ran past 170 ps with the new one.

### Added 2026-12-13: periodic charges from CP2K (ADR-0046, first part)
- `molforge dft-bundle --task charges`: a single point, then charges fitted to the periodic electrostatic
  potential by CP2K's RESP module with the REPEAT functional (Campañá 2009): fit points outside the UFF radii
  (`--resp-sampling sphere`) or above a surface (`slab`), equal-charge groups, `--no-repeat` for plain RESP.
  Import Results reads the charges, the RRMS error and the number of points into `dft_report.json`, with the
  mean and range by element.

### Added 2026-12-13: multi-job bundles through submit-bundle, jobs --bundles and fetch
- Sorption, water μ, water uptake and solvation bundles (several `job_N.slurm` in one folder, not project jobs)
  are submitted, followed and fetched by the same commands as other bundles, in any folder that holds them.
  `submit.sh` now records every job number in `.molforge_jobids`, and refuses to submit twice. `fetch` copies the
  bundle into `results/<id>/` and runs the analysis its README names; a bundle whose analysis stops stays unfetched.
  Bundles submitted by the older `submit.sh` are followed by their `slurm-<id>.out` and `.exit` files.

### Added 2026-12-13: periodic DFT with CP2K (ADR-0045)
- `molforge dft-bundle`: a CP2K job bundle as a project job, for an energy (forces, stress), a relaxation of the
  positions or of the cell, or a binding energy (complex, slab and molecule in one job). PBE-D3(BJ),
  DZVP-MOLOPT-SR-GTH and GTH-PBE from the cluster's own CP2K data folder, k-points from a spacing (Γ with OT, a
  mesh with diagonalisation). `submit-bundle`, `jobs --bundles` and `fetch` handle it as any bundle.
- Import Results reads the CP2K outputs (both the older layout and the `FORCES|` / `STRESS|` layout of CP2K 2023
  and later) into `dft_report.json`: energies, forces, stress, convergence, the relaxed lattice against the
  starting one, binding energies.
- `--task frames`: single points on frames of a LAMMPS dump (elements from the run's data file, by atom id),
  returned as `dft_frames.extxyz` with `REF_energy` and `REF_forces` for a MACE fine-tune. `--launcher` and `--exe`
  for a CP2K that `srun` can't start; the import explains a CP2K that never started.
- `--relax-first` (cell relaxations): the positions in the given cell, then the cell from them, in one job.
  `--keep A|B` for a CIF with partly occupied sites: such a CIF is refused without it (ASE would keep every
  arrangement's atoms), and a CIF ASE can't read goes through MolForge's crystal reader. Jobs record the data
  folder CP2K read and its files' checksums; k and −k count as one k-point.

### Fixed 2026-12-13
- The input check before a run (`lmp -skiprun`) still carried out the script's `write_data`: a `final.data` of the
  starting box was left in the job folder and passed for the end of a run that later failed. The check now removes
  whatever it wrote.

### Added 2026-12-13: submit and follow bundles from MolForge
- **Submit to Cluster** in the Property panel, and `molforge property export … --submit`: exports a property
  protocol's bundles after the usual checks, confirms the projected SUs and allocation, then uploads each bundle and
  runs its own `submit.sh`. `molforge submit-bundle PROJECT JOB…` does the same for bundles already exported.
- **Check Bundle Jobs** on the Jobs page, and `molforge jobs PROJECT --bundles`: asks the cluster about every bundle
  not yet fetched (not uploaded, uploaded and not submitted, pending, running, ready to fetch), including bundles
  uploaded and submitted by hand, found by the job number `submit.sh` leaves in `.molforge_jobid`.
- A bundle that already has a job number is never submitted twice. MolForge still never connects for a bundle on
  its own.

### Added 2026-12-13: QEq charges as published, for UFF and DREIDING (ADR-0043 b)
- `--charges qeq` (and QEq in the charge menu) with `--forcefield uff` or `dreiding`: Rappé & Goddard 1991, solved
  once on the build geometry and kept fixed. ns Slater shielding, charge-dependent hydrogen, the eq 5 range limits.
  The paper's 16 elements only; anything else is refused in favour of RESP.
- Checked against the paper's Tables II (20 alkali halides, 0.001 e), III (0.002 e) and IV (14 molecules, 0.015 e).
  SiH4 and LiH are not reproduced by the paper's own parameters; Si compounds get a warning.

### Added 2026-12-13: hydration free energy by decoupling (ADR-0044)
- `molforge solvation` prepares a neutral solute (GAFF2 + RESP) in TIP3P, three replicas, each with its own box and
  18 water windows (charges off in 6 steps, then soft-core vdW off in 13; the shared state counted once), and runs
  the 6 gas-phase charge windows here. With `--run-water` it runs the water windows here too.
- `molforge solvation-export` times a window here on one core and bundles the water windows as one-core runs, with
  the allocation and projected SUs. `molforge solvation-analyse` runs BAR (pymbar) with SE and overlap per pair,
  TI beside it, and reports the replicas' mean and SE with the checks.
- Samples every 0.5 ps, PPPM at 1e-4; water windows run on the CPU (this build's soft-core GPU style stops when
  `compute fep` changes λ), here side by side with `--parallel N`.
- `pymbar` (MIT) is a new dependency; its banner about JAX is kept out of MolForge's output.
- Local GPU runs can now build the neighbour lists on the CPU (`gpu_neigh=False`), which LAMMPS requires with a
  hybrid pair style.
- The one-core bundle exporter shared with sorption names its kind (`solvation-…` bundles, README and ledger).

### Added 2026-12-13: `molforge withdraw-bundle`
- Exported bundles that will not be submitted: the jobs are marked cancelled with a reason, and their projected SUs
  leave the allocation ledger. A job that ran keeps its actual SUs.

### Added 2026-12-13: `molforge chi-check`, χ's feasibility before a blend is built (ADR-0042 §3)
- From the two pure melts alone: the SE of χ a blend at each `--phi` would give with `--replicas` replicas, and the
  replicas that would resolve `--target` (default 0.03). Exit code 4 when it would not. The blend's scatter is
  assumed from the pure melts', so the SE is a lower bound (measured 1.6–2.4 times larger on PS/PnBA).

### Fixed 2026-12-13: Tg scan, a hyperbola on the scan's edge no longer enters the mean (module version 4)
- A hyperbola whose T0 lies on an end of the data, which the fit itself marks as not identified, is still listed per
  replica but left out of the group's hyperbola Tg. A new check, "transition inside the scan", says which end to
  extend. A hyperbola whose width reached its 500 K bound is reported as finding no transition ("hyperbola fit").
- New check "bilinear vs hyperbola": a warning when the two fits differ by more than twice their combined SE.
- Found on the P(S-co-nBA) 50 % scans, where two of three replicas put the hyperbola at the scan's top (440 K) and
  the group still averaged them.

### Added 2026-12-13: DREIDING (ADR-0043)
- The DREIDING force field (Mayo, Olafson, Goddard 1990) as a built-in plugin, `dreiding`: the paper's parameters,
  MolForge's typing rules from its labels, the forms of its tested standard (harmonic θ angles, umbrella inversions,
  Lorentz-Berthelot LJ, 1-4 pairs in full). Hydrogens on N, O, F are H___HB; the hydrogen-bond term is not offered
  yet. `dreiding.energy_check` (LAMMPS against the paper's formulas) and `dreiding.barrier_scan` (relaxed dihedral
  scans): 32 of the paper's 35 Table XI barriers reproduced within 0.07 kcal/mol.
- GAFF2 + DREIDING boxes, as GAFF2 + UFF. `molforge polymer --forcefield dreiding`.
- Citations: DREIDING and UFF force fields now cite their papers (UFF also RDKit).

### Added 2026-12-13: UFF beside GAFF2, UFF polymers, project liquid references (ADR-0043)
- A box may mix UFF and GAFF2 molecules, each wholly in one force field. GAFF2's styles and 1-4 scaling hold for the
  box; UFF-GAFF2 pairs mix by its arithmetic rule while pairs of two UFF types keep UFF's geometric rule, as explicit
  `pair_coeff i j` lines. The parameter file names the combination and labels the box "mixed force fields".
- API v1 (additive): `Combination.own_mixing`, a `(plugin id, rule)` whose like-force-field pairs keep their own
  mixing rule. Default empty: existing combinations are unchanged.
- `molforge uff-scaling-check`: a UFF molecule's conformer energies under UFF's full 1-4 pairs and under GAFF2's
  scaling, side by side.
- `molforge polymer --forcefield uff` (PDMS and other Si or B backbones).
- `system/references.json` key `liquid` is now accepted by `references.set`, with `dhvap_T_K` when ΔHvap was measured
  at another temperature; the liquid report then says the comparison is approximate.

### Added 2026-12-12: water uptake of flexible hosts (ADR-0039 §6, roadmap 7.4 step 2)
- `molforge water-uptake` bundles hybrid GCMC/MD runs: each host (a network's data file and parameter include)
  is equilibrated dry by NPT, then rigid TIP3P is inserted and deleted by `fix gcmc` at a fixed water fugacity
  while NPT MD lets the host swell. One one-core run per host and fugacity (default 6-70 mbar, 8 points).
- `molforge water-uptake-import` reads them back: water molecules, wt % and mmol/g of the dry host, swelling
  against the run's own dry volume, drift check and acceptance per run; per fugacity the mean over the hosts; with
  `--water-mu`, the humidity of each fugacity from TIP3P's own f_sat and the uptake at 30, 60 and 90 % with
  f_sat's SE carried in. Writes `uptake_results.json` and the isotherm figure.

### Added 2026-12-12: TIP3P's own saturated chemical potential (ADR-0039, water uptake step 1)
- `molforge water-mu` bundles the decoupling of one TIP3P molecule from its liquid (22 windows, BAR) with GAFF's pair
  settings; `molforge water-mu-import` gives μ_ex, the liquid density and the saturation fugacity a humidity is
  measured against, each with its SE. Widom insertion was tried first and does not converge for water.

### Added 2026-12-12: manual §13.24, gas adsorption in silicalite-1
- CH₄ (308 K) and CO₂ (305 K) isotherms with TraPPE-zeo against the paper's own simulated isotherms (within 3.4 %, one
  point −6 %), the isosteric heats, and where the CO₂ sits, all from MolForge's own analysis.

### Added 2026-12-12: the sorption site map (ADR-0039 §7)
- `molforge sorption-sitemap FOLDER`: where the sorbate sits. Each molecule's centre is folded into one unit cell
  and copied by the crystal's symmetry (found from the framework). It writes a cube file, the densest sites
  (position, multiplicity, molecules per cell) and projections along a, b and c.
- In Analyze, the Sorption module's `show = site_map` draws the map (`map_axis`, `map_pressure`). Manual §9.11 has
  a new picture.
- GCMC runs now save 200 configurations each for the map.

### Fixed 2026-12-12: sorption q_st across checkpoint chunks (ADR-0039, part 5)
- LAMMPS re-sized PPPM at every checkpoint chunk of a GCMC run, which moved the framework's energy by a constant
  (1805 kcal/mol for CO₂ in silicalite). Loadings were unaffected; q_st was not. q_st now comes from the
  fluctuations inside each chunk, and new inputs fix the k-space once (`kspace_modify gewald … mesh …`).
- CO₂ in silicalite at 305 K, 1–30 bar (the rerun): within 2.8 % of TraPPE-zeo's own isotherm, q_st 26–27 kJ/mol.

### Added 2026-12-11: the Sorption module in the Property panel (ADR-0039 §7)
- **Open Job Folder…** on a returned sorption bundle (or a local isotherm folder) opens the **Sorption (GCMC)**
  module. It shows the isotherm with SE bars, reference isotherms as open squares, the difference from each
  reference per pressure, and the drift check first. `show = q_st` draws the isosteric heat. **Re-analyse** applies
  it again with new settings.
- Every module opened on a folder alone can now be re-analysed from the card. Fixed-choice analysis settings are
  drop-down lists.
- `molforge property analyse PROJECT FOLDER --module sorption` prints the same report. Manual §9.11 has two new
  pictures.

### Added 2026-12-11: sorption, first cluster results (ADR-0039)
- `molforge sorption --timing-from <returned bundle>`: projects a bundle's wall time from the slowest returned run's
  cluster timing per Monte Carlo attempt, at full loading, instead of a local pilot on a nearly empty framework. Each
  sorption bundle's README says where its projection came from.
- First results against TraPPE-zeo's own isotherms: CH₄ at 308 K within 1.5–3.4 % (one point −6 %); CO₂ at 305 K
  below 1 bar within 5 %, higher pressures not yet equilibrated and being rerun (ADR-0039, part 3).

### Added 2026-12-11: sorption part 2 (ADR-0039)
- **TraPPE-zeo** built in (`--model trappe-zeo`), read from the paper's Table 2, with the paper's cutoff, tail and
  Ewald choices.
- **Charged hosts use PPPM,** about twice as fast. It is checked against Ewald at 1e-7 for CO₂ in silicalite, within
  0.0004 kcal/mol.
- **`--box L`:** the gas alone, its density beside Peng–Robinson.
- **Isotherm figures** (PNG and SVG) with `--reference` overlays.
- **Wall-time limits:** runs stopped by the limit are kept when half-sampled.
- **Host bundles** ask for twice the pilot's time.

### Added 2026-12-10: sorption by GCMC, part 1 (ADR-0039, roadmap 8.3)
- `molforge sorption`: an adsorption isotherm on a rigid host (any crystal file) by LAMMPS `fix gcmc` as pure Monte
  Carlo. Fugacity comes from Peng–Robinson. Each pressure reports the absolute loading (mol/kg, molecules per cell)
  with a block SE and drift check, the isosteric heat by the fluctuation formula, and the acceptance rates. Replicas
  are combined. With `--pore-volume`, the excess loading is reported too. Writes `isotherm.csv`, whose header names
  every source.
- `--bundle --cluster --account` times a short pilot here, then packs the one-core runs into 32/16/8-core jobs on
  `single`, showing the SUs. `molforge sorption-import` analyses the results.
- `molforge henry`: Widom insertion into the empty host gives the Henry constant, or for helium the void fraction
  and pore volume. Helium needs the model file's own helium–framework terms (`cross`) with their source.
- Sorbates: TraPPE CH₄, CO₂, N₂, read from the TraPPE site's tables. Framework models come from a JSON file with
  its source. TraPPE-zeo refuses until its values are given.

### Added 2026-12-10: simulated scattering (ADR-0038, roadmap 8.6)
- **Analyze › Scattering** (and `molforge sq`): the X-ray or neutron S(q) of a box, Faber–Ziman normalised, with
  each element pair's share and G(r). By default it sums exactly on the box's own reciprocal lattice, with one set of
  k-vectors per box shared by every pair, so the partials add up to the total; the g(r) transform with a Lorch
  window is offered. q below 2π/L is not reported. Neutron lengths are Sears's (1992), with a deuterate option.
- Crystal powder patterns (`molforge xrd`, or the modifier's `powder` mode on a crystal frame): pymatgen's
  intensities, which MolForge's own structure-factor sum reproduces in the tests, with pseudo-Voigt peaks of an
  instrumental width or a Scherrer crystallite size, and every peak's hkl.
- A measured pattern can be laid beside either, scaled by least squares, with R_wp (stated as not a Rietveld fit).
- `molforge sq` refuses a job that saved no frames, rather than analysing its input structure.

### Added 2026-12-10: the shear strength says how many networks gave it and whether it clears the noise
- When some slides have no first stress maximum, the IFSS is named "2 of 3 networks" and a warning says so (it was
  reported as the mean of all three).
- A new check compares each first maximum with its slide's stress noise (the scatter of the 0.5 Å stress bins while
  sliding): it must stand twice that noise above the sliding stress. Re-analysed, one network each of silica,
  cellulose and graphite fails it; the values are unchanged.

### Fixed 2026-12-10: importing a network cured against a large graphite slab failed
- Writing the project's molecule went through RDKit, which cannot kekulize a 9 × 16-cell graphite slab and takes
  minutes perceiving the rings of a smaller one. A structure with more than 300 aromatic bonds, or one RDKit cannot
  kekulize, is now written directly as V3000 with aromatic bonds (type 4); small molecules are unchanged.

### Added 2026-12-10: oxidised graphite (ADR-0037 part 4)
- **Build › Build Interface…**, graphite: **Oxidise both outer sheets** puts hydroxyl, carboxyl and epoxide groups
  on both outer sheets at the densities you set (groups per nm² of each face), on random carbons fixed by a seed,
  never on neighbouring carbons or carbons that share a neighbour. The surface's label gives the densities and O/C.
- Group charges by RESP (HF/6-31G*) on closed-shell coronene model compounds: `molforge carbon-qm-bundle` exports
  the QM as cluster bundles, `molforge carbon-charges` fits them. The epoxide's five parmchk2 analogs are used and
  labelled; any other analog is refused.
- A cure can be packed against an oxidised surface: the spec carries the densities, seed and fitted charges.

### Added 2026-12-09: graphite as a surface (ADR-0037 part 3)
- **Build › Build Interface…** offers graphite (001) from a passing carbon check, beside cellulose: pristine,
  GAFF2 `ca` at charge 0 with GAFF1's `ca` Lennard-Jones, its types suffixed `_gr` so it never reacts. A resin can
  be cured against it.
- `molforge carbon-check --lj`: the Lennard-Jones checked, recorded; GAFF2's own failed (density +4.27 %).

### Fixed 2026-12-09: a flat bottom sheet left the slab
- The interface builder moved a slab's flat bottom layer a whole period up when its mean height was a rounding error
  below the slab's lowest point, so a graphite slab measured as a bulk cell.

### Fixed 2026-12-09: interface reports called every surface silica
- The work-of-adhesion and shear-strength reports counted a cellulose slab's hydroxyls as SiOH per nm² and added
  silica's silane note. They now name the surface from the project's interface record, count silanols only on a
  slab with silicon, and give a cellulose slab's cell strain against its lattice check. A single run's slip text
  says "at the surface"; the group names the face.

### Added 2026-12-09: `molforge carbon-check` (ADR-0037 §4)
- Bulk AB graphite in NPT (spacing and density within 2 % of Trucano and Chen 1975; the in-plane cell and the
  sheets' flatness reported) and a (10,10) nanotube (diameter against the ideal, bonds intact), run here.

### Manual 2026-12-09 (§13.20: cellulose beside silica)
- The work of adhesion and shear strength on three networks, set beside silica's, with two Analyze pictures.

### Added 2026-12-09: Build › Carbon Nanostructure… (ADR-0037 part 2)
- The kind, cells or tube, sheets or walls, and vacuum, with the atoms and box previewed before anything is built;
  Build types it (GAFF2 `ca`, charge 0) as the open structure. Manual §3.9 with two pictures.

### Fixed 2026-12-09: a large periodic structure froze the Build page
- Its formula went through RDKit's sanitization, whose ring perception does not finish on a 480-atom nanotube. The
  formula is now counted from the elements in Hill order, the same text as RDKit's `CalcMolFormula`.

### Added 2026-12-09: `molforge carbon` (ADR-0037 part 2)
- Builds graphene, AB graphite (bulk or a (001) slab) and single- or multi-walled nanotubes, and prints their
  geometry; with `--directory`, typed GAFF2 `ca` at charge 0 (the accepted `ca-ca-ca-ca` improper analog, labelled)
  as the project's molecule. Manual §11 (generated) and its note.

### Manual 2026-12-09 (§13.20, the epoxy cured against cellulose)
- Three networks cured against the (110) face as cluster bundles, their conversions, the import, the cell's
  stretch carried as a label, and the speed pilot that sized the property export.

### Added 2026-12-09: `molforge property export --speed-pilot`
- The 8/16/32-core speed-pilot bundles from a terminal (the window's **Export Pilot**). An export refused for a
  system size with no measured speed had no command-line way forward; the refusal now names the option.

### Manual 2026-12-09 (α, longer windows)
- §13.17: network 1 with 1 ns + 2 ns windows (2.4 ± 16.5 ppm/K, settling warnings at three temperatures); the
  other two networks not run, by the rule agreed before the run.

### Fixed 2026-12-09: the thermal-expansion feasibility check, and a settling check
- The check divided the box-length noise by √3 with an isotropic barostat, whose three lengths are one; it now does so
  only for an anisotropic one. It also ignored the block errors measured on real runs: it now takes the larger of
  the noise pilot's and the registry's (`thermal_part`, as the other modules), and a group's scatter records its
  window so the measured error scales to a longer one. The three-network epoxy run had an SE 35× its prediction.
- New check **settling**: each window's two halves of V, warning beyond 3 SE (still settling, or wandering more slowly
  than the window).

### Fixed 2026-12-09: the thermal-expansion plot's fit line
- The line was drawn through the first temperature's volume with the fitted slope, so a first point off the line
  dragged it away from the points it was fitted to. The fit now keeps its intercept (`ln_y0`) and the line is the
  fit's; a result stored before this is refitted from its stored points for the plot (`fit_line`).

### Manual 2026-12-09
- §13.19: ethanol κ, ε and γ and the epoxy network's κ, with the measured values (Assael et al. 2013, Uosaki et al.
  2006, Segade et al. 2003, Giner et al. 2007) and four screenshots.
- §13.20: cellulose Iβ from the crystal file to the fibre surface: the steps and where each is, the lattice check
  (GAFF2's own ring bonds failed, the QM-fitted ones passed), and the surface step (171.9 ± 0.5 mJ/m², no chain
  peeled). The manual's link test now decodes a fragment as a browser does.
- §13.17: α_L on three epoxy networks (18.2 ± 16.1 ppm/K, the linearity check warning on all three) and what the
  run's own files say about why; ex-20, and ex-08 retaken with the corrected fit line.

### Added 2026-12-09: carbon nanostructures, part 1 (ADR-0037, roadmap 8.2)
- `build/carbon.py`: graphene sheets, AB-stacked graphite (bulk or (001) slab) and single- or multi-walled nanotubes
  (ASE's builder), all periodic with every carbon threefold; multi-walled tubes must share their axial period.
- Typed with GAFF2's aromatic carbon (`ca`), charge 0, labelled "no π polarisation". GAFF2 has no improper for a
  `ca` with three `ca` neighbours: parmchk2's analog (`ca-ca-ca-ca` 1.1 kcal/mol, 180°, n = 2, "same as
  c2-ca-ca-ca", penalty 31.1) is used for all-carbon structures only (user 2026-12-09) and recorded as an analog;
  any other analog is refused. parmchk2 runs once on 16 atoms and its terms serve any size (it took minutes on
  thousands of atoms).
- Not yet: the window's dialog and `molforge carbon`, the graphite check (§4), oxidised surfaces, IFF's virtual-π
  option.

### Added 2026-12-09: cure bundles for a network cured against a surface
- A replica network cured against a surface had no cure bundle: **Export Cure Bundles** refused, since the bundle
  packed a bulk mixture. `recipes.export_cure_bundle(..., surface=)` now packs against the surface and writes the
  z-only NPT before the cure, as `surface_cure` does here; the import retypes the box with the surface's types and
  keeps its surface record. Replica networks export the same way; the cellulose worked example (ADR-0032 §4) runs
  its three cures as bundles.

### Added 2026-12-09: the cellulose surface step (ADR-0032 §3)
- `scripts/cellulose_lattice_check.py surface` (`cel.surface_check`): after a passing lattice check, the slab in
  vacuum (NVT, 1 ns, z not periodic with slab PPPM) and a bulk reference, both cut from the crystal at the lattice
  check's averaged cell and run without the tail correction. It reports the surface energy with its SE and any chain
  that peels (its centre moved outward by more than half a layer spacing), and records both in the prepared file.

### Fixed 2026-12-09: the system's Tg in `molforge property export`, `run` and `smoke`
- The thermal expansion's temperatures are relative to Tg (T_low and T_high at 0 mean Tg − 150 K and Tg − 30 K). The
  command line wrote the job scripts before it filled in the project's Tg scan (or `--tg`), so every thermal-expansion
  export ended in a traceback, the epoxy α bundles' among them. The values now carry the Tg before any script is
  written, as the window's do; `property smoke` takes `--tg` and `--tg-source` too; a protocol that still has no Tg is
  refused in one line (exit 3).

### Fixed 2026-12-07: rNEMD on a crosslinked network
- The long box of `rnemd_produce` is built with `replicate 1 1 n_z`, which places bonded atoms by their image flags. A
  cured network's bonds wrap the box, so its image flags cannot all be consistent: the epoxy smoke test split bonds
  between copies (potential energy 2×10⁷ kcal/mol, "Bond atoms missing" at step 102). On a network the stage now
  replicates by minimum-image bonds (`bond_periodic` = 1, `replicate ... bond/periodic`); the long box's energy is
  then three times the single box's (9090 against 3031 kcal/mol) and energy holds through the swaps. Liquids keep
  plain `replicate`. `molforge property export` reports a failed smoke test as a message, not a traceback.

### Fixed 2026-12-07: a replica network's cure imported from the command line
- `molforge import-results` read a cure bundle as an ordinary job: no network was stored, and a density of 1.0000
  g/cm³ was reported. `molforge import-cure` made a replica's network the project's own. Both now import a cure as
  the Jobs page does: a replica network's cure is stored as that replica's network (and says so); any other cure
  becomes the project's system.

### Fixed 2026-12-07: the feasibility check took a run that had been set aside
- The noise registry held both ethanol κ groups at 4500 atoms: the run set aside (ΔT 100 K, block error
  0.0033 W/(m·K)) and its rerun (0.0295). On a tie in size the check took the first, and the epoxy κ check predicted
  an SE of 0.003 W/(m·K) for a quantity measured at ±0.014. A project's rerun now replaces its earlier group at the
  same size, and the check names the group it leaves out; groups of different projects at one size are pooled. The
  epoxy check now gives 0.029 W/(m·K) for 3 replicas of 1520 atoms; ethanol γ's moved the same way (0.85 mN/m).

### Added 2026-12-07: what plugin API v1 promises, versions within 1.x, deprecation (ADR-0036, roadmap 6.7)
- **What is promised:** every name `molforge.api` exports, and on each class the members a plugin implements or calls
  (210 of 236). From 1.0.0 they keep their names, signatures, meaning and units until 2.0. The API reference marks the
  other members *Not part of plugin API v1*.
- **New names:** `Bonds` (a frame's bonds) and `MolForgeDeprecationWarning`.
- **The console:** the functions of manual §12.2 keep working through 1.x and are deprecated before any change.
- **Deprecation:** a deprecated member keeps working until 2.0 and warns once per plugin, naming its replacement.
  Window › Plugins marks the plugin's row *uses deprecated API*, and `molforge plugins list` prints the message.
- `scripts/api_snapshot.py` refuses, once the API is stable, to record a promised member that was removed or changed
  incompatibly.

### Changed 2026-12-07: a plugin's declared API version
- `molforge_api = "1.N"` now means `">=1.N,<2"`: a plugin written for a later API version is refused with both
  versions named. Before, only the major number was compared, so such a plugin registered and failed later.

### Added 2026-12-06: the plugin API's surface is recorded (roadmap 6.7, ADR-0036 proposed)
- `scripts/api_snapshot.py` records every name `molforge.api` exports and every public member of its classes, with
  signatures (`docs/api/surface_v1.json`: 33 names, 226 members). `tests/test_api_surface.py` fails on any change
  until it is recorded, so what plugins can reach changes only on purpose.
- ADR-0036 proposes what 1.0 freezes (a promised tier on each class), how versions count within 1.x, the deprecation
  rules until 2.0, and a promise for the console's `mf`; the decisions are the user's.

### Added 2026-12-06: the developer guide and the API reference (roadmap 6.5, 6.6)
- **Developer guide chapter 6, the console and scripts:** how the console is built, how to add a function to `mf`,
  and a script that makes and analyses a project without the window (`examples/scripts/ethanol_headless.py`). It says
  what is promised: only `molforge.api`; `mf` and `molforge.core` may change in any release.
- **The guide's code is tested** (`tests/test_developer_guide.py`): each class shown is the example plugin's class,
  chapter 6 quotes the script, which runs; every link resolves and every `molforge` command named exists. Chapter 4
  named `molforge reanalyse`, which never existed: it is `molforge property analyse`.
- **The API reference** (`docs/api/`) is built in CI with warnings as errors and every type in a signature resolved;
  the types a plugin meets without importing them (`Bonds`, `Registered`, `DiskCache`) are documented.

### Fixed 2026-12-06: thermal conductivity by rNEMD stopped at its first block
- `fix thermal/conductivity` updates its energy only on swap steps; the energy was read every 100 ps, which the default
  swap interval of 1500 steps does not divide, and LAMMPS stopped. It is now read at the first swap step at or past
  each block.

### Added 2026-12-05: pictures in the worked examples (manual Chapter 13)
- 15 pictures of the example projects reopened in the window: the boxes of §13.1, §13.4, §13.6–13.8 and §13.16
  (slabs and stacks seen from the side), and the property results of §13.16–13.18 with their cards and curves.
  Each shows the numbers the text reports. `scripts/manual_shots.py --part 13` retakes them from copies in which
  every cluster detail is replaced by the made-up ones.

### Fixed 2026-12-05: found by the Chapter 13 pictures
- **Analyze:** opening a property job (CED, Tg, thermal expansion) whose log has a Density column stopped with
  KeyError 'n_completed': the density line read the property group's summary as a density group's. The property
  group is shown on the Property card.
- **Build:** a reopened interface box of 800 waters was described as "800 × silica_…", the open slab, because the
  water (built from its SMILES) was never saved as a structure. A species whose molecule is missing is named from the
  box's record.
- **Property tab:** a module without run curves (CED) showed empty axes and took the tab from the Plot; it now
  leaves the Plot in front and says why.
- **Reports:** label floats are rounded to 6 significant figures (`T_range_K [236.087, 356.087]`).
- **Settings forms:** a float setting whose default is 0 showed 10 decimals (`0.0000000000`); now 3.

### Changed 2026-12-05: cellulose's residue charges from an equivalenced, two-minimum RESP fit (ADR-0032, amended)
- One fit to the lowest HF minimum left the two identical middle residues of cellotetraose up to 0.34 e apart on
  their buried ring atoms. `cellulose-prepare` now holds those residues equal atom by atom (`resp.tie_atoms`, in both
  stages) and fits both HF minima with equal weights. RESP gains `equivalent=` and `mirrors=`; `charges.compute` and
  `workflow.parametrize` pass them, with the weighting, through.

### Fixed 2026-12-05: the cellulose lattice check ran on one core
- `lattice_check` asked the engine for no accelerator suffix, so `--threads` only set `OMP_NUM_THREADS` and every
  style ran serially (about 0.7 ns/day for the 5376-atom check, days for its 2.5 ns). It now uses the OpenMP
  styles by default (about 9 ns/day on 10 threads here); `cellulose_lattice_check.py check --accel` chooses.

### Fixed 2026-12-05: the cellulose lattice check stopped before its first step
- PPPM was set up before the monoclinic box was read, and LAMMPS refused it. The k-space lines now follow
  `read_data`.

### Added 2026-12-05: worked example of self-diffusion and viscosity (manual §13.18)
- Ethanol at 298.15 K on the cluster: η 0.949 ± 0.020 mPa·s (30 replicas, time decomposition), D∞ 1.188 ± 0.019
  × 10⁻⁹ m²/s (Yeh–Hummer with the computed η).

### Added 2026-12-05: the roadmap (`docs/roadmap.md`)
- Phase 6 (finish, developer guide, API reference, 1.0), Phase 7 (the remaining properties), Phase 8 (the missing
  modules), against the capability areas of a commercial materials-simulation suite.

### Fixed 2026-12-04: a refused submission was recorded as a job
- When the scheduler refused a job (here: the allocation could not cover the job's whole wall-time request), a
  bundle's `submit.sh` wrote the scheduler's message to `.molforge_jobid` and printed "Submitted job sbatch: error: ...".
  It now shows the scheduler's words, records nothing and stops with status 1; warnings printed beside a job number are
  shown too. The same check is in `continue.sh`, and a refusal left by an older script is reported as such by
  `import-qm` / `cellulose-prepare` instead of "the job has not ended".
- A `.molforge_jobid` written by an older script (the scheduler's SU check, then the number) is read for its job
  number on import.
- Every bundle README gains a **Held:** line: the cores (or GPUs) × wall time the scheduler may require the allocation
  to cover at submission, beside the projection. A QM export whose wall time is far above the estimate says so.

### Fixed 2026-12-04: the thermal expansion's speed pilot would have run at 0 K
- Export Pilot took the protocol's `T_high`, which is 0 when the range comes from Tg (Tg − 30 K). The pilot now runs
  at the top of the range (`export.pilot_temperature`); other protocols are unchanged.

### Added 2026-12-04: measured self-diffusion coefficients for the transport references (ADR-0033)
- D at 298 K of methanol and ethanol (Hurle, Easteal and Woolf 1985), ethanol and acetone (Bellaire et al. 2020) and
  ethyl acetate (Uminski et al. 1965, via the Suárez-Iglesias et al. 2015 compilation), each with its source, where it
  was read, its method and uncertainty. Like the viscosities, none is compared against until checked.

### Changed 2026-12-04: thermal expansion reports α_L = α_V / 3 (ADR-0031, amended)
- With anisotropic NPT, α_L was the mean of the three axes' fits; each fit is weighted by its own SEs, so on a
  scattered run (the first epoxy example) the axes' mean was −71 ppm/K while α_V / 3 was +16. α_L is now α_V / 3 with
  either barostat, and α_x, α_y, α_z are labelled an isotropy diagnostic (module version 2; stored groups change on
  re-analysis).

### Added 2026-12-03: transport in liquids (ADR-0033)
- **Self-diffusion** (`self_diffusion`): liquid validation's settling, then NVT at the NPT mean volume with every
  molecule's centre of mass written; D per species from the mean-square displacement over every time origin, the
  diffusive range found and reported, and D∞ with the Yeh–Hummer box-size correction when a viscosity is known (given
  with its source, this project's viscosity group at the same temperature, or a reference).
- **Shear viscosity** (`viscosity`): the same start, the five shear components of the pressure tensor written every
  2 steps, 30 independent replicas by default, and the time-decomposition method (Zhang, Otani and Maginn 2015) with
  a bootstrap SE; the plain Green–Kubo value is reported beside it.
- A property protocol can set its own default replica count (the Property panel now allows up to 64).
- Measured viscosities of five benchmark liquids at 298.15 K, each from its article's ThermoML data file, are
  included for the user's check; they are not compared against until checked.
- Manual: chapter 7, *Self-diffusion* and *Shear viscosity*.

### Fixed 2026-12-03: the feasibility check counted a peak group's thermal noise twice
- A group recorded without per-replica thermal errors (an IFSS peak) keeps its whole scatter as `s_rep`, thermal part
  included; the check added the noise pilot's thermal part on top. It now takes that part out once and says so
  (the IFSS re-check: 7.42 MPa predicted for 3 networks, 6.04 now, 6.06 measured). Registry entries carry
  `thermal_included`; older ones are read by their zero thermal SE.

### Added 2026-12-03: Submit QM to Cluster (RESP)
- **Force Field page and menu, Submit QM to Cluster…**: RESP's HF/6-31G* steps go to the cluster as a project job,
  with your own sign-in. The conformer search runs here; the job is staged (inputs committed), uploaded and submitted,
  charged to the allocation named in the form (required), and its projected SUs go into the ledger.
- The Jobs page follows the job like any cluster job. Fetching it copies back only what the charges need (energies,
  optimised geometries, ORCA's and the scheduler's outputs), then hands the folder to the Force Field page, which
  finishes RESP when the molecule open is the one the job ran on (same atoms in the same order), and otherwise says
  where the results are. A failed job changes no charges.
- The Force Field menu also has **Export QM Job Bundle…** and **Finish from QM Results…**.
- Manual: chapter 4 §4.7 (both routes, with the new form) and chapter 8 §8.6.

### Added 2026-12-03: cellulose Iβ from the paper's own CIF, and its RESP on a cluster
- **The crystal reader** (`build/chain_crystal.py`) reads Nishiyama et al. 2002's file as it is published:
  - **two data blocks** (the X-ray and the neutron refinement): the first block with complete atoms is used (here the
    neutron one; the X-ray block has no hydroxyl hydrogens), or the one named with `block`; the choice is recorded;
  - **no space-group name** (`?`): the file's own symmetry operations expand the cell;
  - **deuterium** sites are read as hydrogen, and the reader says how many.
- **`molforge cellulose-qm-bundle`** cuts the capped cellotetraose from the crystal and writes its RESP QM steps as a
  bundle; **`molforge cellulose-prepare`** finishes it (RESP with three residue groups at zero charge) into
  `system/surfaces/cellulose_ib.json`.

### Changed 2026-12-03: QM bundles name their account and show their SUs
- A RESP QM bundle's README now has the same **Charged to** and **Projected** lines as a LAMMPS bundle (SUs = cores
  × the estimate's hours, with its range), the projection goes into the SU ledger, and `plan.json` keeps both.
  The README warns when the wall time asked for is below the estimate's upper end.
- Two QM bundles made within the same second no longer collide (the second gets a numbered id).

### Fixed 2026-12-03: a protocol saved outside the Protocol page was written over
- **Before:** the Protocol page read `protocol/in.*` when the project opened and then wrote its own copy on every
  edit. A save from another editor, or from the Code page, while MolForge was open was lost at the next edit on the
  Protocol page, against ADR-0005's rule that a hand edit is never overwritten.
- **Now** the page loads the file again when it changed on disk: when the page is shown, and when MolForge comes
  back to the front. An edit on the page made before that is not written over the file; the page says so and
  shows the file's version.

### Fixed 2026-12-03: IFSS groups never reached the noise registry
- **The cause:** an IFSS is a peak, so a network has no block error (its thermal SE is empty). The registry's
  scatter entry could not average an empty SE and raised; the import ignores registry errors by design, so no
  IFSS group was ever recorded and the feasibility check kept saying "the SE is not known yet".
- **Now** only the known thermal SEs are averaged; with none, all of the observed scatter between networks counts
  (the larger, safer estimate).

### Fixed 2026-12-03: the thermal expansion smoke test ran at full length
- **The smoke test** of the equilibrium thermal expansion protocol (ADR-0031) did not shorten its stage: it ran every
  temperature's 100 + 200 ps here (about 16 min each at 1520 atoms) instead of 1/2000 of them. It is now scaled like
  the other stages, and its output files are part of the smoke test's completeness check.
- **A new test** builds every registered stage kind and requires the smoke scaling to shorten it at least 500×, so a
  new stage cannot be missed again.

### Changed 2026-12-03: the user manual opens in the browser
- **Help › User Manual (F1)** now opens the manual as web pages in the default browser instead of a window inside
  MolForge, so it stays open on its own: in tabs, beside MolForge, or after MolForge closes.
- **The pages** (`core/manual.py`) are built from `docs/manual/` into the MolForge home's `cache\manual` (`~\.molforge\cache\manual`;
  `MOLFORGE_MANUAL_HTML` to choose), and rebuilt only when the Markdown or the pictures
  change (under a second). The sidebar lists the chapters and the open chapter's sections. The search box (**/**)
  searches every section; `index.html?q=words` opens with a search. Light and dark follow the system. No server:
  plain files, which can be bookmarked.
- **Markdown** is read with markdown-it-py (MIT), now a direct dependency; raw HTML in the Markdown is shown as text.

### Added 2026-12-03: the gas phase from the window
- **The Property panel's Gas phase card** (liquid validation, cohesive energy density): each species' gas runs per
  replica, with ⟨E_pot⟩ ± SE where they exist; **Run Gas Phase Here** runs the missing ones on this PC. Each
  molecule is taken from the open packed box; the runs go to the project's `jobs/gas_local`, where the analysis
  looks by default. Before, the gas phase was run from the Python console only.

### Fixed 2026-12-03: the CI's LAMMPS job
- **The cause:** conda-forge's Packmol moved from 21.2.1 to 100.x on 2026-12-02. Its boxes failed MolForge's periodic
  close-contact check, so 11 tests in the `lammps-validation` job have failed on every push since.
- **The fix:** the job now pins `packmol=21.2`, MolForge's own series (it builds and bundles 21.2.3).
- **Packing records:** a packed box now records the Packmol version that ran, as Packmol prints it, and says when it
  is not 21.2.3. Before, every box was labelled "Packmol 21.2.3".
- **Tests that need AmberTools** (cellulose, the gas phase, the cohesive energy liquid) now carry the `amber` marker,
  so they are skipped where AmberTools 26 is not installed, as the others are.
- **An analog without a penalty:** some parmchk2 versions write "same as c3" with no penalty (AmberTools 25, for
  GAFF2's c6). Typing crashed on it; it is now an analog of unreported penalty, refused without the opt-in.

### Added 2026-12-03: a cellulose Iβ surface (ADR-0032)
- **Chain crystals from a CIF** (`build/chain_crystal.py`): partly occupied sites chosen explicitly, missing hydrogens
  refused, infinite chains found along c, and orthorhombic slabs cut along (h k 0) between whole chains.
- **GAFF2 cellulose** (`build/cellulose.py`, force field `gaff2_cellulose`): residues named from their rings; a capped
  cellotetraose cut from the crystal, typed and charged (RESP with each residue constrained to zero); its two middle
  residues applied to every residue of a crystal or slab; the surface's labels suffixed `_cel`.
- **The lattice check** (`scripts/cellulose_lattice_check.py`): the bulk crystal under fully anisotropic NPT against
  the CIF's cell (lengths and density within 2 %, γ within 2°, no chain more than 2 Å from its site). A prepared
  cellulose without a pass is refused as a surface.
- **Build › Build Interface…** chooses the surface: the open slab, or cellulose Iβ from a prepared file (the
  project's `system/surfaces/*.json`), with its face and size. New molecules are typed with GAFF2.

### Added 2026-12-03: cohesive energy density and thermal expansion (ADR-0031)
- **Thermal expansion** (`thermal_expansion`): equilibrium NPT at five temperatures in the glass (Tg − 150 to Tg − 30
  K by default, from the project's Tg), anisotropic, with α_V, α_x, α_y, α_z, α_L, an isotropy check and a
  linearity check.
- **The Tg scan's expansion** now comes from each line's own fit away from Tg, with α_L in ppm/K ("isotropic
  assumption") and a note that it is a cooling-scan α.
- **Cohesive energy density** (`cohesive_energy`): CED and δ of a liquid or an uncured mixture from liquid
  validation's run and each species' gas phase; a crosslinked network is refused (no separable molecules).
- References `thermal_expansion` and `cohesive_energy_density` in `system/references.json`, each with its source.

### Fixed 2026-12-03
- **Replica networks of a network cured against a surface** were cured without the surface by Build Here; they are
  now cured against the same surface. The cure bundle refuses such a network.

### Changed 2026-12-03: the interfacial-shear spring
- **The default spring is 100 kcal/mol/Å²** (user; was 10). At 10 the spring stored the slide instead of passing it
  on: over 10 Å the matrix moved 1.4 Å (10 m/s) and 3.1 Å (1 m/s), and neither slide reached a stress maximum. At
  100 it moved 9.2 Å and gave an IFSS of 247.5 MPa at 2.25 Å (manual §13.16). The spring is in every result, as
  before.

### Changed and fixed after the second 2026-12-02 report (DGEBA refused by GAFF2 again)
DGEBA was refused again: its eight epoxide torsions (penalty 92–266) and the improper `ca-ca-ca-os` (41.9) are
analog terms. MolForge already had QM fits for all nine, accepted by the user, but only inside two projects. A sweep
of 40 molecules (epoxies, hardeners, anhydrides, solvents, aromatics) × GAFF2, GAFF, OPLS-AA, PCFF and PCFF-IFF,
each with and without the opt-in, found the rest. There were no crashes.

- **Changed: the accepted fits ship with MolForge** (user decision 2026-12-02). Fourteen GAFF2 terms are now in
  `core/ff/fits/gaff2/`, with a README listing each one's model compound, terms, RMSE and acceptance date:
  - the Phase 3c epoxide terms (2026-11-25);
  - the 3c-lite aromatic impropers and `ca-ss-ss-ca` (2026-11-22).

  They apply automatically to GAFF2 typing in the Force Field view, `molforge build` and new networks. Each fit is
  labelled FITTED, GENERIC or CHECKED with its file, and a project's own `structures/fits/` take the place of a
  built-in fit of the same term. GAFF2 now types DGEBA, DGEBF, BDGE, DDM and aniline with no opt-in. A molecule
  charged with something other than RESP gets a single warning that names the terms.
- **Unchanged (user decisions 2026-12-02):**
  - aromatic impropers without a fit stay opt-in: `ca-ca-ca-oh` in phenol and bisphenol A, `ca-ca-ca-no` in
    nitrobenzene, and pyridine's `ca-h4-ca-nb`; parmchk2 takes `X-X-cc-X` for them, 10.5 kcal/mol at penalty about
    42;
  - PCFF keeps refusing the bonds, angles and torsions that pcff.frc's class II sections lack (styrene, MMA,
    acetonitrile, DMF, DMSO, nitrobenzene, 2-ethyl-4-methylimidazole, anhydrides). Its `cff91_auto` sections stay
    unused (ADR-0022);
  - PCFF's three-membered rings keep their warning.
- **Fixed: the Force Field view and `molforge build` ignored a project's accepted fits.** Only network recipes used
  them, so a single DGEBA was refused even in the project that held its fits.
- **Fixed: a cure bundle was imported without the fits it was exported with.** The import now prepares the recipe
  with the fits recorded in the bundle's rebuild spec. A bundle without that record uses none, as before.
- **Fixed: OPLS-AA refused DDM and bisphenol A even with RESP chosen in place of its charges.** The error "atom-type
  charges sum to −0.7050 e" was about charges that RESP replaces; with non-native charges it is now a note. **Apply
  Suggested Opt-in and Reassign** now ticks the non-native option and selects RESP.
- **Fixed: MolForge could crash on quitting while Analyze computed a frame** (found by the full test run). The
  frame arrived after the window had closed and was rendered into a viewport that had released its OpenGL context.
  VTK then failed to get a pixel format, and the process died with an access violation. A closed viewport now draws
  nothing.
- **Fixed: OPLS-AA's note about trigonal centres without an improper counted sp3 amines.** IPDA and DETA had no such
  centre; now only sp2 C and N count.
- **Found, not MolForge's to fix:** gaps in foyer's `oplsaa.xml`:
  - no type for an epoxide CH carbon, caprolactam's ring CH2 next to N, or 2-ethyl-4-methylimidazole's C2;
  - two types match an anhydride's carbonyl carbon;
  - non-integer charge sums for aniline, DDM, bisphenol A, styrene, thiophene and chloroform (foyer's own chloroform
    types give +0.54 e).

  Separately, PCFF types nitrobenzene's charge-separated O⁻ as `o`; the molecule is refused anyway, since pcff.frc has
  no `cp-n=2` or `n=2-o=` bond.

### Fixed from the problem report of 2026-12-02 (DGEBA: every force field refused)
The refusals stand: GAFF2's epoxide dihedrals are analog terms with penalties of 92–266, foyer's OPLS-AA has no type
for the epoxide CH carbon, and PCFF lacks cross terms and a `c3h-c2-oc-cp` torsion for DGEBA. Fixed around them:
- **PCFF typed an epoxide as an open-chain ether** (`oc`, `c1`, `c2`). `ring:PLANAR(3)` in `pcff_templates.dat` was
  read as "all ring atoms sp2"; three atoms are always in a plane, so the ring types `o3e` and `c3h` now apply. PCFF
  then gives the ring open-chain angle terms through its equivalences (θ0 104.5° and 111.3° for 60° angles); a
  warning now says so.
- **Apply Suggested Opt-in and Reassign did nothing for PCFF and PCFF-IFF:** it did not tick *Set missing cross terms
  to zero*, so it reassigned with the same errors.
- **A failed assignment kept the previous force field:** after OPLS-AA failed, the molecule still had PCFF-IFF's types,
  charges and record; the log called them OPLS-AA's and the page switched back to PCFF-IFF. They are now removed.
- **foyer's atom numbers count from 0:** the OPLS-AA error now names the atom as the Atoms table does, with its
  neighbours and ring.

### Fixed from the problem reports of 2026-11-30
- **Validate failed in a OneDrive folder** (PermissionError on `.molforge/cache/validate`). Working folders that are
  recreated (validation, smoke tests, benchmark bundles) are now emptied and reused when a sync client or Explorer
  holds them, or a numbered sibling is used when a file in them is still open.
- **IndexError during Optimize Geometry with the box shown:** the molecule's live frames were drawn into the packed
  box's view. Frames that do not fit the view's atoms are now dropped.
- **A sketched molecule took the previous molecule's name** (a butadiene was written as `data.water`). A name the
  user typed is kept; a name left from the previous molecule goes to the next molecule only if it is the same
  molecule. Otherwise the new one is named by its formula.
- **MACE run with this PC's LAMMPS:** each replica was staged and then failed at validation (`mliap unified` needs
  the PYTHON package). Run Locally and Validate now refuse a MACE box at once on a build without a MACE route, and
  point to the local ASE run.
- **A protocol could not be removed to make a new one.** After a force-field change the box is cleared, so Create
  Density Protocol was disabled and the old protocol stayed; clearing the script then saved a protocol with default
  settings (`data.system`, no units). New: **Delete Protocol…**; a cleared script keeps the system's settings; a
  script without its settings block is not saved; the page says why Create is disabled.
- **The noise pilot ignored the box** (found by the chapter 13 interface example, 2026-12-02): it was built with an
  empty protocol context, so an interface box's pilot had no silica–matrix columns and the IFSS and W_int checks
  read "SE not known". The pilot now gets the box's context (also the z barostat of an interface or weld box and an
  ML potential's units); a stored interface pilot without those columns is measured again.

### Interfaces (ADR-0030, 2026-11-30)
- **AMBER-IFF silica:** INTERFACE FF's silica in a GAFF2 box, in IFF's own AMBER form (Emami et al. 2014, SI §S3.3).
  - CHARMM27-IFF parameters with the Si–O r0 at 1.65 Å, under GAFF2's 1-4 scaling.
  - IFF's validated 12 Å cutoff and PPPM 1e-5.
  - `bond_style special`, which could have kept IFF's full 1-4 terms, refuses any k-space solver.
  - Accepted on the heat of immersion in water (`scripts/iff_immersion_check.py`).
- **A network cured in place against a surface:** the uncured resin is equilibrated against the slab with z coupled only, then cured with fix bond/react. The slab keeps its own types and never reacts. Replicas rebuild the same way.
- **Work of adhesion:** the silica–matrix interaction energy per area, labelled "potential-energy interaction, not the thermodynamic work of adhesion". An opt-in pull gives the work of separation at its rate, and where it broke.
- **Interfacial shear strength:** spring-driven sliding of the matrix over the silica at a held normal pressure. It reports the IFSS (the first stress maximum), the sliding stress, the normal stress, and whether it slid at the face or inside the matrix.
  - The velocity, the spring, the silanol density and the untreated-surface note are in every result.
- **Every interface result states the surface's silanol density**, counted from the run's own data file.
- **Fixed:** an equilibrated interface box passed as homogeneous bulk, so its tail correction was switched on. The interface record now marks it as not bulk.
- **Fixed:** the z-coupled equilibration (weld stacks, interfaces) rescaled the box in x, y and z to the mean volume. It now rescales z only.
- The noise pilot of an interface box also records the silica–matrix energy and the force on the silica.

### Network mechanics (ADR-0029, 2026-11-29)
- **Tensile test:** Young's modulus, Poisson's ratio, yield and peak stress, from a pull along x at a constant strain rate with the sides held at P by the barostat.
  - The strain rate is in every result.
  - Replicas are separate networks.
  - The report warns when the box was not stress-free at the start, or when the sides lag the extension at a fast rate.
  - Fit-start settings let a re-analysis move the fits later.
- **Elastic constants:** finite ± strains of all six components, with the stress time-averaged at T; or minimised, labelled "0 K, minimised". There is no fluctuation route.
  - The report gives C with an SE per constant, Voigt, Reuss and Hill moduli, and E and ν.
  - It checks stability and symmetry, and runs an **isotropy null test**: the constants an isotropic network does not have measure the real noise, so slow stress fluctuations that a block error misses are caught.
- **Shape-memory cycle:** heat above Tg, deform, cool under load, unload, reheat, giving shape fixity R_f and recovery R_r.
  - Exchange off and on run on the same networks and are compared by the 2 SE rule.
  - The preflight gates the cycle at Tg ± 50 K.
- **Feasibility estimates** for all three. The noise pilot now also records σ_xx and the box lengths.
- **Worked examples in Chapter 13 (§13.15),** run here: the tensile test and the elastic constants on the epoxy network, and the shape-memory cycle on the vitrimer. The short runs show the checks at work.
- **Fixed:** a local run of a protocol that averages the box volume (step strain, elastic constants) failed its dry-run validation. Nothing is averaged in a dry run, so the box was scaled by 0.
- **Fixed (a guard of the new protocols):** the elastic constants redefine the long-range solver after the box turns triclinic, as LAMMPS requires. The cycle's Berendsen barostat gets a realistic bulk modulus; LAMMPS's default of 10 atm blew the box up.
- The feasibility check now says "SE unknown" when nothing is measured yet, instead of an SE of 0.
- A report lists the values that are the same in every version on one line.

### Property modules, steps 2–4: liquid validation, the feasibility check, the Property panel (2026-11-29)
- **ADR-0028 accepted** with the user's answers.
- **The feasibility check:** before an export, the preflight states the signal a property protocol is trying to measure against the SE it will have for the box, the run lengths and the replica count.
  - **The thermal noise** comes from a **noise pilot**: 100 ps on replica 1's system, run here before the first export. A large box can send it as one small cluster bundle, and a skip needs a recorded reason. Where a group has measured the real runs' block error and it is larger, the check uses that instead.
  - **The scatter between replicas** comes from a **noise registry** that learns from every imported group, or else from the protocol's reference case. The box-size scaling assumed is printed, and it is measured once groups exist at two sizes.
  - **The signal** for stress relaxation is the phantom-network modulus G = (ν − μ)kT, with the affine νkT beside it.
  - **The verdict:** below 2 SE an export asks you to confirm, and the confirmation is written into the run record and the README. On the stress-relaxation jobs of 24 November it says **not resolvable**: signal 0.67 MPa against an SE of 4.36 MPa.
- **Liquid validation:** the charge benchmark as a property protocol and module, for any liquid. The liquid job is minimise, NVT, NPT until the density settles, then production; the gas phase runs here. The seven benchmark liquids' stored results reproduce `docs/benchmark.md`. Methanol's density z-score is corrected there from −56 to −58: the table had rounded the source's 0.47 kg/m³ uncertainty to 0.5.
- **The Property panel** in Analyze, beside Results:
  - it shows the group's result, the version shown and why, and every version with the spread of its values; the import-time result is always listed;
  - the checks come first, then the analysis settings with **Re-analyse Group**, and the run's curves and fits in a **Property** tab;
  - **Export Property Result…** writes JSON, CSV and `citations.bib`;
  - **Analyze › Property Modules** applies a module to any open folder.
- **The Protocol page** gains **Run Noise Pilot Here**, **Export Noise Pilot**, a recorded noise-pilot skip, and a confirmation when the check says not resolvable.
- **Command line:** `molforge property list`, `molforge property analyse` and `molforge property check` (exit code 4 when not resolvable).
- **Your MolForge home is now out of bounds for tests, examples and documentation scripts:**
  - a guard refuses any access to `~/.molforge`, `~/.ssh` or the credential store, and the test session fails if anything reached them;
  - every documentation script calls `core.home.isolate()`, and `MOLFORGE_ISOLATED=1` isolates a command-line run;
  - two tests that reached the real home are fixed.
- **Fixed, found by that guard:** MolForge read every default SSH key in `~/.ssh` where it meant to use none:
  - the host-key check before each sign-in, which needs no key;
  - a jump host and a password sign-in, which offered those keys (asyncssh reads an empty key list as "the default keys").

  They now use no key. A key profile without a key file still uses the default keys in your own window, as OpenSSH does, but never under the guard. The mock-cluster tests had been reading your real key folder this way.
- **Fixed:** a second **Fetch Results** of a job bundle copied `citations.bib` again, because import rewrites it from the job's log. It is now left as import wrote it.
- The noise pilot runs with OpenMP threads, as the local property runs do: 100 ps of the 1,600-atom vitrimer took 6 min 21 s on 4 threads (15.6 min without).

### Property modules, step 1 (2026-11-29)
- **ADR-0028, property modules** (proposed): each property gets one owner for its jobs, the files they must write, its analysis and analysis settings, a feasibility check before export, its labels and its report; the charge benchmark becomes liquid validation. Step 1 is built: the Tg scan, stress relaxation, exchange rate and welding are modules in `core/properties/`, with their analyses unchanged (the Tg reference scans and the 2026-11-24 step-strain results come out as before).
- **Re-analysis:** a protocol group can be analysed again with other analysis settings (fit ranges, plateau window); each re-analysis is saved as a version beside the result made on import, which is never replaced. Any run folder with the files a module needs can be analysed by it.
- A run that lacks a file its property needs is refused, naming the file and the setting that writes it. Fixed: a weld job without the stack's end state passed its baseline check (no crossing bonds counted) on no data.
- Fixed: the bilinear Tg fit failed on noise-free data.

### Citations and worked examples (2026-11-29)
- **Citations** (`molforge cite`, **File › Export Citations…**, and `citations.bib` in every job folder and job bundle): a BibTeX file of the papers to cite for what the project used, each entry with a comment saying what it was used for. MolForge reads its own records (force field, charge method, packing, cure, import, saved analysis pipelines) and the lists the programs wrote themselves (LAMMPS in `log.lammps`, ORCA in its `.bibtex` files). Its entries were checked against their DOI records; citations recorded only as text are listed as comments, not made into entries. MolForge itself is not cited until it has a paper or a DOI.
- Local and cluster LAMMPS runs no longer pass `-nocite`, so LAMMPS writes the BibTeX of the code each run used into its log.
- Analysis modifiers declare the libraries they run (`cites`, for example freud for the RDF), so a saved pipeline's citations follow it.
- **Manual chapter 13, Examples:** one worked example per way of building a system and per protocol, each run on this PC for the chapter, with the commands checked by a test.
- Fixed: RESP of a polymer whose oligomer is symmetric end to end (for example methyl and methoxy caps on PEO) failed with "RESP charges sum to -0.025, expected 0". respgen's symmetry equivalences crossed the unit-charge groups and contradicted them; equivalences are now kept within each group, and every group's sum is checked after the fit.
- Fixed: `molforge run` read a stage that writes a trajectory as a raw block, because it parsed the script without the box's element order. It now reads the box first, as the window does.
- Fixed: `molforge run` and `molforge slice` exited with code 0 when LAMMPS stopped with an error. They now print the error and the job's log and exit with code 5, as they do when no replica of a group completes.

### Phase 5.6: beta preparation (2026-11-28)
- **Help › Report a Problem…** (`molforge report`): a zip to send when something goes wrong, with your note, MolForge's version, your system, the programs it found, the plugins and the end of its log. A preview shows every file first. Cluster settings, SSH files and allocations are never included, and your home folder and user name are replaced.
- **Something Went Wrong:** an unexpected error in the window now opens a dialog with the details and Report a Problem…, instead of vanishing (the installed window has no console).
- **Logs:** the Activity log and every unexpected error go to `~/.molforge/logs/molforge.log`; a crash in native code is recorded in `crash.log`.
- Fixed: the status bar named LAMMPS 29Aug2024 whatever LAMMPS was found.
- Fixed: a local LAMMPS run kept going, unread, when the live plot failed; every run left its output pipe open.
- Fixed: geometry optimisation could stall when Open Babel wrote many warnings.
- An empty Tg-scan density file now says the scan stopped before its first sample.
- Fixed (macOS): Render Image and Render Video crashed MolForge. VTK's window may be made only on the main thread there, and the render ran in a worker. On macOS it now runs on the UI thread, which stays responsive and can be cancelled.
- Problem reports no longer call a package "not installed" when the installed MolForge lacks its metadata (VTK).
- Fixed: a command refused by MolForge (for example `qm export --cluster` without `--account`) printed a Python traceback; it now prints the reason with exit code 2.
- Tests for Chapter 1 through the window, the window's start-up, Add Cluster and every command-line command (from the first coverage measurement, 83.5 %).
- The bottom panel can no longer be dragged to nothing (a terminal squeezed to 0 px is a suspected cause of a crash on macOS); View › Hide Bottom Panel (Ctrl+J) hides it.
- Fixed: two analysis sources held in memory (a plugin's or the console's) could share a cache key, so one showed the other's results. Each now has its own key, and such sources are not kept in the disk cache.
- `docs/beta.md`: the guide for beta testers.

### Manual: reference chapters (2026-11-28)
- **Chapter 2, The window:** the parts of the window, the six pages, every menu command with its shortcut, the command palette, background tasks, undo, the 3D views.
- **Chapter 11, Command-line reference:** every command with its options, defaults, examples and variations; exit codes; environment variables. Generated from the commands themselves (`scripts/cli_reference.py`, examples in `docs/manual-src/cli-notes.md`); a test fails when it is out of date.
- **Chapter 12, The Python console and plugins:** `mf` function by function, recipes, enabling plugins, writing a modifier, stage, reader or scheduler, `molforge.api`.

### Phase 5.5: the Windows installer (version 0.5.0, 2026-11-28)
- **`MolForge-0.5.0-setup.exe`:** a per-user install with no administrator rights. It installs `MolForge.exe` (the window, with the new loading screen and icon) and `molforge-cli.exe` (the command line), and adds MolForge to the user's PATH (a task, ticked by default; uninstalling removes it). It is unsigned during 0.x: Windows SmartScreen asks once (Chapter 1 says how to continue).
- **Window › Tools Setup…** (`molforge-cli tools status`/`install`/`install-pack`): the programs MolForge runs, each with its licence and how MolForge gets it: Packmol bundled; Open Babel, xtb, MACE and foyer as locked environments; Ketcher as a pinned download; the AmberTools programs as a tool pack MolForge builds from source; LAMMPS and ORCA from their own installers. Every download is checked against a pinned sha256, and no GPL program is in the installer. Opens by itself when an essential program is missing.
- Open Babel now runs from its own conda-forge environment (3.1.1), not a wheel in MolForge's Python.
- Fixed: the job script read the LAMMPS build with `timeout`, which macOS lacks; Import Results then could not tell which packages the build has.
- Fixed: downloads failed on a fresh Windows ("unable to get local issuer certificate"); they now also trust certifi's roots.
- Fixed: a missing program stopped `molforge-cli` with a Python traceback; it now prints what is missing and how to install it (exit code 3).

### Phase 5.4: MACE fine-tuning (2026-11-28)
- **Sample and Label Box Regions…** (`molforge finetune labels`): neutral regions cut around random atoms of the box, labelled with energies and forces here or in one bundle.
- **Fine-Tune MACE Model…** (`molforge finetune build`/`export`): training sets from the project's QM results. Mixed levels and charged frames are refused, duplicates dropped, and each source kept to one split. Writes a bundle with one GPU job per seed running `mace_run_train` from a Potential Manager foundation, with its allocation and SU bound.
- **Import Fine-Tuned Model…** (`molforge finetune import`): each seed's model enters the Potential Manager with the foundation's licence, its logged test errors next to the same errors recomputed here.
- Fixed: ωB97X-D3 jobs could not be written (non-ASCII comment). ORCA xTB-route outputs are read from `.engrad`. Pythons started from MolForge no longer inherit its interpreter home.

### Phase 5.3: QM hand-off (2026-11-28)
- **Export to QM** (Build › Export to QM…, Export Box Region to QM…, Analyze › Export Region to QM…, `molforge qm export`): ORCA single points, gradients, optimisations, frequencies, relaxed scans and NEB-TS at the project's levels or any keyword line. Runs on this PC or as a job bundle that names its allocation and its SU upper bound.
- **Import QM Result** (File › Import QM Result…, `molforge qm import`/`read`): ORCA outputs (with `.engrad` and `.hess`), Gaussian logs and formatted checkpoints. Reads geometries, energies, gradients, the Hessian, frequencies, charges and the dipole. Training sets as extended XYZ (`molforge qm extxyz`).
- **Regions cut from MD structures** with hydrogen link atoms at sp3 C–C bonds only, unwrapped across the cell. The total charge is the one that closes every valence (`molforge qm region`, centred on atoms or on a cure's reacted bonds).

### Phase 5.2: Python console (2026-11-27)
- **Window › Python Console:** IPython in MolForge's process (qtconsole, in-process ipykernel), sharing the window's project, molecule, box, protocol, Analyze pipeline and undo stack through `mf` and the names `project`, `molecule`, `box`, `protocol`, `pipeline`, `api`.
- `with mf.edit("label"):` is one undo step (Edit › Undo reverts it). `mf.run`, `mf.pack` and `mf.compute` run in the background with Cancel, and `mf.wait` keeps the window responsive.
- **Save Session as Script…** writes the inputs to `<project>/scripts/`.
- A simpler console on Python's `code` module is used where qtconsole is not available.

### Phase 5.1: plugin API v1, provisional (2026-11-27)
- **`molforge.api`**, the plugin API `v1 (provisional)`: it may change until MolForge 1.0.0, and each change is listed here. Base classes for protocol stages, analysis modifiers, structure readers and writers, trajectory readers and job schedulers, beside force fields (ADR-0027).
- **Plugins start disabled.** Entry points and drop-in files are listed without running them; each runs only after you enable it in **Window › Plugins…**, the **New Plugins Found** window, or `molforge plugins enable`, having seen its name and path. A changed file or a new version asks again. **Drop-in force-field files that used to load at start now ask once.**
- A plugin that fails to load is reported and left out; MolForge and the other plugins carry on.
- **SLURM and PBS are scheduler classes like a plugin's:** job scripts, bundle submission, account directives and QM job headers come from the class.
- `examples/molforge-example-plugin`: a centre-of-mass modifier, an NVE stage, Turbomole `coord` reading and writing, GROMACS `.gro` trajectories, and an LSF scheduler.
- Fixed: the thermodynamic path strip failed on a stage without a set temperature.
- **One type label, one set of parameters:** packing, interfaces, reaction models, welded stacks and multi-molecule imports refuse two species that give the same type label different parameters (before, the first species' parameters were kept silently).

### Phase 3a.1: Builder input (2026-11-18)
- **Structure files** (Build › Import…, File › Import Structure…, `molforge import`, `molforge slice --structure`): PDB, XYZ, CML, MOL/SDF, MOL2, CIF, Chemical JSON (MolForge and Avogadro 2), ORCA and Gaussian outputs (last geometry, charge and multiplicity), LAMMPS data. Bond perception from geometry with a total-charge prompt; Add hydrogens (Open Babel, separate process); one molecule or all of a multi-molecule file; stereochemistry from the 3D coordinates; an import report. Writers for PDB, XYZ, MOL, SDF, MOL2, CML, CIF, CJSON.
- **3D draw tool** (Build › New Drawing, the draw bar): Avogadro-style clicks and drags, element and bond order, automatic hydrogens, a fragment library (rings, groups, the user's monomers), Clean Up (MMFF94, UFF fallback); one undo step per stroke, stable atom ids.
- **2D sketcher:** Ketcher 3.18.0 (Apache-2.0) in Qt WebEngine, installed by `bootstrap_tools.py ketcher`; the drawing becomes a 3D molecule with its stereochemistry.
- **A box of several species** (Build › Add to Box, `molforge slice --species SMILES-or-file:COUNT`).
- **Reactions defined by picking atoms** in a 3D view (Crosslinked network › Defined by picking the reacting atoms); recipes store full reaction definitions.
- Ethanol drawn, from .xyz, .pdb, .mol and from SMILES: same SMILES, GAFF2 types and RESP charges (within 0.00003 e). Report `docs/phase3a1.md`, ADR-0020.

### Phase 3a, after the user's answers (2026-11-18)
- ADR-0019 accepted: `fix bond/react` (`Nevery 10`) by default. Rerun of one replica per engine with the release, minimise and relax fix: both within the spread of the networks built so far.
- **Each property replica of a network builds its own network** (packing and cure) by default, locally, on a cluster and in bundles; `--same-network` / the Jobs-page checkbox to opt out.
- **Charge offsets at reacted sites** are recorded per reaction and checked to stay in the charge region; every cure reports its largest per-atom offset and warns above 0.02 e. bond/react charges are verified by re-applying the reactions (`reaction.replay`): equal to 1e-16 e.
- 2 vs 3 bonds of product charges on one network: no density difference (z = 0.65). Finding: the region's edge cuts through C–H groups; proposal in `docs/phase3a.md` §8.
- Fixed: a bond/react cure's conversion was read from the last thermo line before `fix halt` (up to one print interval old); it is now counted in the network.
- Chain charges: test that interior units carry the oligomer's middle unit and the end blocks its end blocks.

### Phase 3a: polymer chains, crosslinked networks, crosslinking engine (2026-11-16)
- **Polymer chain builder** (`molforge polymer`, Build › Polymer chain): repeat unit with head `[*:1]` and tail `[*:2]`, end caps, length, tacticity (set on the backbone stereocentre and measured back from the coordinates). Types from a 3-unit oligomer, checked against a 5-unit one; GAFF2 parameters for the chain's own topology.
- **Chain charges** (design choice, to confirm): RESP on the 3-mer with charge-group constraints (each unit neutral, `respgen` GROUP/ATOM input), copied unit by unit; option `shift` for non-RESP methods.
- **Crosslinking** (`molforge crosslink`, Build › Crosslinked network › New Network…): epoxy + amine recipes; reaction templates from typed, RESP-charged model compounds whose adducts are generated from the reaction SMARTS; one closed type set for the whole cure (`NotClosed` instead of silently added types).
- **Two engines on one definition:** the scripted loop (MolForge between LAMMPS runs) and `fix bond/react` (one LAMMPS run; molecule templates, map files, edge atoms, `custom_charges` + `rescale_charges`, distance constraint on the moving hydrogen). On one site both write identical types, charges and bonds; LAMMPS's angles and dihedrals equal a rebuild from the bonds. Comparison and decision: `docs/phase3a.md`, ADR-0019.
- **Reacted-site charges** (design choice, to confirm): adduct-model RESP charges within 2 bonds of the reacting atoms plus one uniform offset; net charge conserved exactly.
- **Cure as a job bundle** (`molforge crosslink --cluster`, `molforge import-cure`): bond/react only; no connection.
- `parametrize_typed` (types known, no antechamber), RESP `groups=` constraints.

### Phase 2.2: cluster work without a connection; QM cost pipeline (2026-11-16)
- **Job bundles** (`molforge bundle`, Jobs › Export Job Bundle): the hash-locked inputs, the job script, `submit.sh` and a `README.txt` with the exact upload, submit, watch and copy-back commands, in `bundles/<job id>/` and as a zip. MolForge makes no connection. The run folder is `<job folder>/<job id>`.
- **Import Results** (`molforge import-results`, Jobs › Import Results): loads a copied-back folder. Status comes from the job's own files; the density statistics are computed as for Fetch; the node's diagnostics are compared with what the profile assumed (LAMMPS version, GPU package, GPU seen, GPU acceleration in the log).
- **Job scripts can capture diagnostics** (`molforge_env.txt`, `molforge_lmp_help.txt`); bundles always do.
- **Clone as New Job** (`molforge clone`, Remote Files › Clone as New Job): a job's inputs become a new editable protocol; nothing existing is overwritten.
- **Offline mode:** `MOLFORGE_OFFLINE=1` refuses every connection except to this computer. The test suite sets it. Bundle jobs are never contacted automatically (reopen check, poll, Remote Files).
- **Job folder:** new profiles prefer a work or project area over scratch (often purged), and say so when only scratch exists.
- **RESP cost pipeline:** HF/6-31G\* single points on all xtb conformers in the window, full optimisation of the best 2 to 4, fit of the lowest. With one or two candidates the single points are skipped, so ethanol's charges are unchanged.
- **Cost estimate before any HF calculation** (`core/ff/qmcost.py`): GUI dialog above 5 minutes or 40 atoms; CLI `--max-qm-minutes`. The estimate is fitted to measured timings and to this computer's own history.
- **QM job bundle** for large molecules (`molforge qm-bundle`, `molforge import-qm`; Force Field › Export QM Job Bundle…, Finish from QM Results…): single points and optimisations run on the cluster, the ESP and the fit run locally. The cluster's ORCA set-up line is given by the user (`qm_setup` in the profile).
- **Multi-conformation RESP with anti, g+ and g−, Boltzmann-weighted:** confirmed to be what 2.1b measured (−1.95 %, 13 standard errors below experiment). It stays a non-default option.
- Report: `docs/phase2_2.md`. Current state for new sessions: `docs/STATE.md`.

### Phase 2.1b: RESP on the lowest-energy conformer; property replicas (2026-11-16)
- **RESP default = the lowest-energy conformer.**
  - **Pipeline:** a deterministic xtb conformer search (ETKDG → MMFF94 → GFN2-xTB, canonical atom order, symmetry-aware dedupe, mirror images kept), then HF/6-31G\* optimisation of the xtb conformers within 3 kcal/mol, then a fit of the lowest HF minimum.
  - **Ethanol:** anti; 0.7789 ± 0.0012 g/cm³ (−0.76 %, 3 replicas).
  - **Determinism:** bit-identical for the same input; ≤ 4×10⁻⁵ e across atom orders and geometries.
- **Multi-conformation RESP diagnosed and corrected (option):**
  - mirror-image conformers are now included;
  - Boltzmann weights with wtmol = √(n·p) (`resp` weights by wtmol²);
  - per-conformation RRMS computed by MolForge (`resp`'s own is wrong for wtmol ≠ 1);
  - the conformer table and per-state dipoles are recorded.
  - Ethanol: −1.95 % (was −2.69 %). `scripts/resp_conformer_diagnosis.py`.
- **Replicas:** property protocols (density, Tg, modulus) default to **3 replicas** with different velocity seeds, reported as mean ± SE.
  - **Data:** job DB schema v3 (`group_id`, `replica`, `seed`, `job_groups`); `core/analysis/stats.py` (equilibration drop, block SE, replica combination).
  - **GUI:** Jobs › Replicas; Analyze shows block SE and group mean ± SE.
  - **CLI:** `--replicas` on `run` and `submit`; cluster replica groups.
- `tools.run` decodes tool output as UTF-8 (xtb's output broke the locale decoder).
- **Review fixes:** the conformer search keeps the built molecule's stereochemistry (R/S, E/Z, ring cis/trans) and drops minima whose stereo changed. `hf_window` is exposed (`hf_window=0` = HF-optimise only xtb's best; `--resp-hf-window` in `slice`). Terminal callbacks can no longer raise on the SSH loop thread. "Superseded" pointers were added to the Phase 2 RESP docs.

### Phase 2.1a: embedded terminal and per-job remote files (2026-11-16)
- **Terminal** (bottom panel; Run › New Terminal…, Ctrl+Shift+T; Open Terminal Here):
  - xterm.js 5.5.0 + addon-fit 0.10.0, vendored and pinned, in Qt WebEngine;
  - SSH PTY shells on the **existing** signed-in connection, so there is no second MFA prompt;
  - raw-byte output, resize forwarding, copy and paste, theme-aware, up to 4 tabs per cluster.
- **Remote Files** in the Jobs view, for a cluster job's run folder: browse sub-folders; Download into `results/<id>/` with progress and Cancel; Open Log (tail viewer); Open in Editor (read-only local copy, nothing uploaded); Open Terminal Here.
- **Core:** `RemoteSession.open_shell`, `listdir` (one readdir with attributes) and `download` (chunked, cancellable, no partial files).
- **Fix:** a background task that finished after its window closed raised in the Qt event loop. Its result is now dropped.
- **Tests:** a mock-cluster interactive shell, plus core and GUI terminal and file tests (the login count stays at 1).

### Phase 2: HPC job manager and RESP charges (2026-11-15)
- **`core/remote`** (Qt-free):
  - **Connections:** one asyncio loop thread; **one multiplexed SSH connection per cluster per session**, through jump-host chains, with serialised commands, a single SFTP client and keep-alives.
  - **Host keys:** trust on first use with fingerprint confirmation, in MolForge's own `known_hosts`. A changed key is refused.
  - **Authentication:** keyboard-interactive / **MFA** relayed verbatim (at most 3 attempts), public key, agent and password. Secrets live only in the OS keyring.
  - **Keys:** ed25519 generation, an **SFTP-based `ssh-copy-id`** (idempotent, 0700/0600) and publickey-only verification.
  - **Auto-detection:** SLURM/PBS, partitions, GPUs, Lmod/Tcl modules, the cluster LAMMPS's `lmp -h`, and paths. Saved as editable TOML profiles.
  - **Jobs:** Jinja2 SLURM/PBS templates (overridable per project), LF-only and hashed with the inputs; accelerator flags from the **cluster's** LAMMPS; a pre-submit **style compatibility check**.
  - **Status and results:** queue → accounting → exit-marker fallback; SFTP log tails into the live plots; automatic fetch into `results/<id>/`.
  - **Reopen** asks the scheduler (cluster jobs are never marked interrupted).
- **GUI:**
  - the **Add Cluster** sheet (connection → authentication → sign in and detect → review); Clusters manager; native host-key, password and MFA dialogs marshalled from network threads;
  - Jobs view: *Run On* this PC or a cluster, with resources, Refresh, Fetch, Cancel, live cluster monitoring and a 30 s poll that never prompts;
  - Run menu: Submit to Cluster (Ctrl+Shift+Enter), Refresh Cluster Jobs (Ctrl+R), Fetch Results, Add Cluster…, Clusters…;
  - **hideable inspector** (Ctrl+Alt+I); **Activity shows per-task progress and Cancel**.
- **CLI:** `molforge cluster add|detect|record|list`, `submit`, `jobs --refresh`, `fetch`. `cluster record` saves raw probe outputs so a first real connection can become test fixtures.
- **RESP charges (new default)**, `core/ff/resp.py`:
  - **Protocol:** AmberTools' RESP protocol (`gcrt.c`): HF/6-31G\* optimisation in ORCA; Merz–Kollman points (4 shells, 6 pt/Å²) evaluated with `orca_vpot`; ESP in `espgen.c`'s exact layout; two-stage fit with AmberTools `respgen` + `resp`. One HF-optimised conformation by default (AmberTools' protocol); multi-conformation fitting is an option.
  - **Build:** `resp` compiled locally (gfortran `-O0`, maxq = 2000, bootstrap self-test); `respgen` and `espgen` built with antechamber.
  - **Validated:**
    - the ESP grid reproduces the QM dipole within 0.5 %;
    - the far-field potential equals μ/r²;
    - Fortran `resp` = an independent NumPy re-implementation within 4.8×10⁻⁷ e on 2 molecules;
    - invariants hold.
  - **Ethanol density** (Auto setup, 3 replicas): single-conformation RESP 0.7914 ± 0.0018 (+0.8 %), the same as CHELPG's 0.7892 ± 0.0018. Multi-conformation 0.7638 ± 0.0014 (−2.7 %), so it is an option, not the default.
- **Fixes:**
  - minimisation thermo blocks were tagged as MD with LAMMPS 29Aug2024 (no "Setting up … minimization" line); the parser now uses the echoed commands;
  - Phase 1.5 job recovery now only touches local jobs.
- **Phase 1.5 doc corrected:** same-seed reruns differ because GPU/OpenMP runs are not bitwise reproducible. Identical inputs diverge from minimisation step 300 and scatter by about 0.006 g/cm³, so replicas are the honest error bar.
- **Docs:** `docs/phase2.md`, ADR-0006 Amendment 3, implementation notes in ADR-0009 and ADR-0018, `tools/README.md` (RESP tools).
- **Not built:** the embedded terminal and the dual-pane SFTP browser (see `docs/phase2.md`).
- **Review fixes before the milestone:**
  - GUI sign-in dialogs are now created on the UI thread (a prompter built in a worker would have deadlocked on any password or MFA prompt from Jobs);
  - the 30 s network timeout bounds only TCP + key exchange (sign-in gets 15 min, so slow Duo approvals are not cut off);
  - (re)connecting is serialised (two first calls sign in once);
  - `set -u` moved after the `module` lines in job templates.
- **Tests:** 107 passing; the remote path is mock-verified (`tests/mock_cluster.py`, a real asyncssh server with fake SLURM/PBS).

### Phase 1.5: project restore, penalty tiers, dispersion correction (2026-11-15)
- **Reopening a project restores everything** (the molecule, typing result, packed box, protocol and run history). The GUI lands on the step where you left off.
  - New files: `structures/<name>.cjson`, `system/system.cjson` (Chemical JSON that opens in Avogadro 2, plus a documented `molforge` block), `.molforge/session.json` and `.molforge/generated.json`. Autosave runs after every structural change.
  - Tested: the regenerated `data.*`, `.params` and `in.*` files are **byte-identical**, and no git commit is made.
  - `Project.open()` never initialises a folder; the GUI asks before turning a plain folder into a project.
  - Jobs of a session that has died become `interrupted` (the owner PID and host are recorded).
  - `job_dir` is stored relative to the project.
  - Edits made outside MolForge to derived files are detected. Regenerating them needs an explicit **Discard** confirmation.
- **parmchk2 penalty tiers** (ADR-0006, Amendment 2):
  - **penalty-0 EQUIVALENT terms are accepted by default** (labelled, listed as *Info*); `--strict-equivalents` or unticking the box rejects them;
  - analogs with penalty 1–50 are opt-in *Warnings*;
  - analogs with **penalty > 50** add "recommend a QM torsion refit" to the warning (the panel and the `.params` header say so).
- **Long-range dispersion** (`core/ff/nonbonded.py`):
  - **Homogeneous bulk now defaults to `lj/cut/coul/long 10.0` + `pair_modify mix arithmetic tail yes`**, AMBER's `vdwmeth = 1` treatment. The Phase 1 style `lj/charmm/coul/long 9 10` **cannot** be tail-corrected in LAMMPS (documented, and verified: `etail = 0`); it stays selectable as *Switched*.
  - Slabs, vacuum gaps and non-periodic cells turn the tail off automatically, with a warning.
  - `pppm/disp` is offered (Protocol › *Long-range dispersion*, `--dispersion`).
  - Mixing is `arithmetic` (Lorentz–Berthelot) in every mode.
  - **Each run records** the pair style, cutoff, mixing rule, tail state and kspace, parsed from the staged input (hand edits included), in the job DB.
- **Ethanol density, Switched vs Auto pair-style setup** (3 replicas each, first 50 ps of NPT dropped, block-averaged SE):
  - Switched: 0.7805 ± 0.0012 g/cm³ (−0.56 %);
  - Auto: 0.7892 ± 0.0018 g/cm³ (+0.55 % vs 0.7849);
  - Δ = +0.0087 ± 0.0022, z = 3.96, beyond 2σ;
  - the Phase 1 figure (0.770) does not reproduce and is superseded (`docs/phase1_5.md`).
- **Validation:** `pair_modify shift yes` together with `tail yes` is an error, as are a tail on `lj/charmm` and a non-arithmetic mixing rule. `pair_modify` options are parsed with LAMMPS's accumulation semantics.
- **Fixes:**
  - a new project no longer inherits the previous project's protocol and files;
  - parmchk2 provenance named the frcmod line as a `gaff2.dat` line and the target types as the source; labels now read `ANALOG (penalty p) from <source types> via parmchk2, for <term> | all.frcmod (…):<line>`.
- **Docs:**
  - ADR-0005 implementation note;
  - ADR-0006 Amendment 2;
  - architecture §7: roadmap (torsion refit via an ORCA dihedral scan → fit; Phase 3 penalty audit of the cured types; RESP in Phase 2);
  - architecture §8: reference apps are studied from source (Avogadro 2, OVITO Basic) and docs (MobaXterm), with no decompiling.
- The apple-design skill moved to the user skills folder; the stray `~` folder was removed from the project.
- **Tests:** 68 passing (up from 50).

### Phase 1: MVP vertical slice (2026-11-15)
- **Core library** (`molforge.core`, no Qt):
  - **Model:** a structure-of-arrays `System` with **stable atom and bond uids** (REA evidence), stored typed angles, dihedrals and impropers, `Cell` with minimum image, and an undo/redo `CommandStack` with drag merging.
  - **IO:**
    - LAMMPS data writer and reader (full/molecular/charge/atomic, type labels, triclinic), round-trip tested and accepted by LAMMPS;
    - a streaming log parser that tags minimisation blocks;
    - a dump reader with a frame index.
  - **Build:** RDKit SMILES → 3D; UFF/MMFF94/GAFF optimisation in an **isolated Open Babel worker** (ADR-0016); Packmol packing with **PBC** and a minimum-image check.
  - **Force field:**
    - **local GAFF2** via the native antechamber + parmchk2;
    - our own `gaff2.dat`/frcmod parsers, so **every parameter carries a file:line provenance**;
    - analogs are opt-in and labelled (error → warning, `ANALOG from …` in the files);
    - LAMMPS conventions checked against moltemplate;
    - **ORCA CHELPG** charges (symmetrised, exactly integral), with a Gasteiger preview.
  - **Protocol:** minimise/NVT/NPT stages with a generator and a matcher (regenerate-and-compare); **two-way script ↔ protocol**; raw blocks preserved byte-for-byte; ASCII-only inputs.
  - **Engine:** capabilities via `lammps_has_style` in a child process; `-skiprun` validation; streaming local runs (`-sf hybrid gpu omp` on the RTX GPU).
  - **Project:** folder layout, built-in git (byte-exact, `core.autocrlf=false`), SQLite job DB, **input hash = git tree hash** (verified against `git write-tree`).
  - **Analysis:** thermo series, block averages, CSV, figures.
- **CLI:** `molforge doctor | new | slice | run | analyze | jobs`.
- **GUI** (PySide6, design system v0.2):
  - token theme following the OS appearance and text size;
  - module rail; one prominent toolbar action; Activity; the **thermodynamic path** strip; full menu bar (every toolbar command included, unavailable items disabled rather than hidden); command palette (Ctrl+K);
  - views: Build (live optimisation animation + energy plot), Force Field (types, provenance, validation, analog opt-in), Protocol (cards ↔ live script ↔ schema inspector, autosave, dry run), Jobs (GPU/CPU run, live T/ρ, job history), Analyze (trajectory playback, density, export), Code (edit any project file).
- **Review fixes before the milestone:**
  - **parmchk2 terms split into EQUIVALENT (penalty 0) and ANALOG (penalty > 0) tiers**, each opt-in, with the penalty stored in provenance and the files;
  - **undo/redo invalidates stale typing and box**;
  - **planar-benzene improper test** (sign convention verified physically);
  - cancel-job test;
  - the CLI `analyze` crash when called from `slice` fixed;
  - minimisation thermo blocks excluded from time plots;
  - path-strip label band and fixed physical colour scale;
  - no SI-prefix axes;
  - `ruff` clean and the import contract kept.
- **Tests:** 50 passing (CLI, core, real-tool integration, GUI offscreen). **Acceptance:** GAFF2 ethanol density 0.770 g/cm³ vs 0.785 experimental (−1.9 %).
- `scripts/gui_demo.py` (screenshots in `docs/screenshots/`), `scripts/acceptance_density.py`, `.github/workflows/ci.yml` (written, not run: no remote), `requirements-lock.txt`.

### Phase 0 amendments (2026-11-15, after user decisions)
- **ADRs 0001–0016 are Accepted.** Seven have *Amendment* sections recording the user's decisions. New: **ADR-0017** Potential Manager (build in Phase 5) and **ADR-0018** generic Add Cluster onboarding (build in Phase 2).
- **Design system v0.2**, produced with the **apple-design** skill. The cited review is in `docs/design-review-v0.1.md`. Changes:
  - type scales with the OS font;
  - the app follows the system appearance;
  - a full menu bar, and Settings in the app menu;
  - one prominent action per toolbar;
  - critical status moved to Activity or inline;
  - a new signature element, the *thermodynamic path* strip;
  - shortcut collisions fixed;
  - capitalisation rules made explicit.
- **REA evidence** (the reverse-engineer-anything skill, `rea-agents@6.9.0`, engine-free export and import inspections) added to every teardown, with the raw Evidence in `docs/teardowns/rea-evidence/`. Findings:
  - Avogadro's SoA `Molecule`, with angles and dihedrals only as iterators;
  - Avogadro's undo merge tracker and **stable atom and bond unique IDs** (adopted);
  - OVITO's libssh with keyboard-interactive auth for remote files;
  - the LAMMPS C API's exception and `has_style` support (verified at run time).
- **Tools bootstrap** (`scripts/bootstrap_tools.py`, all downloads checksum-verified), documented in `tools/README.md`:
  - pixi 0.84.2 + xtb 6.7.1;
  - WinLibs GCC 16.2;
  - **Packmol 21.2.3 compiled locally** (the pip binary crashes);
  - **native AmberTools 26 antechamber/atomtype/bondtype/parmchk2** with GAFF2 v2.2.30 (self-test: primary amine → `n8`).
- Analysis back ends: the `ovito` 3.17.2 pip module (MIT, verified from the vendor manual) and freud 3.6.1.
- `LICENSE` (BSD-3-Clause) and `pyproject.toml` added.

### Phase 0: research and architecture (2026-11-15)
- **Added** `docs/environment.md`: tested probes of this PC.
  - Python 3.12 venv via uv.
  - All core wheels.
  - Open Babel GAFF typing, after fixing its data directory.
  - The LAMMPS 29Aug2024 Python module running in-process.
  - The OpenCL GPU package benchmarked on the RTX 4050.
  - VTK rendering 1M atoms.
  - The Packmol wheel crash.
  - conda-forge availability of xtb and AmberTools.
- **Added** teardowns in `docs/teardowns/` for Avogadro2, OVITO, MobaXterm and LAMMPS. Each covers core features, data model, interaction patterns, file formats, copy vs improve, licences and sources.
- **Added** `docs/design-system.md`: principles, layout, light and dark tokens, typography, components, icons (Lucide), domain colours, keyboard map and accessibility.
- **Added** `docs/adr/0000–0016` (status **Proposed**) and `docs/architecture.md` with the Phase 1 plan and the open decisions.
- No application code yet. Phase 1 starts after you approve.
