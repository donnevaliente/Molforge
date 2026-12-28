# 7. Protocols

A protocol is the LAMMPS input that runs on your system. MolForge shows it two ways: as a list of **stages** with
their settings, and as the script itself. Both are the same file, `protocol/in.<name>`. Changing one changes the
other, and nothing you write in the script is lost. This chapter covers both views, the stages and their settings,
long-range dispersion, validation, and the property protocols that measure Tg, stress relaxation, exchange rates
and welding.

[7.1 The Protocol page](#71-the-protocol-page) · [7.2 What the script contains](#72-what-the-script-contains) ·
[7.3 Stages](#73-stages) · [7.4 Editing](#74-editing) · [7.5 Long-range dispersion](#75-long-range-dispersion) ·
[7.6 Trajectory output and NetCDF](#76-trajectory-output-and-netcdf) · [7.7 Validation](#77-validation) ·
[7.8 Property protocols](#78-property-protocols) · [7.9 Files](#79-files) ·
[7.10 In the window and on the command line](#710-in-the-window-and-on-the-command-line)

## 7.1 The Protocol page

![The Protocol page with the NPT stage selected and the protocol validated](img/pr-01-stages.png)

| | Control | What it does |
|---|---|---|
| 1 | **Stages** | the stages in order: name, kind, temperatures and simulated time. A block of the script that MolForge does not recognise is listed as **Raw LAMMPS**. Click a stage to edit it in the inspector; drag it to move it |
| 2 | **+ Minimize**, **+ NVT**, **+ NPT**, **+ NVE** | add a stage at the end. **+ NVE** holds energy constant, for checking that a potential conserves it (§7.3). **+ Plugin Stage** appears under them when an enabled plugin offers stages (Chapter 12) |
| 3 | **Remove Stage** | delete the selected stage |
| 4 | **Long-range dispersion** | how Lennard-Jones interactions beyond the cutoff are treated (§7.5) |
| 5 | **Create Density Protocol** | write the default protocol for the packed box (below) |
| 6 | **Delete Protocol…** | remove the system's protocol file (below) |
| 7 | **Property protocol** | measure a property with ready-made jobs (§7.8); *None* is the system's own protocol |
| 8 | the file chip | the file shown: `protocol/in.<name>` |
| 9 | **LAMMPS input** | the script, with LAMMPS syntax highlighted. Type in it as in any editor (§7.4) |
| 10 | the sync line | which way the last change went: *GUI → script: updated*, or *Script → GUI: 3 stages recognised, 1 raw block(s) kept verbatim* |
| 11 | the inspector | the selected stage's settings, each one a LAMMPS variable of the script (§7.2) |
| 12 | **Validation** | the result of the last dry run (§7.7) |
| 13 | **Validate Protocol** | run the dry run now |
| 14 | the thermodynamic path | each stage's temperature and pressure along the run. Click a stage there to select it in the list |

If you have used a LAMMPS input generator, the difference here is that nothing is generated once and left behind: the
stages and the script are the same file, read both ways, and a hand edit is never overwritten.

**Create Density Protocol** writes the default protocol for the packed box (minimise, 20 ps NVT, 100 ps NPT; see
§1.6). It also writes the box's data file and parameter file. If you edited either of those outside MolForge, it
asks before overwriting them; your edits stay in the project's git history either way.

**Create Density Protocol needs a packed box.** Assigning a force field clears the box, because the old box carries
the old types, so after a force-field change pack the box again in Build. Until then the protocol on the page is the
one written for the old box, and the line under the script says so.

**Delete Protocol…** removes the system's protocol file after a confirmation. The data file and parameters stay, and
the protocol stays in the project's git history. Use it when the protocol belongs to an earlier box, or when a new
molecule name would leave two protocols in `protocol/`.

## 7.2 What the script contains

Every protocol has the same parts, marked by comment lines that MolForge reads back:

```
#== settings ====================
units           real
atom_style      full
...                              the force field's styles
pair_style      lj/cut/coul/long 10.0
pair_modify     mix arithmetic tail yes
kspace_style    pppm 1.0e-4
read_data       data.ethanol
include         ethanol.params
neighbor        2.0 bin
neigh_modify    delay 0 every 1 check yes
thermo_style    custom step time temp press pe ke etotal density vol lx
thermo_modify   flush yes
variable T_init equal 298.15       # K
velocity        all create ${T_init} 4928459 mom yes rot yes dist gaussian
#== end settings ====================

#== stage 1: minimize "Energy minimisation" ====================
...
#== end stage 1 ====================
```

- **The settings block** holds the styles of the force field, the data and parameter files, neighbour lists, the
  thermo keywords, and the starting velocities with their seed. Replicas change only this seed (Chapter 8).
- **Each stage** starts with its settings as LAMMPS variables named `<stage id>_<setting>`, then the commands that
  use them. Every field in the inspector is one of these variables:

  ```
  #== stage 3: npt "NPT density equilibration" ====================
  variable s3_timestep     equal 1.0         # fs
  variable s3_steps        equal 100000      # steps
  variable s3_T_start      equal 298.15      # K
  ...
  timestep        ${s3_timestep}
  thermo          ${s3_thermo_every}
  dump            s3_dump all custom ${s3_dump_every} dump.s3.lammpstrj id mol type element q x y z ix iy iz
  dump_modify     s3_dump sort id element C C O H H H H H H
  fix             s3_int all npt temp ${s3_T_start} ${s3_T_stop} ${s3_Tdamp} iso ${s3_P_start} ${s3_P_stop} ${s3_Pdamp}
  run             ${s3_steps}
  unfix           s3_int
  undump          s3_dump
  #== end stage 3 ====================
  ```

  Each stage cleans up after itself (`unfix`, `undump`), so stages can be reordered.
- **Raw blocks**: anything else, kept byte for byte. The default protocol ends with one that writes `final.data`.

The script runs as it is: `lmp -in in.ethanol` in a folder with the data and parameter files does what MolForge does.

## 7.3 Stages

Settings are in MolForge's units: fs, K, atm and kcal/mol/Å. A box in LAMMPS `units metal` (an ML or many-body
potential, Chapter 4) keeps them: the LAMMPS lines convert, for example `$(v_s3_timestep*0.001)` for a timestep in
ps.

**Energy minimisation** (`minimize`, conjugate gradient):

| Setting | Default | |
|---|---|---|
| etol | 1e-6 | energy tolerance (relative) |
| ftol | 1e-8 kcal/mol/Å | force tolerance |
| maxiter | 5000 | iterations |
| maxeval | 50000 | force evaluations |

The stage ends with `reset_timestep 0`, so MD starts at step 0.

**NVT** (`nvt`, Nosé–Hoover) and **NPT** (`npt`, Nosé–Hoover):

| Setting | Default | |
|---|---|---|
| timestep | 1.0 fs | |
| steps | 50000 | run length |
| T_start, T_stop | 300 K | the thermostat ramps from one to the other over the run |
| Tdamp | 100 fs | thermostat damping time |
| thermo_every | 500 steps | thermodynamic output |
| dump_every | 1000 steps | trajectory frames (0: no trajectory) |
| dump_netcdf | off | the trajectory as NetCDF (§7.6) |
| P_start, P_stop | 1 atm | NPT only |
| Pdamp | 1000 fs | NPT only: barostat damping time |

**NVE** (`nve`, constant energy): timestep, steps, thermo_every, dump_every and dump_netcdf as above, with no
thermostat. Put it after an NVT stage: it continues with the NVT's velocities. Its purpose is an energy-conservation
check, read with `molforge nve-drift JOB` (§9.12): the drift of the total energy per atom (slope of TotEng against
time, meV/atom/ps) and its fluctuation about that line, beside the kinetic energy's for scale. The command reads the
log of the NVE stage of a chained ML run (Chapter 4.13), else `log.lammps`; `--skip` leaves out the first ps.

NPT couples the three axes (`iso`). For an interface (**Build › Build Interface…**: a crystal slab with a liquid or
another solid) and for a weld stack, it couples z only, so the slabs keep their in-plane cell.

The property protocols (§7.8) add their own stages: heat and equilibrate, cooling scan, step strain and hold, weld
hold, pull, and restore. They appear in the list and the script like the others.

## 7.4 Editing

**In the stage list:**
- **+ Minimize**, **+ NVT**, **+ NPT** (also **Protocol › Add … Stage**) add a stage at the end.
- Drag a stage to move it. **Remove Stage** deletes the selected one.
- Changing a setting in the inspector rewrites that stage's variable lines at once.

**In the script:** type as you would in any editor. A moment after you stop typing, MolForge reads the script back:

- A stage whose commands are still MolForge's, with only the values of its variables changed, stays a stage, and
  the inspector shows the new values.
- A stage whose commands you changed (an extra `fix`, a different `fix npt` line) becomes a **Raw LAMMPS** block in
  place. It runs exactly as written, and MolForge never rewrites it.
- New text between stages becomes a raw block too.
- A stage can be switched off by putting `# (disabled) ` before each of its lines. The list marks it *disabled*, and
  removing the prefix switches it on again.
- Clearing the whole script removes the stages and keeps the settings block (the system's styles, data file and
  parameters), so stages added next run on the same system.
- A script without its settings block is not saved, because it no longer reads the system. Undo the edit, or use
  **Delete Protocol…** and **Create Density Protocol**.

![The minimisation switched off and an extra fix added to the NVT stage: one stage disabled, one raw block](img/pr-03-raw-disabled.png)

1. The minimisation, its lines prefixed `# (disabled) `: listed as *disabled*, it does not run.
2. The NVT stage, now **Raw LAMMPS**: its commands are no longer MolForge's, so the inspector shows no settings and
   MolForge never rewrites it.
3. The line that made it raw (`fix s2_mom all momentum …`).
4. The sync line counts what was recognised: 2 stages, 2 raw blocks (this one and the final `write_data` block).

The **Code** page (Ctrl+E) edits the same file, and any other editor can too: MolForge notices a file changed on
disk.

## 7.5 Long-range dispersion

The **Long-range dispersion** list chooses how Lennard-Jones interactions beyond the 10 Å cutoff are treated. A new
choice rewrites the settings block's `pair_style`, `pair_modify` and `kspace_style` at once, and **Create Density
Protocol** uses it. It also works the other way: type a different `pair_style` or `pair_modify` in the script and the
list shows the mode it is. A property protocol's jobs take the system's protocol as it is.

| Choice | LAMMPS | Use it for |
|---|---|---|
| **Automatic** (default) | the tail correction for bulk; no correction, with a warning, otherwise | most systems |
| **Hard cutoff + tail correction** | `lj/cut/coul/long 10.0`, `pair_modify mix arithmetic tail yes` | homogeneous liquids and amorphous solids. This is AMBER's own treatment (`vdwmeth = 1`). |
| **Hard cutoff, no tail correction** | `lj/cut/coul/long 10.0` | comparing with a code that uses none |
| **Ewald-summed dispersion** | `lj/long/coul/long`, `kspace_style pppm/disp` | slabs, interfaces, vacuum gaps |
| **Switched LJ 9–10 Å** | `lj/charmm/coul/long 9.0 10.0` | moltemplate's GAFF convention. LAMMPS cannot add a tail correction to it. |

![Ewald-summed dispersion chosen: the settings block's pair_style and kspace_style change](img/pr-04-dispersion.png)

1. The list. 2. `pair_style lj/long/coul/long long long 10.0`. 3. `kspace_style pppm/disp 1.0e-4`. Choosing
**Automatic** again puts the bulk lines back.

**What Automatic does:**
- **Bulk:** MolForge looks at the box. A homogeneous box gets the tail correction.
- **No uniform density beyond the cutoff:** a slab, a vacuum gap of 4 Å or more, or a non-periodic direction. The
  tail correction would be wrong there, so it is left off, and the reason goes to the Log.
- **A liquid–liquid interface** looks like bulk (both sides are dense), so Automatic cannot tell. Choose Ewald-summed
  dispersion or no tail correction yourself.

The mixing rule is the force field's: arithmetic (Lorentz–Berthelot) for GAFF2, geometric for OPLS-AA. The choice
is recorded with every job.

## 7.6 Trajectory output and NetCDF

An MD stage with **dump_every** above 0 writes `dump.<stage id>.lammpstrj`: atom ID, molecule, type, element and
charge, wrapped positions, and image flags, sorted by ID. This is what Analyze reads (Chapter 9). A run continued
from a checkpoint writes `dump.<stage id>.c<step>.lammpstrj`, and Analyze joins the two.

**dump_netcdf** writes the same frames as `dump.<stage id>.nc` (AMBER NetCDF), a binary file in single precision.
It is off by default because it needs a LAMMPS built with the NETCDF package:
- The Windows LAMMPS of Chapter 1 does not have it.
- MolForge refuses to submit such a protocol to a cluster environment that lacks it.
- The build kit can add it (**New Build Kit… › NETCDF**).

NetCDF holds no element names; Analyze takes them from the data file.

## 7.7 Validation

**Validate Protocol** (the blue button; also **Protocol › Validate (Dry Run)**) copies the script, data and
parameters to a scratch folder and runs `lmp -skiprun`. LAMMPS reads everything and sets up every stage without
running any MD, so a misspelt style, a missing coefficient or a wrong file name shows in seconds. The **Validation**
card reports **passed** with the number of warnings and the simulated time, or the first errors.

The same dry run happens before every local run, so a local job never starts on an input that does not load. A
cluster job or job bundle is checked instead against the styles of the cluster's LAMMPS build, and refused if one
is missing (Chapter 8).

## 7.8 Property protocols

A property protocol measures one property of the current system with ready-made jobs, replicas, checks and
analysis. Choose one in **Property protocol** (under **Create Density Protocol**); **None** returns to the
system's own protocol.

Each protocol below has a worked example, run for this manual: [Chapter 13](13-examples.md), §13.10 to §13.21.
Changing the density protocol itself is §13.9.

| Protocol | Measures | Jobs per replica |
|---|---|---|
| **Glass transition (cooling scan)** | Tg (bilinear and hyperbola fits), expansion of glass and rubber | 1: melt, then cool in steps |
| **Stress relaxation (step strain, exchange off and on)** | stress plateaus, the two-strain rubber check, relaxation with exchange | 2: exchange off (two strains), exchange on |
| **Exchange rate against temperature** | partner changes per bond per ns at each T, an Arrhenius fit | 1 per temperature |
| **Welding of two slabs** | bonds across the interfaces, interdiffusion, the pull's peak stress and work | 2: exchange off, exchange on |
| **Tensile test (Young's modulus, Poisson's ratio, yield)** | E, ν, yield and peak stress, at a stated strain rate | 1: equilibrate, then tension along x with the sides at P |
| **Elastic constants (finite ± strains)** | the 6 × 6 stiffness matrix; bulk, shear and Young's moduli, Poisson's ratio | 1: equilibrate, then 12 strained boxes |
| **Shape-memory cycle (fixity and recovery, exchange off and on)** | shape fixity R_f and recovery R_r, and what the exchange changes | 2: exchange off, exchange on |
| **Liquid validation (density and heat of vaporisation)** | density and ΔHvap against measured values with their sources | 1: minimise, NVT, NPT until the density settles, production; the gas phase runs here |
| **Work of adhesion** | the surface–matrix interaction energy per area; optionally a pull | 1: NPT (z only), then NVT |
| **Interfacial shear strength** | the IFSS and the sliding stress, and where it slid | 1: the matrix pulled over the surface by a spring |
| **Thermal expansion** | α_V and α_L in the glass, isotropy | 1: NPT at each of 5 temperatures |
| **Cohesive energy density** | CED and the Hildebrand parameter (liquids, uncured mixtures) | liquid validation's liquid job; the gas phase runs here |
| **Self-diffusion** | D per species, corrected for the box size | 1: settle, then fixed-volume NVT |
| **Ionic conductivity** | σ (Einstein–Helfand), σ_NE from the ions' D, their ratio | 1: settle, then fixed-volume NVT (20 ns) |
| **Shear viscosity** | η by the time-decomposition method | 1, with 30 replicas |
| **Thermal conductivity** | κ by reverse NEMD, or Green–Kubo for liquids | 1: settle, then the long box with velocity swaps |
| **Dielectric constant** | the model's static ε, with a labelled electronic correction | 1: settle, then fixed-volume NVT |
| **Surface tension** | γ of a liquid slab, its density profile | 1: settle, then the slab in NVT |
| **Creep** | creep strain, compliance and rate under constant stress, recovery | 1: a reference hold, then a hold and a recovery per stress |

Stress relaxation, the exchange rate and welding need a crosslinked network with exchange reactions (Chapter 6);
welding needs a weld stack. The shape-memory cycle's exchange-on job needs them too.

![The glass-transition scan chosen: its job, settings and preflight](img/pr-02-tg-scan.png)

![The property panel for self-diffusion: settings, preflight, the cluster and allocation, and the run buttons](img/pr-05-property-panel.png)

| | Control | What it does |
|---|---|---|
| 1 | **replicas** | how many independent runs (3 by default; viscosity 30) |
| 2 | the settings | the protocol's own settings, with their units (each protocol's are listed below; `molforge property list` prints them) |
| 3 | **Preflight** | the checks, in order: ✓ passed, ⚑ asks you to confirm, ✕ must be fixed, • not run yet |
| 4 | **cluster** | the cluster the cost is projected for and the bundles are written for; *No cluster* to run here |
| 5 | **partition** | the scheduler's partition (queue) |
| 6 | **allocation** | the account every bundle is charged to |
| 7 | **Skip the smoke test** and its reason | skip it, with a reason that is recorded |
| 8 | **Run Smoke Test** | every job, scaled down about 2000 times, here |
| 9 | **Run Locally** | every job of every replica here |
| 10 | **Export Bundles** | one job bundle per job and replica |
| | **Submit to Cluster** | the same bundles, then MolForge signs in, uploads each and runs its `submit.sh` (§8.7) |
| 11 | **Export Pilot Bundles** | shown instead of a cost when no speed was measured for a system this size on that cluster: three short runs that measure it |

When the feasibility check needs the system's noise pilot (a 100 ps run that measures its thermal noise), **Run
Noise Pilot Here** and **Export Noise Pilot** appear above the smoke test, with **Skip the noise pilot** and a reason.
Above the script, **Job:** chooses which job's stages and script are shown. A crosslinked system adds the **Replica
networks** card, and liquid validation and cohesive energy add **Gas phase** (**Run Gas Phase Here**).

**How it works:**

1. **Settings.** The inspector's form holds the protocol's settings (below) and **replicas** (3 by default). The jobs
   appear as stages and script; **Job:** above the editor picks which one you see. You may edit a job's script: the
   edit is kept for that job (in `protocol/property/<protocol>/in.<job>`), and the system's own protocol is not
   changed.
2. **Replica networks.** Each replica of a crosslinked system needs its own network, so the error bar includes the
   spread between networks, not only between velocity seeds. The **Replica networks** card lists them:
   - **Build Here** packs and cures the missing ones on this PC;
   - **Export Cure Bundles** writes their cures as job bundles for a cluster;
   - **Add From File…** uses a network you already have.
3. **Preflight.** It checks, in this order:
   - the charges: preview (Gasteiger) charges are refused;
   - the exchange templates, when a job runs exchange;
   - the temperature against Tg + 50 K, for relaxation and welding (from the project's Tg scan, or a value you give
     with its source);
   - the replica networks;
   - the **feasibility** of the measurement (below);
   - the smoke test;
   - the cost on the chosen **cluster**, **partition** and **allocation**. **LAMMPS** chooses the cluster's
     LAMMPS environment for the bundles (the profile's default, or one from **Cluster › LAMMPS Environments**,
     such as a build with REAXFF and QTB for ReaxFF degradation); `--env` on `molforge property export`.

   ✕ must be fixed; ⚑ asks you to confirm.
4. **Run Smoke Test.** Every job runs here with all time lengths scaled down by about 2000: the same stages,
   checkpoints and output files, in seconds to minutes. It catches what would otherwise fail at the end of a
   ten-hour job. It is required: it runs by itself before **Run Locally** or **Export Bundles** if it has not passed
   for the current script. **Skip the smoke test** needs a reason, which is recorded with the run and in the
   bundle's README.
5. **Run Locally** runs every job of every replica here, one after another. **Export Bundles** writes one job bundle
   per job and replica, each naming its allocation (`#SBATCH --account`) and its projected SUs (Chapter 8).
   **Submit to Cluster** exports the same bundles, after the same checks, and then sends them for you: it asks you to
   confirm the projected SUs and the allocation, signs in with your cluster profile, uploads each bundle and runs its
   `submit.sh`, exactly as the README would have you do by hand. Nothing is submitted if a check fails. The jobs stay
   bundles: the Jobs page follows them with **Check Bundle Jobs** and brings them back with **Fetch Finished Jobs**.
   On the command line: `molforge property export … --submit`.

**The cost** comes from speeds measured on that cluster (Chapter 8).
- **Core count:** MolForge picks the fastest of 8, 16 or 32 cores that costs at most 20 % more SUs per ns than the
  cheapest.
- **Wall time:** 1.3 times the projected run time.
- **No measured speed:** when none fits the system's size, **Export Pilot Bundles** appears instead. It writes short
  runs at 8, 16 and 32 cores, a few SUs in all, whose logs give the speeds.

**Checkpoints.** The long holds (step strain, exchange rate, weld, creep) write `ckpt_<hold>_<step>.data` every **ckpt_ns**
(1 ns); a hold with exchange writes one at least every 0.1 ns. The newest checkpoint is always complete. Each bundle
carries `continue.sh`:
- on the cluster, `bash continue.sh` finds the newest checkpoint and writes and submits a job for what is left;
- `--extend-ns N` lengthens an exchange hold;
- `--dry-run` only writes the files.

So a job that ran out of wall time loses at most one checkpoint interval.

**Retries after a bad swap.** Now and then an exchange leaves a new bond so stretched that LAMMPS stops with *Bond atoms
… missing* (in the PMMA V1 runs, about once in 160 exchanges at 640 K). A job with an exchange hold carries `retry.sh`
for this. When LAMMPS stops on a lost bond or atom, the job itself continues the hold from the newest checkpoint with
new exchange seeds, up to 3 times, and its wall time includes room for that. Any other error stops the job as before.
- Each retry is a line in `.molforge_retries`.
- The exchange-rate result lists the retries per run in its note.
- The continued part is a different trajectory from the checkpoint on: the analysis keeps the frames up to the
  checkpoint and the retry's after it.

### The feasibility check

Before any SUs are spent, the preflight states the signal the protocol is trying to measure against the standard
error (SE) it will have for this box, the run lengths and the number of replicas. For example, a stress-relaxation
comparison on three networks of 4,032 atoms (716 SUs) gives two inconclusive comparisons when run; the check calls it
**not resolvable** from its inputs alone, before any SUs are spent.

**The SE has two parts:**

- **Thermal noise within a run.** It is measured by the **noise pilot**: 100 ps at the protocol's temperature on
  replica 1's system (NVT for a stress, NPT for a density).
  - **When it runs:** by itself before the system's first export, or now with **Run Noise Pilot Here**.
  - **Large boxes:** above 40,000 atoms, **Export Noise Pilot** writes it as one small cluster bundle, which names
    its allocation and SUs. Its results are recorded when you import them.
  - **Skipping it:** **Skip the noise pilot** needs a reason, which is recorded.
  - **Its limit:** a 100 ps run misses fluctuations slower than itself. Where a group of the same protocol has
    measured the block error of real runs, the check uses the larger of the two and says which.
- **Scatter between replicas.** Different networks differ in residual stress and topology, and a longer run does
  not remove that.
  - **Where it comes from:** the **noise registry**, which learns from every group you import, or else the
    protocol's reference case, labelled. Without either, the SE is labelled a lower bound.
  - **Which groups:** those nearest your box in size. When a project has run the same protocol again at that size,
    only the newest group counts, and the check names the one it leaves out. Groups of different projects at that
    size are pooled.
  - **Box size:** the scatter is scaled with the box as N_atoms^(−1/2), an assumption the check prints. Once groups
    exist at two box sizes, the exponent is measured and used instead.

For n replicas, SE² = (thermal² + scatter²) / n.

**The signal** comes from the system's structure, a reference value with its source, or an earlier group, never
from a typical value:
- **Relaxation of a network:** the rubber stress σ = G(λ² − 1/λ), with the phantom-network modulus
  G = (ν − μ)kT. Here ν and μ are the elastically effective strands and junctions of replica 1's network, from the
  crosslink-density analysis. This is the lower of the two classical estimates. The affine νkT is shown beside it.
- **Without a source:** the check gives the SE and the smallest signal it could resolve (2 SE).

| Signal / SE | Preflight | What it means |
|---|---|---|
| ≥ 4 | ✓ resolvable | a 2 SE test passes with high probability |
| 2–4 | ⚑ marginal | a real signal may still come out inconclusive |
| < 2 | ⚑ not resolvable | **Export Bundles** asks you to confirm |
| unknown | • | the SE and the smallest resolvable signal |

When the signal is not resolvable, the check says what would make it resolvable: × k atoms, more replicas, or both,
with the cost scaled from this export's. A confirmation is written into the run record and the README. From a
terminal: `molforge property check` (Chapter 11).

### Glass transition (cooling scan)

| Setting | Default | |
|---|---|---|
| T_start | 450 K | velocities are drawn at this temperature |
| T_high, T_low | 600 K, 300 K | the scan, from melt to glass |
| step | 10 K | temperature step |
| ps_per_step | 200 ps | NPT time per step: the cooling rate is step / ps_per_step (here 50 K/ns) |
| heat_ps, hold_ps | 150 ps, 350 ps | ramp from T_start to T_high, then hold |
| P | 1 atm | |
| seed | 9101 | each replica gets its own |

The scan writes `tg_density.dat`: the density averaged at each step. The analysis fits two lines (bilinear) and a
hyperbola to the specific volume against T, takes the last half of each step, and reports Tg from each fit, how much
it moves with the fit range, and the expansion of glass and rubber. The group gives the mean ± SE over replicas.

**When the scan doesn't hold the whole transition** (module version 4):
- **Hyperbola at an end of the scan:** the fit itself marks such a Tg as not identified. That replica is listed but
  left out of the hyperbola's mean. The check **transition inside the scan** warns and says which end to extend:
  the line on that side is never reached, so the bilinear Tg also depends on where the scan ends.
- **No transition:** a hyperbola whose width reaches its 500 K bound found no transition at all. It is left out
  with its own warning, **hyperbola fit**, and the scan's ends are not blamed.
- **The two fits disagree:** when the bilinear and hyperbola Tg differ by more than twice their combined SE, the
  check **bilinear vs hyperbola** warns that the transition is broad or badly placed in the scan.

**The expansion from the scan:**
- **Each line's α_V** comes from its own straight-line fit over the steps at least **margin_K** (20 K) from Tg, so
  the glass line does not reach into the transition. With fewer than three such steps, the bilinear slope is used,
  and the check warns.
- **α_L = α_V / 3** in ppm/K, labelled "isotropic assumption".
- **It is a cooling-scan α,** at the scan's rate, and the check says so. For an equilibrium α, use the thermal
  expansion protocol below.

The cooling scan's **dump_ps** (off by default) also writes atom snapshots, for **Free volume against T** in Analyze
(Chapter 9).

*A simulated cooling rate is many orders of magnitude faster than an experiment's, so a simulated Tg is higher. The
report states the rate.*

### Stress relaxation (step strain, exchange off and on)

Each replica runs two jobs from the same network:
1. **Equilibration.** Ramp from **T_start** to **T** (600 K), NPT for **hold_ps**, the box's mean volume over the
   last **avg_ps**, then NVT at that volume.
2. **Exchange off.** Strains of **strain_low** (0.20) and **strain_high** (0.30), each applied over **ramp_ps** (along
   x, volume conserved) and held for **hold_off_ns** (10 ns).
3. **Exchange on.** **strain_on** (0.30) held for **hold_on_ns** (10 ns) with the recipe's exchange reactions
   (probability **prob** per attempt).

Each job also holds the unstrained network for the same time from the same state (**paired_baseline** 1), and the
stress reported is the strained minus the unstrained stress over the same window.

The analysis checks the exchange-off holds first: their plateau stresses must scale with strain as a rubber does
(the two-strain check: pass, inconclusive or fail). Only then does it compare exchange on with off at the same
strain, by replica, with the 2 SE rule. With exchange, the primary result is the topological relaxation of the
dynamic bonds: partner changes per bond, the fraction of original bonds intact, and a KWW fit. If the project has an
independent rubbery modulus (`system/references.json`, with its source), the plateau is compared with it.

### Exchange rate against temperature

One job per temperature from **T_low** (500 K) to **T_high** (650 K) in **T_step** (50 K). Each equilibrates at its
T, then holds for **hold_ns** (2 ns) with the exchange reactions on and the dynamic bonds dumped every
**bond_dump_ps** (10 ps).

The analysis counts partner changes per bond per ns at each T, fits an Arrhenius law, and checks that every run
conserved the network: the same atoms, types, bonds and net charge (**Analyze › Network Conservation Report**).
By default the probability per attempt (**prob**) is the same at every T. The rate is then an accelerated simulation
rate, and the fitted activation energy is that of the encounters at this probability, not of the chemistry.

**Using a measured activation energy.** Set **Ea_kJ_mol** to a measured value (with its source in the project's
references) to scale the probability with temperature as prob × exp(−Ea/R (1/T − 1/T_ref)). **T_ref** defaults to
**T_high**, so no temperature gets more than **prob**; a T_ref that would push a probability above 1 is refused. The
fitted activation energy then combines the given one with that of the encounters, and the report lists the probability
used at each temperature. Dioxaborolane networks use the measured 15.9 kJ/mol (§6.7): over 400–480 K the probability
at 400 K is 0.45 × prob.

### Welding of two slabs

On a weld stack (Chapter 6). Each replica runs exchange off and exchange on from the same stack:
1. The gaps close, under pressure along z only.
2. A hold of **hold_ns** (5 ns) at **T**, recording each slab's density profile along z.
3. A pull along z at **pull_rate** (1/ns) to a strain of **pull_strain** (1.5).

Section 1.9 lists what is compared and how.

### Tensile test

The system is held at T (NPT), then pulled along x at a constant engineering strain rate. The sides (y and z) are
held at the pressure by the barostat, so they contract freely and Poisson's ratio is measured. Each replica pulls
its own network along one axis: the three axes of one network are not independent samples.

| Setting | Default | Meaning |
|---|---|---|
| **T**, **P** | 300 K, 1 atm | the test's temperature, and the pressure on the sides |
| **rate** | 0.2 /ns | the engineering strain rate (2 × 10⁸ s⁻¹), stated in every result |
| **strain_max** | 0.15 | the test ends here |

**The analysis:**

| Quantity | How it is measured | Setting (default) |
|---|---|---|
| Young's modulus E | the slope of stress against strain over [0, fit strain] | **fit strain** (0.02) |
| Poisson's ratio ν | from the lateral contraction over [0, Poisson strain], the mean of y and z | **Poisson strain** (0.02) |
| yield | the first maximum of the stress averaged over strain bins; none when the stress only rises (a rubber) | **smooth strain** (0.005) |
| peak stress | the largest such stress | |

Two checks come first in the report:
- **the starting stress**, when the box was not stress-free as the test began;
- **the lateral response**, when the sides lag the extension at a fast rate.

**Fit start** and **Poisson start** move the fits to a later strain, in a re-analysis.

An MD strain rate is many orders of magnitude above an experiment's, so the modulus and the yield stress come out
higher than measured ones. For the feasibility check, give a measured E with its source (`youngs_modulus` in
`system/references.json`).

### Elastic constants

**The strains:** from the equilibrated box, each of the six strain components is applied as +ε and −ε
(**strain**, 0.01), each from the same starting box: 12 strained boxes.

**At temperature** (the default): each strained box runs NVT for **eq_ps** (20 ps), then its stress tensor is
averaged over **avg_ps** (100 ps).
- C_ij = [σ_i(+ε_j) − σ_i(−ε_j)] / 2ε. Each constant has its SE from the noise of its two stresses.
- **Minimise** = 1 minimises each strained box instead, and the result is labelled **0 K, minimised**.
- No fluctuation (Born) formula is used.

**The report:**
- the symmetrised matrix, and the bulk and shear moduli as Voigt, Reuss and Hill averages;
- E and ν from the Hill averages;
- three checks:
  - C is positive definite (mechanically stable);
  - its asymmetry is within noise (the largest of the 15 pairs under 3 SE);
  - the **isotropy null test**: the 12 constants an isotropic network does not have must scatter no more than
    twice their block SE. When they scatter more, the block SEs are too small (slow stress fluctuations, or a
    network anisotropic at its size), and that scatter is the real uncertainty of each constant (§13.15).

### Shape-memory cycle

**The cycle**, for each job:
1. heat to **T_high** (above Tg);
2. deform along x to **strain** (ε_m) at **rate**;
3. hold at that strain;
4. cool to **T_low** under load (at fixed strain);
5. unload: x is free, and the strain the network keeps is ε_u;
6. reheat to T_high and recover there: the strain left is ε_p.

**The jobs:** the *off* job runs it without the exchange reactions, the *on* job with them, both from the same
network.

**The result:**
- shape fixity R_f = ε_u / ε_m and recovery R_r = (ε_m − ε_p) / ε_m;
- exchange on against off, paired by network, by the 2 SE rule.

**The preflight's temperatures:** T_high must be at least Tg + 50 K and T_low at most Tg − 50 K, from the
project's Tg scan or a value with its source. Otherwise it asks you to confirm.

**The barostat:** pressure is held by a Berendsen barostat on the free directions in both jobs. It is used because
the exchange reactions need their own integration group, and the report says so.

| Setting | Default |
|---|---|
| **T_high**, **T_low** | 600 K, 300 K |
| **strain**, **rate** | 0.30, 1 /ns |
| **hold_ps**, **cool_ps**, **unload_ps**, **reheat_ps**, **recover_ps** | 200, 300, 200, 300, 500 ps |

### Interfaces: work of adhesion and interfacial shear strength

**What they run on:** a box with a surface. Make it with **Build › Build Interface…**, or cure a network against a
silica slab (`recipes.surface_cure`, ADR-0030):

1. The uncured resin is packed against the slab and equilibrated at P with z coupled only, so the crystal keeps its
   in-plane cell.
2. The network is cured at that volume.

The slab never reacts. A box without a surface is refused.

**The silica in a GAFF2 box** is IFF's own AMBER version (**AMBER-IFF**; Emami et al. 2014, SI §S3.3):
- the CHARMM27-IFF parameters, with the Si–O bond length 1.65 Å instead of 1.68 Å;
- GAFF2's 1-4 scaling, which is how IFF defines its AMBER silica;
- a 12 Å cutoff and PPPM 1e-5, the settings IFF validated it with;
- no tail correction, because an interface is not bulk.

It is accepted on the heat of immersion of the silica in water (ADR-0030, *As built*).

**Cellulose Iβ** (natural fibres, ADR-0032) is the second surface, in GAFF2 itself (`gaff2_cellulose`):
- **The crystal** is your CIF (Nishiyama, Langan, Chanzy 2002; MolForge ships no coordinates), with one arrangement
  of its partly occupied hydroxyl hydrogens (A by default). A file without hydrogens is refused.
- **Types and charges** come from a capped cellotetraose cut from the crystal: its two middle residues, with RESP's
  residues constrained to zero. Every residue of the crystal takes them, and the chains are infinite.
- **The slab** is cut between whole chains along (110) by default, or (1-10) or (100), with the chains along x.
- **It is offered only after the lattice check** (`scripts/cellulose_lattice_check.py`). The bulk crystal at 298 K
  under fully anisotropic NPT must keep the paper's cell: each length and the density within 2 %, γ within 2°, and
  no chain more than 2 Å from its site. A prepared file without a pass is refused.
- **Every result says** "cellulose Iβ (face), dry crystal, infinite chains". Real fibres also hold amorphous
  cellulose, hemicellulose, lignin and water.

**Work of adhesion** (`adhesion`):
- **The job:** NPT at T (z only), then NVT with the silica–matrix interaction energy recorded.
- **The result:** W_int = −⟨U⟩ / 2A, with two faces in the periodic sandwich. It is labelled **"potential-energy
  interaction, not the thermodynamic work of adhesion"**, because it has no entropy and the surfaces do not relax as
  after a separation.
- **The pull (opt-in, `pull` = 1):** tension along z with the in-plane cell fixed. It gives the work of separation,
  the peak stress, the rate, and where the box broke: at the interface, in the matrix (a lower bound), or not at all.

**Interfacial shear strength** (`interfacial_shear`):
- **The job:** the matrix is pulled along x over the silica by a spring whose end moves at **v**.
  - **The spring:** F = k·(v·t − Δx), on unwrapped centres of mass, equal and opposite on the two parts.
  - **The normal pressure** is held at **P_normal**, and the normal stress is reported.
- **The result:**
  - τ = F / 2A against the displacement;
  - **the IFSS:** the first maximum after 0.5 Å bins;
  - the sliding stress after it;
  - **where it slid:** at the silica face, or inside the matrix (then the IFSS is a lower bound).
- **Every result states:** the velocity, the spring, the normal pressure, the silanol density, and "untreated
  surface; silane-treated fibres would bind more strongly."

| Setting | Default | Note |
|---|---|---|
| **avg_ps** (adhesion) | 500 ps | the interaction energy's averaging |
| **pull**, **pull_rate**, **pull_strain** | 0, 1 /ns, 1.0 | the opt-in pull |
| **v**, **k** | 1 m/s, 100 kcal/mol/Å² | in every IFSS result; a softer spring can store the slide instead of passing it on (§13.16) |
| **P_normal**, **slide_A** | 1 atm, 20 Å | |

**Feasibility:** both use the noise pilot of the interface box. Its pilot also records the silica–matrix energy and
the force on the silica. A measured value can be given in `system/references.json`: `work_of_adhesion`
(`W_mJ_m2`, `T_K`, `source`) or `interfacial_shear_strength` (`IFSS_MPa`, `T_K`, `source`).

### Liquid validation

The charge benchmark's protocol (docs/benchmark.md), for any liquid:
- **The liquid job:** minimise, 20 ps NVT, then NPT for at least 1 ns, then 250 ps blocks until two consecutive
  block-mean densities differ by less than 0.1 % (at most 3 ns), then 2 ns of production.
- **The gas phase:** one molecule without a periodic box, run on this PC. The Property panel's **Gas phase** card
  lists each species' runs per replica; **Run Gas Phase Here** runs the missing ones, taking each molecule from the
  open packed box. They are stored in the project's `jobs/gas_local`, where the analysis finds them. At the command
  line, `molforge property gas <project> <group>` runs them for a finished group and re-analyses it.
- **The analysis:** the density and ΔHvap = ⟨E_gas⟩ − ⟨E_liq⟩/N + RT (raw) against the reference. It gives the
  deviation and z = (sim − exp) / √(SE² + u²). It reports the polarisation-corrected ΔHvap beside the raw one where
  `scripts/polarisation_correction.py` has written its inputs.
- **The reference:** one of the seven benchmark liquids, or the project's `system/references.json` key `liquid` with
  its source.

| Setting | Default | Meaning |
|---|---|---|
| **T**, **P** | 298.15 K, 1 atm | the measurements' conditions |
| **min_ns**, **max_ns**, **block_ps**, **tol** | 1, 3 ns, 250 ps, 0.001 | the settling rule |
| **prod_ns** | 2 ns | production |
| **liquid** | (empty) | the reference's key: a benchmark liquid, or empty for the project's own |

### Thermal expansion

Equilibrium NPT at several temperatures in the glass, heating from the lowest (ADR-0031):
- **The job:** NPT at each of **n_T** temperatures, **equil_ps** to settle, then **avg_ps** with the volume and the
  three box lengths sampled into `expansion_<k>.dat`. Anisotropic NPT by default, so each axis has its own α for the
  isotropy check.
- **It needs the system's Tg,** from the project's Tg scan or a reference value with its source. **T_low** and
  **T_high** at 0 mean Tg − 150 K and Tg − 30 K. A temperature less than 30 K below Tg asks you to confirm: there the
  volume does not follow one straight line.
- **The analysis:**
  - α_V is the slope of ln V against T, a straight line weighted by each point's SE;
  - **α_L = α_V / 3**, with either barostat: the volume is the better-averaged quantity, and the three axis fits, each
    weighted by its own SEs, need not add up to α_V when the points scatter;
  - α_x, α_y, α_z (anisotropic NPT) the same fit for each box length, reported as a diagnostic only;
  - a fit's SE is scaled up when the points scatter more than their SEs, and the **linearity** check warns.
- **Isotropy:** an amorphous network expands alike along x, y and z. An axis more than **isotropy_z** (3) SEs from
  the axes' mean is a warning: the network is anisotropic at this size, or not at equilibrium.
- **A box with a surface or a weld stack is refused:** it keeps its in-plane cell, so its expansion is not the
  material's.

| Setting | Default | Meaning |
|---|---|---|
| **Tg** | from the Tg scan | 0 until it is known |
| **T_low**, **T_high** | Tg − 150 K, Tg − 30 K | the glass only |
| **n_T** | 5 | temperatures, evenly spaced |
| **equil_ps**, **avg_ps** | 200 ps, 500 ps | at each temperature |
| **aniso** | 1 | 1 = anisotropic NPT (α per axis, for the isotropy check), 0 = isotropic |

Reference: `thermal_expansion` (`alpha_L_ppm_K`, `T_range_K`, `source`).

### Cohesive energy density

The energy to take every molecule of a liquid, or of an uncured mixture, to infinite separation, per volume
(ADR-0031):
- **The jobs:** liquid validation's liquid job, and one gas-phase molecule of each species, run on this PC.
- **The result:** E_coh = Σ nᵢ⟨E_gas,i⟩ − ⟨E_liq⟩ over the box's molecules; CED = E_coh / ⟨V⟩ in J/cm³ (= MPa);
  the Hildebrand solubility parameter δ = √CED in MPa^½. Both are labelled **raw** (no polarisation correction).
- **A pure liquid** is named by **liquid** (its gas runs are `<liquid>_r<k>`). **A mixture** lists its species and
  their counts in **species**, as `name:count,name:count`; each name has its own gas runs.
- **A crosslinked network is refused.** It is one molecule, so its CED is not defined. Run the protocol on the
  uncured resin for the resin's CED.
- **The gas phase** is one isolated molecule at T, so its intramolecular energy is that molecule's conformations at
  T. Run it from the **Gas phase** card (**Run Gas Phase Here**), as for liquid validation: one molecule of each
  species per replica, from the open packed box.

Reference: `cohesive_energy_density` (`CED_J_cm3` or `delta_MPa05`, `T_K`, `source`).

### Miscibility (χ)

The Flory–Huggins χ of two polymers from mixing energies (ADR-0042), on the command line for now:
`molforge chi --a A --b B --blend BLEND ...` (Chapter 11).
- **The runs:** each pure melt and each blend is an ordinary density run (a melt protocol whose last stage writes a
  trajectory), three replicas each, on this PC or a cluster. Build a blend of two homopolymers with the copolymer
  builder and a sequence file: one line per chain (§3.7).
- **The energy between molecules:** each frame of the last stage's second half is rerun on this PC, whole and once
  per molecule alone in the same box. Each chain keeps its conformation, so its own energy cancels; nothing is run in
  the gas phase. This is what the polymer CED needs: an isolated chain in the gas phase collapses on itself, so the
  CED above would undercount a polymer's.
- **The result:** each CED and δ, the blend's Δe_mix and B = Δe_mix / (φ_A φ_B) in J/cm³, and χ = V_ref B / RT
  with V_ref the geometric mean of the repeat units' molar volumes (or one you give). χ from the solubility
  parameters stands beside it, and χ_c for the chains simulated.
- **Read it as:** enthalpic only, and the force field's χ. For weakly interacting polymers, χ ≈ 0.03 is a
  difference of about 1 J/cm³ between CEDs of 300–400; the report says whether χ is resolved (more than twice its
  SE). A blend is mixed at the start and has no time to separate.
- **Check before building a blend:** `molforge chi-check --a A --b B --phi 0.5` predicts the SE of χ a blend would
  give, from the two pure melts' replica scatter alone, and how many replicas would resolve a target χ (0.03 by
  default). It exits with code 4 when the planned blends would not resolve it. The blend's own scatter is assumed
  from the pure melts', so the prediction is a lower bound: in the PS/PnBA example (§13.25) the blends' SE was 1.6
  and 2.4 times the prediction.

### Hydration free energy

ΔG_hyd, the free energy of moving a neutral molecule from the gas into water, by alchemical decoupling (ADR-0044).
On the command line for now: `molforge solvation FOLDER --smiles SMILES` (Chapter 11).
- **The system:** the solute with GAFF2 and RESP charges in rigid TIP3P water: at least 800 molecules, and at least
  12 Å from the solute to the box edge. Each replica has its own box (Packmol seed) and velocities; three by default.
  Charged solutes are refused: they need finite-size corrections that MolForge does not make.
- **The cycle:** the solute's charges are switched off in water in 6 steps, then its van der Waals interactions with
  the water in 13 steps with a soft-core potential (n = 1, α = 0.5). The solute keeps its own Lennard-Jones terms
  throughout. The same 6 charge steps are run for the molecule alone in the gas phase, because switching the charges
  off in water also removes the molecule's own electrostatics. ΔG_hyd = ΔG_charges,gas − ΔG_charges,water −
  ΔG_vdW,water, at the same concentration in both phases (FreeSolv's convention).
- **Each window:** 200 ps of NPT at 298.15 K and 1 atm, then 1 ns of production with the energy change to each
  neighbouring window written every 0.5 ps. PPPM runs at MolForge's usual 1e-4: at 1e-5 a window ran almost twice
  as slowly, because each sample recomputes the energy three times. The time step is 1 fs with the water rigid and the solute flexible:
  methane's four C–H bonds can't be held in one SHAKE cluster. The water legs have 18 windows, because the charge
  leg's last state is the vdW leg's first. Each is an independent one-core run.
- **Where it runs:** the gas-phase windows always run here, in about a minute. With `--run-water` the water windows
  run here too: `--parallel N` runs N of them side by side, one core each, as a bundle runs them. They run on the
  CPU, because this LAMMPS build's soft-core GPU style stops when `compute fep` changes λ. Otherwise `molforge solvation-export` times the slowest window on one
  core here and bundles them for a cluster, with the allocation and the projected SUs in the README.
- **The analysis:** `molforge solvation-analyse` runs BAR (pymbar) between each pair of neighbouring windows on
  decorrelated samples, with its SE and the pair's overlap, and TI beside it. It reports each replica's ΔG_hyd with
  its BAR SE, the replicas' mean and SE, and the charge and vdW parts. The checks:
  - BAR and TI disagree by more than twice their combined SE: the windows are too far apart for TI.
  - Two neighbouring windows overlap less than 0.03: add a window between them.
  - The replicas scatter more than their own BAR SEs predict: slow solvent or solute motions.
- **Read it as:** the force field's ΔG_hyd, labelled with the water model and the charge method. Good fixed-charge
  force fields reach about 1 kcal/mol RMS error on small neutral molecules.

### Self-diffusion

How fast a liquid's molecules move (ADR-0033):
- **The job:** liquid validation's start (minimise, NVT, NPT until the density settles); then NPT for **vol_ps**
  with the volume averaged, the box scaled to that mean volume, 50 ps of NVT, and an NVT production of **prod_ns**
  (2 ns) that writes every molecule's centre of mass every **com_ps** (1 ps) to `com.dat`. Production at a fixed
  volume keeps the barostat out of the dynamics.
- **The result:** for each species (named by its formula), the mean-square displacement of the molecules' centres
  over every time origin, and D = slope / 6 over the diffusive range: the lags after which the log–log slope stays
  within **slope_tol** (0.1) of 1, up to **upper_fraction** (half) of the production. The range is reported; a run
  that never reaches slope 1 is a warning (a production too short, or a liquid too slow). D is in 10⁻⁹ m²/s, mean ±
  SE over the replicas; one replica gives the SE of four time blocks, a lower bound.
- **The box size:** a periodic box slows diffusion by ξ k_B T / (6π η L) (Yeh and Hummer 2004, ξ = 2.837297). D∞,
  corrected, is reported beside the box's D when a viscosity is known: one you give in the analysis settings
  (**eta_mPa_s**, with **eta_source**), this project's newest viscosity group at the same temperature, a checked
  reference, or `viscosity` in `references.json`. Without one, D is the box's and the report says it is not
  corrected.
- **A crosslinked network is refused:** its molecules do not flow.

Reference: `self_diffusion` (`D_1e9_m2_s`, `T_K`, `source`; optionally `D_u`).

### Ionic conductivity

The electrical conductivity of an electrolyte (ADR-0033 §3, ADR-0051). The box needs ions, which no MolForge force
field types: they come from a published parameter set you write as a `*.mfparams.toml` file (below).
- **The job:** the self-diffusion job, with a 20 ns production (**prod_ns**), since the collective term converges
  far more slowly than the molecules' own motion.
- **The result:** σ from the Einstein–Helfand slope of the collective charge displacement,
  σ = (1 / 6 V k_B T) d/dt ⟨|Σ Q_m ΔR_m|²⟩ over the molecules' centres (Q_m each molecule's net charge), fitted over
  the diffusive range as for D. Beside it: the ions' D, the Nernst–Einstein σ_NE = Σ N q² D / (V k_B T), and the
  ratio σ / σ_NE (the ionicity; below 1 when ions move in pairs or clusters). In mS/cm, mean ± SE over the
  replicas. The charges are the simulation's: scaled ones when charge scaling is on, and the report says so.
- **A box without charged molecules is refused.**

**The ion parameter file.** Each species lists every number its paper gives: element, type label, position (Å),
charge, σ (Å) and ε, with the source and the force field whose conventions the set follows. MolForge converts
units only and refuses a file whose charges do not add up, whose types repeat with different values, or whose
polyatomic species is not rigid (the format has no bonded terms):

```toml
forcefield = "oplsaa"          # its mixing rule, 1-4 scaling and styles; top-level keys come before [source]
energy_unit = "kJ/mol"         # or kcal/mol; lengths in Å

[source]
citation = "Canongia Lopes, Deschamps, Pádua, J. Phys. Chem. B 108, 2038 (2004)"
doi = "10.1021/jp0362133"
tables = "Table 2 (P-F 1.560 Å, bold) and Table 4"

[[species]]
name = "PF6-"
charge = -1
rigid = true
atoms = [
  ["P", "P_PF6", 0.0, 0.0, 0.0, 1.34, 3.7400, 0.8368],
  ["F", "F_PF6", 1.560, 0.0, 0.0, -0.39, 3.1181, 0.2552],
  # ... the other five F on ±x, ±y, ±z
]
```

Use a species as `--species "lipf6.mfparams.toml#PF6-:47"` (`molforge slice`). A rigid species is integrated by
`fix rigid/small` in every stage, beside the usual fix on the other atoms (`npt … dilate all` under pressure); a
minimisation holds its atoms. A stage that rescales the box between two fixes (the transport job's step to the mean
volume) scales a rigid ion with it, by about 0.1 % in length. **--ion-charge-scaling 0.8** multiplies the ions'
charges (opt-in, never a default); every run's parameter file states it (`MOLFORGE_CHARGE_SCALING`), and so does
the conductivity report. With OPLS-AA, a solvent whose type charges do not sum to an integer (EMC, typed as an
ester) takes RESP charges with **--non-native-charges**, labelled.

Reference: `ionic_conductivity` (`sigma_mS_cm`, `T_K`, `source`; optionally `sigma_u`): the report gives σ's difference from it in % and its z.

### Shear viscosity

The viscosity from equilibrium fluctuations of the pressure tensor, by the time-decomposition method (Zhang, Otani
and Maginn 2015; ADR-0033):
- **The jobs:** the self-diffusion job's start and fixed-volume NVT, writing the five shear components of the
  pressure tensor (P_xy, P_xz, P_yz, (P_xx − P_yy)/2, (P_yy − P_zz)/2) every **shear_every** steps (2) to
  `shear.dat`. **30 replicas** by default (the panel's **replicas** starts at 30 for this protocol), each an
  independent start with its own seed. Each settles its own density, for 0.5–2 ns.
- **Per run:** the components' autocorrelation, averaged over the five, and its running Green–Kubo integral η(t) =
  V / (k_B T) ∫₀ᵗ C dt′ up to **t_max_ps** (100 ps). The plain Green–Kubo value of each run, read at **gk_cut_ps**
  (20 ps), is reported beside the method's.
- **The group:** the replicas' mean η(t) and standard deviation σ(t); σ fitted as A·t^b; the cut where σ reaches
  **cut_fraction** (40 %) of the mean; a double exponential fitted to the mean up to the cut, weighted by 1/t^b; η is
  its long-time limit. The SE comes from refitting resampled sets of replicas (200 bootstrap fits).
- **Few replicas:** with fewer than 10 the report warns; with one, only the Green–Kubo value is given, without an SE.
- **Cost:** for ethanol (4,500 atoms, about 60 ns/day on one A100), 30 × 2 ns of production is about a GPU-day,
  plus the settles.

Reference: `viscosity` (`eta_mPa_s`, `T_K`, `source`; optionally `eta_u`). Measured viscosities of five of the
benchmark liquids at 298.15 K, and self-diffusion coefficients of four (methanol, ethanol, acetone, ethyl acetate),
are collected in MolForge with their sources, and are used only once they have been checked; until then the
project's own reference is used.

### Thermal conductivity

How well the box conducts heat (ADR-0034):
- **The jobs:** the box settled under NPT, its volume averaged and fixed.
  - **Reverse NEMD (default, any system):** the box repeated **n_z** (3) times along z, then Müller-Plathe's
    velocity swaps between a cold and a hot slab, every **swap_every** steps (1500). The first **steady_ps** (1 ns)
    let the temperature profile settle; the next **prod_ns** (2 ns) are averaged.
  - **Green–Kubo (`route` = green_kubo, liquids only):** NVE for **prod_ns** with the heat flux written every
    **heatflux_every** steps.
- **The result (reverse NEMD):**
  - the flux J = (dE/dt) / 2A from the swapped energy, since it leaves the swap slab both ways;
  - the gradient as the mean of the two halves' fitted slopes, leaving out **exclude_bins** (1) slabs beside each
    swap slab;
  - κ = J / |dT/dz| in W/(m·K), with the SE of four time blocks per run, and mean ± SE over the replicas.
- **The result (Green–Kubo):** the running integral of the heat flux's autocorrelation, read at **gk_cut_ps** (10 ps).
  This LAMMPS's PPPM has no centroid form, so the k-space part of the flux uses the ordinary per-atom stress. It is
  labelled.
- **Checks:**
  - **ΔT between the swap slabs** must be within 5–20 K. A larger ΔT is non-linear response, and a smaller one is
    lost in the noise. ΔT goes as 1/**swap_every**.
  - **Symmetry:** the two halves' gradients must agree within **asym_tol** (20 %).
  - **Box length:** the length is reported and not extrapolated.
- **Labelled classical:** every vibrational mode carries its full k_B T, so a polymer's κ includes vibrations that
  are frozen at room temperature.

Reference: `thermal_conductivity` (`kappa_W_mK`, `T_K`, `source`).

### Dielectric constant

The static dielectric constant of the model, from its dipole fluctuations (ADR-0034):
- **The job:** the box settled, its volume averaged and fixed, then NVT for **prod_ns** (5 ns), writing the box's
  total dipole every **dipole_fs** (10 fs). ε converges over nanoseconds in a polar liquid.
- **The result:** ε = 1 + (⟨M²⟩ − ⟨M⟩²) / (3 ε₀ V k_B T), with Ewald sums and conducting boundaries (Neumann 1983).
  The SE comes from four time blocks per run, and the group gives mean ± SE over the replicas.
- **Convergence:** the running ε is kept and plotted. The run's two halves must agree within **half_tol** (20 %) of
  ε − 1.
- **No electronic polarisation:** a fixed-charge model lacks about ε∞ − 1 (about 1 for organic liquids). MolForge adds
  no ε∞ of its own. Give a refractive index with its source (**n_refractive**, **n_source**, in the analysis) and
  ε + (n² − 1) is reported beside the model's ε, labelled.
- **Refused:**
  - a box with ions, since its dipole grows with the ions' displacement;
  - a crosslinked network below its Tg, since its dipoles barely reorient within a run. **allow_glass** = 1 runs it
    anyway, and the result is labelled not converged.

Reference: `dielectric_constant` (`epsilon`, `T_K`, `source`). It is compared with the corrected ε when there is
one, else with the model's, and the comparison says which.

### Surface tension

The surface tension of a liquid, from a slab with two free surfaces (ADR-0034):
- **The job:** the box settled under NPT, repeated along z until the slab is at least **min_thickness** (45 Å) thick.
  Vacuum is added on each side (**vacuum** 1: the box ends up twice the slab's height). Then NVT: **equil_ps**
  (500 ps) to settle, **prod_ns** (2 ns) averaged.
- **Dispersion:** Ewald-summed dispersion (`pppm/disp`) by default. **pppm_disp** = 0 uses the plain cutoff without
  the tail correction. That misses the long-range dispersion, so γ comes out too low, and the result is labelled.
- **The result:** γ = (L_z / 2) ⟨P_zz − (P_xx + P_yy) / 2⟩ (Kirkwood and Buff 1949) in mN/m, with the SE from ten
  batches per run, and mean ± SE over the replicas.
- **The density profile** is re-centred on the slab in every block, because a slab drifts. From it come the bulk
  density of the middle half, the vapour's density, the slab's thickness, and each interface's 10–90 width.
- **Checks:**
  - the slab is at least 4 nm thick;
  - the middle is flat within **flat_tol** (3 %), so it reached the bulk;
  - the vapour holds under **vapour_tol** (1 %) of the bulk density;
  - the middle's density is within **npt_tol** (2 %) of the same liquid's NPT density. A slab that lost its
    long-range cohesion swells.
- **A crosslinked network is refused.**

Reference: `surface_tension` (`gamma_mN_m`, `T_K`, `source`).

### Creep

The strain of a network under a constant tensile stress, and how much comes back after unloading (ADR-0040):
- **The stresses:**
  - **stress_fractions** (0.3, 0.6) of the network's yield stress. The yield comes from the project's newest
    tensile test (its mean over the networks, with the rate stated) or from a reference value with its source.
    Without one, the export is refused.
  - **stresses_MPa** gives them directly instead; a stress above a known yield is a warning.
- **The jobs, per network, all restored from one state equilibrated in NPT at T:**
  - **The reference hold:** unloaded, as long as a hold and its recovery. It measures the strain a young glass
    drifts by when nothing is applied (ageing), which is taken off the loaded strain at the same step.
  - **For each stress:** the barostat's x target is set to P − σ (the sides stay at P) over **ramp_ps** (10 ps). It is
    held for **hold_ns** (5 ns), then unloaded and left to recover for **recover_ns** (2.5 ns).
  - Checkpoints every **ckpt_ns** (1 ns), so a hold that outlasts the wall time continues with `continue.sh`
    (**Checkpoints**, above).
  - **exchange** = 1 adds an exchange-on job for a vitrimer. Both jobs then use the same (Berendsen) barostat.
- **The result, per stress:**
  - **the paired strain:** the loaded strain minus the reference's;
  - **the elastic strain ε₀:** its mean **elastic_from_ps**–**elastic_to_ps** (5–25 ps) after the ramp;
  - **the creep strain** at the end of the hold: the mean over the last **end_window_ns** (0.5 ns), minus ε₀;
  - **the creep compliance** Δε/σ, and **the creep rate** over the last half of the hold;
  - after unloading, **the residual strain** and **the recovered fraction**.
- **Fits, inside the hold only:** Findley's power law ε₀ + A tⁿ and the Burgers four-element model. Both are fitted
  on bins spaced evenly in log time, from the start of the elastic window, and are labelled "not for extrapolation".
  A fit whose parameters are not each at least 2 SE, or that sits at a bound, is left out of the values with a
  warning; the strain curve is still shown.
- **Checks:**
  - **creep resolved:** the creep strain is at least 2 SE;
  - **stress held:** the mean σ_xx over each hold is within 5 % or 2 SE of its target;
  - **linearity:** the stresses' compliances agree within 2 SE;
  - **σ/ε₀ against the project's Young's modulus:** a lower value means fast creep is already inside ε₀;
  - **the reference's drift;**
  - **recovery:** under half recovered is reported as "mostly permanent": the network flowed rather than crept;
  - **the time scale:** an MD hold reaches about 10⁻⁸ s, 11 to 15 decades short of a laboratory test, and a stress
    that creeps measurably in nanoseconds is near yield.

| Setting | Default | |
|---|---|---|
| **stress_fractions** or **stresses_MPa** | 0.3, 0.6 of the yield | |
| **hold_ns**, **recover_ns** | 5 ns, 2.5 ns | |
| **ramp_ps** | 10 ps | the stress put on and taken off |
| **T**, **P** | 300 K, 1 atm | |
| **exchange** | 0 | 1 = also the exchange-on job |

Reference: `yield_stress` (`yield_MPa`, `source`, optionally `strain_rate_per_s`), used when the project has no
tensile test.

### Thermal degradation (ReaxFF)

Bond breaking and the products of heating, with a ReaxFF force field (ADR-0052). Build and equilibrate the box with
its classical force field first (a cured network: GAFF2 and the crosslinker), then give it the published `ffield`:
**Force Field › Potential** (the Potential Manager imports it), or `molforge potential-assign`. Each job minimises
with ReaxFF, equilibrates at `T_start` (NPT at `equil_P`, 110 ps at 0 atm by default; NVT at the box's density with
`equil_P` below 0), then heats while `fix reaxff/species` writes the molecules every `species_ps` (bond-order cutoff
0.3, bond orders averaged over the last 5 fs) into `species.out` and the temperature into `pyro_temp.dat`. Time step 0.25 fs.

| Mode | Jobs | Gives |
|---|---|---|
| `ramp` (default) | one: `T_start` → `T_end` at `rate` K/ps (300 → 3,000 K at 10 K/ps), optional `end_hold_ps` | products against the programmed T, when each first appears, T at 95 % and 50 % residual mass |
| `isothermal` | one per temperature of `T_iso` (1,400–2,100 K by 100 K): velocities drawn at it (or `heat_ps` of heating), then `iso_ps` (500 ps) | the first stage's rate constant k per temperature, Ea and A |

`thermostat`: `nh` (Nosé–Hoover, 25 fs) or `qtb`, the quantum thermal bath (LAMMPS's QTB package: `fix qtb` with
damping 200 fs, cutoff 0.6 fs⁻¹, 100 bins), for isothermal holds. The isothermal defaults are those of Li et al. 2021
(*Comput. Theor. Chem.* 1200, 113240), whose activation energy used the quantum bath.

On a cluster, the run needs a LAMMPS with REAXFF and QEQ (and QTB for `qtb`); `molforge cluster env-build` can
include them. Choose that environment in the panel's **LAMMPS** field, or with `--env` on `molforge property
export`. The speed pilot (`--speed-pilot`)
holds 6 ps at the hottest temperature, with the same timestep and thermostat as the production runs.

The analysis follows Li et al.: molecule counts as inorganic, C1, C2, C3 and C4+; the carbons in the largest cluster
and the mean carbons of the C4+ species; the residual mass β, the mass in molecules with at least
`volatile_below_C` carbons (fewer is gas; 6 by default). For holds, the replicas' curves are averaged per
temperature; the first stage ends at t_m, the minimum of the C4+ mean (or the run's end when it is not reached, a
check in the report); k is the rate of dβ/dt = −k[β − β(t_m)] that best correlates with β up to t_m; Ea comes from k
up to `arrhenius_T_max` (2,100 K). Each replica's own k gives the spread. These are accelerated simulation values;
every result names its rate or temperatures. ReaxFF runs are costed at their own measured speed (`reaxff` in the
speed registry), so the first export offers a pilot.

Reference: `reaxff_pyrolysis` (`Ea_kJ_mol`, `source`): the report gives Ea's difference from it in %.

### Reference values

Some checks compare with a value that MolForge cannot compute: a Tg for the temperature gate when the project has
no Tg scan, a rubbery modulus, Arrhenius parameters for mapping simulated time to real time. They live in
`system/references.json`, and each must give its source. A value without one is refused.

## 7.9 Files

```
protocol/
  in.<name>                              the system's protocol
  property/<protocol>/in.<job>           a property protocol job you edited
system/
  references.json                        reference values with their sources
```

When a job starts, its exact input files are copied into the job's own folder and committed to the project's git
history (Chapter 8). Editing the protocol afterwards never changes what a finished job ran.

## 7.10 In the window and on the command line

| In the window | On the command line |
|---|---|
| **Create Density Protocol** for a packed box | `molforge slice mybox --smiles CCO --no-run` (writes the box, the force field and the default protocol) |
| **Long-range dispersion** | `molforge slice … --dispersion pppm/disp` (`auto`, `tail`, `cut`, `pppm/disp`, `switched`) |
| Edit the script, the inspector | any text editor on `protocol/in.<name>`: MolForge reads it back |
| **Validate Protocol** | `lmp -in in.ethanol -skiprun` in the project's folder with the data and parameter files (LAMMPS's own flag); `molforge run` does the same dry run before it starts |
| **Run** (Jobs page) | `molforge run myproject` |
| **Property protocol**, its settings | `molforge property list` (every protocol's settings and defaults); `--set key=value` on the commands below |
| Preflight: **Feasibility** | `molforge property check myproject tg_scan` |
| **Run Smoke Test** | `molforge property smoke myproject tg_scan` |
| **Run Locally** | `molforge property run myproject tg_scan --replicas 3` |
| **cluster**, **allocation**, **Export Bundles** | `molforge property export myproject tg_scan --cluster mycluster --account hpc_alloc_A` |
| **Skip the smoke test** with a reason | `--skip-smoke "the reason"` |
| a job's script edited under **Job:** | edit `protocol/property/<protocol>/in.<job>`: the commands above use it and say so |
| **Replica networks**, **Gas phase** | the window only |

[Chapter 11](11-command-line.md) lists every option.
