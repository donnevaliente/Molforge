# ADR-0050: UMA (fairchem) for MD and for collecting fine-tuning frames

**Status:** Proposed 2026-12-18; decisions 1–4 answered the same day, ⚑ a–c on 2026-12-19 (*Answers*); ⚑ d open.
First use of MolForge in a research project: fine-tuning a UMA model. MolForge's part is the MD and the frames
for the fine-tune; the labelling and the fine-tuning itself may run outside MolForge (user, 2026-12-18).

## Context

**UMA** (Universal Models for Atoms; Wood et al., arXiv:2506.23971) is FAIR Chemistry's family of MLIPs trained
on OMol25, OMat24, OC20, ODAC and OMC. One network serves several *tasks* (`omol`, `omat`, `oc20`, `odac`, `omc`):
the task selects the training domain's DFT level and reference energies. The `omol` task (OMol25: ωB97M-V/def2-TZVPD
in ORCA 6) takes the system's total charge and spin multiplicity as inputs.

**Licences.** fairchem-core is MIT. The weights are gated on Hugging Face under the FAIR Chemistry License v1
(acceptance and contact details required; the terms pass to anyone the files are given to; published work must
acknowledge their use); a fine-tune is distributed under the same licence. fairchem's LAMMPS integration,
`fairchem-lammps`, is GPL-2.0 ("as is required by any code that uses LAMMPS"). MolForge therefore never imports
`fairchem.lammps`: it writes inputs and job scripts, and the cluster runs `lmp_fc`, as it runs LAMMPS itself.

**How `lmp_fc` works** (read from `packages/fairchem-lammps/src/fairchem/lammps/lammps_fc.py` and
`lammps_fc_config.yaml`, fairchem main at c08e91316ec1, 2026-12-16; docs `docs/core/common_tasks/lammps.md`):

| Point | What the code does | Consequence for MolForge |
|---|---|---|
| Force route | adds `fix ext_fc all external pf/callback 1 1`; the callback calls the predictor (ASE-free `AtomicData`) | LAMMPS needs only its Python module and `fix external`, both in the `python-cpu` build MolForge already makes (ADR-0049) |
| One run | every line starting with `run` is taken out, the rest of the script runs first, then all the `run` lines | a multi-stage protocol in one input would apply every stage's fixes before any run: stages must be separate inputs |
| Elements | from each type's mass, nearest ASE mass within 0.1 u, else an error | data files must carry true masses (no hydrogen-mass repartitioning) |
| Units | `metal` only (eV, Å, ps) | stage inputs are written in metal units |
| Other forces | `pair_style`, `bond_style`, … only warned about, and added to UMA's | stage inputs carry no force-field styles |
| Log | LAMMPS starts with `-log none -echo screen` | each stage input names its own `log` file |
| Charge, spin | config keys, defaults `charge: 0`, `spin: 1` (multiplicity; 0 for non-`omol` tasks) | written explicitly per system |
| Model | `pretrained_checkpoint_path_from_name(model_name)` in the packaged config, or any config given with `-cp`/`-cn` | MolForge writes its own config naming a local checkpoint (the docs warn against configs from untrusted sources: Hydra instantiates `_target_`) |
| Precision | `tf32: True` in the packaged inference settings | ⚑ c |
| NPT | with `box_change` the callback asserts a stress and says to set `predict_untrained_stress` for the task | ⚑ b: the `omol` task's stress is probably untrained |
| Errors | none caught in the callback (fairchem issue #2384: a CUDA out-of-memory error leaves LAMMPS integrating with stale or zero forces, exit status 0) | the job treats a Python traceback in `lmp_fc`'s output as a failed stage |
| Wall time | the docs: MLIPs at 10s–100s of ms per step; multi-GPU through `ParallelMLIPPredictUnit` (needs Ray) | SUs projected from a measured pilot, never from the docs |

The conda-forge `lammps` package the docs recommend needs glibc ≥ 2.38, which the cluster's nodes do not have
(seen 2026-12-17 for ADR-0049). The `python-cpu` build route compiles LAMMPS with its Python module instead.

**What MolForge has.** MACE in the Potential Manager with a local ASE route (ADR-0017, Step 5); GPU job bundles
with per-seed fine-tune jobs (`potentials/finetune.py`, MACE only: it refuses charged and open-shell frames);
ORCA labelling of regions cut from MD frames (`qm/labelling.py`, `qm/region.py`: sp3 C–C cuts with H links,
neutral regions kept by default); network, Packmol and replica builders; Analyze takes bonds from the data file
plus the bond/react event log or bond dumps (`analysis/pipeline/sources.py`) and has no bonds of its own for a
run without a topology.

## Decision (proposed)

**Part A: UMA MD end to end** (built first; user, 2026-12-18).

1. **Cluster environment** — build route `fairchem`: the `python-cpu` LAMMPS (shared library, Python module,
   `fix external`, no MPI) plus GPU torch, `fairchem-core` and `fairchem-lammps` from PyPI, versions pinned and
   recorded. The probe runs on a GPU node and checks that `lmp_fc --help` starts, that torch sees the GPU, and the
   installed fairchem versions. No weights in the kit.
   *Built 2026-12-18* (`buildenv.FAIRCHEM`, read on PyPI and download.pytorch.org that day): Python 3.12,
   torch 2.13.0 for CUDA 13.0 (fairchem-core asks for torch ~= 2.13.0; CUDA 13.0 is the CUDA of the ML-IAP build
   validated on the cluster's A100s), fairchem-core 2.27.0 (2026-12-17), fairchem-lammps 0.4.0 (2026-02-17, the
   newest on PyPI). Its own environment, because fairchem-core needs numpy < 2.5 and the NCMC environment has
   numpy 2.5. Instead of `lmp_fc --help` (in 0.4.0 a Hydra help), the probe checks, without weights, that
   `lmp_fc` is on PATH and that `load_predict_unit`, `InferenceSettings` and `run_lammps_with_fairchem` take the
   arguments `lmp_fc` and MolForge's config pass (`envprobe.fairchem_problems`).
   The released 0.4.0 matches the code read on main for everything in the table above, except that its config
   still defaults `spin: 0` (issue #2242): MolForge's jobs always give task, charge and spin.
   *Probed on the cluster 2026-12-19* (an A100-PCIE-40GB node, driver 590.44): torch 2.13.0+cu130 sees the GPU,
   fairchem-core 2.27.0 and fairchem-lammps 0.4.0 installed, `lmp_fc` on PATH, the three calls take MolForge's
   arguments, the LAMMPS library (30 Sep 2026 update 1) starts with `fix external`, and the environment's own
   libstdc++ is the one loaded. The first probe had found the system's old libstdc++ loaded through torch's
   wheels; the environment now puts its lib folder first when activated (conda activation scripts).
2. **UMA in the Potential Manager** — a `uma` kind: a local checkpoint file the user imports (never downloaded by
   MolForge), its licence recorded as the FAIR Chemistry License v1, the task, and per-system charge and spin.
   Local route through fairchem-core's ASE calculator (MIT) for single points, relaxations and short MD on this
   PC, as for MACE.
   *Built 2026-12-19*: the kind is `fairchem` (`kinds.Fairchem`), since UMA, eSEN and AllScAIP checkpoints are all
   read and run the same way; a `.pt` file is taken for one. Its record keeps, per task, the properties trained (the
   checkpoint's task config) and served (the predictor's, with fairchem's untrained additions). The local
   environment (`bootstrap_tools.py fairchem`: torch 2.13.0+cu130 and fairchem-core 2.27.0, the cluster kit's
   versions) runs fairchem's ASE calculator in its `single_point` mode (FP32, no TF32; `single_point_fp64` for
   float64): the MD modes need UMA Nitro and TF32 (⚑ c). The run takes the task, charge and spin, defaults `omol`
   (when present), 0 and 1, and refuses a pressure or cell run on an untrained stress until ⚑ b is answered.
   The licence is asked at import (the file does not state it). Test without UMA's gated weights: a tiny random
   checkpoint of the same family (`scripts/make_tiny_fairchem_checkpoint.py`); MolForge's single point equals
   fairchem's own calculator to 1e-6 eV and eV/Å (`tests/test_fairchem.py`). *A2 gate passed 2026-12-20* on
   UMA-S 1.2.1, task omol: MolForge's ASE run against fairchem's `FAIRChemCalculator` on water, ethanol, OH⁻, OH•
   and acetate agrees to 2.8e-7 eV in energy and 2.4e-6 eV/Å in force (CPU and CUDA). OH⁻ lies 1.73 eV below OH•
   (measured electron affinity of OH about 1.83 eV), so charge and spin reach the model.
3. **Chained stages in one job** — a protocol with a UMA potential is written as one metal-units input per stage,
   each with its own `log`, the state passed by `write_restart` / `read_restart`; one cluster job runs them in
   order with `lmp_fc` and MolForge's own config (checkpoint, task, charge, spin, device). A stage whose output
   holds a Python traceback, or whose thermo shows a potential energy that stops changing, fails the job.
   The results read back as one run (stages concatenated), so the property modules see the usual layout.
   *Built 2026-12-19* (`potentials/fc_chain.py`, `potentials/fc_run.py`), from fairchem-lammps 0.4.0 as released
   (the PyPI wheel read that day). What `lmp_fc` does decides the layout: it runs every line of its input that does
   not start with `run` first, then adds `fix ext_fc all external pf/callback 1 1`, then runs the `run` lines. So
   each stage is its own input with exactly one `run` and nothing after it; the state is written by the run itself
   (`run N every N "write_restart restart.sK"`, and `write_data final.data nocoeff` on the last stage), and the next
   stage starts with `read_restart`. A minimisation cannot run under `lmp_fc` (no `run` line), so a `minimize`
   stage before the MD runs through the local route's ASE worker (FIRE, LAMMPS's force tolerance converted to
   eV/Å) on the cluster, in the same environment, and hands its structure to the first MD stage. The fix's energy
   is not added to LAMMPS's `pe` (no `fix_modify energy yes`), so each stage reports
   `v_fc_pe = f_ext_fc` and `ke + v_fc_pe` under the usual column names `PotEng` and `TotEng`; pressure is printed
   only in NPT, the one case where `lmp_fc` sets the virial (on a box that changes). NPT is refused unless the
   task's stress was trained (⚑ b). `lmp_fc` takes the elements from the masses (0.1 u), so a system whose type
   mass differs from its element's by more than 0.05 u is refused before export. The driver (`fc_run.py`, standard
   library only) runs the steps in order, writes `fc_chain_result.json` after each, and fails the job on a Python
   traceback, a missing log or restart, no thermo rows, a non-finite potential energy, or one that stays the same
   over three or more rows; the stage logs are joined into `log.lammps` for the usual readers. MolForge writes the
   Hydra config itself (checkpoint, task, charge, spin, device, InferenceSettings for FP32 or TF32) with only the
   arguments the probe checks (`envprobe.fairchem_problems`); fairchem-lammps (GPL-2.0) is run as a program, never
   imported. Export: Jobs › Export Bundle asks for the task, charge, spin and precision (FP32 by default, ⚑ c);
   `molforge bundle --fc-task --fc-charge --fc-spin --fc-precision --fc-execution-mode` does the same. A fairchem
   job needs one GPU and has no SU estimate until a pilot on the cluster has been timed. Local runs of such a
   protocol are refused with a pointer to Run with ML Potential Here (ASE).
   Tested on this PC (`tests/test_fairchem.py`, slow) with the tiny checkpoint, LAMMPS 29 Aug 2024's library and
   fairchem-lammps 0.4.0 installed in the local fairchem environment for tests only: an ASE minimisation then two
   NVT stages; the first MD stage starts at the minimised energy (0.79006194 against 0.79006209 eV), the second
   continues the first, and an NVE trial kept TotEng to 4e-4 eV over 20 steps. On Windows fairchem's automatic
   GPU mode needs Triton, which Windows lacks, so the local test runs `execution_mode: general`.
   *One checkpoint copy per cluster* (user, 2026-12-19): the checkpoint is not put in the bundle. Jobs read
   `<job area>/checkpoints/<sha256>.pt` and the driver checks its sha256 before the first step (exit 69, with the
   upload command, when it is missing or different). `molforge submit-bundle` (and Submit in the window) uploads it
   from this PC's Potential Manager the first time, under a temporary name then renamed, skipping it when a file of
   the same size is there; `molforge cluster upload-checkpoint CLUSTER POTENTIAL` does the same on its own, and the
   bundle's README gives the scp lines for a bundle uploaded by hand.
4. **Bonds in Analyze from distances** — for a run without a topology, bonds per frame from covalent radii with a
   tolerance (the method and radii sourced in the build), labelled as perceived. Clusters, fragments and
   reaction counting then work on UMA runs.
   *Built 2026-12-20* (`analysis/pipeline/modifiers/bonding.py`). **Bonds from Distances**: Open Babel's rule
   (`OBMol::ConnectTheDots`, src/mol.cpp read on master 9be528bcdb31): bonded when 0.4 Å ≤ d ≤ r_i + r_j + 0.45 Å,
   minimum image in a periodic cell; radii from Cordero et al., Dalton Trans. 2008 (21), 2832 (`ase.data`, the
   table Open Babel's elementtable.h cites; checked at Crossref). Open Babel's later valence prune (the longest
   bonds of an over-valent atom removed) is left out on purpose: in a reactive run an over-coordinated atom is
   information. The frame's bonds become `perceived (distance)`, and when it had topology bonds the attributes
   `bonds matching / extra / missing` compare them. **Molecules by Formula** (whole trajectory): bonded clusters
   by Hill formula per frame (the most frequent `top` as columns, the rest as `other`), and a `changes` table of
   molecules formed and lost between frames analysed. Clusters (by bonds) and the network modifiers use the
   perceived bonds unchanged.
   *Gate passed 2026-12-20*: perceived bonds against the data-file topology in every frame of four GAFF2 runs:
   P(S-co-nBA) (21 frames, 758 atoms, 772 bonds), EC/DMC (101 frames, 2,200 atoms, 2,100 bonds), MMA (101 frames,
   3,000 atoms, 2,800 bonds) and PEO (201 frames, 1,490 atoms, 1,480 bonds): 808,592 bonds matched, 0 extra,
   0 missing.
5. **Frames for the fine-tune** — frame sampling from UMA runs (evenly spaced, fixed seed, by the user's
   selection rules), exported as extended XYZ with each frame's charge and spin in its info line, the keys
   fairchem reads, and the run, step and potential that made it.
   *Built 2026-12-20* (`analysis/pipeline/frames_out.py`; the user asked for settable rules, since the project's
   frame rules are not fixed yet): **Export Frames…** in Analyze and `molforge frames`. Rules: `count` (N evenly
   spaced), `every` (every Nth), `random` (N, seeded), on a frame window. Whole frames only; regions and capped
   clusters belong to Part B. The info keys `charge` and `spin` are those fairchem-core 2.27.0 reads
   (`AtomicData.from_ase`, read in the local environment); also `molforge_run`, `molforge_frame`, `molforge_step`,
   `time_ps`, `molforge_task`, `molforge_potential` and its sha256. Charge, spin and task come from the run's
   `fc_chain.json` when present, else from the person, else 0 and 1 recorded as defaults; the `.json` record
   beside the file says which. No energies or forces are written.

**Validation gates** — A1–A3: the same structure's energy and forces from the local ASE route and from `lmp_fc`
on the cluster agree to the model's precision; a short NVE run conserves energy. A4: bonds perceived on a
GAFF2 run's frames equal its topology.

*Gate runs 2026-12-20.* A local `lmp_fc` chain with UMA-S 1.2.1 (128 waters, 384 atoms, 0.99705 g/cm³ at 298.15 K,
IAPWS-95; minimise, NVT, NVE; GPU, FP32, fairchem's `general` mode because Triton is not on Windows) ran end to end:
the NVT starts at the minimisation's energy, at about 4–5 s per step on this PC's laptop GPU. That run printed
TotEng to 0.01 eV, too coarse for a drift, so the chain now prints thermo to 1e-6 eV. The gate proper runs on the
cluster as two bundles from the same project (FP32 and TF32): minimise, 2 ps NVT, 5 ps NVE at 0.5 fs. It reports the
hand-off energy (ASE minimisation to `lmp_fc`), the NVE drift per atom in each precision (`molforge nve-drift`), and
the time per step at 384 atoms, which sizes the A6 pilot. An NVE stage was added to the protocol stages for it.

*Gate results 2026-12-20* (one A100-PCIE-40GB, 16 cores, `hpc_alloc_B`; fairchem's automatic GPU mode):

| | FP32 | TF32 |
|---|---|---|
| ASE minimisation (300 FIRE steps, not converged) | −266289.676513 eV, fmax 0.114 eV/Å, 200 s | −266289.676501 eV, fmax 0.113 eV/Å, 199 s |
| first `lmp_fc` energy (same structure) | −266289.676510 eV (3 µeV from ASE) | −266289.682777 eV (6.3 meV, 0.016 meV/atom, below FP32) |
| NVT speed | 9.9 steps/s (0.43 ns/day at 0.5 fs) | 20.6 steps/s (0.89 ns/day) |
| NVE speed | — | 20.9 steps/s (0.90 ns/day) |
| NVE drift, 0–1.5 ps | +0.002 meV/atom/ps, fluctuation 0.015 meV/atom | +0.024 meV/atom/ps, fluctuation 0.016 meV/atom |
| NVE drift, 0–5 ps | job still running when copied back | −0.013 meV/atom/ps, fluctuation 0.024 meV/atom; net −0.048 meV/atom |

The kinetic energy fluctuates by 1.34–1.36 meV/atom RMS, so the total energy's fluctuation is 1–2 % of it in both
precisions. TF32's drift changes sign between the 1.5 ps and 5 ps windows: at 5 ps the slope is not resolved, only
bounded (|drift| ≲ 0.02 meV/atom/ps). TF32 runs 2.1 times faster. The hand-off from ASE to `lmp_fc` is exact in
FP32 (the TF32 offset is the precision's own, constant). Fixed on the way: fairchem stages were left out of the
speed registry (shorter than the 20,000-step MD minimum, and recorded on 16 processes while looked up on 1), and their
SU projection charged core hours; they are now recorded as `fairchem-fp32` / `fairchem-tf32` on one process from
1,000 steps, and priced at the profile's SU per GPU hour.

*Answers 2026-12-20.* (1) TF32 for production waits for a 50 ps TF32 NVE run that resolves the drift (the same
gate protocol with a 50 ps NVE), beside the FP32 job's full 5 ps. (2) The GPU rate of 64 SU per GPU hour on the
`gpu` partition is right (user). (3) A6 starts with a size-scaling pilot on water: TF32 NVT, 1,000 steps at 0.5 fs,
on supercells of the TF32 gate's equilibrated box (no minimisation needed): 2×2×1, 2×2×4, 2×4×4 and 4×4×4, that is
1,536, 6,144, 12,288 and 24,576 atoms, one A100 each. It gives ns/day against atom count for the proposal and shows
whether 24,576 atoms fit on one A100-40GB; the project's own systems are timed when the user has them.

*Results 2026-12-21.* **TF32 for production: the condition is met.** The 50 ps TF32 NVE run (job 20261220-024825,
384 atoms, 0.5 fs) drifts −0.0003 meV/atom/ps (−0.0004 leaving out the first 0.5 ps; net −0.016 meV/atom over the
50 ps), with a fluctuation of 0.034 meV/atom about the line, 2.6 % of the kinetic energy's (1.33 meV/atom). The FP32
job's full 5 ps: −0.0015 meV/atom/ps, fluctuation 0.016 meV/atom. The earlier 5 ps TF32 slope (−0.013) was noise
over too short a window. Exported fairchem runs now default to TF32; FP32 stays for validation runs.

**A6 scaling pilot, first set.** 1,536 atoms ran at 6.53 steps/s, 0.282 ns/day at 0.5 fs (10.0 katom-step/s, against
7.9 at 384 atoms). 6,144, 12,288 and 24,576 atoms ran out of GPU memory at the first force call (CUDA out of memory
on the A100-40GB; 36.9 GiB allocated by PyTorch at 6,144 atoms). MolForge failed the stages, as it should: each step
raised in the force callback, so LAMMPS ran on stale forces. Cause: MolForge had turned off fairchem's activation
checkpointing (fairchem's default, which its documentation says "will dramatically decrease the memory footprint
especially for large number of atoms (i.e. 10k+) at a slight cost to inference speed"), following fairchem's fast MD
presets. It is now a run option (`--fc-activation-checkpointing`, **Save GPU memory** in the lmp_fc dialog), off by
default, recorded in the job and in the speed registry as `fairchem-<precision>-ckpt`, and a stage that runs out of
memory says so and names the option. Second set exported 2026-12-21, all four sizes with activation checkpointing
(1,536 again, to measure its speed cost where both fit).

**A6 scaling pilot, second set (run 2026-12-21, read the same day).** All four sizes ran 1,000 steps of TF32 NVT at
0.5 fs with activation checkpointing on one A100-PCIE-40GB each. The temperature stayed at 293–304 K in all four.

| Atoms | Steps/s | ns/day | katom-step/s | Wall time |
|---|---|---|---|---|
| 1,536 | 1.887 | 0.082 | 2.90 | 9 min |
| 6,144 | 0.476 | 0.021 | 2.93 | 35 min |
| 12,288 | 0.238 | 0.010 | 2.92 | 70 min |
| 24,576 | 0.117 | 0.005 | 2.87 | 143 min |

With checkpointing the throughput is flat, about 2.9 katom-step/s from 1,536 to 24,576 atoms: the cost grows in
proportion to the atom count, and 24,576 atoms fit in 40 GB. At 1,536 atoms checkpointing costs a factor of 3.5
(2.90 against 10.0 katom-step/s without it), far more than fairchem's "slight cost". At 64 SU per GPU-hour, 1 ns
costs about 1,170 GPU-hours (75,000 SU) at 6,144 atoms and 4,760 GPU-hours (305,000 SU) at 24,576 atoms. The largest
size that fits without checkpointing lies between 1,536 and 6,144 atoms and is not yet measured.

**A6 scaling pilot, third set (user's answer 2026-12-21: measure the largest box without checkpointing; run and read
2026-12-22).** TF32 NVT, 1,000 steps at 0.5 fs, no checkpointing, one A100-40GB each, water replicated 2×2×2 and
2×2×3 from the 384-atom box:

| Atoms | Steps/s | ns/day | katom-step/s | Wall time | Result |
|---|---|---|---|---|---|
| 3,072 | 3.501 | 0.151 | 10.76 | 7.3 min | ran |
| 4,608 | – | – | – | 6.5 min | out of GPU memory (37.4 GiB held by PyTorch when it asked for 0.8 GiB more) |

The rate without checkpointing holds from 1,536 to 3,072 atoms (10.0 and 10.8 katom-step/s), 3.7 times the
checkpointed rate; the limit on 40 GB lies between 3,072 and 4,608 atoms of water. 1 ns at 3,072 atoms costs about
160 GPU-hours (10,200 SU) without checkpointing and 590 GPU-hours (37,600 SU) with it. The 4,608-atom job failed as
designed: after the first out-of-memory error LAMMPS went on with stale forces (293 K → 232,000 K in 50 steps), and
the driver failed the stage on the traceback and named the cause. **Since then** activation checkpointing is
*automatic* by default: on above 3,072 atoms (`fc_chain.AUTO_CKPT_MAX_ATOMS`), decided from the data file when the
job is written and before its cost is projected; **Save GPU memory** (Automatic, Off, On) and
`--fc-activation-checkpointing/--no-fc-activation-checkpointing` still force it. The limit is for water at 1 g/cm³ on
an A100-40GB: a denser system or a smaller GPU may need it lower, and the out-of-memory message says what to do.

**Part B and C** (labels at the OMol25 level, carving with O–H caps and counterions, UMA fine-tuning, active
learning): not built now. The user will say what the project needs as it becomes concrete (2026-12-18).

## Questions ⚑

- **a. Checkpoint.** UMA-S 1.1, 1.2 or M? Undecided (user, 2026-12-18). Part A is built against fairchem's
  documented interface; the first runs use whichever checkpoint the user chooses. fairchem-core 2.27.0's list of
  pretrained models (`pretrained_models.json`) names uma-s-1p1, uma-s-1p2, uma-s-1p2p1, uma-m-1p1 and two
  uma-s-1p2p1 fine-tunes (`-ft-d4rev`, `-ft-r2scan`), plus eSEN and AllScAIP models trained on OMol25, OC25 and
  ODAC25, all loaded the same way; 2.27.0's `nitro` setting serves uma-s-1p2p1 and its fine-tunes faster on A100
  and newer GPUs.
- **b. NPT with the `omol` task.** `lmp_fc` stops at the first NPT step unless the predictor returns a stress,
  and its message points to `predict_untrained_stress` for the task. By that setting's name, and because OMol25 is
  a set of non-periodic molecules, the `omol` stress is not trained; to be confirmed from the UMA paper before
  this is settled. If so, densities from UMA-`omol` NPT would rest on an untrained quantity. Options: allow NPT with a label; NVT at a density taken from elsewhere (experiment, a GAFF2 NPT run);
  or a task with trained stress where the chemistry fits. Needs the user's choice before any NPT stage.
  *Read in fairchem-core 2.27.0 (2026-12-18):* `InferenceSettings.auto_add_default_untrained_tasks` is on by
  default, and the UMA backbone (`eSCNMDBackbone.get_default_untrained_tasks`) then adds a stress, by autograd of
  the energy, to every energy task without a trained one. So with 2.27.0 NPT with `omol` no longer stops: it runs
  on that untrained stress without a message. MolForge must therefore decide this itself (refuse, or run and
  label), not rely on `lmp_fc` stopping.
- **c. TF32.** The packaged config computes in TF32 on the GPU (`tf32: True`; fairchem-core's own default is
  `False`, and its note says TF32 "will slightly reduce accuracy compared to FP32 but will still keep energy
  conservation in most cases"). Keep it for production and use full FP32 for the
  validation gates, or FP32 throughout?
- **d. Frame selection rules** for the fine-tune (spacing, per-run counts, which atoms or regions): to be given by
  the user when the project's plan is concrete.

## Answers (2026-12-19)

5. ⚑ b, NPT with `omol`: **NVT at a given density.** UMA-`omol` protocols run NVT only, at a box density taken from
   elsewhere (experiment, or a GAFF2 NPT run of the same system), its source recorded. NPT stays allowed for tasks
   whose stress was trained (`omat`, for example). Local runs already refuse it (step A2).
6. ⚑ c, precision: **FP32 for the gates, TF32 for production.** The validation runs (ASE against `lmp_fc`, NVE
   drift) run in full FP32; production runs use TF32, recorded in every run, once an NVE check in TF32 shows energy
   is conserved.
7. ⚑ a, checkpoint: **UMA-S 1.2.1** (`uma-s-1p2p1.pt`) for the gates and the first runs; the user downloads it
   from Hugging Face after accepting the FAIR Chemistry License v1.

## Answers (2026-12-18)

1. Multi-stage protocols: chained stages in one job (recommended option).
2. Order: MD first (Part A), then data (labels, carving, fine-tuning), then active learning.
3. Weights: no checkpoint chosen yet; the project will fine-tune UMA and the user is still deciding which
   weights suit it best.
4. Carving: O–H caps, counterions kept whole and neutralising by counterions were all ticked, with the note "For
   now, I don't know but as the plan progresses and becomes more concrete, I will let you know how we can tailor
   molforge. MolForge will be mainly used for the MD and collecting frames for the finetuning." Not built now.
