# 8. Running jobs

A job is one run of a protocol: on this PC, or on a cluster through a connection MolForge makes or a job bundle you
take there yourself. This chapter covers both, then the replicas and statistics behind every reported property,
what MolForge keeps for each job, and the terminals. Chapter 1 walked through a first job each way; this chapter
gives the detail.

[8.1 The Jobs page](#81-the-jobs-page) · [8.2 On this PC](#82-on-this-pc) ·
[8.3 Replicas and statistics](#83-replicas-and-statistics) · [8.4 What a job keeps](#84-what-a-job-keeps) ·
[8.5 Clusters](#85-clusters) · [8.6 Submitting from MolForge](#86-submitting-from-molforge) ·
[8.7 Job bundles](#87-job-bundles) · [8.8 Bringing results back](#88-bringing-results-back) ·
[8.9 What it costs](#89-what-it-costs) · [8.10 Terminals and remote files](#810-terminals-and-remote-files) ·
[8.11 From the command line](#811-from-the-command-line)

## 8.1 The Jobs page

![The Jobs page: Chapter 1's jobs, one finished replica selected](img/rj-01-jobs.png)

| | Control | What it does |
|---|---|---|
| 1 | **Live plots** | Temperature and density against time: the running job's as LAMMPS writes them. With nothing running, the selected finished job's whole run. |
| 2 | **LAMMPS output** | The running job's output as it is written. With nothing running, the last 200 lines of the selected finished job's `log.lammps`. |
| 3 | **Refresh Cluster Jobs** | Asks each cluster's scheduler about your unfinished jobs now (MolForge also asks every 30 s while it is open, §8.6). Connects. |
| | **Submit Bundle** | Uploads the selected exported bundle and runs its `submit.sh`, after showing the account and SUs it holds; the same as `molforge submit-bundle`. Connects. |
| 4 | **Fetch Results** | Copies the selected cluster job's folder into `results/<job id>/` and imports it (§8.8). Connects. |
| 5 | **Fetch Finished Jobs** | The same for every job bundle whose run has ended. Connects, once per cluster. |
| 6 | **Import Results** | Reads a folder you copied back yourself. Never connects. |
| 7 | **Job history** | Every job of the project, newest first: **Job** (its ID, the folder name), **Status**, **Name**, **Where** it ran, **Input hash**, **Final density**, **Wall** time. Select a row to act on it. |
| 8 | **Remote Files** | The selected cluster job's run folder (§8.10). |
| 9 | **Run On** | **This PC** or one of your clusters; the card below shows that target's options. |
| 10 | **GPU**, **CPU (OpenMP)**, **Serial** | How LAMMPS runs on this PC (§8.2). |
| 11 | **Threads** | Cores for OpenMP (and the CPU part of a GPU run). |
| 12 | **Replicas** | Independent runs with different velocity seeds (§8.3). The line under it says why the protocol's default is what it is. |
| 13 | **Cancel Job** | Stops the running job here, or cancels the selected cluster job with the scheduler. A cancelled job keeps its files. |
| 14 | **Run Locally** | The blue button: **Run Locally** for this PC, **Submit to *cluster*** for a cluster. |

A status is one of:
- *staged*, *running*, *completed*, *failed* or *cancelled*;
- *submitted*, *pending* or *timeout* (cluster jobs);
- *exported* (a job bundle not yet back).

### The Run menu

![The Run menu](img/rj-05-run-menu.png)

| Item | Shortcut | |
|---|---|---|
| **Run Locally** | | the blue button with **This PC** chosen (Ctrl+Return presses the blue button on any page) |
| **Cancel Job** | | as (13) |
| **Run with ML Potential Here (ASE)…** | | a MACE single point, relaxation or short MD on this PC (Chapter 4, §4.13) |
| **Submit to Cluster** | Ctrl+Shift+Return | the blue button with a cluster chosen; with none chosen, the first cluster, or **Add Cluster…** |
| **Refresh Cluster Jobs** | Ctrl+R | as (3) |
| **Fetch Results**, **Fetch Finished Jobs** | | as (4) and (5) |
| **New Terminal…** | Ctrl+Shift+T | a shell on a cluster (§8.10) |
| **New Terminal on This PC** | Ctrl+Alt+T | Git Bash in the project folder (§8.10) |
| **Maximize Terminal** | Ctrl+Alt+M | the terminal takes the whole window |
| **Add Cluster…**, **Clusters…** | | §8.5 |

## 8.2 On this PC

**Run On › This PC** offers:

- **GPU**: LAMMPS's GPU package, OpenCL, mixed precision (`-sf hybrid gpu omp -pk gpu 1 -pk omp <threads>`):
  styles without a GPU version (bonded terms, most fixes) run on the CPU threads.
- **CPU (OpenMP)**: the OMP package (`-sf omp`), on **Threads** cores.
- **Serial**: plain LAMMPS, one core.

**Run Locally** (Ctrl+Return):
1. MolForge copies the inputs into a new job folder.
2. It runs the dry run (§7.7). A protocol that does not load stops here, with LAMMPS's error.
3. It starts LAMMPS. **Cancel Job** stops it; the job is then *cancelled* and its files stay.

The window stays usable while a job runs. Replicas run one after another.

**Where LAMMPS comes from:** the LAMMPS program found when MolForge started; `molforge doctor` names it with its
version, packages and accelerators. The status bar shows the version and the accelerator in use.

## 8.3 Replicas and statistics

A property you report needs an honest error bar, and one run cannot give it: GPU and OpenMP runs are not bitwise
reproducible, and a single trajectory's own fluctuations understate the uncertainty. MolForge therefore runs
**replicas**: independent runs that differ only in their starting velocities.

- **How many.** **Replicas** defaults to **3** for a protocol that measures a property (density, Tg, a modulus), and
  to 1 otherwise.
- **The seeds.** The first replica keeps the protocol's seed; the others get seeds derived from it, always the same
  ones for the same protocol.
- **A replica group.** The replicas form a group in the project's records, and their results are reported together.
- **Networks.** For a crosslinked network, **Each replica builds its own network** (on by default): replicas after
  the first pack and cure their own network before the protocol. The spread between networks is larger than the
  spread between velocity seeds, and the error bar should contain it. Turn it off to run every replica on the
  network already built.
- **Charges.** Replicas of a property protocol are refused on **Gasteiger** (preview) charges.

**The statistics**, the same for every property MolForge reports:

1. **Equilibration dropped.** The first 25 % of the production stage is discarded.
2. **Each replica's standard error** is block-averaged (Flyvbjerg and Petersen, *J. Chem. Phys.* 1989, 91, 461):
   - the series is cut into blocks of growing length;
   - the error taken is the largest over the block lengths that still leave at least 5 blocks;
   - this is a conservative estimate of the plateau.
3. **The group's value** is the mean of the replica means. Its standard error is the larger of:
   - the spread between replicas, std/√n;
   - the replicas' own errors combined, √(Σ se²)/n.
4. **Comparisons** (exchange on against off, a value against a reference) use Δ = b − a with σ = √(se_a² + se_b²).
   They say whether |Δ| is larger than 2σ.

**Run length.** These rules can only report what the run contains. The default 100 ps NPT stage is meant for the
density of a small-molecule liquid. A slow property (a polymer's density near Tg, a stress plateau) needs
nanoseconds. Two signs that a run is too short:
- a block-averaged error that keeps growing with the block length up to the last length allowed;
- replicas whose means differ by more than their own errors.

Run longer rather than adding replicas of a run that has not equilibrated.

## 8.4 What a job keeps

Every job, local or cluster, gets a folder named by its start time, `jobs/20261121-202528-9d5154/`:

- **An exact copy of the inputs** (`in.protocol`, the data file, the parameter file, any templates) made before
  anything runs. The **input hash** is a git hash of that folder, and MolForge commits the inputs to the project's
  history when the job starts, so a result can always be traced to the files that produced it.
- **The run's output**: `log.lammps`, dumps, `final.data`, and what the protocol's analysis writes (`density.csv`,
  `tg_density.dat`…).
- **`citations.bib`**: the papers to cite for this job, written with the inputs (the force field, the charges, the
  packing, LAMMPS) and again when the run ends, with the list LAMMPS itself wrote into `log.lammps`
  ([§13.14](13-examples.md#1314-citing-what-you-used)).
- **Its record** in the project's job database: status and its history, where it ran, the command, the seed, the
  replica group, the non-bonded settings, and a summary (final density, wall time, ns/day).

**Editing a finished job's inputs is not possible**: they are hash-locked, and a cluster job's files are never
uploaded again. To run a variant, clone the job: **Clone as New Job** under Remote files (a cluster job), or
`molforge clone PROJECT JOB` (any job). It copies the job's inputs into the project as a new, editable protocol.

**To continue from where a run ended**, select the finished job and press **Use Final Configuration** (or
`molforge adopt-final PROJECT JOB`). The job's `final.data` becomes the project's box: the positions, the cell and
the image flags change, and the types, charges, bonds and parameters stay. Use it after equilibrating a polymer melt
or a glass, so that a property protocol (a Tg scan, say) starts from the dense box instead of the packed one. A
cluster job must be imported first, and a file with other atoms or other bonds is refused (a cure's network is
read with **Import Results** instead, §6).

**Replicas from their own melts.** A property protocol's replicas normally all start from the project's box, each
with new velocities. A polymer's chain conformations hardly change in a property run's short hold, though, so its
replicas are then not independent. Equilibrate one melt per replica instead (a protocol's **Replicas**, or three
bundles), adopt the first as the project's box, and store the others with
`molforge adopt-final PROJECT JOB --replica 2` (and `--replica 3`). Each replica of the next property protocol then
starts from its own melt, and the Preflight panel's **Replicas** line says so. A crosslinked network's replicas
have their own networks already (§7).

## 8.5 Clusters

Section 1.9 describes adding a cluster. In short:

- **Run › Add Cluster…**: name, host, user, jump host, scheduler, then the key or password and MFA.
- MolForge signs in once and reads what the cluster offers, changing nothing: the partitions, and the LAMMPS
  modules with their packages and accelerators.

**Run › Clusters…** lists your clusters:

![Run › Clusters…](img/rj-02-clusters.png)

| | Control | What it does |
|---|---|---|
| 1 | the list | Your clusters: name, user and host, scheduler. Select one for the buttons. |
| 2 | **Add Cluster…** | The form of §1.9: it signs in once and reads what the cluster offers. |
| 3 | **Edit / Detect Again…** | Reopens the form, for example after the cluster installs a new LAMMPS. |
| 4 | **LAMMPS Environments…** | The cluster's LAMMPS builds: the module, conda environments and custom binaries. You add one by its probe (§1.9) or with a build kit. |
| 5 | **Remove** | Deletes the profile. Keys and remembered passwords stay in Windows Credential Manager until you remove them there. |

The line under the buttons says where the profiles are kept.

**Where things are kept:**
- A profile is a readable file, `~/.molforge/clusters/<name>.toml`, and holds no secret. Its environments are in
  `<name>.envs` next to it.
- Keys you create for MolForge, and passphrases or passwords you ask it to remember, go to Windows Credential Manager.
  One-time codes are never stored.

**Job scripts** come from MolForge's SLURM and PBS templates. To change what every job of a project writes (an extra
`#SBATCH` line, a module MolForge does not know about), put your own `templates/job.slurm.j2` or
`templates/job.pbs.j2` in the project. The rendered script is part of the job's hashed inputs.

## 8.6 Submitting from MolForge

Pick a cluster in **Run On**. The inspector shows the request:

![The request for a cluster job](img/rj-03-cluster-request.png)

| | Field | What it sets |
|---|---|---|
| 1 | **Run On** | the cluster (its name, then its scheduler) |
| 2 | **LAMMPS** | the cluster environment the job uses; the job is checked against its styles and packages |
| 3 | **Partition** | from the scheduler, or its default; choosing a partition with GPUs sets **GPUs** to 1 |
| 4 | **Nodes** | `#SBATCH --nodes` |
| 5 | **MPI tasks** | `#SBATCH --ntasks`: LAMMPS's MPI ranks |
| 6 | **CPUs per task** | `#SBATCH --cpus-per-task`: OpenMP threads per rank |
| 7 | **GPUs** | `#SBATCH --gres=gpu:N` |
| 8 | **Wall time** | minutes, `#SBATCH --time`. The scheduler may hold cores × wall time against the allocation at submission (§8.9), so keep it near what the job needs. |
| 9 | **Account** | the allocation charged, `#SBATCH --account`. Required: MolForge does not submit or export a job without one, so no job falls back on the cluster's default account. |
| 10 | **Export Job Bundle** | the same job as a folder you take to the cluster yourself; no connection (§8.7) |
| 11 | **Replicas** | one job per replica (§8.3) |

Between (9) and (10), what MolForge knows about that LAMMPS: the user and host, its version, how it is loaded,
its accelerators, and the work folder.

**Submit to *cluster*** (Ctrl+Shift+Return):
1. MolForge stages the job and renders its job script into the job folder before hashing it.
2. It checks every style the input uses against the chosen LAMMPS. A missing one stops the job before anything is
   uploaded.
3. It uploads the folder to `<remote work folder>/<project>/<job id>` and submits it.

While MolForge is open it asks the scheduler about unfinished jobs every 30 seconds, and again when you reopen the
project. **Refresh Cluster Jobs** asks now. The status comes from the queue, then the scheduler's accounting, then
the job's own exit marker, because finished jobs leave the queue and accounting may be off. Closing MolForge never
cancels a cluster job.

**QM jobs.** RESP's QM steps sent with **Submit QM to Cluster…** (Chapter 4, §4.7) are jobs of the project too. They
show on this page, are followed and fetched like any job, and are charged to the account named in their form. When
one is fetched, MolForge copies back only what the charges need (the energies, the optimised geometries, ORCA's
outputs and the scheduler's output) and hands the folder to the Force Field page, which finishes the charges.

## 8.7 Job bundles

**Export Job Bundle** writes the same job to `bundles/<job id>/` (and a `.zip` beside it) and makes **no
connection**:

- the inputs and the job script (`job.slurm` or `job.pbs`), hash-locked like any job;
- `submit.sh`, which submits the job once on the cluster and records the scheduler's job ID;
- `citations.bib`, what to cite for the job (QM, fit and fine-tune bundles have one too); after **Import Results**
  the copy in `results/<job id>/` adds what LAMMPS or ORCA listed in their own output;
- `README.txt`: at the top, who pays: the allocation the job script names (or a warning that none is named), the
  projected SUs, and the ledger line for that allocation (§8.9). Then the exact commands to upload, submit, watch the
  job and copy the results back. A property protocol's bundles carry a projection from measured speeds; a plain
  bundle says that no estimate was made.

![A bundle's README](img/rj-04-bundle-readme.png)

| | Line | |
|---|---|---|
| 1 | **Charged to** | the allocation the job script names, and the `#SBATCH --account` line that names it |
| 2 | **Projected** | the SUs MolForge expects, from measured speeds; a plain bundle says no estimate was made. **Held** under it: what the scheduler may hold at submission |
| 3 | **Ledger** | the allocation's balance as you last recorded it, minus MolForge's bundles since (§8.9) |
| 4 | **1. Upload the job folder** | `ssh` makes the work folder, `scp` copies the bundle into it |
| 5 | **2. Submit the job** | runs `submit.sh` there, which submits once and keeps the scheduler's job number |
| 6 | **3. Watch it** | the queue, the log's last lines, the exit code when it ends, and the scheduler's output if it fails |

Further down: **4. Copy the results back** (`scp` into `results/<job id>/`) and **5. Load them into MolForge**
(**Fetch Results**, or **Import Results** after step 4, or the same two from a terminal).

For replicas, each replica is its own bundle. For a crosslinked network whose replicas build their own networks, each
bundle carries its replica's cure. MolForge never connects on its own for a bundle, not on the timer and not when the
project reopens. It connects only when you press one of these:

| | What it does |
|---|---|
| **Submit to Cluster** (Property panel, §7.8) | exports the bundles, then uploads each one and runs its `submit.sh` |
| **Check Bundle Jobs** (Jobs page) | asks the cluster about every bundle not yet fetched |
| **Fetch Finished Jobs**, **Fetch Results** (Jobs page) | copies finished bundles back and imports them (§8.8) |

**Bundles you submitted by hand** are found too. A bundle's run folder is always `<remote work folder>/<job id>`,
where the README's commands put it, and `submit.sh` leaves the scheduler's job number there in `.molforge_jobid`.
**Check Bundle Jobs** reads that number and asks the scheduler, so each bundle shows one of:
- *not uploaded*: no run folder yet;
- *uploaded, not submitted*: the folder is there, with no job number;
- *pending* or *running*;
- *completed* (or *failed*, *timeout*): *ready to fetch*.

The job's status on the Jobs page follows: *exported*, then *submitted*, *pending*, *running*, and *completed* or
*failed* once it is fetched. Pressing **Submit** on a bundle that already has a job number records that number and
never submits it a second time.

**Multi-job bundles.** Sorption isotherms, water μ and uptake, and solvation windows (§11) pack many one-core runs
into several `job_N.slurm` files in one bundle under the folder's `bundles/`. They need not belong to a project, and
they are not rows on the Jobs page. The same three commands handle them, naming the folder and the bundle:

```
molforge submit-bundle FOLDER BUNDLE…
molforge jobs FOLDER --bundles
molforge fetch FOLDER [BUNDLE]
```

`submit-bundle` uploads the bundle with its runs and runs its `submit.sh`, which writes every job number into
`.molforge_jobids` in the cluster folder; so a bundle submitted by hand is followed too. `jobs --bundles` shows how
many runs have ended (each leaves `runs/<name>/.exit`). A bundle is ready to fetch when every run has ended, or every
job has (a run stopped by the wall time leaves no `.exit`). `fetch` copies it into `results/BUNDLE/` and runs the
analysis its README names (`sorption-import`, `water-mu-import`, `water-uptake-import` or `solvation-analyse`).
Named, it is fetched whatever its state, so a partial result can be looked at. If the analysis stops, the results
stay copied and the bundle stays unfetched; fix the cause and run the analysis command again. Bundles exported before
`submit.sh` recorded job numbers are followed by their jobs' `slurm-<id>.out` files and their runs' `.exit` files.

**Never the same runs twice.** Every way of submitting guards against spending SUs twice on one set of runs:

| If you… | MolForge |
|---|---|
| press Submit Bundle (or run `submit-bundle`) on a bundle already submitted, by MolForge or by hand | finds its job numbers in the cluster folder, records them and submits nothing |
| submit one bundle twice at the same moment (a double click, the window and a terminal) | the second `submit.sh` finds `.molforge_submit.lock` and stops: "Another submission of this bundle is running" |
| submit a multi-job bundle whose `submit.sh` stopped part-way (a queue limit after job 1 of 3) | submits only the jobs not yet listed in `.molforge_jobids`; the others say "already submitted as job N; skipped" |
| export the same runs again and submit the new bundle | refuses it, naming the bundle that already ran them and its job numbers |
| submit a bundle already fetched and imported, or a job that has ended | refuses it: export it again to run it again |

The same-runs check compares the run inputs (data, input scripts, parameters, the runs' folders), not the job scripts,
README or bundle id, so a bundle that differs only in account, wall time or cores counts as the same runs. When you do
mean to run them again (more replicas from identical inputs, a run lost on the cluster), the window asks "Submit it
again anyway?"; on the command line add `--again`. The record of what was submitted from a folder is
`bundles/.molforge_submitted.json`.

If a submission was stopped hard (the connection dropped in the middle), the lock folder can be left behind on the
cluster; the message says so. Make sure nothing is submitting, then remove it with `rmdir .molforge_submit.lock` in
the bundle's cluster folder.

## 8.8 Bringing results back

| | Connects | What it does |
|---|---|---|
| **Fetch Results** (a job selected) | yes, when you press it | Copies the job's folder into `results/<job id>/` and imports it. Fetching again copies only what changed, so you can look at a run in progress. |
| **Fetch Finished Jobs** | yes, once per cluster | The same for every job bundle of the project whose run has ended; jobs still running are listed and left. |
| **Import Results** | no | Reads a folder you copied back yourself with the README's last command. |

Checkpoints (`ckpt_*.data`) stay on the cluster, where `continue.sh` needs them; `molforge fetch … --checkpoints`
copies them too.

**Importing**:
- reads the scheduler output, the job's exit marker and the LAMMPS log;
- records whether the job completed, failed or ran out of wall time, with the reason when it can find one;
- adds the run's measured speed to the speed registry and its actual SUs to the ledger (§8.9);
- for a property protocol, runs the analysis and updates the replica group;
- opens the result in **Analyze**.

## 8.9 What it costs

Every cluster job names its allocation and shows the SUs it will use, so nothing is charged by surprise.

- **SUs per hour.** A cluster profile says what an allocation is charged: `su_per_core_hour` and, for GPU
  partitions, `su_per_gpu_hour`, in the profile file. The defaults are 1 SU per core hour and no GPU rate; set your
  site's values.
- **Measured speeds.** Every finished job's logs are read for its speed (LAMMPS's "Loop time … with N atoms" and
  "Performance: X ns/day"), as plain MD or with exchange reactions. They are stored per cluster in
  `~/.molforge/speeds.json`. A projection uses the median of the speeds measured within a size range of your system's
  atom count, scaled to it. With none, a property protocol offers pilot bundles (§7.8).
- **The ledger.** Each bundle exported with an allocation and a projection is recorded in
  `~/.molforge/allocations.json`; the actual SUs replace the projection when the results come back. The README of
  each bundle gives the running total for its allocation.
  - **The balance:** MolForge cannot see it, because it never connects for bundles. Run your site's balance command
    and record it in that file under `allocations`, with the date you read it:

    ```json
    {"allocations": {"hpc_alloc_A": {"balance": 50000, "as_of": "2026-11-27", "expires": null, "shared": true}},
     "charges": []}
    ```

    The README then shows what is left after MolForge's bundles since that date.
  - **Shared allocations:** other members of a shared allocation are not counted, and the README says so.

## 8.10 Terminals and remote files

- **Run › New Terminal on This PC** (Ctrl+Alt+T): Git Bash in the project folder. Your clusters' names work as `ssh`
  and `scp` host names there, with the same key, port and jump host. This is where a bundle's commands run.
- **Run › New Terminal…** (Ctrl+Shift+T): a shell on a cluster, on MolForge's connection, for `squeue`, reading a
  log, or editing a script there.
- **Run › Maximize Terminal** (Ctrl+Alt+M) gives the terminal the whole window; the bottom panel's tabs hold several.

**Remote files** lists the selected cluster job's run folder and its subfolders (never above them):
- **Download**: into `results/<job id>/`, as Fetch does, cancellable.
- **Open Log**: the last 4 MB, read-only, refreshed when you ask.
- **Open in Editor**: a local, read-only copy. A submitted job's inputs are hash-locked, so edits are not uploaded.
- **Open Terminal Here**: a shell in that folder.
- **Clone as New Job**: see §8.4.

## 8.11 From the command line

Everything above also runs without the window, from the project's folder. `molforge --help` lists every command;
these are the ones for jobs:

| Command | Does |
|---|---|
| `molforge run PROJECT [--protocol in.x] [--accel gpu --threads 4] [--replicas 3]` | stage and run here |
| `molforge submit PROJECT --cluster NAME --account ALLOCATION [--partition …] [--ntasks …] [--walltime 120]` | stage and submit |
| `molforge bundle PROJECT --cluster NAME [same options]` | export job bundles |
| `molforge jobs PROJECT [--refresh] [--bundles]` | list the jobs; `--refresh` asks each cluster's scheduler; `--bundles` checks the bundles not yet fetched, submitted by hand too |
| `molforge submit-bundle PROJECT JOB…` | upload exported bundles and run their `submit.sh`; also multi-job bundles (sorption, solvation, water) under any folder |
| `molforge property export PROJECT PROTOCOL … --submit` | a property protocol's bundles, exported and submitted |
| `molforge fetch PROJECT [JOB] [--checkpoints]` | fetch one job, or every finished bundle (multi-job bundles too, then their analysis) |
| `molforge import-results PROJECT JOB [--from FOLDER]` | import a folder you copied back (default `results/JOB/`) |
| `molforge clone PROJECT JOB [--name …]` | a job's inputs as a new protocol |
| `molforge cluster list` · `cluster env-list NAME` · `cluster env-build NAME …` | clusters and their LAMMPS builds |
| `molforge doctor` | the programs MolForge found on this PC |

Every option of these commands, with examples: [Chapter 11](11-command-line.md#116-running-jobs).

### In the window and on the command line

| In the window | On the command line |
|---|---|
| **Run On › This PC**, **CPU (OpenMP)**, **Threads** 4, **Replicas** 3, **Run Locally** | `molforge run myproject --accel omp --threads 4 --replicas 3` |
| **GPU** | `molforge run myproject --accel gpu` |
| another protocol of the project | `molforge run myproject --protocol in.npt_long` |
| **Each replica builds its own network** off | `molforge run myproject --same-network` |
| **Run On › mycluster**, the request, **Submit to mycluster** | `molforge submit myproject --cluster mycluster --partition workq --ntasks 16 --walltime 120 --account hpc_alloc_A` |
| **Export Job Bundle** | `molforge bundle myproject --cluster mycluster --walltime 120 --account hpc_alloc_A` |
| a property protocol's **Export Bundles** (§7.8) | `molforge property export myproject liquid_validation --cluster mycluster --account hpc_alloc_A` |
| **Job history**; **Refresh Cluster Jobs** | `molforge jobs myproject`; `molforge jobs myproject --refresh` |
| **Fetch Results** (one job) | `molforge fetch myproject 20261121-202555-ad2b10` |
| **Fetch Finished Jobs** | `molforge fetch myproject` |
| **Import Results** | `molforge import-results myproject 20261121-202555-ad2b10` |
| **Clone as New Job** | `molforge clone myproject 20261121-202555-ad2b10 --name npt_long` |
| **Use Final Configuration** | `molforge adopt-final myproject 20261121-202555-ad2b10` |
| **Run › Clusters…** list; **Add Cluster…**; **Edit / Detect Again…** | `molforge cluster list`; `molforge cluster add`; `molforge cluster detect mycluster` |
| **LAMMPS Environments…** | `molforge cluster env-list mycluster`; `env-probe`, `env-import`, `env-build` |
| **Cancel Job** (a cluster job) | the scheduler's own command in a terminal (`scancel <job number>`); the next refresh records it |
| **Remove** (a cluster), **Remote Files** | the window only (a profile is the file `~/.molforge/clusters/<name>.toml`) |
