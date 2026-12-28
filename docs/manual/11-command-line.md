# 11. Command-line reference

Everything MolForge does in the window it can also do from a terminal: build and pack a box, write bundles, submit,
fetch, analyse and render. This chapter defines every command, lists its arguments and options with their defaults,
and gives examples and the common variations.

The definitions and option tables are generated from MolForge itself (`scripts/cli_reference.py`), so they match the
version you have. `molforge COMMAND --help` prints the same table in the terminal.

## 11.1 Calling MolForge from a terminal

| How you installed MolForge | The program |
|---|---|
| The Windows installer | `molforge-cli.exe` in `%LOCALAPPDATA%\Programs\MolForge` |
| From the source (Chapter 1, "From the source") | `molforge` in the environment's `Scripts` folder |

The installer adds its folder to your PATH (the task **Add MolForge to your PATH**, ticked by default; uninstalling
removes it again), so in a terminal opened after the installation `molforge-cli` works from any folder:

```
molforge-cli --help
molforge-cli slice C:\MolForge\projects\ethanol_box --smiles CCO --no-run
```

The examples in this manual write `molforge`, the name from the source install. With the installed MolForge type
`molforge-cli` instead, or define `molforge` as a short name for it:

```
# PowerShell (put the line in your $PROFILE to keep it)
Set-Alias molforge molforge-cli

# Command Prompt
doskey molforge=molforge-cli $*
```

If you untick the task, call the program by its full path, `%LOCALAPPDATA%\Programs\MolForge\molforge-cli.exe`.

Conventions in this chapter:

- `DIRECTORY` is a project folder. Commands that build something (`slice`, `polymer`, `crosslink`) create it when it
  does not exist; the others need an existing project.
- An option written `--x/--no-x` is a switch: give one form or the other. A *repeatable* option is given once per
  value (`--species CCO:100 --species tip3p:400`).
- *required* in the default column means the command stops without it.
- Paths can be relative to the folder you are in. Quote anything with spaces or shell characters: SMILES with
  brackets, `[*:1]OCC[*:2]`, are safest in double quotes.
- Commands that sign in to a cluster (`cluster add`, `cluster detect`, `cluster record`, `submit`, `fetch`,
  `jobs --refresh`) use your cluster profile and ask for your password or MFA code when the cluster needs it. Every
  other command works without a connection; bundles are folders you copy and submit yourself.

### Exit codes

Scripts can test the result of every command:

| Code | Meaning |
|---|---|
| 0 | done |
| 1 | nothing to do, or you declined (no Density column to plot; a plugin not enabled) |
| 2 | the input was refused: a malformed option, a file MolForge cannot read, typing errors that need an opt-in |
| 3 | the work was refused and nothing was written: a program it needs is missing, an assumed charge to confirm, a bundle or render that could not be made, a submission the cluster refused |
| 4 | a guard stopped it: the QM estimate is above `--max-qm-minutes`, or a property protocol on preview (Gasteiger) charges |
| 5 | the simulation ran and failed: LAMMPS stopped with an error (the message and the job's log are printed), or no replica of a group completed |

### Environment variables

| Variable | Effect |
|---|---|
| `MOLFORGE_LAMMPS`, `MOLFORGE_ORCA`, `MOLFORGE_XTB`, `MOLFORGE_PACKMOL` | the full path of that program, when MolForge should not look for it itself |
| `MOLFORGE_TOOLS` | the folder where Tools Setup and `tools install` put programs (default `%LOCALAPPDATA%\MolForge\tools` for the installed MolForge) |
| `MOLFORGE_QM_CORES` | the most cores ORCA and xtb use on this computer (the Force Field page's **Cores for QM on this computer**) |
| `MOLFORGE_HOME` | MolForge's own folder: cluster profiles, plugin approvals, caches (default `~\.molforge`) |
| `MOLFORGE_PLUGIN_DIR` | the drop-in folder for plugin files (default `~\.molforge\plugins`) |
| `MOLFORGE_POTENTIAL_DIR` | the Potential Manager's library (default `~\.molforge\potentials`) |
| `MOLFORGE_FETCH_MAX_GB` | the most a fetch copies per job, in GB (default 20; `fetch --max-gb` sets it for one command; §14.4) |
| `MOLFORGE_MANUAL_HTML` | the folder Help › User Manual builds the manual's web pages in (default `~\.molforge\cache\manual`) |
| `MOLFORGE_OFFLINE` | `1`: refuse every connection to another computer (no cluster sign-in); bundles still work |
| `MOLFORGE_ISOLATED` | `1`: this run gets a new MolForge home, key folder and in-memory credential store, with the guard on; for trying the examples without touching your own cluster profiles, allocations and keys |
| `MOLFORGE_HOME_GUARD` | `1`: anything that reaches your own `~\.molforge`, `~\.ssh` or credential store stops with an error; set by `MOLFORGE_ISOLATED`, the tests and the documentation scripts |

## 11.2 Every command

| Command | What it does |
|---|---|
| **Set-up and plugins** | |
| [`doctor`](#molforge-doctor) | Report external tools and the local LAMMPS build's capabilities. |
| [`tools status`](#molforge-tools-status) | Each program: found or not, where, its licence and how MolForge gets it. |
| [`tools install`](#molforge-tools-install) | Install programs into MolForge's tools folder: pinned downloads and locked environments, checksum-verified. |
| [`tools install-pack`](#molforge-tools-install-pack) | Install a MolForge tool pack from a file (accepted only with the sha256 pinned in this build). |
| [`new`](#molforge-new) | Create an empty project folder. |
| [`plugins list`](#molforge-plugins-list) | Every plugin source found (entry points and drop-in files), its status and what it adds. |
| [`plugins enable`](#molforge-plugins-enable) | Enable a plugin source after showing its name and path. |
| [`plugins disable`](#molforge-plugins-disable) | Disable a plugin source (from the next start of MolForge). |
| [`trusted`](#molforge-trusted) | The files you allowed to run code (ADR-0056): edited analysis scripts and model files, by SHA-256, with where they were and why they are trusted. |
| [`report`](#molforge-report) | Write a problem report to send to MolForge's developers: version, system, tools, plugins, logs and your note. |
| **Building systems** | |
| [`slice`](#molforge-slice) | SMILES (or a structure file, or several species) -&gt; a force field (GAFF2 by default) + charges -&gt; Packmol -&gt; protocol -&gt; LAMMPS. |
| [`import`](#molforge-import) | Read a structure file and print the import report; with --directory, make it the project's molecule. |
| [`crystal`](#molforge-crystal) | Read a crystal (CIF, POSCAR/CONTCAR, extended XYZ): its space group, kind and molecules; a supercell, the conventional or primitive cell, or a near-orthogonal cell with its strain. |
| [`cleave`](#molforge-cleave) | Cleave a crystal along (h k l): list the distinct terminations (what each cuts, symmetric or polar, the dipole along the normal, the atoms on each face), then build the slab of the one chosen, with vacuum above it. |
| [`morphology`](#molforge-morphology) | Predict a crystal's habit (ADR-0048). |
| [`stack`](#molforge-stack) | Stack slabs along z: their lateral cells matched by surface supercells within a strain you accept (each slab's strain is printed), then placed with the gaps given and vacuum above. |
| [`carbon`](#molforge-carbon) | Build graphene, AB-stacked graphite (a bulk box or a (001) slab) or a single- or multi-walled nanotube, periodic with no edges (ADR-0037). |
| [`carbon-check`](#molforge-carbon-check) | The carbon model's check here (ADR-0037 §4): bulk AB graphite in NPT with x, y and z free, its interlayer spacing and density against the crystal's (Trucano and Chen 1975; within 2 %), its in-plane cell and the sheets' flatness reported; then a (10,10) nanotube, its diameter against the ideal and its bonds intact. |
| [`polymer`](#molforge-polymer) | Repeat unit -&gt; chain -&gt; GAFF2 (or UFF) types and charges from a 3-unit oligomer -&gt; packed box -&gt; protocol. |
| [`copolymer`](#molforge-copolymer) | Monomers + sequence statistics -&gt; chains, each with its own sequence -&gt; GAFF2 types and charges from each monomer's homopolymer, junction types from cross-trimers -&gt; packed box -&gt; protocol (ADR-0041). |
| [`copolymer-check`](#molforge-copolymer-check) | The junction check (ADR-0041 §2) on a built copolymer project: RESP on each pair's cross-trimers, each middle unit's charges against its homopolymer's. |
| [`copolymer-check-bundle`](#molforge-copolymer-check-bundle) | The junction check's HF/6-31G* steps (ADR-0041 §2) as QM job bundles you run on a cluster yourself, one per cross-trimer of a built copolymer project. |
| [`crosslink`](#molforge-crosslink) | Amine + epoxy -&gt; reaction templates from model compounds -&gt; packed mixture -&gt; cured network -&gt; protocol. |
| [`dioxaborolane-network`](#molforge-dioxaborolane-network) | The dioxaborolane vitrimer of ADR-0053 (Röttger 2017 PMMA V1): copolymer chains with pendant dioxaborolanes and bis-dioxaborolane crosslinkers, typed (GAFF2 with the accepted boron set), packed, and exported as a cure bundle (compression, then the metathesis cure; the released dioxaborolane removed on import). |
| [`import-cure`](#molforge-import-cure) | Read back a cure that ran on the cluster from a bundle: the cured network becomes the project's system (a replica network's cure is stored as that replica's network instead). |
| [`adopt-final`](#molforge-adopt-final) | Make a finished job's final configuration (final.data) the project's box: positions, cell and image flags, with types, charges and bonds unchanged. |
| **Force fields and charges** | |
| [`qm-bundle`](#molforge-qm-bundle) | Export the HF/6-31G* steps of RESP for the project's molecule as a job bundle you run on a cluster yourself. |
| [`import-qm`](#molforge-import-qm) | Finish RESP from a QM bundle you ran on a cluster: checks, ESP and the fit run on this computer. |
| [`cellulose-qm-bundle`](#molforge-cellulose-qm-bundle) | The RESP QM steps of cellulose I-beta's cellotetraose (ADR-0032) as a job bundle you run on a cluster yourself. |
| [`cellulose-prepare`](#molforge-cellulose-prepare) | Type and charge cellulose I-beta from its cellotetraose (RESP, three residue groups constrained to zero) and save the prepared file the Build Interface dialog lists. |
| [`carbon-qm-bundle`](#molforge-carbon-qm-bundle) | Export the RESP QM steps (HF/6-31G*) of oxidised graphite's groups as job bundles you run on a cluster yourself: each group on coronene, closed-shell (ADR-0037). |
| [`carbon-charges`](#molforge-carbon-charges) | Fit RESP for one group of oxidised graphite from its QM results (``carbon-qm-bundle``) and keep the charges in system/surfaces/graphite_ox_charges.json: the group and its sheet carbon(s) neutral, the rest of the sheet 0. |
| [`cellulose-bond-fit`](#molforge-cellulose-bond-fit) | Fit cellulose's ring bond rest lengths (c6-c6, c3-c6, c6-os; k kept) to a held QM geometry of an oligomer cut from the crystal (ADR-0032). |
| [`cellulose-ring-bundle`](#molforge-cellulose-ring-bundle) | The cellulose ring-bond QM job (held cellotetraose for the fit; cellobiose frequencies for the ring check) as a bundle you run on a cluster yourself. |
| [`cellulose-ring-import`](#molforge-cellulose-ring-import) | Fit and check a finished cellulose ring-bond QM bundle (copied back into results/&lt;id&gt;/). |
| [`audit`](#molforge-audit) | The penalty audit: every term parmchk2 filled by analogy, how often it acts, and the fit plans. |
| [`fit-export`](#molforge-fit-export) | A Fit Term QM bundle for one plan (with the ring check of the same model compound). |
| [`fit-import`](#molforge-fit-import) | Fit and check a finished Fit Term bundle (copied back into results/&lt;id&gt;/). |
| [`fit-accept`](#molforge-fit-accept) | Accept an imported fit: its terms go into the project's fits (structures/fits/), which recipes use. |
| [`boron-fit-export`](#molforge-boron-fit-export) | The two boron fit bundles (ADR-0053): the dioxaborolane ring model (Hessian + Ph-B scan) and the open boronic ester (B-O scan). |
| [`boron-fit-import`](#molforge-boron-fit-import) | Fit the boron terms from both finished bundles (copied back into results/&lt;id&gt;/): Modified Seminario bonds and angles matched to QM through the MM Hessian, the improper from the out-of-plane curvature, Ph-B and B-O torsions from the scans, then a ring check. |
| [`boron-fit-accept`](#molforge-boron-fit-accept) | Put an imported boron set into the project (structures/fits/boron/b3.json), where GAFF2 typing reads it. |
| [`barriers-export`](#molforge-barriers-export) | Si/B stage 0: xtb path searches here (cached), then the DFT / DLPNO-CCSD(T) bundle you run (one job per pathway). |
| [`barriers-import`](#molforge-barriers-import) | Read a finished Si/B stage 0 bundle: barriers at 450, 500 and 600 K, events per site per ns, and the route M and hybrid assessments (results/&lt;id&gt;/stage0_report.json). |
| [`barriers-followup`](#molforge-barriers-followup) | A stage 0 bundle's minima that stopped at ORCA's cycle limit (no frequencies): the follow-up bundle restarts each from its last geometry, then its frequencies and DLPNO-CCSD(T). |
| [`uff-scaling-check`](#molforge-uff-scaling-check) | What GAFF2's 1-4 scaling, which a mixed UFF + GAFF2 box uses, does to a UFF molecule's conformer energies against UFF's own full 1-4 pairs (ADR-0043): LAMMPS single points under both, with the molecule's charges. |
| [`dft-bundle`](#molforge-dft-bundle) | A CP2K job bundle (ADR-0045) as a project job: PBE-D3(BJ), DZVP-MOLOPT-SR-GTH with GTH-PBE pseudopotentials from CP2K's own data folder, k-points from a spacing. |
| [`dft-score`](#molforge-dft-score) | How well charge sets reproduce a periodic DFT potential (ADR-0046): the RRMS of each on the points CP2K's RESP fit used, with the best constant offset (REPEAT). |
| [`cellulose-charge-set`](#molforge-cellulose-charge-set) | Add a periodic DFT charge set to a prepared cellulose as a second, labelled set (ADR-0046 d). |
| [`potential-assign`](#molforge-potential-assign) | Give the project's box an ML or many-body potential (the window's Force Field › Potential): the files go into the potential library (once), every atom gets its element's type, the box's data file and the potential's include are written, with a minimise → NVT → NPT protocol for it (ReaxFF: 0.25 fs, 25 fs thermostat and 250 fs barostat damping). |
| **Running jobs** | |
| [`run`](#molforge-run) | Stage the current (possibly hand-edited) files as a new job and run it locally. |
| [`property smoke`](#molforge-property-smoke) | The smoke test alone: every job of replica 1 with all lengths scaled down about 2000 times, here, in seconds to minutes (the window's Run Smoke Test). |
| [`property run`](#molforge-property-run) | Every job of every replica here, one after another, as one replica group analysed as Import Results analyses a cluster job (the window's Run Locally). |
| [`property export`](#molforge-property-export) | One job bundle per job and replica, after every guard of the window's Export Bundles: charges, exchange templates, the Tg gate, replica networks, feasibility, the smoke test and the cost. |
| [`jobs`](#molforge-jobs) | List jobs from the project's SQLite job database. |
| [`bundle`](#molforge-bundle) | Export the current protocol as a job bundle (inputs, job script, submit.sh, README.txt) that you upload and submit yourself. |
| [`submit`](#molforge-submit) | Stage the current protocol as a job and submit it to a cluster (SLURM or PBS). |
| [`submit-bundle`](#molforge-submit-bundle) | Upload exported job bundles and run their submit.sh on the cluster, as their README.txt says to, signing in with your cluster profile. |
| [`fetch`](#molforge-fetch) | Download cluster jobs' results into results/&lt;job id&gt;/. |
| [`import-results`](#molforge-import-results) | Load a job folder you copied back from the cluster: status, density statistics, diagnostics. |
| [`withdraw-bundle`](#molforge-withdraw-bundle) | Exported bundles you decided not to submit: each job is marked cancelled with the reason, and its projected SUs leave the allocation ledger. |
| [`clone`](#molforge-clone) | Copy a job's inputs into the project as a new, editable protocol. |
| **Clusters and their LAMMPS builds** | |
| [`cluster add`](#molforge-cluster-add) | Add a cluster: connect (password/MFA), install a key, auto-detect, save the profile. |
| [`cluster detect`](#molforge-cluster-detect) | Re-run auto-detection for a saved profile. |
| [`cluster record`](#molforge-cluster-record) | Run the detection probes and save their raw outputs to ~/.molforge/probes/ (no secrets are sent or kept). |
| [`cluster list`](#molforge-cluster-list) | List saved cluster profiles. |
| [`cluster env-list`](#molforge-cluster-env-list) | The cluster's LAMMPS environments (module builds, conda environments, custom binaries). |
| [`cluster env-probe`](#molforge-cluster-env-probe) | Write the probe script for an environment (and a GPU-node job for it). |
| [`cluster env-import`](#molforge-cluster-env-import) | Read a probe's output into the cluster profile. |
| [`cluster env-survey`](#molforge-cluster-env-survey) | Write a read-only survey of a LAMMPS you already built on the cluster. |
| [`cluster env-from-survey`](#molforge-cluster-env-from-survey) | Read a survey's output: propose the environment (planned) and write its probe and GPU-node probe job. |
| [`cluster env-default`](#molforge-cluster-env-default) | Make an environment the profile's default. |
| [`cluster env-build`](#molforge-cluster-env-build) | Write a build kit (conda environment file, build script, probe, LAMMPS licence notice). |
| [`cluster upload-checkpoint`](#molforge-cluster-upload-checkpoint) | Put a fairchem model checkpoint (UMA) in the cluster's one copy, &lt;job area&gt;/checkpoints/&lt;sha256&gt;.pt, which fairchem bundles read instead of carrying the file. |
| [`cluster clean`](#molforge-cluster-clean) | Remove a finished job's folder from the cluster once its results are here (ADR-0056 E2). |
| [`mace-validate`](#molforge-mace-validate) | MACE on the cluster against this PC: the local ASE single point, and one job bundle per environment that converts the model on the node and runs the same single point. |
| **Analysis and citations** | |
| [`analyze`](#molforge-analyze) | Density vs time: CSV + PNG next to the job's log.lammps. |
| [`analyse`](#molforge-analyse) | Run a saved analysis pipeline (analysis/analysis_NAME.py) headless: every result to CSV (with provenance lines) and figures (PNG at 300 dpi and SVG). |
| [`render`](#molforge-render) | Render a pipeline's frames headless: an image of one frame and/or a video of a frame range, through the pipeline's per-frame modifiers (colours, selections), with a fixed camera fitted to the first frame. |
| [`frames`](#molforge-frames) | Frames of a run for a fine-tune, picked by a rule you set, as extended XYZ: each frame's charge and spin (the keys fairchem reads), the run, frame, timestep, time and the potential that made it, and a .json record beside it (ADR-0050 step A5). |
| [`nve-drift`](#molforge-nve-drift) | Energy conservation in an NVE stage: TotEng's drift (slope of a fitted line, meV/atom/ps) and its fluctuation about the line (RMS, meV/atom) beside the kinetic energy's (ADR-0050 gates). |
| [`xrd`](#molforge-xrd) | The powder pattern of a crystal (ADR-0038, ADR-0055): MolForge's kinematic sum over every reflection, X-ray or neutron, with the Kα2 line, Debye–Waller factors, preferred orientation, Caglioti, size and strain widths and a zero shift; the peak list with hkl, multiplicity, d and q; a second crystal's shifts; a measured pattern beside it, with cell refinement and Williamson–Hall when asked. |
| [`fibre`](#molforge-fibre) | Fibre (2D) diffraction (ADR-0055 C4): the flat-detector pattern of a crystal whose [u v w] lies along the fibre with an orientation spread, spun at random about it (cellulose fibres, drawn or stretched polymers). |
| [`debye`](#molforge-debye) | The scattering of a finite object by the Debye equation (ADR-0055 C3): a nanoparticle, a cluster, a single chain or a nanotube, orientationally averaged, with no periodic cell. |
| [`sq`](#molforge-sq) | The total structure factor S(q) (Faber–Ziman, X-ray or neutron weighted), each element pair's share and G(r), from a job's frames, as Analyze's Scattering modifier computes them (ADR-0038). |
| [`sorption`](#molforge-sorption) | An adsorption isotherm on a rigid host by GCMC (ADR-0039): LAMMPS fix gcmc, pure Monte Carlo, the fugacity from Peng-Robinson; each pressure's absolute (and, with --pore-volume, excess) loading with its SE, the isosteric heat by the fluctuation formula, the acceptance rates. |
| [`sorption-import`](#molforge-sorption-import) | Analyse a sorption bundle the user copied back into &lt;folder&gt;/results/&lt;id&gt;/: every run, the isotherm table with replicas combined, failed runs named. |
| [`sorption-continue`](#molforge-sorption-continue) | Carry returned GCMC runs on (ADR-0039): each starts from its final configuration (final.data, else its last checkpoint), with a new seed; the earlier samples stay in front of the new ones, so the equilibration start is found over the whole history. |
| [`sorption-sitemap`](#molforge-sorption-sitemap) | Where the sorbate sits (ADR-0039 §7): the density of the molecules' centres folded into one unit cell and copied by the crystal's symmetry, its densest sites, a cube file and projections along a, b and c. |
| [`water-mu`](#molforge-water-mu) | TIP3P's own saturated chemical potential (ADR-0039 caution 3), the reference a humidity needs: one molecule decoupled from its liquid in 22 windows (charges, then soft-core LJ), BAR between them, each window and replica one core, as a cluster bundle. |
| [`water-mu-import`](#molforge-water-mu-import) | BAR over a returned water-mu bundle: TIP3P's μ_ex, its saturation fugacity (the vapour pressure a humidity is measured against) and the liquid density, each with its SE; written to water_mu_&lt;T&gt;K.json in the bundle. |
| [`water-uptake`](#molforge-water-uptake) | Water uptake of flexible hosts (ADR-0039 §6, roadmap 7.4): TIP3P inserted and deleted by fix gcmc while NPT MD lets the host swell, one run per host and fugacity, each one core, as a cluster bundle. |
| [`water-uptake-import`](#molforge-water-uptake-import) | A returned water-uptake bundle: the uptake (molecules, wt %, mmol/g) and swelling of every run, their mean over the hosts at each fugacity and, with --water-mu, the humidities and the uptake at 30, 60 and 90 %. |
| [`water-uptake-continue`](#molforge-water-uptake-continue) | Carry returned water-uptake runs on (ADR-0039 §6): each starts from its final configuration (waters, anchor and velocities), with no second dry NPT and a new seed; its dry volume and earlier samples come along, so the swelling keeps its reference and the production start is found over the whole history. |
| [`gas-transport`](#molforge-gas-transport) | Gas solubility, diffusion and permeability in a polymer (ADR-0047): per replica box, rigid TraPPE gas molecules at low loading run NVT (D from their MSD, only in the checked diffusive regime); each gas is inserted by Widom into frames of the polymer alone, saved before the gases go in (S, Henry's law). |
| [`gas-transport-import`](#molforge-gas-transport-import) | A returned gas-transport bundle (ADR-0047): per gas S (cm³(STP) cm⁻³ bar⁻¹), D (cm²/s, or why it is not determined), P (Barrer) and the selectivities, mean ± SE over the replicas. |
| [`gas-transport-arrhenius`](#molforge-gas-transport-arrhenius) | D of each gas at --at from runs at higher temperatures, by an Arrhenius fit of ln D against 1/T (ADR-0047), for a polymer that is not diffusive within a run at the target temperature. |
| [`henry`](#molforge-henry) | Widom insertion into the empty host (ADR-0039): the Henry constant and ⟨exp(-βΔU)⟩, or, for helium, the void fraction and pore volume (Myers and Monson 2002). |
| [`chi`](#molforge-chi) | The Flory-Huggins chi of two polymers from mixing energies (ADR-0042): every returned run's frames are rerun here, whole and molecule by molecule, for the intermolecular energy at the bulk conformations; the CEDs of the two pure melts and of each blend give the mixing energy, B and chi, with chi from solubility parameters beside it. |
| [`chi-check`](#molforge-chi-check) | Before building or exporting a blend: the SE of chi it would give, from the two pure melts' runs alone (ADR-0042 §3). |
| [`solvation`](#molforge-solvation) | Hydration free energy by decoupling (ADR-0044): GAFF2 + RESP solute in TIP3P, charges off in water and in the gas phase, then soft-core vdW off in water; BAR between neighbouring windows (pymbar), TI beside it. |
| [`solvation-export`](#molforge-solvation-export) | Bundle the water windows of `molforge solvation` as one-core runs packed into 32/16/8-core jobs (ADR-0044), after timing the slowest kind of window here on one core. |
| [`solvation-analyse`](#molforge-solvation-analyse) | ΔG_hyd from the gas-phase windows and every replica's water windows (here, or copied back into results/&lt;bundle&gt;/): BAR per neighbouring pair with its SE and overlap, TI beside it, the replicas' mean and SE, and the checks (ADR-0044). |
| [`property list`](#molforge-property-list) | Every property module: its protocol, its analysis settings with their defaults, the files each job needs. |
| [`property analyse`](#molforge-property-analyse) | A group again with other analysis settings (a new version beside the import-time result, no simulation), or a module on any run folder that has the files it needs. |
| [`property gas`](#molforge-property-gas) | The gas phase of every completed replica of a liquid group, here, for ΔHvap: one molecule cut from the packed box (its types and charges), no periodic box, at the group's temperature. |
| [`property check`](#molforge-property-check) | The feasibility check alone (ADR-0028 §4): the expected signal against its SE for this box, the protocol's run lengths and the replica count. |
| [`conservation`](#molforge-conservation) | Network-conservation report: did every analysed exchange hold of the project keep its network (per mechanism)? Written to analysis/network_conservation.json. |
| [`cite`](#molforge-cite) | A BibTeX file of the papers to cite for what the project used: its force fields and charges, the programs that built, packed and cured it, LAMMPS and ORCA (with their own lists from the job folders) and the analysis libraries. |
| **QM hand-off** | |
| [`qm read`](#molforge-qm-read) | Read an ORCA output, a Gaussian log or a formatted checkpoint, and summarise it. |
| [`qm region`](#molforge-qm-region) | Cut a QM region around atoms of an MD structure, with hydrogen link atoms, and give its charge. |
| [`qm export`](#molforge-qm-export) | Export a structure (or a region of one) to ORCA: run here (--here) or as a job bundle (--cluster). |
| [`qm import`](#molforge-qm-import) | Read a finished QM bundle (copied back into results/) or any QM output into the project. |
| [`qm extxyz`](#molforge-qm-extxyz) | Write QM results as an extended XYZ training set (energies in eV, forces in eV/Å), as MACE reads it. |
| **MACE fine-tuning** | |
| [`finetune labels`](#molforge-finetune-labels) | Cut neutral regions around random atoms of an MD structure and label them with energies and forces. |
| [`finetune labels-import`](#molforge-finetune-labels-import) | Read a labelling bundle copied back into results/. |
| [`finetune build`](#molforge-finetune-build) | Build train/valid/test sets (MACE's extended XYZ) from QM results, refusing mixed levels and charged frames. |
| [`finetune export`](#molforge-finetune-export) | Write the fine-tune bundle: one GPU job per seed. |
| [`finetune import`](#molforge-finetune-import) | Read a finished fine-tune bundle: models into the Potential Manager, logged and recomputed test errors. |
| **Coarse-graining** | |
| [`cg-target`](#molforge-cg-target) | Coarse-graining step 1 (ADR-0054): map an atomistic run onto beads and store the target distributions (bond, angle and dihedral distributions and the bead RDFs) that IBI matches. |
| [`cg-ibi`](#molforge-cg-ibi) | Coarse-graining step 2 (ADR-0054): iterative Boltzmann inversion with LAMMPS tables, run here. |
| [`cg-check`](#molforge-cg-check) | Coarse-graining step 3 (ADR-0054): run the converged model longer and compare it with the atomistic run: the distributions (after a run far longer than an iteration's), chain sizes (Rg, end-to-end), the time-scaling factor from the bead MSD, and the density at the target pressure. |
| [`cg-saxs`](#molforge-cg-saxs) | Small-angle scattering from a CG box (ADR-0055 C5): S(q) with the bead types as scatterers, and the absolute intensity I(q) in cm⁻¹ (beads weighted by their electrons, or by their neutron scattering lengths with optional deuteration for blend contrast). |
| [`cg-melt`](#molforge-cg-melt) | A big melt from a fitted CG model (ADR-0054 §4): long chains grown bead by bead from the model's bond, angle and dihedral distributions, placed at random, pushed apart with a soft potential, then run with the model. |
| [`cg-ppa`](#molforge-cg-ppa) | Entanglement spacing by primitive path analysis (Everaers et al. |
| [`cg-backmap`](#molforge-cg-backmap) | A CG melt rebuilt as atoms (ADR-0054 §4, backmapping), so a big equilibrated CG melt becomes an atomistic start. |
| [`cg-dpd`](#molforge-cg-dpd) | A polymer blend by dissipative particle dynamics (Groot and Warren 1997; ADR-0054 §4): two kinds of bead-spring chains at ρ = 3, a_ii = 25, a_ij = 25 + χ_bead/slope. |
| [`cg-dpd-report`](#molforge-cg-dpd-report) | S(q) of a finished DPD blend against ideal mixing and the RPA, as cg-dpd reports it, plus the chains' diffusion (D and the chain diffusion time Rg²/D) and S on the lowest wave vectors and the composition spread against time, which tell an equilibrated blend from one still de-mixing. |

## 11.3 Set-up and plugins

The programs MolForge runs, new projects, plugins.

### `molforge doctor`

Report external tools and the local LAMMPS build's capabilities.

```
molforge doctor
```

Run it first on a new computer, and again whenever a run fails with "not found". It prints one line per program
(a tick, the path and the version), then what the local LAMMPS build contains: its version, whether it was built
with exceptions and MPI, the GPU package's API, and a yes/no list of the packages MolForge uses (MOLECULE, KSPACE,
REACTION, EXTRA-MOLECULE…).

```
molforge doctor
```

Variations:
- `molforge tools status` gives the same programs with their licences and how MolForge gets each one; use it when
  you want to install what is missing.
- To make MolForge use a LAMMPS that is not on PATH, set `MOLFORGE_LAMMPS` to the program's full path before running
  `doctor` (in PowerShell: `$env:MOLFORGE_LAMMPS = "C:\LAMMPS\bin\lmp.exe"`).

### `molforge tools status`

Each program: found or not, where, its licence and how MolForge gets it.

```
molforge tools status
```

Each program MolForge uses: found or not, where, its licence and how MolForge gets it (bundled, a pinned download,
a locked environment, a tool pack, or your own installer).

```
molforge tools status
```

### `molforge tools install`

Install programs into MolForge's tools folder: pinned downloads and locked environments, checksum-verified.

```
molforge tools install WHAT …
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `WHAT …` | text | optional | program ids (lammps-build compiles LAMMPS with REACTION and FEP on Linux and macOS; on Windows lammps and orca have their own installers); none: every missing essential one |

Installs programs into MolForge's tools folder. Without names, every missing essential program it can install.

```
molforge tools install
molforge tools install openbabel xtb
molforge tools install ketcher mace
```

The ids are `ambertools`, `openbabel`, `xtb`, `ketcher`, `mace` and `foyer`. LAMMPS and ORCA have their own installers
(see `tools status` for the links); Packmol comes with MolForge. Every download is checked against the checksum pinned
in this version of MolForge.

### `molforge tools install-pack`

Install a MolForge tool pack from a file (accepted only with the sha256 pinned in this build).

```
molforge tools install-pack FILE
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FILE` | path | required | the file to read |

Installs a tool pack from a file, for a computer without internet access or when the download host is unreachable.
Only the pack whose checksum is pinned in this MolForge is accepted.

```
molforge tools install-pack D:\molforge-ambertools-26.0-win64.zip
```

### `molforge new`

Create an empty project folder.

```
molforge new DIRECTORY
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |

Creates the folder with MolForge's sub-folders (`structures`, `system`, `forcefield`, `protocol`, `jobs`,
`analysis`, `results`, `.molforge`), a `molforge.toml` and a git repository (when git is installed). Most other commands create the project themselves when the
folder does not exist yet, so `new` is only needed when you want an empty project to open in the window.

```
molforge new C:\MolForge\projects\ethanol_density
```

Variations:
- An existing folder that is not empty is accepted: its files are left as they are.
- In the window, **File › New Project…** does the same.

### `molforge plugins list`

Every plugin source found (entry points and drop-in files), its status and what it adds.

```
molforge plugins list
```

Every plugin MolForge found (installed packages and files in the drop-in folder), whether it is enabled, and what it
adds (stages, modifiers, readers, schedulers).

```
molforge plugins list
```

### `molforge plugins enable`

Enable a plugin source after showing its name and path. Its code runs from now on.

```
molforge plugins enable NAME [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `NAME` | text | required | the plugin's name, key or path, as `molforge plugins list` shows it |
| `--yes` |  | `off` | do not ask; the plugin's code runs at once |

Enables a plugin after showing its name and path. A plugin is Python code that runs with your permissions: enable
only plugins whose source you trust.

```
# an entry point of an installed package, by its name in `plugins list`
molforge plugins enable center_of_mass

# a drop-in file (~/.molforge/plugins/my_modifier.py), by its name without .py
molforge plugins enable my_modifier --yes
```

NAME is the name `plugins list` shows (an entry point's name, or a drop-in file's name without `.py`), or the full
path. `--yes` skips the question (for scripts). The approval is tied to the file's checksum or the package's version: after
an update MolForge asks again.

### `molforge plugins disable`

Disable a plugin source (from the next start of MolForge).

```
molforge plugins disable NAME
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `NAME` | text | required | the plugin's name, key or path |

```
molforge plugins disable center_of_mass
```

The plugin stops running from the next start of MolForge.

### `molforge trusted`

The files you allowed to run code (ADR-0056): edited analysis scripts and model files, by SHA-256, with where they were and why they are trusted. ``--remove`` takes one off; MolForge asks again next time.

```
molforge trusted [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `--remove` | text | — | take a file off the list: its SHA-256 (or the first 12+ characters of it) |

The files you allowed to run code (§14.2): edited analysis scripts and model files, each by SHA-256, with its kind,
when it was added, why, and where it was. `--remove` takes one off (at least 12 characters of its hash); MolForge
asks again the next time it meets the file.

```
molforge trusted
molforge trusted --remove 3f9a2c41d0b7
```

### `molforge report`

Write a problem report to send to MolForge's developers: version, system, tools, plugins, logs and your note. Never includes cluster settings, SSH files or allocations; your home folder and user name are replaced.

```
molforge report OUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `OUT` | path | optional | the zip to write (default: molforge-report-&lt;date&gt;-&lt;time&gt;.zip on the Desktop) |
| `--note/-n` | text | — | what you were doing and what went wrong |
| `--show` |  | `off` | print what the report would hold instead of writing it |

Packs a problem report to send when something goes wrong: your note, MolForge's version, your system, the programs
it found (as `tools status` lists them), the plugins, and the end of `molforge.log` and `crash.log` from
`~/.molforge/logs`. Cluster profiles, SSH files and allocations are never included, and your home folder and user
name are replaced by `~` and `<user>`.

```
molforge report --note "slice stopped at Packing with no message"
```

Variations:
- `molforge report --show` prints every file the report would hold, without writing it. Read it first if you are
  unsure what you send.
- `molforge report D:\beta\ethanol-run.zip -n "density 0.67 after 7 ps"` writes the zip where you say (`.zip` is
  added when missing).

## 11.4 Building systems

Molecules, crystals and surfaces, boxes, polymers and networks (Chapters 3, 5, 6).

### `molforge slice`

SMILES (or a structure file, or several species) -&gt; a force field (GAFF2 by default) + charges -&gt; Packmol -&gt; protocol -&gt; LAMMPS.

```
molforge slice DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--smiles` | text | `CCO` | molecule SMILES |
| `--name` | text | `ethanol` | molecule name (file stem) |
| `--count` | integer | `200` | molecules in the box |
| `--density` | number | `0.7` | initial packing density (g/cm3) |
| `--temperature` | number | `298.15` | K |
| `--pressure` | number | `1` | atm |
| `--nvt-ps` | number | `10` | NVT warm-up length (ps) |
| `--npt-ps` | number | `50` | NPT length (ps) |
| `--charges` | text | `resp` | resp (HF/6-31G* RESP, default) \| chelpg \| gasteiger (preview only) \| qeq (UFF and DREIDING only: QEq as published, Rappé–Goddard 1991) |
| `--resp-hf-window` | number | `3` | RESP: HF-optimise the xtb conformers within this many kcal/mol of xtb's best and fit the lowest HF one (0 = only xtb's best) |
| `--max-qm-minutes` | number | `0` | RESP: stop before any HF calculation if the estimated time is longer than this many minutes (0 = no limit) |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | opt in to parmchk2 analog parameters, penalty &gt; 0 (labelled) |
| `--allow-equivalents/--strict-equivalents` |  | `--allow-equivalents` | accept equivalent-type substitutions, penalty 0 (default; labelled, info) |
| `--dispersion` | text | `auto` | auto (tail correction for bulk) \| tail \| cut \| pppm/disp \| switched |
| `--accel` | text | `gpu` | gpu \| omp \| cpu |
| `--threads` | integer | `4` | CPU threads LAMMPS uses |
| `--run/--no-run` |  | `--run` | run LAMMPS after writing the files |
| `--structure` | path | — | a structure file (PDB, XYZ, MOL/SDF, MOL2, CML, CIF, CJSON, ORCA or Gaussian output, LAMMPS data) instead of --smiles |
| `--charge` | integer | — | total charge, for files whose bond orders come from the geometry |
| `--species` | text | repeatable | a mixture: SMILES-or-file:COUNT, repeated (replaces --smiles, --structure and --count); tip3p:COUNT adds rigid TIP3P water; FILE.mfparams.toml#NAME:COUNT adds a species of your published parameter set (ions, ADR-0051) |
| `--forcefield` | text | `gaff2` | the force-field plugin: gaff2 (default) \| gaff \| uff \| dreiding \| oplsaa \| pcff \| ... (molforge plugins) |
| `--non-native-charges/--no-non-native-charges` |  | `--no-non-native-charges` | allow a charge method the force field was not parametrised with (e.g. RESP with OPLS-AA; labelled) |
| `--ion-charge-scaling` | number | — | opt-in: multiply the charges of the parameter file's ions by this factor (e.g. 0.8; labelled in every result) |

The whole Chapter 1 path in one command: build or read the molecule, assign GAFF2 types (or another force field's,
`--forcefield`), compute charges, pack the
box with Packmol, write the density protocol (minimise, NVT, NPT) and, unless `--no-run`, run it here and plot the
density. Its name comes from "a vertical slice through MolForge".

Examples:

```
# ethanol, 200 molecules, RESP charges, run on the GPU
molforge slice ethanol_box --smiles CCO --name ethanol --count 200

# hexamethyldisiloxane, which GAFF2 cannot type: UFF types and parameters (RDKit), RESP charges
molforge slice hmdso_box --smiles "C[Si](C)(C)O[Si](C)(C)C" --name hmdso --forcefield uff

# write everything but do not run (inspect or edit the files first, then `molforge run`)
molforge slice ethanol_box --smiles CCO --name ethanol --no-run

# a quick preview on a laptop: Gasteiger charges, short stages, serial LAMMPS
molforge slice preview --smiles CCO --charges gasteiger --nvt-ps 2 --npt-ps 5 --accel cpu --threads 2
```

Variations:
- **From a file instead of SMILES:** `--structure caffeine.mol2`. Files whose bond orders come from the geometry
  (XYZ, PDB without CONECT orders, QM outputs) need the total charge: `--structure ion.xyz --charge -1`.
- **A mixture:** repeat `--species SMILES-or-file:COUNT`; `tip3p:COUNT` adds rigid TIP3P water.
  `molforge slice mix --species CCO:100 --species tip3p:400 --density 0.85`.
- **Other conditions:** `--temperature 350 --pressure 1 --npt-ps 200`.
- **Cheaper RESP:** `--resp-hf-window 0` fits only xtb's best conformer; `--max-qm-minutes 30` stops before any HF
  calculation estimated to take longer (exit code 4; then use `molforge qm-bundle`).
- **CHELPG** instead of RESP: `--charges chelpg`.
- **Missing GAFF2 parameters:** typing stops with exit code 2 and names them. `--allow-analogs` accepts parmchk2's
  estimates (penalty > 0, labelled in the parameter file); `--strict-equivalents` refuses even the penalty-0
  equivalences.
- **Dispersion:** `--dispersion pppm/disp` for interfaces and slabs, `cut` for a plain cutoff (see §7.5).
- **Hardware:** `--accel gpu` (the GPU package), `omp` (OpenMP with `--threads`) or `cpu` (serial).

See Chapter 1 for the same steps in the window.

### `molforge import`

Read a structure file and print the import report; with --directory, make it the project's molecule.

```
molforge import PATH [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `PATH` | path | required | the structure file |
| `--directory` | path | — | project to put the molecule in |
| `--charge` | integer | — | total charge (for bond orders from the geometry) |
| `--add-h` |  | `off` | add hydrogens (Open Babel) |
| `--molecule` | integer | `0` | keep molecule N of the file (1-based; 0 = everything) |
| `--name` | text | — | molecule name |

Reads any structure file MolForge understands and prints the import report: what was read, how bonds and bond
orders were found, the formal charges, and anything it had to assume. Without `--directory` nothing is written.

```
# only look at the report
molforge import ligand.pdb

# make the file the project's molecule
molforge import ligand.pdb --directory myproj --name ligand
```

Variations:
- **A geometry without bond orders** (XYZ, a QM output): give the charge, `--charge 1`. Without it MolForge assumes 0
  and says so; with `--directory` it then stops with exit code 3 and writes nothing, so a script notices.
- **Hydrogens missing** (a crystal structure): `--add-h` (Open Babel).
- **One molecule out of several** (a multi-molecule SDF, a PDB with a solvent): `--molecule 2`.
- **A drawing saved from a sketcher** (a 2D MOL or SDF from Ketcher, ChemDraw, MarvinSketch): read as the window's
  sketcher reads it (§3.3): hydrogens added from the valences, 3D coordinates (ETKDG v3, then MMFF94), the drawn
  stereochemistry kept and checked. `molforge import drawing.mol --directory myproj`.

### `molforge crystal`

Read a crystal (CIF, POSCAR/CONTCAR, extended XYZ): its space group, kind and molecules; a supercell, the conventional or primitive cell, or a near-orthogonal cell with its strain. With --directory, a molecular crystal's distinct molecules are typed once each and put back at their places as the project's box, with an NPT protocol whose barostat lets each cell length relax (aniso, or tri for a triclinic cell).

```
molforge crystal PATH [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `PATH` | path | required | the structure file |
| `--directory` | path | — | project: the crystal becomes its box (molecular crystals: typed per species) or its periodic molecule |
| `--keep` | text | — | the arrangement of partly occupied sites (CIF disorder group) |
| `--block` | text | — | the CIF data block (default: the first with complete atoms) |
| `--cell` | text | `as-read` | as-read \| conventional \| primitive |
| `--supercell` | text | — | repeats along a, b, c, e.g. 3,3,4 |
| `--matrix` | text | — | a supercell matrix, rows separated by '/': 1,0,0/1,2,0/0,0,1 |
| `--orthogonal/--no-orthogonal` |  | `--no-orthogonal` | use the best near-orthogonal supercell (its strain is printed; molecules move rigidly) |
| `--max-strain` | number | `0.02` | --orthogonal: the largest strain accepted (0.02 = 2 %) |
| `--charges` | text | `resp` | molecular crystals with --directory: resp \| gasteiger \| ... |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | opt in to parmchk2 analog parameters (labelled) |
| `--temperature` | number | `298.15` | K, the protocol written with --directory |
| `--name` | text | — | name (file stem) |

Reads a crystal (CIF, POSCAR/CONTCAR, extended XYZ) and prints its report: formula, space group (spglib), cell,
density, the kind of crystal (molecular, ionic, chain, layered, framework) and, for a molecular crystal, its distinct
molecules with their SMILES. The window's **Build › Crystal…** (§3.9). Without `--directory` nothing is written.

```
# the report
molforge crystal urea.cif

# a 3 x 3 x 4 supercell of a molecular crystal as the project's box: each distinct molecule typed once (GAFF2, RESP),
# every copy put back at its place, an NPT protocol whose barostat relaxes each cell length (aniso)
molforge crystal urea.cif --supercell 3,3,4 --directory urea_crystal
```

Variations:
- **An orthogonal cell from an oblique one**: `--orthogonal` lists the near-orthogonal supercells (up to 8 cells)
  with their strain and uses the best; `--max-strain 0.01` accepts at most 1 %. Molecules move rigidly.
- **A general supercell**: `--matrix 1,0,0/1,2,0/0,0,1` (rows are the new a, b, c in the old ones).
- **The standard cells**: `--cell conventional` or `--cell primitive`.
- **Partly occupied sites**: `--keep A` (the CIF's disorder group); without it the reader lists them and stops.
- **A solid that is not molecular** with `--directory` becomes the project's molecule untyped: GAFF2 does not cover
  it; give it a force field that does (Force Field page), then **Build › Use Structure as Box**.
- **Analog parameters**: `--allow-analogs` (urea needs one, an improper, labelled in the parameter file).

### `molforge cleave`

Cleave a crystal along (h k l): list the distinct terminations (what each cuts, symmetric or polar, the dipole along the normal, the atoms on each face), then build the slab of the one chosen, with vacuum above it. Molecular crystals are cut between whole molecules; other solids through pymatgen.

```
molforge cleave PATH [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `PATH` | path | required | the structure file |
| `--hkl` | text | required | Miller indices: 001, 1-10, '1 1 0' or Miller-Bravais 0001 |
| `--termination` | integer | `1` | which termination (1 = the first listed) |
| `--layers` | integer | `3` | slab thickness in interplanar periods d(hkl) of the cell |
| `--vacuum` | number | `30` | Å of empty space above the slab |
| `--repeats` | text | `1,1` | repeats of the surface cell, e.g. 3,3 |
| `--asymmetric/--no-asymmetric` |  | `--no-asymmetric` | allow a termination whose faces differ (polar; dipole stated) |
| `--rectangular/--no-rectangular` |  | `--rectangular` | a rectangular surface supercell when the lattice is oblique |
| `--max-strain` | number | `0.0001` | --rectangular: the largest strain accepted |
| `--list` |  | `off` | only list the terminations |
| `--directory` | path | — | project: the slab becomes its periodic molecule (molecular crystals: typed per species) |
| `--keep` | text | — | the arrangement of partly occupied sites (CIF disorder group) |
| `--block` | text | — | the CIF data block |
| `--cell` | text | `as-read` | as-read \| conventional \| primitive: the cell the indices refer to |
| `--charges` | text | `resp` | molecular crystals with --directory: resp \| gasteiger \| ... |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | opt in to parmchk2 analog parameters (labelled) |
| `--name` | text | — | name (file stem) |

Lists the distinct terminations of a surface (h k l) and builds the slab of the one chosen, with vacuum above it. The
window's **Build › Cleave Surface…** (§3.9). Molecular crystals are cut between whole molecules (what each cut costs:
hydrogen bonds and close contacts per nm², the gap between the faces); other solids through pymatgen (bonds cut per
nm² per face). Each termination says whether the slab is symmetric, polar (its dipole along the normal per nm²) and
stoichiometric, and which atoms are on each face.

```
# only the terminations
molforge cleave quartz.cif --hkl 0001 --list

# termination 1, three periods thick, the surface cell repeated 2 x 2, 30 Å of vacuum, as the project's molecule
molforge cleave quartz.cif --hkl 0001 --termination 1 --layers 3 --repeats 2,2 --directory quartz_surface
```

Variations:
- **A polar surface** (NaCl (111)): a symmetric slab would be charged and is refused; `--asymmetric` builds the
  polar slab with its dipole stated.
- **An oblique surface lattice**: a rectangular surface supercell is used when an exact one exists (`--no-rectangular`
  keeps the oblique cell; `--max-strain 0.01` accepts up to 1 % to make it rectangular).
- **A molecular crystal** with `--directory`: the slab's molecules are typed per species (`--charges`,
  `--allow-analogs`), ready for **Build › Build Interface…**.

### `molforge morphology`

Predict a crystal's habit (ADR-0048). BFDH: the face families of largest interplanar spacing after the space group's reflection conditions, each grown at a rate 1/d_eff. With --attachment, the same faces grown at |E_att| = |E_latt − E_slice| from the force field, on the force field's relaxed crystal (strain against the CIF reported). Each habit is the Wulff shape of its rates, with each family's share of the surface and the aspect ratio. Writes the report (JSON), the shape (OBJ) and a picture (PNG) for each.

```
molforge morphology PATH [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `PATH` | path | required | the structure file |
| `--out` | path | — | folder for morphology_bfdh.json, .obj and .png (default: beside the CIF) |
| `--max-families` | integer | `15` | at most this many face families (ADR-0048 b) |
| `--d-fraction` | number | `0.3333333333333333` | only faces with d_eff &gt;= this × the largest |
| `--max-index` | integer | `4` | Miller indices searched up to this |
| `--keep` | text | — | the arrangement of partly occupied sites (CIF disorder group) |
| `--block` | text | — | the CIF data block |
| `--cell` | text | `as-read` | as-read \| conventional \| primitive: the cell the indices refer to |
| `--attachment/--no-attachment` |  | `--no-attachment` | also the attachment-energy habit, with the molecules typed by GAFF2 (molecular crystals) |
| `--charges` | text | `resp` | --attachment: resp \| gasteiger \| ... |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | --attachment: opt in to parmchk2 analog parameters (labelled) |
| `--threads` | integer | `4` | --attachment: LAMMPS threads |
| `--lattice` | text | `relaxed` | --attachment: relaxed (the force field's own cell, default) \| measured (the CIF's cell held fixed, positions minimised) \| as-given (the CIF's cell and positions, nothing minimised, as HABIT) |
| `--intermolecular` | path | — | --attachment: a published intermolecular potential (*.mfinter.toml: A/C or sigma/epsilon and charges per element or type) in place of the typed LJ and charges |

Predicts the habit a crystal grows in by BFDH (ADR-0048): each face's growth rate is taken as 1/d_eff, where d_eff
is its interplanar spacing after the space group's reflection conditions. A face whose reflection is systematically
absent takes the spacing of its first allowed multiple: urea's (100) uses (200), because of its 2₁ axis along a.
The habit is the Wulff shape of those rates. The report lists each face family with its multiplicity, d(hkl), the
order n, d_eff and its share of the surface, then the aspect ratio. BFDH uses geometry only, so no force field is
needed. It often gets right which faces appear, but less often their sizes in hydrogen-bonded crystals.
With `--attachment`, the molecules are typed with GAFF2 (as for `molforge crystal --directory`) and the crystal is
relaxed with the force field at 0 K: cell and positions, with the strain against the CIF reported and a warning
above 2 %. Each face family's slice of thickness d_eff is then cut at every whole-molecule cut. Its attachment energy
is E_att = E_latt − E_slice (Hartman and Bennema 1980), from LAMMPS single points with a 12 Å pair cutoff and no
tail correction. Each slice sits in a tall periodic cell with the Yeh–Berkowitz dipole term. The cut with the
smallest |E_att| sets the face's growth rate (as in HABIT); the other cuts are listed. Everything runs on this PC in
seconds to minutes.

```
# urea: {110}, {101} and {001}, with the report, the shape (OBJ) and a picture (PNG) beside the CIF
molforge morphology urea.cif

# more faces, and the files in their own folder
molforge morphology quartz.cif --max-families 25 --d-fraction 0.25 --out quartz_habit

# BFDH and the attachment-energy habit, GAFF2 with RESP charges
molforge morphology urea.cif --attachment --allow-analogs --out urea_habit
```

Variations:
- **Indices in another cell**: `--cell conventional` or `--cell primitive`. Indices refer to the cell used.
- **A shape that does not close** (too few faces in a low-symmetry crystal): raise `--max-families` or lower
  `--d-fraction`.

### `molforge stack`

Stack slabs along z: their lateral cells matched by surface supercells within a strain you accept (each slab's strain is printed), then placed with the gaps given and vacuum above. The first slab keeps its cell.

```
molforge stack SLABS … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `SLABS …` | text | required | slab files (.cjson, e.g. structures/&lt;name&gt;.cjson of a project where molforge cleave put them), bottom first |
| `--gap` | text | repeatable | Å between one slab's top atom and the next one's bottom atom (once for all, or once per gap) |
| `--vacuum` | number | `30` | Å of empty space above the top slab |
| `--max-strain` | number | `0.02` | the largest strain accepted to match a slab's cell (0.02 = 2 %) |
| `--max-cells` | integer | `12` | the largest surface supercell tried for each slab |
| `--match` | integer | `1` | which match (1 = the first listed: smallest area) |
| `--list` |  | `off` | only list the matches |
| `--directory` | path | — | project: the stack becomes its periodic molecule |
| `--name` | text | — | name (file stem) |

Stacks two or more slabs along z (the window's **Build › Stack Layers…**, §3.9). The slabs' lateral cells are
matched by surface supercells: each match lists, per slab, its supercell and the strain that makes it fit the first
slab's (rotation in the plane is free). The first slab keeps its cell; the others are strained onto it, molecules
moving rigidly. A slab cleaved from a molecular crystal and typed per species stays typed; other slabs come untyped,
and the stack is then typed as a whole.

```
# two slabs saved by molforge cleave --directory, bottom first (quoted: the names have brackets): list the
# matches within 3 % strain and 16 surface cells per slab
molforge stack "graphite/structures/graphite_(001)_slab.cjson" "nacl/structures/nacl_(100)_slab.cjson" --max-strain 0.03 --max-cells 16 --list

# the first match, 3.4 Å between the slabs, 30 Å of vacuum, as a project's molecule
molforge stack "graphite/structures/graphite_(001)_slab.cjson" "nacl/structures/nacl_(100)_slab.cjson" --max-strain 0.03 --max-cells 16 --gap 3.4 --directory stack
```

Variations:
- **More than two slabs**: give them bottom first; `--gap` once for every gap, or once per gap.
- **No match**: raise `--max-strain` (the strain is applied to the slab, so keep it small) or `--max-cells`.
- **Which slab keeps its cell**: the first. Put the stiffer one first (graphite here), so the softer one takes the
  strain.

### `molforge carbon`

Build graphene, AB-stacked graphite (a bulk box or a (001) slab) or a single- or multi-walled nanotube, periodic with no edges (ADR-0037). With --directory it is typed with GAFF2's aromatic carbon at charge 0, with parmchk2's ca-ca-ca-ca improper as the one analog accepted (labelled), and becomes the project's molecule.

```
molforge carbon KIND [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `KIND` | text | required | graphene \| graphite (bulk) \| slab (graphite (001) with vacuum) \| nanotube \| mwcnt |
| `--repeats` | text | `6,10` | graphene, graphite, slab: rectangular cells along x, y (4 atoms each; x is armchair, y zigzag) |
| `--layers` | integer | `4` | graphite (even, for the AB stacking to close) and slab: sheets |
| `--vacuum` | number | — | Å of empty box along z (graphene: 20, slab: 30) or across a tube (default: its diameter + 20) |
| `--chirality` | text | `10,10` | nanotube: n,m; mwcnt: the innermost armchair tube n,n |
| `--walls` | integer | `3` | mwcnt: walls, each (n + 5k, n + 5k), about 3.39 Å apart |
| `--tubes` | text | — | mwcnt: the walls given instead, innermost first, e.g. 5,5/10,10 |
| `--cells` | integer | `4` | nanotube, mwcnt: axial periods (the tube is periodic along z) |
| `--directory` | path | — | project: typed (GAFF2 ca, charge 0) and made its periodic molecule |
| `--name` | text | — | name (file stem) |

Builds graphene, AB-stacked graphite (a bulk box, or a (001) slab with vacuum) or a single- or multi-walled carbon
nanotube, periodic with no edges (ADR-0037). It prints the atoms, the box and the kind's geometry: the sheets and
their spacing, or each tube's (n, m), diameter, chiral angle and axial period. With `--directory` the structure is
typed with GAFF2's aromatic carbon `ca` at charge 0 and becomes the project's molecule. GAFF2 has no improper for a
carbon with three carbon neighbours; parmchk2's `ca-ca-ca-ca` (1.1 kcal/mol, the value of GAFF2's own aromatic
improper) is used and labelled as an analog, and no other analog is accepted. The model has no π polarisation, and
its label says so.

```
# a graphite (001) slab: 4 sheets, 6 x 10 rectangular cells (25.6 x 24.6 Å), 30 Å of vacuum, as a project's molecule
molforge carbon slab --repeats 6,10 --layers 4 --directory graphite_slab

# a (10,10) nanotube, 4 axial periods, periodic along its axis
molforge carbon nanotube --chirality 10,10 --cells 4
```

Variations:
- **Bulk graphite**: `molforge carbon graphite --layers 4`; the number of sheets must be even, so the ABAB stacking
  closes across the box.
- **A multi-walled tube**: `mwcnt --chirality 5,5 --walls 3` grows armchair walls (n + 5k, n + 5k) outward, 3.39 Å
  apart; `--tubes 5,5/10,10` gives the walls yourself, innermost first. Their axial periods must agree (armchair with
  armchair, zigzag with zigzag), or the command refuses.
- **The box around a tube**: `--vacuum` sets its width (default: the outer diameter + 20 Å).

### `molforge carbon-check`

The carbon model's check here (ADR-0037 §4): bulk AB graphite in NPT with x, y and z free, its interlayer spacing and density against the crystal's (Trucano and Chen 1975; within 2 %), its in-plane cell and the sheets' flatness reported; then a (10,10) nanotube, its diameter against the ideal and its bonds intact.

```
molforge carbon-check FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a new folder for the two runs and carbon_check.json |
| `--temperature` | number | `298.15` | K |
| `--equil-ps` | number | `200` | ps of NPT before averaging |
| `--avg-ps` | number | `1000` | ps averaged |
| `--threads` | integer | `8` | OpenMP threads of the local LAMMPS |
| `--lj` | text | `gaff` | the carbons' Lennard-Jones: gaff (GAFF1's ca, the graphite surface's) or gaff2 |

Runs the carbon model's check here (ADR-0037 §4), as the cellulose lattice check does for cellulose. Bulk AB
graphite (8 × 14 cells, 6 sheets, 2688 atoms) runs in NPT with x, y and z free and independent, Lennard-Jones only
(the model has no charges). Its interlayer spacing and density are compared with the crystal's (Trucano and Chen,
*Nature* 258 (1975) 136: a = 2.464 Å, c = 6.711 Å), and each must be within 2 %. The in-plane cell and each sheet's
out-of-plane spread are reported. Then a periodic (10,10) nanotube runs in NPT along its axis: its diameter against
the ideal one, and its bonds, none of which may stretch past 1.75 Å. The result is written to `carbon_check.json`
in the folder. The command exits with 3 if the check fails.

**The Lennard-Jones it checks.** By default (`--lj gaff`) the carbons take GAFF1's `ca` Lennard-Jones (σ 3.400 Å,
ε 0.086 kcal/mol, from AmberTools' `gaff.dat`), the graphite surface's. GAFF2's own `ca` (σ 3.315 Å, `--lj gaff2`)
packs the sheets too close: spacing 3.289 Å (−1.99 %) and density 2.357 g/cm³ (+4.27 %), a failed check. With
GAFF1's the check passes: spacing 3.373 Å (+0.54 %), density 2.288 g/cm³ (+1.22 %), in-plane a 2.443 Å (−0.87 %). The
record names the Lennard-Jones it tested, and **Build Interface…** accepts only a check of the surface's own.

```
# 200 ps of NPT, then 1 ns averaged, for each; about 1.5 h on 10 threads
molforge carbon-check carbon_check --threads 10
```

### `molforge polymer`

Repeat unit -&gt; chain -&gt; GAFF2 (or UFF) types and charges from a 3-unit oligomer -&gt; packed box -&gt; protocol. Long chains (above 200 atoms, or --conformation walk) get their shapes from a self-avoiding walk over the backbone torsions, each chain its own: one embedding of a whole long chain folds it into a globule.

```
molforge polymer DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--repeat` | text | required | repeat unit SMILES with [*:1] (head) and [*:2] (tail), e.g. '[*:1]OCC[*:2]' |
| `--units` | integer | `20` | repeat units per chain |
| `--chains` | integer | `10` | chains in the box |
| `--name` | text | `polymer` | name (file stem) |
| `--head-cap` | text | `[*][H]` | end cap on the head, a SMILES with one [*] |
| `--tail-cap` | text | `[*][H]` | end cap on the tail |
| `--tacticity` | text | `none` | none \| isotactic \| syndiotactic \| atactic |
| `--density` | number | `0.5` | initial packing density (g/cm3); NPT compresses it |
| `--temperature` | number | `298.15` | K |
| `--pressure` | number | `1` | atm |
| `--nvt-ps` | number | `10` | NVT warm-up length (ps) |
| `--npt-ps` | number | `200` | NPT length (ps) |
| `--charges` | text | `resp` | resp (on a 3-unit oligomer, unit charges constrained to zero) \| gasteiger \| qeq (with --forcefield uff or dreiding: QEq on the oligomer, shifted) |
| `--charge-scheme` | text | `unit` | unit (constrained fit) \| shift (unconstrained, blocks shifted to zero) |
| `--max-qm-minutes` | number | `0` | RESP: stop before any HF calculation if the estimate is above this |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | opt in to parmchk2 analog parameters (labelled) |
| `--seed` | integer | `61453` | random seed (the same seed gives the same result) |
| `--forcefield` | text | `gaff2` | gaff2 \| uff \| dreiding (Si or B backbones such as PDMS, ADR-0043) |
| `--packing` | text | `auto` | auto \| melt \| packmol: long chains that don't fit a Packmol box at --density are placed whole at --melt-density and pushed apart with soft pairs in LAMMPS (melt; auto with LAMMPS installed), or packed dilute by Packmol (packmol) |
| `--melt-density` | number | `0.8` | g/cm3, the density long chains are placed at (--packing melt) |
| `--conformation` | text | `auto` | walk (each chain's backbone torsions drawn one by one, each chain its own shape) \| etkdg (one embedding, copies) \| auto (walk above 200 atoms per chain) |
| `--walk-T` | number | `300` | K, the temperature of the walk's torsion statistics |

A linear polymer: the repeat unit is a SMILES with `[*:1]` at the head and `[*:2]` at the tail. GAFF2 types and
RESP charges come from a 3-unit oligomer (the middle unit is the chain's repeat unit), so every chain atom has
the environment it has in the chain.

```
# poly(ethylene oxide), 10 chains of 20 units
molforge polymer peo --repeat "[*:1]OCC[*:2]" --units 20 --chains 10 --name peo

# atactic polystyrene, methyl end caps, a longer NPT
molforge polymer ps --repeat "[*:1]CC([*:2])c1ccccc1" --tacticity atactic --head-cap "[*]C" --tail-cap "[*]C" --npt-ps 500

# PDMS with trimethylsilyl ends, in UFF (GAFF2 has no silicon)
molforge polymer pdms --forcefield uff --repeat "[*:1][Si](C)(C)O[*:2]" --head-cap "[*]C" --tail-cap "[*][Si](C)(C)C"
```

Variations:
- **Charges:** `--charge-scheme unit` (default) constrains each unit to zero charge in the fit; `shift` fits freely
  and shifts each block to zero afterwards. `--charges gasteiger` for a preview.
- **Packing:** short chains are packed loose by Packmol (`--density 0.5`) and the NPT compresses the box; for long
  chains give the NPT more time.
- **Long chains** (`--packing auto`, the default): when a chain is too long for a Packmol box at `--density`, the
  chains are placed whole at `--melt-density` (default 0.8 g/cm³) and pushed apart in LAMMPS with soft pairs and
  the bonded terms on (20 ps, about a minute for 5,000 atoms). This is the "slow push-off" of Auhl et al., J. Chem.
  Phys. 119, 12718 (2003). Each chain keeps the size the walk gave it. A dilute Packmol box would let each chain
  collapse on itself before the NPT compressed it: ten 40-unit polyisoprene chains fell to a third of their
  measured size. The pushed box is checked for bonds through rings and placed again if it has any.
  `--packing packmol` keeps the dilute Packmol route, and `auto` falls back to it, with a warning, when LAMMPS isn't
  installed.
- **Chain shapes:** chains of more than 200 atoms are built by the chain walk (§3.7), each chain its own shape;
  `--conformation walk` uses it for shorter chains too, `--conformation etkdg` turns it off, and `--walk-T` sets
  the temperature of its torsion statistics.
- `--seed` changes the tacticity draw and the packing.
- **Force field:** `--forcefield uff` for a silicon or boron backbone. The 3-mer is typed and charged with UFF, and the
  chain is typed by UFF directly; MolForge stops if the chain's types differ from the 3-mer's.

The command prints `Run it with: molforge run DIRECTORY`; it does not run LAMMPS itself.

### `molforge copolymer`

Monomers + sequence statistics -&gt; chains, each with its own sequence -&gt; GAFF2 types and charges from each monomer's homopolymer, junction types from cross-trimers -&gt; packed box -&gt; protocol (ADR-0041).

```
molforge copolymer DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--monomer` | text | required | NAME=SMILES, repeatable: a repeat unit with [*:1] (head) and [*:2] (tail); a grafting monomer also has [*:3] |
| `--units` | integer | `20` | backbone units per chain (random, terminal, pattern, gradient) |
| `--chains` | integer | `10` | chains in the box, each with its own sequence |
| `--random` | text | — | random (Bernoulli) copolymer at this composition, e.g. S=0.25,B=0.75 |
| `--terminal` | text | — | terminal model: reactivity ratios r_ij as 'i,j=r;j,i=r' (with --feed, --ratios-source) |
| `--feed` | text | — | terminal model: the initial feed, e.g. S=0.5,M=0.5 |
| `--ratios-source` | text | — | terminal model: where the reactivity ratios come from |
| `--conversion` | number | `0` | terminal model: the batch's final conversion (0 = no drift) |
| `--pattern` | text | — | a repeating pattern of monomer names, e.g. A,B (alternating) |
| `--blocks` | text | — | blocks in order, e.g. A:50,B:50 |
| `--gradient` | text | — | composition at the head and the tail, e.g. 'S=0.9,B=0.1;S=0.1,B=0.9' |
| `--sequence-file` | path | — | explicit sequences: one per line, names separated by '-' |
| `--graft` | text | — | the grafting monomer's name (its SMILES has [*:3]) |
| `--side` | text | — | graft: side chains of one monomer, NAME:UNITS, e.g. E:10 |
| `--side-random` | text | — | graft: random side chains at this composition (with --side-units) |
| `--side-units` | integer | `10` | graft: units per side chain (with --side-random) |
| `--graft-every` | integer | `0` | graft: every m-th backbone unit is grafted (0 = as the backbone draws) |
| `--graft-offset` | integer | `1` | graft: the first regular graft point (0-based; never an end) |
| `--side-cap` | text | `[*][H]` | graft: the cap on each side chain's free end |
| `--name` | text | `copolymer` | name (file stem) |
| `--head-cap` | text | `[*][H]` | end cap on the backbone's head |
| `--tail-cap` | text | `[*][H]` | end cap on the backbone's tail |
| `--tacticity` | text | `none` | none \| isotactic \| syndiotactic \| atactic |
| `--density` | number | `0.5` | initial packing density (g/cm3); NPT compresses it |
| `--temperature` | number | `298.15` | K |
| `--pressure` | number | `1` | atm |
| `--nvt-ps` | number | `10` | NVT warm-up length (ps) |
| `--npt-ps` | number | `200` | NPT length (ps) |
| `--charges` | text | `resp` | resp (each monomer's 3-unit homopolymer) \| gasteiger (preview) |
| `--dispersion` | text | `auto` | auto \| tail \| cut \| pppm/disp \| switched; auto treats a melt packed dilute because a chain is long as bulk (tail) |
| `--check-junctions/--no-check-junctions` |  | `--no-check-junctions` | also RESP on each pair's cross-trimers A-B-A and B-A-B, and report how far the junction moves the charges |
| `--max-qm-minutes` | number | `0` | RESP: stop before any HF calculation if the estimate is above this |
| `--packing` | text | `auto` | auto \| melt \| packmol: long chains that don't fit a Packmol box at --density are placed whole at --melt-density and pushed apart with soft pairs in LAMMPS (melt; auto with LAMMPS installed), or packed dilute by Packmol (packmol) |
| `--melt-density` | number | `0.8` | g/cm3, the density long chains are placed at (--packing melt) |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | opt in to parmchk2 analog parameters (labelled) |
| `--charges-from` | text | — | an earlier copolymer project (or its system/copolymer_ff.json): reuse its homopolymers' types and charges when SMILES, caps and charge method match; a mismatch is refused |
| `--seed` | integer | `61453` | random seed (the same seed gives the same result) |

Copolymer chains (ADR-0041): several monomers, each a repeat unit with `[*:1]` and `[*:2]`; each chain draws its own
sequence. Every monomer's types and charges come from its own 3-unit homopolymer, so any sequence is neutral, and
atoms whose GAFF2 type changes next to another monomer are found by typing the cross-trimers. The sequences and their
statistics go to `system/sequence.json`; the junction types and the charge report to `system/copolymer_ff.json`.

```
# a random styrene / n-butyl acrylate copolymer, 25 % styrene, 10 chains of 40 units
molforge copolymer psba --monomer "S=[*:1]CC([*:2])c1ccccc1" --monomer "B=[*:1]CC([*:2])C(=O)OCCCC" --random S=0.25,B=0.75 --units 40 --chains 10 --allow-analogs

# a comb: a methacrylate backbone with a PEO side chain on every third unit
molforge copolymer comb --monomer "M=[*:1]CC(C)([*:2])C(=O)OC" --monomer "G=[*:1]CC(C)([*:2])C(=O)OCC[*:3]" --monomer "E=[*:1]OCC[*:2]" --random M=1 --graft G --graft-every 3 --side E:10 --side-cap "[*]C" --units 30 --chains 6 --allow-analogs
```

Variations:
- **Architectures** (one of): `--random S=0.25,B=0.75`; `--terminal "S,B=0.52;B,S=0.46" --feed S=0.5,B=0.5
  --ratios-source "..." --conversion 0.8` (Mayo–Lewis; chains made later in the batch have another composition);
  `--pattern A,B` (alternating, or any repeat); `--blocks A:50,B:50`; `--gradient "S=0.9,B=0.1;S=0.1,B=0.9"`;
  `--sequence-file FILE` (one sequence per line, names separated by `-`; `--chains` the number of lines, or one
  line for every chain).
- **Graft copolymers:** a grafting monomer has `[*:3]` where the side chain joins. `--graft G` with `--side E:10` (one
  monomer) or `--side-random E=0.5,P=0.5 --side-units 10`; `--graft-every 3` places a side chain on every third
  backbone unit, otherwise where the backbone's statistics put G. The ends are never grafted.
- **Junction check:** `--check-junctions` also fits RESP on each pair's cross-trimers (A‑B‑A and B‑A‑B) and reports
  how far the junction moves each unit's charges and dipole: two more RESP fits per pair.
- **Packing:** the chains go into Packmol as rigid coils. When the box at `--density` is not at least 1.25 times the
  longest chain's span, the chains are placed whole at `--melt-density` and pushed apart in LAMMPS, as for
  `polymer` (`--packing auto`). With `--packing packmol`, or without LAMMPS, the box is packed at the density at
  which it fits instead; when Packmol cannot place all the chains, it tries again at 0.6 of the density (three tries
  in all). Such a box is still treated as bulk (tail correction); NPT compresses it. If all three fail, the
  sequences and charges are kept: run again with a lower `--density` and `--charges-from` the project.
- `--seed` changes every sequence draw and the packing.

The command prints `Run it with: molforge run DIRECTORY`; it does not run LAMMPS itself.

### `molforge copolymer-check`

The junction check (ADR-0041 §2) on a built copolymer project: RESP on each pair's cross-trimers, each middle unit's charges against its homopolymer's. Finished ORCA runs here are reused; the result goes into system/copolymer_ff.json. The copolymer's own types and charges are not changed.

```
molforge copolymer-check DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--qm` | text | repeatable | TRIMER=FOLDER: a cross-trimer's QM bundle copied back, e.g. S-B-S=results/&lt;bundle id&gt; (repeatable); cross-trimers without one run their HF steps here |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | opt in to parmchk2 analog parameters (labelled) |

The junction check on a copolymer project already built, by itself: RESP on each pair's cross-trimers, and how far
the junction moves each middle unit's charges and dipole against its homopolymer's. Use it when the build ran
without `--check-junctions`, or when the check stopped. ORCA runs already finished in the project are reused. The
result goes into `system/copolymer_ff.json`; the copolymer's own types and charges are not changed.

```
# finish a check here
molforge copolymer-check psba --allow-analogs

# with one cross-trimer's HF steps run on a cluster (copolymer-check-bundle)
molforge copolymer-check psba --qm S-B-S=psba/results/qm-check_SBS-20261212-084321 --allow-analogs
```

### `molforge copolymer-check-bundle`

The junction check's HF/6-31G* steps (ADR-0041 §2) as QM job bundles you run on a cluster yourself, one per cross-trimer of a built copolymer project. MolForge makes no connection. Finish with `molforge copolymer-check`.

```
molforge copolymer-check-bundle DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | the allocation the jobs are charged to (named in each job script) |
| `--trimer` | text | repeatable | only this cross-trimer, e.g. S-B-S (repeatable; default: every cross-trimer of the project) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores ORCA uses |
| `--walltime` | integer | `240` | minutes per job |
| `--resp-hf-window` | number | `3` | kcal/mol window of xtb conformers that get an HF single point |
| `--allow-analogs/--no-allow-analogs` |  | `--no-allow-analogs` | the check's typing takes parmchk2 analogs (labelled), as the build did; written into the finishing command |

The junction check's HF/6-31G* steps as QM job bundles, one per cross-trimer, to run on a cluster yourself. Each
bundle's README ends with the `copolymer-check` command that finishes the check from the copied-back results.

```
molforge copolymer-check-bundle psba --cluster mycluster --account hpc_alloc_B --trimer S-B-S --partition single --walltime 180 --allow-analogs
```

Variations:
- Without `--trimer`, every cross-trimer of the project gets a bundle.
- `--cores` (default 16) and `--walltime` (minutes) set each job's request; the README shows the projected SUs and
  what the scheduler holds at submission.

### `molforge crosslink`

Amine + epoxy -&gt; reaction templates from model compounds -&gt; packed mixture -&gt; cured network -&gt; protocol.

```
molforge crosslink DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--amine` | text | required | amine hardener SMILES |
| `--epoxy` | text | required | epoxy resin SMILES |
| `--n-amine` | integer | required | amine molecules in the box |
| `--n-epoxy` | integer | required | epoxy molecules in the box |
| `--amine-model` | text | — | smaller model compound for the amine's reactive end (default: the monomer) |
| `--epoxy-model` | text | — | smaller model compound for the epoxy's reactive end |
| `--engine` | text | `bond/react` | bond/react (one LAMMPS run) \| loop (scripted; see ADR-0019) |
| `--density` | number | `1` | packing density (g/cm3); the cure runs at this density |
| `--target` | number | `0.9` | stop at this conversion of the epoxide groups |
| `--cure-temperature` | number | `500` | K; a simulation setting, not a cure schedule |
| `--max-ps` | number | `200` | stop the cure after this much simulated time |
| `--charges` | text | `resp` | resp \| gasteiger (preview only) |
| `--max-qm-minutes` | number | `0` | RESP: stop before any HF calculation if one molecule's estimate is above this |
| `--temperature` | number | `298.15` | K, for the protocol written for the cured network |
| `--npt-ps` | number | `200` | NPT length (ps) |
| `--accel` | text | `gpu` | gpu \| omp \| cpu |
| `--threads` | integer | `4` | CPU threads LAMMPS uses |
| `--seed` | integer | `4928459` | random seed (the same seed gives the same result) |
| `--cluster` | text | — | do not cure here: export the cure as a job bundle for this cluster profile (bond/react only); read it back with `molforge import-cure` |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--ntasks` | integer | `1` | MPI tasks (or cores) per job |
| `--cpus-per-task` | integer | `1` | threads per MPI task |
| `--gpus` | integer | `0` | GPUs per job |
| `--walltime` | integer | `60` | minutes (with --cluster) |
| `--account` | text | — | the allocation the cure bundle is charged to (required with --cluster; named in the job script) |

An epoxy–amine network: reaction templates from model compounds, a packed mixture, a cure to the target conversion,
then a protocol for the cured network. Chapter 6 explains the recipe and the two engines.

```
# DGEBA + IPDA, stoichiometric (2 epoxy groups per molecule, 4 amine hydrogens)
molforge crosslink dgeba_ipda --epoxy "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1" --amine "CC1(C)CC(N)CC(C)(CN)C1" --n-epoxy 40 --n-amine 20

# the same with small model compounds for the reactive ends (faster RESP for the templates)
molforge crosslink dgeba_ipda --epoxy "..." --amine "..." --n-epoxy 40 --n-amine 20 --epoxy-model "COCC1CO1" --amine-model "CC(C)N"
```

Variations:
- **Engine:** `--engine bond/react` (default; one LAMMPS run with fix bond/react) or `--engine loop` (MolForge
  forms bonds between short LAMMPS runs; see ADR-0019).
- **How far:** `--target 0.95` for a higher conversion, `--max-ps 400` to allow more time, `--cure-temperature 550` to
  speed it up (a simulation setting, not a cure schedule).
- **Cure on a cluster:** `--cluster mycluster --account hpc_alloc_A --gpus 1 --walltime 240` writes a cure bundle
  instead of curing here (bond/react only). After it ran: `molforge import-cure DIRECTORY JOB_ID`.
- **Preview:** `--charges gasteiger`. A network on preview charges cannot run a property protocol.

### `molforge dioxaborolane-network`

The dioxaborolane vitrimer of ADR-0053 (Röttger 2017 PMMA V1): copolymer chains with pendant dioxaborolanes and bis-dioxaborolane crosslinkers, typed (GAFF2 with the accepted boron set), packed, and exported as a cure bundle (compression, then the metathesis cure; the released dioxaborolane removed on import). No connection is made; read it back with `molforge import-cure`.

```
molforge dioxaborolane-network DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--chains` | integer | `8` | copolymer chains (PMMA V1: 8) |
| `--units` | integer | `153` | units per chain (PMMA V1, Mn 22 kg/mol: 117 MMA + 36 pendant) |
| `--pendant-fraction` | number | `0.23529411764705882` | fraction of pendant dioxaborolane units (V1: 3.3/1 MMA) |
| `--crosslinkers` | integer | `16` | bis-dioxaborolane crosslinkers (2.2 wt %% for 8 V1 chains) |
| `--density` | number | `1` | g/cm3 to pack at; lower when the chains need it, NPT compresses it |
| `--packing` | text | `auto` | auto \| melt \| packmol: when the chains don't fit a Packmol box at --density, auto (with LAMMPS) places them whole at --melt-density and pushes them apart; packmol packs a dilute box |
| `--melt-density` | number | `0.8` | g/cm3 for the melt placement |
| `--target` | number | `0.95` | stop at this fraction of the crosslinker ends reacted |
| `--cure-temperature` | number | `500` | K, for the compression and the cure |
| `--compress-ps` | number | `500` | NPT at 1 atm before the first reaction |
| `--max-ps` | number | `500` | stop the cure after this much simulated time |
| `--charges` | text | `resp` | resp \| gasteiger (preview only) |
| `--max-qm-minutes` | number | `0` | RESP: stop before any HF calculation whose estimate is above this |
| `--seed` | integer | `61453` | the chains' sequences and shapes |
| `--cluster` | text | required | cluster profile: the cure runs there as one job bundle |
| `--account` | text | required | the allocation the cure bundle is charged to |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--ntasks` | integer | `16` | MPI tasks (or cores) per job |
| `--gpus` | integer | `0` | GPUs per job |
| `--walltime` | integer | `720` | minutes |
| `--replica` | integer | `0` | build replica network k (2, 3, ...) of the project's network instead: its builder again with seeds + k - 1, the same cure; import-cure stores it |

The dioxaborolane vitrimer (§6.7): copolymer chains with pendant dioxaborolanes and bis-dioxaborolane crosslinkers,
typed with the accepted boron set, packed, and exported as one cure bundle (NPT compression, then the metathesis
cure). The defaults are Röttger's PMMA V1 sample. MolForge makes no connection.

```
molforge dioxaborolane-network pmma_v1 --cluster mycluster --account hpc_alloc_B
molforge dioxaborolane-network pmma_small --chains 2 --units 40 --crosslinkers 4 --charges gasteiger --cluster mycluster --account hpc_alloc_B
```

Read it back with `molforge import-cure pmma_v1 <job id>`.

### `molforge import-cure`

Read back a cure that ran on the cluster from a bundle: the cured network becomes the project's system (a replica network's cure is stored as that replica's network instead).

```
molforge import-cure DIRECTORY JOB_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB_ID` | text | required | the job's id, as `molforge jobs` lists it |
| `--from` | path | — | the folder copied back from the cluster (default: results/&lt;job id&gt;/ in the project) |
| `--temperature` | number | `298.15` | K, for the protocol written for the cured network |
| `--npt-ps` | number | `200` | NPT length (ps) |

The second half of `crosslink --cluster`: reads the cured network from the bundle folder you copied back, makes it
the project's system and writes the protocol for it.

```
# the bundle folder was copied back into results/<job id>/
molforge import-cure dgeba_ipda 20261128-143200-9b1d0e

# the folder is somewhere else
molforge import-cure dgeba_ipda 20261128-143200-9b1d0e --from D:\copied\20261128-143200-9b1d0e
```

Variations: `--temperature 300 --npt-ps 500` set the protocol written for the cured network.

### `molforge adopt-final`

Make a finished job's final configuration (final.data) the project's box: positions, cell and image flags, with types, charges and bonds unchanged. Use it after equilibrating a melt or a glass, so that property protocols start from it. A job run on a cluster must be copied back into results/&lt;job id&gt;/ first. With --replica k (k &gt;= 2), the configuration becomes replica k's starting state and the project's box is left alone: equilibrate one melt per replica and each replica of a property protocol starts from its own.

```
molforge adopt-final DIRECTORY JOB_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB_ID` | text | required | the job's id, as `molforge jobs` lists it |
| `--replica` | integer | `1` | 2, 3, ...: store it as that replica's starting state instead of making it the project's box |

Makes a finished job's final configuration (its `final.data`) the project's box, so that the next protocols start
from it: the positions, the box and the image flags change; the types, charges, bonds and parameters do not. Use it
after equilibrating a polymer melt, before a Tg scan or another property protocol. The file must hold the same
atoms in the same order with the same bonds; a reacting run's network is read with `import-cure` instead.

```
# a job run here (jobs/<job id>/), or copied back from a cluster into results/<job id>/
molforge adopt-final psba50 20261211-180412-3c9e1f
```

With `--replica k` (k = 2, 3, ...), the configuration becomes replica k's starting state for property protocols
(stored in `system/networks/net<k>/`) and the project's box is left alone. With three melt replicas, each replica
of a Tg scan then starts from its own melt:

```
molforge adopt-final psba50 20261212-102919-0ec5fb
molforge adopt-final psba50 20261212-102919-d30dd6 --replica 2
molforge adopt-final psba50 20261212-102920-0740ae --replica 3
```

## 11.5 Force fields and charges

RESP on a cluster, the penalty audit, fitted terms, Si/B barriers, UFF 1-4 scaling (Chapter 4).

### `molforge qm-bundle`

Export the HF/6-31G* steps of RESP for the project's molecule as a job bundle you run on a cluster yourself. MolForge makes no connection. Finish with `molforge import-qm`.

```
molforge qm-bundle DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--orca-setup` | text | repeatable | shell line that puts ORCA on PATH in a job, e.g. "module load orca" (repeatable; remembered in the cluster profile) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores ORCA uses |
| `--walltime` | integer | `240` | minutes |
| `--account` | text | required | the allocation the job is charged to (named in the job script) |
| `--resp-hf-window` | number | `3` | kcal/mol window of xtb conformers that get an HF single point |

When RESP is too long for this PC: writes the HF/6-31G* steps of RESP for the project's molecule as a bundle you run
on the cluster. The conformer search (xtb) runs here first.

```
molforge qm-bundle ethanol_box --cluster mycluster --account hpc_alloc_A --orca-setup "module load orca/6.0.1"
```

Variations: `--cores 32 --walltime 480` for a large molecule; `--orca-setup` is repeatable and remembered in the
cluster profile, so it is needed only once. Finish with `molforge import-qm`.

### `molforge import-qm`

Finish RESP from a QM bundle you ran on a cluster: checks, ESP and the fit run on this computer.

```
molforge import-qm DIRECTORY BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE_ID` | text | required | the bundle's id: its folder name under `bundles/` |
| `--from` | path | — | the copied-back folder (default: results/BUNDLE_ID/ in the project) |
| `--resp-hf-window` | number | `3` | the window the bundle was exported with |

Finishes RESP from a QM bundle: checks the outputs, computes the ESP and fits the charges here.

```
molforge import-qm ethanol_box qm-ethanol-20261128-110000
molforge import-qm ethanol_box qm-ethanol-20261128-110000 --from D:\copied\qm-ethanol-20261128-110000
```

`--resp-hf-window` must be the window the bundle was exported with (default 3.0).

### `molforge cellulose-qm-bundle`

The RESP QM steps of cellulose I-beta's cellotetraose (ADR-0032) as a job bundle you run on a cluster yourself. The oligomer is cut from the CIF's crystal; MolForge makes no connection. Finish with `molforge cellulose-prepare`.

```
molforge cellulose-qm-bundle DIRECTORY CIF [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `CIF` | path | required | — |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | the allocation to charge (named in the job script) |
| `--keep` | text | `A` | the hydroxyl arrangement of the CIF's partly occupied sites |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores ORCA uses |
| `--walltime` | integer | `1440` | minutes |
| `--resp-hf-window` | number | `3` | kcal/mol window of xtb conformers that get an HF single point |

Cellulose Iβ for interfaces (ADR-0032): reads your crystal file (Nishiyama et al. 2002; MolForge ships no
coordinates), cuts the capped cellotetraose from it, and writes the HF/6-31G* steps of its RESP as a bundle you run on
the cluster. The conformer search (xtb) runs here first. A file with several data blocks is read from the first block
with complete atoms (the paper's neutron block); deuterium sites are read as hydrogen.

```
molforge cellulose-qm-bundle cellulose_proj "D:\papers\cellulose_Ib.cif" --cluster mycluster --account hpc_alloc_A
```

Variations: `--keep B` for the other hydroxyl arrangement; `--cores 32 --walltime 2880` if the README's estimate is
longer than the wall time. The README's last step is the `molforge cellulose-prepare` line for this bundle.

### `molforge cellulose-prepare`

Type and charge cellulose I-beta from its cellotetraose (RESP, three residue groups constrained to zero) and save the prepared file the Build Interface dialog lists. The lattice check (ADR-0032 section 3) comes next.

```
molforge cellulose-prepare DIRECTORY CIF [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `CIF` | path | required | — |
| `--keep` | text | `A` | the hydroxyl arrangement of the CIF's partly occupied sites |
| `--qm-results` | path | — | the cellulose QM bundle copied back (results/&lt;bundle id&gt;); without it, RESP's QM runs here |
| `--face` | text | `110` | the default face: 110, 1-10 or 100 |
| `--out` | path | — | default: system/surfaces/cellulose_ib.json |

Types and charges cellulose Iβ from its cellotetraose (RESP with three residue groups held at zero charge), and
saves `system/surfaces/cellulose_ib.json`, which **Build › Build Interface…** lists once its lattice check
has passed.

```
molforge cellulose-prepare cellulose_proj "D:\papers\cellulose_Ib.cif" --qm-results cellulose_proj\results\qm-cellotetraose-20261203-230000
```

Without `--qm-results`, RESP's QM steps run on this PC.

### `molforge carbon-qm-bundle`

Export the RESP QM steps (HF/6-31G*) of oxidised graphite's groups as job bundles you run on a cluster yourself: each group on coronene, closed-shell (ADR-0037). MolForge makes no connection. Finish each with `molforge carbon-charges`.

```
molforge carbon-qm-bundle DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | the allocation to charge (named in the job script) |
| `--group` | text | repeatable | OH, COOH or epoxide (repeatable; default: all three) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores ORCA uses |
| `--walltime` | integer | `240` | minutes |
| `--resp-hf-window` | number | `3` | kcal/mol window of xtb conformers that get an HF single point |

Exports the RESP steps of oxidised graphite's groups (ADR-0037) as QM bundles to run on a cluster: hydroxyl,
carboxyl and epoxide, each on coronene. A hydroxyl or carboxyl alone on a sheet leaves an unpaired electron, which
RESP cannot fit, so its model compound carries a hydrogen on the para carbon of the same ring. The hydrogen is
only in the model. MolForge makes no connection; each bundle's README names the account and the projected SUs.

```
# all three groups, 8 cores each
molforge carbon-qm-bundle myproject --cluster mycluster --account hpc_alloc_A --cores 8
```

### `molforge carbon-charges`

Fit RESP for one group of oxidised graphite from its QM results (``carbon-qm-bundle``) and keep the charges in system/surfaces/graphite_ox_charges.json: the group and its sheet carbon(s) neutral, the rest of the sheet 0.

```
molforge carbon-charges DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--group` | text | required | OH, COOH or epoxide |
| `--qm-results` | path | required | the QM bundle's folder copied back from the cluster |

Fits RESP for one group from its QM bundle's results, copied back from the cluster. The group and the sheet
carbon(s) it is bonded to are held to a neutral total, an epoxide's two carbons to one charge. The charges are kept
in `system/surfaces/graphite_ox_charges.json`; in an oxidised slab every other sheet carbon stays at 0.

```
molforge carbon-charges myproject --group OH --qm-results myproject/results/qm-coronene_OH-20261209-235942
```

### `molforge cellulose-bond-fit`

Fit cellulose's ring bond rest lengths (c6-c6, c3-c6, c6-os; k kept) to a held QM geometry of an oligomer cut from the crystal (ADR-0032). The force field side holds the same dihedrals.

```
molforge cellulose-bond-fit DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--qm-xyz` | path | required | the held QM optimisation (xyz, in the order of the oligomer MolForge cuts from the crystal) |
| `--residues` | integer | `2` | residues of the oligomer: 2 (cellobiose) or 4 |
| `--charges` | path | — | the oligomer's charges: a LAMMPS data file of it, or one number per line; without it, RESP runs here |
| `--source` | text | — | where the QM geometry came from (kept with the fit) |
| `--prepared` | path | — | default: system/surfaces/cellulose_ib.json |
| `--apply/--no-apply` |  | `--no-apply` | keep the fit in the prepared file |

Fits the rest lengths of cellulose's ring bonds (`c6-c6`, `c3-c6`, `c6-os`; the force constants stay GAFF2's) to a
QM optimisation of an oligomer cut from the crystal. The QM run must hold the oligomer's glycosidic, ω and hydroxyl
torsions at the crystal's values, and the force field side holds the same ones. `--apply` keeps the fit in the
prepared file. The lattice check must then be run again; until it passes, the surface is refused.

```
molforge cellulose-bond-fit cellulose_proj --qm-xyz cellulose_proj\qm\cellobiose_held.xyz --residues 2 --apply
```

Without `--charges`, the oligomer's RESP charges are computed on this PC.

### `molforge cellulose-ring-bundle`

The cellulose ring-bond QM job (held cellotetraose for the fit; cellobiose frequencies for the ring check) as a bundle you run on a cluster yourself. MolForge makes no connection.

```
molforge cellulose-ring-bundle DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | the allocation to charge (named in the job script) |
| `--partition` | text | `single` | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores per QM job |
| `--hours` | integer | `14` | wall time per job, in hours |
| `--qm-results` | path | — | the cellulose QM bundle the prepared file was made from (results/&lt;id&gt;); the cellotetraose's RESP is redone from it |
| `--bio-start` | path | — | cellobiose start geometry (xyz); default: the crystal's |
| `--bio-charges` | path | — | cellobiose charges (LAMMPS data or a column); default: RESP here |
| `--prepared` | path | — | default: system/surfaces/cellulose_ib.json |

The QM checks of the ring-bond fit, as a job bundle you run on a cluster:
- a cellotetraose optimised with its 24 torsions held, so the fit can be repeated on its interior residues;
- a cellobiose optimised freely with frequencies, for the ring check.

The README shows the allocation and the projected SUs.

```
molforge cellulose-ring-bundle cellulose_proj --cluster mycluster --account hpc_alloc_A --qm-results cellulose_proj\results\qm-cellotetraose-20261203-230000
```

`--qm-results` is the cellulose QM bundle the prepared file was made from. The cellotetraose's charges are fitted
again from it, and must give the prepared file's charges back.

### `molforge cellulose-ring-import`

Fit and check a finished cellulose ring-bond QM bundle (copied back into results/&lt;id&gt;/).

```
molforge cellulose-ring-import DIRECTORY BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE_ID` | text | required | the bundle's id: its folder name under `bundles/` |
| `--from` | path | — | the copied-back folder |
| `--apply/--no-apply` |  | `--no-apply` | keep the cellotetraose fit in the prepared file |

Reads a finished ring-bond bundle back. It writes a report (`results/<id>/ringqm_report.json`) with:
- the fit on the cellotetraose's interior residues;
- the ring check with GAFF2's and with the fitted rest lengths.

```
molforge cellulose-ring-import cellulose_proj ringqm-20261205-120000
```

Add `--apply` to keep the cellotetraose fit in the prepared file.

### `molforge audit`

The penalty audit: every term parmchk2 filled by analogy, how often it acts, and the fit plans.

```
molforge audit DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | optional | a project (its box, e.g. a cured network) |
| `--smiles` | text | — | audit this molecule instead (typed here with GAFF2) |
| `--min-penalty` | number | `0` | list analog terms from this penalty |

The penalty audit (§4.12): every term parmchk2 filled by analogy, its penalty, how often it acts in the box, and the
fit plans that would replace the estimated terms with fitted ones.

```
molforge audit dgeba_ipda
molforge audit --smiles "C1CC2(CC1)OCCO2"
molforge audit dgeba_ipda --min-penalty 10
```

Each plan has an id (for example `dihedral c3-cx`) that `molforge fit-export --plan` takes.

### `molforge fit-export`

A Fit Term QM bundle for one plan (with the ring check of the same model compound). No connection.

```
molforge fit-export DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--plan` | text | required | the plan to run, e.g. "dihedral c3-cx" |
| `--smiles` | text | — | the molecule the terms come from (else the project's box) |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | allocation the QM job is charged to |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores per QM job |
| `--hours` | integer | `3` | wall time per job, in hours |
| `--level` | text | — | QM level (default MolForge's torsion_fit.LEVEL) |

A Fit Term QM bundle for one plan from `molforge audit`: the scan of the term, and the ring check on the same model
compound. MolForge makes no connection.

```
molforge fit-export dgeba_ipda --plan "dihedral c3-cx" --cluster mycluster --account hpc_alloc_A
```

Variations: `--smiles` takes the terms from another molecule than the project's box; `--cores 32 --hours 6` for a
larger compound; `--level` changes the QM level (default: MolForge's torsion-fit level).

### `molforge fit-import`

Fit and check a finished Fit Term bundle (copied back into results/&lt;id&gt;/). Nothing is accepted yet.

```
molforge fit-import DIRECTORY BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE_ID` | text | required | the bundle's id: its folder name under `bundles/` |
| `--source` | path | — | the copied-back folder |

Reads a finished Fit Term bundle (copied back into `results/<id>/`), fits the terms and checks them. Nothing is used
until you accept it.

```
molforge fit-import dgeba_ipda fit-dihedral-c3-cx-20261128-091200
molforge fit-import dgeba_ipda fit-dihedral-c3-cx-20261128-091200 --source D:\copied\fit-dihedral-c3-cx-20261128-091200
```

### `molforge fit-accept`

Accept an imported fit: its terms go into the project's fits (structures/fits/), which recipes use.

```
molforge fit-accept DIRECTORY BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE_ID` | text | required | the bundle's id: its folder name under `bundles/` |
| `--ring` | text | — | 'keep': also record the ring check's terms, analog values kept and marked checked |

Accepts an imported fit: its terms go into the project's `structures/fits/`, and recipes use them from then on.

```
molforge fit-accept dgeba_ipda fit-dihedral-c3-cx-20261128-091200
molforge fit-accept dgeba_ipda fit-dihedral-c3-cx-20261128-091200 --ring keep
```

`--ring keep` also records the ring check's terms, keeping the analog values and marking them checked.

### `molforge boron-fit-export`

The two boron fit bundles (ADR-0053): the dioxaborolane ring model (Hessian + Ph-B scan) and the open boronic ester (B-O scan). Each is a Fit Term bundle you submit; no connection is made.

```
molforge boron-fit-export DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | allocation the QM jobs are charged to |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores per QM job |
| `--hours` | integer | `3` | wall time per job, in hours |
| `--level` | text | — | QM level (default MolForge's torsion_fit.LEVEL) |

The two QM bundles for GAFF2's trigonal boron (§4.9): the dioxaborolane ring model (optimisation, Hessian and Ph–B
scan) and the open boronic ester (B–O scan), each about 16 SU. MolForge makes no connection.

```
molforge boron-fit-export pmma_v1 --cluster mycluster --account hpc_alloc_B --partition single
```

### `molforge boron-fit-import`

Fit the boron terms from both finished bundles (copied back into results/&lt;id&gt;/): Modified Seminario bonds and angles matched to QM through the MM Hessian, the improper from the out-of-plane curvature, Ph-B and B-O torsions from the scans, then a ring check. Nothing is accepted yet.

```
molforge boron-fit-import DIRECTORY RING_BUNDLE OPEN_BUNDLE
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `RING_BUNDLE` | text | required | — |
| `OPEN_BUNDLE` | text | required | — |

Fits the boron set from both finished bundles (copied back into `results/<id>/`), checks it against the ring's QM
Hessian and prints PASSED or FAILED. Nothing is used until you accept it.

```
molforge boron-fit-import pmma_v1 fit-boron-ring-20261222-232026 fit-boron-open-20261222-232949
```

### `molforge boron-fit-accept`

Put an imported boron set into the project (structures/fits/boron/b3.json), where GAFF2 typing reads it.

```
molforge boron-fit-accept DIRECTORY RING_BUNDLE
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `RING_BUNDLE` | text | required | — |

Puts an imported boron set into the project (`structures/fits/boron/b3.json`); GAFF2 typing uses it from then on.

```
molforge boron-fit-accept pmma_v1 fit-boron-ring-20261222-232026
```

### `molforge barriers-export`

Si/B stage 0: xtb path searches here (cached), then the DFT / DLPNO-CCSD(T) bundle you run (one job per pathway). No connection is made.

```
molforge barriers-export DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | allocation the jobs are charged to |
| `--chemistry` | text | repeatable | 1, 2, 3 (repeatable; default: the budget rule) |
| `--partition` | text | `single` | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores per QM job |
| `--poses` | integer | `6` | starting poses per pathway for the xtb path search |
| `--budget` | number | `250` | SU budget; chemistries dropped from the bottom |

Stage 0 of the Si/B route (vitrimer chemistries GAFF2 has no types for): xtb path searches here (cached in the
project), then a bundle of DFT and DLPNO-CCSD(T) jobs, one per pathway. The SU estimate is printed per chemistry;
chemistries are dropped from the bottom until the estimate fits `--budget`.

```
molforge barriers-export sib_stage0 --cluster mycluster --account hpc_alloc_A
molforge barriers-export sib_stage0 --cluster mycluster --account hpc_alloc_A --chemistry 1 --chemistry 2 --budget 400
```

Chemistries: 1 dioxaborolane metathesis, 2 silyl ether exchange, 3 siloxane equilibration.

### `molforge barriers-import`

Read a finished Si/B stage 0 bundle: barriers at 450, 500 and 600 K, events per site per ns, and the route M and hybrid assessments (results/&lt;id&gt;/stage0_report.json).

```
molforge barriers-import DIRECTORY BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE_ID` | text | required | the bundle's id: its folder name under `bundles/` |
| `--source` | path | — | the copied-back folder |

Reads a finished stage 0 bundle: barriers at 450, 500 and 600 K, events per site per ns, and the route assessments,
saved to `results/<id>/stage0_report.json`.

```
molforge barriers-import sib_stage0 barriers-20261128-101000
```

### `molforge barriers-followup`

A stage 0 bundle's minima that stopped at ORCA's cycle limit (no frequencies): the follow-up bundle restarts each from its last geometry, then its frequencies and DLPNO-CCSD(T). barriers-import of it merges the results.

```
molforge barriers-followup DIRECTORY BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE_ID` | text | required | the bundle's id: its folder name under `bundles/` |
| `--cluster` | text | required | cluster profile alias |
| `--account` | text | required | allocation the jobs are charged to |
| `--partition` | text | `single` | the scheduler's partition (queue); empty: the cluster's default |
| `--cores` | integer | `16` | cores per QM job |

Some minima of a stage 0 bundle stop at ORCA's cycle limit and have no frequencies. This writes a follow-up bundle
that restarts each from its last geometry; `barriers-import` of the follow-up merges its results.

```
molforge barriers-followup sib_stage0 barriers-20261128-101000 --cluster mycluster --account hpc_alloc_A
```

### `molforge uff-scaling-check`

What GAFF2's 1-4 scaling, which a mixed UFF + GAFF2 box uses, does to a UFF molecule's conformer energies against UFF's own full 1-4 pairs (ADR-0043): LAMMPS single points under both, with the molecule's charges.

```
molforge uff-scaling-check MOLECULE [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `MOLECULE` | path | required | a UFF-typed, charged molecule: a project's structures/&lt;name&gt;.cjson |
| `--conformers` | integer | `20` | conformers RDKit embeds (ETKDG) and minimises |
| `--seed` | integer | `61453` | the embedding seed |
| `--out` | path | — | folder for the LAMMPS runs and scaling_check.json (default: beside the molecule) |

A box that mixes UFF and GAFF2 molecules runs with GAFF2's 1-4 scaling, since LAMMPS has one `special_bonds` per
box. This command measures what that does to one UFF molecule. RDKit embeds and minimises its conformers, and
LAMMPS gives each one's energy with the molecule's charges under UFF's full 1-4 pairs and under GAFF2's scaling. The
table lists each conformer's energy above the lowest under both, and the shift between them. The summary says
whether the shift is well below, near or above RT at 298 K. `scaling_check.json` keeps every number.

```
molforge uff-scaling-check hmdso_box/structures/hmdso.cjson
molforge uff-scaling-check tmb_box/structures/tmb.cjson --conformers 50 --out tmb_scaling
```

### `molforge dft-bundle`

A CP2K job bundle (ADR-0045) as a project job: PBE-D3(BJ), DZVP-MOLOPT-SR-GTH with GTH-PBE pseudopotentials from CP2K's own data folder, k-points from a spacing. The README names the allocation and the SUs held; MolForge makes no connection. Then submit-bundle, jobs --bundles and fetch, as for any bundle; Import Results writes dft_report.json.

```
molforge dft-bundle DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project the job belongs to |
| `--structure` | path | — | the structure: CIF, extended XYZ, POSCAR or any file MolForge imports; for --task binding, the complex |
| `--task` | text | `energy` | energy (forces and stress) \| relax (positions) \| cell (positions and cell) \| binding \| frames \| charges (periodic REPEAT charges, ADR-0046) |
| `--resp-sampling` | text | `sphere` | --task charges: sphere (every grid point outside the atoms' UFF radii) \| slab (points above a surface) |
| `--resp-stride` | integer | `2` | --task charges: every Nth grid point per direction |
| `--resp-slab-atoms` | text | — | --task charges, slab: the surface atoms, 1-based, e.g. 1-64,130 |
| `--resp-slab-range` | text | `3,5` | --task charges, slab: Å above the surface atoms |
| `--resp-equal` | text | repeatable | --task charges: atoms (1-based) held to one charge, e.g. 3,4,5 (repeat for more groups) |
| `--resp-sum` | text | repeatable | --task charges: atoms (1-based) whose charges add up to a target, e.g. 3,4,5=0 (repeat for more) |
| `--no-repeat` |  | `off` | --task charges: plain periodic RESP (heavy atoms restrained to zero) instead of REPEAT |
| `--frames` | path | — | --task frames: a LAMMPS dump whose frames get single points (needs --data) |
| `--data` | path | — | --task frames: the run's data file (the elements, by atom id) |
| `--every` | integer | `10` | --task frames: every Nth frame |
| `--max-frames` | integer | `20` | --task frames: at most this many frames |
| `--slab` | path | — | --task binding: the slab alone, in the same cell |
| `--molecule` | path | — | --task binding: the molecule alone, in the same cell |
| `--cluster` | text | required | the cluster profile |
| `--account` | text | required | the allocation the bundle charges |
| `--setup` | text | required | a line that makes CP2K available on the cluster, e.g. "module load cp2k/2024.1" (repeat for more) |
| `--partition` | text | `single` | the partition |
| `--cores` | integer | `16` | MPI tasks on one node (8, 16 or 32) |
| `--walltime` | integer | `60` | minutes asked for; the SUs held are cores x this |
| `--no-d3` |  | `off` | leave out the D3(BJ) dispersion |
| `--cutoff` | number | `400` | plane-wave cut-off of the density grid (Ry) |
| `--rel-cutoff` | number | `50` | REL_CUTOFF (Ry) |
| `--basis` | text | — | the basis set, from CP2K's BASIS_MOLOPT (default DZVP-MOLOPT-SR-GTH; TZV2P-MOLOPT-GTH for --task charges) |
| `--kspacing` | number | `0.25` | k-point spacing, Å⁻¹ with 2π (Γ only above 20 Å) |
| `--kpoints` | text | — | an explicit mesh, e.g. 6x6x6 (instead of --kspacing) |
| `--charge` | integer | `0` | total charge |
| `--multiplicity` | integer | `1` | spin multiplicity (UKS above 1) |
| `--vacuum` | number | `8` | Å of vacuum around a structure that has no cell |
| `--relax-first` |  | `off` | --task cell: relax the positions in the given cell first, then the cell, in one job (positions far from a minimum, such as an X-ray file's hydrogens) |
| `--keep` | text | — | a CIF with partly occupied sites: the arrangement to keep (A, B, ...; as the crystal builder) |
| `--title` | text | — | the job's name (default cp2k_&lt;task&gt;_&lt;structure&gt;) |
| `--launcher` | text | — | how CP2K starts: srun (SLURM's default), mpirun, none (the command starts its own processes), or a command line |
| `--exe` | text | — | the CP2K command (default: cp2k.psmp, cp2k.popt or cp2k, whichever the set-up lines put on PATH) |

A CP2K job bundle (§4.15) as a project job: PBE-D3(BJ), DZVP-MOLOPT-SR-GTH with GTH-PBE pseudopotentials from
CP2K's own data folder on the cluster, k-points from a spacing. The structure is any file ASE reads (CIF, extended
XYZ, POSCAR) or MolForge imports. The README names the allocation and the SUs held; MolForge makes no connection.
`submit-bundle`, `jobs --bundles` and `fetch` then handle it like any bundle, and the import writes
`dft_report.json`.

```
molforge dft-bundle myproj --structure si.cif --task cell --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1"
molforge dft-bundle myproj --structure graphite.cif --task cell --no-d3 --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1"
molforge dft-bundle myproj --structure complex.extxyz --slab slab.extxyz --molecule mol.extxyz --task binding --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1" --walltime 120
molforge dft-bundle myproj --task frames --frames jobs/JOB/dump.s3.lammpstrj --data jobs/JOB/data.box --every 10 --max-frames 20 --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1" --walltime 240
```

Variations: `--kpoints 6x6x6` instead of `--kspacing`; `--cutoff` and `--rel-cutoff` (Ry); `--charge`,
`--multiplicity`; `--cores 8|16|32`; `--vacuum` for a structure without a cell; `--launcher srun|mpirun|none` or a
command line, and `--exe`, for a CP2K that `srun` can't start (a container, another MPI).

### `molforge dft-score`

How well charge sets reproduce a periodic DFT potential (ADR-0046): the RRMS of each on the points CP2K's RESP fit used, with the best constant offset (REPEAT). CP2K's own fit is always scored first: its RRMS must match the one CP2K printed, the check that MolForge picked the same points and built the same potential. No charges at all gives the scale (the offset alone). Writes esp_scores.json in the job's results folder.

```
molforge dft-score DIRECTORY JOB [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project |
| `JOB` | text | required | a finished CP2K charges job (dft-bundle --task charges) |
| `--charges` | text | repeatable | NAME=FILE: a charge set to score, one charge per atom in the job's atom order (a JSON list, or one number per line); repeat for more |

Scores charge sets against the periodic potential of a finished `dft-bundle --task charges` job. For each set it
reports how far that set's potential is from CP2K's (RRMS) on the points CP2K's fit used, with the best constant
offset. CP2K's own fit always comes first. Its RRMS must match the one CP2K printed, which checks that MolForge
picked the same points and built the same potential; if not, the command says not to use the scores. "No charges"
gives the scale. A charge set is a file with one charge per atom, in the job's atom order: a JSON list, or one
number per line. Charges jobs exported by older versions did not write the potential and must be exported again.

```
molforge dft-score myproj 20261216-161459-d60e35 --charges gaff2=sets/crystal_gaff2.json --charges fragment=sets/crystal_fragment_pbe.json
```

### `molforge cellulose-charge-set`

Add a periodic DFT charge set to a prepared cellulose as a second, labelled set (ADR-0046 d). The job's charges are matched to the crystal's atoms, averaged per residue atom name and shifted to a neutral residue. The scores from molforge dft-score, if the job has them, are stored with the set. The residue table's charges stay the default: a slab takes the set only when Build Interface (or a surface spec's "charge_set") asks for it by name.

```
molforge cellulose-charge-set DIRECTORY RESULTS [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the cellulose project |
| `RESULTS` | path | required | a finished CP2K charges job on a unit cell of the prepared crystal: its results/&lt;job&gt; folder |
| `--name` | text | `periodic_pbe` | the set's name (letters, digits, - and _) |
| `--label` | text | — | the label slabs built with the set carry (default: the job's level of theory and method) |
| `--prepared` | path | — | default: system/surfaces/cellulose_ib.json |

Adds the charges of a finished CP2K charges job on a unit cell of the prepared cellulose crystal to the prepared file,
as a second, labelled set (ADR-0046). Each atom is matched to the crystal's by element and position; each residue
atom name gets the mean over the cell's residues, shifted to a neutral residue. Scores from `dft-score`, if the job
has them, are stored with the set. The file's own charges stay the default: a slab takes the set only when Build
Interface's **Charges** list, or a surface's `"charge_set"`, names it.

```
molforge cellulose-charge-set myproj results/20261216-161459-d60e35 --name periodic_pbe
```

### `molforge potential-assign`

Give the project's box an ML or many-body potential (the window's Force Field › Potential): the files go into the potential library (once), every atom gets its element's type, the box's data file and the potential's include are written, with a minimise → NVT → NPT protocol for it (ReaxFF: 0.25 fs, 25 fs thermostat and 250 fs barostat damping). Bonds are kept for analysis; the potential ignores them. Property protocols such as reaxff_pyrolysis then run on it.

```
molforge potential-assign DIRECTORY FILES … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `FILES …` | text | required | the potential's files (a ReaxFF ffield [+ control], an EAM file, a MACE model, ...) |
| `--kind` | text | — | reaxff, eam/alloy, mace, ... (default: from the files) |
| `--name` | text | — | the potential's name in the library |
| `--source` | text | — | where the files came from |
| `--citation` | text | — | the paper the parameters come from |
| `--temperature` | number | `298.15` | K, for the protocol written for the box |
| `--equil-ps` | number | `10` | ps of NVT and of NPT in that protocol |
| `--trust` |  | `off` | import a model file that runs code when loaded (MACE, fairchem) and is not on your trusted list yet |

Gives the project's box an ML or many-body potential, as the window's **Force Field › Potential** does: the files go
into the potential library, every atom takes its element's type, and the box's data file, the potential's include
and a minimise → NVT → NPT protocol are written. A ReaxFF box gets 0.25 fs and 25 fs / 250 fs damping. Bonds stay in
the project for analysis; the potential ignores them. Build and equilibrate the box with its classical force field
first (a cured network: `crosslink`), then assign the potential, then run a property protocol such as
`reaxff_pyrolysis`.

```
# Li et al. 2021's parameter set: Strachan et al. 2003, LAMMPS's ffield.reax.rdx
molforge potential-assign dgeba_detda "C:\Program Files\LAMMPS\Potentials\ffield.reax.rdx" --kind reaxff --citation "Strachan et al., Phys. Rev. Lett. 91, 098301 (2003)"
```

## 11.6 Running jobs

Here, on a cluster, property protocols, and bringing the results back (Chapters 7, 8).

### `molforge run`

Stage the current (possibly hand-edited) files as a new job and run it locally.

```
molforge run DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--protocol` | text | — | protocol file in protocol/ (default: the only one) |
| `--accel` | text | `gpu` | gpu \| omp \| cpu |
| `--threads` | integer | `4` | CPU threads LAMMPS uses |
| `--replicas` | integer | `0` | replicas with different velocity seeds (0 = default: 3 for property protocols such as density, else 1) |
| `--same-network/--no-same-network` |  | `--no-same-network` | for a crosslinked network: run every replica on the same network (default: each replica after the first builds its own network) |

Stages the project's current files as a new job and runs LAMMPS here. The job is a folder under `jobs/` named by
the date, the time and a short code (`jobs/20261128-101500-3fa2c1`); its inputs are hash-locked and committed.
Files you edited by hand are used as they are.

```
molforge run ethanol_box
```

Variations:
- **Several protocols in `protocol/`:** name one, `--protocol in.tg`.
- **Hardware:** `--accel omp --threads 8`, or `--accel cpu`.
- **Replicas:** `--replicas 5` runs five independent runs with different velocity seeds and reports mean ± standard
  error (property protocols default to 3).
- **Crosslinked networks:** by default each replica after the first builds its own network;
  `--same-network` runs every replica on the same one.
- A property protocol on Gasteiger (preview) charges is refused (exit code 4).

### `molforge property smoke`

The smoke test alone: every job of replica 1 with all lengths scaled down about 2000 times, here, in seconds to minutes (the window's Run Smoke Test).

```
molforge property smoke DIRECTORY PROTOCOL [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `PROTOCOL` | text | required | the property protocol (molforge property list) |
| `--set` | text | repeatable | a protocol setting, key=value (repeat it; molforge property list shows them) |
| `--tg` | number | — | the system's Tg in K, for the temperature gate (default: the project's newest Tg scan, else its reference) |
| `--tg-source` | text | — | where --tg comes from |
| `--threads` | integer | `4` | CPU threads LAMMPS uses |
| `--protocol` | text | — | the density protocol file (default: the only one) |

The smoke test alone (the Protocol page's **Run Smoke Test**, §7.8): every job of replica 1, with every time length
scaled down about 2000 times, here. Same stages, checkpoints and output files, in seconds to minutes. A passed test
is remembered by its script, so `property run` and `property export` do not repeat it.

```
molforge property smoke myproject tg_scan
molforge property smoke myproject step_strain --set exchange=0     # the exchange-off job only
```

### `molforge property run`

Every job of every replica here, one after another, as one replica group analysed as Import Results analyses a cluster job (the window's Run Locally). The smoke test runs first unless --skip-smoke gives a reason.

```
molforge property run DIRECTORY PROTOCOL [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `PROTOCOL` | text | required | the property protocol (molforge property list) |
| `--replicas` | integer | `0` | replicas (0 = the protocol's default: 3, viscosity 30) |
| `--set` | text | repeatable | a protocol setting, key=value (repeat it; molforge property list shows them) |
| `--skip-smoke` | text | — | skip the smoke test, with your reason (recorded in the run record and each README) |
| `--tg` | number | — | the system's Tg in K, for the temperature gate (default: the project's newest Tg scan, else its reference) |
| `--tg-source` | text | — | where --tg comes from |
| `--confirm-below-tg/--no-confirm-below-tg` |  | `--no-confirm-below-tg` | run a hold below Tg + 50 K anyway |
| `--accel` | text | `omp` | gpu \| omp \| cpu |
| `--threads` | integer | `4` | CPU threads LAMMPS uses |
| `--protocol` | text | — | the density protocol file (default: the only one) |

Every job of every replica here, one after another, as one replica group (the Protocol page's **Run Locally**). Each
job is analysed as `import-results` analyses a cluster job, and the group's summary is printed at the end.

```
molforge property run myproject liquid_validation --replicas 3
molforge property run myproject tensile --set rate=0.5 --accel gpu          # 0.5 per ns
```

### `molforge property export`

One job bundle per job and replica, after every guard of the window's Export Bundles: charges, exchange templates, the Tg gate, replica networks, feasibility, the smoke test and the cost. Each bundle names its allocation and its projected SUs. MolForge makes no connection, unless --submit: then it uploads each bundle and runs its submit.sh, as the window's Submit to Cluster does. With --speed-pilot, the three speed-pilot bundles instead.

```
molforge property export DIRECTORY PROTOCOL [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `PROTOCOL` | text | required | the property protocol (molforge property list) |
| `--cluster` | text | required | cluster profile alias (molforge cluster list) |
| `--account` | text | required | the allocation every bundle is charged to |
| `--partition` | text | — | the scheduler's partition; empty: the cluster's default |
| `--env` | text | — | the cluster's LAMMPS environment (molforge cluster env-list); empty: the profile's default |
| `--replicas` | integer | `0` | replicas (0 = the protocol's default: 3, viscosity 30) |
| `--set` | text | repeatable | a protocol setting, key=value (repeat it; molforge property list shows them) |
| `--skip-smoke` | text | — | skip the smoke test, with your reason (recorded in the run record and each README) |
| `--skip-pilot` | text | — | record the feasibility check's noise pilot as skipped, with this reason |
| `--tg` | number | — | the system's Tg in K, for the temperature gate (default: the project's newest Tg scan, else its reference) |
| `--tg-source` | text | — | where --tg comes from |
| `--confirm-below-tg/--no-confirm-below-tg` |  | `--no-confirm-below-tg` | export a hold below Tg + 50 K anyway |
| `--confirm-unresolvable/--no-confirm-unresolvable` |  | `--no-confirm-unresolvable` | export although the feasibility check finds the signal not resolvable |
| `--threads` | integer | `4` | CPU threads for the smoke test |
| `--cores` | integer | `0` | core count of every job (0 = the 20 % rule over speeds measured at 8, 16 and 32 cores); that count's speeds must be measured |
| `--speed-pilot` |  | `off` | export the 8/16/32-core speed pilot instead (the window's Export Pilot): needed once for a system size with no measured speed on this cluster |
| `--protocol` | text | — | the density protocol file (default: the only one) |
| `--submit` |  | `off` | then upload and submit every bundle (signs in with your cluster profile) |

One job bundle per job and replica (the Protocol page's **Export Bundles**), after the same guards in the same order:
charges (preview charges refused), exchange templates, the Tg gate, replica networks, feasibility, the smoke test,
the cost. Every bundle names `--account` and shows its projected SUs; MolForge makes no connection, unless you add
`--submit`: then, once every bundle is written, it signs in with your cluster profile, uploads each one and runs its
`submit.sh` (the Property panel's **Submit to Cluster**).

```
# the Tg scan: 3 replicas, the smoke test first (here), then the bundles
molforge property export myproject tg_scan --cluster mycluster --account hpc_alloc_A

# stress relaxation: the Tg comes from the project's newest Tg scan, or give it with its source
molforge property export myproject step_strain --cluster mycluster --account hpc_alloc_A --tg 412 --tg-source "DSC, Smith 2021"

# a setting changed, the smoke test skipped with a reason (recorded in each README)
molforge property export myproject tg_scan --cluster mycluster --account hpc_alloc_A --set T_low=250 --skip-smoke "ran yesterday"

# exported and submitted in one step
molforge property export myproject tg_scan --cluster mycluster --account hpc_alloc_A --submit
```

Variations:
- **Scripts edited on the Protocol page** (`protocol/property/<protocol>/in.<job>`) are used, and the command says so.
- **A crosslinked network** needs one network per replica: build them first (the Protocol page's **Replica networks**
  card), or use `--replicas 1`.
- **A refusal** prints the reason. Exit code 3: fix it. Exit code 4: a warning you may accept with
  `--confirm-below-tg` (a hold below Tg + 50 K) or `--confirm-unresolvable` (the feasibility check finds the signal
  too small for this box).
- **Liquid validation and cohesive energy** need their gas phase: run it on the Protocol page (**Run Gas Phase Here**).

### `molforge jobs`

List jobs from the project's SQLite job database. With --bundles, also the multi-job bundles (sorption, solvation, water) under the folder's bundles/, which the folder need not be a project to hold.

```
molforge jobs DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--refresh/--no-refresh` |  | `--no-refresh` | ask each cluster's scheduler about unfinished jobs |
| `--bundles/--no-bundles` |  | `--no-bundles` | also ask about the job bundles not yet fetched, submitted from MolForge or by hand (signs in with your cluster profile) |

Lists the project's jobs from its job database, one line each: id, state, name, where it ran (`local` or the
cluster profile), the first characters of the input hash, and the final density when there is one.

```
molforge jobs ethanol_box
molforge jobs ethanol_box --refresh
molforge jobs ethanol_box --bundles
```

`--refresh` signs in to each cluster that has unfinished jobs and asks its scheduler (it uses your cluster profile).
`--bundles` signs in and checks every exported bundle not yet fetched, including bundles you uploaded and submitted
by hand: *not uploaded*, *uploaded, not submitted*, *pending*, *running*, or *ready to fetch*.

### `molforge bundle`

Export the current protocol as a job bundle (inputs, job script, submit.sh, README.txt) that you upload and submit yourself. MolForge makes no connection. A system on a fairchem model (UMA) is written as lmp_fc stages run in order in one job (ADR-0050): give it a GPU and the cluster's fairchem environment.

```
molforge bundle DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--protocol` | text | — | the protocol file in `protocol/` (default: the only one) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--nodes` | integer | `1` | nodes per job |
| `--ntasks` | integer | `1` | MPI tasks (or cores) per job |
| `--cpus-per-task` | integer | `1` | threads per MPI task |
| `--gpus` | integer | `0` | GPUs per job |
| `--walltime` | integer | `60` | minutes |
| `--account` | text | required | the allocation the job is charged to (named in the job script) |
| `--env` | text | — | the cluster's LAMMPS environment (default: the profile's; see molforge cluster env-list) |
| `--replicas` | integer | `0` | replica jobs (0 = default: 3 for property protocols, else 1) |
| `--same-network/--no-same-network` |  | `--no-same-network` | for a crosslinked network: run every replica on the same network (default: each replica after the first builds its own network) |
| `--fc-task` | text | — | fairchem model (UMA): its task (default: the only one, else omol) |
| `--fc-charge` | integer | `0` | fairchem model, omol task: the system's total charge |
| `--fc-spin` | integer | `1` | fairchem model, omol task: the spin multiplicity 2S+1 |
| `--fc-precision` | text | `tf32` | fairchem model: tf32 (production; its 50 ps NVE check conserved energy) or fp32 (validation runs) |
| `--fc-execution-mode` | text | — | fairchem model: its backend (default: fairchem's choice; 'general' works everywhere) |
| `--fc-activation-checkpointing/--no-fc-activation-checkpointing` |  | `--no-fc-activation-checkpointing` | fairchem model: activation checkpointing, much less GPU memory, about 3.5x slower (default: automatic, on above 3,072 atoms) |

Writes a job bundle: a folder with the inputs, the job script, `submit.sh` and a `README.txt` with the exact commands.
You copy it to the cluster and submit it yourself; MolForge makes no connection.

```
molforge bundle ethanol_box --cluster mycluster --account hpc_alloc_A --partition gpu --gpus 1 --walltime 120
```

Variations:
- **CPU job:** `--ntasks 32 --cpus-per-task 1` (no `--gpus`).
- **Another LAMMPS build on the cluster:** `--env mace-gpu` (list them with `molforge cluster env-list mycluster`).
- **Replicas:** `--replicas 3` writes three bundles with different seeds.
- **Several protocols:** `--protocol in.tg`.

Bring the results back with `molforge import-results` (copied by hand) or `molforge fetch` (signs in).

### `molforge submit`

Stage the current protocol as a job and submit it to a cluster (SLURM or PBS).

```
molforge submit DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--protocol` | text | — | the protocol file in `protocol/` (default: the only one) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--nodes` | integer | `1` | nodes per job |
| `--ntasks` | integer | `1` | MPI tasks (or cores) per job |
| `--cpus-per-task` | integer | `1` | threads per MPI task |
| `--gpus` | integer | `0` | GPUs per job |
| `--walltime` | integer | `60` | minutes |
| `--account` | text | required | the allocation the job is charged to (named in the job script) |
| `--env` | text | — | the cluster's LAMMPS environment (default: the profile's; see molforge cluster env-list) |
| `--replicas` | integer | `0` | replica jobs (0 = default: 3 for property protocols, else 1) |
| `--same-network/--no-same-network` |  | `--no-same-network` | for a crosslinked network: run every replica on the same network (default: each replica after the first builds its own network) |

Stages the protocol as a job and submits it with the cluster's scheduler (SLURM or PBS), signing in with your
cluster profile. The resource options are the same as for `bundle`.

```
molforge submit ethanol_box --cluster mycluster --account hpc_alloc_A --partition gpu --gpus 1 --walltime 120
```

Variations: `--env`, `--replicas`, `--protocol` as for `bundle`. Follow it with `molforge jobs --refresh` and
`molforge fetch`.

### `molforge submit-bundle`

Upload exported job bundles and run their submit.sh on the cluster, as their README.txt says to, signing in with your cluster profile. A bundle already submitted is recorded, not submitted again; one that stopped part-way submits only its missing jobs; one with the same runs as a bundle submitted before is refused unless --again. Then molforge jobs --bundles follows them and molforge fetch brings them back. Multi-job bundles (sorption, solvation, water) are named by their id under the folder's bundles/; the folder need not be a project.

```
molforge submit-bundle DIRECTORY JOB_IDS … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB_IDS …` | text | required | the bundle jobs (molforge jobs), or multi-job bundles (bundles/&lt;id&gt;) |
| `--again` |  | `off` | submit even when another bundle from this folder with the same runs was submitted (spends the SUs again) |

Uploads exported job bundles to the cluster named in each one and runs the bundle's own `submit.sh`, as its README
would have you do by hand. A bundle that already has a job number on the cluster is recorded, not submitted again;
a multi-job bundle that stopped part-way submits only its missing jobs; a bundle with the same runs as one submitted
before from this folder is refused unless you add `--again` (§8.7, "Never the same runs twice"). Stops at the first failure and lists the bundles it did not try. Signs in with your cluster profile.

```
molforge submit-bundle psba75 20261213-143633-ac75c0 20261213-143635-78b629
```

`molforge property export … --submit` exports a property protocol's bundles and submits them in one step.

### `molforge fetch`

Download cluster jobs' results into results/&lt;job id&gt;/. For a job bundle: copy its whole folder (not the checkpoints, unless asked) and import it, as Import Results does. Signs in with your cluster profile. Several job IDs are fetched one after another, as submit-bundle takes them. A job with more than the size limit to copy, or more than the free disk space, is refused before anything is copied.

```
molforge fetch DIRECTORY JOB_IDS … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB_IDS …` | text | optional | the jobs or multi-job bundles (as many as you like); omit them to fetch every finished job bundle of the folder |
| `--dumps/--no-dumps` |  | `--dumps` | also download the trajectory (dump) files |
| `--checkpoints/--no-checkpoints` |  | `--no-checkpoints` | job bundles: also copy the checkpoints (ckpt_*.data) |
| `--max-gb` | number | — | the most to copy per job, in GB (default 20, or the MOLFORGE_FETCH_MAX_GB setting) |

Downloads a cluster job's results into `results/<job id>/` and imports them. Without a job id it fetches every
finished job bundle of the project. Signs in with your cluster profile.

```
molforge fetch ethanol_box 20261128-101500-3fa2c1
molforge fetch ethanol_box
molforge fetch ethanol_box 20261128-101500-3fa2c1 --checkpoints
```

Variations: `--no-dumps` skips the trajectory files (only logs and results); `--checkpoints` also copies
`ckpt_*.data` of a job bundle.

### `molforge import-results`

Load a job folder you copied back from the cluster: status, density statistics, diagnostics. A cure bundle is read as the Jobs page reads it: a replica network's cure is stored as that replica's network.

```
molforge import-results DIRECTORY JOB_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB_ID` | text | required | the job's id, as `molforge jobs` lists it |
| `--from` | path | — | folder to copy the results from (default: results/JOB_ID/ in the project) |

Loads a job folder you copied back from the cluster: its status, density statistics and diagnostics, as
**Import Results** on the Jobs page.

```
# copied into results/<job id>/
molforge import-results ethanol_box 20261128-101500-3fa2c1

# copied somewhere else
molforge import-results ethanol_box 20261128-101500-3fa2c1 --from D:\copied\20261128-101500-3fa2c1
```

### `molforge withdraw-bundle`

Exported bundles you decided not to submit: each job is marked cancelled with the reason, and its projected SUs leave the allocation ledger. Only jobs still in the exported state; the bundle folders are kept.

```
molforge withdraw-bundle DIRECTORY JOB … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB …` | text | required | the exported job ids that will not be submitted |
| `--reason` | text | `not submitted` | recorded in the job's history |

Exported bundles you decided not to submit. Each job is marked cancelled, with your reason in its history, and its
projected SUs leave the allocation ledger, so later bundles' READMEs count what is really left. Only jobs still in the
exported state are accepted; a job that ran keeps its actual SUs on the ledger. The bundle folders stay where they are.

```
molforge withdraw-bundle blend75 20261213-082420-dbc051 20261213-082422-f196e2 --reason "chi not resolvable"
```

### `molforge clone`

Copy a job's inputs into the project as a new, editable protocol.

```
molforge clone DIRECTORY JOB_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB_ID` | text | required | the job's id, as `molforge jobs` lists it |
| `--name` | text | — | name of the new protocol |

Copies a job's inputs into `protocol/` as a new protocol you can edit and run again, for example to extend a run or
change one setting.

```
molforge clone ethanol_box 20261128-101500-3fa2c1 --name longer_npt
molforge run ethanol_box --protocol in.longer_npt
```

## 11.7 Clusters and their LAMMPS builds

Profiles and environments (§1.9, §8.5).

### `molforge cluster add`

Add a cluster: connect (password/MFA), install a key, auto-detect, save the profile.

```
molforge cluster add ALIAS [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `--host` | text | required | the login node's host name |
| `--user` | text | required | your user name on the cluster |
| `--port` | integer | `22` | the SSH port |
| `--jump` | text | repeatable | jump host as user@host[:port]; repeat for a chain |
| `--generate-key/--no-generate-key` |  | `--generate-key` | create an ed25519 key and install it on the cluster |
| `--key` | path | — | use this existing private key instead of generating one |
| `--lammps-module` | text | — | module to probe for LAMMPS (default: first found) |

Adds a cluster profile: connects once with your password (and MFA), installs a key, detects the scheduler,
partitions, accounts and LAMMPS, and saves the profile under the alias you give.

```
molforge cluster add mycluster --host login.hpc.example.edu --user jdoe
```

Variations:
- **Through a jump host:** `--jump jdoe@gateway.example.edu` (repeat for a chain).
- **Your own key:** `--key C:\Users\me\.ssh\id_ed25519` (with `--no-generate-key`).
- **A particular LAMMPS module:** `--lammps-module lammps/2Aug2023`.
- Another SSH port: `--port 2222`.

### `molforge cluster detect`

Re-run auto-detection for a saved profile.

```
molforge cluster detect ALIAS [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `--lammps-module` | text | — | the module to probe for LAMMPS |
| `--record/--no-record` |  | `--no-record` | also save the raw probe outputs (for test fixtures) |

Runs auto-detection again for a saved profile, for example after the cluster's modules changed.

```
molforge cluster detect mycluster
molforge cluster detect mycluster --lammps-module lammps/29Aug2024
```

### `molforge cluster record`

Run the detection probes and save their raw outputs to ~/.molforge/probes/ (no secrets are sent or kept). Share that file to turn your cluster's real outputs into MolForge test fixtures.

```
molforge cluster record ALIAS
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |

Runs the detection probes and saves their raw outputs to `~/.molforge/probes/`. No password or key is kept. Send the
file to MolForge's developers when detection gets your cluster wrong.

```
molforge cluster record mycluster
```

### `molforge cluster list`

List saved cluster profiles.

```
molforge cluster list
```

Lists the saved cluster profiles: alias, host, user, scheduler.

```
molforge cluster list
```

### `molforge cluster env-list`

The cluster's LAMMPS environments (module builds, conda environments, custom binaries).

```
molforge cluster env-list ALIAS
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |

Lists a profile's LAMMPS environments (module builds, conda environments, custom binaries), their state
(planned, probed) and which one is the default.

```
molforge cluster env-list mycluster
```

### `molforge cluster env-probe`

Write the probe script for an environment (and a GPU-node job for it). You run it on the cluster.

```
molforge cluster env-probe ALIAS NAME [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `NAME` | text | required | a name for what is made |
| `--kind` | text | `conda` | module \| conda \| custom |
| `--prefix` | text | — | conda: the environment's path |
| `--exe` | text | `lmp` | the LAMMPS binary (name on PATH, or a path) |
| `--setup` | text | repeatable | a line before activation, e.g. "module load cuda/12.1.1" (repeatable) |
| `--account` | text | — | allocation for the GPU-node probe job |
| `--out` | path | — | folder (default: the profile's &lt;alias&gt;.envs/&lt;name&gt;/) |

Writes the probe script for an environment, and a job that runs it on a GPU node. You run them on the cluster; then
`cluster env-import` reads the output.

```
# a conda environment
molforge cluster env-probe mycluster mace-gpu --kind conda --prefix /work/jdoe/envs/mace-gpu --setup "module load cuda/12.1.1"

# a module build
molforge cluster env-probe mycluster lammps-mod --kind module --setup "module load lammps/29Aug2024"

# a binary you built
molforge cluster env-probe mycluster mybuild --kind custom --exe /work/jdoe/lammps/build/lmp
```

### `molforge cluster env-import`

Read a probe's output into the cluster profile.

```
molforge cluster env-import ALIAS PROBE_OUTPUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `PROBE_OUTPUT` | path | required | the probe's output file, copied back |
| `--default/--no-default` |  | `--no-default` | make it the default |
| `--fixture` | path | — | also write an anonymised copy here (test fixture) |

Reads a probe's output into the profile: what the build contains, which MolForge features it supports.

```
molforge cluster env-import mycluster probe_mace-gpu.txt --default
```

`--default` makes it the profile's default environment.

### `molforge cluster env-survey`

Write a read-only survey of a LAMMPS you already built on the cluster. You run it on a login node.

```
molforge cluster env-survey ALIAS NAME FOLDER
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `NAME` | text | required | a name for what is made |
| `FOLDER` | text | required | the build's folder on the cluster |

For a LAMMPS you already built on the cluster: writes a read-only survey script that you run on a login node. It
looks at the build folder and the modules it used.

```
molforge cluster env-survey mycluster mybuild /work/jdoe/lammps
```

### `molforge cluster env-from-survey`

Read a survey's output: propose the environment (planned) and write its probe and GPU-node probe job.

```
molforge cluster env-from-survey ALIAS SURVEY_OUTPUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `SURVEY_OUTPUT` | path | required | the survey's output file, copied back |
| `--account` | text | required | allocation for the GPU-node probe job |

Reads the survey's output: proposes the environment (planned) and writes its probe and GPU-node probe job.

```
molforge cluster env-from-survey mycluster survey_mybuild.txt --account hpc_alloc_A
```

### `molforge cluster env-default`

Make an environment the profile's default.

```
molforge cluster env-default ALIAS NAME
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `NAME` | text | required | a name for what is made |

Makes an environment the one jobs use when you do not name one.

```
molforge cluster env-default mycluster mace-gpu
```

### `molforge cluster env-build`

Write a build kit (conda environment file, build script, probe, LAMMPS licence notice). You run it.

```
molforge cluster env-build ALIAS NAME [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `NAME` | text | required | a name for what is made |
| `--route` | text | `mace-libtorch` | mace-libtorch \| mace-mliap \| none \| python-cpu (the NCMC worker) \| fairchem (UMA through lmp_fc); the last two: accelerator none |
| `--accelerator` | text | `kokkos-cuda` | kokkos-cuda \| gpu-cuda \| none |
| `--cuda-arch` | text | `sm_80` | sm_80 for A100 |
| `--package` | text | repeatable | extra package, e.g. ML-PACE (repeatable) |
| `--prefix` | text | — | environment path (default: &lt;job area&gt;/envs/&lt;name&gt;) |
| `--toolchain` | text | `modules` | modules (the cluster's compiler, MPI, CUDA) \| conda (all from conda-forge; mace-mliap only) |
| `--compiler-module` | text | — | modules toolchain: the C/C++ compiler module |
| `--mpi-module` | text | — | modules toolchain: the MPI module (default: the profile's loaded one) |
| `--cuda-module` | text | — | modules toolchain: the CUDA module (default: the profile's module for the route's CUDA) |
| `--host-arch` | text | — | Kokkos host architecture, e.g. ICELAKE (optional) |
| `--account` | text | required | allocation for the build and probe jobs |

Writes a build kit for a new LAMMPS on the cluster: a conda environment file, the build script, a probe and the
LAMMPS licence notice. You run it.

```
# MACE through libtorch with Kokkos on A100 GPUs, using the cluster's modules
molforge cluster env-build mycluster mace-gpu --route mace-libtorch --accelerator kokkos-cuda --cuda-arch sm_80 --account hpc_alloc_A

# everything from conda-forge (the ML-IAP route only)
molforge cluster env-build mycluster mace-mliap --route mace-mliap --toolchain conda
```

Variations: `--package ML-PACE` adds packages (repeatable); `--route none` for a plain LAMMPS;
`--compiler-module`, `--mpi-module`, `--cuda-module` choose the modules; `--host-arch ICELAKE` for Kokkos.

### `molforge cluster upload-checkpoint`

Put a fairchem model checkpoint (UMA) in the cluster's one copy, &lt;job area&gt;/checkpoints/&lt;sha256&gt;.pt, which fairchem bundles read instead of carrying the file. Signs in with your cluster profile; skipped when a file of the same size is there. molforge submit-bundle does this for you the first time.

```
molforge cluster upload-checkpoint ALIAS POTENTIAL
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `ALIAS` | text | required | the cluster profile's name |
| `POTENTIAL` | text | required | the fairchem checkpoint: its name or the start of its sha256 |

Puts a fairchem checkpoint (UMA) from the Potential Manager in the cluster's one copy,
`<job area>/checkpoints/<sha256>.pt`, which fairchem bundles read instead of carrying the file. It signs in with your
cluster profile and skips the upload when a file of the same size is already there. `molforge submit-bundle` does
this for you the first time.

```
molforge cluster upload-checkpoint mycluster uma-s-1p2p1
```

### `molforge cluster clean`

Remove a finished job's folder from the cluster once its results are here (ADR-0056 E2). Refused unless the folder is the job's own (&lt;job area&gt;/&lt;job id&gt;), the job has finished and every file except checkpoints is already copied to results/&lt;job id&gt;/. Without --yes it lists what would go, and removes nothing.

```
molforge cluster clean DIRECTORY JOB_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `JOB_ID` | text | required | the job's id, as `molforge jobs` lists it |
| `--yes` |  | `off` | remove it; without this, only list what would be removed |

Removes a finished job's folder from the cluster once its results are here (§14.5). Without `--yes` it only lists
what would go, checkpoints included; nothing is removed. It refuses a folder that is not the job's own, a job that has
not finished, and a job with files not yet copied to `results/<job id>/`.

```
molforge cluster clean . 20261226-142124-6503c8          # what would be removed
molforge cluster clean . 20261226-142124-6503c8 --yes    # remove it
```

### `molforge mace-validate`

MACE on the cluster against this PC: the local ASE single point, and one job bundle per environment that converts the model on the node and runs the same single point. Import Results compares them.

```
molforge mace-validate DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--cluster` | text | required | cluster profile alias |
| `--env` | text | required | LAMMPS environment with a MACE route (repeatable) |
| `--potential` | text | required | the MACE potential's sha256 (or its first characters) |
| `--account` | text | required | allocation the validation jobs are charged to |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--device` | text | `cuda` | device of the local ASE reference |

Checks a MACE potential on the cluster against this PC: a single point with ASE here, and one bundle per LAMMPS
environment that converts the model on the node and runs the same single point. **Import Results** compares them.

```
molforge mace-validate macecheck --cluster mycluster --env mace-gpu --potential 3f2a9c --account hpc_alloc_A
```

Variations: repeat `--env` for each environment with a MACE route; `--device cpu` for the local reference on a PC
without CUDA. `--potential` takes the first characters of the sha256 shown in the Potential Manager.

## 11.8 Analysis and citations

Density, saved pipelines, images and videos, scattering (Chapter 9), property modules, what to cite.

### `molforge analyze`

Density vs time: CSV + PNG next to the job's log.lammps.

```
molforge analyze JOB_DIR [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `JOB_DIR` | path | required | a job folder (`jobs/<job id>`) or a results folder |
| `--reference` | number | — | reference density (g/cm3) to draw |

Reads the `Density` column of a job's `log.lammps` and writes `density.csv` and `density.png` beside it. It prints
the final density and the block-averaged mean of the last half with its uncertainty.

```
molforge analyze ethanol_box\jobs\20261128-101500-3fa2c1
molforge analyze ethanol_box\jobs\20261128-101500-3fa2c1 --reference 0.785
```

`--reference` draws a horizontal line at an experimental value. For any other analysis, save a pipeline in the
window and use `molforge analyse`.

### `molforge analyse`

Run a saved analysis pipeline (analysis/analysis_NAME.py) headless: every result to CSV (with provenance lines) and figures (PNG at 300 dpi and SVG).

```
molforge analyse DIRECTORY NAME [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `NAME` | text | required | a name for what is made |
| `--out` | path | — | folder for the CSV files and figures (default results/analysis/NAME) |
| `--trust` |  | `off` | run an edited (raw) analysis script that is not on your trusted list yet, and add it; it runs as Python on this computer |

Runs a pipeline you saved on the Analyze page (`analysis/analysis_NAME.py`) without the window: every result as CSV
with provenance lines, and figures as PNG (300 dpi) and SVG.

```
molforge analyse ethanol_box rdf_water
molforge analyse ethanol_box rdf_water --out D:\paper\fig3
```

Variation: a saved pipeline is a Python script; `python analysis\analysis_rdf_water.py` runs it too.

### `molforge render`

Render a pipeline's frames headless: an image of one frame and/or a video of a frame range, through the pipeline's per-frame modifiers (colours, selections), with a fixed camera fitted to the first frame.

```
molforge render TARGET [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `TARGET` | path | required | a job folder, or with --pipeline the project folder |
| `--pipeline` | text | — | a saved pipeline (analysis/analysis_NAME.py) of the project TARGET; without it TARGET is a job folder, opened as the Analyze view opens it |
| `--image` | path | — | write one frame as a PNG |
| `--video` | path | — | write a frame range as .mp4 (ffmpeg on PATH), .webp or .gif |
| `--frame` | integer | — | the image's frame, from 1 (default: the last) |
| `--view` | text | `perspective` | top, bottom, front, back, left, right, perspective, ortho |
| `--size` | text | — | WIDTHxHEIGHT in pixels (default 1920x1080 for an image, 1280x720 for a video) |
| `--dpi` | number | `300` | print resolution recorded in the PNG |
| `--transparent/--no-transparent` |  | `--no-transparent` | a transparent image background |
| `--background` | text | `#FFFFFF` | background colour |
| `--start` | integer | `1` | the video's first frame, from 1 |
| `--stop` | integer | — | the video's last frame (default: the last) |
| `--every` | integer | `1` | every n-th frame |
| `--fps` | number | `15` | frames per second |
| `--keep-frames/--no-keep-frames` |  | `--no-keep-frames` | keep the PNG frames beside the video (the lossless master) |
| `--cell/--no-cell` |  | `--cell` | draw the cell |
| `--bonds/--no-bonds` |  | `--bonds` | draw bonds |
| `--atom-size` | number | `1` | atom size × the default |
| `--trust` |  | `off` | run an edited (raw) analysis script that is not on your trusted list yet, and add it; it runs as Python on this computer |

Images and videos of a run without the window, through a saved pipeline's per-frame modifiers (selections,
colours) and a fixed camera fitted to the first frame.

```
# the last frame of a job, as the Analyze page opens it
molforge render ethanol_box\jobs\20261128-101500-3fa2c1 --image last.png

# a video of a saved pipeline, every 5th frame
molforge render dgeba_ipda --pipeline cure_colours --video cure.mp4 --every 5 --fps 24

# a print figure: frame 1, front view, transparent background, larger atoms
molforge render ethanol_box\jobs\20261128-101500-3fa2c1 --image fig.png --frame 1 --view front --transparent --atom-size 1.3 --size 3000x2000
```

Variations:
- `.mp4` needs ffmpeg on PATH; `.webp` and `.gif` do not. `--keep-frames` keeps the PNG frames as a lossless master.
- `--no-cell`, `--no-bonds`, `--background "#000000"`.
- `--start 100 --stop 400` for a frame range.

### `molforge frames`

Frames of a run for a fine-tune, picked by a rule you set, as extended XYZ: each frame's charge and spin (the keys fairchem reads), the run, frame, timestep, time and the potential that made it, and a .json record beside it (ADR-0050 step A5). No energies or forces: the frames are for labelling.

```
molforge frames JOB [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `JOB` | path | required | a job folder with a trajectory (its results folder) |
| `--rule` | text | `count` | count (N evenly spaced) \| every (every Nth) \| random (N, seeded) |
| `--count` | integer | `100` | count and random: how many frames |
| `--every` | integer | `10` | every: take every Nth frame |
| `--frames` | text | `:` | the frames to pick from, start:stop (e.g. 50: skips the first 50) |
| `--seed` | integer | `0` | random: the seed (the same seed gives the same frames) |
| `--charge` | integer | — | total charge (default: the run's, from its fairchem chain, else 0) |
| `--spin` | integer | — | spin multiplicity (default: the run's, else 1) |
| `--task` | text | — | the model task to record (default: the run's) |
| `--out` | path | — | the extended XYZ file (default: results/frames/&lt;job&gt;_frames.extxyz in the job folder) |

A run's frames for a fine-tune (ADR-0050), as extended XYZ, picked by a rule: `count` (N evenly spaced, the default
100), `every` (every Nth) or `random` (N frames drawn with `--seed`; the same seed gives the same frames), from the
frames in `--frames start:stop`. Each frame's info line has `charge` and `spin` (the keys fairchem reads), the run,
frame, timestep, time and the potential that made it. A `.json` record beside the file lists the rule and the frames.
Charge, spin and task come from the run's fairchem chain when it has one; otherwise give them, or 0 and 1 are
written and labelled as defaults. No energies or forces are written: the frames are for labelling.

```
# 200 frames evenly spaced, skipping the first 100 saved frames
molforge frames uma/results/<job> --count 200 --frames 100:

# every 20th frame of a GAFF2 run of an anion, charge and spin given
molforge frames ions/jobs/<job> --rule every --every 20 --charge -1 --spin 1
```

### `molforge nve-drift`

Energy conservation in an NVE stage: TotEng's drift (slope of a fitted line, meV/atom/ps) and its fluctuation about the line (RMS, meV/atom) beside the kinetic energy's (ADR-0050 gates).

```
molforge nve-drift JOB [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `JOB` | path | required | a job folder with an NVE stage (its results folder) |
| `--log` | path | — | the stage's log (default: the NVE stage of an lmp_fc chain, else log.lammps's last thermo block) |
| `--atoms` | integer | — | atom count (default: from the job's data file) |
| `--skip` | number | `0` | ps at the start of the stage left out of the fit |

Energy conservation in an NVE stage (§7.3): the drift of the total energy per atom (the slope of TotEng against
time, meV/atom/ps), its RMS fluctuation about that line, and the kinetic energy's RMS for scale. It reads the log of
the NVE stage of a chained ML run, else `log.lammps`; `--log` names another. The atom count comes from the job's
data file, or `--atoms`. `--skip` leaves out the first ps.

```
# the NVE stage of a UMA gate job, first 0.5 ps left out
molforge nve-drift uma_gate/results/<job> --skip 0.5
```

### `molforge xrd`

The powder pattern of a crystal (ADR-0038, ADR-0055): MolForge's kinematic sum over every reflection, X-ray or neutron, with the Kα2 line, Debye–Waller factors, preferred orientation, Caglioti, size and strain widths and a zero shift; the peak list with hkl, multiplicity, d and q; a second crystal's shifts; a measured pattern beside it, with cell refinement and Williamson–Hall when asked.

```
molforge xrd CRYSTAL [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `CRYSTAL` | path | required | a crystal file: CIF, POSCAR or extended XYZ |
| `--wavelength` | text | `CuKa1` | CuKa1, CuKa, MoKa1, CoKa1, …, or a wavelength in Å |
| `--two-theta` | text | `5,60` | 2θ range in degrees, from,to |
| `--radiation` | text | `xray` | xray or neutron |
| `--deuterate` |  | `off` | neutron: H as D |
| `--ka2` |  | `off` | add the Kα2 line at half Kα1's intensity (named Kα1 only) |
| `--fwhm` | number | `0.1` | constant instrumental width, ° 2θ |
| `--caglioti` | text | — | instrumental width from Caglioti U,V,W (°²) instead of --fwhm |
| `--eta` | number | `0.5` | pseudo-Voigt Lorentzian fraction (0 Gaussian, 1 Lorentzian) |
| `--size` | number | — | crystallite size in nm (Scherrer broadening, added in quadrature) |
| `--strain` | number | — | microstrain ε (4ε tan θ broadening, added in quadrature) |
| `--zero-shift` | number | `0` | ° 2θ added to every peak |
| `--b` | text | — | Debye–Waller B per element, e.g. C=1.5,O=2 (Å²) |
| `--b-from-cif` |  | `off` | B = 8π²U from the CIF's U_iso (or its B_iso) |
| `--preferred` | text | — | preferred orientation: the hkl normal, e.g. '0 0 1' |
| `--md-r` | number | `1` | March–Dollase r with --preferred (&lt;1 plates, &gt;1 needles) |
| `--compare` | path | — | a second crystal (e.g. the relaxed cell): its pattern and the peak shifts by hkl |
| `--measured` | path | — | a measured pattern (2θ, intensity) to overlay, scaled, with R_wp |
| `--refine` |  | `off` | with --measured: fit the cell to the measured peak positions (not Rietveld) |
| `--size-strain` |  | `off` | with --measured: Williamson–Hall size and strain from the measured widths |
| `--out` | path | — | folder for the CSV files and figure (default: beside the crystal file) |

The powder pattern of a crystal file (CIF, POSCAR, extended XYZ) (ADR-0038, ADR-0055), from MolForge's kinematic sum
over every reflection (it gives pymatgen's intensities when no option below is used). X-ray or neutron
(`--radiation neutron`, with `--deuterate` for H as D). The peaks are pseudo-Voigt (`--eta`) of a constant instrumental
width (`--fwhm`) or Caglioti's U, V, W (`--caglioti`). Crystallite size (`--size`) and microstrain (`--strain`)
broadening are added in quadrature. Options for a real sample:
- `--ka2`: the Kα2 line
- `--b` or `--b-from-cif`: Debye–Waller factors
- `--preferred` with `--md-r`: March–Dollase preferred orientation
- `--zero-shift`

It prints the strongest peaks with 2θ, d, hkl and multiplicity, and writes the peak list, the profile and a figure.

`--compare` draws a second crystal (the force field's relaxed cell, a polymorph) and lists each peak's shift by hkl.
`--measured` overlays a two-column pattern (2θ, intensity) after least-squares scaling, with R_wp over the shared range.
With it:
- `--refine` fits the cell to the measured peak positions within the crystal system, with a zero shift (positions
  only, not Rietveld).
- `--size-strain` gives Williamson–Hall size and strain from the measured widths, after removing the instrumental width.

The window's Analyze › **Powder Pattern…** does the same interactively (§9).

```
# cellulose Iβ with Cu Kα1, 5–40° 2θ, 0.1° peaks
molforge xrd cellulose_ib.cif --two-theta 5,40

# a lab pattern: Kα1 + Kα2, Caglioti widths, B factors from the CIF, plates along (0 0 1)
molforge xrd sample.cif --ka2 --caglioti 0.01,-0.005,0.004 --b-from-cif --preferred "0 0 1" --md-r 0.8

# the force field's relaxed cell against the CIF, and the cell refined to a measured pattern
molforge xrd cellulose_ib.cif --compare relaxed.cif --measured measured.xy --refine --size-strain

# neutrons, deuterated
molforge xrd sample.cif --radiation neutron --deuterate --wavelength 1.5
```

### `molforge fibre`

Fibre (2D) diffraction (ADR-0055 C4): the flat-detector pattern of a crystal whose [u v w] lies along the fibre with an orientation spread, spun at random about it (cellulose fibres, drawn or stretched polymers). The Ewald sphere is exact, so reflections near the fibre axis are missing from the meridian of a well-aligned fibre. Writes the detector picture, the equator and meridian cuts, and each reflection's angle ψ to the axis; reports Herman's orientation factor of the spread.

```
molforge fibre CRYSTAL [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `CRYSTAL` | path | required | a crystal file (CIF, POSCAR, extended XYZ), or an MD job folder or LAMMPS data file (a drawn or stretched box) |
| `--axis` | text | `0 0 1` | crystal: the direction [u v w] along the fibre (e.g. the chain axis); MD box: the lab direction x y z of the fibre (the stretch) |
| `--frames` | text | `:` | MD box: frames start:stop:every (-20: = the last 20) |
| `--q-step` | number | `0.05` | MD box: the q bin, Å⁻¹ (finer for a crystal box, coarser for a small amorphous one) |
| `--spread` | number | `5` | the orientation spread σ, ° (Gaussian tilt of the axis) |
| `--wavelength` | text | `CuKa1` | CuKa1, CuKa, MoKa, CoKa or Å |
| `--two-theta` | text | `5,45` | 2θ range in degrees, from,to |
| `--radiation` | text | `xray` | xray or neutron |
| `--fwhm` | number | `0.3` | instrumental width, ° 2θ |
| `--size` | number | — | crystallite size in nm (Scherrer broadening) |
| `--b` | text | — | Debye–Waller B per element, e.g. C=1.5,O=2 (Å²) |
| `--out` | path | — | folder for the CSV files and figure (default: beside the crystal file) |

The diffraction picture of an oriented sample on a flat detector (ADR-0055 C4): fibres, drawn films, a stretched
rubber's crystals. The crystal's direction `--axis` [u v w] (for a polymer crystal, usually its chain axis) lies
along the fibre, which stands vertical on the detector. The crystallites are spun at random about it and tilted
from it by a Gaussian spread `--spread` σ.
- **What you see:** reflections perpendicular to the axis (ψ = 90°) as arcs on the equator, along it (ψ = 0°) on the
  meridian, the rest at their own azimuth. The arcs widen as σ grows; a large σ gives the powder rings.
- **The Ewald sphere is exact:** a reflection close to the axis needs a tilt of at least θ to appear, so a
  well-aligned fibre loses it from the meridian. Tilting the sample, as on a real diffractometer, isn't modelled.
- **Intensities:** each reflection keeps its powder intensity (form factors, B, Lorentz–polarisation), spread over
  its ring by the orientation. Summed around a ring, the fibre pattern gives the powder pattern.
- **Herman's orientation factor** of the spread, ⟨3 cos² β − 1⟩/2 (1 aligned, 0 random), is printed, so a spread can
  be set from a measured Herman factor.
- **Output:** the detector picture (√ intensity, PNG and SVG), the equator, meridian and 45° cuts, and every
  reflection with its 2θ and ψ.

```
# cellulose Iβ fibre, chain axis c, σ 8°
molforge fibre cellulose_ib.cif --axis "0 0 1" --spread 8 --two-theta 5,40
# broader peaks for small crystallites (5 nm), molybdenum radiation
molforge fibre cellulose_ib.cif --spread 15 --size 5 --wavelength MoKa --two-theta 3,25
```

**From an MD box.** Give a run folder or a LAMMPS data file instead of a CIF, and the pattern comes from the
atoms themselves: a stretched network, a drawn melt, an MD crystal. Here `--axis` is a lab direction in the box
(x y z), for a tensile run the stretch axis. The intensity is computed on the box's own reciprocal lattice and
binned by |q| and by the angle to the axis, and the sample is taken as spun about the axis, as a fibre is.
- **The halo's direction:** ⟨P2⟩ of the strongest q range (0 isotropic, −0.5 all on the equator), the
  equator/meridian ratio, and where the halo peaks along each. Chains aligned with the axis scatter sideways, so
  their halo moves to the equator.
- **Frames:** `--frames start:stop:every` picks the frames to average; `-20:` is the last 20. A box that changes shape gets each frame's own
  k-vectors.
- **Resolution:** `--q-step` (default 0.05 Å⁻¹) sets the |q| bins. Nothing below 2π over the box's widest plane
  spacing exists in the box, and a small box has few k-vectors per bin. Empty angle bins are filled only from
  neighbours at most two bins away.
- **Single frames are noisy.** In an amorphous box the halo's peak moves by about ±0.1 Å⁻¹ from frame to frame, so
  average several frames before reading a shift from a stretch.

```
# a tensile run stretched along x: last 20 frames
molforge fibre runs/tensile_x --axis "1 0 0" --frames -20:
# an MD crystal, chain axis z
molforge fibre lattice_end.data --two-theta 10,40 --q-step 0.02
```

### `molforge debye`

The scattering of a finite object by the Debye equation (ADR-0055 C3): a nanoparticle, a cluster, a single chain or a nanotube, orientationally averaged, with no periodic cell. X-ray form factors or neutron lengths; the curve per atom against q and as a lab 2θ curve. A crystal file with --sphere gives a nanoparticle of that size, whose peaks broaden as Scherrer's equation says.

```
molforge debye STRUCTURE [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `STRUCTURE` | path | required | a finite object: XYZ, PDB, MOL2, SDF, LAMMPS data …; or a crystal file (CIF, POSCAR) with --sphere |
| `--sphere` | number | — | cut a sphere of this diameter (nm) from the crystal: a nanoparticle |
| `--radiation` | text | `xray` | xray or neutron |
| `--deuterate` |  | `off` | neutron: H as D |
| `--wavelength` | text | `CuKa1` | for the 2θ curve: CuKa1, CuKa, MoKa, CoKa or Å |
| `--two-theta` | text | `5,80` | 2θ range in degrees, from,to |
| `--q-range` | text | — | instead of 2θ: a q range in Å⁻¹, from,to |
| `--points` | integer | `2000` | points on the curve |
| `--b-iso` | number | `0` | an isotropic Debye–Waller B, Å² (thermal damping) |
| `--bin-width` | number | `0.005` | pair-distance bin, Å |
| `--out` | path | — | folder for the CSV and figure (default: beside the file) |

The scattering of a finite object, with no periodic cell (ADR-0055 C3): a nanoparticle, a cluster, a molecule, a
single chain or a nanotube. The Debye equation, I(q) = Σ_i Σ_j w_i w_j sin(q r_ij)/(q r_ij), averages over every
orientation exactly; MolForge sums it through each element pair's distance histogram (`--bin-width`, 0.005 Å).
- **Input:** any structure file MolForge reads. Give a crystal with `--sphere D` (nm) for a spherical nanoparticle
  cut from it. Its peaks sit at the Bragg angles and broaden with size, with the small fringes of a finite crystal
  beside them.
- **Output:** the intensity per atom against q, and against 2θ with the X-ray polarisation factor (no Lorentz
  factor, absorption or Compton scattering); the curve's maxima are printed.
- **Thermal motion:** `--b-iso` damps the pair terms by exp(−B q²/8π²).
- **Size:** up to 60,000 atoms (about a minute); the work grows as N².
- **The object must be whole:** a molecule split across a periodic box scatters as two pieces. Unwrap it first.

```
# a 5 nm silicon particle
molforge debye si.cif --sphere 5 --two-theta 20,80
# a molecule, neutrons, against q
molforge debye c60.xyz --q-range 0.2,10 --radiation neutron
```

### `molforge sq`

The total structure factor S(q) (Faber–Ziman, X-ray or neutron weighted), each element pair's share and G(r), from a job's frames, as Analyze's Scattering modifier computes them (ADR-0038).

```
molforge sq TARGET [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `TARGET` | path | required | a job folder with a trajectory, or a LAMMPS data file (one frame, e.g. a job's final.data or a stored network) |
| `--radiation` | text | `xray` | xray or neutron |
| `--deuterate` |  | `off` | neutron: H as D |
| `--route` | text | `direct` | direct (the box's reciprocal lattice) or rdf (Fourier transform of g(r), Lorch window) |
| `--q-max` | number | `20` | Å⁻¹ |
| `--frames` | text | `:` | frames start:stop:every |
| `--measured` | path | — | a measured S(q) (q, S) to overlay, scaled, with R_wp |
| `--out` | path | — | folder for the CSV files and figures (default results/analysis/scattering in the job folder) |

The total structure factor S(q) of a box, Faber–Ziman normalised, X-ray or neutron weighted (with `--deuterate` for
hydrogen), each element pair's share of S(q) − 1, and the reduced pair distribution function G(r) (ADR-0038), as
Analyze's **Scattering** modifier computes them. The default route sums exactly on the box's own reciprocal lattice;
`--route rdf` transforms the partial g(r) with a Lorch window instead. q below 2π/L of the box is not reported. The
target is a job folder with a trajectory, or a LAMMPS data file (one frame); a job that saved no frames is refused,
so that its input structure is never analysed by mistake.

```
# X-ray S(q) of a stored network, to 20 Å⁻¹
molforge sq epoxy/system/data.network

# neutron S(q) of a trajectory, every 5th frame, hydrogen as deuterium
molforge sq water/jobs/<job> --radiation neutron --deuterate --frames ::5
```

### `molforge sorption`

An adsorption isotherm on a rigid host by GCMC (ADR-0039): LAMMPS fix gcmc, pure Monte Carlo, the fugacity from Peng-Robinson; each pressure's absolute (and, with --pore-volume, excess) loading with its SE, the isosteric heat by the fluctuation formula, the acceptance rates. Runs here, or with --bundle as one-core runs packed into 32/16/8-core jobs after a pilot here times them.

```
molforge sorption FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder for the runs and results |
| `--framework` | path | — | the host crystal: CIF, POSCAR or extended XYZ |
| `--model` | text | — | the framework model: a JSON file of per-element eps_K, sigma, charge with its source (see core/sorption/framework.py) |
| `--box` | number | — | no framework: bulk gas in a cubic box of this edge (Å), to check the gas model's density against Peng-Robinson |
| `--sorbate` | text | required | ch4, co2, n2 or he (TraPPE; helium for void fractions) |
| `--T` | number | `300` | K |
| `--pressures` | text | required | bar, comma-separated |
| `--replicas` | integer | `1` | independent seeds per pressure |
| `--repeats` | text | `auto` | supercell repeats a,b,c (auto: twice the cutoff) |
| `--steps` | integer | `20000` | Monte Carlo steps per run |
| `--exchanges` | integer | `10` | insertion/deletion attempts per step |
| `--moves` | integer | `10` | translation/rotation attempts per step |
| `--sample` | integer | `20` | record N and U every this many steps |
| `--pore-volume` | number | — | helium pore volume in Å³ per simulation cell, for the excess loading (molforge henry --sorbate he) |
| `--bundle` |  | `off` | export a cluster bundle instead of running here |
| `--cluster` | text | — | the cluster profile (with --bundle) |
| `--account` | text | — | the allocation the bundle charges (required with --bundle) |
| `--partition` | text | `single` | the partition (charged per core-hour) |
| `--reference` | text | repeatable | a reference isotherm CSV to plot beside the result (P_bar and mol_per_kg, per_cell or density_mol_L; '# label: ...' names it); repeatable |
| `--timing-from` | path | — | a returned sorption bundle of the same host and sorbate: project the run time from its slowest run's cluster timing (at full loading) instead of a pilot here |

An adsorption isotherm by grand-canonical Monte Carlo (ADR-0039): LAMMPS `fix gcmc` on a rigid host, with no time
integration, the gas's fugacity from Peng–Robinson. The host is any crystal file, repeated until each width is twice
the cutoff, with a framework model: `trappe-zeo` (TraPPE-zeo, Bai et al. 2013, Table 2, for all-silica zeolites) or a
JSON file of per-element ε/k_B, σ and charge with its source. The gas is TraPPE CH₄, CO₂ or N₂. Each pressure gives the
absolute loading (molecules per cell, mol/kg) with its block-averaged SE and a drift check, the isosteric heat by the
fluctuation formula, and the acceptance rates; replicas are combined, and `isotherm.csv` names every source. With
`--pore-volume` (from `molforge henry --sorbate he`) the excess loading is given too. It also draws `isotherm.png` and `.svg`, with SE bars and any `--reference` isotherms (a CSV of `P_bar` and `mol_per_kg`, `per_cell` or `density_mol_L`, with a `# label:` line) as open markers. `--box` runs the gas alone in a
cubic box, to compare the gas model's density with Peng–Robinson.

With `--bundle`, the runs are not started here: a short pilot at the highest pressure times one run, and the one-core
runs are packed into 32-, 16- or 8-core jobs on the `single` partition, showing the SUs they hold; copy the bundle to
the cluster, submit it, copy the results back and read them with `molforge sorption-import`.

```
# CO2 in silicalite-1 at 305 K, three replicas per pressure, here
molforge sorption runs --framework MFI.cif --model trappe-zeo --sorbate co2 --T 305 --pressures 0.1,1,5,10,20 --replicas 3

# the same as a cluster bundle charged to an allocation
molforge sorption runs --framework MFI.cif --model trappe-zeo --sorbate co2 --T 305 --pressures 0.1,1,5,10,20 --replicas 3 --bundle --cluster mycluster --account hpc_alloc_A

# TraPPE CO2 as a bulk gas in a 30 Å box, against Peng-Robinson
molforge sorption runs --box 30 --sorbate co2 --T 300 --pressures 1,10,20,30
```

### `molforge sorption-import`

Analyse a sorption bundle the user copied back into &lt;folder&gt;/results/&lt;id&gt;/: every run, the isotherm table with replicas combined, failed runs named.

```
molforge sorption-import FOLDER BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | the folder the bundle was exported from |
| `BUNDLE_ID` | text | required | the bundle's id (sorption-YYYYMMDD-HHMMSS) |
| `--reference` | text | repeatable | a reference isotherm CSV to plot beside the result (as for molforge sorption); repeatable |

Reads a sorption bundle copied back into `<folder>/results/<id>/`: every run's loading, SE, drift check and
acceptance, the isotherm with replicas combined (or, for `--box` runs, the gas density beside Peng–Robinson),
`isotherm.csv` and the figure. Runs that failed are named with the reason; a run stopped by the wall-time limit is
kept, and labelled, when at least half its samples were written.

```
molforge sorption-import runs sorption-20261211-101500

# with measured points beside it
molforge sorption-import runs sorption-20261211-101500 --reference measured_305K.csv
```

### `molforge sorption-continue`

Carry returned GCMC runs on (ADR-0039): each starts from its final configuration (final.data, else its last checkpoint), with a new seed; the earlier samples stay in front of the new ones, so the equilibration start is found over the whole history. The wall time comes from the runs' own cluster logs. Runs from older versions wrote no final configuration and cannot be continued.

```
molforge sorption-continue FOLDER BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | the folder the bundle was exported from |
| `BUNDLE_ID` | text | required | the returned bundle whose runs to carry on |
| `--runs` | text | `unequilibrated` | which runs: 'unequilibrated' (the points whose replicas drift), 'all', or names p02_r1,p03_r2 |
| `--steps` | integer | `20000` | further Monte Carlo steps per run |
| `--cluster` | text | required | the cluster profile |
| `--account` | text | required | the allocation the bundle charges |
| `--partition` | text | `single` | the partition |

Carries returned GCMC runs on, for points that had not settled: each run starts from its final configuration (or its
last checkpoint, written every 5000 steps) with a new seed, and its earlier samples are kept in front of the new ones,
so the equilibration start is found over the whole history. By default it takes every replica of each pressure where
any replica failed the drift check. The wall time comes from the runs' own cluster logs. Import the bundle first;
runs from older versions wrote no final configuration and cannot be continued.

```
molforge sorption-continue runs sorption-20261212-101500 --steps 20000 --cluster mycluster --account hpc_alloc_A

# chosen runs only
molforge sorption-continue runs sorption-20261212-101500 --runs p05_r1,p05_r2 --cluster mycluster --account hpc_alloc_A
```

### `molforge sorption-sitemap`

Where the sorbate sits (ADR-0039 §7): the density of the molecules' centres folded into one unit cell and copied by the crystal's symmetry, its densest sites, a cube file and projections along a, b and c. Runs save 200 frames each; runs from older versions give their final and last checkpoint configurations.

```
molforge sorption-sitemap FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a sorption folder: a returned bundle or a local isotherm folder |
| `--pressure` | text | repeatable | the pressure(s) in bar; default every one |
| `--spacing` | number | `0.4` | grid spacing (Å) |
| `--sigma` | number | `0.6` | Gaussian smoothing (Å) |
| `--out` | path | — | where the files go (default &lt;folder&gt;/sitemap) |

Where the sorbate sits (ADR-0039 §7): each molecule's centre from the runs at one pressure, folded into one unit cell
and copied by the crystal's symmetry (found from the framework), as a smoothed density. Per pressure it writes a cube
file with the framework (VMD, OVITO), the densest sites as CSV (fractional position, multiplicity, molecules within
1.5 Å per unit cell) and projections along a, b and c (PNG and SVG), into `<folder>/sitemap`. Runs save 200
configurations each; runs from older versions give only their final configuration and last checkpoint.

```
molforge sorption-sitemap runs/results/sorption-20261212-101500

# one pressure, a finer grid
molforge sorption-sitemap runs/results/sorption-20261212-101500 --pressure 1 --spacing 0.3
```

### `molforge water-mu`

TIP3P's own saturated chemical potential (ADR-0039 caution 3), the reference a humidity needs: one molecule decoupled from its liquid in 22 windows (charges, then soft-core LJ), BAR between them, each window and replica one core, as a cluster bundle. The pair settings are GAFF's (10 Å, tail, PPPM), those of the uptake runs.

```
molforge water-mu FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder for the runs and the bundle |
| `--T` | number | `298` | temperature (K) |
| `--replicas` | integer | `2` | independent replicas of every window |
| `--production-ps` | number | `500` | production per window (ps) |
| `--equilibrate-ps` | number | `100` | equilibration per window (ps) |
| `--ms-per-step` | number | `0` | skip the local timing: ms per step to size the jobs |
| `--cluster` | text | required | the cluster profile |
| `--account` | text | required | the allocation the bundle charges |
| `--partition` | text | `single` | the partition |

TIP3P's own saturated chemical potential at a temperature (ADR-0039 caution 3): the reference a relative humidity is
measured against, since TIP3P's vapour pressure is not water's. One molecule is decoupled from its liquid in 22
windows, its charges first and then its Lennard-Jones by a soft core, with BAR between neighbouring windows. Each
window and replica is one core in a cluster bundle; a 1000-step pilot here sizes the jobs (`--ms-per-step` skips it).
The pair settings are GAFF's (10 Å, tail correction, PPPM), the same as the uptake runs'.

```
molforge water-mu runs --T 298 --replicas 2 --cluster mycluster --account hpc_alloc_B
```

### `molforge water-mu-import`

BAR over a returned water-mu bundle: TIP3P's μ_ex, its saturation fugacity (the vapour pressure a humidity is measured against) and the liquid density, each with its SE; written to water_mu_&lt;T&gt;K.json in the bundle.

```
molforge water-mu-import FOLDER BUNDLE_ID
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | the folder the bundle was exported from |
| `BUNDLE_ID` | text | required | the bundle's id |

Reads a returned water-mu bundle: μ_ex (BAR over all replicas, its SE from replica and time blocks), the liquid
density, and the saturation fugacity f_sat = ρ k_B T exp(βμ_ex) with the relative SE it gives a humidity. Writes
`water_mu_<T>K.json` in the bundle; any window that did not finish is named and the result refused.

```
molforge water-mu-import runs sorption-20261212-164010
```

### `molforge water-uptake`

Water uptake of flexible hosts (ADR-0039 §6, roadmap 7.4): TIP3P inserted and deleted by fix gcmc while NPT MD lets the host swell, one run per host and fugacity, each one core, as a cluster bundle. Humidities follow on import from TIP3P's own saturation fugacity (water-mu-import).

```
molforge water-uptake FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder for the runs and the bundle |
| `--data` | text | required | a host's data file (repeat: one per network) |
| `--params` | text | required | its parameter include, in the same order |
| `--name` | text | repeatable | a name for each host (default network_1, ...) |
| `--fugacity-mbar` | text | repeatable | water fugacities (mbar); default 6, 10, 15, 20, 28, 38, 50, 70 |
| `--T` | number | `298` | temperature (K) |
| `--production-ps` | number | `2000` | hybrid GCMC/MD production (ps) |
| `--equilibrate-ps` | number | `200` | dry NPT before any water (ps) |
| `--ms-per-step` | number | required | one-core MD speed of the host on the cluster (ms/step) |
| `--timing` | text | `as given` | where ms-per-step came from (shown in the README) |
| `--cluster` | text | required | the cluster profile |
| `--account` | text | required | the allocation the bundle charges |
| `--partition` | text | `single` | the partition |

Water uptake of flexible hosts (ADR-0039 §6): for each host (a cured network's data file and its parameter include)
and each water fugacity, one run that equilibrates the dry host by NPT, then inserts and deletes rigid TIP3P with
`fix gcmc` while NPT MD lets the host swell. Each run is one core; the bundle names its allocation and SUs. Give
the host's one-core MD speed on the cluster (`--ms-per-step`, e.g. from an earlier run's log); the attempts are
counted on top. Humidities are attached on import, from TIP3P's own saturation fugacity.

```
molforge water-uptake runs --data net1/data.network --params net1/network.params --data net2/data.network --params net2/network.params --ms-per-step 12 --cluster mycluster --account hpc_alloc_B
```

### `molforge water-uptake-import`

A returned water-uptake bundle: the uptake (molecules, wt %, mmol/g) and swelling of every run, their mean over the hosts at each fugacity and, with --water-mu, the humidities and the uptake at 30, 60 and 90 %. Writes uptake_results.json and the isotherm figure (PNG, SVG) in the bundle.

```
molforge water-uptake-import FOLDER BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | the folder the bundle was exported from |
| `BUNDLE_ID` | text | required | the bundle's id |
| `--water-mu` | path | — | water_mu_&lt;T&gt;K.json from water-mu-import, for humidities |

Reads a returned water-uptake bundle: per run the water molecules, wt % and mmol/g of the dry host, the swelling
against the same run's dry volume, the drift check and the acceptance; per fugacity the mean over the hosts. With
`--water-mu` (the `water_mu_<T>K.json` of water-mu-import) each fugacity gets its humidity and the uptake is
interpolated at 30, 60 and 90 %, with f_sat's SE carried in. Writes `uptake_results.json` and the isotherm figure.

```
molforge water-uptake-import runs sorption-20261213-101500 --water-mu water/results/sorption-20261212-164010/water_mu_298K.json
```

### `molforge water-uptake-continue`

Carry returned water-uptake runs on (ADR-0039 §6): each starts from its final configuration (waters, anchor and velocities), with no second dry NPT and a new seed; its dry volume and earlier samples come along, so the swelling keeps its reference and the production start is found over the whole history. The wall time comes from the runs' own cluster logs. Import the new bundle with water-uptake-import.

```
molforge water-uptake-continue FOLDER BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | the folder the bundle was exported from |
| `BUNDLE_ID` | text | required | the returned, imported bundle to carry on |
| `--runs` | text | `unequilibrated` | which runs: 'unequilibrated' (every host at a fugacity where one drifts), 'all', or names network_1_f70mbar,... |
| `--production-ps` | number | `4000` | further hybrid GCMC/MD per run (ps) |
| `--cluster` | text | required | the cluster profile |
| `--account` | text | required | the allocation the bundle charges |
| `--partition` | text | `single` | the partition |

Carries returned water-uptake runs on when their water count is still rising. Each run starts again from its final
configuration (its waters, the anchor water and the velocities), with a new seed and no second dry NPT. Its dry
volume and earlier samples come along, so the swelling keeps its reference and the production start is found over
the whole history. By default every host at a fugacity where any host drifts is continued, so the hosts stay the
same length. The wall time comes from the runs' own cluster logs. Import the new bundle with water-uptake-import.

```
molforge water-uptake-continue runs sorption-20261213-101500 --production-ps 4000 --cluster mycluster --account hpc_alloc_A
```

### `molforge gas-transport`

Gas solubility, diffusion and permeability in a polymer (ADR-0047): per replica box, rigid TraPPE gas molecules at low loading run NVT (D from their MSD, only in the checked diffusive regime); each gas is inserted by Widom into frames of the polymer alone, saved before the gases go in (S, Henry's law). One job per replica; import with gas-transport-import.

```
molforge gas-transport FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder for the runs and the bundle |
| `--data` | text | required | an equilibrated polymer box's data file (repeat: one per replica) |
| `--params` | text | required | its parameter include, in the same order |
| `--protocol` | text | required | the LAMMPS input that ran it (its style lines), in the same order |
| `--gases` | text | `co2,ch4,n2,o2` | the gases (TraPPE, ADR-0039 library) |
| `--molecules` | integer | `10` | molecules of each gas in the box (10: the MSD of 5 is too noisy for the regime check) |
| `--T` | number | `298` | temperature (K) |
| `--production-ps` | number | `20000` | NVT production (ps), from a pilot |
| `--shake-h` |  | `off` | SHAKE on the polymer's bonds to hydrogen and 2 fs steps (half the MD cost; the speed given is per step) |
| `--host-ps` | number | `1000` | NVT of the polymer alone before the gases go in (ps): its frames are Widom's |
| `--npt-ps` | number | `0` | NPT of the polymer alone at --T and 1 atm first, the box then set to its mean volume (ps); needed when --T is not the temperature the box was equilibrated at |
| `--frame-every-ps` | number | `50` | polymer frames for Widom, every (ps) |
| `--widom` | text | `local` | where Widom runs: 'local' (MolForge's own, on the returned frames at import; no cluster time) or 'cluster' (LAMMPS fix widom in the job) |
| `--insertions` | integer | `1000` | LAMMPS Widom insertions per frame (--widom cluster) |
| `--ms-per-step` | number | required | the MD's speed on --cores cores of the cluster (ms/step) |
| `--ms-per-insertion` | number | `0` | one LAMMPS Widom insertion's cost on one core (ms; needed with --widom cluster) |
| `--timing` | text | `as given` | where the speeds came from (shown in the README) |
| `--cores` | integer | `8` | cores per replica (1, 2, 4 or 8) |
| `--cluster` | text | required | the cluster profile |
| `--account` | text | required | the allocation the bundle charges |
| `--partition` | text | `single` | the partition |

Gas solubility, diffusion and permeability in a polymer (ADR-0047). For each replica box (an equilibrated
polymer's data file, its parameter include and the input that ran it), rigid TraPPE gas molecules (10 of each gas
by default) are placed at random at least 2.2 Å from any atom, and the box runs NVT. The gases' positions give D.
Before the gases go in, the polymer alone runs NVT and saves frames (21 over `--host-ps`) for Widom: S comes from
those frames, computed by MolForge at import (`--widom local`, the default) or by LAMMPS's `fix widom` in the job
(`--widom cluster`, with `--ms-per-insertion`). `--npt-ps` runs NPT at `--T` first and sets the box to its mean
volume, for a temperature the box was not equilibrated at. One job per replica; `--ms-per-step` is the MD's speed
on `--cores` cores, from a pilot.

```
molforge gas-transport runs --data nr_1.data --params nr_1.params --protocol nr_1.in --data nr_2.data --params nr_2.params --protocol nr_2.in --data nr_3.data --params nr_3.params --protocol nr_3.in --production-ps 40000 --ms-per-step 4.1 --cluster mycluster --account hpc_alloc_A
```

### `molforge gas-transport-import`

A returned gas-transport bundle (ADR-0047): per gas S (cm³(STP) cm⁻³ bar⁻¹), D (cm²/s, or why it is not determined), P (Barrer) and the selectivities, mean ± SE over the replicas. Writes gas_transport_results.json.

```
molforge gas-transport-import FOLDER BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | the folder the bundle was exported from |
| `BUNDLE_ID` | text | required | the bundle's id |
| `--widom` | text | `local` | S from MolForge's own Widom on the returned frames ('local', computed here if missing) or from the job's LAMMPS fix widom ('cluster') |
| `--insertions` | integer | `1000000` | local Widom insertions per frame |

Reads a returned gas-transport bundle: per gas S (cm³(STP) cm⁻³ bar⁻¹), D (cm²/s) and P = S·D (Barrer), mean ±
SE over the replicas, and the selectivities. D is reported only in the diffusive regime: a decade of lag time,
within the first 30 % of the run, whose log–log MSD slope is within 0.1 of 1, with the MSD at least 50 Å² at its
start. The MSD is taken relative to the polymer's centre of mass, which each run records in `host_com.txt`, so a
drift of the whole box is not counted as diffusion. Otherwise D and P are "not determined", with the slope and MSD
reached. S is MolForge's own Widom on the returned frames (1,000,000 insertions per frame, `--insertions`; LJ
with the tail term and Ewald, as the run's force field), computed once and kept as `samples_np_<gas>.txt`;
`--widom cluster` reads the samples of a job that ran LAMMPS's Widom. A replica with too few Widom frames keeps its
D, and S is reported as not determined, with the reason. Writes `gas_transport_results.json`.

```
molforge gas-transport-import runs gas-20261218-101500
```

### `molforge gas-transport-arrhenius`

D of each gas at --at from runs at higher temperatures, by an Arrhenius fit of ln D against 1/T (ADR-0047), for a polymer that is not diffusive within a run at the target temperature. Each D carries the SE of its molecules' own D's; the result is labelled as extrapolated. Writes arrhenius_results.json.

```
molforge gas-transport-arrhenius RESULTS … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `RESULTS …` | text | required | imported gas-transport result folders (&lt;folder&gt;/results/&lt;bundle id&gt;), one per temperature |
| `--at` | number | `298` | the temperature to extrapolate D to (K) |
| `--s-from` | path | — | an imported result folder at --at whose S gives P = S x D (its Widom solubility) |

D at one temperature from imported gas-transport runs at others: the weighted fit of ln D against 1/T, each D with
the SE of its gas molecules' own D's, gives D at `--at` with its SE and the activation energy. With `--s-from` (a
run at `--at`), P = S × D. Labelled as extrapolated; with two temperatures nothing tests that the dependence is
Arrhenius. Writes `arrhenius_results.json`.

```
molforge gas-transport-arrhenius runs/results/gas-350 runs/results/gas-400 --at 298 --s-from runs/results/gas-298
```

### `molforge henry`

Widom insertion into the empty host (ADR-0039): the Henry constant and ⟨exp(-βΔU)⟩, or, for helium, the void fraction and pore volume (Myers and Monson 2002).

```
molforge henry FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder for the run |
| `--framework` | path | required | the host crystal |
| `--model` | text | required | the framework model file |
| `--sorbate` | text | required | ch4, co2, n2, or he for the helium void fraction |
| `--T` | number | `300` | K |
| `--insertions` | integer | `2000` | Widom insertions per step |
| `--steps` | integer | `200` | steps (the host never changes; each averages its insertions) |
| `--repeats` | text | `auto` | supercell repeats a,b,c |

Widom insertion into the empty host (ADR-0039): ⟨exp(−βΔU)⟩, the excess chemical potential and the Henry constant
in mol/(kg·bar). With `--sorbate he`, it gives the helium void fraction and pore volume (Myers and Monson 2002), which
`molforge sorption --pore-volume` turns into excess loadings; helium needs the model file's own helium–framework terms
(`cross`) with their source, and is refused without them.

```
molforge henry runs --framework MFI.cif --model trappe-zeo --sorbate co2 --T 305
molforge henry runs --framework MFI.cif --model mfi_with_helium.json --sorbate he --T 298
```

### `molforge chi`

The Flory-Huggins chi of two polymers from mixing energies (ADR-0042): every returned run's frames are rerun here, whole and molecule by molecule, for the intermolecular energy at the bulk conformations; the CEDs of the two pure melts and of each blend give the mixing energy, B and chi, with chi from solubility parameters beside it. Enthalpic only; the force field's chi. Without --blend, only chi from the solubility parameters of the two pure melts (always &gt;= 0, blind to specific interactions): for example the chi a DPD blend needs (cg-dpd).

```
molforge chi [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `--a` | path | required | the first pure component's project (a homopolymer melt) |
| `--b` | path | required | the second pure component's project |
| `--blend` | text | repeatable | a blend project of the two (repeatable: one per composition); without one, only χ from the solubility parameters |
| `--temperature` | number | `0` | K (default: the runs' last stage temperature) |
| `--v-ref` | number | `0` | reference volume, cm3/mol (default: the geometric mean of the two repeat units' molar volumes from the pure melts) |
| `--unit-mass-a` | number | `0` | A's repeat-unit molar mass, g/mol (default: from its builder) |
| `--unit-mass-b` | number | `0` | B's repeat-unit molar mass, g/mol (default: from its builder) |
| `--threads` | integer | `4` | cores for the reruns here |
| `--out` | path | — | the JSON to write (default: A/analysis/chi_A_B.json) |

The Flory–Huggins χ of two polymers from mixing energies (ADR-0042). Each project's newest replica group with a
trajectory is used (runs on this PC, or results copied back from a cluster): the two pure melts (`--a`, `--b`) and one or more blends of them. Every
frame of the last stage's second half is rerun here, once whole and once per molecule alone in the same box, so each
chain keeps its conformation and only the energy between molecules is counted (no gas phase). From the CEDs:

- Δe_mix = φ_A CED_A + φ_B CED_B − CED_blend (J/cm³), with φ by volume from the chains and the pure melts' densities;
- B = Δe_mix / (φ_A φ_B), which needs no reference volume;
- χ = V_ref B / RT, V_ref the geometric mean of the two repeat units' molar volumes unless `--v-ref` is given;
- χ from solubility parameters, V_ref (δ_A − δ_B)² / RT, beside it, and χ_c for the chains simulated.

χ is "resolved" when it is more than twice its SE. It is enthalpic only (no non-combinatorial entropy), and it is the
force field's χ. A blend is mixed at the start and does not have time to separate; Δe_mix is that of the mixed state.

```
# PS / PnBA at three compositions (the runs copied back into each project's results/)
molforge chi --a ps --b pnba --blend blend25 --blend blend50 --blend blend75
```

Variations:
- `--v-ref 100` reports χ at another reference volume (a source's convention); B is unchanged.
- `--unit-mass-a`, `--unit-mass-b`: the repeat units' molar masses when the projects were not built by the polymer
  or copolymer builders.
- The reruns are cached in each run's `inter_energy.json`; a second `chi` reads them.
- Without `--blend`: only χ from the solubility parameters of the two pure melts. It is always ≥ 0 and blind to
  specific interactions, but needs no blend run; it is the χ a DPD blend takes (`cg-dpd`, §13.26):
  `molforge chi --a nr --b ps --temperature 450 --unit-mass-a 68.119`.

### `molforge chi-check`

Before building or exporting a blend: the SE of chi it would give, from the two pure melts' runs alone (ADR-0042 §3). The pure melts are rerun here as `molforge chi` does (cached). Exit code 4 when the planned blends do not resolve the target chi.

```
molforge chi-check [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `--a` | path | required | the first pure component's project (a homopolymer melt) |
| `--b` | path | required | the second pure component's project |
| `--phi` | text | repeatable | A's volume fraction in the planned blend (repeatable) |
| `--replicas` | integer | `3` | replicas planned for each blend |
| `--target` | number | `0.03` | the χ the blends should resolve (\|χ\| &gt; 2 SE) |
| `--temperature` | number | `0` | K (default: the runs' last stage temperature) |
| `--v-ref` | number | `0` | reference volume, cm3/mol (default: as `molforge chi`) |
| `--unit-mass-a` | number | `0` | A's repeat-unit molar mass, g/mol (default: from its builder) |
| `--unit-mass-b` | number | `0` | B's repeat-unit molar mass, g/mol (default: from its builder) |
| `--threads` | integer | `4` | cores for the reruns here |

Run this before building or exporting a blend. From the two pure melts alone, it predicts the SE of χ that a blend at
each `--phi` (A's volume fraction) would give with `--replicas` replicas, and how many replicas of each of the three
systems would resolve `--target` (|χ| > 2 SE; default 0.03). The pure melts are rerun as `chi` does, from the same
cache. Exit code 4 when a planned blend would not resolve the target.

The blend has not been run, so its replica scatter is taken as the volume-weighted mean of the pure melts'. Treat the
SE as a lower bound: in the PS/PnBA example the blends' measured SE came out 1.6 (50 %) and 2.4 (25 %) times larger.

```
# Would three replicas at 25, 50 and 75 % PS resolve chi = 0.03?
molforge chi-check --a ps --b pnba --phi 0.25 --phi 0.5 --phi 0.75
```

### `molforge solvation`

Hydration free energy by decoupling (ADR-0044): GAFF2 + RESP solute in TIP3P, charges off in water and in the gas phase, then soft-core vdW off in water; BAR between neighbouring windows (pymbar), TI beside it. Prepares every replica's 18 water windows and runs the 6 gas-phase windows here; with --run-water runs the water windows here too (else export them with `molforge solvation-export`). Windows already finished are kept.

```
molforge solvation FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder for the solute's windows and results |
| `--smiles` | text | required | the solute (a SMILES or a structure file); neutral |
| `--name` | text | — | the solute's name (default from the SMILES) |
| `--replicas` | integer | `3` | independent water boxes, each with its own windows |
| `--charges` | text | `resp` | the charge method (GAFF2's: resp, resp_multi, chelpg) |
| `--waters` | integer | — | TIP3P molecules (default: at least 800, and 12 Å from the solute to the box edge) |
| `--temperature` | number | `298.15` | K |
| `--production-ps` | number | `1000` | production per water window (ps) |
| `--equilibrate-ps` | number | `200` | NPT equilibration per water window (ps) |
| `--run-water` |  | `off` | also run every water window here, one after another (the local pilot) |
| `--parallel` | integer | `1` | water windows run side by side here, one core each (as a bundle runs them); 1 runs them one after another |
| `--accel` | text | `omp` | omp \| cpu with --parallel 1 (the soft-core GPU style stops when compute fep changes lambda) |
| `--threads` | integer | `4` | OpenMP threads per window with --parallel 1 |
| `--seed` | integer | `2026` | Packmol and velocity seeds start here |

Hydration free energy by decoupling (ADR-0044; §7.8 *Hydration free energy*). The solute is typed with GAFF2 and
charged (RESP by default), then each replica gets its own TIP3P box and its 18 water windows. The 6 gas-phase
windows run here straight away, in about a minute. With `--run-water` the water windows run here too, on the CPU
(`--parallel N` side by side, one core each); without it, export them with `solvation-export`. Run the command again on the same folder to finish
windows that are missing. Finished ones are kept.

```
# A local pilot: one replica, every window here, 10 at a time
molforge solvation runs/ethanol --smiles CCO --name ethanol --replicas 1 --run-water --parallel 10
# Three replicas, water windows for the cluster
molforge solvation runs/phenol --smiles "c1ccc(O)cc1" --name phenol
```

### `molforge solvation-export`

Bundle the water windows of `molforge solvation` as one-core runs packed into 32/16/8-core jobs (ADR-0044), after timing the slowest kind of window here on one core. The README names the allocation and the projected SUs; MolForge makes no connection. Copy the bundle back and run `molforge solvation-analyse`.

```
molforge solvation-export FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder prepared by `molforge solvation` |
| `--cluster` | text | required | the cluster profile |
| `--account` | text | required | the allocation the bundle charges |
| `--partition` | text | `single` | the partition (charged per core-hour) |
| `--ms-per-step` | number | — | one core's milliseconds per step, measured elsewhere (default: timed here on one core) |
| `--pilot` | path | — | a finished one-replica pilot folder: its BAR SE predicts the SE of this run before export |
| `--margin` | number | `1.5` | each job asks for this times the projected time |

The water windows that haven't run, as one-core runs packed into 32-, 16- and 8-core jobs. Before export, the
slowest kind of window (fully decoupled) is timed here on one core for 2.5 ps; `--ms-per-step` gives a timing
measured elsewhere instead. Each job asks for `--margin` times the projected time. The README names the allocation
and the projected SUs, and MolForge makes no connection. `--pilot` takes a finished one-replica pilot and predicts
the SE of this run from its BAR SE (inflated by 1.5 and divided by √replicas).

```
molforge solvation-export runs/phenol --cluster mycluster --account my_allocation --pilot runs/ethanol
```

### `molforge solvation-analyse`

ΔG_hyd from the gas-phase windows and every replica's water windows (here, or copied back into results/&lt;bundle&gt;/): BAR per neighbouring pair with its SE and overlap, TI beside it, the replicas' mean and SE, and the checks (ADR-0044). Writes solvation_result.json.

```
molforge solvation-analyse FOLDER BUNDLE_ID [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a folder prepared by `molforge solvation` |
| `BUNDLE_ID` | text | optional | a returned bundle (its results/&lt;id&gt; is searched with the others) |
| `--drop` | number | `0.1` | fraction of each window's samples dropped first |

ΔG_hyd from the gas-phase windows and every replica's water windows, found here or in a bundle copied back into
`results/<bundle>/`. Each pair of neighbouring windows gets BAR (pymbar) on decorrelated samples, with its SE and
overlap, and TI is reported beside it. The report gives each replica, the mean with its SE between replicas, the
charge and vdW parts, and the checks: BAR against TI, the smallest overlap, and replica scatter against the BAR SE.
It writes `solvation_result.json`. A missing window is named, and that replica is left out.

```
molforge solvation-analyse runs/phenol solvation-20261213-120000
```

### `molforge property list`

Every property module: its protocol, its analysis settings with their defaults, the files each job needs.

```
molforge property list
```

Every property module (ADR-0028): its protocol, its analysis settings with their defaults, and the files a job must
leave for it.

```
molforge property list
```

### `molforge property analyse`

A group again with other analysis settings (a new version beside the import-time result, no simulation), or a module on any run folder that has the files it needs. Every report says which version it shows and why.

```
molforge property analyse DIRECTORY TARGET [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `TARGET` | text | required | a replica group of the project, or a run folder |
| `--module` | text | — | for a run folder: the module (molforge property list) |
| `--set` | text | repeatable | an analysis setting, key=value (repeat it) |
| `--version` | integer | — | show this version of a group's result (0: the import-time result) instead of re-analysing |
| `--export` | path | — | also write the result shown (JSON, CSV, citations.bib) into this folder |

A replica group again with other analysis settings, or a module on any run folder that has the files it needs. A
re-analysis costs no simulation: it is saved as a new version beside the import-time result, which is never
replaced. Every report says which version it shows and why, how many versions exist and the spread of their results.

```
# the group's import-time result, with its versions
molforge property analyse myproject G20261129-101500-ab12

# again with other analysis settings: saved as the next version
molforge property analyse myproject G20261129-101500-ab12 --set low_shifts=2 --set high_shifts=2

# show version 1, and write it (JSON, CSV, citations.bib) into a folder
molforge property analyse myproject G20261129-101500-ab12 --version 1 --export results/tg_v1

# a run folder from outside a protocol group
molforge property analyse myproject runs/scan1 --module tg_scan
```

A folder that lacks a file the module reads is refused (exit code 3), with the file and the setting that writes it.
A group whose summary failed at import gets a re-analysis with the module's defaults, and the report says why.

### `molforge property gas`

The gas phase of every completed replica of a liquid group, here, for ΔHvap: one molecule cut from the packed box (its types and charges), no periodic box, at the group's temperature. Each replica's log.gas goes into its own job folder, where the analysis looks first, then the group is re-analysed with the module's defaults. Finished gas runs are not repeated. The window's Run Gas Phase does the same for a liquid with a name.

```
molforge property gas DIRECTORY GROUP [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `GROUP` | text | required | the liquid validation (or CED) group |
| `--threads` | integer | `1` | CPU threads LAMMPS uses for each gas run |

The gas phase of a liquid validation or cohesive energy group, here, for ΔHvap: one molecule cut from the project's
packed box, no periodic box, at the group's temperature, one run per replica. Each replica's `log.gas` goes into its
own job folder, then the group is re-analysed. Finished gas runs are not repeated. It works whether or not the
protocol named the liquid; the window's **Run Gas Phase Here** needs the name.

```
molforge property gas myproject G20261213-050312-cc6b
```

### `molforge property check`

The feasibility check alone (ADR-0028 §4): the expected signal against its SE for this box, the protocol's run lengths and the replica count. Exit code 4 when it is not resolvable at this size.

```
molforge property check DIRECTORY PROTOCOL [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `PROTOCOL` | text | required | the property protocol (molforge property list) |
| `--replicas` | integer | `0` | replicas of the export (0 = the protocol's default: 3, viscosity 30) |
| `--set` | text | repeatable | a protocol setting, key=value (repeat it) |
| `--pilot/--no-pilot` |  | `--no-pilot` | run the noise pilot here first when the system has none |
| `--skip-pilot` | text | — | record the noise pilot as skipped, with this reason |
| `--protocol` | text | — | the density protocol file whose system is checked (default: the only one) |

The feasibility check alone: the signal the protocol is trying to measure against the SE it will have for this box,
its run lengths and the replica count (thermal noise from the system's noise pilot, scatter between replicas from
the noise registry or the module's reference case).

```
molforge property check myproject step_strain --replicas 3
molforge property check myproject step_strain --pilot                # run the noise pilot here first
molforge property check myproject tg_scan --skip-pilot "a quick look"  # recorded as skipped
molforge property check myproject step_strain --set hold_off_ns=20
```

Exit code 4 when the signal is not resolvable at this size (an export then asks you to confirm).

### `molforge conservation`

Network-conservation report: did every analysed exchange hold of the project keep its network (per mechanism)? Written to analysis/network_conservation.json.

```
molforge conservation DIRECTORY
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |

For vitrimer exchange runs: did every analysed exchange hold keep its network, per mechanism? Written to
`analysis/network_conservation.json`. **Analyze › Network Conservation Report** shows the same.

```
molforge conservation vitrimer_proj
```

### `molforge cite`

A BibTeX file of the papers to cite for what the project used: its force fields and charges, the programs that built, packed and cured it, LAMMPS and ORCA (with their own lists from the job folders) and the analysis libraries. Each entry says what it was used for.

```
molforge cite DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--out/-o` | path | — | the .bib file to write (default: DIRECTORY/citations.bib) |
| `--show` |  | `off` | print the BibTeX instead of writing a file |

Writes `citations.bib`: the papers to cite for what the project used. MolForge reads its own records (each
structure's force field and charge method, the packing, the cure, an imported file's reader, the saved analysis
pipelines) and the lists the programs wrote themselves, LAMMPS in each `log.lammps` and ORCA in each `.bibtex` file.
A comment above each entry says what it was used for, so you can drop what your paper does not need. The same file
comes from **File › Export Citations…**, and every job folder and job bundle has its own `citations.bib`.

```
molforge cite epoxy_net
```

Variations:
- `molforge cite epoxy_net -o D:\paper\refs.bib` writes it where you say.
- `molforge cite epoxy_net --show` prints the BibTeX without writing a file.
- A citation recorded only as text (a reaction's literature, a potential you added with your own citation) has no
  BibTeX entry; it is listed as a comment at the top of the file.

## 11.9 QM hand-off

ORCA jobs, QM outputs, regions cut from MD structures.

### `molforge qm read`

Read an ORCA output, a Gaussian log or a formatted checkpoint, and summarise it.

```
molforge qm read FILE [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FILE` | path | required | the file to read |
| `--json` | path | — | also save the result as JSON |

Reads an ORCA output, a Gaussian log or a formatted checkpoint and prints a summary: method, energy, the geometry,
and the gradient, Hessian and charges when present.

```
molforge qm read job.out
molforge qm read freq.log --json freq.json
```

`--json` saves the result in MolForge's own format, which `qm extxyz` and `finetune build` take.

### `molforge qm region`

Cut a QM region around atoms of an MD structure, with hydrogen link atoms, and give its charge.

```
molforge qm region DATA [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DATA` | path | required | the structure: a LAMMPS data file (.gz too) |
| `--centre` | text | — | atom numbers (1-based, as in the data file), e.g. 120,121 |
| `--before` | path | — | the data file the cure started from: centre on its reacted sites (--site) |
| `--site` | integer | `1` | with --before: which reacted bond (1 = the first) |
| `--radius` | number | `5` | Å around the centre atoms |
| `--out` | path | — | write the capped region as .xyz |

Cuts a QM region out of an MD structure (a LAMMPS data file): every molecule fragment within `--radius` of the
centre atoms, cut at sp3 C–C bonds and capped with hydrogen link atoms, and its charge.

```
# around two atoms
molforge qm region system\data.dgeba_ipda --centre 120,121 --radius 6 --out region.xyz

# around the first bond the cure formed
molforge qm region system\data.cured --before system\data.uncured --site 1
```

### `molforge qm export`

Export a structure (or a region of one) to ORCA: run here (--here) or as a job bundle (--cluster).

```
molforge qm export DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--structure` | path | — | a structure file or LAMMPS data file (default: the project's current molecule) |
| `--centre` | text | — | with a data file: cut a region around these atom numbers |
| `--radius` | number | `5` | the region's radius (Å) |
| `--kind` | text | `sp` | sp \| engrad \| opt \| freq \| optfreq \| scan \| nebts |
| `--level` | text | `hf` | hf \| b3lyp \| wb97x \| r2scan \| xtb |
| `--keywords` | text | — | an ORCA keyword line instead of --level |
| `--charge` | integer | — | total charge (default: the molecule's, or the region's) |
| `--mult` | integer | — | multiplicity (default: 1 or 2 from the electron count) |
| `--here` |  | `off` | run with this PC's ORCA now |
| `--nprocs` | integer | `4` | cores, here |
| `--cluster` | text | — | write a job bundle for this cluster profile |
| `--account` | text | — | the allocation the bundle is charged to (required) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--ntasks` | integer | `16` | MPI tasks (or cores) per job |
| `--walltime` | integer | `120` | minutes |

Exports the project's molecule, any structure, or a region of a data file to ORCA, and runs it here (`--here`) or
writes a bundle (`--cluster`).

```
# an HF single point of the current molecule, here
molforge qm export myproj --here

# a B3LYP optimisation + frequencies as a cluster bundle
molforge qm export myproj --kind optfreq --level b3lyp --cluster mycluster --account hpc_alloc_A

# a region of a cured network, gradient with ωB97X
molforge qm export myproj --structure system\data.cured --centre 120,121 --radius 5 --kind engrad --level wb97x --cluster mycluster --account hpc_alloc_A
```

Variations: `--keywords "! PBE0 D3BJ def2-TZVP"` instead of a level; `--charge` and `--mult` override the defaults;
`--kind scan` and `--kind nebts` for scans and transition states.

### `molforge qm import`

Read a finished QM bundle (copied back into results/) or any QM output into the project.

```
molforge qm import DIRECTORY WHAT
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `WHAT` | text | required | a bundle id (qmx-…) or a QM output file |

Reads a finished QM bundle (copied back into `results/`) or any QM output file into the project.

```
molforge qm import myproj qmx-ethanol-20261128-120000
molforge qm import myproj D:\gaussian\freq.log
```

### `molforge qm extxyz`

Write QM results as an extended XYZ training set (energies in eV, forces in eV/Å), as MACE reads it.

```
molforge qm extxyz OUT INPUTS … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `OUT` | path | required | the file or folder to write |
| `INPUTS …` | text | required | QM outputs, or results saved as .json |
| `--all-frames` |  | `off` | also frames without forces |

Writes QM results as an extended XYZ file (energies in eV, forces in eV/Å), the format MACE trains on.

```
molforge qm extxyz train.xyz results\qmx-ethanol-20261128-120000\job.out results\qmx-ethanol-20261128-123000\job.out
molforge qm extxyz all.xyz a.json b.json --all-frames
```

Windows does not expand `*` for programs: list the files, or use a folder with `finetune build`.

`--all-frames` also writes frames without forces (an optimisation's steps).

## 11.10 MACE fine-tuning

Labels, training sets, fine-tune bundles.

### `molforge finetune labels`

Cut neutral regions around random atoms of an MD structure and label them with energies and forces.

```
molforge finetune labels DIRECTORY [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `--data` | path | required | the structure to sample: a LAMMPS data file (.gz too) |
| `--n` | integer | `20` | regions to cut and label |
| `--radius` | number | `4` | Å |
| `--seed` | integer | `20261128` | random seed (the same seed gives the same result) |
| `--level` | text | `wb97x` | hf \| b3lyp \| wb97x \| r2scan \| xtb |
| `--here` |  | `off` | label them with this PC's ORCA now |
| `--nprocs` | integer | `4` | cores ORCA uses here |
| `--cluster` | text | — | the cluster profile's name |
| `--account` | text | — | the allocation the bundle is charged to (required with --cluster) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--ntasks` | integer | `16` | MPI tasks (or cores) per job |
| `--walltime` | integer | `240` | minutes |

Cuts neutral regions around random C, N, O or S atoms of an MD structure and labels each with an energy and forces,
here or as a bundle.

```
molforge finetune labels myproj --data system\data.cured --n 200 --cluster mycluster --account hpc_alloc_A
molforge finetune labels myproj --data system\data.cured --n 10 --level xtb --here
```

Variations: `--radius 5` for larger regions; `--level` as in `qm export`; `--seed` for another draw.

### `molforge finetune labels-import`

Read a labelling bundle copied back into results/.

```
molforge finetune labels-import DIRECTORY BUNDLE
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE` | text | required | the bundle's id: its folder name under `bundles/` |

```
molforge finetune labels-import myproj qml-cured-20261128-130000
```

### `molforge finetune build`

Build train/valid/test sets (MACE's extended XYZ) from QM results, refusing mixed levels and charged frames.

```
molforge finetune build OUT INPUTS … [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `OUT` | path | required | the file or folder to write |
| `INPUTS …` | text | required | QM outputs, saved results (.json) or folders of them |
| `--valid` | number | `0.1` | fraction of the frames in the validation set |
| `--test` | number | `0.1` | fraction of the frames in the test set |
| `--seed` | integer | `20261128` | random seed (the same seed gives the same result) |

Train, validation and test sets from QM results. Mixed QM levels and charged frames are refused; frames are split by
source, so neighbouring frames of one trajectory never sit in both train and test.

```
# from a labelling bundle's results folder
molforge finetune build ft_set results\qml-cured-20261128-130000

# several sources, larger validation and test sets
molforge finetune build ft_set results\qml-cured-20261128-130000 results\qmx-ethanol-20261128-120000\job.out --valid 0.15 --test 0.15 --seed 7
```

OUT is a folder: it receives `train.xyz`, `valid.xyz`, `test.xyz` and `manifest.json`. The inputs are QM outputs,
saved results (`.json`) or folders of them.

### `molforge finetune export`

Write the fine-tune bundle: one GPU job per seed.

```
molforge finetune export DIRECTORY TRAINING_SET [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `TRAINING_SET` | path | required | the folder `finetune build` wrote |
| `--foundation` | text | required | the foundation model: a Potential Manager name or sha256 |
| `--name` | text | `finetune` | a name for what is made |
| `--seeds` | text | `1,2,3` | comma-separated seeds; one GPU job per seed |
| `--epochs` | integer | `200` | maximum training epochs |
| `--batch` | integer | `8` | batch size |
| `--e0s` | text | `estimated` | estimated \| average \| foundation \| a dict |
| `--cluster` | text | required | the cluster profile's name |
| `--env` | text | — | the profile's MACE environment |
| `--account` | text | required | the allocation the job is charged to (named in the job script) |
| `--partition` | text | — | the scheduler's partition (queue); empty: the cluster's default |
| `--gpus` | integer | `1` | GPUs per job |
| `--walltime` | integer | `720` | minutes per seed |

The fine-tune bundle: one GPU job per seed, with the foundation model copied in.

```
molforge finetune export myproj ft_set --foundation 3f2a9c1e --cluster mycluster --account hpc_alloc_A --env mace-gpu
```

TRAINING_SET is the folder `finetune build` wrote. `--foundation` takes the model's name in the Potential Manager or
the first characters of its sha256.

Variations: `--seeds 1,2,3,4,5`, `--epochs 400`, `--batch 16`, `--e0s average`, `--walltime 1440`.

### `molforge finetune import`

Read a finished fine-tune bundle: models into the Potential Manager, logged and recomputed test errors.

```
molforge finetune import DIRECTORY BUNDLE [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `DIRECTORY` | path | required | the project folder |
| `BUNDLE` | text | required | the bundle's id: its folder name under `bundles/` |
| `--device` | text | `cuda` | cuda \| cpu, for the recomputed errors |

Reads a finished fine-tune bundle: the models go into the Potential Manager, with the test errors MACE logged and the
same errors recomputed here.

```
molforge finetune import myproj ft-finetune-20261128-140000
molforge finetune import myproj ft-finetune-20261128-140000 --device cpu
```

## 11.11 Coarse-graining

Bead mappings, target distributions, iterative Boltzmann inversion (ADR-0054).

### `molforge cg-target`

Coarse-graining step 1 (ADR-0054): map an atomistic run onto beads and store the target distributions (bond, angle and dihedral distributions and the bead RDFs) that IBI matches. A tangled atomistic run is refused unless --exclude-tangled is given.

```
molforge cg-target JOB OUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `JOB` | path | required | an atomistic job folder with a trajectory |
| `OUT` | path | required | the CG folder to create |
| `--mapping` | text | required | a built-in mapping (polyisoprene-1, polystyrene-2, polystyrene-1, egdge-hmda) or a mapping .json file |
| `--frames` | text | `:` | frames to use, start:stop:every (e.g. 100::4) |
| `--rc` | number | `15` | the CG pair cutoff and RDF range, Å (at most half the box) |
| `--T` | number | — | the run's temperature, K (stored for cg-ibi) |
| `--data` | path | — | the data file, if the job folder isn't a MolForge job |
| `--dump` | path | — | the dump file, with --data |
| `--exclude-tangled` |  | `off` | a tangled atomistic run (a ring threaded by a bond): leave the tangled beads' pairs out of the RDFs instead of refusing |

Coarse-graining step 1 (ADR-0054): map an atomistic run onto beads and store what IBI matches. The run's frames
(`--frames start:stop:every`) are mapped with a built-in mapping or your own mapping file. The built-in mappings:
- `polyisoprene-1`: one bead per isoprene unit
- `polystyrene-2`: backbone and phenyl beads
- `polystyrene-1`: one bead per styrene unit
- `egdge-hmda`: glycidyl-ether halves and HMDA halves of the epoxy network

The folder gets:
- the bead bond, angle and dihedral distributions and the bead RDFs to `--rc` (at most half the box)
- the atomistic density, chain sizes and bead mean-square displacement, for the checks after IBI
- the last frame's beads, as the CG start

Bead centres are taken by minimum image within each bead, so a cured network whose image flags are inconsistent
still maps.

The run is checked first for tangles: a bond threaded through a ring, or a bond stretched far past its length. A
tangled pair stays locked for the whole run, and IBI would turn its false RDF peak into an attractive well. A tangled
run is refused; rebuild the system (the chain builders now embed a tangled chain again), or give `--exclude-tangled`
to leave the tangled beads' pairs out of the RDFs. The pairs left out are listed in `cg.json`.

```
# PS melt at 450 K, 2:1 mapping, from frame 100 on
molforge cg-target ps_melt/results/20261212-102913-99594b ps_cg --mapping polystyrene-2 --frames 100: --T 450
```

### `molforge cg-ibi`

Coarse-graining step 2 (ADR-0054): iterative Boltzmann inversion with LAMMPS tables, run here. Each iteration's tables, CG run and distributions are kept in &lt;folder&gt;/ibi/itNNN; the scores in ibi/ibi.json. Resumes where it stopped unless --restart or --from (also after convergence, e.g. with a tighter --tol-p). Once two iterations show how the pressure answers the ramp, each ramp is sized from that response. The model kept (ibi/final_state.json) is the measured iteration nearest the target pressure with every RDF within --tol-rdf (or 1.5x its best, for a pair too sparse to reach it). Two models per system. IBI with a pressure correction gets structure and pressure right but can leave a model several times too compressible (cg-saxs --compare shows it); matched RDFs fix the pair potential (Henderson 1974), so the long-range tail can serve the pressure or the compressibility, not both. --fixed-density uses it for the compressibility: the ramp is sized from S_NN on the box's lowest k against the bead-mapped atomistic run (Kirkwood-Buff IBI in spirit). That model is for constant-volume runs at the atomistic density (big melts, SAXS, blends); MolForge refuses an NPT run with it. Fit it in its own folder (a copy of the cg-target folder), keeping the pressure-corrected model for NPT work.

```
molforge cg-ibi FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a CG folder made by cg-target |
| `--T` | number | — | K (default: the one cg-target stored) |
| `--iterations` | integer | `40` | the most iterations to run |
| `--run-ps` | number | `150` | CG production per iteration, ps |
| `--equil-ps` | number | `10` | CG equilibration per iteration, ps |
| `--alpha` | number | `0.3` | the damping of the pair update (1 = Reith's full step) |
| `--p-target` | number | `1` | the pressure the ramp aims at, atm |
| `--no-pressure` |  | `off` | no pressure correction |
| `--no-dihedrals` |  | `off` | leave dihedrals out of the CG model |
| `--cores` | integer | `1` | OpenMP threads for LAMMPS |
| `--tol-rdf` | number | `0.02` | converged when every RDF's RMS error is below this |
| `--tol-p` | number | `100` | ... and \|P - p_target\| is below this, atm |
| `--p-scale` | number | `3000` | before the pressure's response is measured, the ramp reaches full strength (0.1 kT) at this \|P - p_target\|, atm |
| `--restart` |  | `off` | start again from iteration 0 |
| `--from` | integer | — | go back to this iteration: run its potentials again and drop the later iterations |
| `--fixed-density` |  | `off` | match the compressibility (S_NN on the lowest k) instead of the pressure: a model for runs at the atomistic density |
| `--tol-s0` | number | `0.15` | with --fixed-density: converged when S_NN is within this fraction of the target |

Coarse-graining step 2 (ADR-0054): iterative Boltzmann inversion on this computer.
- **Bonded potentials:** Boltzmann inverted from the targets.
- **Pair potentials:** start from −kT ln g(r) and are refined with a damped update (`--alpha`, at most ±1 kT per
  iteration).
- **Pressure:** a linear ramp brings it towards `--p-target`.
- **Dihedrals:** fade out as a bond angle nears 180°, where they are singular (LAMMPS's `dihedral_style table/cut`).

Each iteration's tables, LAMMPS run and distributions are kept in `ibi/itNNN`, and the scores in `ibi/ibi.json`. A
stopped run continues where it stopped; `--restart` starts again.

It stops when every RDF's RMS error is below `--tol-rdf` (0.02) and the pressure is within `--tol-p` (100 atm) of the
target.

How the pressure ramp is sized:
- **First two iterations:** Reith's rule, reaching full strength (0.1 kT) at `--p-scale` atm from the target.
- **After that:** from the pressure's measured response to the ramp (atm per kcal/mol), so each step aims at the
  target instead of overshooting. CG models are very soft: the PS 2:1 model moves about 15,500 atm per kcal/mol.

The model kept (`ibi/final_state.json`) is the measured iteration nearest the target pressure whose RDFs are all
within `--tol-rdf`, not the last update, which was never run. `--from N` goes back to iteration N and drops the later
ones. A soft model can still drift in density at 100 atm: to finish one nearer, run it again with a tighter `--tol-p`.
It carries on from the last iteration.

```
# 40 iterations of 150 ps at the temperature cg-target stored, 4 threads
molforge cg-ibi ps_cg --iterations 40 --cores 4

# no pressure correction, no dihedrals
molforge cg-ibi ps_cg --no-pressure --no-dihedrals --restart

# finish a converged model nearer 1 atm: 300 ps per iteration for a steadier pressure
molforge cg-ibi ps_cg --iterations 60 --tol-p 20 --run-ps 300 --cores 4

# go back to iteration 18 and continue from there
molforge cg-ibi ps_cg --from 18 --tol-p 20 --cores 4

# a second, fixed-density model from the converged one (iteration 19), in a copy of the folder (ps_cg_fd)
molforge cg-ibi ps_cg_fd --fixed-density --from 19 --iterations 80 --cores 4
```

**Two models per system.** IBI with a pressure correction matches structure and pressure but can leave a model
several times too compressible; `cg-saxs --compare` shows it. Matched RDFs fix the pair potential (Henderson's
theorem), so the long-range tail of the potential can serve the pressure or the compressibility, not both. Fit two
models when you need both:

| Model | Matches | Use it for |
|---|---|---|
| constant pressure (default) | structure, pressure | NPT runs, density, anything at another pressure |
| fixed density (`--fixed-density`) | structure, compressibility | NVT at the atomistic density: big melts, SAXS, blends |

With `--fixed-density` the ramp is sized from S_NN on the box's lowest k (|n| = 1 and √2) instead of the pressure,
Kirkwood–Buff IBI in spirit (Ganguly et al. 2012). S_NN tends to ρ kT κ_T as q → 0.
- **Target:** the atomistic frames mapped to beads, measured the same way in the same mean box; stored in
  `kappa_target.json` and printed with its κ_T.
- **Convergence:** every RDF within `--tol-rdf` and S_NN within `--tol-s0` (15 %) of the target. The pressure is
  reported, not matched.
- **The label:** `model.json` in the folder says which model it is. `cg-check` runs a fixed-density model at the
  atomistic volume only, and MolForge refuses an NPT run with it.

Start it from the converged constant-pressure model with `--from`, in a copy of the folder.

### `molforge cg-check`

Coarse-graining step 3 (ADR-0054): run the converged model longer and compare it with the atomistic run: the distributions (after a run far longer than an iteration's), chain sizes (Rg, end-to-end), the time-scaling factor from the bead MSD, and the density at the target pressure. Results in &lt;folder&gt;/final/checks.json. With --potentials, the model fitted in another folder (made with the same mapping) runs on this folder's system, which needs only cg-target: e.g. potentials fitted on one epoxy network checked on a second network. Results then go to &lt;folder&gt;/transfer/&lt;other folder&gt;/checks.json.

```
molforge cg-check FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a CG folder whose cg-ibi has converged |
| `--run-ps` | number | `1000` | the NVT run at the target volume, ps |
| `--npt-ps` | number | `500` | the NPT run for the density, ps |
| `--cores` | integer | `1` | OpenMP threads for LAMMPS |
| `--potentials` | path | — | run another CG folder's converged model on this folder's system (a transferability test) |

Coarse-graining step 3 (ADR-0054): the converged model against the atomistic run, in `final/checks.json`.
- **Structure:** an NVT run at the target volume, far longer than an iteration (`--run-ps`, 1 ns), scored again. A
  model that only held its structure for an iteration's 150 ps shows here.
- **Chain size:** Rg and end-to-end distance, with each chain made whole along its bonds.
- **Time scaling:** how many times faster the CG clock runs, from the times at which the bead MSD reaches 5, 10 and
  15 Å² in each run. Label every CG time with it.
- **Density:** an NPT run at the target pressure (`--npt-ps`). A fixed-density model skips it: its pressure at the
  atomistic volume is reported instead.
- **Compressibility:** S_NN on the box's lowest k and κ_T, the CG run against the bead-mapped atomistic run.

**Transferability:** `--potentials` runs the model fitted in another CG folder on this folder's system. The other
system needs only `cg-target`, with the same mapping. Use it for a second network of the same resin, or the same
melt at another temperature. Results go to `transfer/<other folder>/checks.json`. A bead pair, bond or angle the
model has no potential for is named, and nothing runs.

```
molforge cg-check ps_cg --cores 4

# the potentials fitted on epoxy network 1, run on network 2
molforge cg-target epoxy_net2_job epoxy2 --mapping egdge-hmda --rc 12 --T 450
molforge cg-check epoxy2 --potentials epoxy1 --cores 4
```

### `molforge cg-saxs`

Small-angle scattering from a CG box (ADR-0055 C5): S(q) with the bead types as scatterers, and the absolute intensity I(q) in cm⁻¹ (beads weighted by their electrons, or by their neutron scattering lengths with optional deuteration for blend contrast). q starts at 2π/L, so big CG boxes reach q of 0.01–0.05 Å⁻¹. --compare computes the same absolute intensity from the atomistic run the model was fitted to. At low q it doesn't depend on how atoms are grouped, so it checks the CG model's density fluctuations: κ_T from each is printed. It also maps the atomistic frames to beads with the same weights: the gap between that and the atomistic column is the point-bead approximation; the gap between it and the CG column is the CG model's. Results in saxs.json and saxs.csv beside the dump.

```
molforge cg-saxs FOLDER [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `FOLDER` | path | required | a CG folder (cg-target, then cg-check or a big run) |
| `--dump` | path | — | a CG dump of the same beads (default: the cg-check NVT run) |
| `--radiation` | text | `xray` | xray or neutron |
| `--deuterate` | text | — | neutrons: bead types whose H are deuterium, comma-separated |
| `--q-max` | number | `0.3` | the largest q, Å⁻¹ (beads are points up to about 0.3) |
| `--bins` | integer | `60` | q shells |
| `--every` | integer | `1` | use every n-th frame |
| `--compare` |  | `off` | also the atomistic run's I(q) (a compressibility check of the CG model) |

Small-angle scattering from a CG box (ADR-0055 C5). A CG box of tens of nanometres reaches q of 0.01–0.05 Å⁻¹, where
blend domains and network heterogeneity show; an atomistic box stops near 0.15 Å⁻¹.
- **Weights:** each bead scatters with the electrons of the atoms it stands for, or with the sum of their neutron
  scattering lengths (`--radiation neutron`). `--deuterate` takes bead types whose hydrogens count as deuterium,
  the contrast used in SANS of blends.
- **Point beads:** the bead's own size is left out, which holds up to about q = 0.3 Å⁻¹ (`--q-max`).
- **Output:** S(q) with the bead types as scatterers, and the absolute intensity I(q) in cm⁻¹, in `saxs.json` and
  `saxs.csv` beside the dump. The lowest q is 2π/L.

By default it reads the `cg-check` NVT run; give `--dump` for a bigger run of the same beads.

`--compare` checks the CG model's density fluctuations. At low q the absolute intensity doesn't depend on how atoms
are grouped, so it is computed three ways:

| Column | What it is | Its gap from the next column measures |
|---|---|---|
| CG | the CG run | the CG model's error |
| mapped to beads | the atomistic frames mapped to beads, same weights | the point-bead approximation |
| atomistic | the atomistic run, every atom weighted by Z | |

As q → 0 the intensity gives the isothermal compressibility, I(0)/V = n² kT κ_T. Both κ_T values are printed, taken
at the lowest q (a melt is already on its low-q plateau there).

IBI matches structure and pressure but not compressibility (Wang, Junghans and Kremer 2009). The PS 2:1 and
polyisoprene models fitted here are 2.5× and 4.4× too compressible:

| Model | κ_T CG (GPa⁻¹) | κ_T atomistic (GPa⁻¹) |
|---|---|---|
| PS 2:1, 450 K | 3.4 | 1.4 |
| polyisoprene 1:1, 298 K | 3.3 | 0.74 |

Read their low-q intensities with that in mind, or fit a fixed-density model (`cg-ibi --fixed-density`), which
matches the compressibility at the atomistic density. The PS fixed-density model gives 0.066 cm⁻¹ at q = 0.167 Å⁻¹
(atomistic 0.052; the constant-pressure model 0.162), and κ_T 1.39 GPa⁻¹ from its intensity (atomistic 1.40).

S(q) here is the Faber–Ziman total with the bead types as scatterers. It can go below zero when the beads differ
strongly in weight: in PS 2:1 each phenyl bead (41 electrons) is bonded to a backbone bead (15), which keeps the
composition more even than random mixing would. I(q) is the quantity to compare with a measurement.

```
# X-ray S(q) and I(q) of the cg-check run, with the atomistic comparison
molforge cg-saxs ps_cg --compare

# neutrons, a big blend run, the PS beads deuterated
molforge cg-saxs blend_cg --dump big/cg.dump --radiation neutron --deuterate A,B
```

### `molforge cg-melt`

A big melt from a fitted CG model (ADR-0054 §4): long chains grown bead by bead from the model's bond, angle and dihedral distributions, placed at random, pushed apart with a soft potential, then run with the model. Reports chain sizes and the internal distances &lt;R²(n)&gt;/n at the start, after the push-off and in the run (if they drift, the melt isn't settled yet). Results in &lt;out&gt;/analysis.json; cg-ppa then gives the entanglement spacing, and cg-saxs (with --dump) the scattering.

```
molforge cg-melt MODEL OUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `MODEL` | path | required | a CG folder whose cg-ibi has converged (linear chains) |
| `OUT` | path | required | the new melt folder |
| `--chains` | integer | `100` | number of chains |
| `--units` | integer | `200` | repeat units per chain |
| `--seed` | integer | `1` | random seed of the walk |
| `--density` | number | — | g/cm³ (default: the model's own bead density) |
| `--push-ps` | number | `50` | the soft push-off, ps |
| `--run-ps` | number | `1000` | the run with the model, ps |
| `--dump-ps` | number | `10` | frames every, ps |
| `--npt-atm` | number | — | run at constant pressure (constant-pressure models only) |
| `--cores` | integer | `1` | OpenMP threads for LAMMPS |
| `--ref-r2m` | number | — | a measured &lt;R²&gt;0/M, Å² mol/g, to compare with |
| `--no-run` |  | `off` | only build and write the inputs |

Coarse-graining step 4 (ADR-0054 §4): a melt of many long chains from a fitted model. Use it for the scales a
small atomistic box can't reach: chain size of long chains, entanglement (`cg-ppa`), and low-q scattering
(`cg-saxs --dump`).
- **Chains:** each chain is grown bead by bead, every bond length, bond angle and dihedral drawn from the model's
  target distributions (the atomistic melt's). A bead isn't placed nearer the chain's own earlier beads than the
  distance where the like-pair g(r) reaches 0.05. In a melt, chains are ideal beyond a few units, so they start
  near their equilibrium size (Auhl et al. 2003); nothing has to relax over the whole chain.
- **Push-off:** the chains are placed at random and overlap. A soft cosine repulsion is ramped up over
  `--push-ps` with the bonded tables on, then the model's pair tables take over.
- **Run:** NVT with a Langevin thermostat; `--npt-atm` for a constant-pressure model. MolForge refuses NPT with a
  fixed-density model.
- **Checks:** Rg, ⟨R²⟩/M and the internal distances ⟨R²(n)⟩/n at the start, after the push-off and in the run. If
  ⟨R²(n)⟩/n still changes through the run, run longer. `--ref-r2m` prints a measured ⟨R²⟩₀/M beside it (Fetters
  et al. 1994 list them for many polymers).

Linear homopolymers only: the model's mapping must have one rule per repeat unit. A network keeps the mapped-network
route (`cg-target` on the cured atomistic network).

Size the box so that the chains' end-to-end distance, √(⟨R²⟩₀/M × M), stays below the box edge, and the chains are
several entanglement lengths long if `cg-ppa` follows.

```
# natural rubber, 100 chains of 200 units, at the fixed-density model's density, 2 ns on 3 threads
molforge cg-melt nr_cg_fd nr_melt --chains 100 --units 200 --run-ps 2000 --dump-ps 20 --cores 3 --ref-r2m 0.679

# only build and write the inputs (to run elsewhere)
molforge cg-melt nr_cg_fd nr_melt --chains 100 --units 200 --no-run
```

### `molforge cg-ppa`

Entanglement spacing by primitive path analysis (Everaers et al. 2004): chain ends fixed, bonds made zero-length springs, pairs within a chain off, pairs between chains a WCA repulsion. N_e by the classical and the modified-coil estimators (Hoy et al. 2009; the second is less biased for short chains), M_e = N_e × the repeat-unit mass. Results in &lt;out&gt;/ppa/ppa_result.json.

```
molforge cg-ppa OUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `OUT` | path | required | a melt folder (cg-melt) |
| `--sigma` | number | `3` | WCA diameter between chains, Å |
| `--anneal-ps` | number | `50` | the cold Langevin run between the minimisations, ps |
| `--frame` | integer | `-1` | which frame of the run (default the last) |
| `--cores` | integer | `1` | OpenMP threads for LAMMPS |
| `--ref-me` | number | — | a measured entanglement molecular weight, g/mol |

The entanglement spacing of a `cg-melt` run by primitive path analysis (Everaers et al. 2004). Chain ends are held
fixed, every bond becomes a spring of zero rest length, pairs within a chain are switched off, and pairs between
chains are a WCA repulsion. The chains shrink to their primitive paths, which can't cross.
- **Backbone only:** side beads are left out, and each backbone bond is split by two extra beads so that no gap
  along a chain is wider than the WCA diameter.
- **Estimators:** N_e by the classical estimator (N − 1)⟨R²⟩/⟨L_pp⟩², and by the modified-coil one
  (N − 1)/(⟨L_pp²⟩/⟨R²⟩ − 1) (Hoy, Foteinopoulou and Kröger 2009). The second is less biased for chains only a few
  N_e long. M_e = N_e × the repeat-unit mass.
- **Thickness:** `--sigma` (3 Å) is the WCA diameter between chains. A thicker chain makes the primitive path
  longer and M_e smaller, so give M_e with the diameter, or run two or three.

To compare with rheology: Fetters et al. 1994 define M_e = 4ρRT/(5G_N⁰). Without the 4/5, measured values are 25 %
higher.

```
molforge cg-ppa nr_melt --ref-me 2347
molforge cg-ppa nr_melt --sigma 2 --ref-me 2347
```

### `molforge cg-backmap`

A CG melt rebuilt as atoms (ADR-0054 §4, backmapping), so a big equilibrated CG melt becomes an atomistic start. The atomistic chain the model was fitted on is extended to the CG length by repeating an interior unit (same types, charges and terms); each unit gets an atomistic fragment from that run, chosen by its beads' geometry (backbone neighbours, and side beads such as PS's phenyl); then, held by springs, bonded-only minimisation, soft-core switch-on and a production-force-field minimisation; the springs released in steps during NVT; then NVT and NPT. The check compares chain size with the CG melt, bonded-term distributions and density with the atomistic run.

```
molforge cg-backmap MELT_DIR OUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `MELT_DIR` | path | required | a melt folder (cg-melt) of linear chains |
| `OUT` | path | required | the new atomistic folder |
| `--frame` | integer | `-1` | which CG frame (default the last) |
| `--lib-frames` | integer | `50` | atomistic frames the fragments come from |
| `--seed` | integer | `1` | random seed for the fragment choice |
| `--T` | number | — | temperature, K (default the CG melt's) |
| `--soft-ps` | number | `10` | soft-core switch-on under springs, ps |
| `--hold-ps` | number | `5` | full interactions still under springs, ps |
| `--nvt-ps` | number | `10` | NVT after release, ps |
| `--npt-ps` | number | `100` | NPT at 1 atm, ps |
| `--cores` | integer | `1` | OpenMP threads for LAMMPS |
| `--no-run` |  | `off` | only build and write the inputs |
| `--check` |  | `off` | only check a relaxed folder |

Coarse-graining step 5 (ADR-0054 §4): a `cg-melt` frame rebuilt as atoms. A big CG melt equilibrates long chains in
hours, which an atomistic box never could; backmapping turns it into an atomistic starting structure with those
chain sizes. For linear chains of one or more beads per repeat unit (e.g. `polyisoprene-1`, `polystyrene-1`,
`polystyrene-2`).
- **Topology:** the atomistic chain the model was fitted on is extended to the CG chain length by repeating one of
  its interior units between its own end units. Types, charges and bonded terms are the atomistic run's, so no new
  parameters are made. MolForge refuses a source chain whose interior units differ in atom types or charges. If the
  interior unit isn't neutral, the difference is spread over the interior atoms and reported. When a bonded term
  reaches two units ahead (PS's backbone dihedrals: two backbone carbons per unit), the source's last three units
  are copied at the tail instead of two.
- **Placement:** fragments come from the atomistic run's frames (`--lib-frames`, from its second half): each unit's
  atoms in a frame set by its backbone bead and the two neighbouring units' backbone beads. Each CG unit gets the
  fragment whose two bond lengths and bond angle are nearest, and for units of several beads also the side beads'
  positions in that frame (so a PS fragment's ring sits on its phenyl bead, which also sets each unit's
  tacticity), at random among the nearest eight.
- **Relaxation (`in.backmap`):**
  1. heavy atoms held at their placed positions by springs (10 kcal/mol/Å²), and the bonded terms alone
     minimised: the bonds between placed units are mended;
  2. the nonbonded terms switched on with soft-core potentials (λ 0 → 1 over `--soft-ps`, then `--hold-ps` at
     λ = 1), still held;
  3. the production force field (with its k-space) minimised, still held;
  4. the springs released in three 2 ps steps of NVT (full, 1/10, 1/100 strength), then free NVT (`--nvt-ps`) and
     NPT at 1 atm (`--npt-ps`), at the CG melt's temperature unless `--T` is given.

  The springs stay on through every minimisation: a free minimiser mends a junction's torsion by swinging the rest
  of the chain about it.
- **Check (`check.json`, or `--check` on a relaxed folder):** chain size (⟨R²⟩/M, Rg) from the beads mapped back
  from the atoms, against the CG frame; how far the beads drifted from their CG positions (each chain's own
  centre-of-mass motion removed); every bond, angle and dihedral type's distribution against the atomistic run
  (overlap, 1 = identical); the density against the atomistic run's.

The relaxation is local: it changes bonds, angles and the packing, not the chain's large-scale shape, which is what
the CG melt is for. Run the production protocol on `relaxed.data` from there.

```
# the natural-rubber melt as atoms, on 6 threads
molforge cg-backmap nr_melt nr_melt_aa --cores 6

# only build and write the inputs (to run elsewhere), then check after the run
molforge cg-backmap nr_melt nr_melt_aa --no-run
molforge cg-backmap nr_melt nr_melt_aa --check
```

### `molforge cg-dpd`

A polymer blend by dissipative particle dynamics (Groot and Warren 1997; ADR-0054 §4): two kinds of bead-spring chains at ρ = 3, a_ii = 25, a_ij = 25 + χ_bead/slope. χ is rescaled from --v-ref to one bead's volume. After the run, the composition structure factor S(q) is compared with ideal mixing and with the RPA at the set χ, using the chains' Rg from the run, and refused if the run's temperature is off. Results in &lt;out&gt;/result.json.

```
molforge cg-dpd OUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `OUT` | path | required | the new DPD folder |
| `--chi` | number | required | the blend's Flory–Huggins χ at --v-ref (e.g. from molforge chi) |
| `--v-ref` | number | required | the reference volume χ is quoted at, cm³/mol |
| `--v-bead` | number | — | the volume one bead stands for, cm³/mol (default: --v-ref) |
| `--names` | text | `A,B` | the two components' names |
| `--beads` | text | `100` | beads per chain: one number, or two (A,B) |
| `--phi` | number | `0.5` | volume fraction of the first component |
| `--box` | number | `20` | box edge, r_c |
| `--steps` | integer | `200000` | production steps (dt 0.04 τ) |
| `--dump-every` | integer | `5000` | frames every, steps |
| `--equil` | integer | `5000` | steps before the production run |
| `--slope` | number | — | χ per unit Δa (default: Groot and Warren's 0.286 at ρ = 3) |
| `--seed` | integer | `1` | random seed |
| `--cores` | integer | `1` | OpenMP threads for LAMMPS |
| `--no-run` |  | `off` | only build and write the inputs |

A blend of two polymers at the mesoscale by dissipative particle dynamics (Groot and Warren 1997). Use it for blend
structure on scales beyond the CG melts: tens of chain sizes, and de-mixing.
- **Beads:** every bead stands for the same volume (`--v-bead`, default `--v-ref`). The bead size follows from
  it, r_c = (3 v_b)^⅓, printed in Å. A chain of molar mass M at density ρ is M/(ρ v_b) beads (`--beads`).
- **Forces:** soft repulsions at ρ = 3 beads per r_c³, a_ii = 25 k_BT, chains joined by springs (C = 4, Groot and
  Madden 1998), dt 0.04 τ.
- **χ:** the blend's χ at `--v-ref` (for example `molforge chi`, which quotes it at the mean repeat-unit volume) is
  rescaled to one bead, χ_bead = χ v_b/V_ref, and set as a_ij = 25 + χ_bead/slope. The slope is χ per unit Δa:
  `--slope`, default 0.286 (Groot and Warren's Eq. 24 for monomers at ρ = 3; their Eq. 27 gives 0.306 for chains of 2–10
  beads). MolForge's own coexistence runs give 0.282 at
  Δa = 15.
- **Before the run:** the bead count, r_c, χN and the spinodal χN for these chain lengths and `--phi`
  (1/(2φN_A) + 1/(2(1 − φ)N_B), times √(N_A N_B)).
- **After the run:** the temperature is checked (a run more than 5 % off is refused). The composition structure
  factor S(q) on the box's lowest wave vectors is set beside ideal mixing (χ = 0) and the RPA at the set χ, both
  with the chains' Rg measured in the run. χ_fit is the χ that the RPA would need for each measured S. Below the
  spinodal the RPA column reads "unstable": there S grows with time instead of settling.

Size the box for the question. The lowest q is 2π/L: to see de-mixing, it must reach q Rg ≲ 1.5, where the RPA
first goes unstable, so L ≳ 4 Rg. Long runs of big boxes take hours to days on a PC; give `--no-run` to write the
inputs for a cluster.

```
# NR/PS at 450 K, χ 0.010 at 96.7 cm³/mol, one bead per reference volume, chains of 400 beads (χN 4)
molforge cg-dpd nrps --chi 0.010 --v-ref 96.7 --names NR,PS --beads 400 --cores 6
# chains of different length, a 30/70 blend, a bigger box, inputs only
molforge cg-dpd nrps_big --chi 0.010 --v-ref 96.7 --beads 200,400 --phi 0.3 --box 40 --no-run
```

### `molforge cg-dpd-report`

S(q) of a finished DPD blend against ideal mixing and the RPA, as cg-dpd reports it, plus the chains' diffusion (D and the chain diffusion time Rg²/D) and S on the lowest wave vectors and the composition spread against time, which tell an equilibrated blend from one still de-mixing. Results in &lt;out&gt;/result.json.

```
molforge cg-dpd-report OUT [OPTIONS]
```

| Argument or option | Type | Default | Meaning |
|---|---|---|---|
| `OUT` | path | required | a DPD folder (cg-dpd) whose run has finished, here or on a cluster (the job's dump copied in as dpd.dump) |
| `--start` | number | `0.5` | S(q) and Rg from frames after this fraction of the run |

The report of a finished DPD blend, for a run that `cg-dpd` did not run itself: one from `--no-run` that ran on a
cluster (copy the job's dump into the folder as `dpd.dump` and its log as `log.lammps`), or one stopped and resumed.
- **S(q)** against ideal mixing and the RPA, as `cg-dpd` reports it, from frames after `--start` × the run.
- **Chain diffusion:** D of the chains' centres of mass, from the MSD over lags of a tenth to half the run, and the
  chain diffusion time Rg²/D. A blend de-mixes on that time; the report says how many of them the run spans.
- **Against time:** S on the two lowest shells of wave vectors and the spread of the first component's fraction
  over 8³ blocks, one row per frame (every tenth printed). Both flat: the blend has settled, and S can be read
  against the RPA. Both growing: it is still de-mixing.

Frames must be evenly spaced; a restart frame written twice is refused.

```
molforge cg-dpd-report nrps40
molforge cg-dpd-report nrps40 --start 0.25
```
