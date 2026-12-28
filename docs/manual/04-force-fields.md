# 4. Force fields and charges

The **Force Field** page turns a built molecule into something LAMMPS can run: an atom type for every atom, every
bonded and non-bonded parameter those types need, and a partial charge for every atom. Sections 4.1–4.10 describe
GAFF2, the default; 4.11–4.13 the other force fields, INTERFACE FF minerals and interfaces, and ML potentials; 4.15 periodic DFT on the cluster, to check a force field against first principles. This chapter explains what
MolForge does at each step, what it refuses to do without asking, and where QM calculations run.

- [4.1 What happens when you press Assign Force Field](#41-what-happens-when-you-press-assign-force-field)
- [4.2 Atom types and parameters](#42-atom-types-and-parameters)
- [4.3 When GAFF2 has no parameter: the policy](#43-when-gaff2-has-no-parameter-the-policy)
- [4.4 Charge methods](#44-charge-methods)
- [4.5 How RESP is computed](#45-how-resp-is-computed)
- [4.6 What it costs and where it runs](#46-what-it-costs-and-where-it-runs)
- [4.7 QM on a cluster](#47-qm-on-a-cluster)
- [4.8 Polymer chains and cured networks](#48-polymer-chains-and-cured-networks)
- [4.9 Fitting a term to a QM scan](#49-fitting-a-term-to-a-qm-scan)
- [4.10 The parameter file](#410-the-parameter-file)
- [4.11 Other force fields](#411-other-force-fields)
- [4.12 Minerals and interfaces (INTERFACE FF)](#412-minerals-and-interfaces-interface-ff)
- [4.13 ML and many-body potentials](#413-ml-and-many-body-potentials)
- [4.14 In the window and on the command line](#414-in-the-window-and-on-the-command-line)
- [4.15 Periodic DFT with CP2K](#415-periodic-dft-with-cp2k)

## 4.1 What happens when you press Assign Force Field

1. **Typing.** antechamber assigns GAFF2 atom types; parmchk2 looks for every bond, angle, dihedral and improper the
   types need. Both come from AmberTools 26, built on this PC. Typing takes about a second.
2. **The policy check.** Any parameter that is not in gaff2.dat itself is sorted by parmchk2's penalty (§4.3). If one
   needs your permission, MolForge **stops here**, before any charge is computed, and says what it needs.
3. **Charges.** The method chosen under **Charges** (§4.4). RESP is the default and runs quantum chemistry, so it can
   take from a minute to hours (§4.6).

The result appears in the page: the summary line (what was done, with program versions), the **Atoms** table (type
and charge per atom), one tab per parameter kind (**Atom types**, **Bonds**, **Angles**, **Dihedrals**,
**Impropers**) with each parameter's source, and the **Validation** card, which says whether the molecule is ready.

The molecule is saved with its types and charges in the project (`structures/<name>.cjson`). The LAMMPS parameter
file (§4.10) is written when you make a box from it.

## 4.2 Atom types and parameters

**Force field** offers GAFF2 (gaff2.dat v2.2.30, the default) and GAFF (gaff.dat v1.81), among others (§4.11).
Use GAFF2 unless you need to match older GAFF work.

Every parameter in the type tabs has a **Source**: the file and line it was read from, for example
`gaff2.dat v2.2.30 (AmberTools 26):11877`. Nothing is typed in by hand, and MolForge never makes up a parameter; a
number either comes from a file you can open at that line, from parmchk2's estimate (labelled, §4.3), or from a fit to
your own QM scan (labelled, §4.9).

Non-bonded terms follow AMBER: Lennard-Jones with Lorentz–Berthelot mixing, 1–4 interactions scaled by 1/2 (LJ) and
1/1.2 (Coulomb). How the box treats dispersion beyond the cut-off (the tail correction in bulk, none for slabs and
vacuum) is a protocol setting, described in Chapter 7.

## 4.3 When GAFF2 has no parameter: the policy

GAFF2 does not cover every combination of atom types. parmchk2 then fills the gap and gives each filled term a
**penalty**: 0 when it used an equivalent atom type that gaff2.dat defines as such, higher the further its guess is
from a real GAFF2 parameter. MolForge sorts every filled term into one of three tiers:

| Tier | parmchk2 penalty | By default | Labelled as | Example |
|---|---|---|---|---|
| Equivalent type | 0 | accepted (shown as Info) | EQUIVALENT | cyclohexanol: ring carbons `c6` take `c3` torsions |
| Analog | 1–50 | **refused** until you opt in; then a Warning | ANALOG (penalty p) | methyl acetate: the ester improper `c3-o-c-os`, penalty 24.5 |
| Analog, refit recommended | above 50 | **refused** until you opt in; then a Warning that recommends a QM fit | ANALOG (penalty p), refit recommended | propylene oxide: five epoxide-ring torsions, penalty 92–179 |

Two check boxes control this:

- **Accept equivalent-type substitutions (penalty 0)**: on by default. Turn it off for a strict run that uses only
  parameters written in gaff2.dat for exactly these types.
- **Allow analog parameters (penalty > 0, labelled)**: off by default. Turn it on to accept parmchk2's estimates.

**Alkene carbons (`c2`) are the exception.** GAFF2 lists almost no improper for a C=C carbon; its only one,
`c2-c3-c2-hc`, doesn't match a vinyl hydrogen, which GAFF2 types `ha`. Where GAFF2 has none, MolForge leaves the
improper out rather than use parmchk2's estimate. That is what tleap does with plain GAFF2, and the double bond
stays planar through GAFF2's `X-c2-c2-X` torsion (26.6 kcal/mol). Each term left out appears as Info ("left out")
and in the force-field record. For example, the isoprene unit of natural rubber loses `c2-c3-c2-c3` (parmchk2 would
use `X-X-cc-X`, 10.5 kcal/mol, an aromatic ring carbon's term) and `c2-c3-c2-ha`.

When typing needs a term you have not allowed, the Validation card lists each one with its penalty and parmchk2's own
comment, and **no charges are computed**: there is no point spending an hour on RESP for a molecule that cannot run.
**Apply Suggested Opt-in and Reassign** turns on what is needed and assigns again.

![Methyl acetate typed strictly: one analog improper refused, no charges computed](img/ff-01-refused.png)

| | Control | What it does |
|---|---|---|
| 1 | **The summary** | Atoms, bonds, angles, dihedrals and impropers, the number of types of each, the net charge, and how the charges were made (here: not computed, because of the error). |
| 2 | **The tabs** | Atoms, Atom types, Bonds, Angles, Dihedrals, Impropers: each type with its parameters and source. |
| 3 | **The table** | Here, each atom's type and charge. A labelled term's row is coloured, and its tooltip gives the tier and penalty. |
| 4 | **Force field** | GAFF2, GAFF, OPLS-AA, PCFF, PCFF-IFF, COMPASS or an ML / many-body potential (§4.11). |
| 5 | **Charges** | The charge methods of that force field (§4.4). |
| 6 | **Accept equivalent-type substitutions** | Penalty-0 terms, on by default. |
| 7 | **Allow analog parameters** | parmchk2's estimates, off by default. |
| 8 | **Submit QM to Cluster…** | The QM steps of RESP as a cluster job MolForge submits and follows (§4.7). |
| 9 | **Export QM Job Bundle…** | The same as a folder you upload yourself (§4.7). |
| 10 | **Finish from QM Results…** | Finishes the charges from a QM job's results (§4.7). |
| 11 | **The Validation status** | Errors and warnings, and whether the molecule is ready to simulate. |
| 12 | **The messages** | One per refused or labelled term, with its penalty and parmchk2's comment. |
| 13 | **Apply Suggested Opt-in and Reassign** | Ticks the box the refused terms need and assigns again. |
| 14 | **Assign Force Field** | Types the molecule and computes its charges. |

After the opt-in the molecule is ready, and the analog term stays visible: its row is coloured in the type table, its
tooltip gives the tier and penalty, the Validation card keeps a Warning for it, and the parameter file labels it on its
own line (§4.10).

![The same molecule after the opt-in: the analog improper, labelled with its penalty](img/ff-02-analog.png)

| | |
|---|---|
| 1 | **Impropers**, the tab with the analog term. |
| 2 | Its source: ANALOG, the penalty, the general term it came from, and the line of parmchk2's output. |
| 3 | **Allow analog parameters**, now ticked. |
| 4 | Ready, with one analog term labelled in the files. |
| 5 | The term's warning stays in the list. |

**What to do with analog terms.** A penalty below about 10 is usually a close analogy. For the terms that matter to
your property (a torsion along a chain you are studying, a group that sets a conformational equilibrium), and for
anything above 50, fit the term to a QM scan (§4.9). An analog term that only acts on atoms your simulation barely
contains (an epoxide ring that is gone after curing, for example) may not be worth a fit; that is your judgment, and
the labels make sure it stays a visible one.

**Terms MolForge has already fitted.** Some analog terms have been fitted to QM and accepted, and these fits ship
with MolForge (`core/ff/fits/gaff2/`). They cover:

- a glycidyl ether's epoxide: six torsions on the ring–CH2 bond, and two ring torsions checked against the QM Hessian;
- the aromatic impropers of an aryl ether (`ca-ca-ca-os`) and of an aryl amine (`ca-ca-ca-nv`, `-nu`, `-nh`);
- an aryl thioether's improper (`ca-ca-ca-ss`) and the aryl disulfide torsion `ca-ss-ss-ca`.

**How the fits are applied.** They are put in place automatically for any molecule you type with GAFF2, so DGEBA,
DGEBF, BDGE, DDM and aniline are ready with no opt-in. The page lists each fitted term as a note, and the parameter
file labels each one FITTED, GENERIC or CHECKED with its file.

**Charges.** The fits were made with RESP charges. With another charge method you get one warning, which names the
terms and recommends a refit.

**What the fits don't cover.** An analog term without a fit keeps the policy above. Examples are phenol's improper
`ca-ca-ca-oh` and propylene oxide's methyl-side torsions. A fit of your own (§4.9) takes the place of a built-in fit
of the same term. GAFF (1) uses none of these fits.

## 4.4 Charge methods

| Method (**Charges**) | What it is | Use it for |
|---|---|---|
| **RESP HF/6-31G\* (default)** | two-stage RESP fit to the HF/6-31G\* electrostatic potential of the lowest-energy conformer | everything you report: the charges GAFF and GAFF2 were built around |
| **RESP, multi-conformation** | one RESP fit to the 3 lowest HF minima plus their mirror images, Boltzmann-weighted | comparison, when you suspect the single conformer is not representative |
| **CHELPG HF/6-31G\*** | ESP charges from ORCA's CHELPG grid, no restraints | a faster ESP charge set; not what GAFF2 was parametrised with |
| **Gasteiger (preview only)** | empirical, instant | checking that a box packs and runs; never results |

**Gasteiger charges are refused for property protocols** (a protocol that runs replicas and reports mean ± SE, such as
density or Tg), on this PC, on a cluster and in job bundles, with a hard warning. A single run on Gasteiger charges
still runs, and its log and job record call it a preview.

**Why the lowest-energy conformer, and why ranked at HF.** The conformer search (xtb) can misorder conformers that are
close in energy. For ethanol GFN2-xTB puts gauche about 1.5 kcal/mol below anti, while HF/6-31G\* and microwave
spectroscopy put anti lowest. Charges from the wrong conformer moved ethanol's density by about 1.5 %. MolForge
therefore ranks the near-degenerate xtb conformers by HF/6-31G\* energy, the level of the charges, before choosing.
Multi-conformation RESP was tested for ethanol and gave a lower density than either single conformer (one charge set
cannot fit two different potentials well), so it is an option, not the default.

**How good is GAFF2 with RESP?** MolForge's benchmark (seven liquids, 3 replicas each, against measured densities
and heats of vaporisation; `docs/benchmark.md`) gives densities within 2.7 % for six of them (methanol 4.4 % low).
The heats of vaporisation are within about 4 % for the two alcohols, diethylamine and the imine after the
polarisation correction. **Esters and ketones are over-bound:** ethyl acetate's heat of vaporisation is 17.5 % too
high raw and still 15.4 % too high after the polarisation correction, and acetone's is 8 % too high. If your system
is rich in esters, for example a transesterification vitrimer cured from epoxy and acid, expect its cohesive energy
to be overestimated. Check the property you care about against a measured value before trusting trends that depend
on ester–ester interactions.

## 4.5 How RESP is computed

All steps run on this PC unless you send the QM to a cluster (§4.7).

1. **Conformer search:** RDKit ETKDG embeddings, MMFF94 pre-optimisation, GFN2-xTB optimisation (xtb 6.7.1);
   duplicates and mirror pairs merged.
2. **Candidates:** every xtb conformer within 3 kcal/mol of the xtb minimum (at most 20).
3. **HF/6-31G\* single points** (ORCA) on all candidates at their xtb geometries, to rank them at the level of the
   charges. Skipped when there are only two candidates.
4. **HF/6-31G\* optimisation** of the best two by single-point energy, and a third and fourth if they lie within 1
   kcal/mol of the best.
5. **ESP and fit:** the lowest optimised minimum; its electrostatic potential on Merz–Kollman points (4 shells at 1.4,
   1.6, 1.8 and 2.0 × the MK radii, 6 points/Å²), fitted in two stages with AmberTools `respgen` and `resp`.

The summary line records all of it: program versions, the random seed and number of embeddings, how many minima were
found, which one was fitted, the number of ESP points, the RRMS of both fit stages, and the dipole of the RESP charges
next to the HF dipole of the same geometry. The QM input and output files stay in the project
(`.molforge/cache/ff/`).

## 4.6 What it costs and where it runs

After the conformer search, before any HF calculation, MolForge estimates the QM time from the number of basis
functions, the number of single points and optimisations, and timings measured on this kind of hardware (it learns
from your own runs as you do them). Then:

- **under 5 minutes, and at most 40 atoms:** it runs without asking;
- **over 5 minutes, or more than 40 atoms:** it asks first;
- **over 30 minutes, or more than 40 atoms:** the question also offers to run the QM on a cluster instead.

![The cost question for DGEBA (49 atoms): about 37 minutes on 8 cores, with the cluster option](img/ff-03-cost.png)

**Run Here** starts the calculation (you can keep working; the task shows in the toolbar's task count). **Run on a
Cluster (Export QM Job Bundle)…** writes a QM job bundle instead (§4.7). **Cancel** stops before any QM is run, and the molecule is
not assigned.

**Cores for QM on this computer** sets the most cores ORCA and xtb use (default: the number of physical cores). ORCA
takes fewer for a small molecule, which is faster: 1 core up to about ethanol's size, at most 4 up to ethyl acetate's.
While a calculation runs, MolForge asks Windows not to sleep, because a sleeping PC would stop the calculation. The
screen may still turn off. Closing the lid or choosing Sleep still sleeps, and the calculation pauses. A step's time
limit (6 h for an ORCA run) counts only the time the PC is awake, so a night with the lid closed does not stop it.
If an ORCA run reaches its limit anyway, run the charges again: finished ORCA runs are reused, and a stopped
HF/6-31G* optimisation continues from its last geometry. For molecules over about 100 atoms, **Run on a Cluster** is
usually faster.

## 4.7 QM on a cluster

For large molecules, run the expensive QM steps on a cluster and the rest here. There are two ways, both in the
Assignment card and in the **Force Field** menu:

- **Submit QM to Cluster…**: MolForge uploads the job and submits it with your own sign-in, follows it on the Jobs
  page, and finishes the charges when it comes back.
- **Export QM Job Bundle…**: MolForge writes a folder and makes no connection; you copy the files yourself, as with
  a job bundle in Chapter 1.

### Submitting from MolForge

1. Build or open the molecule, choose **GAFF2** or **GAFF**, then **Submit QM to Cluster…**. Choose the cluster, the
   **ORCA set-up line** (the shell lines that put ORCA and its MPI on `PATH` in a job, such as `module load
   orca/6.0.1`; MolForge remembers it for that cluster), partition, cores, wall time and the **Account**. The account
   is required here: every job MolForge submits names the allocation it charges. The list offers the allocations
   already in MolForge's ledger (§8.9); you can type another.

   ![Submit QM to Cluster](img/ff-05-qm-submit.png)

   | | Field | What it does |
   |---|---|---|
   | 1 | **Cluster** | One of your clusters (Chapter 1, §1.9). |
   | 2 | **ORCA set-up line** | Shell lines that put ORCA and its MPI on `PATH` in the job. |
   | 3 | **Partition** | The cluster's partition, or its default. |
   | 4 | **Cores** | Cores for ORCA. |
   | 5 | **Wall time** | The job's wall time. |
   | 6 | **Account** | The allocation charged; required. |
   | 7 | **Submit** | Runs the conformer search here, then uploads and submits the QM job. |

2. The conformer search runs here first (as for a bundle, below). MolForge then stages the QM steps as a job of the
   project (its inputs committed, like any job), uploads it to `<remote work folder>/<project>/<job id>` and submits
   it. The projected SUs go into the ledger. The job appears on the Jobs page as `qm_<molecule>-<time>`.
3. The Jobs page asks the scheduler about it every 30 seconds while MolForge is open, and when you reopen the project
   (Chapter 8, §8.6). When the job has ended, MolForge fetches what the charges need (the energies, the optimised
   geometries, ORCA's outputs and the scheduler's output) into `results/<job id>/`.
4. If the molecule open on the Force Field page is the one the job was run on, MolForge switches the charges to RESP
   and finishes them, as **Finish from QM Results…** does (step 3 below). Otherwise the page tells you where the
   results are: open that molecule, press **Finish from QM Results…** and choose `results/<job id>`. A job that
   failed changes no charges; the page names `qm_error.txt` and the scheduler's output in its results folder.

The first time MolForge connects to a cluster it asks you to sign in (Chapter 8, §8.5); later jobs reuse the
connection while MolForge is open.

### Exporting a bundle

1. **Export QM Job Bundle…** (in the Assignment card, the Force Field menu, or from the cost question). The form is
   the same as above, and here too the account is required: every job script MolForge writes names the allocation
   it charges.

   ![Export QM Job Bundle](img/ff-04-qm-bundle.png)

   | | Field | What it does |
   |---|---|---|
   | 1–5 | **Cluster** to **Wall time** | As in Submit QM to Cluster, above. |
   | 6 | **Account** | The allocation charged; required. |
   | 7 | **Export** | Runs the conformer search here, then writes `bundles/<id>/`. |

2. The conformer search and the choice of candidates run here first. MolForge then writes `bundles/<id>/` with the
   candidate geometries, the job script (HF single points on every candidate, then optimisation of the best 2–4 by
   the rule of §4.5) and a `README.txt` with the exact upload, submit and copy-back commands for your cluster. The
   README names the allocation charged and the projected SUs (cores × the estimated hours), and warns when the wall
   time asked for is below the estimate's upper end. Run the commands in the **This PC** terminal (Chapter 1).
3. When the job has finished and you have copied its folder back, press **Finish from QM Results…** and choose that
   folder. Here MolForge checks the minima (stereochemistry, duplicates), runs one HF single point on the lowest
   (so the wavefunction comes from your local ORCA, whatever the cluster's ORCA version), computes the ESP and fits
   RESP. For a 49-atom molecule that takes about a minute and a half; the cluster's optimisations are not repeated.

If you then change the typing (for example, you opt in to an analog term), the reassignment of the same molecule
uses the same imported QM results, so the cluster's work is not repeated here. A single point is reused only when its
method and geometry match exactly.

## 4.8 Polymer chains and cured networks

**Chains** (built from a repeat unit, Chapter 3) are not typed atom by atom. MolForge types and charges a three-unit
oligomer, checks that a longer oligomer gets the same types, and copies the first, middle and last unit onto the chain.
With RESP, the fit constrains the middle unit's charges to sum to zero, and the first unit with its cap likewise, so
an interior unit carries exactly the middle unit's charges and a chain of any length is neutral without a correction.
The QM is that of the oligomer, so a long chain costs no more than a short one; **Submit QM to Cluster…** and
**Export QM Job Bundle…** send the oligomer, never the chain.

**Cured networks** (Chapter 6) get their types and charges from the reaction templates: each reacted site takes the
charges of a small adduct model, with one uniform offset so the network stays neutral. The Force Field page says so
and does not reassign a network.

## 4.9 Fitting a term to a QM scan

**In this version, fitting runs from Python, not from the window.** The method is in `molforge.core.ff.torsion_fit`,
and `scripts/fit_disulfide_terms.py` is a worked example (a dihedral and five impropers of an aryl disulfide).

- **Level:** ORCA B3LYP-D3(BJ)/def2-TZVP (def2/J, RIJCOSX, TightSCF), a relaxed scan: one dihedral (or the improper's
  four atoms) is constrained at each angle and everything else is optimised, each point starting from the previous
  geometry. HF/6-31G\* is used only for charges, never for barriers.
- **MM reference:** the same geometries with GAFF2 and the molecule's RESP charges, with every term of the type being
  fitted set to zero.
- **Fit:** dihedrals as Fourier terms K_n [1 + cos(nφ − δ)] with δ = 0 or 180° (the multiplicities you choose);
  impropers as the cvff term K [1 + d cos(2φ)], scanned about planarity. Linear least squares; the result gives the
  RMSE, the largest error and the barriers of the QM, fitted and unfitted curves.
- **Terms GAFF2 leaves out:** a type whose only GAFF2 match is a generic term with a zero barrier has no dihedral in
  the topology at all; the fit adds those dihedrals before scanning.

A fit is saved as `structures/fits/<label>.json` (with both curves). It replaces the analog estimate wherever the type
occurs in that project: in the Force Field view, in `molforge build` and in new networks. Its line in the parameter file says `FITTED to an ORCA ... relaxed scan (n points), RMSE ..., max error ...`.

### Boron in GAFF2: fitting the b3 terms

GAFF2 has no boron type. For a neutral trigonal boron (boronic acids and esters, dioxaborolanes) MolForge adds one,
`b3`, and keeps antechamber's GAFF2 types on every other atom. The boron's terms come from a boron parameter set:

- **LJ:** UFF's boron (Rappé et al. 1992), labelled *borrowed* in the parameter file.
- **Torsions where b3 is at an end:** GAFF2's own wildcard terms (for example X-ca-ca-X).
- **Bonds, angles, the b3 improper and the torsions through boron:** fitted to QM. MolForge ships one accepted set
  (below); a project's own fitted set takes its place term by term.

**The shipped set (accepted 2026-12-24).** Fitted to the two models below at B3LYP-D3(BJ)/def2-TZVP. It reproduces
the dioxaborolane's QM ring geometry (bonds within 0.03 Å, angles within 3°), the Ph–B scan (RMSE 0.06 kcal/mol) and
the B–O scan (RMSE 1.0 kcal/mol on a 5.5 kcal/mol barrier). Its ring check failed on the ring's vibrations (the
puckering mode at 74 cm⁻¹ against 60 in QM; four ring modes 15–17 % low). Those come from GAFF2's own ring C–O and
C–C terms, not the boron terms. Three angles at the boron sit at the 5° limit described below. Every typing with the
set says so in its issues, and the system records it (`forcefield.boron.validation`). The set is fitted on
dioxaborolanes: for open boronic esters, fit your own (the steps below).

To fit the set, run two QM bundles on the cluster (about 16 SU each), then import and accept:

1. `molforge boron-fit-export <project> --cluster <alias> --account <allocation> --partition single` writes two
   bundles: the ring model 2-phenyl-4-methyl-1,3,2-dioxaborolane (optimisation, Hessian and a 24-point Ph–B scan)
   and the open model dimethyl phenylboronate (a B–O scan). Their charges are RESP. Submit both as in §4.7 and
   copy them back.
2. `molforge boron-fit-import <project> <ring bundle> <open bundle>` fits the set and checks it:
   - bonds and angles by the Modified Seminario method (Allen et al., *J. Chem. Theory Comput.* 14, 5487 (2018)),
     with the same analysis run on the MM Hessian and each constant scaled until the two agree. On its own the method
     overestimates angles at two-connected atoms (up to 2.7× here); comparing like with like removes that bias;
   - each r0 and θ0 shifted until the MM minimum has the QM geometry, but no further than 0.03 Å or 5° from the QM
     value (in a ring, closure sets the angles, and an unlimited shift runs away); a term at that limit is reported;
   - the b3 improper scaled until the boron's out-of-plane curvature matches QM;
   - the Ph–B torsion from the ring scan, then the B–O torsions from the open scan with Ph–B held;
   - a ring check of the dioxaborolane (ring geometry and ring modes against the QM Hessian, as Fit Term does).
   It prints every term and PASSED or FAILED, and writes `results/<ring bundle>/boron_report.json`.
3. `molforge boron-fit-accept <project> <ring bundle>` puts the set into `structures/fits/boron/b3.json`. From then
   on GAFF2 types boron molecules in that project with it. A set whose checks failed can still be accepted; what
   failed goes into the set (`validation`) and into every typing that uses it.

**What to watch.** The one B–O scan fixes only the sum of the c3-os-b3-ca and c3-os-b3-os torsions, so the fit
shares it between them (the minimum-norm split); the set's notes say so. The level is B3LYP-D3(BJ)/def2-TZVP, as for every Fit Term
bundle; `--level` changes it. Tetrahedral (charged) boron is not covered: it is refused with a message.

**Alternatives.** UFF or DREIDING for the whole molecule (below) need no fit, but describe the organic part less
well. LigParGen (§4.11) types boronic esters with OPLS-AA, but its boron terms are BOSS estimates with no source.

## 4.10 The parameter file

Every box writes one LAMMPS parameter file (`ff.params`, included by the input script). It starts with what it is
and where its numbers come from, says how many terms are estimates, records the charge method, and gives each line its
source. This is methyl acetate after the opt-in of §4.3 (the header, and one line of each kind):

```text
# LAMMPS force-field parameters for 'methyl_acetate', written by MolForge
# Force field: GAFF2 from gaff2.dat v2.2.30 (sha256 2244b58627a85693...)
# Citation: Wang, Wolf, Caldwell, Kollman, Case, J. Comput. Chem. 2004, 25, 1157 (GAFF; as requested by the antechamber README)
# Every line ends with its provenance: <source>:<line>. EQUIVALENT (penalty 0; accepted by default) and
# ANALOG (penalty > 0; opt-in only) lines were filled by parmchk2 and name the source atom types and penalty.
# WARNING: 1 ANALOG parameter type(s) below (penalty > 0; user opted in).
# Charges: RESP HF/6-31G* (ORCA + AmberTools resp)

bond_coeff 2 351.31 1.3621                                 # c-os | gaff2.dat v2.2.30 (AmberTools 26):727
dihedral_coeff 2 3 1.89 1 180.0 3.29 2 180.0 0.75 3 0.0    # c3-c-os-c3 | gaff2.dat v2.2.30 (AmberTools 26):11877
improper_coeff 1 10.5 -1 2                                 # c3-o-c-os | ANALOG (penalty 24.5) from X -X -c -o via parmchk2, ...
```

You can edit this file ([§10.4](10-projects-and-files.md#104-editing-files-outside-molforge) explains how MolForge treats files changed outside it), but the provenance
comment then no longer describes the number; change the comment too, so the file stays honest.

## 4.11 Other force fields

The **Force field** list also offers OPLS-AA, PCFF, PCFF-IFF (INTERFACE FF), COMPASS (published subset), UFF,
DREIDING and ML or many-body potentials (§4.13). Each brings its own conventions, and MolForge sets them for you. You do not choose
mixing rules or 1–4 scaling; they come from the force field.

| Force field | Typing | Charges | Opt-in for missing terms |
|---|---|---|---|
| GAFF2, GAFF | antechamber (AmberTools) | RESP (default), CHELPG, Gasteiger preview | equivalent and analog terms (§4.3) |
| OPLS-AA | foyer's SMARTS rules | the OPLS-AA atom-type charges; RESP or CHELPG only as an option labelled "not native" | none |
| OPLS-AA (LigParGen, local) | BOSS, inside your own LigParGen install | 1.14\*CM1A-LBCC (neutral molecules) or CM1A (ions) | **Allow terms BOSS estimated (labelled)** |
| PCFF | PCFF's own templates (`pcff_templates.dat`) | bond increments from `pcff.frc` | **Set missing cross terms to zero (labelled)** |
| PCFF-IFF | as PCFF, with INTERFACE FF's parameters | bond increments; a mineral model keeps its authors' charges | as PCFF |
| COMPASS (published) | none: open a COMPASS-typed `.car`/`.mdf` | the file's charges | none |
| UFF | RDKit's UFF typing, for any element RDKit has a UFF type for | RESP (default), CHELPG, QEq, Gasteiger preview | none |
| DREIDING | MolForge's rules from the paper's labels; H, B, C, N, O, F, Al, Si, P, S, Cl, Ga, Ge, As, Se, Br, In, Sn, Sb, Te, I, Na, Ca, Fe, Zn | RESP (default), CHELPG, QEq, Gasteiger preview | none |

The page changes with the choice: the **Charges** list offers only that force field's methods, the opt-in box says
what it does for that force field, and the QM controls appear only where QM charges apply.

![The Force Field page with PCFF: ethanol typed from PCFF's templates, bond-increment charges, every parameter from pcff.frc](img/ff-05-pcff.png)

| | |
|---|---|
| 1 | The summary: the charges are PCFF's bond increments. |
| 2, 3 | The tabs and the table, as for GAFF2; every parameter's source is a line of `pcff.frc`. |
| 4 | **Force field**: PCFF. |
| 5 | **Charges**: only PCFF's own method. |
| 6 | PCFF's opt-in: **Set missing cross terms to zero (labelled)**. |
| 7, 8 | The Validation status and its messages: here, the PCFF types found. |
| 9 | **Assign Force Field**. |

**Installing.** PCFF, COMPASS and INTERFACE FF are not bundled with MolForge. When one is not installed, the page says
so and shows **Install…** (also **Force Field › Install Force Field Data…**). MolForge then shows the terms the source
states and downloads the files only after you accept them. Each download is checked against a pinned checksum, and
the terms are saved beside the files.

- **PCFF and COMPASS** come from LAMMPS's `tools/msi2lmp/frc_files`. Their README calls them "openly available files
  that are in the public domain".
- **INTERFACE FF** comes from its authors' site, which states no licence. Cite Heinz et al., *Langmuir* 2013, 29,
  1754.
- **OPLS-AA** needs foyer's own environment: `bootstrap_tools.py foyer`.
- **OPLS-AA (LigParGen, local)** needs LigParGen 3 on this computer. MolForge cannot ship it: it carries BOSS, whose
  licence does not allow anyone else to pass it on. **Install…** opens the download page. Install it, accept the BOSS
  licence that applies to you (non-profit for university use, for-profit in a company), then press **Install…** again
  and MolForge finds it.

**Class II force fields (PCFF, PCFF-IFF, COMPASS).** These use the 9-6 Lennard-Jones form with sixth-power mixing and
keep 1–4 interactions whole. They also add cross terms (bond–bond, bond–angle and the torsion couplings). PCFF's
tables lack some cross terms for common groups, such as a ketone's `c_0-c3-hc` bond–angle term. A molecule that needs
one is refused unless you tick **Set missing cross terms to zero (labelled)**. Each such zero is then labelled on its
line in the parameter file. A missing bond, angle, torsion or non-bonded term is always an error.
**Apply Suggested Opt-in and Reassign** ticks that box for you.

**Three-membered rings in PCFF.** PCFF types an epoxide's atoms as ring atoms (`o3e`, `c3h`), but `pcff.frc` has no
direct terms for them. Its equivalence table sends them to `o` and `c`, so the 60° ring angles get open-chain
equilibrium values (θ0 = 104.5° and 111.3°). MolForge uses the file as written and warns: *three-membered ring with
open-chain angle terms*. The ring is strained in a minimisation; check its geometry before you rely on it. GAFF2 has
epoxide ring angles (`cx-cx-op` 59.10°, `cx-op-cx` 61.76°). For a glycidyl ether its analog ring and exocyclic
dihedrals are covered by MolForge's built-in fits (§4.3). Other epoxides still need the opt-in and, for production
work, a fit (§4.9 and "Replacing estimated terms" in §4.12).

**When OPLS-AA cannot type an atom.** foyer's `oplsaa.xml` has no SMARTS rule for some groups; DGEBA's epoxide CH
carbon is one. The error names the atom as the Atoms table numbers it (foyer counts from 0), with its neighbours and
ring. MolForge adds no rules of its own. A failed assignment also removes the molecule's previous force field, so the
types and charges on the page are never left from another force field.

**When OPLS-AA's charges do not add up.** OPLS-AA's charges belong to its atom types. Some molecules get a type outside
the group it was fitted in, and their charges then do not sum to a whole number. Examples:

| Molecule | What goes wrong |
|---|---|
| DDM, aniline | the aromatic NH2 is typed as an aliphatic amine |
| bisphenol A | the C(CH3)2 bridge is a plain alkane carbon |
| styrene | an ipso carbon at −0.115 e is not balanced |
| chloroform | foyer's own types for it sum to +0.54 e |

MolForge refuses these molecules. **Apply Suggested Opt-in and Reassign** keeps the OPLS-AA types and offers RESP
charges in their place, labelled *not native* everywhere the charges are recorded; the cost of the QM is asked first.
GAFF2 is the other route.

**OPLS-AA from LigParGen.** Use it when foyer cannot type a molecule, or when you want OPLS-AA with charges fitted to
the molecule rather than per atom type. LigParGen runs on your computer; nothing is sent to Yale's server.

- **How it types.** BOSS assigns each atom an OPLS-AA class, takes bonds and angles from its `oplsaa.sb` and torsions
  from its `oplsaa.par`, and computes CM1A charges from AM1 calculations. MolForge reads LigParGen's LAMMPS files and
  looks every term up in the same BOSS files, so each line of the parameter file names the BOSS line it came from.
- **Estimated terms.** When BOSS has no entry for a term, it estimates one. MolForge refuses those unless you tick
  **Allow terms BOSS estimated (labelled)**, the same rule as GAFF2's analog terms (§4.3); the label then says
  *estimated by BOSS*. Carbonates are a common case: EMC and DMC each have one, the O–C–O angle of the carbonate
  group (`OS-C-OS`).
- **Charges.** **1.14\*CM1A-LBCC** is its authors' recommendation for neutral molecules. Ions need **CM1A**, which
  LigParGen leaves unscaled for them. RESP and CHELPG are offered only as an option labelled *not native*.
- **What it covers.** Organic molecules up to about 200 atoms, with net charge from −4 to +4. Its tables also cover
  silanes and siloxanes, which GAFF2 refuses. LigParGen's own check refuses radicals, two-atom molecules and lone ions
  it has no parameters for (Zn²⁺, for example), and the page shows its reason.
- **With foyer's OPLS-AA in one box.** Both are OPLS-AA, with geometric mixing and 1–4 terms scaled by 0.5, so a box can
  hold molecules typed by either. BOSS's tables are newer than foyer's file, so the same molecule can differ in a few
  torsions: ethanol's HC–CT–CT–OH is 0.300 kcal/mol in BOSS and 0.468 in foyer.
- **Files made elsewhere.** **Build › Import LigParGen Output…** reads a folder of LigParGen output, for example from
  its web server or a colleague's install. It needs the LAMMPS files; with BOSS's z-matrix (`.z`) and the GROMACS
  topology (`.gmx.itp`) beside them, and LigParGen installed here, every term is checked as above. Without them,
  nothing can be checked, so every term is labelled *unchecked* and MolForge asks before importing them. Keep the
  molecule's geometry: the import takes the structure from LigParGen's files.
- **When you publish.** Cite LigParGen (Dodda et al., *Nucleic Acids Res.* 2017, 45, W331), the charge model (Dodda
  et al., *J. Phys. Chem. B* 2017, 121, 3864) and BOSS (Jorgensen & Tirado-Rives, *J. Comput. Chem.* 2005, 26, 1689).
  The parameter file lists them. BOSS's licence asks you to agree with its authors before you publish BOSS parameters
  that are not already published; the terms labelled *estimated by BOSS* are the ones to check.

**Typed structures.** **Build › Import Typed Structure (.car/.mdf)…** opens a Materials Studio pair whose atoms already
have class II types and charges. MolForge asks which force field the types belong to, then reads every parameter for
those types and keeps the file's charges. This is the only way into COMPASS, which has no typing rules.

**UFF, for elements GAFF2 lacks.** GAFF2 has no types for silicon, among others, so a siloxane or a silane
coupling agent is refused there (trigonal boron has its own route in GAFF2, §4.9). UFF (Rappé et al., *J. Am. Chem. Soc.* 1992, 114, 10024) covers
the whole periodic table. MolForge takes UFF's atom types and every parameter from RDKit, which is already part of
MolForge, and writes them in LAMMPS's forms:

| UFF term | LAMMPS style |
|---|---|
| bonds | `harmonic` |
| angles about sp3 and most other centres | `fourier` |
| angles about sp, sp2 and octahedral centres | `cosine/periodic` (with `fourier`: `angle_style hybrid`) |
| torsions | `harmonic`, the barrier shared by the torsions about each bond |
| inversions (sp2 C, N, O; three-coordinate P) | improper `fourier`, all three axes |
| van der Waals | 12-6 LJ, geometric mixing; 1-4 pairs counted in full |

- **Checked against RDKit.** For every molecule in the tests, MolForge's LAMMPS energy equals RDKit's UFF energy to
  within 0.001 kcal/mol, at the built geometry and distorted.
- **Refused, not guessed:** an atom RDKit has no UFF type for; an sp2 atom in a 3- or 4-membered ring, where RDKit
  sets the angles by hand; a five-coordinate centre.
- **Charges** are not part of UFF. MolForge fits RESP charges as for GAFF2, which covers Si, B, P and S. QEq is the
  option without quantum chemistry (below).
- **Accuracy: UFF gets the structure, not the cohesion.** UFF is a general force field, not one fitted to liquids.
  The validation (ADR-0043) shows it overbinds nonpolar and Si/B liquids badly and underbinds ethanol. It's fit to
  put a Si or B molecule into a box (its shape, its bonding, a rough packing). Don't use it for densities, cohesive
  energies or anything that follows from them (Tg, solubility parameters, χ). Use GAFF2 wherever GAFF2 covers the
  molecule.

  The validation: 298 K, RESP charges, UFF as published, three replicas each (± is the standard error between
  replicas):

  | Liquid | Density, g/cm³ (measured) | Error | ΔHvap, kJ/mol (measured) | Error |
  |---|---|---|---|---|
  | tetramethylsilane | 0.817 ± 0.003 (0.641) | +28 % | 57.7 ± 0.5 (26.0) | +122 % |
  | trimethyl borate | 0.953 ± 0.000 (0.915) | +4 % | 60.1 ± 0.1 (34.2, at 319 K) | +76 % |
  | hexamethyldisiloxane | 0.997 ± 0.001 (0.760) | +31 % | 97.1 ± 0.3 (36.9, at 315 K) | +163 % |
  | D4 (cyclic siloxane) | 1.202 ± 0.003 (0.956) | +26 % | 148.6 ± 1.6 (57.0) | +161 % |
  | benzene | 0.964 ± 0.001 (0.874) | +10 % | 55.1 ± 0.1 (33.8) | +63 % |
  | ethanol | 0.742 ± 0.000 (0.785) | −5 % | 34.6 ± 0.0 (42.5) | −18 % |
  | benzene, GAFF2 (control) | 0.888 ± 0.002 (0.874) | +2 % | 34.7 ± 0.1 (33.8) | +2.5 % |

  The polymer, PDMS (a trimethylsilyl-ended 20-mer, about 1,570 g/mol, 298 K, three separately packed boxes),
  is too dense in both generic force fields, by about the same amount: UFF 1.093 ± 0.013 g/cm³ (+16 %), DREIDING
  1.077 ± 0.004 g/cm³ (+14 %), against 0.943 ± 0.008 measured (Gelest's silicone fluids of 1,250 and 2,000 g/mol,
  interpolated). Neither is fit for PDMS's density or anything that follows from it.
- **Command line:** `molforge slice DIR --smiles "C[Si](C)(C)O[Si](C)(C)C" --forcefield uff` for a liquid, and
  `molforge polymer DIR --forcefield uff --repeat "[*:1][Si](C)(C)O[*:2]"` for PDMS and other Si or B backbones.

**DREIDING, a second generic force field.** DREIDING (Mayo, Olafson, Goddard, *J. Phys. Chem.* 1990, 94, 8897)
builds every parameter from a few rules: bond lengths from atomic radii, one force constant each for bonds, angles
and inversions, six torsion barriers chosen by hybridisation. Its atom labels say the element and the geometry
(`C_3` tetrahedral, `C_2` trigonal, `C_R` resonant, `C_1` linear). MolForge types them by these rules, written from
the paper's description:

- aromatic atoms are `_R`, and so are the N and C of an amide, and an N or O bonded to an aromatic ring (phenol,
  aniline);
- otherwise a triple bond (or two double bonds) gives `_1`, a double bond `_2`, single bonds `_3`; boron with three
  neighbours is `B_2`;
- a hydrogen on N, O or F is `H___HB`, as in the paper; its hydrogen-bond term is off.

| DREIDING term | LAMMPS style |
|---|---|
| bonds (700 kcal/mol/Å² per unit bond order) | `harmonic` |
| angles (100 kcal/mol/rad², θ0 from the centre's label) | `harmonic`, the form the paper's results use |
| torsions (by hybridisation, eq 14-23) | `harmonic`, the barrier shared by the torsions about each bond |
| inversions (three-coordinate sp2 and resonant centres) | `umbrella`, all three axes |
| van der Waals | 12-6 LJ, D0 geometric and R0 arithmetic (Lorentz–Berthelot); 1-4 pairs in full |

- **Checked twice.** MolForge's LAMMPS energy equals the paper's formulas, written out separately, to 0.001
  kcal/mol for distorted molecules. MolForge also recomputes the paper's own table of rotational barriers (Table XI,
  35 molecules): 32 agree with the paper's DREIDING values to within 0.07 kcal/mol. The other three are CH3–PH2
  (2.60 against 1.96), dimethylformamide (19.99 against 21.04) and CH3–SeCH3 (2.75 against 2.60).
- **Refused, not guessed:** an element the paper does not parametrise; a charged resonance group such as a
  carboxylate or a nitro group, where the labels do not say which oxygen is which; an atom missing a neighbour.
- **Charges** as for UFF: RESP by default, QEq as the option.
- **Command line:** `--forcefield dreiding` wherever `--forcefield uff` is accepted.

**QEq charges (UFF and DREIDING).** Charge equilibration (Rappé & Goddard, *J. Phys. Chem.* 1991, 95, 3358) gives
charges from each element's electronegativity and hardness, with no quantum chemistry. MolForge solves the published
method once, on the molecule's build geometry, and keeps the charges fixed during the run, as with RESP:

- atoms interact through the Coulomb integral of Slater orbitals, so bonded atoms are shielded as the paper describes;
- a hydrogen's hardness and orbital size depend on its own charge, solved to self-consistency;
- an atom pushed past emptying or filling its valence shell is held at that limit and the rest re-solved.

It covers the 16 elements in the paper's Table I: H, C, N, O, F, Si, P, S, Cl, Br, I, Li, Na, K, Rb, Cs. A molecule
with any other element, boron for example, is refused; use RESP, which covers H to Kr. Choose it with
`--charges qeq`, or QEq in the charge menu.

- **Checked against the paper.** All 20 alkali halides in Table II agree to 0.001 e. The hydrogens of HF, H2O, NH3
  and CH4 in Table III agree to 0.002 e. In Table IV, 14 molecules agree to 0.015 e (MolForge uses MMFF geometries,
  the paper used experimental ones).
- **Two values the paper's parameters do not give.** For SiH4 the paper reports +0.13 e on each H, but its own Si
  parameters give −0.05; QEq charges on silicon compounds carry a warning that they are not validated. For LiH the
  paper reports −0.77 e on H; MolForge holds H at −1, where the paper says its hydrogen equations stop being
  physical.
- The paper derived the orbital sizes with λ = 0.4913 and then rounded λ to ½. Its molecular charges are reproduced
  only with ½, so MolForge uses ½.

**Mixing force fields in one box** is refused, unless the two have a documented combination. Four are documented:

- GAFF or GAFF2 with TIP3P water.
- PCFF with PCFF-IFF. A PCFF molecule may join an IFF box only where IFF's file gives it the same parameters. IFF
  re-fits water, chloride and the metals, so a PCFF-typed water beside a mineral is refused. Type the water with
  PCFF-IFF instead.
- GAFF2 with UFF, for a silicon or boron molecule in an organic matrix (a silane coupling agent in an epoxy, a
  boronic ester crosslinker). Each molecule is wholly in one force field: a molecule with one Si atom is typed in
  UFF throughout. No published work defines this pairing, so the box is labelled "mixed force fields" in its
  parameter file and its record:
  - **Cross pairs** (a UFF atom with a GAFF2 atom) use the box's Lorentz–Berthelot rule, GAFF2's. Pairs of two UFF
    atom types keep UFF's geometric rule, written as explicit `pair_coeff i j` lines.
  - **1-4 pairs.** LAMMPS has one `special_bonds` setting per box, so the UFF molecules run with GAFF2's 1-4 scaling
    (LJ × 0.5, Coulomb × 5/6) rather than UFF's full 1-4 pairs. `molforge uff-scaling-check` measures what that
    does to a molecule: its conformer energies under both scalings, side by side. For trimethyl borate the higher
    of its two minima moves by 0.6 kcal/mol, about RT at room temperature; tetramethylsilane does not move.
  - **Charges** must be fitted the same way on both sides. Gasteiger preview charges on one side only are refused.
- GAFF2 with DREIDING, under the same rules as GAFF2 with UFF. DREIDING's own mixing rule is already
  Lorentz–Berthelot, so every pair, DREIDING with DREIDING included, mixes the same way.

**Pack Box** checks the same rules before packing.

## 4.12 Minerals and interfaces (INTERFACE FF)

**Build › INTERFACE FF Model…** lists INTERFACE FF 1.5's model database: silica surfaces at different pH and
ionisation, clays, cement minerals, hydroxyapatite, calcium sulfates, fcc metals and PEO. The models are typed and
charged by IFF's authors. Type in the filter to narrow the list, and set **Repeat** to build a supercell.

![The INTERFACE FF model list, filtered to the Q3 silica surfaces](img/ff-06-iff-models.png)

| | |
|---|---|
| 1 | The filter: part of a model's name. |
| 2 | The models, by IFF's own folders. |
| 3 | **Repeat**: a supercell of a × b × c cells. |
| 4 | **Open Model**: opens the model typed with PCFF-IFF. |

A model opens typed: the Force Field page shows PCFF-IFF with every parameter's source. IFF gives its own types no
cross terms and, in the clays, no out-of-plane terms. Its authors' own data files write these as zero, and MolForge
does the same. They are counted on the page and labelled in the parameter file. A few models are refused: the metal
cells in symmetry Fm-3m (use their P1 versions), and four whose `.mdf` lists more atoms than their `.car`.

**Build › Build Interface…** packs molecules against the open slab. The slab keeps its crystal's in-plane cell. The
molecules fill the layer between its top face and the bottom face of its periodic image (a *periodic sandwich*), so
both faces are wetted and no vacuum is needed. You give the molecule (a SMILES, typed with the slab's force field),
the count, and either the layer's density or its thickness, plus the gap to each face (2.5 Å by default).

![The Build Interface form](img/ff-07-interface-form.png)

| | Field | What it does |
|---|---|---|
| 1 | **Surface** | The open slab, or cellulose Iβ from a prepared file (below). |
| 2 | **Molecule (SMILES)** | The molecule to pack, typed with the slab's force field. |
| 3 | **Name** | Its name in the project. |
| 4 | **Count** | How many. |
| 5 | **Layer by** | The layer's **Density** or its **Thickness**; the other follows from the count. |
| 6 | **Density** | The layer's density. |
| 7 | **Thickness** | The layer's thickness. |
| 8 | **Gap to each face** | Empty space left at each face (2.5 Å). |
| 9 | **Cut a bulk cell** | Accepts a bulk unit cell as the slab (below). |
| 10 | **Build Interface** | Packs the layer, in the background. |

**Surface** chooses what the molecules are packed against: the open slab, or **cellulose Iβ** cut from a prepared
file (ADR-0032; §7, *Interfaces*). For cellulose you give:
- **Prepared file:** the files in the project's `system/surfaces` folder are listed, or use **Browse…**. Make one with
  `scripts/cellulose_lattice_check.py prepare`, then `check`. A file without a passing lattice check is refused.
- **Face:** (1 1 0) by default, or (1 −1 0) or (1 0 0).
- **The size:** chain periods along x (10.38 Å each), lateral periods along y, and layers of whole chains along z.
- **Charges:** the prepared file's own (GAFF2's RESP on the cellotetraose) by default, or a labelled set added to the
  file, such as the crystal's periodic PBE charges (below). The slab's charge label names the set.

New molecules are then typed with GAFF2, the cellulose's own force field. Its types keep a `_cel` suffix, so the
surface never reacts in a cure.

![Build Interface with cellulose Iβ as the surface](img/ff-07b-interface-cellulose.png)

| | |
|---|---|
| 1 | **Surface**: cellulose Iβ. |
| 2 | **Prepared file**, from `system/surfaces`, or **Browse…**. |
| 3 | **Face**. |
| 4–6 | **Chain periods**, **Lateral periods** and **Layers**: the slab's size. |
| 7 | **Charges**: the file's own, or a labelled set. |
| 8–16 | As in the form above. |

**Graphite (001), from a carbon check** packs the molecules against pristine graphite (ADR-0037). You give:
- **Carbon check:** the `carbon_check.json` that `molforge carbon-check` writes. Files named `carbon_check*.json` in
  the project's `system/surfaces` folder are listed, or use **Browse…**. A check that did not pass is refused.
- **The size:** rectangular cells along x (4.26 Å each) and y (2.46 Å each), and the number of sheets (3.36 Å apart).
  The default, 6 × 10 cells of 4 sheets, is 25.6 × 24.6 Å and about 1 nm thick.

The graphite is GAFF2's aromatic carbon `ca` at charge 0, with no π polarisation, so its surface is untreated. Its
Lennard-Jones is GAFF1's `ca` (σ 3.400 Å, ε 0.086 kcal/mol, from AmberTools' `gaff.dat`): GAFF2's smaller `ca`
(σ 3.315 Å) packs graphite's sheets 2 % too close and makes it 4 % too dense. New molecules are typed with GAFF2. The graphite's types keep a `_gr` suffix, so an aromatic resin's own `ca` stays the
resin's and the surface never reacts in a cure.

**Oxidised graphite.** A carbon fibre's surface treatment leaves oxygen groups on it. Tick **Oxidise both outer
sheets** to put hydroxyl (OH), carboxyl (COOH) and epoxide groups on both outer sheets:
- **Groups per nm² of each face:** one density per group. A group is available once its charges are fitted (below);
  until then its box is greyed.
- **Seed:** the groups go on random carbons; the same seed puts them on the same carbons.

Two groups never sit on neighbouring carbons or on carbons that share a neighbour, and each is turned until it is
clear of the groups already placed. If the densities don't fit, the build is refused with the number that did; lower
them or use a larger slab. On the default slab, about 3 groups per nm² of each face of any one kind fit.

The carbon under a hydroxyl or carboxyl is GAFF2's `c3`; an epoxide bridges two `cx` carbons. Five of the epoxide's
terms are parmchk2 analogs, accepted for this surface and named in the label. The groups' charges come from RESP
(HF/6-31G*) on a coronene carrying the group; every other carbon stays at 0. Fit them once per project:

1. `molforge carbon-qm-bundle` writes the three QM jobs as cluster bundles, with their projected SUs.
2. When they're back, `molforge carbon-charges` fits each group and records it in `system/surfaces`.

The groups keep the `_gr` suffix, so they don't react in a cure, even though a real hydroxyl or carboxyl could react
with an epoxide. The label says so.

![Build Interface with oxidised graphite (001) as the surface](img/ff-07c-interface-graphite.png)

| | |
|---|---|
| 1 | **Surface**: graphite (001). |
| 2 | **Carbon check**, from `system/surfaces`, or **Browse…**. |
| 3–5 | **Cells along x**, **Cells along y** and **Sheets**: the slab's size. |
| 6 | **Oxidise both outer sheets**, with the groups per nm² of each face on the row below it: here 1 OH, 0.5 COOH and 0.5 epoxide. The note under the row says which groups have fitted charges. |
| 7 | **Seed**: where the groups go. |
| 8–16 | As in the form above: here 104 EGDGE molecules. |

Two kinds of slab are refused:

- **A slab bonded through its cell along c**, because a bulk crystal has no surface.
- **A slab with less than 5 Å of empty space along c**, such as a bulk unit cell of an ionic mineral. Cutting it gives
  a termination and ion distribution that are not the model's. Tick **Cut a bulk cell** to cut it anyway; the box
  records that you did.

![A silica surface with 800 PCFF-IFF waters](img/ff-08-interface.png)

| | |
|---|---|
| 1 | The 3D view shows the box. |
| 2 | The slab with water on both faces, seen through the periodic cell. |
| 3 | The Molecule card: the open slab. |
| 4 | The interface: the molecules, the slab, the layer's thickness and density, and the closest contact. |

**Equilibrate an interface with care.** The layer is packed at the density you give, but the two gaps start empty. A
protocol made for an interface box therefore runs its NPT stages with the barostat on z only: the crystal keeps its
in-plane cell, and the height relaxes. In a 20 ps check, the silica–water box above went from 51.5 to 45.2 Å within
the first 2 ps. An isotropic barostat would strain the crystal. **Build › Use Structure as Box** makes a periodic
structure (a crystal, a surface, an IFF model) its own box, without packing anything.

### Replacing estimated terms: Penalty Audit and Fit Term

**Force Field › Penalty Audit…** lists every term of the molecule or box that parmchk2 estimated by analogy. For
each it shows the penalty and how many places the term acts on; for a dihedral, also the bond it turns about and
whether that bond is in a ring. Run on a cured network box, this is the audit of the cured atom types.

Below the list, MolForge proposes a plan for each group:

- **A bond that can rotate:** one relaxed QM scan. The fit goes on the dihedral types with heavy atoms at both ends.
  Those with a hydrogen end get GAFF2's generic term for that bond.
- **A bond in a ring:** it cannot be scanned. Its dihedrals keep their estimated values, and the ring's geometry and
  vibrations are checked against a QM frequency calculation.

To run a plan:

1. **Export QM Bundle…** finds the smallest molecule that GAFF2 types the same way (from DGEBA: glycidyl methyl
   ether), charges it with RESP here, and writes a job bundle. You submit the bundle yourself; its README gives the
   account and the projected SUs.
2. **Import Results…** fits the scan and runs the ring check, then shows the fitted terms, their error against QM,
   and the check against its tolerances.
3. **Accept Fit** writes the terms to the project's `structures/fits/`. Recipes use them from there, and the
   parameter file labels each one `fitted` or `generic`. Tick **Keep ring terms as checked** to also record the
   ring check: the ring dihedrals keep their estimated values, labelled `CHECKED` with what the check found, and the
   audit no longer lists them as open.

The same steps from a terminal: `molforge audit`, `molforge fit-export`, `molforge fit-import` and
`molforge fit-accept` (add `--ring keep` for the ring terms).

**A fit belongs to its charges.** A torsion fit makes up the part of the barrier the charges leave out, so each fit
records the charge set it was made with: the model (`resp`, `resp_multi`, `chelpg`) and its version. MolForge raises
a charge model's version whenever what it computes changes. If a fitted term ends up in a system charged with another
model, or with another version of the same one, the parameter file's header and the protocol preflight say so:
`WARNING (fitted terms): 6 term(s) (...) fitted with resp v1, but this system's charges are chelpg v1; refit
recommended`. A system charged by an older MolForge, which did not record charge sets, gets a note instead, because its
version is unknown. Type and charge it again to check it.

**Known limitation: the epoxide ring.** GAFF2's epoxide C–C bond is 0.040 Å too long against
B3LYP-D3(BJ)/def2-TZVP (1.504 against 1.464 Å in glycidyl methyl ether; tolerance 0.03 Å), and the ring mode at
786 cm⁻¹ is 11.7 % too high (tolerance 10 %). The cause is GAFF2's `cx-cx` bond (r0 1.5082 Å), shared by every
three-membered ring, and its ring angle terms, not the ring dihedrals (setting them to zero moves the mode by 0.2 %).
MolForge uses GAFF2's own ring bond.

What it means for you:
- **Cured networks are not affected:** the ring is open after the reaction.
- **Unreacted epoxide rings carry the error:** uncured resin, monomer liquids, and the unreacted part of a partial
  cure. A ring geometry or a vibrational spectrum from such a box shows it most directly.
- **If your result depends on the ring,** state the limitation with it, or compare against a measured value for the
  uncured resin before relying on it.

## 4.13 ML and many-body potentials

Choose **ML / many-body potential** under **Force field**, then pick a potential from your library. A potential types
a structure by its elements (one LAMMPS type per element). It has no bonded terms, no 1–4 scaling and no charges;
ReaxFF is the exception and equilibrates its charges every step. A potential cannot share a box with force-field
molecules, nor with a second potential.

**The Potential Manager** (**Force Field › Potential Manager…**) keeps your library in `~/.molforge/potentials`. Each
file is copied once, named by its sha256.

- **Import Files…** adds your own potential and reads the elements, cutoff, units and citation from the file:
  - EAM (`.eam`, `.eam.alloy`, `.eam.fs`);
  - SNAP (`.snapcoeff` and `.snapparam`, with the `.snap` definition when it adds a ZBL core repulsion);
  - ACE (`.yace`, `.ace`);
  - Tersoff;
  - MEAM: a library file and a parameter file. MolForge asks which library entries the parameter file was written
    for, because neither file records it;
  - ReaxFF (`ffield`, with an optional control file);
  - MACE (`.model`);
  - fairchem checkpoints (`.pt`): UMA, and fairchem's eSEN and AllScAIP models. MolForge asks for the licence, which
    the file does not state (UMA's weights: the FAIR Chemistry License v1, accepted on Hugging Face before you can
    download them). Reading a checkpoint runs code stored in it, as it does in fairchem, so import only files from
    a source you trust. MolForge lists the checkpoint's tasks (`omol` molecules, `omat` materials, and so on), and for
    each task the properties it was trained on and those fairchem adds without training. In fairchem-core 2.27.0
    that is a stress for every task that lacks a trained one;
  - POD: the parameter file (named `*param*.pod`) and the coefficient file;
  - UF3 (`.uf3`, LAMMPS's combined format);
  - RANN (`.rann`). The RANN code bundled with LAMMPS up to the 22 Jul 2025 release, including the 29 Aug 2024
    builds here and on the cluster, drops neighbours at a crystal's exact right angles depending on rounding. As a
    result, the energy changes with the cell size, the neighbour skin and even a rigid translation. MolForge warns on
    every use. For RANN results, use a LAMMPS built with the RANN developers' fork (github.com/ranndip/ML-RANN);
  - HDNNP (n2p2): `input.nn`, `scaling.data` and one `weights.<Z>.data` per element. MolForge asks which length
    and energy units the network was trained in, because n2p2's files do not say. A run stops at the first structure
    outside the network's training range (an extrapolation warning);
  - ML-IAP: a `.model` and a `.descriptor` file, with the `.mliap` definition when it adds a ZBL core repulsion.
    Without the definition, MolForge asks whether the model is linear or quadratic (a neural-network model says so
    itself);
  - a tabulated pair potential (`.table`). A section named by two element symbols (`WHe`) is read as that pair;
    otherwise MolForge asks which pair each section is for;
  - Stillinger-Weber (`.sw`) and Vashishta (`.vashishta`).
- **Download Foundation Model…** offers MACE-MP-0b3 and MACE-MPA-0 (MIT licence) and MACE-OMAT-0 and MACE-OFF24
  (Academic Software Licence: "free to use them for academic purpose, but not for commercial purposes"). A model under
  the ASL downloads only after you tick **I accept this licence**. Your acceptance and its date are recorded in every
  file and run that uses it. Each download is checked against a pinned checksum.
- **Edit Citation…** sets what runs on the selected potential cite, when the file states none. A fairchem checkpoint
  does not; UMA's model card asks for Wood et al., arXiv:2506.23971 (2025), and MolForge adds that entry to
  `citations.bib` for any `uma-*` checkpoint on its own. Its licence (§1.b.ii) asks a publication to acknowledge the
  model. Structure records made after the change carry the new citation.

![The Potential Manager: an EAM file and MACE-MP-0b3](img/ff-09-potential-manager.png)

| | |
|---|---|
| 1 | Your library: each potential's kind, elements, units, cutoff, licence and sha256. |
| 2 | **Import Files…**: one of the kinds below. |
| 3 | **Download Foundation Model…**: the MACE models below. |
| 4 | **Use for This Structure**: assigns the selected potential on the Force Field page. |
| 5 | **Edit Citation…**: the selected potential's citation. |

**Where each kind runs.** On this PC's LAMMPS and on your cluster's, the EAM, SNAP, Tersoff, MEAM, ReaxFF, POD, UF3,
RANN, ML-IAP, tabulated, Stillinger-Weber and Vashishta kinds run in LAMMPS. ACE runs on the cluster only, because
this PC's build lacks the ML-PACE package. HDNNP runs on this PC only, because the cluster's build lacks ML-HDNNP.
Neither the
cluster's module build nor this PC's has a MACE route (a `mace` style, or ML-IAP with the PYTHON package). So MACE
runs on this PC through ASE, on the GPU, or on the cluster in a LAMMPS environment you build with MolForge's kit
(below).
Before a run or a cluster bundle, MolForge checks that the build has the potential's package and pair style, and an
error names any that is missing. **Run Locally** and **Validate Protocol** with a MACE box on this PC stop at once
with that message and point to **Run with ML Potential Here (ASE)…**; no job is staged.

![A silicon crystal with MACE-MP-0b3](img/ff-10-potential.png)

| | |
|---|---|
| 1 | The summary: no bonded terms, no charges. |
| 2, 3 | The tabs and the table: one type per element. |
| 4 | **Force field**: ML / many-body potential. |
| 5 | **Potential**: one from your library. |
| 6 | **Potential Manager…**. |
| 7 | **Charges**: none, the potential's own. |
| 8, 9 | The Validation status and its messages: here, a note that the cell is narrower than twice the cutoff, which is correct for a crystal. |
| 10 | **Assign Force Field**. |

**Two ways to get a box:**

- **A crystal** (a CIF import, an IFF model): assign the potential, then **Build › Use Structure as Box**.
- **A liquid:** in **Pack Box**, choose **ML / many-body potential (the box, after packing)**. MolForge packs the
  molecules and gives the box the potential.

Protocols then work as usual. A potential in metal units runs the same minimise, NVT and NPT stages: MolForge converts
the stages' fs, atm and kcal/mol to ps, bar and eV in the script itself. Property protocols are written for
force-field systems and refuse a potential box.

**Run with ML Potential Here (ASE)…** (**Run** menu) runs a single point, a relaxation (optionally of the cell) or
short MD (NVT Langevin, NPT Berendsen) on this PC. Results go to the project's `runs/` folder with a record of the
potential, its licence, the device and the precision.

A fairchem checkpoint runs in its own environment (`bootstrap_tools.py fairchem`: torch 2.13 and fairchem-core
2.27.0, the versions of the cluster's fairchem kit) and adds three fields to the form:

- **Model task**: one of the checkpoint's tasks, with what it was trained on. `omol` is chosen when the checkpoint has
  it.
- **Total charge** and **Spin multiplicity** (2S + 1: 1 for a closed-shell molecule, 2 for a radical): read by the
  `omol` task only.

It runs in fairchem's `single_point` mode, full FP32 without TF32, or `single_point_fp64` when you choose float64.
A relaxation of the cell or NPT MD on a task without a trained stress is refused. The `omol` task of UMA is one: its
stress would come from an energy never fitted to periodic stresses. Run NVT at a density taken from elsewhere
(experiment, or a GAFF2 NPT run of the same system) and record where it came from, or relax the positions only
(ADR-0050). A checkpoint whose forces are predicted directly (fairchem's "direct" models) gets a warning that MD
with it does not conserve energy.

**fairchem models in LAMMPS run on the cluster only**, through fairchem's own `lmp_fc` in the cluster's `fairchem`
environment (built with `molforge cluster env-build CLUSTER fairchem --route fairchem --accelerator none`, §8.5). Assign the checkpoint to the system as for any ML potential, write the protocol as usual, then
use **Jobs › Export Bundle** with a GPU partition and one GPU. MolForge asks for the model task, total charge, spin
multiplicity and precision: TF32 by default, for production (its check, 50 ps of NVE with UMA-S 1.2.1 on 384 atoms of
water, drifted −0.0003 meV/atom/ps); FP32 for validation runs. **Save GPU memory** is fairchem's activation
checkpointing: far less GPU memory, about 3.5 times slower. It is **Automatic** by default: on above 3,072 atoms, the
largest box measured to fit without it (UMA-S 1.2.1 in TF32, water, A100-40GB: 3,072 atoms ran at 0.151 ns/day,
4,608 ran out of memory; with checkpointing 24,576 atoms fit). Choose **Off** or **On** to decide yourself. A stage
that runs out of memory fails with a message that says so. `molforge bundle` takes the same as `--fc-task`,
`--fc-charge`, `--fc-spin`, `--fc-precision` and `--fc-activation-checkpointing` /
`--no-fc-activation-checkpointing` (neither: automatic).

`lmp_fc` accepts one `run` per input, so MolForge writes each stage as its own input, passes the state from one to
the next by restart file, and runs them in order in one job. What that means for a protocol:

- Stages: NVT, NPT and NVE MD (NPT only on a task with a trained stress; NVE continues the previous stage's
  velocities, for an energy-conservation check read with `molforge nve-drift`, §7.3), and a minimisation before the first MD stage,
  which runs through fairchem's ASE calculator on the cluster (FIRE). Raw LAMMPS blocks and hand-edited settings
  are refused, because every line but `run` would execute before the model's forces exist.
- The log shows the model's energy as `PotEng` and `TotEng`, to 1e-6 eV. Pressure appears in NPT only.
- LAMMPS warns "Communication cutoff is 0.0. No ghost atoms will be generated": expected, since the forces come
  from `fix external` on one process, and fairchem wraps the positions into the cell itself.
- A stage fails the job when its output has a Python traceback, its energy is not finite or stops changing, or its
  restart file is missing. `fc_chain_result.json` in the results says which step failed.
- Each type's mass must be its element's (within 0.05 u), since `lmp_fc` finds the elements from the masses.
- The SU estimate comes from fairchem runs measured on the same cluster at the same precision, within 30 % of the
  atom count, priced at the profile's SU per GPU hour; none until such a run has been imported. The ASE
  minimisation is not in it.
- The checkpoint is not put in the bundle. Each cluster keeps one copy in its job area,
  `checkpoints/<sha256>.pt`, and the job checks it before it starts. **Submit** (or `molforge submit-bundle`)
  uploads it the first time; `molforge cluster upload-checkpoint CLUSTER POTENTIAL` does it on its own, and the
  bundle's README.txt has the scp lines if you upload bundles yourself. A project's `forcefield/` folder holds
  only the include file for a fairchem model, not a copy of the checkpoint.

Running such a protocol on this PC with LAMMPS is refused; use **Run with ML Potential Here (ASE)** instead.

![The local run form](img/ff-11-ase-run.png)

| | Field | What it does |
|---|---|---|
| 1 | **Task** | Single point, relaxation or MD. |
| 2 | **Device** | GPU (CUDA) or CPU. |
| 3 | **Precision** | Automatic (float64 for a single point or relaxation, float32 for MD), or either one. |
| 4 | **Relax the cell too** | A relaxation that also changes the cell. |
| 5 | **Force tolerance** | When a relaxation stops. |
| 6 | **Ensemble** | NVT (Langevin) or NPT (Berendsen). |
| 7–9 | **Temperature**, **Steps**, **Timestep** | The MD's settings. |
| 10 | **Run Here** | Runs on this PC in the MACE environment. |

**GPU memory limits local MACE.** On this PC's 6 GB card, MACE-MP-0b3 medium needs about 2.6 GB for 192 atoms of
liquid water in float64, and 10 GB for 768. Beyond the card's memory a run slows about tenfold. In practice that means
up to about 300 atoms of a dense liquid in float64, or about 600 in float32 (the default for MD). MolForge estimates
the memory before a run and warns above 4.5 GB.

**MACE on the cluster.** MACE runs in LAMMPS through one of two routes:

- `pair_style mace`: ACEsuit's LAMMPS fork with libtorch, on the CPU or one GPU;
- `pair_style mliap unified`: official LAMMPS, KOKKOS on the GPU, several GPUs possible; MACE marks it beta.

Setting it up:

1. **Build.** **Run › Clusters… › LAMMPS Environments… › New Build Kit…** writes, for the route you choose, a conda
   environment file and a build script, under your job area on /work. You run them on the cluster: `fetch` on a
   login node, `compile` as a CPU job.
2. **Probe.** Run the kit's probe as a short GPU job and import what it printed (**Import Probe Output…**). MolForge
   then knows the build's packages, styles, MPI and CUDA architecture.
3. **Run.** When a job uses that environment, it converts the model on the node first, with that environment's
   torch. The include uses the route's pair style.
4. **Validate.** `molforge mace-validate <project> --cluster <name> --env <env> ... --potential <sha> --account
   <allocation>` compares the cluster with this PC. It computes the single point of a 192-atom ethanol–water box
   here through ASE, and writes one bundle per environment. When you import the results, MolForge reports the
   energy and force differences and whether they are within 1e-5 eV/atom and 1e-4 eV/Å.

## 4.14 In the window and on the command line

From a terminal, MolForge types with GAFF2 as part of the commands that build a system (`molforge slice`, `crystal`,
`cleave`, `polymer`, `crosslink`), and runs the QM hand-off and the penalty audit. Choosing another force field, an
ML potential, an INTERFACE FF model or an interface is done in the window.

| In the window | On the command line |
|---|---|
| **Assign Force Field** with GAFF2 and RESP | `molforge slice myproj --smiles CCO --name ethanol --no-run` (types, charges, packs and writes the protocol) |
| **Charges** | `--charges resp` (the default), `chelpg` or `gasteiger` (a preview only) |
| **Accept equivalent-type substitutions** | `--allow-equivalents` (the default) or `--strict-equivalents` |
| **Allow analog parameters** | `--allow-analogs` |
| the cost question's limit | `--max-qm-minutes 30`: stop before any HF calculation estimated to take longer |
| **Export QM Job Bundle…** | `molforge qm-bundle myproj --cluster mycluster --account hpc_alloc_A --orca-setup "module load orca/6.0.1"` |
| **Finish from QM Results…** | `molforge import-qm myproj BUNDLE_ID` |
| **Submit QM to Cluster…** | the window only |
| **Force Field › Penalty Audit…** | `molforge audit myproj` |
| **Export QM Bundle…**, **Import Results…**, **Accept Fit** | `molforge fit-export`, `molforge fit-import`, `molforge fit-accept` (`--ring keep`) |
| OPLS-AA, OPLS-AA (LigParGen), PCFF, PCFF-IFF, COMPASS | the window only |
| **Build › INTERFACE FF Model…**, **Build › Build Interface…** | the window only (`molforge cleave` writes a slab ready for Build Interface) |
| **Potential Manager…**, **Run with ML Potential Here (ASE)…** | the window only |
| periodic DFT with CP2K (§4.15) | `molforge dft-bundle myproj --structure si.cif --task cell --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1"` (the command line only) |

[Chapter 11](11-command-line.md#115-force-fields-and-charges) lists every option with examples.

## 4.15 Periodic DFT with CP2K

RESP and term fits use ORCA, which treats one molecule at a time. A crystal, a slab or a periodic box needs a
periodic DFT code. MolForge writes **CP2K** jobs as cluster bundles and reads their results back, to check what a
force field gives against first principles:
- a crystal's lattice, relaxed at a stated functional, beside the force field's lattice and the measured one;
- a molecule's binding energy on a slab;
- energies, forces and stress of a structure.

CP2K is a separate program that runs only on the cluster; MolForge ships none of it and none of its parameter
files. The bundle uses the cluster's own CP2K and its own basis-set, pseudopotential and D3 files. The job finds
the folder CP2K actually read them from (its output names it) and records the files' checksums in
`molforge_cp2k_env.txt`; the report gives the folder.

**The tasks:**

| `--task` | CP2K run | What the report gives |
|---|---|---|
| `energy` | energy and forces, with the stress for a periodic cell | energy, largest force, pressure |
| `relax` | positions relaxed, cell fixed | the same, at the end of the relaxation |
| `cell` | positions and cell relaxed | the final lattice (a, b, c, angles, volume) against the starting one |
| `binding` | three single points: the complex, the slab, the molecule, each in the same cell | E(complex) − E(slab) − E(molecule) |
| `frames` | single points on frames of an MD run (`--frames dump --data data-file --every 10 --max-frames 20`), one after another | each frame's energy and forces, written to `dft_frames.extxyz` for a MACE fine-tune (§4.13) |
| `charges` | a single point, then atomic charges fitted to the periodic electrostatic potential (REPEAT) | each atom's charge, the mean and range by element, the fit's RRMS error and number of points |

**The defaults**, written into the input and its first line, each one an option:
- PBE with DFT-D3(BJ) dispersion (`--no-d3` leaves it out);
- the DZVP-MOLOPT-SR-GTH basis and GTH-PBE pseudopotentials;
- a density cut-off of 400 Ry, REL_CUTOFF 50 Ry (`--cutoff`, `--rel-cutoff`);
- k-points from a spacing of 0.25 Å⁻¹, 2π included (`--kspacing`, or `--kpoints 6x6x6`): a cell edge of 20 Å
  or more, or a direction without periodicity, gets one k-point. k and −k count as one point (time reversal;
  no other symmetry is used). A cell at Γ only runs with OT; with more k-points, CP2K diagonalises.

A structure without a cell (an XYZ of a molecule) is put in a box with 8 Å of vacuum on every side (`--vacuum`).
A CIF with partly occupied sites, such as cellulose Iβ's two hydrogen-bond arrangements, is refused until you
choose one with `--keep A` (or `B`), as the crystal builder does (§3): read as it is, it would put both
arrangements' hydrogens in the cell.

`--relax-first` (with `--task cell`) relaxes the positions in the given cell first, then the cell from those
positions, in the same job. Use it when the file's positions are far from a minimum: an X-ray structure's
hydrogens sit on 'riding' positions 0.97–0.98 Å from their carbons, against about 1.09 Å, and in cellulose Iβ
they put 6 eV/Å on those atoms and 15 GPa on the cell, stress that has nothing to do with the lattice.

**Periodic charges** (`--task charges`, ADR-0046). ORCA's RESP fits charges to one molecule's potential. In a
crystal or on a surface the potential is periodic, and its zero is arbitrary, so the usual fit gives unphysical
charges. CP2K's RESP module fits the *deviations* of the potential from its mean instead: the REPEAT method of
Campañá, Mussard and Woo (*J. Chem. Theory Comput.* 2009, 5, 2866), with the potential from CP2K's grid as in
Golze, Hutter and Iannuzzi (*Phys. Chem. Chem. Phys.* 2015, 17, 14307). The defaults follow the paper:
- every grid point outside each atom's UFF van der Waals radius is a fit point (`--resp-sampling sphere`);
  `--resp-stride 2` takes every second point in each direction (CP2K's default);
- the TZV2P-MOLOPT-GTH basis, larger than the other tasks' default: against the paper's sodalite it moved Si by
  0.05 e toward the published values, where fit points, cut-off and k-points each changed it by under 0.01 e
  (`--basis` for another);
- the total charge is held to the system's; nothing else is restrained;
- `--resp-sampling slab --resp-slab-atoms 1-64` takes the points 3–5 Å out from those surface atoms instead
  (`--resp-slab-range 3,5`), for a slab whose inside the resin never reaches. List the atoms of both faces:
  CP2K looks on one side of an atom only, so MolForge writes one section for the atoms above the slab's middle
  (points above them) and one for those below (points below them);
- `--resp-equal 3,4,5` holds atoms 3, 4 and 5 to one charge (repeat for more groups);
- `--resp-sum 3,4,5=0` holds the sum of atoms 3, 4 and 5 to 0 (repeat for more), for a group kept neutral as in a
  fragment model's fit;
- `--no-repeat` fits the plain periodic RESP instead, with heavy atoms restrained to zero.

The cell is always treated as periodic in x, y and z: a slab or a molecule sits in its box with vacuum. These are
PBE charges, less polar than GAFF2's HF/6-31G* RESP charges for reasons that have nothing to do with the crystal.
MolForge uses them in two ways (ADR-0046): to check a fragment's charges, by fitting the fragment model at the same
level and comparing; and to fill a gap where no fragment model exists, labelled, and only when you choose them.

**Scoring a charge set on the potential.** In a dense crystal the fit sees only the voids, so buried atoms' charges
are poorly determined, and comparing charges atom by atom says little. `molforge dft-score` asks a better question:
how well does a set reproduce the crystal's potential? It reports each set's RMS on CP2K's own fit points, against
the fit's and against no charges at all. For cellulose Iβ:

| Charges on the crystal's PBE potential | RMS (V) | share of the no-charge RMS left |
|---|---|---|
| the crystal's own PBE fit | 0.08 | 0.22 |
| the cellotetraose's PBE fit | 0.15 | 0.39 |
| GAFF2 (HF/6-31G* RESP on the cellotetraose) | 0.18 | 0.47 |
| no charges | 0.39 | 1 |

**Adding the set to a prepared cellulose.** `molforge cellulose-charge-set myproj results/JOB` matches the job's
atoms to the crystal's, averages each residue atom name over the cell and stores the result in the prepared file
as a second, labelled set, with its scores. GAFF2's charges stay the default; Build Interface's **Charges** list
offers the set by name.

**Making and running a bundle:**

```
molforge dft-bundle myproj --structure si.cif --task cell --cluster mycluster --account hpc_alloc_A --setup "module load cp2k" --cores 16 --walltime 30
molforge submit-bundle myproj JOB_ID
molforge jobs myproj --bundles
molforge fetch myproj JOB_ID
```

`--setup` is the line that makes CP2K available on your cluster; MolForge can't look it up without connecting.
CP2K is started with `srun` by default. A CP2K that runs in a container, or one built with an MPI that `srun`
can't start, needs another launcher: `--launcher mpirun`, `--launcher none` (the command starts its own processes)
or the command line its module's help gives, and `--exe` for the command's name. If CP2K stops before writing
anything, the import says why from the scheduler's output (for example every process crashing in `MPI_INIT`: the
launcher and the build's MPI don't match).
The bundle is a project job like any other (§8.7): the same `submit.sh`, the same checks, the same fetch. It
holds at most the cores × the wall time you ask for, in SUs, and names the allocation. There is no measured CP2K
speed yet, so the first run measures it.

**What comes back:** Import Results (or `fetch`) reads every CP2K output into `dft_report.json` in the job's
results folder:
- the energies in eV, the final forces in eV/Å and the stress in GPa;
- whether the SCF and the optimisation converged, and the CP2K version;
- for a relaxation, the final structure (`final_run.extxyz`) and its lattice beside the starting one;
- for a binding energy, the three energies and their difference.
- for frames, `dft_frames.extxyz`: every frame that finished, with its DFT energy and forces under MACE's keys
  (`REF_energy`, `REF_forces`).

A run that didn't finish is reported as missing, with the other runs' results kept.


---

Previous: [1. Getting started](01-getting-started.md) · Contents: [User manual](README.md)
