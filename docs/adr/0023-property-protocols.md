# ADR-0023: Property protocols for any system (Phase 3b.5)

**Status:** Accepted 2026-11-23 with the user's answers (end of this record). The user re-scoped Phase 3b on 2026-11-23: published systems are validation cases
for the software, not research targets; 3b.5 turns the system-specific scripts into protocols anyone can run on
their own model. Items marked **⚑** need the user's sign-off.

## Context

What exists:

- **The stage framework (ADR-0005).** A protocol is a list of stages (`Minimize`, `NVT`, `NPT`), each with a parameter
  schema, a generator and a matcher, so a protocol and its LAMMPS script convert both ways and hand edits survive.
  The Protocol page builds its forms from the schemas (ADR-0012).
- **Property runs.** The density protocol runs as a replica group: 3 replicas, each crosslinked network rebuilt
  per replica, mean ± SE (`workflow.run_replicas`, `analysis/stats`). Preview (Gasteiger) charges are refused.
- **Cluster bundles** (ADR-0018 and since): an explicit account, a projected SU cost, the allocation's running
  total and job-specific README notes (`remote/bundle.py`, `remote/allocations.py`).
- **Analysis modules**, built for the vitrimer and general in themselves:
  - `analysis/tg.py` (bilinear and hyperbola fits, fit-range sensitivity);
  - `analysis/step_strain.py` (plateau, two-strain pass/fail, continuation merge);
  - `react/exchange.py` (partner changes, topological relaxation, KWW).

What is missing: the Tg scan, the step-strain relaxation and the pilot exist only as scripts written around three
DGEBA + 4-AFD networks (`scripts/vitrimer_*_bundle.py`, `scripts/tg_report.py`). A user cannot run them on their own
system.

What the vitrimer validation taught (`docs/phase3b.md` §2-10), each now a requirement:

| Lesson | Requirement |
|---|---|
| Stress relaxation 64-76 K below the simulated Tg measured a glass, not exchange | a relaxation protocol needs the system's Tg and a temperature above it |
| G(t) from stress fluctuations cannot resolve a 10 MPa plateau at any affordable length | step strain is the relaxation method; the noise budget is projected before export |
| A 10 h job would have crashed just before writing its final state (`f_rxn` after `unfix`) | a local smoke test of the exact input before any run or export |
| A wall-time kill would lose a whole hold | checkpoints every 1 ns and a continuation command |
| Speeds per core count differ by stage (exchange scales poorly) | measured speeds, a pilot when none exist, the 20 % core rule |
| Shared allocations ran down unseen | SU projection, explicit account and the running total, always |
| The two-strain check cannot tell neo-Hookean from linear at 20/30 % | each check states what it can and cannot detect |

## Decision

### 1. A property protocol is a plugin

`PropertyProtocol` (entry-point group `molforge.protocols`, ADR-0012; MolForge's own protocols register the same
way):

| Member | What it gives |
|---|---|
| `id`, `name`, `property`, `version` | e.g. `tg_scan` / "Glass transition (cooling scan)" / `tg` |
| `schema` | the settings form, with units and help (temperatures, rates, strains, hold lengths, replicas) |
| `preflight(project, settings)` | checks run before any run or export (§3); each Error, Warning or Note names its fix |
| `jobs(project, settings)` | the job(s) per replica, each a `Protocol` of stages (§2) plus its kind (`md` or `exchange`, for the cost model) |
| `cost(speeds, settings)` | ns per job and kind; SUs from measured speeds (§4) |
| `analyse(results)` | per replica, then the group (mean ± SE), with its checks (§5) |
| `reference` | the validation case and its stored numbers (§7) |

### 2. New stage kinds (generator + matcher, round-trip as ADR-0005)

As built (step 1, 2026-11-23), four kinds instead of the six first listed: the ramp, the hold, the exchange hold and the baseline are one `StrainHold` with options, because the stress file, the thermostat and the checkpoints run continuously through them (`core/protocol/property_stages.py`).

| Stage | Does |
|---|---|
| `HeatEquilibrate` (`heat_equilibrate`) | NPT ramp to T, hold, box set to the mean volume of the last part of the hold (isotropic `change_box`), short NVT; writes the equilibrated state |
| `CoolScan` (`cool_scan`) | stepwise NPT cooling (step K, ps per step), density averaged into a file (Tg) |
| `StrainHold` (`strain_hold`) | an optional volume-conserving extension along x as a ramp (`fix deform`), then NVT at fixed box shape, the stress diagonal averaged every 1 ps, checkpoints (§3); with `exchange` 1 the recipe's exchange reactions run during the hold and the dynamic bonds are dumped; with strain 0 it is the zero-strain baseline |
| `Restore` (`restore`) | `clear` and the system read again from the equilibrated state, so each strain starts from the same state |

### 3. Preflight, smoke test, checkpoints

- **Charges:** preview charges refused, as today.
- **Temperature gates:**
  - a relaxation protocol needs a Tg: the result of a Tg protocol in the project, or a value the user enters with its source;
  - below Tg + margin it gives a Warning that must be confirmed (⚑ b);
  - above the mechanism's production range the results are labelled an accelerated test (the 400-480 K rule of 2026-11-20 becomes a per-mechanism setting).
- **Smoke test (⚑ a):**
  - the exact input of every job is run locally with every step count scaled down (about 1/2000) before a run or an export;
  - a failure blocks, with LAMMPS's error line shown;
  - the result (pass, time, LAMMPS version) goes into the run record.
- **Checkpoints:**
  - every hold of 1 ns or more writes `ckpt_<hold>_<step>.data` every 1 ns (temporary name, then renamed);
  - every bundle with holds carries `continue.sh` (resume, `--extend-ns N` where the protocol allows, `--dry-run`) and its command in the README;
  - local runs resume from the same files;
  - analysis merges continuation files (later file replaces the stopped run's frames).

### 4. Cost

- **Speed registry.** Speeds are read from the `Performance:` lines of completed jobs and kept per cluster, core count, stage kind (`md`, `exchange`) and atom count. They are scaled linearly by atom count within ±30 %.
- **No measured speed:**
  - the protocol offers a pilot bundle (8/16/32 cores, about 5 SUs at 4000 atoms);
  - the core count follows the user's rule: the fastest count costing at most 20 % more SUs per ns than the cheapest (⚑ d).
- **Every export shows:**
  - the projected SUs and the explicit account;
  - the allocation's running total;
  - a wall time of 1.3 × the projection when the speed is measured, 2 × when it is estimated.

### 5. Analysis on Import Results

| Protocol | Per replica | Group | Checks reported first |
|---|---|---|---|
| Tg scan | specific volume per step (last half), bilinear + hyperbola Tg, range sensitivity | mean ± SE of each fit | hyperbola on the range edge dropped; melt-hold drift |
| Step-strain relaxation | σ(t) per hold, plateau over the last 5 ns, minus a paired zero-strain hold over the same window (default from 2026-11-24); topological relaxation of exchange-on, the primary exchange observable | mean ± SE; σ_on/σ_off(t) | two-strain pass/fail/inconclusive (inconclusive when σ(high) − σ(low) is within 2 SE; user rule 2026-11-24); exchange on against off by the same rule (relaxed / inconclusive / fail); plateau against an independent modulus when one is entered (e.g. E′/3) |
| Exchange rate vs T | partner changes per bond per ns at each T | Arrhenius fit of the simulated rate | conservation checks of every run |
| Network conservation | the checks every exchange run already makes | per mechanism | — |

The Arrhenius mapping to real time uses τ_ref, T_ref and Ea that the user enters with their source (as V1 of Ruiz
de Luzuriaga et al. 2022 for the vitrimer); the caveats are printed with it.

### 6. The GUI

The Protocol page gains a **Property protocol** picker: choose a protocol, fill its form, then see the Preflight
panel (checks, SU projection, smoke-test status) and **Run Locally** or **Export Bundles**. The generated stages
appear as ordinary stage cards and script, editable as today; an edited script is re-validated and re-smoke-tested
before export.

**Replica networks (user decision 2026-11-23).** On a crosslinked network, each replica runs on its own network
(decision 2026-11-18), built *before* the protocol: here, as a cure bundle the user runs, or picked from a network the
project already has. Every job of a replica uses that network, so a step-strain replica's exchange-off and exchange-on
holds start from the same network. The older mechanism, a cure inside each job (`workflow.replica_inputs`), would
have given them different networks and cured twice per replica. Network 1 is the project's current system; networks
2, 3, ... are stored in `system/networks/net<k>/` and must have the same parameters as network 1.

### 7. Reference cases (regression tests)

- **Inputs:** for the DGEBA + 4-AFD networks, the Tg scan and the step-strain protocol must generate inputs
  equivalent to those that ran on the cluster (same commands and numbers; comments and file names may differ).
- **Analysis:** analysing the stored results must reproduce `docs/phase3b_tg.json` and the step-strain numbers.
- **Other mechanisms:** each gets a small reference case once its chemistry exists (3b.3, 3b.4). These are
  software checks, not studies.

### 8. Scope of 3b.5 and order of work (each step committed and reported)

1. Stage kinds, checkpoints and `continue.sh` in core, the Tg-scan and step-strain protocols, and the reference
   test on generated inputs.
2. Smoke test and speed registry with the pilot, as part of export.
3. Analysis on Import Results and group summaries; the reference test on stored results.
4. GUI: picker, forms, Preflight panel.
5. Exchange rate against temperature, and the network-conservation report. (Steps 1-5 built 2026-11-23,
   docs/phase3b.md §11-15.)
6. Welding of two slabs (⚑ c).

## Questions for the user

- **⚑ a. Smoke test before every run or export:** mandatory, or skippable? Recommended: mandatory, with an explicit
  skip that is recorded in the run record and the README.
- **⚑ b. Below Tg + margin:** a Warning to confirm, or refused? Recommended: a Warning, with a default margin of
  50 K above the simulated Tg.
- **⚑ c. Welding of two slabs:** it needs a slab and interface builder that does not exist yet. Recommended:
  defer it until after Phase 3c, and keep the other protocols in 3b.5.
- **⚑ d. Speeds:** the registry with a pilot offered when no speed is measured, or a pilot always? Recommended: the
  registry.

## Consequences

- The vitrimer scripts stay as the record of what ran. New work uses the protocols.
- Every property protocol carries the same guards: charges, temperature, smoke test, checkpoints, cost and
  account.
- The stage framework grows by six kinds, all round-trip tested like the existing three.

## Decisions (user, 2026-11-23)

- **a. Smoke test:** mandatory before every run or export. An explicit skip is allowed; it is written into the
  run record and the bundle README.
- **b. Below Tg + margin:** a Warning that must be confirmed, naming the Tg and its source; default margin 50 K.
- **c. Welding of two slabs:** deferred until after Phase 3c, with the slab and interface builder. 3b.5 delivers the
  Tg scan, step-strain relaxation, exchange rate against temperature and the network-conservation report.
- **d. Speeds:** the registry of measured speeds, with a pilot offered only when no measured speed fits.

