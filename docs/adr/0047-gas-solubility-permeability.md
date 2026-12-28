# ADR-0047: Gas solubility, diffusivity and permeability in polymers

**Status:** Accepted 2026-12-17 (*Answers*, at the end). Proposed 2026-12-17. Roadmap 7.4 (gas solubility, the half that water uptake did not cover) and 7.5
(gas permeability). It reuses ADR-0039's GCMC engine and sorbates and ADR-0033's self-diffusion. Nothing here is
built until the questions marked ⚑ are answered.

## Context

**What a researcher wants from it:** for a gas (CO₂, CH₄, N₂, O₂) in a polymer or network at a temperature:

- the solubility coefficient S (cm³(STP) cm⁻³ bar⁻¹), at low pressure (Henry's law) and, for CO₂, along a sorption
  isotherm where the polymer swells;
- the diffusion coefficient D (cm² s⁻¹);
- the permeability P = S × D (Barrer), and the selectivity of one gas over another, P_A / P_B.

These are the numbers a membrane or barrier-coating paper reports, and measured values exist for many polymers.

**What exists that this reuses:**

- **GCMC (ADR-0039):** LAMMPS `fix gcmc` and `fix widom`; TraPPE CO₂, CH₄ and N₂ with their sources; the
  Peng–Robinson fugacity; hybrid GCMC/MD on a swelling host (water uptake, `molforge water-uptake`), with
  checkpoints and `water-uptake-continue`.
- **Self-diffusion (ADR-0033):** the per-species mean-square displacement over every time origin, with replicas.
- **Polymers:** GAFF2 chains, copolymers, networks (ADR-0019, ADR-0041); UFF and DREIDING for Si backbones
  (ADR-0043); the replica-network rule (3 independently built systems).

**What makes it hard:**

- **Diffusion in a glass is slow.** In a glassy polymer such as polystyrene, CO₂'s D is of order 10⁻⁸ cm² s⁻¹. Over
  20 ns that is a mean-square displacement of about 1 Å², far short of the diffusive regime: MD sees only the
  rattling in a cavity, and the slope of the MSD is meaningless. In a rubber (D about 10⁻⁶ to 10⁻⁵ cm² s⁻¹) the
  MSD reaches tens to hundreds of Å² in the same time, and the slope can be measured. MD values of D in glasses
  need hundreds of ns or are reported at high temperature and extrapolated, with large errors.
- **The MSD has an anomalous regime** (MSD ∝ t^n with n < 1) before the diffusive one (n = 1). A D taken from the
  anomalous part can be wrong by an order of magnitude (Müller-Plathe, *Acta Polym.* 45, 259, 1994).
- **Solubility in a glass depends on its history** (the excess free volume of the glass). A simulated glass is
  quenched far faster than a real one, so S comes out high; rubbers have no such problem.
- **CO₂ plasticises:** at higher pressures the polymer swells, so a rigid-host insertion underestimates the uptake.

## Decision (proposed)

### 1. Solubility (⚑ a)

**Recommended:**

- **Henry's-law S by Widom insertion** (test-particle insertion) into frames of an NPT run of the dry polymer: the
  same `fix widom` as the Henry constant in a crystal, averaged over frames (at least 200, spread over at least
  10 ns, so the host's own motion is sampled). Each frame's ⟨exp(−βΔU)⟩ gives S; the SE comes from blocks of frames
  and from the replicas. Cheap: no gas in the box, no swelling.
- **Hybrid GCMC/MD for an isotherm** (pressure list, swelling measured), as water uptake does, for CO₂ above a few
  bar or where swelling is the question. Optional; the Henry value is its low-pressure check.
- **A warning for glasses:** when the run temperature is below the polymer's Tg (from the project's Tg scan or a
  sourced value), S is labelled "glassy: depends on the simulated glass's free volume, usually high".
- Or: hybrid GCMC/MD only (one route for both regimes, more costly at low pressure).

### 2. Diffusivity (⚑ b)

**Recommended:**

- **MSD of the gas molecules** in the polymer at a low loading (about 1 gas molecule per 2,000 polymer atoms,
  several molecules for statistics, inserted by MolForge into the largest cavities and equilibrated): NVT after
  NPT, positions every 1 ps, MSD over every time origin.
- **The diffusive regime is checked, not assumed:** the log-log slope n(t) of the MSD; D is fitted only where
  n is within 0.1 of 1 for at least a decade of time and the MSD exceeds the polymer's mesh (about 50 Å²).
  Otherwise D is "not determined" with the reached n and MSD shown, never a number from the anomalous part.
- **Replicas:** 3 independently built polymer boxes, mean ± SE over them.
- **Run length from a feasibility check:** a 1 ns pilot here gives n(t) and MSD, and the check predicts the length
  needed to reach the diffusive regime before any bundle is exported.

### 3. Permeability and gases (⚑ c)

**Recommended:**

- P = S × D with the SEs combined, in Barrer, and the selectivity between any two gases run on the same polymer.
  When D is not determined, P is not reported.
- Gases: TraPPE CO₂, CH₄, N₂ (shipped) and O₂ (TraPPE O₂, sourced from its paper, added with a liquid-density
  check as N₂ had). He and H₂ later.

### 4. The worked example (⚑ d)

**Recommended:** cis-1,4-polyisoprene (natural rubber) at 298 K, GAFF2 with RESP charges on its repeat unit,
three replica melts of about 5,000 atoms, with CO₂, CH₄, N₂ and O₂: S by Widom, D by MSD, P and the selectivities,
compared with measured values for natural rubber. It is a rubber (Tg about 200 K), so D is reachable by MD, and its
permeabilities are classic measurements. I collect the sourced S, D and P values for you to check. A local pilot
here first; the full set on the cluster (hpc_alloc_B, or the new allocation) with the SUs shown before export.

- Or: PDMS (UFF or DREIDING, ADR-0043), the most permeable rubber, once its density check is done (running now).
- Or: polystyrene at 298 K, S only (D is out of MD's reach in the glass), plus D at temperatures above Tg.
- Or: the EGDGE–HMDA epoxy network (the lab's own system), S and D labelled, few measured values to compare with.

## Consequences

- One new property module (gas transport: S, D, P) in the Property panel, sharing the sorption and transport
  code; a new `molforge gas-permeability` route that exports Widom and MSD bundles.
- D in glasses will mostly come out "not determined": the module says so with the reached n and MSD, rather than
  reporting the anomalous regime's slope.
- S of a simulated glass is labelled as history-dependent.

## Questions for the user

- ⚑ a: Widom for Henry's-law S, hybrid GCMC/MD as an option for isotherms (recommended), or hybrid only?
- ⚑ b: MSD with the diffusive-regime check, 3 replicas, pilot-based run length (recommended)?
- ⚑ c: P and selectivities; CO₂, CH₄, N₂, plus TraPPE O₂ (recommended)?
- ⚑ d: natural rubber (recommended), PDMS, polystyrene, or the epoxy network for the worked example?

## Answers (user, 2026-12-17)

All four recommended options:

- ⚑ a: Henry's-law S by Widom insertion into frames of the dry polymer; hybrid GCMC/MD as the isotherm option;
  glasses labelled.
- ⚑ b: D from the gas molecules' MSD only in the checked diffusive regime, else "not determined"; 3 replicas; the
  run length from a local pilot.
- ⚑ c: P = S × D in Barrer and the selectivities; CO₂, CH₄, N₂ and TraPPE O₂ (sourced, with a liquid check).
- ⚑ d: natural rubber (cis-1,4-polyisoprene) at 298 K, GAFF2 + RESP, 3 replica melts; sourced measured values
  collected for the user to check; a local pilot first.

## Sources and model choices (2026-12-17)

**O₂.** Zhang, L.; Siepmann, J. I. *Theor. Chem. Acc.* 2006, 115, 391–397, §3: rigid three sites, d(O–O) 1.21 Å,
σ 3.02 Å, ε/k 49 K, q(O) −0.113 e and +0.226 e at the bond centre, fitted there to neat O₂'s vapour–liquid
coexistence curve. MolForge checks it against the saturated liquid density from the NIST WebBook (Schmidt and Wagner
1985 equation of state): 1.1413 g/mL at 90.157 K and 1.0100 bar, 1.0350 g/mL at 110.08 K and 5.4646 bar, in NPT
with the paper's conventions (LJ 14 Å with tail corrections, Lorentz–Berthelot, Ewald), 600 molecules, 3 replicas.
Result (2026-12-17): rigid/npt/small at 2 fs, 100 ps equilibration and 1 ns production per replica, density
averaged in 5 ps blocks. Replica means and SEs:

| T (K) | P (bar) | MolForge (g/mL) | NIST (g/mL) | Difference |
|---|---|---|---|---|
| 90.157 | 1.0100 | 1.1341 ± 0.0002 | 1.1413 | −0.63 % |
| 110.08 | 5.4646 | 1.0252 ± 0.0002 | 1.0350 | −0.95 % |

Both are within 1 %. TraPPE O₂ is accepted for the gas-transport runs.

**Measured natural rubber values (25 °C).** van Amerongen, G. J. *J. Appl. Phys.* 1946, 17, 972–985, Tables I and
II: vulcanised natural rubber (100 rubber, 1.5 sulphur, 5 ZnO, 2 stearic acid, 1.8 Vulkacite AZ, 1 antioxidant).
Q in 10⁻⁸ cm² s⁻¹ atm⁻¹ is converted with 1 Barrer = 10⁻¹⁰ cm³(STP) cm cm⁻² s⁻¹ cmHg⁻¹ (× 1/76 × 10²); h
(cm³(STP) cm⁻³ atm⁻¹, measured directly) is divided by 1.01325 for per bar.

| Gas | Q | P (Barrer) | D, time lag (10⁻⁶ cm²/s) | h, direct | S (cm³(STP) cm⁻³ bar⁻¹) |
|---|---|---|---|---|---|
| O₂ | 18 | 23.7 | 1.75 | 0.099 | 0.098 |
| N₂ | 6.6 | 8.7 | 1.15 | 0.052 | 0.051 |
| CO₂ | 102 | 134 | 1.05 | 0.90 | 0.89 |
| CH₄ | 22 | 29 | 0.88 (Q/h) | 0.25 | 0.25 |

Huldy (TNO, *Plastica* 1967, Table 2) lists averages from several sources for natural rubber at 25 °C that agree:
N₂ 6.5, O₂ 25, CO₂ 130 Barrer. The model is an uncrosslinked melt with no filler; the measured rubber is lightly
vulcanised and holds about 1 vol % ZnO, a difference stated beside the comparison.

**Impropers of the isoprene unit (user, 2026-12-17).** GAFF2 lists no improper for `c2-c3-c2-c3` or `c2-c3-c2-ha`;
they are left out, as tleap does with plain GAFF2, not taken from parmchk2 (`X-X-cc-X` 10.5 kcal/mol, penalty 40;
`c2-c3-c2-hc`, penalty 28). This is now MolForge's rule for every `c2` centre GAFF2 has no improper for.

## The natural-rubber melts (2026-12-17)

Three replica melts (`molforge polymer`, 10 chains of 40 cis-1,4-isoprene units, 5,220 atoms each, seeds
72012–72014) were equilibrated on the cluster: 3 ns NPT at 298.15 K and 1 bar after NVT, 16 cores, about 1.8–2.1 h
each. The density levels off after about 0.5 ns. The mean over the last 1.5 ns, with SEs from 10 blocks:

| Replica | Density (g/cm³) |
|---|---|
| 1 | 0.8896 ± 0.0008 |
| 2 | 0.8841 ± 0.0009 |
| 3 | 0.8869 ± 0.0003 |
| Mean ± SE | 0.887 ± 0.002 |

Measured: 1/V₀,₂₅ = 1/1.0951 cm³/g = 0.9132 g/cm³ for unvulcanised natural rubber purified from latex, by
hydrostatic weighing at 25 °C and 1 atm (Wood, L. A.; Martin, G. M. *J. Res. Natl. Bur. Stand.* 1964, 68A, 259–268,
Table 1; doi:10.6028/jres.068A.022). The model is 2.9 % lower. Part of the gap is the model's short chains
(M ≈ 2.7 kg/mol): their chain ends add free volume that high-molecular-weight rubber does not have. The gap is stated
beside every S and D from these melts. A lower density tends to raise both S and D.

**Widom cost.** A local test of 3 frames × 300 insertions took 0.32–0.35 s per insertion on one core of the busy
PC. Each insertion uses `full_energy` with PPPM, so it recomputes the whole box's long-range electrostatics.
CO₂, N₂ and O₂ carry charges. At the default 200 frames × 1,000 insertions, that is about 20 core-hours per gas per
replica. The pilot measures it on the cluster before the full set's cost is shown.

**Pilot.** Replica 1 runs as a cluster pilot rather than locally: the PC was running other jobs, and locally
1 ns would take 11–20 h. The pilot is 200 ps settling then 1 ns of NVT with 10 molecules of each gas, and Widom on
11 frames × 1,000 insertions. It is bundle gas-20261217-191059, at most 22 SU on the 2027 allocation. Its
MSD sets the production length.

**Pilot result (run 2026-12-20, read 2026-12-21): three faults, fixed, pilot to run again.**

1. *Gas insertion fell short.* `create_atoms random` with a 2.5 Å clearance and 1,000 tries placed 0 of 10 CO₂,
   6 of 10 CH₄, 1 of 10 N₂ and 2 of 10 O₂ in the 5,220-atom melt. LAMMPS only warns, so the run went on with 9
   molecules. Tested on this PC with the pilot's own box (100,000 tries per molecule): at 2.5 Å, 4/10/4/1 of 10; at
   2.2 Å, all 40 (39 s); at 2.0 Å, all 40 (7 s). Now: 2.2 Å and 100,000 tries, a count check that stops the job
   (exit 3, with the counts) when a gas falls short, and a minimisation of the polymer around the held gases (their
   bonds only exclude pairs, so a free gas would come apart). The pilot's box: +2,902 to −2,453 kcal/mol in 190 steps.
2. *The gases moved with the box.* Their MSD slope was 1.6 at the longest lags (CH₄, N₂, O₂). The 9 molecules moved
   together: their mean displacement was 45 Å at 300 ps and 55 Å at 600 ps, and taking it out leaves an MSD of
   16 Å² at 300 ps instead of 2,037 Å². The two thermostats (Nosé–Hoover on the polymer, `rigid/nvt/small` on the
   gases) need not keep the whole box at rest. Now each run writes the polymer's centre of mass (unwrapped) at every
   gas frame (`host_com.txt`), and the MSD is taken relative to it, the usual reference for diffusion in a matrix.
   A run without the file says that the box frame was used.
3. *Too few Widom frames.* 11 frames against the 20 that S's ten blocks need, so the import refused the replica
   outright. Now a replica keeps its D and reports S as not determined with the reason, and `gas-transport` refuses
   an export that would give fewer than 20 frames.

**Pilot 2 (bundle gas-20261221-113544, run and read 2026-12-21).** Replica 1, 200 ps settling then 1 ns NVT at
298 K with 10 molecules of each gas, on 8 cores (22 ns/day, 1.4 h). All 40 molecules were placed and the run
completed.

*Diffusion: not determined for any gas.* MSD relative to the polymer's centre of mass at 300 ps (30 % of the run):
CO₂ 11.4, CH₄ 10.1, N₂ 16.0, O₂ 17.4 Å², all below the 50 Å² floor. The log–log slope over 100–300 ps is 0.21,
0.62, 0.36 and 0.51: the gases are still caged, and n has not begun to rise towards 1. A 1 ns run therefore cannot
predict where the diffusive regime starts. The polymer itself moves slowly: the all-atom MSD of the pure melt
(the NPT equilibration, relative to its centre of mass) is 2.4 Å² at 50 ps, 4.2 Å² at 500 ps and 5.5 Å² at 1 ns.

*Solubility: the method was wrong, not the model.* The run gave S (cm³(STP) cm⁻³ bar⁻¹) of CO₂ 12.4, CH₄ 4.26,
N₂ 0.91 and O₂ 1.17, 10–18 times the measured values. An independent check of CH₄ (an independent direct LJ sum in NumPy, 20,000
insertions on each of 11 frames) reproduced LAMMPS's Boltzmann factor (B 4.4 without and 5.7 with the tail term,
against 4.7). But 99 % of B came from insertion points within 3 Å of where a gas molecule had been, 11 % of the
box: the Widom frames hold the polymer with the 40 resident gases removed, so every removed gas leaves a cavity
shaped for a gas molecule. The same direct sum on 31 frames of the pure melt (its last 1.5 ns of NPT, volume
weighted) gives CH₄ B = 0.70 ± 0.21, S = 0.64 ± 0.19 against 0.25 measured. Widom must use frames without
vacated gas cavities.


**Fixes after pilot 2 (user, 2026-12-21: pure-polymer frames; 10 ns pilot).** Each replica now runs 50 ps then
1 ns of NVT of the polymer alone before the gases go in, saving a frame every 50 ps (21 frames); Widom uses those
frames, so S is Henry's-law solubility in a polymer without vacated gas cavities (`--host-ps`, default 1,000 ps).
A Widom step whose insertions all underflow is reported by LAMMPS as μ_ex = 0 with a mean Boltzmann factor of 0
(seen in a 20-insertion test); every Widom reader (polymer gas, framework Henry and void fraction, water
saturation) now gives such a step weight 0, not 1. Pilot 3 (replica 1, 10 ns with the gases, so MSD lags to 3 ns)
is exported as gas-20261221-205556, at most 128 SU.

**Pilot 3 (bundle gas-20261221-205556, read 2026-12-22).** Replica 1, 1 ns of the polymer alone (21 frames), then
10 ns with 10 molecules of each gas, 8 cores, 12.6 h (21.2 ns/day). Box density 0.891 g/cm³ (measured 0.913).

*Diffusion: still not determined.* At lags of 3 ns the log–log slope is 0.76 (CO₂), 0.60 (CH₄), 0.67 (N₂) and 0.67
(O₂), and the MSD reaches 108, 39, 77 and 82 Å². The measured D would give 160–320 Å² by 3 ns, so the model
rubber is 2–4 times slower and not yet diffusive. **Decision (user, 2026-12-22): D at higher temperatures,
extrapolated by Arrhenius.** Replica 1 at 350 K and at 400 K, each 1 ns NPT at its temperature (new
`--npt-ps`), then the same 1 ns + 10 ns; exported as gas-20261222-110203 (350 K) and gas-20261222-110207 (400 K),
146 SU each. `molforge gas-transport-arrhenius` fits ln D against 1/T, each D with the SE of its 10 molecules' own
D's, and labels D(298 K) as extrapolated.

*Solubility: undersampled by LAMMPS's Widom.* With 1,000 insertions per frame each gas's S came from one or two of
its 21 frames (CO₂ 0.06, CH₄ 1.16 ± 0.86). LAMMPS's `fix widom` rebuilds its neighbour list for every insertion:
34 ms each on the cluster, 128 ms on this PC even without Ewald. **Decision (user, 2026-12-22): MolForge's own
Widom, run locally** (`core/sorption/widom_np.py`): LJ with the tail term, Ewald (real space plus the reciprocal
cross term against the host's structure factor, accuracy 1e-5), insertions with a closest contact above 100 kT
screened (no change to B, checked). Against LAMMPS's `compute group/group` with Ewald 1e-6 on the same 15
placements: within 0.0018 kcal/mol for CO₂, 0.00001 for CH₄. 1,000,000 insertions per frame take 3–60 s.

| Gas | S, MolForge (cm³(STP) cm⁻³ bar⁻¹) | measured (van Amerongen) | difference |
|---|---|---|---|
| CO₂ | 1.04 ± 0.22 | 0.89 | +17 % |
| CH₄ | 0.39 ± 0.09 | 0.25 | +56 % |
| N₂ | 0.057 ± 0.010 | 0.051 | +12 % |
| O₂ | 0.155 ± 0.020 | 0.098 | +58 % |

One replica, 21 frames, SE from 5 blocks of frames; the frame-to-frame spread is the polymer's own (CH₄: 0.02 to
2.0 between frames). The model is an uncrosslinked melt 2.4 % less dense than the measured, lightly vulcanised
rubber.

**Arrhenius runs (bundles gas-20261222-110203 at 350 K and gas-20261222-110207 at 400 K, read 2026-12-24).**
Replica 1, 10 ns with the gases at each temperature; D from each gas's 10 molecules, regime check as before (a
decade of lags with log–log slope within 0.1 of 1).

| Gas | D, 350 K (10⁻⁶ cm²/s) | slope n | D, 400 K (10⁻⁶ cm²/s) | slope n | S, 350 K (cm³(STP) cm⁻³ bar⁻¹) | S, 400 K |
|---|---|---|---|---|---|---|
| CO₂ | not diffusive | 0.88 | 9.76 ± 1.12 | 0.90 | 0.62 ± 0.08 | 0.30 ± 0.03 |
| CH₄ | not diffusive | 0.81 | 8.85 ± 0.56 | 0.91 | 0.28 ± 0.04 | 0.17 ± 0.02 |
| N₂ | not diffusive | 0.86 | 10.8 ± 0.6 | 0.91 | 0.057 ± 0.007 | 0.047 ± 0.003 |
| O₂ | 4.22 ± 0.63 | 0.90 | 11.8 ± 0.6 | 0.90 | 0.117 ± 0.009 | 0.088 ± 0.005 |

At 350 K only O₂ reaches the diffusive regime within 3 ns lags; the 400 K D's pass at n = 0.90–0.91, at the edge
of the rule. `gas-transport-arrhenius` therefore extrapolates only O₂: **D(298 K) = 1.00 ± 0.36 × 10⁻⁶ cm²/s**
(Ea 24.0 kJ/mol, two points, Arrhenius assumed), against 1.75 measured (−43 %); with pilot 3's S (0.155, +58 %),
**P = 20.7 ± 7.5 Barrer** against 23.7 measured (−13 %, within its SE). The high S and low D partly cancel.
S falls with temperature for every gas, most for CO₂ (1.04 → 0.62 → 0.30 from 298 to 400 K), as expected for
condensable gases.
CO₂, CH₄ and N₂ have no D(298 K) until a second temperature where they are diffusive.
**Decision (user, 2026-12-24): a 450 K run.** The same replica, lengths and settings at 450 K, exported as
gas-20261224-145555 (146 SU). CO₂, CH₄ and N₂ then extrapolate from 400/450 K (wider error bars than from 350/400 K),
and O₂ gets three temperatures, which tests the Arrhenius line.

**450 K run (bundle gas-20261224-145555, read 2026-12-25).** Same replica, lengths and settings. All four gases are
diffusive (slopes 0.91–0.94). D at 450 K (10⁻⁶ cm²/s): CO₂ 26.5 ± 1.6, CH₄ 23.6 ± 1.0, N₂ 29.6 ± 1.0, O₂ 31.4 ± 0.8;
S at 450 K: CO₂ 0.241, CH₄ 0.170, N₂ 0.055, O₂ 0.092. Extrapolated to 298 K (`gas-transport-arrhenius`, P with
pilot 3's 298 K Widom S):

| Gas | D(298 K), MD (10⁻⁶ cm²/s) | measured | Ea (kJ/mol) | P, MD (Barrer) | measured |
|---|---|---|---|---|---|
| O₂ (350/400/450 K) | 0.70 ± 0.12 | 1.75 | 27.9 ± 1.4 | 14.4 ± 2.6 | 23.7 |
| N₂ (400/450 K) | 0.49 ± 0.12 | 1.15 | 30.2 ± 1.9 | 3.7 ± 0.9 | 8.7 |
| CO₂ (400/450 K) | 0.45 ± 0.23 | 1.05 | 29.9 ± 3.9 | 62 ± 31 | 134 |
| CH₄ (400/450 K) | 0.43 ± 0.12 | 0.88 | 29.4 ± 2.3 | 22 ± 7 | 29 |

D is low by a factor of 2.0–2.5 for every gas, so the ratios hold better than the values: D(O₂)/D(N₂) 1.43
(measured 1.52); selectivities CO₂/N₂ 17 (15.4), O₂/N₂ 3.9 (2.7), CO₂/CH₄ 2.8 (4.6). O₂'s three points lie on one
line within their SEs (residuals 0.03, −0.07, 0.04 in ln D); the slope from 350/400 K is 24.0 kJ/mol and from 400/450 K
29.2, so the two-point O₂ value above (1.00) and this one differ mainly by that slope. Measured Ea, fitted here to
van Amerongen's Table I time-lag D at 17–50 °C: O₂ 32.0, N₂ 36.8, CO₂ 37.2 kJ/mol; the MD's 28–30 kJ/mol is 4–7 lower, but it
comes from 350–450 K, and the apparent Ea of diffusion in a rubber grows as T falls toward Tg, so the two ranges need not
agree; extrapolating the high-temperature slope to 298 K may then overestimate D, not underestimate it, so the factor
2.0–2.5 is not from the extrapolation alone. Caveat: these replica melts were built before the
long-chain fix of 2026-12-25 (ADR-0054), with compacted chains (Rg 9.3 Å, Ree²/Rg² 1.75); how that shifts D is not
measured.
