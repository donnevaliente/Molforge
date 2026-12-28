# ADR-0040: Creep (constant-stress runs on networks)

**Status:** Accepted 2026-12-10 (*Answers*, at the end). Proposed 2026-12-10. Roadmap 7.6 (`docs/roadmap.md`): the strain of a network held at a constant stress,
against time, with the time-scale caveat stated. Deferred in ADR-0028 because of box size and noise; this ADR says
how the noise is measured before any cluster time is spent.

## Context

**What a researcher wants from it:**
- **Glassy networks below Tg:** the creep compliance D(t) = ε(t)/σ of a cured epoxy at a few stresses below
  yield; whether the response is linear in stress; how much of the strain comes back on unloading.
- **Vitrimers:** whether exchange lets the network flow under a constant load (exchange on against off), the
  constant-stress counterpart of the step-strain relaxation of §13.11.

**What exists that this reuses:**
- **The tensile protocol** (ADR-0029 §1): `uniaxial` holds the sides at P with the barostat while x is driven. Creep
  drives x by stress instead: the barostat's x target is −σ (LAMMPS pressure is compressive-positive; 1 MPa =
  9.869 atm), the sides stay at P.
- **The step-strain module** (ADR-0023 §5, ADR-0028): holds of several nanoseconds with checkpoints and continuations,
  exchange off and on from the same network, the paired zero-strain baseline (user, 2026-11-24), block means, the
  Arrhenius time mapping for exchange with its caveats.
- **Replica networks, noise pilots, the feasibility check and the yield of the tensile test** (ADR-0028, ADR-0029).

**Four cautions:**
1. **Time scale.** An MD hold reaches 10⁻⁸ s; laboratory creep runs 10³–10⁷ s: 11 to 15 decades apart. MD creep
   at a stress that creeps measurably in nanoseconds is near yield, where the lab response is nonlinear. Nothing in
   this module extrapolates to laboratory times.
2. **Ageing.** An MD glass is quenched at ~10¹⁰ K/s and is very young; it densifies and its strain drifts while it
   is held, loaded or not, and ageing slows creep during the test (Struik, *Physical Aging in Amorphous Polymers
   and Other Materials*, Elsevier 1978). An unloaded hold of the same length from the same state measures that
   drift, as the zero-strain baseline does for step strain.
3. **Noise.** At constant stress the strain fluctuates with ⟨δε²⟩ = k_BT / (V E). For the 1,520-atom epoxy of
   §13.7 (V ≈ 19,000 Å³, E ≈ 3–5 GPa at 300 K) that is about 0.7–0.9 % strain, instantaneous; the creep signal of
   a glass in nanoseconds may be smaller than that. Block averaging reduces it, the scatter between networks does
   not. For a rubber (E of a few MPa) the instantaneous noise is tens of percent strain.
4. **Yield is rate-dependent.** The tensile yield in MD is measured at 10⁸–10⁹ s⁻¹ and is higher than a measured
   one; stresses set as fractions of it say so.

## Decision (proposed)

### 1. The protocol (`creep`, ⚑ a)

Per replica network, from one equilibrated state (NPT at T, the tensile protocol's heat and hold):
- **Reference hold:** σ = 0 (x at P like the sides), as long as a loaded hold and its recovery. Its strain is the
  ageing drift, subtracted from both.
- **Loaded holds:** for each stress, the x target ramped from P to −σ over `ramp_ps` (default 10 ps), held for
  `hold_ns`, then **unloaded** (ramped back to P) and held for `recover_ns` (recovery).
- **Output:** strain ε = (L_x − L_x0)/L_x0, the stress diagonal and the box lengths every `out_ps`; checkpoints and
  continuations as for step strain.
- **Exchange (vitrimers):** an *on* job with the recipe's exchange reactions through the holds, from the same
  network, as in step strain; off only otherwise.
- **Defaults:** T = 300 K, stresses 0.3 and 0.6 of the yield stress, `hold_ns` 5, `recover_ns` 2.5, three
  networks.

### 2. Which stresses (⚑ b)

Stresses are given as fractions of the network's yield stress. The preflight needs that yield: from a tensile
group in the project (its rate stated), or a measured value with its source (the Tg rule, §7.8); without one it
refuses, naming both routes. Absolute stresses in MPa are accepted too; a stress above the yield is warned about
(it measures yielding, not creep).

### 3. Analysis (⚑ c)

Per job:
- **ε(t)** in block means; the **elastic strain** ε₀ (mean over 1–3 ps after the ramp); the **creep strain**
  Δε(t) = ε(t) − ε₀; the **paired creep strain**: the loaded hold's strain minus the reference hold's, timestep by
  timestep (ageing removed); the **creep compliance** D(t) = ε_paired(t)/σ.
- **Creep rate** over the last half of the hold (slope and its SE from blocks).
- **Recovery:** the fraction of the total strain recovered by the end of `recover_ns`, and the residual strain.
- **Fit:** Findley's power law ε(t) = ε₀ + A tⁿ (Findley, Lai and Onaran, *Creep and Relaxation of Nonlinear
  Viscoelastic Materials*, North-Holland 1976), fitted inside the hold only and labelled "inside the simulated
  window; not for extrapolation".

Per group, the checks in order:
- **Resolved:** the paired creep strain at the end of the hold at least 2 SE (between networks) above zero;
  otherwise "no creep resolved in <hold> at this stress".
- **Linearity:** D(t) at the two stresses equal within 2 SE → "linear in this range"; else "nonlinear".
- **Elastic check:** σ/ε₀ against the project's Young's modulus (if any) within 2 SE.
- **Exchange** (vitrimers): on against off at the same stress, paired by network, the 2 SE rule; the Arrhenius time
  mapping where the project has τ_ref, T_ref and Ea, with the step-strain caveats.

### 4. Time scale (⚑ d)

Every result names its hold length and the stress as a fraction of a yield measured at a stated rate. No time-
temperature superposition and no extrapolation beyond the hold. The Arrhenius mapping is offered only for exchange,
as in step strain, where the rate of the elementary step is what is mapped.

### 5. Feasibility

The noise pilot is an unloaded hold; its block noise of ε gives the thermal SE. The signal is not known in advance,
so the check reports the smallest creep strain resolvable at 2 SE for the chosen networks and hold, and, once a
group exists, the measured one. The local creep pilot (§6) gives the first measured signal.

### 6. Validation and worked example (⚑ e)

- **Tests:** the stage's LAMMPS input in the smoke test; the analysis on synthetic strain series (a known power law
  and noise); the paired subtraction; the sign of the barostat target (a short run here: positive σ lengthens x).
- **A local creep pilot first** (no SUs): one network of §13.7 at 300 K, 50 MPa (about 0.4 of §13.15's yield at
  10⁹ s⁻¹), 1 ns loaded and 1 ns reference, here. It gives the order of the creep signal against the noise before
  any cluster time, and is reported as such.
- **The example:** the EGDGE–HMDA network on its three networks (`egdge_hmda_adr31`): a tensile test at the default
  0.2 /ns for the yield, then creep at 0.3 and 0.6 of it, 5 ns holds and 2.5 ns recovery, as cluster bundles with
  their SUs shown before export. Manual §13.23.

### 7. Command line and console

`molforge property export <project> creep ...` as for the other protocols; `molforge property check <project> creep
--pilot`; the results in the Property panel and `mf.property(...)`.

## Alternatives

- **Strain from a ramped stress (stress-controlled tensile test).** Gives a stress–strain curve, not creep.
- **Shear creep** (xy target). Possible later; uniaxial matches the common test (ASTM D2990 tensile creep).
- **Burgers four-element fit.** Its long-time dashpot is not identifiable from a few nanoseconds; Findley's two
  parameters are. Could be added as an option.
- **No reference hold.** Cheaper by one hold per network, but the ageing drift would be counted as creep.

## Consequences

- One new protocol, one stage (`creep_hold`), one property module, its feasibility rule and manual section.
- Costs: a reference hold per network; three networks; cluster time for anything past the local pilot.
- Rubbery and vitrimer creep at the box sizes used so far will usually be reported as not resolvable; the
  feasibility check says so before the export.

## Questions for the user

- **⚑ a** Loading: uniaxial tension by a barostat stress target, sides at P, with unloading and recovery, and an
  unloaded reference hold per network (recommended); or no recovery stage; or no reference hold.
- **⚑ b** Stresses: fractions of a yield from a tensile group or a sourced value, MPa also accepted (recommended);
  or MPa only.
- **⚑ c** Analysis: paired compliance, creep rate, recovery, Findley fit inside the window (recommended); also a
  Burgers fit; or no model fit.
- **⚑ d/e** Example and its cost: the local pilot, then the three-network example (tensile + creep); which
  allocation.

## Answers (2026-12-10)

- **⚑ a** Uniaxial tension by the barostat's stress target, unloading and recovery, and an unloaded reference hold
  per network (recommended).
- **⚑ b** Fractions of a yield from a tensile group or a sourced value; MPa accepted (recommended).
- **⚑ c** The recommended analysis **and a Burgers four-element fit**, its long-time dashpot labelled as poorly
  determined from a few nanoseconds.
- **⚑ d/e** The local pilot first; if it resolves creep, the full three-network example (tensile + creep at 0.3 and
  0.6 of yield) on the 2027 allocation, the SUs shown before submission.

## As built (2026-12-11)

- **The protocol** (`creep`, `property_stages.CreepHold`) is as proposed. The x target of the barostat is
  P − σ·9.869233 atm, with the sides at P, `couple none` and Pdamp 1 ps. The stress is ramped on and off over
  `ramp_ps`. Every hold restores the same equilibrated state, so the reference, loaded and recovery strains share
  their steps. Holds checkpoint every `ckpt_ns` and continue with `continue.sh`.
- **The yield source** (`preflight.yield_source`) is the newest tensile group of the project with a yield (its mean
  over the networks, with its rate and temperature), else `yield_stress` in `references.json` with its source. An
  export without either is refused, unless `stresses_MPa` is given.
- **The pilot** (one network, 300 K, 50 MPa, 1 ns hold, 0.5 ns recovery, run here in 3.1 h) found three things:
  - **Creep resolved:** creep strain 3.28 ± 0.42 % after 1 ns, with the reference drift (−0.43 %) taken off. The
    stress held at 46–51 MPa from 10 ps on.
  - **Most of it is primary:** the strain rose from 1.3 % at 25 ps to 4.4 % by 200 ps, then about 1 % more up to
    1 ns, roughly as ln t.
  - **28 % recovered in 0.5 ns:** only about the elastic part. At 0.43 of the 10⁹ s⁻¹ yield the network flowed.
    σ/ε₀ = 2.57 GPa, against the tensile E of 4.7 GPa, so the 5–25 ps window already holds fast creep.
- **Changes the pilot caused:**
  - **The fits use bins spaced evenly in log time.** Block means of 0.1 ns put the primary creep into one point:
    Findley sat at its bound (ε₀ = −1, n = 0.008) and Burgers lost its instant spring (E₁ about 10⁹ GPa). Both now
    fit `log_bins` from `elastic_from_ps` to the end of the hold, weighted by 1/√n.
  - **A fit counts only when it is determined:** each parameter at least 2 SE and none at a bound. Otherwise it is
    left out of the group's values with the warning "fits not determined", and the strain curve is still shown. On
    the pilot, Findley stays at its bound because the strain grows as ln t, and Burgers' parameters carry about 100 %
    SEs, so neither is reported.
  - **A recovery check:** under half the strain recovered after unloading is "mostly permanent" (flow); half or more
    is "mostly recovered".
- **The yield for the example** comes from a tensile test of the three networks at 2 × 10⁸ s⁻¹ and 300 K:
  E 4.72 ± 0.20 GPa, ν 0.43 ± 0.08, yield 131 ± 20 MPa (3 of 3 networks), peak 269 ± 7 MPa. It carried two
  warnings: a starting stress of up to 49 MPa, and sides lagging the extension.
- **The example runs:** 0.3 and 0.6 of that yield (39.3 and 78.6 MPa), with 5 ns holds and 2.5 ns recoveries, on
  three networks. It costs 247 SUs projected (16 cores, 6.7 h each). Given the pilot, 78.6 MPa is expected to flow.
- **The example's result** (returned 2026-12-11, manual §13.23): creep strain after 5 ns 4.03 ± 1.64 % at 39.32 MPa
  and 8.46 ± 3.57 % at 78.64 MPa (3 networks, the reference drift of +0.49 % taken off); compliance 1.03 ± 0.42 and
  1.08 ± 0.45 GPa⁻¹. At 78.64 MPa networks 1 and 2 held 92.8 and 85.4 MPa: the barostat lags a yielding box.
  Recovery (0.50 ± 0.36, 0.42 ± 0.15), linearity and the Findley and Burgers fits are not determined. The scatter
  between networks (creep strain 3–15 % at 78.64 MPa) sets the SEs.
- **Checks changed by the example:** the import-time report judged from the group means. "Stress held" is now
  checked per network and names the ones off target. Recovery is "mostly permanent" or "mostly recovered" only when
  one half lies outside 2 SE, else "not determined". Linearity is "not determined" when the compliances' 2 SE exceeds
  half their mean.
