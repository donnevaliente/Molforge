# ADR-0031: Cohesive energy density and thermal expansion

**Status:** Accepted 2026-12-03: the user took the recommended option of each question (*Answers*, at the end).
Proposed 2026-12-03. The scope is item 5 of the user's plan of 2026-11-29 (ADR-0028, *The new modules*): "cheap
extras: cohesive energy density; thermal expansion reusing the Tg scan analysis".

## Context

**What exists:**

- **Liquid validation** (ADR-0028 §7, `core/properties/liquid.py`) runs a liquid's bulk box and, here, one molecule
  in the gas phase per replica. It reports ΔHvap = ⟨E_pot,gas⟩ − ⟨E_pot,liq⟩/N + RT (raw, with the polarisation
  correction beside it where its inputs exist).
- **The Tg scan** (`core/properties/tg.py`) fits the specific volume of a stepwise cooling scan with two lines and
  already reports the volumetric expansion of the glass and of the rubber, α_V = slope / v(Tg), mean ± SE over the
  replicas. The cooling rate is in every result.

**What is missing:**

- **Cohesive energy density** (CED) and the Hildebrand solubility parameter δ = √CED are not reported anywhere.
- **Thermal expansion** is reported only as a by-product of the Tg fit:
  - it is volumetric, not linear, and is in 1/K rather than the ppm/K of datasheets;
  - it comes from a cooling scan, so it carries the scan's rate and its non-equilibrium glass;
  - the glass line is fitted over whatever lies below the breakpoint, which can include the transition's tail;
  - nothing checks that the network expands the same way along x, y and z.

**Two cautions that shape this record:**

1. **CED needs separable molecules.** It is the energy to take every molecule of a condensed phase to infinite
   separation, per volume. A liquid or an uncured resin has molecules; a crosslinked network is, at the conversion
   MolForge cures to, one molecule spanning the box. There is no defined way to separate it without breaking bonds.
2. **α depends on the route.** An equilibrium α from NPT runs at fixed temperatures and α from the slope of a
   cooling scan are different quantities in the glass. A scan's glass is quenched at 10¹⁰–10¹¹ K/s, many orders
   faster than a dilatometer.

## Decision (proposed)

### 1. Cohesive energy density (`cohesive_energy`)

**For liquids and uncured mixtures (recommended scope):**
- **The route:** the liquid validation run and its gas-phase runs, one per species. E_coh = Σ nᵢ⟨E_pot,gas,i⟩ −
  ⟨E_pot,liq⟩; CED = E_coh / ⟨V⟩; δ = √CED in (J/cm³)^½ and MPa^½.
- **Per species and mixture:** a pure liquid gives its own CED; a mixture gives the mixture's, from each species'
  gas phase.
- **Labels:** the force field, the charges, "raw (no polarisation correction)", and that the gas phase is one
  isolated molecule at T (its intramolecular energy is that molecule's conformations at T).
- **References:** `system/references.json` `cohesive_energy_density` (`CED_J_cm3` or `delta_MPa05`, `T_K`,
  `source`). A value without a source is never compared against. MolForge ships none (rule 5).

**For crosslinked networks:** refused, with the reason (caution 1). ⚑ a asks whether to offer instead a labelled
*non-bonded interaction energy density* of the network, which is a different quantity and would be named as such.

**Feasibility:** E_coh per volume from the noise pilot's ⟨E_pot⟩ fluctuations and the gas runs' block SE. The signal
is the reference, or the smallest resolvable value.

### 2. Thermal expansion

**From the Tg scan (recommended, no new runs):** the Tg module reports, beside α_V:
- **α_L = α_V / 3**, glass and rubber, in ppm/K, labelled "isotropic assumption";
- **the fit ranges used** for each line, and a check that each line stays at least `margin_K` from Tg (a glass line
  that reaches into the transition is a warning);
- **the cooling rate**, as for Tg.

**A dedicated equilibrium protocol, `thermal_expansion` (⚑ b):**
- **The job:** NPT at each of n temperatures, all on one side of Tg (the glass by default, Tg − 150 K to Tg − 30 K in
  five steps), each long enough to average the volume (default 500 ps after 200 ps of equilibration), heating from
  the lowest. It needs the system's Tg, as the shape-memory cycle does.
- **The result:** α_V from a linear fit of ln V against T, with its SE from the fit and the block errors; α_x, α_y,
  α_z from the box lengths under anisotropic NPT (`aniso`), with the spread between axes as an isotropy check.
- **Labels:** "equilibrium NPT at each temperature, heating", the temperatures, the run lengths.
- **References:** `thermal_expansion` (`alpha_L_ppm_K` or `alpha_V_per_K`, `T_range_K`, `below_Tg`, `source`).

**Feasibility:** the volume's thermal noise from the noise pilot, scaled to each window, against α_V·ΔT·V.

### 3. Shared

- Both are property modules (ADR-0028): `needs`, analysis settings with re-analysis, labels, a feasibility estimate,
  a report, and a worked example in Chapter 13 (⚑ e).
- Three replicas by default; for a network, three networks (ADR-0023 §6).

## Alternatives

- **CED of a network from its uncured resin:** the monomer mixture's CED is defined and measurable, but it is not
  the network's. It is available anyway through the liquid route, labelled as the resin's.
- **CED of a network by cutting it into repeat units** (as group-contribution methods do): the result depends on
  where it is cut, and the cut bonds' ends need capping. Not proposed.
- **α only from the Tg scan:** cheapest, but rate-dependent in the glass and isotropic by assumption.
- **α from volume fluctuations** (the cross-correlation of H and V in one NPT run): one temperature, but it converges
  slowly at a few thousand atoms. Not proposed.

## Consequences

- No new force-field terms or parameters. The CED route reuses the liquid gas-phase runs; the Tg-scan α is a
  re-analysis of existing results, so stored Tg groups gain α_L when re-analysed (a new module version).
- The equilibrium protocol needs a Tg first, and its cost is about n × (equilibration + averaging): at the defaults,
  3.5 ns per replica.

## Questions for the user (answered below)

- **⚑ a. CED for networks:** (1) refuse, with the reason (recommended); (2) also offer a labelled "non-bonded
  interaction energy density" of the network (the non-bonded energy between atoms more than three bonds apart, per
  volume), which is not CED and is not comparable with δ tables; (3) something else you use in your work.
- **⚑ b. Thermal expansion:** (1) the Tg-scan α with α_L and the range checks only; (2) that plus the equilibrium
  protocol (recommended); (3) the equilibrium protocol only.
- **⚑ c. The equilibrium protocol's defaults:** glass only (Tg − 150 to Tg − 30 K, 5 temperatures, 200 + 500 ps), or
  also the rubber (Tg + 30 to Tg + 100 K)? Anisotropic NPT by default?
- **⚑ d. The gas phase for CED:** one isolated molecule per species run here (as liquid validation does), or a gas
  bundle for large molecules?
- **⚑ e. The worked examples:** CED of the §13.1 methyl methacrylate and the §13.5 EC/DMC mixture; α of the §13.7
  epoxy network from its §13.10 Tg scan, and from the equilibrium protocol if (b) includes it.

## Answers (user, 2026-12-03)

"Take the recommended options":

- **a.** CED for liquids and uncured mixtures only; a crosslinked network is refused with the reason. No substitute
  quantity for networks.
- **b.** Both: the Tg scan's α gains α_L and its range checks, and the equilibrium protocol is built.
- **c.** The equilibrium protocol's defaults as proposed: the glass only (Tg − 150 to Tg − 30 K, 5 temperatures,
  200 + 500 ps), anisotropic NPT.
- **d.** The gas phase runs here, one molecule per species, as for liquid validation.
- **e.** The worked examples as proposed.

## As built (2026-12-03)

- **The Tg scan (module version 3):** each line's α_V from its own fit over the steps at least `margin_K` from Tg,
  α_L = α_V / 3 (ppm/K, "isotropic assumption"), the range each was fitted over, a warning when fewer than three
  steps qualify (the bilinear slope is used then), and "a cooling-scan α at <rate>, not an equilibrium one".
- **`thermal_expansion`:** the `expansion_steps` stage (NPT per temperature, then `expansion_<k>.dat`: T, V, lx, ly,
  lz every 1 ps); the protocol's `Tg` setting, filled in from the project's Tg scan or reference value (`export.with_tg`,
  used by the preflight, the export, the local run and the Property panel); `T_low`/`T_high` of 0 = Tg − 150 / Tg − 30
  K; the Tg gate (every temperature at least 30 K below Tg, else a confirmation); a box with a surface or a weld stack
  refused. The module: α_V and α_x, α_y, α_z from SE-weighted fits of ln V and ln L against T, the SE scaled by
  √(χ²/dof) above 1, a linearity warning above χ²/dof 4, the isotropy check (`isotropy_z`, 3 SE), feasibility from
  the noise pilot's box-length noise.
- **`cohesive_energy`:** liquid validation's job (refused on a crosslinked network: `protocol_ctx` now marks one);
  E_coh = Σ nᵢ⟨E_gas,i⟩ − ⟨E_liq⟩, ⟨V⟩ from the box's mass and mean density; CED and δ, raw. A pure liquid (`liquid`)
  or a mixture (`species`, `name:count,...`). Each job's protocol record now carries its replica, so a re-analysis
  finds that replica's gas runs.
- **The gas phase** (closed 2026-12-03): the Property panel's Gas phase card, for this protocol and liquid
  validation, lists each species' runs per replica and runs the missing ones here (Run Gas Phase Here), each
  molecule taken from the packed box in its packing order, into the project's `jobs/gas_local`.
- **Tests:** `tests/test_thermal_expansion.py` (α back from synthetic data, isotropic and not; the Tg gate; the
  feasibility; the protocol through LAMMPS), `tests/test_cohesive_energy.py` (a mixture's arithmetic; a methanol box
  through LAMMPS with its gas phase, CED·M/ρ = ΔHvap − RT; a network refused), the Tg module's α tests.
- **The worked examples** (⚑ e) wait for the computer: the IFSS replicas are running.

## Amended (user, 2026-12-04): α_L is α_V / 3

The first equilibrium run on the §13.7 epoxy network (1,520 atoms, one network, 236–356 K in 5 temperatures, 100 +
200 ps, anisotropic NPT) gave α_V = 47 ± 26 ppm/K but α_L (the mean of the axes) = −71 ± 98 ppm/K, with α_x, α_y,
α_z = −194, +549, −568 ppm/K: each axis fit carries its own SE weights, so when the points scatter (χ²/dof 17.6 here)
their mean need not add up to α_V / 3. Changed (module version 2): α_L = α_V / 3 with either barostat; the per-axis α
are kept for the isotropy check only. Every protocol default stands (anisotropic NPT included). The worked example is
rerun at the defaults (200 + 500 ps), isotropic NPT; one network of this size gives only a lower-bound SE, and three
networks on the cluster are the better run.

**The rerun (2026-12-04, Chapter 13 §13.17):** α_V = 1.09e-4 ± 0.17e-4 1/K, α_L = 36.4 ± 5.6 ppm/K over 236–356 K,
χ²/dof 0.78 (linearity passed), one network, 4 h 26 min here. Against the Tg scan's glass line (89 ppm/K at
250 K/ns) the equilibrium value is lower; they are different measurements, each labelled. Three networks on the
cluster follow (the cure and speed-pilot bundles, then the protocol's jobs).

**Three networks (2026-12-09, §13.17):** α_L 18.2 ± 16.1 ppm/K (networks 11.1, 48.9, −5.3), the linearity check
warning on all three (χ²/dof 8.2, 8.2, 13.3); 34 SUs. Within each 500 ps window the volume wanders by 100–300 Å³,
the size of a 1520-atom glass's volume fluctuation, against about 165 Å³ of expansion over the whole range; at the
first temperature every network was still densifying (−141 to −309 Å³ over the window). The feasibility check had
predicted an SE of 0.46 ppm/K: its noise pilot treats samples as independent and sees neither the slow wander nor the
settling. Not a usable α_L; the next run (a larger box, longer windows, a hold before the first temperature) is the
user's choice. The plotted fit line now uses the fit's own intercept (it was drawn through the first point). The feasibility check now uses
the measured block errors (scaled to the window) and no √3 for an isotropic box; for 1 + 2 ns windows on the same
networks it predicts 14.5 ppm/K, treating the 24 ppm/K of scatter beyond the networks' own errors as real. A
settling check compares each window's halves (6 of 15 windows flagged on this run).

**Longer windows on network 1 (2026-12-09, §13.17):** the user's choice was network 1 alone with 1 ns + 2 ns windows, the other two only if its windows settled and its SE fell to about 7 ppm/K. Result: α_L 2.4 ± 16.5 ppm/K, linearity and settling warnings (296, 326 and 356 K); 57 SUs (54 projected). Within the 2 ns windows the volume drifts by up to 450 Å³ (326 K), and the mean at 266 K is below 236 K's: the network rearranges on the run's time scale. Neither condition was met, so networks 2 and 3 were not run. This box gives no usable equilibrium α_L at these lengths; the single-network 36.4 ± 5.6 ppm/K stands only as a lower-bound SE result.
