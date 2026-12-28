# ADR-0042: Miscibility: the Flory–Huggins χ parameter

**Status:** Accepted 2026-12-12 (*Answers*, at the end). Proposed 2026-12-12. Roadmap 8.5 (`docs/roadmap.md`): Flory–Huggins χ from mixing energies of the pure
components and the blend. It follows 8.4 (copolymer builder, ADR-0041), whose P(S-co-nBA) example already builds
the PS and PnBA melts that the first χ example can reuse.

## Context

**What a researcher wants from it:** whether two polymers (or a polymer and a solvent, or two liquids) mix, and a χ
to put into a phase diagram, a block-copolymer χN, or a comparison with a measured value. χ near 0.01–0.05 for
weakly interacting polymer pairs is typical. At N ≈ 100 a 50/50 blend demixes above χ ≈ 0.02 (χ_c = 2/N for equal
lengths).

**Routes in the literature:**

| Route | What it gives | Cost | Notes |
|---|---|---|---|
| **Solubility parameters** | χ = V_ref (δ_A − δ_B)² / RT from the pure components' CEDs | pure melts only | always ≥ 0, blind to specific interactions; common when no measured χ exists |
| **Mixing energy** | Δe_mix = φ_A CED_A + φ_B CED_B − CED_blend per volume; χ = V_ref Δe_mix / (RT φ_A φ_B) | pure melts + a blend box | sign can be negative (favourable contacts); enthalpic only. The Blends approach of Fan et al., *Macromolecules* **25**, 3667 (1992) (DOI 10.1021/ma00040a010) estimates χ from pair mixing energies in the same spirit |
| **Structure factor (RPA)** | χ from fitting a blend's S(q) at small q to the random-phase approximation | large boxes, long runs | benchmarked against SANS; includes entropic parts |
| **Free energy** | χ from TI / morphing between components | expensive | includes the non-combinatorial entropy; 8.8 builds the TI machinery |

**The problem of size:** χ ≈ 0.03 at 450 K with V_ref ≈ 100 cm³/mol is a mixing-energy density of
B = χRT/V_ref ≈ 1.1 J/cm³, against CEDs of 300–400 J/cm³. The mixing-energy route therefore needs each CED to
about ±0.3 % or better, and a force field accurate to that level for the difference. A fixed-charge force field is
not, in general; what MolForge can promise is the number its force field gives, with an SE that says whether it is
resolved.

**What MolForge has:**
- **CED** (ADR-0031 §1): E_coh = Σ nᵢ⟨E_gas,i⟩ − ⟨E_liq⟩, the gas phase one isolated molecule at T. For a polymer
  chain this is the wrong reference: an isolated 30-unit chain collapses to a globule, so its own intrachain
  contacts are counted as "gas" and E_coh is underestimated.
- **Copolymer and polymer builders** that make the pure melts and a blend box (several species in one Packmol box).
- **Property modules** with replicas, feasibility checks, versions and the Property panel (ADR-0028).

## Decision (proposed)

### 1. Method (⚑ a)

**Recommended:** the mixing-energy route, with the solubility-parameter estimate reported beside it from the same
runs.
- **Intermolecular energy at the bulk conformations:** each frame of a run is rerun (LAMMPS `rerun`) once whole
  and once per molecule alone in the same box with the others deleted. E_inter = E_total − Σ E_molecule,alone. This
  keeps each chain's conformation, so a chain's intrachain energy cancels exactly, and needs no gas-phase run. It
  is done here after the runs return (no SUs).
- **CED_X = −⟨E_inter⟩ / ⟨V⟩** for each pure melt and the blend; Δe_mix and χ as in the table, with the SE from
  replicas (velocity seeds from the same packing, as for the density protocol).
- **Reported:** Δe_mix (J/cm³) and B = Δe_mix / (φ_A φ_B), convention-free; χ at the stated V_ref and T; χ from
  (δ_A − δ_B)² beside it; whether χ is resolved (|χ| > 2 SE) and whether it is above χ_c for the chains simulated.
- **Labels:** "enthalpic (mixing energy) only: no non-combinatorial entropy"; "the force field's χ"; and the blend
  is "mixed at the start, not equilibrated for phase separation" (at MD sizes a demixing blend does not separate in
  ns; Δe_mix is that of the mixed state).
- **Later, not now:** the RPA structure-factor route (needs the big boxes of §2's option) and the free-energy route
  (with 8.8).

### 2. The reference volume (⚑ b)

χ depends on V_ref; published values use different ones. **Recommended:** default V_ref = √(v_A v_B), the
geometric mean of the two repeat units' molar volumes from the pure melts' densities, stated with every χ; a value
given by the user (for example 100 cm³/mol, or a source's convention) replaces it, and B is always reported so any
convention can be applied afterwards.

### 3. Compositions and temperatures (⚑ c)

**Recommended:** a 50/50 blend by volume (φ_A φ_B largest, so the SE of χ is smallest) at one temperature, three
replicas, with the feasibility check (ADR-0028) predicting the SE of χ from the pure runs' energy fluctuations before
the blend is exported. Options: more compositions (0.25, 0.75), to see whether χ depends on composition; more
temperatures, for χ(T) = A + B/T.

### 4. The worked example (⚑ d)

**Recommended:** PS / PnBA at 450 K, 30-unit chains as in the P(S-co-nBA) example.
- **The pure melts are the copolymer example's PS and PnBA runs,** now on the cluster: their 5 ns at 1 atm dumps
  every 10 ps, enough frames for the reruns.
- **New:** one 50/50 blend box (5 PS + 5 PnBA chains by default, about 5,600 atoms), the same melt protocol, three
  replicas: about 190 SUs by the speed registry (shown again at export).
- **Measured comparison:** Chalykh et al., *Polym. Sci. Ser. A* **57**, 445 (2015) (DOI 10.1134/S0965545X15040069)
  measured PS–PBA interaction parameters by optical interferometry at 280–500 K; their values and reference volume
  are to be read from the full text before comparing.
- **Option:** a validation pair with an established SANS χ, PS / PMMA (deuterated-PS SANS values with their stated
  reference volume), as a second example; about the same cost again.

## Consequences

- A χ module in the Property panel and `molforge property` (export, analyse), and a `chi` CLI shortcut for the
  blend's export with its pure components named.
- The rerun analysis runs here: about (N_molecules + 1) reruns of each frame. For 10 chains and 250 frames that is
  minutes per replica.
- The CED module's polymer limitation (isolated-chain gas phase) is fixed for polymers by the same intermolecular
  energy, offered there as an option.

## Answers (user, 2026-12-12)

- **⚑ a:** mixing energy with the solubility-parameter χ beside it (recommended). RPA and free energy later.
- **⚑ b:** V_ref = √(v_A v_B) from the pure melts by default, a given value replaces it; B always reported
  (recommended).
- **⚑ c:** three compositions by default, 0.25, 0.5 and 0.75 by volume, at one temperature, three replicas each;
  about three times the cost of one blend. More temperatures as an option.
- **⚑ d:** PS / PnBA at 450 K (recommended), reusing the P(S-co-nBA) example's PS and PnBA melts; compared with
  Chalykh et al. 2015 once its values and reference volume are read.

## As built (2026-12-12)

- `core/properties/miscibility.py` and `molforge chi --a A --b B --blend X ...`: the reruns (cached per run in
  `inter_energy.json`), the CEDs with replicas combined, and χ, B, χ_δ and χ_c per blend; the report and
  `A/analysis/chi_A_B.json`.
- **Checked:** on the PEO melt of §13.4 (10 chains, 101 frames, 11 reruns in 9 s here) E_inter equals the sum over
  the 45 chain pairs of E(i+j) − E(i) − E(j) to 0.0003 kcal/mol per frame; the test does the same on an ethanol box.
  That PEO run gives CED 345.6 J/cm³, δ 18.6 MPa^½ at 298 K after 200 ps (not equilibrated; for orientation only).
- **The Property panel module** follows once the example's runs are back.

## As built (2026-12-13): the feasibility check of §3, and the example's first result

- **The check §3 promised was not built before the blends were exported.** `molforge chi-check` now does it: from
  the two pure melts alone, the SE of χ at each planned φ and replica count, and the replicas that resolve a target
  χ. The blend's own scatter is assumed from the pure melts' (`miscibility.predict`).
- **PS / PnBA at 450 K, 30-unit chains, three replicas each:** CED 187.3 ± 2.6 (PS) and 170.7 ± 0.6 J/cm³ (PnBA);
  χ = −0.25 ± 0.47 (25 % PS) and +0.24 ± 0.36 (50 %), neither resolved; χ from δ 0.0127 ± 0.0039; χ_c 0.067.
  The 75 % blend's three melts crashed in the 1000 atm compression (PPPM "out of range atoms" on 16 ranks) and were
  re-exported with a 1 → 1000 atm ramp; the user then dropped them (2026-12-13), since `chi-check` predicts ±0.5
  for that blend too. The example reports χ from the 25 % and 50 % blends.
- **What the check says:** at this box size, three replicas resolve only |χ| above about 0.5. χ = 0.03 is a mixing
  energy of 0.23 J/cm³ at 50/50, and resolving it would take about 970 replicas of each system. The blends' measured
  SE came out 1.6 (50 %) and 2.4 (25 %) times the predicted one, so the prediction is a lower bound.
