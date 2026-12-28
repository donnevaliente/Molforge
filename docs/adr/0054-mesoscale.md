# ADR-0054: Mesoscale: coarse-graining from atomistic runs, then DPD

**Status:** Accepted 2026-12-24 (user: IBI in MolForge; big melts + DPD blend first, epoxy mapped from the cured networks, backmapping later). Proposed 2026-12-24. Roadmap 8.11 (`docs/roadmap.md`). The user chose the systems: natural rubber
(cis-1,4-polyisoprene), polystyrene and the epoxy network, "to properly evaluate the module".

## Context

**What a researcher wants from it:** length and time scales an atomistic box can't reach: entangled melts, chain
dimensions and relaxation, blend morphologies, and boxes large enough for small-angle scattering. Its validity
rests on two things: each CG model reproduces the structure of the atomistic run it came from, and the speed-up
of its dynamics is measured, not assumed.

**What exists that this reuses:**
- **Atomistic reference runs, already returned (no SUs):**

  | System | Run | Atoms | Frames |
  |---|---|---|---|
  | Natural rubber | 10 × 40-unit GAFF2/RESP chains, 3 replicas (ADR-0047) | ~5,200 each | `dump.s3`, 0.8 GB (r1) |
  | PS | the P(S-co-nBA) example's PS melt, 450 K (ADR-0041), 2 replicas | 4,820 | `dump.s4`, 120 MB each |
  | Epoxy | the EGDGE–HMDA networks (§13.16), 3 networks | ~10k | from the earlier examples' results |

- **The analysis pipeline** (ADR-0026): RDFs, bond/angle/dihedral distributions, MSDs, Rg; the Scattering modifier
  (ADR-0038) for S(q).
- **LAMMPS:** tabulated potentials (`pair_style table`, `bond_style table`, `angle_style table`,
  `dihedral_style table`), and `pair_style dpd` / `dpd/tstat` for DPD. No new engine.
- **χ** (ADR-0042): Flory–Huggins χ, which sets DPD's unlike-pair repulsion.

**Cautions:**
1. **IBI potentials depend on state.** A potential fitted at one temperature and density reproduces that state;
   transferability to other T has to be tested, not assumed.
2. **IBI matches structure, not pressure.** Without a pressure correction a CG melt at the atomistic density sits
   at hundreds of atm. The standard fix is a linear ramp added to the pair potential (Reith et al. 2003).
3. **CG dynamics run fast.** Smooth potentials remove friction; the speed-up (often 10–1,000×) has to be measured
   against the atomistic MSD and reported as a time-scaling factor, labelled.
4. **Networks are harder than melts.** A cured network's crosslinks become CG bonds of the mapped topology; curing
   at CG level (bond/react on beads) is a separate model that needs its own check.

## Decision (proposed)

### 1. The CG method (⚑ a)
- **Iterative Boltzmann inversion** (Reith, Pütz and Müller-Plathe 2003, J. Comput. Chem. 24, 1624): bonded
  distributions (bonds, angles, dihedrals) inverted once and refined; non-bonded pair potentials iterated
  V_{i+1}(r) = V_i(r) + kT ln(g_i(r)/g_target(r)) until the RDFs match. The pressure correction ramp is applied
  every few iterations. Written in MolForge (NumPy) and run with LAMMPS's tables, so there's no new dependency.
  Each iteration is a short local CG run.
- **Alternative:** VOTCA-CSG as a detected external tool (Apache-2.0, a separate program). It's mature, but it's
  another install, and its IBI is the same method.

### 2. Mapping (⚑ b)
- **Natural rubber:** one bead per isoprene unit (C₅H₈, at its centre of mass).
- **PS:** two beads per monomer, backbone CH₂–CH and phenyl, the 2:1 mapping of Harmandaris et al. 2006
  (Macromolecules 39, 6708), which keeps tacticity. Option: one bead per monomer.
- **Epoxy:** beads for the epoxide's halves and the amine's N–C₆–N, mapped from the cured network, with crosslinks
  as CG bonds.
- **Mapping editor:** SMARTS groups to beads, centre of mass or geometric centre, and a preview of the beads on the
  atomistic structure.

### 3. Checks every CG model reports
- RDF, bond, angle and dihedral distributions against the atomistic targets (the overlap integral, with a pass
  rule).
- Density and pressure at the atomistic state.
- Chain dimensions: Rg and end-to-end distance against the atomistic chains.
- The time-scaling factor from the monomer MSD, the bead's against the atomistic centre of mass.
- Transferability: the same potential at a second temperature (density and RDF), reported.

### 4. After CG: what the models do (⚑ c)
- **Big melts:** CG melts of long chains (e.g. 100 × 500-unit NR) for entanglement, C∞ and S(q) at low q.
- **Backmapping:** a CG configuration rebuilt into atomistic (the mapped fragments placed and relaxed), so a big CG
  melt becomes an equilibrated atomistic start. Option.
- **DPD:** soft-bead DPD (Groot and Warren 1997, J. Chem. Phys. 107, 4423) for blend morphology. Like-pair
  repulsion a_ii = 25 kT/r_c at ρ = 3, unlike a_ij = a_ii + 3.27 χ (Groot–Warren's relation) with χ from MolForge's
  χ module. The first example is an NR/PS blend, whose χ is computed with ADR-0042.

### 5. Epoxy route (⚑ d)
- **Recommended:** map the existing atomistic networks (no CG curing). Check the network's structure and density.
  Report the CG network's modulus and Tg trend against the atomistic §13 values, as a check of CG network
  mechanics.
- **Option:** CG curing with bond/react on beads, compared with the mapped networks' topology (crosslink density,
  loops). More work.

### 6. Validation against the literature (⚑ e)
- **PS:** the 2:1 model against Harmandaris et al. 2006 (their RDFs, the time-scaling factor) and the PS melt's
  measured density and C∞.
- **NR and epoxy:** published CG models to be sourced. I'll search, and you put the papers in articles/, as before.
  Otherwise, the checks against our atomistic runs (§3) are the validation.

### 7. Where it lives
- `molforge cg-map`, `molforge cg-ibi`, `molforge cg-run`, `molforge dpd` (names provisional). Analyze shows the
  target and CG distributions side by side. A **Mesoscale** page or tab in the window comes after the command line
  works.

## Consequences
- No new dependency in the recommended route.
- Everything runs locally at first: IBI iterations on 1–5k beads take minutes each. The large CG production runs may
  want the cluster later (cost shown before export).
- What can't be measured is labelled: the time-scaling factor is reported, not hidden, and transferability beyond
  the tested temperatures isn't claimed.

## Questions for the user
- **⚑ a** IBI written in MolForge with LAMMPS tables (recommended), or VOTCA-CSG as an external tool.
- **⚑ b** Mappings as in §2 (PS 2:1, recommended).
- **⚑ c** What comes after CG: big melts + DPD blends (NR/PS) first, backmapping later (recommended); or
  backmapping first.
- **⚑ d** Epoxy: map the cured networks (recommended), or CG curing too.
- **⚑ e** Literature validation: PS against Harmandaris 2006; you supply the NR and epoxy CG papers I find.

## Answers (2026-12-24)

- **⚑ a:** IBI written in MolForge with LAMMPS tables.
- **⚑ b, d:** the mappings of §2; the epoxy mapped from the cured networks, no CG curing.
- **⚑ c:** big CG melts and a DPD NR/PS blend first; backmapping later.
- **⚑ e:** PS against Harmandaris 2006; NR and epoxy papers to be found and supplied.

## As built (part 1, 2026-12-24)

- **Code:** `molforge.core.cg` — `mapping` (SMARTS rules to beads; built-in `polyisoprene-1`, `polystyrene-2`,
  `polystyrene-1`, `egdge-hmda`), `distributions` (bonded and RDF targets, 1-2 and 1-3 pairs excluded), `ibi`
  (Boltzmann inversion of bonded terms, damped IBI of pairs, pressure ramp, LAMMPS tables), `checks` (Rg, Ree,
  bead MSD, time-scaling factor) and `workflow`. Commands `molforge cg-target` and `molforge cg-ibi` (resumable).
- **Mappings as built:** PS beads are the backbone CH₂–CH (A) and the phenyl ring (B), after Harmandaris et al.;
  the bead centres (centre of mass) are not yet checked against the paper's exact definition, so the comparison
  with their RDFs is pending. Epoxy: E = the opened epoxide–glycerol unit with its ether oxygen, H = half an HMDA
  (N–C₃), X = an unreacted epoxide end. Bead centres use the minimum image within each bead, because the cured
  networks' image flags are not consistent.
- **Settings that were needed:** pair updates damped (α 0.3, each step clipped to ±1 kT; α 1 oscillated);
  dihedrals as `table/cut` with the angle–angle cut at 160–180° and a 2 fs step (plain table dihedrals drifted
  hundreds of kcal/mol from near-collinear triples); special_bonds lj 0 0 1.
- **Epoxy:** the 2×2×2 replicated networks broke bonds on reading (image flags), so targets come from the three
  unreplicated 1,520-atom networks with rc 12 Å, sampled at 450 K (above the atomistic Tg 386 K); transfer to
  300 K is a check, not a fit.
- **Papers for the validation (⚑ e), to be put in articles/:**
  - PS: Harmandaris, Adhikari, van der Vegt, Kremer, Macromolecules 39, 6708 (2006), doi:10.1021/ma0606399
    (bead centres, RDFs, time-scaling factor).
  - NR: Ohkuma & Kremer, Polymer 130, 88 (2017), doi:10.1016/j.polymer.2017.09.062 (cis-polyisoprene CG by IBI
    with and without pressure correction), and Ohkuma & Kremer, J. Phys. Mater. 3, 034007 (2020),
    doi:10.1088/2515-7639/ab906b (time-scale consistent model).
  - Epoxy: Aramoon, Breitzman, Woodward, El-Awady, J. Phys. Chem. B 120, 9495 (2016), doi:10.1021/acs.jpcb.6b03809
    (CG epoxy–diamine networks, bonded terms by Boltzmann inversion). Its resin is DGEBA, not EGDGE, so it is a
    check of the method and its findings (dihedrals not fully captured), not of numbers.

## Compressibility (2026-12-25)

- **Finding:** `cg-saxs --compare` showed the IBI models match structure, pressure and density but are too
  compressible. S_NN on the box's lowest k (|n| = 1, √2), CG against the bead-mapped atomistic run:

  | Model | S_NN CG | S_NN mapped atomistic | κ_T CG (GPa⁻¹) | κ_T atomistic (GPa⁻¹) |
  |---|---|---|---|---|
  | PS 2:1, 450 K | 0.264 ± 0.006 | 0.108 ± 0.008 | 3.85 | 1.57 |
  | polyisoprene 1:1, 298 K | 0.105 ± 0.009 | 0.029 ± 0.002 | 3.26 | 0.90 |

  The point-bead approximation isn't the cause: the atomistic intensity and the bead-mapped one agree within
  5–10 % (PS) and 15–30 % (polyisoprene). The known limit of IBI with a pressure correction only (Wang,
  Junghans and Kremer, Eur. Phys. J. E 28, 221, 2009, doi:10.1140/epje/i2008-10413-5).
- **First decision (user, 2026-12-25):** add a compressibility target (recommended option), in the spirit of
  Kirkwood–Buff IBI (Ganguly et al., J. Chem. Theory Comput. 8, 1802, 2012, doi:10.1021/ct3000958); refit PS and
  polyisoprene and check structure, pressure, density and κ_T together.
- **First design, failed (2026-12-25):** `cg-ibi --kappa` stiffened the bead cores, B (1 − r/r₁)² inside each
  pair's first RDF peak, every third iteration. The pair updates undid it each time: with B at its cap
  (0.3 kT per step), S_NN stayed at 0.24–0.31 against 0.108 (PS) and 0.12–0.19 against 0.036 (epoxy). Matched
  RDFs fix the pair potential (Henderson, Phys. Lett. A 49, 197, 1974, doi:10.1016/0375-9601(74)90847-0), so a
  term that changes the structure is reverted, and the compressibility error sits in the far tail of g(r) − 1,
  which the pressure ramp already uses.
- **Decision (user, 2026-12-25): two models per system** (recommended option). The constant-pressure model as
  before; a fixed-density model whose long-range ramp is sized from S_NN instead of the pressure (Kirkwood–Buff IBI
  in spirit). Not chosen: a volume potential (Dunn and Noid, J. Chem. Phys. 143, 243148, 2015,
  doi:10.1063/1.4937383), which matches P and κ_T in NPT without changing structure but leaves low-q scattering in
  a fixed box as wrong as before.
- **As built:** `cg-ibi --fixed-density`. Target: S_NN of the bead-mapped atomistic frames on the lowest k
  (|n| = 1, √2; `kappa_target.json`), measured the same way on the CG run in the same mean box. The ramp A (1 − r/rc)
  removes 70 % of the S_NN error by its measured response (|A| ≤ 0.1 kT); converged with every RDF in tolerance and
  |S_NN/target − 1| < `--tol-s0` (0.15); the kept model is the one nearest the target S_NN. `model.json` labels each
  fitted folder ("fixed density" or "constant pressure"); `cg-check` skips the NPT run of a fixed-density model and
  `workflow.refuse_npt` stops any NPT run with one.
- **Kept model rule (also 2026-12-25):** each RDF's limit is tol_rdf or 1.5× its best, so a pair too sparse to
  fit tightly (the epoxy's 9 crosslinker beads: RDF RMS never below 0.3) no longer leaves the choice to the RDFs
  alone; the epoxy fit had kept iteration 4 at 2,177 atm, now iteration 25 at 10 atm.
- **Results (2026-12-25), 1 ns NVT checks at the atomistic volume:**

  | Model | κ_T CG / atomistic (GPa⁻¹) | RDF RMS | Rg CG / atomistic (Å) | P at the atomistic volume |
  |---|---|---|---|---|
  | PS constant pressure | 3.85 / 1.57 | 0.007–0.017 | 12.5 / 11.1 | ≈ 1 atm (density 0.951 vs 0.954) |
  | PS fixed density | 1.71 / 1.57 | 0.008–0.014 | 12.0 / 11.1 | 3,377 atm |
  | epoxy constant pressure | ≈ 3 / 0.70–0.95 (networks 2, 3) | 0.02–0.04 | 13.6 / 14.2 | 18 atm (density 1.0688 vs 1.0687) |
  | epoxy fixed density | 1.30 / 0.70 | 0.036–0.055 | 13.8 / 14.2 | 9,606 atm |

  PS: converged (S_NN within 8 %) in 7 iterations from the pressure model; its small-angle intensity at
  q = 0.167 Å⁻¹ is 0.066 cm⁻¹ against 0.052 atomistic (the pressure model 0.162). Epoxy: not converged after 60
  iterations (S_NN 70 % high, RDFs worse than the pressure model's); the 120-bead network, whose target S_NN is
  itself noisy (± 7 %), may not be representable this way. Kept as the best measured iteration, labelled.
- **Epoxy transfer (constant-pressure model fitted on network 1, `cg-check --potentials`):** network 2 density
  1.0676 vs 1.0622, RDFs 0.05–0.08, Rg 16.6 vs 16.7 Å; network 3 density 1.0253 vs 1.0590 (−3.2 %), RDFs 0.04–0.10.
  The time-scaling factor doesn't transfer: 69× (network 1), 30× (2), 22× (3).
- **Polyisoprene (nr2, 298 K, 400 beads; targets from the first walked box, see below):**

  | Model | κ_T CG / atomistic (GPa⁻¹) | RDF RMS | Rg CG / atomistic (Å) | Ree CG / atomistic (Å) | P at the atomistic volume |
  |---|---|---|---|---|---|
  | constant pressure (iteration 9) | 3.37 / 0.66 | 0.010 | 12.4 / 11.0 | 28.7 / 22.0 | 44 atm (density 0.866 vs 0.884) |
  | fixed density (iteration 40) | 0.75 / 0.66 | 0.018 | 11.3 / 11.0 | 23.6 / 22.0 | 11,384 atm |

  Time scaling 306× (constant pressure) and 303× (fixed density). These targets come from chains that had
  collapsed (next section), so the chain sizes and the time scaling are to be redone on the melt-placed box.

## Long-chain starting structures (2026-12-25)

- **Finding:** the walked polyisoprene chains (10 × 40 units) were packed by Packmol at 0.18 g/cm³ (a box 1.25×
  the longest chain) and collapsed on themselves during the minimisation and NVT warm-up, before NPT compressed the
  box: ⟨R²⟩/M 0.22 at the start of NPT and 0.17–0.18 after, against 0.679 Å² mol/g measured for cis-1,4-polyisoprene
  at 298 K (Fetters et al., Macromolecules 27, 4639, 1994, doi:10.1021/ma00095a001, Table 2). Forty raw walks give
  0.69, so the walk itself is right.
- **Decision (user, 2026-12-25): random-walk chain builder** (recommended option), then the starting box.
- **As built:** `build/meltpack.py`. Each walked chain is placed whole at `--melt-density` (0.8 g/cm³) at the least
  overlapping of 60 random centres and orientations (the chains already placed and its own periodic images), then
  pushed apart in LAMMPS: `pair_style soft` 2.2 Å, A ramped 0 → 60 kcal/mol over 20 ps, bonded terms on, no charges,
  `fix nve/limit` 0.1 Å per step, Langevin at the run temperature. This is the slow push-off of Auhl et al.,
  J. Chem. Phys. 119, 12718 (2003), doi:10.1063/1.1628670. Bonds through rings are checked (`tangles`), and a
  pierced box is placed again (three tries). `polymer` and `copolymer` use it with `--packing auto` when a chain
  doesn't fit a Packmol box at `--density` and LAMMPS is installed; `--packing packmol` keeps the dilute route.
- **Check:** on the same ten chains, the push-off (63 s, 5,220 atoms) leaves Rg 13.6 → 14.0 Å; in the first 10 ps of
  NVT at 0.90 g/cm³ Rg stays at 14.0 Å (the dilute box had fallen to 9.3 Å).
- **Second cause (2026-12-25):** the builder minimised each walked chain with MMFF in vacuum, which folded it: 20
  walks of 40-unit polyisoprene, ⟨R²⟩/M 0.532 → 0.411; with only pairs closer than 3 Å, 12 walks 0.479 → 0.430 and
  5–12 Å RMS moves. Walked chains are no longer minimised on their own; the push-off and the minimisation with the
  force field, in the melt, relax them.
- **Rebuilt box (workspace nr3, 2026-12-25):** 10 × 40 units, seed 72012, placed at 0.8 g/cm³ (4,008 close
  contacts), pushed off (closest non-bonded pair 1.53 Å, no pierced ring): ⟨R²⟩/M 0.50 ± 0.10 (10 chains), Rg
  17.2 Å. Replica 1 after 4 ns NPT at 298 K (second half, 101 frames): ⟨R²⟩/M 0.43 (end carbons), 6⟨Rg²⟩/M 0.59,
  Rg 16.3 Å, density 0.888 g/cm³ (measured 0.913). Fetters' 0.679 is the long-chain limit; at 40 units (160
  backbone bonds) the finite-chain ratio is somewhat lower, and ten chains carry a standard error of about 20 % on
  ⟨R²⟩/M, so 0.43–0.59 is 13–37 % below and not yet decisive; replicas 2 and 3 add 20 chains. The old box had
  0.17–0.18. New CG targets from replica 1: Rg 16.4 Å and end-to-end 34.2 Å on beads (the old targets 11.0 and 22.0).
- **CG models refitted on the rebuilt box (nr3cg, 2026-12-25), replica 1, frames 2–4 ns:**

  | Model | RDF RMS | P at atomistic volume | Rg CG / AA (Å) | Ree CG / AA (Å) | density CG / AA | κ_T CG / AA mapped (GPa⁻¹) |
  |---|---|---|---|---|---|---|
  | constant pressure (iteration 9) | 0.009 | 40 atm | 16.64 / 16.42 | 36.5 / 34.2 | 0.871 / 0.888 | 3.17 / 0.58 |
  | fixed density (iteration 43) | 0.017 | 12,500 atm | 16.20 / 16.42 | 34.9 / 34.2 | run at 0.888 | 0.69 / 0.58 |

  Both keep the chain sizes (within 1.5 % on Rg, 7 % on Ree), as on the collapsed box. The time scaling could not be
  measured: in 2 ns the atomistic bead MSD reaches only 2.9 Å², short of the lowest level (5 Å²); on the collapsed
  box it did (306×). cg-check now says so instead of leaving the line out. A longer atomistic run gives it.

## Big melts and primitive paths (2026-12-26)

- **Built:** `cg-melt` (core/cg/melt.py) grows long chains bead by bead from a fitted model's bond, angle and
  dihedral distributions, with a hard core against the chain's own beads (where the like-pair g(r) reaches 0.05).
  It places the chains at random at the model's density, ramps a soft cosine repulsion up over the push-off
  (Auhl et al. 2003), then runs the model. The repeat comes from the model's own mapped chains: one mapping rule
  per unit, linear chains only. Networks keep the mapped-network route (§5). It reports Rg, ⟨R²⟩/M and the
  internal distances ⟨R²(n)⟩/n at the start, after the push-off and in the run.
  `cg-ppa` runs a primitive path analysis (Everaers et al. 2004):
  - chain ends fixed, bonds made zero-length springs, pairs within a chain off, a WCA repulsion between chains;
  - each backbone bond split by two extra beads, so no gap is wider than the WCA diameter (side beads left out);
  - N_e reported by the classical estimator and the modified-coil one (Hoy, Foteinopoulou and Kröger 2009).
- **Fetters 1994 reference values:**
  - cis-PI at 298 K (Table 2): ⟨R²⟩₀/M 0.679 Å² mol/g, ρ 0.900, G_N⁰ 0.76 MPa, M_e 2,347 g/mol.
  - PS at 413 K (Table 1): 0.434, ρ 0.969, M_e 13,309.
  - Their M_e is 4ρRT/(5G_N⁰): 0.8 × 900 × 8.314 × 298 / 0.76 MPa = 2,347. Without the 4/5 the measured cis-PI
    value is 2,934.
  - In the text layer of the PDF the PS row of Table 1 is shifted. The values above were checked against the
    packing length on that row: p = M/(⟨R²⟩₀ ρ N_A) = 3.948 Å.
- **Test melt (NR fixed-density model, 20 chains × 100 units, 100 ps):**
  - ⟨R²⟩/M: 0.69 walked, 0.69 after the push-off, 0.71 ± 0.10 in the run (Fetters 0.679).
  - The walk is 5–10 % short at n = 4–12 units, where the model then expands the chains: the walk leaves out the
    correlation between consecutive dihedrals.
  - Crossing barrier: two NR CG bonds crossing at their midpoints bring four bead pairs to about 3.2 Å, about
    4 × 10 kT on the fitted pair table. Chains don't pass through each other in these runs.
  - PPA M_e depends on the WCA diameter: 2,310 g/mol at σ = 2 Å, 1,810 at 3 Å and 1,400 at 4 Å (modified coil).
    The bond is 4.5 Å. The test chains are only 3–5 N_e long.

## DPD engine and its χ calibration (2026-12-26)

- **Built:** core/cg/dpd.py, Groot–Warren DPD:
  - ρ = 3, a_ii = 25, γ = 4.5, Groot–Madden springs C = 4, conservative pairs kept between bonded beads;
  - a_ij = a_ii + χ_bead / slope;
  - real-unit mapping: χ_bead = χ v_b/V_ref, r_c = (ρ v_b)^(1/3), chain beads from M;
  - analyses: a slab-coexistence χ (Flory–Huggins, symmetric monomers) and the composition S(q) with its domain
    size.
- **Calibration:** symmetric A/B monomer mixtures, 20 × 8 × 8 r_c (3,840 beads), started in two slabs, 60,000
  steps of 0.04 τ with the second half averaged:

  | Δa | minority φ in each slab | χ from coexistence | χ/Δa |
  |---|---|---|---|
  | 6 | 0.47 (one phase) | – | – |
  | 10 | 0.111 | 2.68 | 0.268 |
  | 15 | 0.016 | 4.23 | 0.282 |

  - Δa = 6 stays mixed, as expected below χ_c = 2 for monomers (χ ≈ 1.7 at the quoted slope).
  - At Δa = 15, χ/Δa is within 1.5 % of the commonly quoted Groot–Warren slope at ρ = 3, 0.286.
  - At Δa = 10 the interfaces are wide for a 20 r_c box: the plateaus are only about 6 r_c long. The value is
    6 % lower.
  - The 0.286 itself is from memory, not yet checked against Groot and Warren 1997: the paper isn't in articles/.

## NR big melt results (2026-12-26)

- **Atomistic NR box (nr3):** 3 replicas at 298 K, 4 ns NPT each, second half. ⟨R²⟩/M 0.43, 0.47 and 0.49
  (mean 0.47). Density 0.8841 ± 0.0012 g/cm³ (measured 0.913 at 298 K).
- **CG melt (fixed-density model, 100 chains × 200 units, 20,000 beads, box 136.6 Å):** 50 ps push-off, then
  2 ns NVT at 298 K, 9,300 s on 3 threads.
  - ⟨R²⟩/M: 0.714 walked, 0.725 after the push-off, 0.748 ± 0.055 in the second ns (Fetters 0.679).
  - Ree²/Rg² 6.06; 6⟨Rg²⟩/M 0.741.
  - ⟨R²(n)⟩/n levels off at about 50 Å² per unit (0.73 Å² mol/g) from n ≈ 12 on.
  - The first and last fifth of the run agree within 2 % for n ≥ 8 (n ≤ 5 shrinks 4–6 % from the walk's values).
- **Primitive paths of the last frame (modified-coil estimator):**

  | WCA σ (Å) | L_pp (Å) | a_pp (Å) | N_e (units) | M_e (g/mol) | Z |
  |---|---|---|---|---|---|
  | 2 | 278 | 36.6 | 29.8 | 2,030 | 6.7 |
  | 3 | 311 | 32.6 | 22.9 | 1,560 | 8.7 |
  | 4 | 352 | 28.9 | 17.5 | 1,190 | 11.4 |

  - Fetters: 2,347 g/mol with the 4/5 factor, 2,934 without; tube diameter 43 Å (calculated).
  - L_pp grows linearly with σ, about 37 Å per Å. M_e is therefore given with σ and not tuned to the measurement.
  - The thinnest chains (σ = 2 Å, under half the 4.5 Å bond) come closest: 14 % below Fetters' value.
- **Short atomistic chains against long CG chains:** inside the 200-unit CG chains, 40-unit sections give
  ⟨R²⟩/M ≈ 0.73. The atomistic 40-unit chains give 0.47. Short whole chains should be only somewhat smaller than
  long-chain sections of the same length.
  - The likely cause: 4 ns at 298 K is far too short for 40-unit chains to relax. They were built at 0.50 and only
    contracted.
  - The CG model's local distributions come from that box. Its long-chain size from the walk (0.75) agrees with
    Fetters, so the local structure carries the right statistics. The atomistic box's whole-chain sizes are not a
    reference.

## PS big melt and the NR/PS χ (2026-12-26)

- **PS 2:1 CG melt**, 64 chains × 400 units (51,200 beads, 166.8 Å box, 0.954 g/cm³), 1 ns: ⟨R²⟩/M 0.341 walked,
  0.353 ± 0.037 in the run's second half (Ree²/Rg² 6.08), against Fetters 1994's 0.434 at 413 K: 19 % compact. The
  internal distances drift little over the run (n ≥ 25 within 5 %), so 1 ns does not relax it. The walk placed 2,475
  beads inside the hard core after 60 draws; the model was fitted on 10-unit oligomers, so its bonded distributions
  may carry short-chain statistics. Open: whether the compact chains come from the walk or from the model.
- **Walk or model (checked 2026-12-26):** 400 walked 30-mers with the fitted model (`ps_fd`) against the
  atomistic PS melt they are measured on (10 atactic chains × 30 units, 450 K, mapped to beads): Rg² 135.7 ± 2.3 Å²
  walked with the hard core, 127.1 without it, 124.0 atomistic. The walk reproduces the atomistic chain size at the
  length the model was fitted on (9 % larger with the hard core), so it is not the cause. The compact long chains
  come from the atomistic model's local statistics (GAFF2 PS, short chains at 450 K) carried to 400 units, or from
  correlations between neighbouring dihedrals that independent draws leave out. Either way the CG PS inherits it;
  results that depend on chain size (C∞, M_e) are labelled 19 % compact against Fetters.
- **PS primitive paths** (modified-coil N_e, ends fixed, backbone subdivided by 2):

  | thickness σ (Å) | L_pp (Å) | a_pp (Å) | M_e (g/mol) | Z |
  |---|---|---|---|---|
  | 2 | 265 | 55.7 | 10,520 | 4.0 |
  | 3 | 276 | 53.6 | 9,560 | 4.4 |
  | 4 | 290 | 51.0 | 8,440 | 4.9 |

  Fetters: 13,309 (4ρRT/5G). The CG model gives M_e 21–37 % low, on chains 19 % too compact.
- **NR/PS χ from solubility parameters at 450 K** (the DPD blend's input; user 2026-12-26: solubility parameters,
  local): atomistic NR (3 replicas, this work, 1.5 ns at 450 K, ρ 0.791 ± 0.001) δ 14.30 MPa^½ (CED 204.6 ± 3.2
  J/cm³); PS (the PS/PnBA example's melt at 450 K, 3 replicas, ρ 0.959 ± 0.003) δ 13.68 (CED 187.3 ± 2.6);
  V_ref 96.7 cm³/mol (geometric mean of the repeat units' volumes): **χ_δ = 0.010 ± 0.005**. Enthalpic only and ≥ 0
  by construction; only at 2σ from zero.

## DPD bonded runs overheated (2026-12-26)

The first NR/PS blend runs (N = 100 and 400, 200,000 steps) sat at T* 2.2–2.8 instead of 1.0, so their
S(q) was discarded. Short tests on the same 24,000-bead box: without bonds T* 1.03 and p 23.9 (Groot and
Warren's 23.7 at ρ 3, a 25); with bonds T* ~2.7 at dt 0.04 and ~2.2 at dt 0.02; with bonds and a 4 r_c
ghost cutoff T* 1.03. A zero-rest-length spring between soft beads stretches past r_c + skin (1.3 r_c) now
and then; on one processor LAMMPS does not stop with "bond atoms missing" but bonds to a far periodic image,
and the spring force heats the run. Bonded DPD inputs now use `comm_modify vel yes cutoff 4.0`, and every
run's mean T* (second half) must be within 5 % of the target or the run is refused. The χ–Δa calibration
used unbonded beads and stands.

### NR/PS DPD blend, rerun at T* 1.03 (2026-12-26)

χ per bead 0.0099 (χ_δ at 450 K, one bead = V_ref 96.7 cm³/mol, r_c 7.84 Å; Δa 0.035), symmetric 50/50, 20³ r_c
box (24,000 beads), 8,000 τ after 200 τ equilibration; T* 1.029 (N 100) and 1.027 (N 400); bond 0.955 r_c.

| N | χN | Rg (r_c) | q (r_c⁻¹) | qRg | S measured | ideal mixing | RPA | χ fitted |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.99 | 4.17 | 0.314 | 1.31 | 16.4 | 15.2 | 21.8 | 0.0024 |
| 100 | | | 0.444 | 1.85 | 13.5 | 10.5 | 13.2 | 0.0109 |
| 400 | 3.98 | 8.22 | 0.314 | 2.58 | 54.0 | 25.5 | 51.8 | 0.0103 |
| 400 | | | 0.444 | 3.65 | 12.1 | 13.9 | 19.2 | −0.0053 |

(S per bead, φ(1−φ)N g_D(q²Rg²) for ideal mixing, 1/S_RPA = 1/S_ideal − 2χ.) The lowest shells hold 6 and
12 wavevectors over 21 correlated frames, so each S is uncertain by tens of percent; within that, the runs follow
RPA, and the N 400 blend's lowest mode is the one place where χ shows clearly (S twice ideal, χ fitted 0.0103 vs
0.0099 set). Neither blend de-mixed, and neither could: in a 20 r_c box the smallest q is 0.314, and RPA puts
1/S > 0 there for N 400 (qRg 2.6). Seeing the N 400 blend separate needs q Rg below about 1.5, a box of
L ≳ 34 r_c (40³, 192,000 beads), and runs of the order of the chain diffusion time (Rg²/D ~ 10⁴–10⁵ τ).

### NR/PS DPD blend, 40³ r_c (2026-12-27)

N 400, χN 3.98, 192,000 beads; τ 0–4,000 here, then 4,000–100,000 τ on 32 cluster cores (job
20261227-015349-a5ecfe, 7.8 h, 249 SU; two earlier submissions were cancelled by the scheduler a second after they
started, an allocation shortfall). T* 1.028. New: `cg-dpd-report` (chain diffusion, S and composition spread
against time).

- **Second half (25 frames):** S at the lowest shell (q 0.157, qRg 1.3, RPA unstable) 139 against ideal 60. Stable
  shells (qRg 1.9–4.0): S 75/59/32/26/24/14/11 against RPA 230/80/48/34/26/18/15; χ_fit 0.0003–0.0086 vs 0.0099
  set.
- **Dynamics:** chain D 8.5 × 10⁻⁴ r_c²/τ, Rg²/D 8.3 × 10⁴ τ; the run spans 1.16 diffusion times. S on the lowest
  shell 50 → 210 and the composition spread over 8³ blocks 0.144 → 0.173 from τ 4,000 to 100,000; local
  fractions 0.02–0.98.
- **Reading:** de-mixing has started where the RPA says it should (the qRg < 1.5 mode), but slowly; the domains have
  not coarsened to the box (two separated phases would give a spread near 0.5). χ from the stable shells is
  uncertain by a factor of about two at this sampling. Following the coarsening needs several more diffusion
  times (each ~250 SU at this speed), so it waits for a new allocation.

## Backmapping (2026-12-26)

- **Built:** `cg-backmap` (core/cg/backmap.py), for linear chains of one or more beads per repeat unit (2026-12-27:
  several beads, PS 2:1).
  - **Topology:** the atomistic chain the model was fitted on, extended to the CG length by repeating an interior
    unit between its own end units; each bonded term belongs to its lowest unit. Extending the 40-unit NR chain to
    40 units gives back all 521 bonds, 960 angles and 994 dihedrals with their types and charges.
  - **Placement:** fragments from the atomistic run's second half, each unit in the frame of its bead and the two
    neighbouring beads; the nearest of (two bond lengths, angle), at random among eight.
  - **Relaxation:** held by springs (10 kcal/mol/Å² on heavy atoms) through a bonded-only minimisation, a soft-core
    switch-on (λ 0 → 1 over 10 ps, 5 ps at 1) and a production minimisation; springs released in three 2 ps NVT
    steps (full, 1/10, 1/100); free NVT, then NPT.
- **Test (the 20 × 100 NR test melt, 26,040 atoms, 6 threads, about 3.5 h):**
  - **Chain size:** ⟨R²⟩/M 0.716 in the CG frame, 0.737 after 100 ps NPT (51 frames); Rg 28.2 → 28.4 Å; per-chain
    Rg ratio spread 3 %.
  - **Bonded terms:** every bond, angle and dihedral type's distribution overlaps the atomistic run's by 0.91 or
    more (lowest: the c2-c3-c3-c2 dihedral).
  - **Density:** 0.888 at the CG density, down to 0.843 when NPT starts (the release leaves the box under tension),
    back to 0.877 after 100 ps and still rising; atomistic run 0.885. A production NPT run follows a backmap.
  - **Bead drift:** first version 6.5 Å rms before NPT, from minimising without springs. A free minimiser mends a
    junction's torsion by swinging the rest of the chain about it. With the springs through every minimisation,
    beads are within 0.27 Å after the bonded minimisation and 0.42 Å after the soft-core stage. The free dynamics
    then move them about 2 Å in the first 10 ps (the release of the placed packing's stress; the atomistic beads
    move 1.1 Å rms in 100 ps). Releasing the springs in steps gave 2.1 Å instead of 2.3. That is small against the
    chain (Rg 28 Å), which is what backmapping keeps.
- **Several beads per unit (2026-12-27, PS 2:1):** a unit is the beads of one mapping match. Its frame comes from
  the backbone beads, and its side beads' positions in that frame join the match features, so a ring lands on its
  phenyl bead and each unit's tacticity follows the CG geometry. PS's backbone dihedrals reach two units ahead (two
  backbone carbons per unit), so the tail copies the source's last span + 1 units. The relaxation runs at the CG
  melt's temperature by default (PS 450 K, above its Tg).
- **PS test (16 × 100 melt of the fixed-density 2:1 model, 25,632 atoms, 450 K, 6 threads, 76 min):** source the
  P(S-co-nBA) example's PS run (10 × 30-mers, 15,000 library fragments).
  - **Chain size:** ⟨R²⟩/M 0.374 → 0.378 Å² mol/g; Rg 25.0 → 25.0 Å; Ree²/Rg² 6.25 → 6.29; per-chain Rg ratio
    spread 1.5 %.
  - **Bonded terms:** every type overlaps the atomistic run's by 0.93 or more (lowest: c3-c3-c3-ca dihedral 0.93,
    hc-c3-hc and ca-c3-hc angles 0.93; ring terms 0.98–0.99).
  - **Density:** 0.945 g/cm³ over the second half of 100 ps NPT, against 0.947 in the atomistic run.
  - **Bead drift:** 3.6 Å rms (2.9 Å in the NR test at 298 K; the PS run is at 450 K).
- **Not done:** the 100 × 200 NR melt (260,000 atoms; about 1.5 days on this PC, or a cluster bundle).

## The Mesoscale window (2026-12-26)

- **Built:** Build › Mesoscale (Coarse-Graining)… (`gui/views/mesoscale.py`), the page §7 put after the command line.
  One window, the eight steps in workflow order (cg-target, cg-ibi, cg-check, cg-saxs, cg-melt, cg-ppa, cg-backmap,
  cg-dpd).
- **Forms from the commands:** each form is made from its command's own parameters (types, defaults, help, required),
  so the window can't drift from the command line. The window shows the command it will run, and Copy puts it on the
  clipboard. Options at their default are left out, so the line reads as someone would type it.
- **Runs:** each step runs as its own process (`tools.module_cmd("molforge.cli")`, so the installed app works the
  same). Hours-long fits leave the window free, the output streams into the log, and Cancel ends the process tree
  (the step's Python and its LAMMPS).
- **Tests:** `tests/test_mesoscale_gui.py` (every step maps to a command; defaults are left out and required values
  enforced; offscreen, the window shows the command, keeps each form's values across steps, and runs a step that
  fails with the error shown).

