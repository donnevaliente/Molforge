# ADR-0053: Si/B exchange by the hybrid route: dioxaborolane metathesis in bond/react networks

**Status:** Accepted 2026-12-22 (⚑ a–e answered). The route was chosen by the user on 2026-12-22: the hybrid (classical `fix
bond/react` networks, with the exchange's temperature dependence from the stage 0 barriers). The choices marked ⚑
are the user's.

## Context

Boronic-ester and siloxane exchange were deferred in Phase 3b because GAFF2 has no boron or silicon types
(docs/phase3b.md). The Si/B plan (docs/si_b_plan.md) then computed the barriers first (stage 0, 2026-11-26,
217 SU), for chemistry 1 only, dioxaborolane metathesis (Röttger et al., *Science* 356, 62 (2017)):

| Pathway | ΔG‡ 500 K (kcal/mol) | Ea (kcal/mol) | A (s⁻¹), TST at 500 K |
|---|---|---|---|
| 1a, direct four-centre metathesis (two steps through a B₂O₂ intermediate) | 20.4 | 15.4 | 6.8 × 10¹⁰ |
| 1b, ring opening by a free alcohol (concerted) | 25.2 | 20.2 | 6.3 × 10¹⁰ |

DLPNO-CCSD(T)//ωB97X-D3, gas-phase methyl/ethyl models, no catalyst, 1 M. Plain reactive MD would see one 1a event
per site every ~4 µs at 600 K, so route M (a machine-learned potential seeing the events) needs enhanced sampling;
the hybrid is what remains at a cost this allocation can carry.

What MolForge already has (Phase 3b, ADR-0021): exchange as a `fix bond/react` reaction (`ReactionDef.kind ==
"exchange"`) with templates from typed, charged model compounds; a probability per attempt with Arrhenius scaling
from an activation energy (`ExchangeSettings.Ea_kJ_mol`, `Ea_source`, `T_ref`); every rate labelled an accelerated
simulation rate; conservation checks; topological relaxation (KWW) and stress relaxation from dynamic-bond dumps.
Today `Ea` comes from rheology; here it would come from the stage 0 QM.

What is missing:

1. **Parameters for boron.** GAFF2 refuses B and Si. Checked today on 2-methyl-1,3,2-dioxaborolane (CB1OCCO1):
   - UFF and DREIDING (both built, ADR-0043) type it with no issues;
   - LigParGen/BOSS types it only by estimating 22 terms (every term with B: OPLS-AA has none), which MolForge
     treats as unsourced (opt-in, labelled);
   - silicon (Me₃SiOMe, hexamethyldisiloxane) types fully in UFF, DREIDING and LigParGen/BOSS (OPLS-AA's own Si
     entries).
2. **A dioxaborolane network**: a polymer with pendant dioxaborolanes and a bis-dioxaborolane crosslinker, as Röttger
   et al.; MolForge's builders make the chains (copolymer builder, ADR-0041) but not this crosslinking step yet.
3. **The exchange reaction** for 1a (and optionally 1b) as templates, checked like the 3b mechanisms.
4. **Ea from QM** with its source recorded, and the time-scale mapping saying what the run does and does not show.

## Decision (proposed)

1. **Scope: dioxaborolane only (chemistry 1).** It is the only one with barriers. Silyl ethers (2) and siloxanes (3)
   need their stage 0 bundles first (~264 and ~789 SU), which go on the list of runs for the new allocation.
2. **Force field (⚑ a).** Three ways, recommended first:
   - **GAFF2 + fitted boron terms.** The network stays GAFF2/RESP like every other MolForge network (the polymer,
     the crosslinker's carbons and oxygens untouched). New types for the trigonal boron (`b3`) only; its bonds,
     angles and torsions (B–C, B–O, O–B–O, C–B–O, the ring and B–O–C–C torsions) fitted to a QM Hessian and torsion
     scans of the model compounds by the existing Fit Term machinery (Phase 3c); its LJ from UFF (Rappé et al., *J. Am. Chem.
     Soc.* 114, 10024 (1992); DREIDING's is the alternative), labelled as borrowed; charges by RESP
     (HF/6-31G* covers B). The QM is small (12–25 atoms): ωB97X-D3/def2-TZVP Hessians and scans can run **here with
     ORCA** in a few hours, no SUs; or on the cluster (~10–15 fit bundles, ~160–250 SU).

     *As built (⚑ a: QM on the cluster):* two bundles, not 10–15, about 16 SU each: the ring model
     2-phenyl-4-methyl-1,3,2-dioxaborolane (optimisation + Hessian, then a 24-point Ph–B scan) and the open model
     dimethyl phenylboronate (a B–O scan). The level is the Fit Term bundles' own (B3LYP-D3(BJ)/def2-TZVP, the level
     of every accepted Phase 3c fit), not ωB97X-D3, so the boron terms match the rest of the fitted terms;
     `--level` changes it. `molforge boron-fit-import` then: Modified Seminario bonds and angles (Allen et al.,
     *J. Chem. Theory Comput.* 14, 5487 (2018)) taken through the same analysis of the MM Hessian and scaled until
     the two agree (the method's bias at two-connected atoms, up to 2.7× for b3–os–c3 on its own, cancels); r0/θ0
     shifted until the MM minimum has QM's geometry; the b3 improper scaled to the boron's out-of-plane curvature;
     Ph–B and B–O torsions from the scans; then the ring check (`hessian.check`). Tested on MM-made "QM": every
     bond and angle back within 2 %, the improper within 6 %, the Ph–B torsion exact, ring check passed. The one B–O
     scan fixes only the sum of the c3–os–b3–ca and c3–os–b3–os terms; the fit shares it equally (recorded in the
     set's notes). `boron-fit-accept` puts the set into `structures/fits/boron/b3.json`.
   - **UFF or DREIDING for the whole network.** Available now, all elements, published; but generic force fields
     are poor for the organic part (density, Tg), so the polymer would be less accurate than MolForge's GAFF2
     networks.
   - **OPLS-AA via LigParGen with BOSS-estimated boron terms**, labelled as estimated. Quick, but the B terms have
     no source.
3. **Network (⚑ b).** The validation system is Röttger et al. 2017: poly(methyl methacrylate) (or polystyrene) with
   pendant dioxaborolanes, crosslinked by a bis-dioxaborolane. MolForge builds the random copolymer of MMA and the
   dioxaborolane monomer with the copolymer builder, adds the crosslinker, and forms the crosslinks by the same
   metathesis reaction run once as a cure (an exchange between a pendant group and the crosslinker's ring), to the
   paper's crosslinker fraction. Size about 10,000–20,000 atoms, as the 3b networks.
4. **Exchange reaction.** 1a as a `kind="exchange"` ReactionDef: one B–O bond of each ring breaks and the partners
   swap, through templates from the typed model compounds; degenerate (product = reactant up to labels), so every
   count is conserved, as the 3b checks require. 1b (needs free diol or alcohol in the network) as an option, off by
   default.
   *As built (2026-12-23):* `DIOXABOROLANE_METATHESIS` swaps the whole diol between two borons in one step (all four
   B–O bonds), the net result of stage 0's two four-centre steps; initiators B and B within 4.3 Å (stage 0's
   reactant complexes: B···B 3.3–4.25 Å). The cure is the same swap, `DIOXABOROLANE_CURE`, between a pendant group
   and a crosslinker end only. Its matching region reaches five bonds (a per-reaction `region_depth`), out to the
   crosslinker's second boron, so the released 2-phenyl-4-methyl-1,3,2-dioxaborolane neither swaps with pendant
   groups nor takes a crosslink back. A first test at the usual three bonds let it do both (13 swaps, 3 net).
   `DIOXABOROLANE_CURE_2` is the crosslinker's second end once the first has reacted. The released molecules are
   removed after the cure, as the paper distils them out (byproducts are now compared by bond graph, since a
   network written back by LAMMPS has no bond orders). Recipe: `recipes.dioxaborolane_metathesis()`; the exchanges
   are crosslink–pendant, crosslink–crosslink and pendant–pendant. Chains are prebuilt with the copolymer builder
   (MMA and the pendant monomer, 117 + 36 units: Mn 22.1 kg/mol, 23.5 mol %); `recipes.network_ff_with` puts
   them into the network's type set and `recipes.cure_box` cures a box packed and compressed elsewhere. In LAMMPS
   the two cure templates look alike (the state of the crosslinker's other end lies eight bonds out), so which of
   the two a crosslink is counted under is arbitrary; the total is right. Tested on four 8-unit chains with four
   crosslinkers: 7 crosslinks, the 7 released molecules removed, three chains joined into one network. parmchk2 now
   sees a large structure as one fragment per local environment (`gaff.parmchk_atoms`; identical terms, 3 s instead
   of over 10 min for the 1,269-atom type set), so 3,300-atom chains can be typed.
   *The V1 network (2026-12-23):* `react/dioxaborolane.py` builds it (chains, crosslinkers, the dilute packed box,
   Mn and wt % reported) and `molforge dioxaborolane-network` exports the cure as one bundle: NPT at 1 atm and 500 K
   to compress the dilute box (`CureSettings.equil_npt`), then the cure; `import-cure` reads it back with the chains'
   type set (`recipe.json` records the box as prebuilt). Exchange settings come from `dioxaborolane.exchange_settings`
   (Ea 15.9 kJ/mol with its source).
5. **Rates.** As for every 3b mechanism: a probability per attempt at `T_ref`, scaled with temperature by Ea
   (⚑ d: the measured 15.9 kJ/mol; first proposed: stage 0's 64.4 kJ/mol), `Ea_source` naming it. Every result
   keeps the accelerated-rate label. Added: the TST rate at each temperature (A exp(−Ea/RT): 1a at 450 K ≈ 2 × 10³ s⁻¹
   per reactive pair) beside the simulated rate, so the acceleration factor is stated.
6. **What is measured.** Conservation; the exchanged fraction and topological relaxation (KWW) at 400–480 K; stress
   relaxation as for the 3b protocols; the Arrhenius slope of the simulated rates recovering the input Ea (a check
   of the machinery, not a prediction).
7. **Validation (⚑ c).** Against Röttger et al. 2017: the small-molecule metathesis kinetics they report and the
   network's stress-relaxation activation energy. Their numbers are needed (the paper and its SI in `articles/`).
   The comparison is qualitative for times (the simulation is accelerated) and quantitative only for Ea and for
   conservation. QM Ea against the measured Ea is itself a result: gas-phase uncatalysed 1a against a polymer melt.

## From the paper (2026-12-22, Röttger et al. 2017 and its SI, in `articles/`)

- **Chemistry: aryl boronic esters.** Pendant monomer 3b: 5,6-dioxaborolanehexyl methacrylate, a methacrylate whose
  side chain ends in a 2-phenyl-1,3,2-dioxaborolane ring through (CH₂)₄ at ring carbon 4. Crosslinker 4:
  2,2'-(1,4-phenylene)bis(4-methyl-1,3,2-dioxaborolane). Crosslinking is metathesis of the crosslinker with pendant
  rings, releasing a free phenyl dioxaborolane (the
  phenyl ring with the crosslinker's propanediol; the SI calls it B1-D2), which is distilled off. So the boron terms needed are aryl ones: b3-ca, b3-os, ca-b3-os, os-b3-os,
  b3-ca-ca, b3-os-c3, the torsions ca-ca-b3-os, c3-os-b3-ca, c3-os-b3-os, and the b3 improper.
- **Model compounds for the fits:** 2-phenyl-4-methyl-1,3,2-dioxaborolane (Hessian; Ph–B rotation scan) and
  dimethyl phenylboronate PhB(OMe)₂ (B–O rotation scan; its ring-free c3-os-b3-ca and c3-os-b3-os).
- **PMMA V1 (Table S3):** Mn 22 kg/mol (Mw 26, Đ 1.18), MMA : dioxaborolane monomer 3.3 : 1, crosslinker 2.2 wt%
  (220 mg per 10 g of polymer). Per chain about 117 MMA and 36 pendant rings; 0.055 crosslinker per pendant ring,
  so about 2 crosslinkers per chain and 11 % of the pendant rings crosslinked.
- **Measured activation energies:**

  | What | Ea (kJ/mol) | Where |
  |---|---|---|
  | small-molecule metathesis B1-D2 + B2-D1, bulk, 60/85/150 °C, second-order fit | 15.9 ± 0.45 | Fig. 1D, fig. S6 |
  | PMMA V1 viscosity from creep | 76.7 ± 5.5 | fig. S19 |
  | PMMA V1 stress relaxation: viscosity / relaxation time | 62.3 ± 1 / 43.2 ± 3.8 | fig. S20 |

- **Against stage 0:** 1a's Ea from the reactant complex is 64.4 kJ/mol; from separated reactants (the basis of a
  second-order rate) ΔG‡ 30.9 / 32.9 / 36.9 kcal/mol at 450 / 500 / 600 K gives ΔH‡ ≈ 12.9 kcal/mol and Ea =
  ΔH‡ + RT ≈ 13.8 kcal/mol ≈ 58 kJ/mol. Both are about 4 times the measured 15.9 kJ/mol. The gas-phase, uncatalysed
  direct path of the methyl/ethyl models does not explain the measured kinetics; the paper itself leaves open a
  direct process or transesterification with undetectable diol traces.

## Consequences

- Boron joins GAFF2 networks through one fitted type, with its LJ borrowed and labelled; silicon waits for its own
  stage 0 and the same approach (or OPLS-AA's Si entries, which are sourced).
- The vitrimer protocols (3b.5) gain a dioxaborolane mechanism; no new engine.
- The QM fits are the main cost: none if run here.

## Part 3 (2026-12-24): exchange on the prebuilt network, replica networks

- A network cured from a box made outside a recipe keeps the recipe (for its exchange reactions) and the builder's
  inputs (`builder_record`) in its rebuild spec (`prebuilt_spec`). Exchange holds type their templates with the
  network's own type set (`network_ff_with`), and replica networks are built again by the same builder with the
  sequence, packing and cure seeds + k − 1 (`molforge dioxaborolane-network --replica K`, or the Replica networks card).
- One reaction that is several exchanges (crosslink–pendant, crosslink–crosslink, pendant–pendant) gets distinct
  template names (`metathesis~k`), so each has its own LAMMPS molecule IDs, and its seed molecules come from the
  exchange each template came from.
- Check on a small V1 network (2 chains, `workspace/v1_exchange_check`): build → cure → import → exchange hold at
  480 K, 20 ps: 254 events, topology conserved, exchanged fraction 0.000. The bond dump shows swapped pairs swapping
  back at the next reaction check (32 → 24 → 32 bonds kept against frame 0): just-exchanged rings are still in
  contact. The event count overstates exchange; the exchanged fraction and stress relaxation are the measures, and
  holds must be long enough (ns) for partners to separate. Recorded in manual §6.7.

## V1 cure bundle (2026-12-25)

- The first V1 cure bundle (20261225-030448-42f86a) stopped at its first minimisation on the cluster ("Bond atom
  missing in image check"). Its box (133 Å, packed by Packmol at 0.127 g/cm³) had 111 bonds of 3–46 Å in all eight
  chains: single atoms flung 20–46 Å from all their neighbours. Cause: the 153-unit chains are embedded in 10-unit
  segments, and the joins can leave atoms almost on top of each other (hydrogens 0.18 Å apart; 39 non-bonded pairs
  under 1 Å on chain 1). The MMFF pass over the whole chain (RDKit, no step limit) then flung them. Without that
  pass chain 1 has no bond over 1.67 Å and passes the tangle check. The build had started before the stretched-bond
  check was added (2026-12-24 20:32), so nothing refused it.
- Fixes: the MMFF pass over a joined chain is undone when it stretches bonds (`copolymer._relax_joined`, with a
  note; it was undone on all eight V1 chains); and `dioxaborolane-network` places the chains whole at melt density
  and pushes them apart (`--packing auto|melt|packmol`, `--melt-density 0.8`, as for `polymer`/`copolymer`), which
  also clears the overlaps the joins leave.
- New bundle 20261225-221600-6f8e6f: 26,777 atoms in a 72.2 Å box at 0.80 g/cm³, longest bond 1.69 Å, closest
  non-bonded pair 1.50 Å after the push-off, no bond through a ring. Checked here: the job's minimisation (energy
  154,596 → 94,621 kcal/mol, max force 903 → 11 kcal/mol/Å) and 5 ps of its NPT at 500 K (no error, 0.80 → 0.86
  g/cm³ and still compressing). Earlier copolymer boxes (P(S-co-nBA), 30-unit chains) have no bond over 2.6 Å.

## V1 exchange pilots and the contact condition (2026-12-27)

- The three exchange speed pilots (8/16/32 cores, 640 K, probability 1) blew up in the exchange stage: 8,132 swaps
  in 50 ps, 638 → 760 K, pressure ~5×10⁵ atm, 82 of 598 B–O bonds over 2.5 Å (up to 5.1 Å); on 16 and 32 cores
  LAMMPS lost bonds across processors. The one-step template (all four B–O bonds) fired on B…B ≤ 4.3 Å with no
  condition on the oxygens, so new bonds started up to ~3.5 Å past their 1.37 Å length; at probability 1 every 10
  steps, the same two rings, still in contact, swapped back before the 100-step stabilisation relaxed them. The small
  check of Part 3 (0.2 g/cm³) had seen the swap-back but not the strain. The cure was unaffected (24 events).
- Fix (user, 2026-12-27): a **contact condition**: each boron within 3.65 Å of an oxygen of the other ring, the largest
  B…O(other ring) of stage 0's 1a reactant complexes (2.95–3.65 Å; IRC ends, `workspace/si_b_stage0`), as
  `ReactionDef.contact_any` (a group holds when any of its distances does; written with `||` and `&&` in the map file,
  as fix bond/react allows since 22Dec2022); and a **re-fire guard** (`refire_guard`): the probability per attempt
  must not exceed nevery / (10 × stabilize_steps) = 0.01, so a site in contact fires about once per ps at most (the
  factor 10 is MolForge's choice). Exports, pilots and the exchange writers refuse more. The cure templates keep the
  settings they ran with. Speed pilots now run at the production probability (they had run at 1).
- Local check (20 ps at 640 K, probability 0.01, from the pilot's equilibrated box; `workspace/v1_refire_test`):
  632–646 K, pressure within ±1,500 atm, 21 swaps (84 B–O partner changes against the start, rising steadily); at the
  end only the last swap's four bonds were long (≤ 3.26 Å, still in their stabilisation window), all earlier ones
  relaxed below 1.6 Å.
- Re-pilot at 16 cores (20261227-152943-7b4ae9, 5.75 SU): 636–647 K, pressure within ±900 atm, B–O ≤ 1.52 Å at the
  end, ~39 swaps in 50 ps; exchange 6.26 ns/day (MD 8.6). 560 K (prob 0.0065, _2027) and 640 K (0.01, _2026) exported
  and submitted.
- The other one-step exchanges (disulfide, thiol–disulfide, transesterification, transimination, imine metathesis,
  transcarbamoylation, vinylogous urethane) had never run a real exchange hold; their triggers also let new bonds start
  ~2 Å stretched (disulfide S…S 4.12 Å against a 2.10 Å bond). User (2026-12-27): **guard all, test on first use**:
  every reaction of kind "exchange" is re-fire-guarded (≤ 0.01; Diels–Alder and cures are not), the default prob is
  0.01, and the nine disulfide example bundles of 2026-11-29 (prob 1, never submitted) are withdrawn with that reason.
  Before a chemistry's first real hold, a 20 ps local check like the V1 one.

## V1 exchange holds (2026-12-27)

640 K job (20261227-163831) crashed at 433 ps of 1 ns: stable until then (635–647 K, 160 swaps), then one swap threw out the H of a ring carbon next to the reacting boron (C–H bond lost across processors, 'Bond atoms missing'); no checkpoint (1 ns interval); about 55 SU. Interim rates: 3.03 partner changes per bond per ns at 640 K (0.43 ns), 1.76 at 560 K (0.76 ns, still running); neither reaches 5 per bond in 1 ns. User (2026-12-27) chose: rerun 640 K here (0 SU) from the job's eq.data, same settings, checkpoints every 0.1 ns, a crash continued from the newest checkpoint with new seeds (workspace/pmma_v1/local_x640, attempts.json).

User (2026-12-27) after the 640 K crash: exchange holds checkpoint at least every 0.1 ns, and a job with one carries retry.sh: after a lost-bond or lost-atom stop the job continues the hold from the newest checkpoint with exchange seeds +1000 per retry, up to 3 times (wall time includes them, SUs projected without); other errors stop as before; retries are listed in .molforge_retries and in the exchange-rate note. Manual §7 (Checkpoints). Bundles exported before this (the 560 K job) have neither.

560 K job (20261227-163747) also crashed, at 836 ps of 1 ns after 257 swaps (79.1 SU on _2027; the 640 K job 54.5 SU on _2026): a methyl H lost, its carbon with no boron within 8 bonds. Rate over the 0.84 ns: 1.79 partner changes per bond per ns. User (2026-12-27): use the 0.84 ns as it is, labelled as stopped at 836 ps; Arrhenius fit when the local 640 K rerun finishes.

640 K local rerun (2026-12-28, 0 SU, imported into job 20261227-163831 with `molforge import-results --from`): the full 1 ns hold from the job's eq.data; one lost-bond stop at 290 ps ('Bond atoms 13094 13100 missing'), continued from the 200 ps checkpoint with exchange seeds +1000 (recorded in .molforge_retries; the continuation's dumps replace the stopped run's from step 200000). Results (MolForge exchange-rate analysis): 640 K 3.07 partner changes per bond per ns (prob 0.01), KWW tau 392 +- 3 ps, beta 0.70, 14 % of the original partnerships intact at 1 ns; 560 K 1.79 per ns (prob 0.0065, 0.83 ns, labelled stopped at 836 ps), tau 844 +- 18 ps, beta 0.51, 36 % intact. Neither reaches 5 changes per bond (640 K needs ~0.63 ns more, 560 K ~1.97 ns). Two-point Arrhenius: Ea 20.2 kJ/mol, no error estimate (the 600 K run is on the new-allocation list); 15.9 of it is the measured Ea put in through the probability, so about 4 kJ/mol comes from how often B-O pairs meet. Conservation at 640 K passes (same atoms, bonds per type, 598 dynamic bonds, net charge 0, 86 % exchanged), but the network split from 3 to 4 molecules: the largest piece fell from 99.7 % to 62 % of the atoms. Metathesis keeps the crosslink count, not the connectivity; with 16 crosslinkers in 8 chains a cut set can open. Reported as a finding, not a failure.

## Answered

- ⚑ a (2026-12-22): **GAFF2 + fitted boron terms, the QM on the cluster** (Fit Term bundles, ~160–250 SU on
  the current allocation; the user submits).
- ⚑ b (2026-12-22): **Röttger et al. 2017's PMMA system.**
- ⚑ c (2026-12-22): the paper and SI are in `articles/` (findings above).
- ⚑ d (2026-12-22): **the rates use the measured Ea, 15.9 ± 0.45 kJ/mol** (Röttger fig. S6, `Ea_source` naming it),
  not stage 0's. The QM Ea (64.4 kJ/mol from the complex, ~58 from separated reactants) is reported beside it as a
  stage 0 finding: the gas-phase direct path of the small models does not reproduce the measured kinetics. Over
  400–480 K the accelerated rate rises 2.2× with 15.9 kJ/mol (25× with 64.4). (The question as first put to the user
  said 1.3× and 3×, an arithmetic error corrected in the reply.)
- ⚑ e (2026-12-22): **PMMA V1 at full length: 8 chains** of Mn 22 kg/mol (about 117 MMA + 36 pendant rings each,
  ~3,300 atoms) and 16 crosslinkers (2.2 wt%), about 27,000 atoms.
- The boron set (2026-12-24): **accepted with its failed ring check labelled.** The two bundles (fit-boron-ring,
  fit-boron-open) came back; the first import ran away (O-B-O θ0 to 146.9°, B-O torsions of ±40 kcal/mol that
  cancel), fixed by capping r0/θ0 shifts at 0.03 Å / 5° from QM and truncating near-coincident columns in the B-O
  split (rcond 1e-3). The result matches the QM ring geometry (bonds within 0.026 Å, angles within 2.8°), Ph-B
  RMSE 0.06 and B-O RMSE 1.0 kcal/mol; it fails on ring modes (60→74 cm⁻¹, four modes 15–17 % low, traced to GAFF2's
  ring C-O/C-C terms), the calibration ends at 0.017 (criterion 0.01), and b3-os-c3, ca-b3-os, os-b3-os sit at the
  5° cap. The user chose to accept it, as for the cellulose ring (GAFF2 k kept); it ships built in (accepted QM
  fits ship built in, 2026-12-02) with the failures in its `validation` record and in every typing's issues.

## Questions for the user

- ⚑ a: the force-field route for boron (GAFF2 + fitted B terms recommended; QM here or on the cluster).
- ⚑ b: the network: Röttger's PMMA-based system, or another dioxaborolane vitrimer you want to model.
- ⚑ c: put Röttger et al., *Science* 356, 62 (2017), with its supplementary materials, in `articles/`.
