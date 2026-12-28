# ADR-0046: Periodic charges from CP2K

**Status:** Accepted 2026-12-13 with the recommended options (*Answers*, at the end). Proposed 2026-12-13. Roadmap 8.9 (`docs/roadmap.md`), after ADR-0045: the user's direction (2026-12-13)
is that CP2K in MolForge serves the MD work, and its first job is the charges ORCA can't give, those of periodic
materials. Quantum ESPRESSO was removed the same day (MolForge is an MD tool; it would repeat CP2K).

## Context

**Where MolForge's charges for periodic materials come from today:**

| Material | Charges now | Source |
|---|---|---|
| Cellulose Iβ | RESP (HF/6-31G\*) of a capped cellotetraose cut from one chain, two middle residues equivalenced | ADR-0032 |
| Graphite, graphene, nanotubes | zero on every sheet carbon | ADR-0037 |
| Oxidised graphite (OH, COOH, epoxide) | RESP (HF/6-31G\*) of each group on coronene, with an H para to it to close the shell | ADR-0037 |
| Silica, minerals | INTERFACE FF's published charges | ADR-0030 |

Every one of these is a molecule or a model standing in for the solid. Each was a reasonable choice, but none has
been checked against the electrostatic potential of the real periodic material: the hydrogen-bond network of the
crystal, the neighbouring chains, the delocalised sheet around an oxidised group.

**What CP2K offers** (CP2K 2022.1 input reference, `FORCE_EVAL/PROPERTIES/RESP`; the cluster has the native build,
ADR-0045):
- **Periodic RESP:** a fit of atomic charges to the electrostatic potential of the periodic cell, chosen
  automatically when the cell and the Poisson solver are periodic (Golze, Hutter and Iannuzzi, *Phys. Chem. Chem.
  Phys.* 2015, 17, 14307, implemented for CP2K's Gaussian and plane waves method).
- **REPEAT** (`USE_REPEAT_METHOD`): a periodic potential has no fixed zero, so the fit is to the potential's
  deviation from its mean (Campañá, Mussard and Woo, *J. Chem. Theory Comput.* 2009, 5, 2866). The manual says that
  with `INTEGER_TOTAL_CHARGE` and `SPHERE_SAMPLING` the results are "very similar to the REPEAT charges" of that
  paper. Switching it on switches off the restraint of heavy atoms to zero.
- **Where the potential is sampled:** `SPHERE_SAMPLING` for structures without a surface (molecular crystals, MOFs),
  in a shell around each atom; `SLAB_SAMPLING` for a slab, in a band above the atoms of the first surface layer
  (`RANGE`, `SURF_DIRECTION`, `ATOM_LIST`).
- **Constraints and restraints:** linear constraints on sums of charges (`CONSTRAINT`, with `EQUAL_CHARGES` for
  equivalent atoms) and harmonic restraints (`RESTRAINT`). RESP's hyperbolic restraint is not there: the manual
  says "All restraints are harmonic".
- **Cost:** small. The 84-atom cellulose Iβ cell's single point took 49 s on 16 cores (ADR-0045).

**The problem to decide first: level of theory.** GAFF2's charges are RESP at HF/6-31G\* on the isolated molecule.
That level over-polarises on purpose, standing in for the polarisation of the condensed phase, and GAFF2's other
terms were fitted alongside charges made that way. CP2K's periodic charges would be at PBE with a Gaussian basis.
A PBE charge set differs from an HF/6-31G\* one for reasons that have nothing to do with the crystal, typically
being less polar. Mixing the two in one box, or putting PBE charges on a surface next to an HF/6-31G\* resin,
changes the convention partway through the system.

## Decision (proposed)

### 1. What the periodic charges are for (⚑ a)

**Recommended: a check, with the level of theory held fixed; used as charges only where no molecule stands in.**
- **The check:** CP2K fits PBE charges twice, on the periodic material and on MolForge's own fragment model
  (the cellotetraose, the coronene model) at the same level, isolated. The difference is the effect of the real
  solid, separate from the change of level. MolForge reports it per atom type: the largest and the RMS shift.
  Shifts well above the scatter of RESP itself (about 0.05 e) would say the fragment model misses something.
- **As charges:** only for materials with no molecular stand-in (graphite sheets, which are now zero; an
  inorganic surface without INTERFACE FF charges). Labelled with the level, the method and the cell; never the
  default without your choice; and with a warning when they share a box with HF/6-31G\* charges.

The other options: use the periodic PBE charges directly for everything they cover (one level throughout a pure
material, but not GAFF2's convention); or a scaled set, which would need a published scaling rule for this
purpose that I haven't found.

### 2. The fit (⚑ b)

**Recommended:**
- REPEAT, with `INTEGER_TOTAL_CHARGE`;
- `SPHERE_SAMPLING` for a bulk crystal, `SLAB_SAMPLING` for a slab (the outer layer's atoms, 3–5 Å above it,
  the manual's example range);
- equal charges for atoms that the crystal's symmetry or the residue makes equivalent (the cellulose chains'
  residues, as the fragment fit does), and the total of each residue or unit constrained where the model needs a
  neutral unit;
- the same structure as the MD uses: the cell the lattice check settled to, or the slab MolForge cut, with the
  hydrogens optimised at fixed cell first (the CIF's X-ray hydrogens sit 0.97–0.98 Å from carbon; ADR-0045).

A single point at the default PBE-D3(BJ), DZVP-MOLOPT-SR-GTH settings of ADR-0045, so every number already
checked there (k-points, cut-off) carries over. One more check: the fitted charges' potential against CP2K's on
the sampling points (the RMS error), reported with the charges.

### 3. First systems (⚑ c)

**Recommended, in order:**
1. **A published case**, to show MolForge's inputs reproduce periodic charges someone else reported with this
   method. Campañá et al. 2009 report REPEAT charges for periodic structures; I'd need the paper (or another with
   tabulated periodic RESP/REPEAT charges you prefer) to pick the case and its numbers.
2. **Cellulose Iβ**, against the cellotetraose fragment (the check of §1).
3. **Oxidised graphite**, against the coronene models of OH, COOH and epoxide (§1), and pristine graphite, to see
   whether zero on the sheet carbons holds up.

Each is a CP2K bundle as in ADR-0045: `submit-bundle`, `jobs --bundles`, `fetch`, on the lab's newer allocation, SUs shown
before export. Expected cost: a few SUs each.

### 4. Where the results go (⚑ d)

**Recommended:** into the prepared surface file (`system/surfaces/*.json`) as a second, labelled charge set beside
the current one, with the check's numbers. Build Interface and the cure use the current set unless you choose the
periodic one. Nothing changes silently.

## Consequences

- MolForge gets a way to test its fragment charges against the solid they stand for, and charges for materials
  that have none now.
- The work is small on the cluster and stays inside MD's needs: it adds no new code beyond CP2K, and the output is
  charges and a check.
- What it can't settle: whether PBE or HF/6-31G\* charges give the better MD for a given property. That's a
  question for the MD results (densities, adhesion), not for the fit.

## Answers (2026-12-13)

- **a:** a check, with the level held fixed (periodic and fragment fitted at PBE), and charges only where no
  fragment model exists, labelled, never the default without the user's choice.
- **b:** REPEAT with integer total charge; sphere sampling for bulk crystals, slab sampling for slabs; equivalent
  atoms equal, neutral units where the model needs them; the MD's own cell with hydrogens optimised first; the
  ADR-0045 settings; the RMS fit error reported.
- **c:** a published periodic REPEAT/RESP case first (the paper in `articles/`), then cellulose Iβ against the
  cellotetraose, then oxidised and pristine graphite against the coronene models.
- **d:** a second, labelled charge set in the prepared surface file beside the current one, with the check's
  numbers; the current set stays in use unless the user chooses the periodic one.

## Validation against Campañá 2009 (2026-12-13, first runs)

`dft-bundle --task charges`, PBE without D3, GTH-PBE pseudopotentials, REPEAT, fit points outside the UFF radii.
Sodalite is the IZA framework (a = 8.965 Å, the paper's cell; the paper gives no coordinates). The molecules are
ASE's geometries in 20 Å boxes (the paper used PBE/6-31G(d,p) geometries).

| System, settings | MolForge | Paper (REPEAT) |
|---|---|---|
| sodalite, DZVP-MOLOPT-SR, 400 Ry, stride 2, Γ | Si +1.491, O −0.745 | Si +1.355 CPMD, +1.389 VASP, +1.151 SIESTA |
| the same, 4×4×4 k-points | Si +1.493 | |
| the same, stride 1 (496 000 points) | Si +1.486 | |
| the same, 800 Ry | Si +1.489 | |
| sodalite, TZV2P-MOLOPT | Si +1.438, O −0.719 | |
| water, DZVP-MOLOPT-SR | O −0.648, H +0.324 | O −0.661, H +0.330 |
| ammonia, DZVP-MOLOPT-SR | N −0.887, H +0.296 | N −0.814, H +0.271 |
| ammonia, TZV2P-MOLOPT | N −0.916, H +0.305 | |

Fit points, grid cut-off and k-points change sodalite's charges by under 0.01 e; the basis set by 0.05 e. With
TZV2P, Si is 0.05 e above VASP and 0.08 e above CPMD, inside the 0.24 e spread between the paper's three codes.
Water agrees to 0.013 e. Ammonia moves away from the paper with the larger basis, so its 0.07–0.10 e difference
is likely the geometry; a PBE relaxation followed by the fit tests that. The RRMS values (sodalite 0.008–0.010)
are not comparable with the paper's 0.066: CP2K normalises over its own fit points and potential.

Ammonia relaxed at PBE/TZV2P in its box (N–H 1.021 Å, H–N–H 106.4°), then fitted with TZV2P: N −0.913, H +0.304,
the same as on ASE's geometry (−0.916). The geometry is not the cause. Ammonia stays 0.10 e more polar than the
paper's REPEAT value (−0.814), inside the spread of the paper's own ESP methods for it (CHELPG −0.956, RESP
−0.752); the cause is not found. Summary of the published case: water 0.013 e; sodalite 0.05–0.08 e from the two
codes nearest CP2K's (inside the 0.24 e spread between the paper's three); ammonia 0.10 e.

## Cellulose Iβ against the cellotetraose (2026-12-14 to 12-16)

PBE-D3(BJ)/TZV2P, REPEAT, sphere sampling at stride 2. The crystal is the relaxed cell (84 atoms, 2×2×2
k-points); the cellotetraose is cut from it, in an 18 × 23 × 37 Å box (Γ).

- **No equivalence constraints (the first two jobs).** This departed from §2, and the comparison was meaningless.
  The same atom name differed by up to 0.32 e (C5) between the crystal's four residues.
- **Equivalent atoms equal.**
  - Crystal fits, RRMS 0.010 and 0.013: one with all four residues equal, as the MD model is; one with only the
    residues the 2₁ screw makes equivalent equal (origin chain 0/1, centre chain 2/3).
  - Cellotetraose fit, RRMS 0.048, with its two middle residues equal.
  - Crystal against fragment: 0.16 e RMS per atom, up to 0.43 e (C4).
  - Origin chain against centre chain: up to 0.29 e (C3), which is too large to be physical.
- **Cause.**
  - In a dense crystal, the points outside every UFF radius lie only in the small voids: 11,574 points, against
    3.5 million around the cellotetraose. The potential there does not determine the buried ring atoms' charges.
  - The hydroxyl groups are the best determined. O+H is −0.14 to −0.19 e in the crystal, −0.23 to −0.25 in the
    fragment and −0.18 to −0.25 in GAFF2.
  - A per-atom shift is not a usable check of a fragment's charges in a dense molecular crystal.
- **Decided (user, 2026-12-16): score charge sets on the potential instead of comparing atoms.**
  - The charges job writes CP2K's Hartree potential (`V_HARTREE_CUBE`). `molforge dft-score` picks the points CP2K
    fits to and builds the potential of any charge set as CP2K's periodic RESP does: Gaussian charges, WIDTH
    11.249 Å⁻², no G = 0 term. It reports each set's RRMS with the best constant offset (REPEAT).
  - The source read for this is CP2K 2022.1 `qs_resp.F`, `print_pot_from_resp_charges`. MolForge implements the
    rule from that description and copies no code.
  - CP2K's own fit is always scored first. Its RRMS must match the one CP2K printed, or the scores are not used.
  - The question becomes how close GAFF2's charges, or the fragment's PBE charges, come to the best possible fit
    of the crystal's potential. That is well posed where the per-atom comparison is not.
- **Consequence for the gap-filler use (§1).** For a dense material, periodic charges are reliable only for atoms
  that symmetry fixes (sodalite) or that the sampled voids see. Buried atoms need constraints or a restraint, and
  the label says so.

### Scores on the potential (2026-12-16)

`molforge dft-score` on the two jobs that wrote their potential. MolForge picks CP2K's own points (crystal 11,574
of 11,574; cellotetraose 3,494,979 against 3,494,950, the difference on the radius boundary). For CP2K's fit it
reproduces CP2K's RRMS: 0.0127 against 0.0127, and 0.0476 against 0.0477. "vs none" is a set's RMS over the RMS
with no charges at all, the share of the charge-dependent potential left unexplained. RRMS alone hides it: it
divides by the whole potential, which in the crystal's voids sits about −6.6 V from zero on average.

| Crystal potential (84 atoms, 11,574 points) | RMS (V) | vs none |
|---|---|---|
| crystal PBE fit (in sample: 21 charges fitted to these points) | 0.084 | 0.22 |
| cellotetraose PBE fit, middle residues, on every residue | 0.152 | 0.39 |
| GAFF2 (HF/6-31G* RESP on cellotetraose conformers) | 0.182 | 0.47 |
| no charges | 0.387 | 1 |

- **GAFF2 against the crystal's PBE potential:** 0.18 V RMS. The fragment's own PBE charges do 0.15 V, and the best
  crystal set 0.08 V.
- **About half of GAFF2's gap to the best set is the environment:** the fragment's PBE charges, at the same level of
  theory, are already 0.07 V worse than the crystal fit. The other 0.03 V is the level and the conformers.
- **The cellotetraose swap test is set aside.** Its middle residues were swapped for GAFF2's (vs none 0.79) or the
  crystal's (0.24), with the termini kept from the fragment's PBE fit. The gap traces to the residue dipole along
  the chain, for each middle residue on the crystal geometry:
  - fragment PBE fit: 1.05 e·Å;
  - crystal PBE fit: 0.84;
  - GAFF2: 0.25, pointing mostly across the chain.

  GAFF2's charges were fitted on gas-phase HF conformers whose hydroxyls point differently from the crystal's. An
  ESP fit determines a dipole well, unlike buried atoms, so this is a property of GAFF2's set on the crystal
  geometry. In Iβ, whose chains are parallel, it is the component that adds up through the crystal.
- **Decision d, built 2026-12-16:** prepared cellulose files gain `charge_sets`. `molforge cellulose-charge-set`
  stored the crystal fit (job 20261216-161459-d60e35, equal-charge groups, so the two chains' residues agree
  exactly) as `periodic_pbe`, labelled "periodic PBE-D3(BJ)/TZV2P-MOLOPT-GTH REPEAT on the crystal (CP2K)", with
  the scores above. GAFF2's residue charges stay the default; Build Interface's **Charges** list (or a cure
  surface's `"charge_set"`) picks the set by name, and the slab's charge label names it.

## Pristine graphite (2026-12-17)

Job 20261216-222128-e62263: a graphite (001) slab of 4 AB sheets (64 C, 2 × 2 rectangular cells, 20 Å vacuum),
PBE-D3(BJ)/TZV2P, k-points 3 × 6 × 1, REPEAT with slab sampling 3–5 Å out from both outer sheets, equal charges per
sublattice of each outer sheet and per inner sheet. 260 s on 16 cores.

- **The fit is unusable, through a MolForge bug:** the bundle wrote one `SURF_DIRECTION Z` section for both faces.
  CP2K's slab sampling looks on one side of an atom only and excludes nothing around other atoms, so the bottom
  face's points lay 3–5 Å *into* the slab, through the second sheet. The outer sublattices came out at ±5,300 e
  (RRMS 0.56). Fixed: one section per face (Z above the slab's middle, −Z below). `dft-score` reads the sections from
  the job's input and reproduces CP2K's points (40,500) and RRMS (0.5634) for this job, which also confirms that Z
  means points above the atom.
- **The question is answered without a rerun.** On the right points (3–5 Å outside both faces, from the same job's
  potential), the PBE potential is flat: 0.8 mV RMS about its mean, the same mean on both faces (−4.530 V), and "no
  charges" scores RRMS 0.0002. Zero charge on pristine graphite's carbons holds up. Any charges fitted there would
  be undetermined: an in-plane alternating pattern on a 2.46 Å lattice decays by about e⁻⁸ over 3 Å. No rerun was
  exported.

## Oxidised graphite (2026-12-17)

The question: do MolForge's HF group charges (RESP HF/6-31G* on a coronene model, ADR-0037) describe a group on a
periodic graphite sheet? Three slabs, each two AB sheets of 3 × 4 rectangular cells (12.78 × 9.84 Å, 20 Å vacuum),
one group per outer face from MolForge's own oxidiser (`carbon_ox.oxidise`, seed 7). OH and COOH also get a
hydrogen on the para carbon of the same ring, as their coronene models have (it keeps the sheet closed-shell).

- **Stage 1** (PBE-D3(BJ)/DZVP, cell fixed): positions relaxed (OH 102 atoms, COOH 106, epoxide 98; max gradient
  1–2 × 10⁻⁴; every group stayed bonded, C–OH 1.49 Å, epoxide C–O 1.47 Å). The three coronene models were fitted
  at PBE/TZV2P in a box on their lowest HF conformers, with the HF fit's constraints (group + sheet carbon
  neutral, the epoxide's two carbons equal; `--resp-sum`).
- **Stage 2** (PBE-D3(BJ)/TZV2P, k 2 × 3 × 1, REPEAT): the relaxed slabs fitted with MolForge's charge model as
  constraints. Group + sheet carbon neutral, para C–H neutral, top and bottom faces equal per role, the other
  sheet carbons one value (it comes out 0). The top face's sums only: with the face equalities the bottom face's
  rows would repeat them and make the constraint matrix singular.
- **Sphere sampling, not slab sampling (a departure from §2's wording):** CP2K's slab sampling excludes nothing
  around atoms, so a shell 3–5 Å above the sheet would run through groups that stand ~3.5 Å out. Sphere sampling
  keeps points outside every atom's radius and leaves out the space between the sheets.
- Cost: stage 1 about 62 SUs (relaxations 1.2–1.6 h on 16 cores), stage 2 about 5 SUs.

Role charges (e), top face; the bottom face is identical by constraint:

| Group | Atom | HF coronene (used) | PBE coronene | PBE slab | slab − coronene |
|---|---|---|---|---|---|
| OH | C* | +0.180 | +0.159 | +0.201 | +0.042 |
| | O | −0.542 | −0.516 | −0.501 | +0.015 |
| | HO | +0.361 | +0.357 | +0.300 | −0.057 |
| COOH | C* | −0.015 | −0.042 | +0.062 | +0.104 |
| | C | +0.819 | +0.716 | +0.467 | −0.250 |
| | O= | −0.594 | −0.514 | −0.433 | +0.081 |
| | O | −0.657 | −0.547 | −0.490 | +0.057 |
| | HO | +0.447 | +0.388 | +0.395 | +0.007 |
| epoxide | C*, C*2 | +0.143 | +0.101 | +0.148 | +0.048 |
| | O | −0.287 | −0.201 | −0.297 | −0.096 |

The slab fits put ±0.22 (OH) and ±0.17 (COOH) e on the para C–H, a dipole of the model's extra hydrogen that the
MD surface does not have.

Scores on each slab's PBE potential (`dft-score`, RMS in V; "vs none" is the RMS over the RMS with no charges). For
OH and COOH the HF and PBE-coronene sets are scored with the fit's para C–H added, so only the group charges differ:

| Slab | best fit | HF coronene (used) | PBE coronene | no charges |
|---|---|---|---|---|
| OH | 0.036 (0.30) | 0.043 (0.36) | 0.045 (0.38) | 0.119 (1) |
| COOH | 0.034 (0.19) | 0.049 (0.27) | 0.042 (0.23) | 0.179 (1) |
| epoxide | 0.032 (0.31) | 0.033 (0.31) | 0.046 (0.44) | 0.105 (1) |

**Result: the HF coronene charges pass.** On the periodic sheet's own potential they come within 0.001–0.015 V of
the best charges the fit allows, closer than the PBE-coronene set for two of three groups. The per-atom shifts
from coronene to slab (up to −0.25 e on the carboxyl carbon) are atoms the potential barely determines: the set
that has them scores no better. HF's over-polarisation, which GAFF2 relies on for condensed phases, survives the
comparison. MolForge's oxidised-graphite charges stay as they are, and no periodic set is added (⚑ d applies only
where a set improves on the default).
