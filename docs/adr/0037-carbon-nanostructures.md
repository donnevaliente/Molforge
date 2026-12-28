# ADR-0037: Carbon nanostructures and a carbon-fibre surface

**Status:** Accepted 2026-12-09: the user took the recommended option of each question (*Answers*, at the
end). Proposed 2026-12-09. Roadmap Phase 8.2 (`docs/roadmap.md`). It completes the fibre surfaces of the
interfaces work (ADR-0030 ⚑ e: glass first, then cellulose Iβ, then carbon) and builds on the crystal builder
(ADR-0035), whose first worked example was graphite (001) as the carbon-fibre base surface.

## Context

**What exists:**
- **The geometry of graphite:** `molforge crystal` and `molforge cleave` read graphite from a CIF and cut (001)
  slabs (ADR-0035: one termination, no bonds cut, sheets 3.355 Å apart, every C threefold). Nothing types them:
  no plugin covers an infinite sp² carbon sheet.
- **Infinite periodic chains** typed from a table (cellulose, ADR-0032): every atom given its GAFF2 type and charge,
  bonds across the cell kept, `parametrize_typed` filling the terms from `gaff2.dat`.
- **The interface route** (ADR-0030): a network cured in place against a slab, then work of adhesion and the IFSS,
  on three networks; silica done (§13.16), cellulose running (ADR-0032 §4). Cure bundles cure against a surface
  since 2026-12-09.

**What is missing:** graphene, multilayer graphite and carbon nanotubes as structures MolForge builds and types, and
a carbon-fibre surface for the interface protocols.

**What was checked (2026-12-09):**
- **IFF's graphitic model** (virtual π electrons; Pramanik, Gissinger, Kumar, Heinz, *ACS Nano* 2017, 11, 12805) is
  the most accurate published non-reactive model for graphene, graphite and CNTs against polymers and solvents.
  Its parameters are **only in that paper's Supporting Information**. They are not in IFF 1.5 (the download MolForge
  installs, checked file by file) nor in the IFF GitHub repository (v1.5 files only; no licence stated). The IFF
  site lists "graphitic structures" among extensions in progress. MolForge cannot ship or invent them.
- **GAFF2's aromatic carbon (`ca`)** covers an sp² carbon sheet with terms already in `gaff2.dat` (AmberTools 26):
  the `ca-ca` bond (1.3986 Å), the `ca-ca-ca` angle (120.02°), the `X-ca-ca-X` dihedral (14.5 kcal/mol, n = 2) and
  `ca`'s Lennard-Jones (R*/2 1.8606 Å, ε 0.0988 kcal/mol). Its only `ca` improper is `X-X-ca-ha`: a sheet carbon
  with three carbon neighbours has none, so the dihedral alone keeps the sheet flat (to be checked, §4). It mixes
  with the GAFF2 network without a combination question. It has no π polarisation: cation–π and aromatic stacking
  on the sheet are described by Lennard-Jones only.
- **Real carbon-fibre surfaces** are graphitic but oxidised by the manufacturer's surface treatment. Published MD
  models range from pristine graphitic sheets to sheets carrying hydroxyl or carboxyl groups (for example Hamerton
  et al., *J. Mater. Chem.* 1997, edge groups against an amine-cured epoxy), and a review reports that the shear and
  adsorption behaviour of carbon-fibre/epoxy interfaces depends strongly on the number of groups. The density for a
  given commercial fibre comes from XPS and is the user's input, not MolForge's.

**Two cautions:**
1. **A pristine basal plane is a lower bound** for adhesion to a treated fibre, as bare silica is for a
   silane-treated glass fibre (ADR-0030 ⚑ f). Every result on it carries that label.
2. **Functional groups need charges** that sum to zero with the sheet. A charged group on a neutral `ca` sheet is
   fitted by RESP on a model compound (a polycyclic aromatic carrying the group), as MolForge does for any molecule;
   no charge is guessed.

## Decision (proposed)

### 1. The builder (`build/carbon.py`, Build › Carbon Nanostructure…, `molforge carbon`)
- **Graphene:** a sheet periodic in-plane (infinite, no edges) of n × m cells, rectangular, with the strain against
  a requested lateral cell reported (as the layer builder does). Optionally finite with hydrogen-terminated edges.
- **Graphite:** AB (Bernal) stacking of N sheets at 3.35 Å, as a bulk box or a slab with vacuum.
- **Carbon nanotubes:** single-walled (n, m) with the diameter and chirality reported, periodic along the axis
  (infinite) by default; multi-walled as concentric tubes 3.4 Å apart. Generated with ASE's builders (LGPL-2.1, a
  dependency already) or MolForge's own code; no GPL tool.
- **Typing:** every sheet carbon `ca`, charge 0; bonds across the cell kept; terms from `gaff2.dat`
  (`parametrize_typed`, as cellulose). A plugin `gaff2_carbon` records what the model is and is not.

### 2. The force field (⚑ a)
- GAFF2 `ca` by default, labelled "graphitic carbon, GAFF2 aromatic carbon, no π polarisation".
- IFF's virtual-π model as an option **when the user supplies the parameter file** from the paper's SI: MolForge
  reads it, places the virtual sites and validates against the paper's own checks; until then it is listed as
  unavailable with the reason.

### 3. The carbon-fibre surface (⚑ b)
- A graphite (001) slab (default 4 sheets, about 1.0 nm, its in-plane size matched to the resin's).
- Optionally oxidised: hydroxyl, carboxyl and epoxide groups on the outer sheet at a density the user sets (groups
  per nm², or O/C from XPS), placed at random with a seed and reported; their charges from RESP on a model compound.

### 4. The check (the gate, as the cellulose lattice check)
- Bulk graphite at 298 K, NPT with the cell free: the interlayer spacing and density against the crystal's
  (within 2 %), and the sheets stay flat without an improper term (their out-of-plane spread reported). The C–C
  bond rests at 1.3986 Å against graphite's 1.42 Å: the in-plane cell is strained about −1.5 % unless `ca-ca` is
  refitted, which this check measures and reports.
- A (10,10) CNT: its diameter against the ideal and no bond broken at 298 K.
- The numbers it is compared with are sourced in this record when built (the crystal's CIF; experimental values
  only with their source).

### 5. Worked examples (⚑ c)
- The §13.16 epoxy cured against pristine graphite (001), work of adhesion and IFSS on three networks, as cluster
  bundles, beside silica and cellulose.
- Then an oxidised surface at one stated density, to show the effect of the groups.

## Alternatives

- **IFF's virtual-π model as the default:** the better model, but MolForge cannot obtain its parameters by itself;
  it would leave carbon unusable for anyone without the SI. Kept as the option above.
- **Dreiding or UFF carbon:** generic coverage (roadmap 8.7), not specific to graphite; no advantage here.
- **PCFF-IFF/COMPASS graphitic types (`cp`):** possible through the PCFF route MolForge has, but the interface
  protocols use the GAFF2 resin, and a GAFF2/PCFF mixture is refused (different functional forms).
- **ReaxFF or AIREBO:** reactive and many times slower; for fracture or chemistry at the surface, not adhesion of a
  cured resin (roadmap 8.10).
- **Capped (finite) CNTs by default:** ends add a chemistry question; infinite tubes avoid it for the properties in
  view. Finite tubes stay possible with hydrogen ends.

## Consequences

- MolForge can build graphene, graphite and CNTs, and the interface protocols gain a carbon fibre.
- Results on GAFF2 `ca` carry the "no π polarisation" label; results on a pristine plane carry the "untreated
  surface" label.
- Pull-out from a cylindrical fibre (ADR-0030, deferred) becomes possible later on a large MWCNT; not in this ADR.

## Questions for the user (answered below)

- **⚑ a. Force field for graphitic carbon:** (1) GAFF2 `ca` by default, IFF virtual-π when you supply the SI
  parameter file (recommended); (2) wait for IFF's graphitic release and build nothing until then; (3) GAFF2 `ca`
  only.
- **⚑ b. The fibre surface:** (1) pristine graphite (001) by default, oxidised groups (OH, COOH, epoxide) at a
  density you set as an option (recommended); (2) pristine only; (3) oxidised only, with a default density you give.
- **⚑ c. Worked examples:** (1) the §13.16 epoxy on pristine graphite (001), then one oxidised density
  (recommended); (2) others you name.
- **⚑ d. Nanotubes in this ADR:** (1) yes, single- and multi-walled, infinite by default (recommended); (2) graphene
  and graphite only, nanotubes later.

## Answers (user, 2026-12-09)

- **⚑ a:** (1) GAFF2 `ca` by default; IFF's virtual-π model as an option once the user supplies the SI parameter
  file.
- **⚑ b:** (1) pristine graphite (001) by default; OH, COOH and epoxide groups at a density the user sets as an
  option, their charges by RESP on a model compound.
- **⚑ c:** (1) the §13.16 epoxy on pristine graphite (001), work of adhesion and IFSS on three networks, then one
  oxidised density.
- **⚑ d:** (1) single- and multi-walled nanotubes in this ADR, infinite by default, finite with hydrogen ends
  optional.

**The improper (user, 2026-12-09):** GAFF2 has no improper for a `ca` with three `ca` neighbours, but MolForge (as
tleap) places one on every threefold atom when parmchk2 supplies a term. parmchk2 gives `ca-ca-ca-ca` 1.1 kcal/mol,
180°, n = 2 ("same as c2-ca-ca-ca", penalty 31.1), the value of GAFF2's own aromatic improper `X-X-ca-ha`. The user
chose to use it, labelled as an analog, for all-carbon structures (over dropping the improper and relying on the
dihedral alone, as §1 first proposed). The graphite check still reports the sheets' flatness.

## As built

**Part 1 (2026-12-09):** `build/carbon.py`: `graphene`, `graphite` (bulk, even layers; or a (001) slab),
`nanotube`, `multiwall`, `armchair_mwcnt` ((n + 5k, n + 5k) walls, 3.39 Å apart), `tube_geometry`, `type_carbon`.
Tests in `tests/test_carbon.py`, a LAMMPS run of typed graphite among them.

**Part 2 (2026-12-09):** `molforge carbon graphene | graphite | slab | nanotube | mwcnt` (`--repeats`, `--layers`,
`--vacuum`, `--chirality`, `--walls`, `--tubes`, `--cells`); `report_text` prints what was built. With
`--directory` the structure is typed and saved as the project's molecule, as `molforge cleave` saves a slab.
Refusals named: bulk graphite with an odd number of sheets or with vacuum; a multi-walled tube whose walls' periods
differ, or listed outward-in. **Build › Carbon Nanostructure…** (`gui/views/carbon.py`): the kind, cells, sheets,
chirality, walls, axial periods and vacuum, with the atoms and box previewed from the geometry before anything is
built (a refused choice is named there and Build stays off); Build types it and makes it the open structure (manual
§3.9, two pictures). Showing it first froze the window: the Build page's formula went through RDKit, whose ring
perception does not finish on a 480-atom tube; the formula is now counted from the elements in Hill order
(`model.elements.hill_formula`, the same text as RDKit's `CalcMolFormula`).

**Part 3 (2026-12-09): the check and the surface.** `molforge carbon-check` (`carbon_check`, `graphite_result`,
`tube_result`). GAFF2's `ca` failed it: bulk AB graphite at 298 K, 200 ps + 1 ns, spacing 3.289 Å (−1.99 %), density
2.3574 g/cm³ (+4.27 %), a 2.437 Å (−1.08 %, from the 1.3986 Å rest length), sheets flat to 0.12 Å rms; the (10,10)
tube passed (diameter 13.464 Å, −0.71 %, no broken bond). GAFF2's `ca` LJ (R* 1.8606 Å, σ 3.315 Å) is smaller than
GAFF1's (R* 1.9080 Å, σ 3.400 Å, the σ of Cheng and Steele's graphite). **User 2026-12-09:** the graphite surface
takes GAFF1's `ca` LJ from AmberTools' `gaff.dat` (its `_gr` types are its own; the resin stays GAFF2), and the check
reruns; if it fails on density again, back to the user. **Rerun passed (2026-12-10):** spacing 3.373 Å (+0.54 %),
density 2.2884 g/cm³ (+1.22 %), a 2.4426 Å (−0.87 %, reported), sheets flat to 0.14 Å rms; the (10,10) tube
13.490 Å (−0.52 %), no broken bond. `type_carbon(lj=)`, `SURFACE_LJ`, `carbon-check --lj`; the
record names the LJ it tested. The surface plugin `gaff2_carbon` (`ff/plugins/carbon.py`): a graphite (001) slab
from a passing check of its own LJ, labels suffixed `_gr`, combined with GAFF2; **Build › Build Interface…** offers
it beside cellulose, and a cure can be packed against it (`recipes.surface_box`). The interface builder's
`unwrap_slab` moved a flat bottom sheet a whole period up (its mean height a rounding error below the slab's lowest
point): fixed.

**Part 4 (2026-12-10): oxidised graphite.** **User 2026-12-09:** hydroxyl and carboxyl groups typed on a `ca` sheet
(the carbon under them `c3`), the epoxide's two carbons `cx` with an `op` bridge and its five parmchk2 analogs used and
labelled (`ca-ca-cx-ca`, `ca-ca-cx-cx`, `ca-ca-cx-op`, `ca-cx-op-cx` dihedrals, `ca-ca-ca-cx` improper), accepted for
this surface only; RESP (HF/6-31G*) on coronene with the group on an inner carbon and, for OH and COOH, an H on the
para inner carbon (closed shell); groups on both outer sheets; the QM as cluster bundles. `build/carbon_ox.py`:
`model_compound`, `fit_charges`; `molforge carbon-qm-bundle`, `molforge carbon-charges`
(`system/surfaces/graphite_ox_charges.json`). `oxidise` places the groups at random (a seed) on both outer sheets at
the densities given (groups per nm² of each face): no two groups on neighbouring carbons (the user's rule) **nor on
carbons that share a neighbour**, because in a trial two groups one carbon apart crowded each other (O–O 1.71 Å,
H–H 1.56 Å) and made terms GAFF2 lacks (`c3-ca-cx`, `c3-ca-cx-cx`) that parmchk2 would only fill with analogs nobody
accepted; each group is turned about the normal until it clears the groups already placed (heavy atoms 2.6 Å, any pair
with a hydrogen 1.7 Å, so a hydroxyl may point at its neighbour's oxygen, a hydrogen bond), and a crowded site is
passed over. The groups' carbons are lifted 0.3 Å towards sp3. `type_oxidised`: parmchk2 on the atoms within three bonds
of a group (`_term_reference`; a fixed piece missed `c3-ca-ca-c3` between groups three bonds apart), each group's
neighbourhood taken only if it adds a term the ones before lack (all of them at once took over ten minutes on the
example's 62-group slab; the chosen ones, 126 atoms, under a second), any analog outside the accepted ones refused, the sheet's `ca` with GAFF1's LJ and the groups GAFF2's, each group and its
sheet carbon(s) neutral (the fit's rounding taken up on the sheet carbon), every other sheet carbon 0.
`gaff2_carbon.load_model(oxidation=)` and the surface spec's `oxidation` (densities, seed, and the fitted charges
copied in, so a bundle rebuilds the same surface); the label gives the densities, O/C over the outer sheets, the seed
and "groups do not react in the cure" (their types carry the `_gr` suffix). Build Interface's graphite form: **Oxidise
both outer sheets**, a density per group (a group without fitted charges is greyed), the seed. On the 6 × 10, 4-sheet
slab: up to about 3 groups/nm² of each face of any one kind places (O/C over the outer sheets to 0.16 with COOH); a
trial with 1 OH, 1 COOH and 1 epoxide per nm² (1044 atoms, placeholder charges) minimised and ran 5 ps at 300 K
with steady energies.

**Charges fitted (2026-12-10),** RESP HF/6-31G* from the cluster's QM: OH C* +0.180, O −0.542, H +0.361 (RRMS
0.137); COOH C* −0.015, C +0.819, O= −0.594, O −0.657, H +0.447 (0.102); epoxide each C* +0.143, O −0.287 (0.118).

**Worked examples (2026-12-10, manual §13.21),** the §13.16 epoxy on three networks each: pristine graphite W_int
184 ± 2.2 mJ/m², sliding stress 1.4 ± 0.7 MPa, shear strength 7.3 ± 3.0 MPa from 2 of 3 networks; oxidised (1 OH, 0.5
COOH, 0.5 epoxide per nm² of each face, O/C 0.068 over the outer sheets) W_int 237.1 ± 2.9 mJ/m², sliding stress
20.5 ± 3.1 MPa, no first maximum above twice its slide's noise (0 of 3).

Not yet: the IFF option;
graphene's strain against a requested lateral cell (§1).
