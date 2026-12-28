# ADR-0051: Electrolytes: published ion sets, rigid ions, charge scaling, ionic conductivity

**Status:** Accepted 2026-12-22 (the user's answers below). Completes ADR-0033 §3 (ionic conductivity, ⚑ d).

## Context

ADR-0033 left ionic conductivity until ions exist, and answered ⚑ d: *none built in; the user adds a published ion
set as a force-field data file with its source; charge scaling only as a labelled opt-in.* No MolForge force field
types an ion: GAFF2 and the others type neutral organic molecules. foyer's OPLS-AA has Li⁺ (opls_406, Åqvist) but no
PF₆⁻, and no carbonate types for a linear carbonate.

The worked example is LP57, 1 M LiPF₆ in EC:EMC 3:7 by weight at 298 K, simulated with OPLS-family parameters by
Ringsby et al., *J. Electrochem. Soc.* 168, 080501 (2021) (ζ = 0.8, ≥ 50 ns NVT, 3 replicas, Green–Kubo κ) and by
Lehnert et al., *J. Electrochem. Soc.* 172, 050523 (2025) (ζ = 0.75; 47 LiPF₆ + 168 EC + 332 EMC; their κ fit,
Table I and Eq. 17, gives 8.02 mS/cm at 1 M and 298.15 K). Experiment: Landesfeind and Gasteiger, *J. Electrochem.
Soc.* 166, A3079 (2019).

The parameters, from the papers in `articles/`:

| Ion | q (e) | σ (Å) | ε | Geometry | Source |
|---|---|---|---|---|---|
| Li⁺ | +1 | 2.12645 | 0.01828 kcal/mol | — | Åqvist, as tabulated by Jensen & Jorgensen, *J. Chem. Theory Comput.* 2, 1499 (2006), Table 3 |
| P (PF₆⁻) | +1.34 | 3.7400 | 0.8368 kJ/mol | P–F 1.560 Å, octahedral, rigid | Canongia Lopes, Deschamps & Pádua, *J. Phys. Chem. B* 108, 2038 (2004), Tables 2 and 4 |
| F (PF₆⁻) | −0.39 | 3.1181 | 0.2552 kJ/mol | | same |

The P–F length is the one set in bold in Table 2 (the fitted geometry; read from the PDF's fonts); the paper gives no
stretching or bending constants, so its PF₆⁻ is rigid.

## Answers (user, 2026-12-22)

1. **OPLS-AA throughout.** EC and EMC typed by foyer's OPLS-AA; the ions from the user's parameter file; geometric
   mixing, as both papers.
2. **EC and EMC charges: RESP HF/6-31G\***, on OPLS-AA's types, labelled non-native. foyer types EMC's carbonate
   carbon as an ester carbon and its type charges sum to −0.08 e; one RESP charge model for both solvents.
3. **PF₆⁻ rigid, as published** (P–F 1.560 Å), no invented constants.
4. **ζ = 0.8** (Ringsby, the same system) for the example: the ions' charges × 0.8, labelled in every result. Still
   opt-in, never a default.

## Decision

1. **The parameter file** (`*.mfparams.toml`, the user's, kept in the project with its hash): a `[source]` table
   (citation, DOI, the tables used), the force field whose conventions it follows (`oplsaa`: geometric mixing, its
   pair and k-space styles), the units its numbers are in (kJ/mol or kcal/mol), and one `[[species]]` per ion: name,
   net charge, atoms (element, type label, position in Å, charge, σ, ε), and `rigid = true` for a rigid ion. MolForge
   checks it (charges sum to the net charge; type labels unique; positions given for a rigid ion; the force field
   exists) and refuses it otherwise. A species in a mixture is written `file.mfparams.toml#NAME:COUNT`.
2. **Rigid ions.** A rigid ion's bonds and angles are written with zero force constants at the file's geometry, for
   the exclusions only; its atoms form the LAMMPS group `molforge_rigid` and the rest `molforge_free`. Every stage's
   `fix <id>_int all nvt|npt|nve` becomes the same fix on `molforge_free` (`npt ... dilate all`) plus
   `fix <id>_rig molforge_rigid rigid/nvt/small molecule` (or `rigid/small` under NVE). This is LAMMPS's documented
   route for rigid bodies with point particles under a barostat. A minimisation holds the rigid atoms
   (`setforce 0 0 0`), because LAMMPS does not run rigid fixes during minimisation. A stage that rescales the box between
   two fixes (the transport job's step to the NPT mean volume, `change_box … remap`) scales the rigid ions with
   every other atom; the next rigid fix keeps that geometry. The step is about 0.1 % in length (P–F 1.560 ± 0.002 Å),
   stated in the manual rather than worked around.
3. **Charge scaling** ζ (opt-in): the charges of the ion species only, × ζ, recorded in the box and in every result
   and report ("ion charges scaled by 0.8").
4. **Ionic conductivity** (`ionic_conductivity`, ADR-0033 §3): the self-diffusion protocol at the settled density,
   with the ions' centres dumped; σ from the Einstein–Helfand collective charge displacement,
   σ = lim (1 / 6 V k_B T) d/dt ⟨|Σ q_i Δr_i|²⟩, with the Nernst–Einstein σ_NE from the ions' D and their ratio. The
   charges in σ are the ones in the simulation (scaled when ζ is on); the SE is stated, and the feasibility check
   says when the collective term is not resolvable.
5. **Built 2026-12-22:** `core/ff/paramfile.py` (the file), `--species FILE#NAME:N`, `--ion-charge-scaling`,
   `--non-native-charges` (`molforge slice`), the groups and `MOLFORGE_CHARGE_SCALING` line in the parameter include,
   `protocol/stages.with_rigid_bodies`, and the `ionic_conductivity` protocol and module. A small LiPF₆/EC/EMC box
   ran locally with P–F at 1.55995 Å in every ion after MD.
6. **Validation:** LP57 at 298 K against Landesfeind & Gasteiger's measurement and the two MD papers' values.
   The measurement (read 2026-12-22): their Eq. 15 (Ehrl's form) with Table II's EC:EMC (3:7 w:w) parameters gives
   **9.13 mS/cm** at 1.0 M and 25 °C, ±3 % (their stated error). The reading of Eq. 15, garbled in the PDF's text,
   was checked against the paper's own numbers for EC:DMC: 10.76 and 12.89 mS/cm at 20 and 30 °C (stated
   10.8–12.9) and 17.3 at 50 °C (stated about 17). The LP57 box is 30:70 by weight (168 EC, 332 EMC). Stored as
   the project's `ionic_conductivity` reference, which the module now compares σ with (difference in %, z).
