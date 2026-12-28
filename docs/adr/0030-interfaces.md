# ADR-0030: Interfaces: work of adhesion and interfacial shear strength of a network on silica

**Status:** Accepted 2026-11-30, with the user's answers to ⚑ a–f (*Answers*, at the end); the text below is amended
to them. Proposed 2026-11-29. The scope is the user's (2026-11-29, ADR-0028 *The new modules*): the work of
adhesion, and the interfacial shear strength by sliding or pull-out for fibre–matrix and silica–matrix systems
(IFF), with a worked example in Chapter 13. The user asked for two results before the IFSS example: the
`bond_style special` check and the silica–water check. Both are in *As built*.

## Context

**What exists:**

- **IFF silica surfaces.** INTERFACE FF 1.5's model database (`Build › INTERFACE FF Model…`): α-cristobalite and
  α-quartz surfaces with Q2, Q3 and Q4 chemistry and 0–18 % ionisation, typed and charged by IFF's authors, in
  PCFF-IFF (§13.6). The archive also ships `cvff_interface_v1_5.frc` and `charmm27_interface_v1_5.prm`, the same
  minerals in 12-6 form.
- **The interface builder** (`build/interface.py`): a periodic sandwich, the slab and a packed layer between its top
  face and its image's bottom face, so there are two interfaces and no vacuum.
- **Networks are GAFF2** (`react/network.py`, bond/react templates matched by GAFF types).
- **The weld's `pull` stage:** tension along z at a constant rate. It gives the peak stress, the work of separation
  per interface area (∫σ dz), and where the box broke.
- **No carbon surface.** IFF 1.5's database has silica, clays, cement minerals, apatite, calcium sulfates, fcc
  metals and PEO, but no graphite or graphene.

**The force-field problem.**

- **GAFF2** scales 1-4 pairs by 0.5 (LJ) and 5/6 (Coulomb). LAMMPS's `special_bonds` holds one scaling for the
  whole box.
- **IFF's CHARMM and CVFF silica** include the 1-4 pairs fully (`e14fac 1.0` in the CHARMM file), and every silica
  torsion is zero.
- **The cross terms** between silica and network are not affected, because no bond crosses the interface.

## Decision

### 1. The force field: AMBER-IFF silica (⚑ a)

**`bond_style special` does not work here.** The user asked for it to be checked first. The LAMMPS manual (29Aug2024,
§5.25.4) says: "This command is not compatible with long-range Coulombic interactions. If a kspace_style is declared,
an error will be issued." Our build confirms it with a 5-atom test:

    ERROR: Bond style special is not compatible with long range Coulombic interactions (src/MISC/bond_special.cpp:64)

The silica's charges need PPPM.

**So the silica is IFF's own AMBER version** (`core/ff/plugins/amber_iff.py`), defined by Emami et al.,
Chem. Mater. 2014, 26, 2647, in its Supporting Information. §S3.3 says:

> "Full inclusion of attractive nonbond interactions between 1,4 bonded atoms in most force fields (CHARMM, CVFF,
> PCFF, COMPASS) requires a 4% increase in r0,ij. Partial inclusion of attractive nonbond interactions between 1,4
> bonded atoms (50% of Lennard-Jones interactions and 5/6 of Coulomb interactions in AMBER) requires only a 2.5%
> increase, and 12-6 LJ parameters identical to these in CVFF and CHARMM can then be used."

The Si–O r0 is 1.68 Å (CHARMM, CVFF, PCFF, COMPASS) or **1.65 Å (AMBER)**. Table S1 gives the AMBER densities:
α-cristobalite 2.32(2) g/cm³ against X-ray 2.32(4).

**What is taken from where:**

- **Types and charges:** the IFF model file. They equal the CHARMM .psf's for silica_Q3_4_7OH_0pct_ion.
- **LJ, bonds and angles:** `charmm27_interface_v1_5.prm`, read from INTERFACE FF 1.5's archive (sha256-pinned).
  The Si–O r0 is 1.65 Å. CHARMM's ε and R_min/2 become ε and σ = 2·(R_min/2)/2^(1/6); CHARMM's combination rule
  is Lorentz–Berthelot, GAFF2's.
- **No torsions:** IFF's are zero, so none are written. LAMMPS infers the 1-4 pairs from the bonds, so
  `special_bonds amber` applies the SI's AMBER condition exactly.
- **Confirmed by the main article** (§3.2, read 2026-11-30): "Silica parameters for CHARMM and AMBER are identical
  except for the Si−O equilibrium bond length r0,ij (1.68 Å for CHARMM and 1.65 Å for AMBER)". Its Table 4 gives the
  CHARMM file's bonded terms. Its Table 3 lists IFF's 12-6 σ as the distance of the minimum (Si 4.15 Å, twice the
  file's R_min/2), so LAMMPS's σ is R_min / 2^(1/6).
- **Scope:** the four un-ionised silica types (SC4, OC23, OC24, HOY). Other minerals have their own AMBER
  conditions in their own papers, so they are refused.
- **The combination:** registered as `gaff2` + `amber_iff`, and `amber_iff` + `tip3p` for the check. The source and
  conditions are recorded in every box.
- **The non-bonded settings:** IFF's validation used a 12 Å LJ cutoff and PPPM (SI §S9.2, §S9.4). Interface boxes
  with AMBER-IFF silica record 12 Å and PPPM 1e-5, and the tail correction is off.

**Accepted only on an IFF fitting target (user):** the heat of immersion in water of the Q3 surface with 4.7 SiOH per
nm² at 0 % ionisation, 160 ± 5 mJ/m² at 300 K by calorimetry. The paper computes 160 ± 2 mJ/m² with TIP3P (167
with flexible SPC, 157 with PCFF water; main article §4.1). IFF's stated agreement is ±5 % (SI §S3.7), so the
acceptance band is 152–168 mJ/m². The check (`scripts/iff_immersion_check.py`) follows SI §S9.4:

- **Three boxes:** silica–water, silica in a 30 nm box, and water alone.
- **The run:** NPT, then NVT at the mean box. E_imm = −(E_sw − E_s − E_w)/2A.
- **Settings:** TIP3P water (the SI: TIP3P, SPC and PCFF water agree within ±5 mJ/m²), 1600 waters, 1 fs.

### 2. The interface box: the network cured in place (⚑ b)

- **Packing:** `recipes.surface_box` packs the monomers against the silica in the periodic sandwich.
- **The type set:** the network's type set gains the silica's after its own rows (`NetworkFF.with_surface`). The
  network's type numbers, and bond/react's templates, are unchanged.
- **The silica keeps its own types and topology:** the surface atoms are the box's first atoms and are never
  retyped with GAFF2. A bond between the surface and the network is refused.
- **The cure (`recipes.surface_cure`):** the uncured resin is first equilibrated against the surface at P with z
  coupled only (`CureSettings.equil_z_npt`; 100 ps by default), so the crystal keeps its in-plane cell. The
  network is then cured with fix bond/react at that volume.
- **Replicas:** each builds its own network the same way, with its own packing and cure seeds: **Build Here**
  (`networks.build_here`) cures it against the same surface. A cure bundle for a surface network is not built yet,
  and the export refuses one (*As built*, 2026-12-03).
- **The silanol density is in every result:** counted from the run's own data file (O bonded to H in the slab, per
  nm² of one face), so an imported folder reports it too. The §13.6 model has 112 silanols on 2 × 11.63 nm², which
  is 4.82 per nm²; its name says 4.7.

### 3. Work of adhesion (`adhesion`, ⚑ c)

**The job:**

1. NPT at T, with z coupled only, and the box height set to the mean.
2. NVT for `avg_ps` (500), with the silica–matrix energy recorded every `out_ps` (`compute group/group` with its
   k-space part).
3. **Opt-in** (`pull` = 1): the pull along z with the in-plane cell fixed.

**The result:**

- **W_int = −⟨U⟩/2A** in mJ/m², labelled "**potential-energy interaction, not the thermodynamic work of
  adhesion**": no entropy, and no surface relaxation after a separation.
- **With the pull:** the work of separation and the peak stress at the stated rate. Where it broke comes from the
  weld analysis: at the interface, in the matrix (a lower bound), or not broken.
- **Checks:** the label, drift between the run's halves, replicas, and the silanol density.
- **The thermodynamic W_adh** is deferred to a later ADR.

**Feasibility:** the pilot's interaction energy per area. The signal is a reference `work_of_adhesion` with its
source, or the smallest resolvable difference.

### 4. Interfacial shear strength (`interfacial_shear`, ⚑ d)

**The job:**

1. NPT at T, z only, and the mean box height.
2. **Spring-driven sliding** (`interface_slide`):
   - the matrix is pulled along +x over the silica by a spring, F = k·(v·t − Δx), where Δx is the matrix's centre
     of mass relative to the silica's, from unwrapped coordinates;
   - F goes to the matrix and −F to the silica, each spread by mass (`fix addforce`), so momentum is conserved;
   - **the normal stress is controlled:** z is held at `P_normal` (1 atm), and σ_zz is reported;
   - the thermostat acts on y and z only.

`fix smd couple` was tried first. It measures the separation by minimum image, so the displacement started at
−14.4 Å + Lx and a slide past half the box would wrap. The explicit spring replaced it (2026-11-30).

**The result:**

- **The IFSS:** τ = F/2A, the first maximum after 0.5 Å bins.
- **The sliding stress** after the maximum, and the normal stress as mean ± SE.
- **Where it slid:** how far the matrix within 5 Å of the faces moved with the silica (below 0.5: at the face; above:
  inside the matrix, so the IFSS is a lower bound).
- **In every result** (user): the velocity, the spring, the normal pressure, the silanol density, and "untreated
  surface; silane-treated fibres would bind more strongly."

| Setting | Default |
|---|---|
| v | 1 m/s (0.01 Å/ps) |
| k | 100 kcal/mol/Å² (user, 2026-12-03; was 10, which found no peak in the 10 Å slides of manual §13.16) |
| P_normal | 1 atm |
| slide_A | 20 Å |

**Feasibility:** the pilot's silica force along x per area over the time one 0.5 Å bin takes. The signal is a
reference `interfacial_shear_strength`, or the smallest resolvable value.

**Pull-out is deferred:** it needs a cylindrical fibre.

### 5. Shared

- **Interface boxes are not bulk:** `nonbonded.classify_geometry` now reads the interface record. A dense,
  equilibrated sandwich had passed the density-profile test as bulk, so the tail correction was switched on. That
  was wrong for the §13.6 box too.
- **The equilibration with z coupling rescales z only** to the mean volume. The weld stack had been rescaled in
  x, y and z by the cube root, which changed its in-plane cell slightly.
- **The noise pilot of an interface box** adds the silica–matrix energy and the force on the silica along x
  (`INTERFACE_NOISE_COLUMNS`). The feasibility checks read them.

### 6. The worked example (Chapter 13)

The §13.6 silica slab with the §13.7 EGDGE–HMDA epoxy, cured against it, at short lengths:

- the feasibility check;
- the adhesion job;
- sliding at 1 and 10 m/s, to show the rate dependence (user);
- the bugs and limits found.

The IFSS example waits for the user, after the `bond_style special` and silica–water results.

## Alternatives

- **`bond_style special`** to keep IFF's CHARMM 1-4 terms. It refuses k-space (§1).
- **`special_bonds amber dihedral yes`**, with the silica's zero torsions left out, would also give the silica full
  1-4 pairs, and works with PPPM. The manual (special_bonds, "dihedral keyword"): a 1-4 pair is scaled only if it is
  the ends of a listed dihedral. Not taken:
  - it is not one of the user's two routes;
  - IFF defines an AMBER version anyway;
  - every GAFF2 1-4 pair would have to be in a listed dihedral, including zero-barrier ones;
  - for fix bond/create the manual says a new bond's 1-4 pairs are weighted even with `dihedral yes`; fix
    bond/react was not checked.
- **The network in PCFF-IFF** (cured in class II): a large, separate piece of work.
- **Whole-box shear** (`fix deform xz`): the box fails where it is weakest, and the crystal shears with it.
- **Pull-out of a cylindrical fibre; thermodynamic W_adh; silanes:** deferred (*Answers*).

## Consequences

- An interface box with AMBER-IFF silica records the combination and its source, the 12 Å cutoff, and the silanol
  density.
- Every interface result names its labels: "interaction energy, not W_adh", the pull rate, the sliding velocity and
  spring, the normal pressure, and the untreated-surface note.
- Weld stacks now keep their in-plane cell exactly in the equilibration (§5).

## Questions for the user (answered below)

⚑ a. Force field across a silica–GAFF2 interface. ⚑ b. How the network meets the surface. ⚑ c. Which "work of
adhesion". ⚑ d. The IFSS geometry and defaults. ⚑ e. Which fibre. ⚑ f. Silane coupling agents.

## Answers (user, 2026-11-30)

- **a.** First check whether `bond_style special` can keep IFF silica's full-strength 1-4 pairs while GAFF2 keeps
  0.5/0.8333, with PPPM; if so, use it. If not, use option 1 (flexible CHARMM27-IFF silica under GAFF2 scaling,
  labelled), accepted only if it reproduces an IFF fitting target (the immersion energy or the contact angle) within
  the paper's tolerance, not merely agreement between the two scalings. Read Emami et al. 2014's AMBER conditions
  and cite them.
- **b.** Cure in place against the non-reacting silica; equilibrate the uncured resin against the surface first;
  record the silanol density with every result.
- **c.** The default is the interaction energy per area, labelled; the pull's work of separation is opt-in, with its
  rate; the thermodynamic W_adh is deferred to a later ADR.
- **d.** Spring-driven sliding with the proposed defaults, recorded in every result; control and report the normal
  stress during sliding; the Chapter 13 example runs 1 and 10 m/s. Pull-out deferred.
- **e.** Glass (silica) only in this ADR. The next fibre is a cellulose Iβ surface (natural fibres), before carbon.
  For carbon later, check whether IFF's graphitic model (with π electrons) is distributed.
- **f.** Silanes out of scope; every bare-silica IFSS result carries "untreated surface; silane-treated fibres would
  bind more strongly."
- Build after these answers; bring the `bond_style special` result and the silica–water check before the IFSS
  example.

## As built (2026-11-30)

- **`bond_style special`:** refused with PPPM (§1), so AMBER-IFF silica is used.
- **The silica–water check: accepted.** The heat of immersion is 157.0 ± 1.3 mJ/m² (block standard error, from
  the total energy; 157.4 ± 1.1 from the potential energy). It is inside the 152–168 band and 3 mJ/m² (2 %) below
  the paper's 160 ± 2 with TIP3P. Boxes: 6984 atoms silica–water (33.69 × 34.98 × 66.91 Å after 200 ps NPT), 2184
  silica, 4800 water; NVT 600, 300 and 400 ps. The model has 4.82 SiOH/nm² (112 silanols on 2 × 11.63 nm²), not
  exactly the 4.7 in its name.
- **The in-place cure:** smoke-tested on the §13.6 slab with 40 EGDGE and 20 HMDA (3704 atoms; 2 ps of z-only NPT,
  then 6 ps of cure, 31 % conversion). LAMMPS's topology after the cure equals the rebuilt one, silica included.
- **Both protocols** ran in LAMMPS on that box (smoke lengths):
  - W_int 128 ± 2 mJ/m² over 5 ps;
  - a 1 Å slide at 10 m/s with σ_zz −0.7 ± 8.6 MPa;
  - the noise pilot with the two interface columns.

## As built (2026-12-02 and 2026-12-03): the worked example

The example is manual §13.16: the §13.7 EGDGE–HMDA epoxy (80 + 40, RESP) cured against the §13.6 silica to a
conversion of 0.90 (5224 atoms, 67 min of bond/react here), one network, short lengths.

- **Work of adhesion:** W_int 183.2 ± 0.6 mJ/m² over 200 ps (one network, block SE).
- **The spring (⚑ d), changed by the user on 2026-12-03 from 10 to 100 kcal/mol/Å².** Over a 10 Å slide:

  | v | k | IFSS | Sliding stress | Δx of 10 Å |
  |---|---|---|---|---|
  | 10 m/s | 10 | no maximum (240 MPa, rising) | 195 ± 15 MPa | 1.4 Å |
  | 1 m/s | 10 | no maximum (201 MPa, rising) | 179 ± 8 MPa | 3.1 Å |
  | 10 m/s | 100 | 247.5 MPa at 2.25 Å | 161 ± 11 MPa | 9.2 Å |
  | 1 m/s | 100 | 189.9 MPa at 2.75 Å | 113 ± 3 MPa | 9.6 Å |

  At k = 10 the spring stored the displacement instead of passing it on. Every slide slid at the silica face, with
  σ_zz within 1 MPa of zero (held at 1 atm). The rate dependence the user asked for is there at k = 100: ten times
  slower, the IFSS is a quarter lower.
- **Found by the example and fixed:**
  - the noise pilot was built without the box's protocol context, so an interface box's pilot had no silica–matrix
    columns (`1d24cda`);
  - **Build Here** cured a surface network's replica networks as bulk networks, without the silica, and the cure
    bundle did the same. Build Here now cures against the surface; the export refuses (2026-12-03).
- **Known:** LAMMPS warns "Inconsistent image flags" on reading the cured box. The forces do not use image flags,
  and the spring uses the unwrapped centres of mass, whose displacement stays continuous.
- **Three networks at 10 m/s and k = 100** (networks 2 and 3 cured here against the silica, conversions 0.881
  and 0.875 at the 300 ps limit): IFSS 242.9 ± 6.1 MPa (231.9, 244.2, 252.7), sliding stress 144.6 ± 4.4 MPa;
  all three slid at the silica face, σ_zz within 1 MPa of zero. Network 1 run again with byte-identical inputs
  gave 231.9 MPa against the single slide's 247.5: threaded LAMMPS is not bit-reproducible, so run-to-run noise
  is part of the scatter (§13.16).
