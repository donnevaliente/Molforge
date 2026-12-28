# ADR-0038: Simulated scattering (XRD powder patterns and S(q))

**Status:** Accepted 2026-12-10: the user took the recommended option of each question (*Answers*, at the end).
Proposed 2026-12-10. Roadmap 8.6 (`docs/roadmap.md`): simulated X-ray and neutron scattering from
crystals and from MD frames. It checks the crystal builder (8.1) against measured patterns and lets an amorphous
box be compared with a WAXS or neutron measurement.

## Context

**What a researcher wants from it:**
- **Crystals:** the powder pattern of a CIF or a built crystal, to check a structure against a measured pattern, and
  the shift in peak positions when the force field relaxes the cell (the cellulose lattice check's +1.35 % along the
  chains is a peak shift you can see).
- **Amorphous boxes and liquids:** the total structure factor S(q) and the pair distribution function, X-ray or
  neutron weighted, to compare with a measurement: the epoxy network's amorphous halo, a liquid's first peak, the
  partial contributions (which pairs make which peak).

**What exists that this reuses:**
- **The crystal builder** (ADR-0035): any CIF or POSCAR read into a periodic structure with its cell and species.
- **pymatgen's `XRDCalculator`** (MIT, already a dependency since ADR-0035): kinematic powder pattern from a
  structure: every reciprocal point within the limiting sphere, atomic scattering factors from fitted
  coefficients, the Lorentz-polarisation factor, optional isotropic or anisotropic Debye–Waller factors. It gives
  peak positions, intensities and hkl; it gives no peak shape.
- **The analysis pipeline** (ADR-0026): the `RDF` modifier (freud's C++ histogram), frames from dumps, NetCDF or the
  box, tables and plots in Analyze, CSV export, and the console's `mf` access.
- **freud's `StaticStructureFactorDirect`** (BSD-3, already a dependency): S(k) on the box's own reciprocal lattice
  (the allowed k = 2πn/L), averaged over directions of the same magnitude, with partials through query points
  (Fransson et al. 2021, the Dynasor method). Exact for a periodic box down to its smallest k.

**Three cautions:**
1. **A box's S(q) is only defined at its reciprocal lattice.** Below q_min = 2π/L the box says nothing; a 40 Å box
   resolves q ≥ 0.16 Å⁻¹. The small-angle region (SAXS) needs boxes far larger than MD routinely runs.
2. **The Fourier transform of g(r) truncated at L/2 gives ripples** (termination error). A window (Lorch 1969,
   J. Phys. C 2, 229) damps them at the cost of resolution. The direct route has no such error.
3. **Weighting changes which pairs you see.** X-rays scatter from electrons (hydrogen is almost invisible, and the
   form factor f(q) falls with q); neutrons scatter from nuclei with q-independent lengths, and ¹H has a negative
   length and a large incoherent cross-section (measurements on hydrogenous samples are often deuterated). A
   simulated pattern is comparable with a measurement only with the same weighting.

## Decision (proposed)

### 1. Crystal powder patterns (⚑ a)

- **Route:** pymatgen's `XRDCalculator` for positions, intensities and hkl, at a wavelength the user picks (Cu Kα
  1.5406 Å by default; Mo Kα, Co Kα, or a number). MolForge adds the peak shape: a pseudo-Voigt of a FWHM the user
  sets (default 0.1° 2θ, instrumental), or one from a crystallite size by the Scherrer equation (K = 0.9),
  labelled. Debye–Waller factors off by default (stated), or from the CIF's U values when present.
- **Cross-check:** for the test crystals, MolForge's own direct sum (structure factor with the same form factors)
  reproduces pymatgen's intensities, so a pymatgen change cannot shift results unseen.
- **Built and relaxed cells side by side:** a crystal's pattern from its CIF and from an MD run's mean cell (the
  lattice check's), with the peak shifts tabulated by hkl.

### 2. S(q) from MD frames (⚑ b)

- **Route:** the direct sum on the box's reciprocal lattice (freud's `StaticStructureFactorDirect`), partial
  structure factors S_αβ(q) for every element pair, combined with the weighting (§3) in the Faber–Ziman form (Faber
  and Ziman 1965, Phil. Mag. 11, 153). Averaged over frames; the SE from block averages over frames, or between
  replicas when the frames come from a replica group.
- **Also offered:** S(q) by Fourier transform of g(r) with the Lorch window, faster on large boxes, labelled with its
  window and r_max; and the reverse, G(r) (the pair distribution function a total-scattering experiment reports)
  from S(q).
- **Range:** q from 2π/L (stated) to a q_max the user sets (default 20 Å⁻¹); MolForge refuses q below 2π/L.
- **Where:** a new **Scattering** modifier in Analyze, beside RDF, with its table, plot and CSV; for a crystal the
  same modifier draws the powder pattern against 2θ or q.

### 3. Weighting (⚑ c)

- **X-ray:** atomic form factors f(q) for each element (the same fitted coefficients as pymatgen, cited from their
  source, so crystal and amorphous patterns use one set).
- **Neutron:** coherent scattering lengths from Sears (1992, Neutron News 3(3), 29–37, as tabulated by NIST), with a **deuterate H** option;
  the incoherent background is stated as not included.
- **Partials shown:** each pair's weighted contribution, so a peak can be assigned.

### 4. A measured pattern beside the simulated one (⚑ d)

- The user loads a two-column file (2θ or q against intensity) with its radiation; MolForge overlays it, scaled to
  the simulated pattern by least squares, and reports R_wp over the shared range, labelled "after scaling, no
  background or peak-shape refinement" (this is not a Rietveld fit).

### 5. Validation and worked examples (⚑ e)

- **Crystal:** cellulose Iβ from the user's CIF against the published idealised patterns (French 2014, Cellulose
  21, 885), then the same crystal at the cell its lattice check relaxed to, showing the shift of the (004) peak.
- **Amorphous:** water (TIP3P, which MolForge ships) against the X-ray S(q) of ambient water (Skinner et al. 2013,
  J. Chem. Phys. 138, 074506); TIP3P's known over-structuring is the expected difference and is stated.
- **The epoxy network:** its X-ray S(q) and amorphous halo from the existing §13.16 frames, at no cluster cost.
- Tests: pymatgen's pattern against MolForge's direct sum on two crystals; S(q) of an ideal gas (= 1); the direct
  and g(r) routes agreeing above 2π/L on a liquid; Faber–Ziman partials summing to the total.

### 6. Command line and console

- `molforge xrd <crystal file> [--wavelength] [--fwhm | --size] [--measured file]` and `molforge sq <project>
  [--frames] [--radiation xray|neutron] [--deuterate]`, each writing a CSV beside its plot; `mf` gets the same.

## Consequences

- No new dependency (pymatgen and freud are already in); no cluster time for the examples (all from existing frames
  or crystals, run here).
- Small-angle scattering is out of scope (caution 1); so are Rietveld refinement, anomalous dispersion and
  inelastic scattering.

## Questions for the user

- **⚑ a** Crystal patterns: pymatgen's calculator plus MolForge's peak shapes and a direct-sum cross-check
  (recommended), or MolForge's own calculator only.
- **⚑ b** S(q) from frames: the direct reciprocal-lattice sum with the g(r) transform offered (recommended), or one
  of the two only.
- **⚑ c** Weighting: X-ray and neutron with a deuterate option (recommended), or X-ray only.
- **⚑ d/e** The measured-pattern overlay with R_wp after scaling, and the three examples (cellulose, water, epoxy)
  (recommended), or different examples.

## As built (2026-12-10)

- **Crystal patterns:** as proposed. On NaCl and Si, MolForge's own sum gives pymatgen's intensities to 1e-9, and
  every reflection pymatgen leaves out is extinct. Cellulose Iβ from the Nishiyama CIF puts (1‑10) at 14.86°, (110)
  at 16.67°, (102) at 20.59°, (200) at 22.98° (the strongest) and (004) at 34.54° (Cu Kα1).
- **S(q) from frames: MolForge's own direct sum, not freud's.** freud's `StaticStructureFactorDirect` draws its
  sampled k-vectors afresh on every call, so the partials of different element pairs fall on different k and do not
  add up to the total (they differed by up to 0.29 on a test box); even asked for every k it uses a subset. MolForge
  instead picks one set of reciprocal-lattice vectors per box (all of them in a shell with fewer than **K per
  shell**, 500 by default, else that many chosen with a fixed seed) and computes every element's ρ(k) on them. The
  tests check the partials against the brute-force (1/N)|Σ exp(ik·r)|², a perfect lattice (S = N on its Bragg
  vectors, zero elsewhere), and the ideal gas (S = 1, both routes, X-ray and neutron).
- **Noise:** on one 4,500-atom frame, the direct S(q) scatters about the g(r) route by 0.28 with 100 k-vectors a
  shell and 0.09 with 1,000, as 1/√K. Frames average it further. 500 a shell costs about 6 s a frame at that size.
- **Worked examples (manual §13.22, run here, no SUs):**
  - **Cellulose Iβ against French 2014** (Fig. 2a, 1.5418 Å, 1.5° peaks): (1‑10) 14.87° and (110) 16.68° against
    14.88° and 16.68°; heights within about 15 % of the figure (the CIF has no hydroxyl H). The peak near 34.5° is
    mostly (023), as French says. At the force field's relaxed cell (§13.20), (004) moves −0.48° and (200) +0.22°.
  - **The bulk EGDGE–HMDA network:** the amorphous halo at q = 1.25–1.35 Å⁻¹ (2θ ≈ 19° with Cu Kα) in all three
    networks, S 3.54–3.68.
  - **TIP3P water** (1000 molecules, 3 replicas, 298.15 K, last 200 ps each) against Skinner et al. 2013 Table I:
    r1 2.77 Å (2.80 ± 0.01), g1 2.72 ± 0.02 (2.57 ± 0.05), g2 0.922 ± 0.003 (0.84 ± 0.02), g3 1.019 ± 0.003
    (1.12 ± 0.02), n_OO 4.40 (4.3 ± 0.1). The first shell is close; the tetrahedral second shell is missing, as the
    single broad S(q) peak (1.90 ± 0.01, q ≈ 2.2–2.6 Å⁻¹) also shows. Skinner's point-by-point S(Q) is in their
    supplementary file, not in the article, so the curves are not compared.
- **Small fix from the examples:** shells below 2π/L, which hold no k-vectors, are left out before averaging, so
  the window no longer prints an empty-slice warning.

## Answers (2026-12-10)

- **⚑ a:** pymatgen's calculator plus MolForge's peak shapes and a direct-sum cross-check.
- **⚑ b:** the direct reciprocal-lattice sum by default, the g(r) transform (Lorch window) and G(r) offered.
- **⚑ c:** X-ray and neutron, with the deuterate option.
- **⚑ d/e:** the measured-pattern overlay with R_wp after scaling, and the three examples (cellulose Iβ, TIP3P water,
  the §13.16 epoxy network).
