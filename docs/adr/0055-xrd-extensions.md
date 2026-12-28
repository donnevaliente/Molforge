# ADR-0055: More from simulated scattering, and easier to reach

**Status:** Accepted 2026-12-24 (user: A accessibility, B instrument physics, C polymer/amorphous; lab file formats not now). Proposed 2026-12-24. Extends ADR-0038 (simulated XRD and S(q), built 2026-12-10). The user asked how to
get more out of the XRD module and make it more accessible.

## Where it stands
- **Crystal powder patterns:** pymatgen positions and intensities, pseudo-Voigt peaks of a FWHM or Scherrer size,
  Cu/Mo/Co Kα. No Debye–Waller (B) factors, X-ray only.
- **S(q) and G(r) from frames:** a direct reciprocal-lattice sum or a g(r) transform, X-ray or neutron, partials
  by element pair.
- **Measured overlay:** least-squares scaling and R_wp.
- **How you reach it:** `molforge xrd`, `molforge sq`, and the Scattering modifier in Analyze, which needs a
  project with frames. A CIF can't be dropped into the window for a quick pattern, and there's no peak table in the
  window.

## Proposal

### A. Accessibility (⚑ a)
1. **A Powder Pattern tool** (Tools menu, and opening a CIF offers it). Pick a crystal file or the open structure,
   with presets: radiation, range, FWHM or crystallite size. A live plot with hkl labels on the strongest peaks,
   and a **peak table** (2θ, d, hkl, multiplicity, relative intensity) you can sort and copy.
2. **Drop a measured file on the plot** (xy, csv, xye, Bruker .raw/.brml and PANalytical .xrdml via a reader). It's
   overlaid with scaling and R_wp, and the peak positions are matched, showing Δ2θ per hkl.
3. **Two patterns side by side:** the CIF against the MD-relaxed cell, or two polymorphs, as overlay or
   difference.
4. **Export:** CSV, PNG/SVG at journal size, and the peak table.
5. **Plain-language help:** each setting says what it does, and the result panel says what to look at (peak
   shifts mean a different cell; broad peaks mean small crystallites or strain).

### B. More physics (⚑ b)
1. **Instrument realism:** the Kα1/Kα2 doublet (Kα2 at half the intensity); the Caglioti width
   FWHM² = U tan²θ + V tanθ + W (Caglioti, Paoletti and Ricci 1958); a polynomial background; zero shift.
2. **Debye–Waller factors:** from the CIF's U values, or from an MD run's atomic mean-square displacements, so the
   pattern weakens at high angle as a warm crystal's does.
3. **Preferred orientation:** March–Dollase along a chosen (hkl), for fibres and films (cellulose, drawn polymers).
4. **Size and strain:** Williamson–Hall separation of crystallite size from microstrain, both for a simulated
   pattern and for a measured one.
5. **Neutron powder patterns** (crystals), reusing ADR-0038's scattering lengths and the deuterate option.
6. **Lattice refinement against a measured pattern:** cell parameters fitted to the measured peak positions, with
   hkl from the model (a Pawley-type position fit, not Rietveld). It answers "how far is the force field's cell from
   the sample's?"

### C. Polymers and amorphous materials (⚑ c)
1. **Amorphous MD boxes as 2θ patterns:** S(q) converted to a lab XRD curve (form factors, polarisation) to
   compare directly with a measured diffractogram. The epoxy halo at 2θ ≈ 19° is the example.
2. **Crystallinity:** a semicrystalline pattern split into crystalline peaks and an amorphous halo. The halo can
   come from an MD amorphous box of the same polymer, MolForge's own. Crystallinity index by area, and the Segal
   index for cellulose (Segal et al. 1959), labelled.
3. **Debye scattering equation** for finite objects (nanoparticles, clusters, a single chain, a CNT), with no
   periodic cell needed.
4. **Fibre (2D) diffraction:** the pattern of an oriented sample (meridian and equator), e.g. stretched natural
   rubber's strain-induced crystals or cellulose fibres, from a crystal with an orientation distribution, or from a
   strained MD box.
5. **Small angles (SAXS) from large boxes:** with the mesoscale module (ADR-0054), CG boxes reach q of
   0.01–0.05 Å⁻¹. S(q) at low q gives blend domain spacing or network heterogeneity. Labelled q_min = 2π/L, as
   now.

### D. Validation
- Kα doublet and Caglioti widths against a measured Si standard (a published NIST SRM 640 pattern); B factors
  against NaCl at two temperatures; preferred orientation and Segal on cellulose Iβ (French 2014). The amorphous 2θ
  route on the existing epoxy frames, and Debye on a CNT against its periodic pattern.

## Questions for the user
- **⚑ a** Accessibility A1–A5 (recommended, all of it first).
- **⚑ b** Which physics items: all of B (recommended), or a subset.
- **⚑ c** Polymer items: C1 + C2 + C5 with the mesoscale work (recommended), C3/C4 after; or all now.
- **⚑ d** File readers for Bruker/PANalytical formats. These need a sample file of each from your lab's
  instrument; xy/csv works without one.

## Answers (2026-12-24)

- **⚑ a:** all of A.
- **⚑ b:** all of B.
- **⚑ c:** C1, C2 and C5 (with ADR-0054); C3 and C4 after.
- **⚑ d:** not now (xy/csv/xye only).

## As built (2026-12-24)

- **A:** Analyze › Powder Pattern… and Build › Powder Pattern of a Crystal… open one window: settings, plot with
  hkl labels, sortable peak table, a measured file overlaid with Δ2θ per peak, Refine Cell, Size and Strain,
  Copy and Export (CSV, PNG, SVG). The `molforge xrd` command does the same without the window. Manual §9.13.
- **B:** Kα₁/Kα₂ doublet, Caglioti widths with size and strain broadening, Chebyshev background, B factors (from
  the CIF, from an MD trajectory, or one value), March–Dollase orientation, neutron (with deuteration),
  Williamson–Hall (linear and quadratic forms; the quadratic recovers 50.0 nm / 0.002 on a synthetic pattern
  where the linear form gives 83 nm), and cell refinement against a measured pattern (positions only, constrained
  by crystal system, with a zero shift; recovers a = 5.65998 Å and zero 0.0296° on a synthetic test).
- **C1/C2:** the Scattering modifier's S(q) mode also gives a lab 2θ curve at a chosen wavelength, and can compare
  with a measured file given in 2θ; crystallinity index by non-negative least squares against an MD amorphous
  halo, and the Segal index for cellulose.
- **Checked:** the kinematic sum matches pymatgen's XRDCalculator to 1e-15 (NaCl); systematic absences are
  removed (peaks below 1e-9 of the strongest).
- **Not built:** C3 (Debye equation), C4 (fibre 2D), C5 (SAXS from mesoscale boxes, after ADR-0054), D lab formats.

## Validation D, cellulose Iβ (2026-12-25)

- **Against French, Cellulose 21, 885 (2014), doi:10.1007/s10570-013-0030-4,** the idealised patterns of cellulose
  Iβ from the Nishiyama 2002 CIF (Cu Kα, 1.5418 Å, random powder). `molforge xrd` on the same CIF:

  | | French 2014 | MolForge |
  |---|---|---|
  | (1-10) | 14.88° | 14.867° |
  | (110) | 16.68° | 16.681° |
  | (200) | ≈ 22.9° (Fig. 2a) | 23.001° |
  | 1.5° FWHM: (1-10)/(200), (110)/(200) heights | ≈ 0.31, 0.28 (read off Fig. 2a) | 0.35, 0.29 |
  | 1.5° FWHM: minimum near 18.5°, relative to (200) | ≈ 0.09 (read off Fig. 2a) | 0.078 at 18.64° |

  The positions agree to 0.013° 2θ. The heights read off the figure agree to about 10 %; the peak shapes differ
  (Mercury's against MolForge's pseudo-Voigt, η 0.5), which moves the overlap between peaks.
- **Segal index of a perfect crystal:** 0.94 at 1.5° FWHM, not 1. French notes that the minimum near 18° is peak
  overlap, not amorphous scattering, so the Segal index of a real sample understates its crystallinity by at
  least this much at such widths. `segal_index` says so in its description.

## As built, C3 and C4 (2026-12-26)

- **C3, the Debye equation** (`core/analysis/debye.py`, `molforge debye`): I(q) = Σ_i Σ_j w_i w_j sinc(q r_ij)
  through per-element-pair distance histograms (bin 0.005 Å), optional isotropic B, a lab 2θ curve with the
  polarisation factor; a crystal with `--sphere` gives a spherical particle. Up to 60,000 atoms.
  - **Checks:** a two-atom pair matches f²(1 + sinc(qr)) to the half-bin error (3e-5); a 40-atom C/O cluster matches
    the brute-force orientation average of |Σ w exp(iq·r)|² (40,000 directions) within 0.9 %; a 5 nm Si sphere
    (3,302 atoms, 0.4 s) peaks at 28.38, 47.26 and 56.08° against the Bragg 28.44, 47.30 and 56.12°.
  - **Widths:** FWHM × D cos θ/λ = 1.12, 1.11 and 1.11 for 3, 5 and 8 nm spheres (D the diameter); the integral
    breadth gives K_β 1.25, 1.33 and 1.40 for 5, 8 and 12 nm against the exact 4/3 of a sphere (⟨L⟩_v = 3D/4),
    the spread coming from where the sinc tails are cut as background. Not used as a test.
  - **Not done:** the CNT against its periodic pattern (D in the proposal); the Si sphere replaces it as the
    reference case.
- **C4, fibre diffraction** (`core/analysis/fibre.py`, `molforge fibre`): a crystal with [u v w] along the fibre,
  a Gaussian tilt spread σ (folded: non-polar), random spin about the axis. Pole density
  f(α) = 4π ⟨P(β)⟩_φ, normalised so a powder gives 1; detector geometry cos α = cos θ cos χ (Ewald sphere exact);
  intensities the powder pattern's per reflection. Herman's factor of the spread is reported.
  - **Checks:** f averages to 1 over the sphere (σ 3–70°, ψ 3–89°, within 2e-3); σ 10⁴° gives the powder ring at
    every χ within 0.9 %; a tetragonal test cell puts (100) on the equator and (001) towards the meridian.
  - **Cellulose Iβ (Nishiyama 2002 CIF, c axis, σ 8°, Herman 0.94):** (200) 22.98°, (1-10) 14.86°, (110) 16.67° on
    the equator; (102) at 20.59° with ψ 33.9°; (004) 34.54° on the meridian, the textbook layout.
  - **MD box route (2026-12-26):** a run folder or data file instead of a CIF; |Σ w exp(ik·r)|²/N on the box's
    reciprocal lattice, binned by |k| and |cos α| to a lab axis, spun about it. Empty α bins are filled only from
    bins within two (a Bragg peak in one α bin would otherwise spread along its row).
    - **Checks:** aligned rods give lateral ⟨P2⟩ −0.49 with the rod period on the meridian; a fluid gives −0.005;
      graphite (c along z) puts (002) on the meridian at 26.5° and (100) on the equator at 42.4°; the MD cellulose
      Iβ crystal (lattice check) gives 14.7, 16.4 and 23.0° on the equator (CIF 14.86, 16.66, 22.98°) and 33.5° on
      the meridian ((004) of the MD c, +2.5 %), ⟨P2⟩ −0.48.
    - **Epoxy tensile networks (one frame each, stretched vs equilibrium):** halo-peak noise ±0.1 Å⁻¹, so no shift
      is resolved from one frame; averaging frames is the use.
  - **Not done:** sample tilt.
