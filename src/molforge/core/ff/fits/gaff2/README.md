# MolForge's built-in GAFF2 fits

These are the GAFF2 terms that MolForge fitted to QM and that the user accepted. Since 2026-12-02 (user decision),
MolForge applies them automatically to any molecule typed with GAFF2 that has the type. Where they apply:

- Force Field view;
- `molforge build`;
- new crosslinked networks.

A project's own fits (`structures/fits/<label>.json`, from Fit Term) take the place of a built-in fit of the same
term. GAFF (1) uses none of them: every fit was made against GAFF2.

**How each term is labelled:**

- **The parameter file** labels every term with its role and its source file:
  - FITTED: fitted to a relaxed QM scan;
  - GENERIC: set to GAFF2's generic term on the same bond during that fit;
  - CHECKED: an analog value kept after a QM ring check.
- **The Force Field view** lists each one as a note.
- **Charges:** all were fitted with RESP HF/6-31G\* (charge set `resp` v1). A molecule charged otherwise gets the
  warning "fitted with resp v1 … refit recommended".

**QM level:** B3LYP-D3(BJ)/def2-TZVP (ORCA, RIJCOSX). Each file holds the QM and MM scan, RMSE and maximum error,
and the notes from the fit.

| Term | Role | Model compound | Terms | RMSE (kcal/mol) | Accepted |
|---|---|---|---|---|---|
| dihedral `c3-cx-op-cx` | checked | glycidyl methyl ether COCC1CO1 | analog value kept: K 0.750, n 3, δ 0; K 0.080, n 2, δ 0; K 0.880, n 1, δ 180 | — | 2026-11-25 |
| improper `ca-ca-ca-nh` | fitted | N,N-dimethylaniline | K 2.033, n 2, δ 180 | 0.37 | 2026-11-22 |
| improper `ca-ca-ca-nu` | fitted | N-methylaniline | K 1.237, n 2, δ 180 | 0.35 | 2026-11-22 |
| improper `ca-ca-ca-nv` | fitted | 4-aminophenyl disulfide | K 0.799, n 2, δ 0 | 0.60 | 2026-11-22 |
| improper `ca-ca-ca-os` | fitted | anisole | K 5.415, n 2, δ 180 | 0.02 | 2026-11-22 |
| improper `ca-ca-ca-ss` | fitted | 4-aminophenyl disulfide | K 0.363, n 2, δ 180 | 0.30 | 2026-11-22 |
| dihedral `ca-ss-ss-ca` | fitted | 4-aminophenyl disulfide | K 0.789, n 1, δ 180; K 0.656, n 2, δ 0; K 0.440, n 3, δ 0 | 0.24 | 2026-11-22 |
| dihedral `cx-cx-c3-h1` | generic | glycidyl methyl ether COCC1CO1 | K 0.156, n 3, δ 0 | — | 2026-11-25 |
| dihedral `cx-cx-c3-os` | fitted | glycidyl methyl ether COCC1CO1 | K 0.377, n 1, δ 180; K 0.600, n 2, δ 180; K 0.771, n 3, δ 0 | 0.16 | 2026-11-25 |
| dihedral `cx-op-cx-h1` | checked | glycidyl methyl ether COCC1CO1 | analog value kept: K 0.337, n 3, δ 0 | — | 2026-11-25 |
| dihedral `h1-c3-cx-h1` | generic | glycidyl methyl ether COCC1CO1 | K 0.156, n 3, δ 0 | — | 2026-11-25 |
| dihedral `h1-c3-cx-op` | generic | glycidyl methyl ether COCC1CO1 | K 0.156, n 3, δ 0 | — | 2026-11-25 |
| dihedral `h1-cx-c3-os` | generic | glycidyl methyl ether COCC1CO1 | K 0.156, n 3, δ 0 | — | 2026-11-25 |
| dihedral `op-cx-c3-os` | fitted | glycidyl methyl ether COCC1CO1 | K 1.382, n 1, δ 180; K 0.086, n 2, δ 0; K 1.103, n 3, δ 0 | 0.16 | 2026-11-25 |

**Where the fits are documented:**

- the epoxide terms: `docs/phase3c.md`;
- the aromatic impropers and `ca-ss-ss-ca`: `docs/phase3b.md` section 5.

**Known limitation (`docs/phase3c.md`):** GAFF2's epoxide ring C–C bond is 0.040 Å longer than QM, and the ring mode
is 11.7 % high. This affects only unreacted epoxide rings.

**Boron (`boron/b3.json`, ADR-0053).** The `b3` set for trigonal boron in dioxaborolanes, accepted 2026-12-24 with
its ring check failed (ring modes; see its `validation` record and manual §4.9). Every typing that uses it says so.
