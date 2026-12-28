# Charge benchmark: GAFF2 + RESP liquids against experiment

User request 2026-11-16, specified 2026-11-18. Code: `src/molforge/core/benchmark.py`,
`scripts/charge_benchmark.py`; tests: `tests/test_benchmark.py`.

## Protocol

| Stage | Settings |
|---|---|
| Molecules | GAFF2 (antechamber), RESP HF/6-31G\* on the lowest-energy conformer (the project default) |
| Liquid box | 500 molecules, packed at 90 % of the experimental density (Packmol) |
| Liquid run (CPU, 8 cores per task, double precision; user decision 2026-11-18 after the speed tests) | minimise; 20 ps NVT; NPT (Nosé–Hoover, 1 atm, `Tdamp` 100 fs, `Pdamp` 1000 fs) for at least 1 ns, then 250 ps blocks until two consecutive block-mean densities differ by less than 0.1 % (at most 3 ns, user decision 2026-11-18; a box not settled by then is flagged); then 2 ns production. `lj/cut/coul/long 10` with the tail correction and PPPM (the bulk default) |
| Gas run (this computer, `run_gas_local`) | one molecule, no periodic box (`boundary s s s`), every pair computed (`lj/cut/coul/cut`, cutoff above the molecule's size), Langevin thermostat (`fix nve` + `fix langevin`, 100 fs), 100 ps + 5 ns |
| ΔHvap | ⟨E_pot,gas⟩ − ⟨E_pot,liq⟩/N + RT, **raw: no polarisation correction** |
| Statistics | block-averaged SE per replica; 3 replicas, mean ± SE (`analysis/stats.py`); the production window is used whole (the equilibration end was detected), and the standard 25 % drop is reported next to it |
| Provenance | each task records its precision (`precision`): from the GPU device line when the GPU package ran (mixed for the builds seen so far), or "double (CPU, no GPU package)"; the job record states the expected precision |

The equilibration criterion (0.1 % between consecutive 250 ps block means, at least 1 ns) is
MolForge's own choice, not taken from a publication.

## Reference values (all read 2026-11-18)

ΔvapH at 298.15 K: Majer & Svoboda (1985), *Enthalpies of Vaporization of Organic Compounds: A
Critical Review and Data Compilation*, as listed in the NIST Chemistry WebBook (individual data
points), with calorimetric values from the same NIST lists for comparison. Liquid densities:
vibrating-tube measurements of the pure liquids, read from the NIST TRC ThermoML archive data
files of the cited articles.

| Liquid | T (K) | ρ (kg/m³) | Density source | ΔvapH (kJ/mol) | ΔvapH source |
|---|---|---|---|---|---|
| methanol | 298.15 | 787.2 ± 0.5 | González et al., JCED 2004, 49, 1590 | 37.83 | Majer & Svoboda 1985 (calorimetry: 37.43 ± 0.02, Polak & Benson 1971) |
| ethanol | 298.15 | 785.46 ± 0.47; 785.17 ± 0.23 | González et al. 2004; Chen & Tu, JCED 2005, 50, 1262 | 42.46 | Majer & Svoboda 1985 (42.26 ± 0.02, Polak & Benson 1971) |
| acetone | 298.15 | 785.47 ± 0.23; 784.1 ± 1.2 | Chen & Tu 2005; Deenadayalu & Bhujrajh, JCED 2008, 53, 1098 | 31.27 | Majer & Svoboda 1985 |
| ethyl acetate | 298.15 | 894.43 ± 0.31 | González et al. 2004 | 35.69 | Majer & Svoboda 1985 (35.6 ± 0.1 Svoboda et al. 1980; 35.1 ± 0.2 Wadsö 1966) |
| dimethyl disulfide | **303.15** | 1051.14 | Mahdoui et al., JCED 2017, 62, 2037 | 38.2 (303 K) | Scott et al., JACS 1950, 72, 2424 (298 K: 37.9, Majer & Svoboda) |
| diethylamine | 298.15 | 699.33 ± 0.7; 699.3 ± 1 | Magalhães et al., JCT 2008, 40, 1402; Almasi & Nasim, JCT 2015, 89, 1 | 31.47 | Majer & Svoboda 1985 (31.2 ± 0.1, Wadsö 1969) |
| benzophenone imine | 298.15 | 1080 (3 figures) | supplier value (Sigma-Aldrich, "lit."), not a measurement paper | 75.7 ± 1.0 | Verevkin, Morgenthaler & Rüchardt, JCT 1997, 29, 1175 (transpiration) |

- **Dimethyl disulfide runs at 303.15 K**, because the only measured density found is at 303.15 K
  and NIST lists a ΔvapH at 303 K; both properties are compared where they were measured.
- **The imine:** the only liquid imine found with a measured vaporisation enthalpy that could be read.
  GAFF2 has no direct torsions for its conjugated C=N (parmchk2 estimates `ca-ca-ce-n2` with penalty
  551 and `ca-ce-n2-hn` with 160). Those estimates are not used: both torsions are fitted to ORCA
  scans (`core/ff/torsion_fit.py`, user decision 2026-11-18) and the imine runs as its own small
  bundle afterwards. No liquid N-alkyl aldimine (Ar-CH=N-R) with a measured density or ΔHvap was
  found: the NIST WebBook pages of N-benzylidenemethylamine (622-29-7, a reduced-pressure boiling
  point only), N-benzylidenebutylamine (1077-18-5, no phase data) and N-benzylidenebenzylamine
  (780-25-6, a boiling point only) were read; the ethyl, isopropyl and tert-butyl analogues are not
  in the WebBook; web searches found no measurement.
- **The imine's torsions, fitted** (ORCA B3LYP-D3(BJ)/def2-TZVP, relaxed scans, each point from the
  previous geometry; 5.4 h on this computer):

  | Torsion | Scan | Fitted terms (K kcal/mol, n, δ) | RMSE / max error |
  |---|---|---|---|
  | `ca-ca-ce-n2` (phenyl twist) | 0-180° in 15° steps, 13 points; QM barrier 3.9 kcal/mol at 90°, minima near 30° and 150° | (1.246, 2, 180°), (0.042, 4, 180°) | 0.12 / 0.20 kcal/mol |
  | `ca-ce-n2-hn` (C=N) | 140-220° in 10° steps, 9 points | (7.638, 2, 180°) | 0.20 / 0.39 kcal/mol |

  The C=N term is fitted only within ±40° of planarity, so it describes the bond's flexing, not E/Z
  isomerisation. The impropers `ca-ca-ce-n2` (penalty 37.0) and `ca-ca-ca-ce` (21.9) stay parmchk2
  estimates, labelled. Bundle `20261119-000144-10e1dd`: 3 tasks, 8 cores, 24 h wall time each
  (about 13 h expected); projected 187 SUs (1 ns equilibration), 249 (2 ns), 311 at most (3 ns cap).
  Gas phase done here (3 x 5 ns: <E_pot> 52.45, 52.37, 52.48 kcal/mol).
- Ethyl acetate uses one analog term, opted in and labelled (accepted by the user, 2026-11-18): improper `c3-o-c-os` from the general
  carbonyl improper `X-X-c-o` (parmchk2 penalty 24.5).

## Results: the six liquids (bundle `20261118-205314-b31ae0`, SLURM array 944940; all 18 tasks exit 0)

CPU, 8 cores per task, double precision (every task's provenance: no GPU device, no accelerated
styles). Mean ± SE over 3 replicas; ΔHvap raw (no polarisation correction).

| Liquid | ρ sim (g/cm³) | ρ exp | Dev. | ΔHvap sim (kJ/mol) | ΔHvap exp | Dev. | NPT until settled (ps, per replica) |
|---|---|---|---|---|---|---|---|
| methanol | 0.7528 ± 0.0004 | 0.7872 | −4.37 % | 38.19 ± 0.06 | 37.83 | +1.0 % | 1500, 1750, 1500 |
| ethanol | 0.7798 ± 0.0003 | 0.7853 | −0.71 % | 43.66 ± 0.08 | 42.46 | +2.8 % | 1500, 1750, 2000 |
| acetone | 0.7873 ± 0.0003 | 0.7848 | +0.32 % | 34.65 ± 0.08 | 31.27 | +10.8 % | 1500, 1250, 1500 |
| ethyl acetate | 0.9106 ± 0.0002 | 0.8944 | +1.80 % | 41.93 ± 0.11 | 35.69 | +17.5 % | 1250, 1250, 2250 |
| dimethyl disulfide (303.15 K) | 1.0379 ± 0.0004 | 1.0511 | −1.26 % | 35.81 ± 0.09 | 38.2 | −6.2 % | 1250, 2000, 1250 |
| diethylamine | 0.7179 ± 0.0002 | 0.6993 | +2.65 % | 33.91 ± 0.12 | 31.47 | +7.8 % | 1500, **3000 (cap, not settled)**, 1750 |

- **Diethylamine replica 2 reached the 3 ns cap unsettled** (last block drift 0.18 % against the 0.1 %
  tolerance) and is kept, flagged (`not_settled_replicas`). Its production density, 0.7177, is within
  0.0004 of the other two replicas (0.7179, 0.7180).
- **Cost:** 67.3 h of LAMMPS wall time x 8 cores = 539 SUs (projected 461-767), plus a few minutes of
  start-up per task. Longest task: diethylamine replica 2, 8.0 h.
- Densities fall within 2.7 % for five liquids; methanol is 4.4 % low. ΔHvap is within 3 % for the
  two alcohols, and too high by 8-18 % for diethylamine, acetone and ethyl acetate. Our judgment, not a
  cited result: the RESP HF/6-31G\* charges are meant to be over-polarised for the condensed phase,
  which pushes a raw ΔHvap up; the report keeps it raw as specified.
- Fixed while reading these: the equilibration end was stored in fs labelled ps (LAMMPS `real` units
  print `$(time)` in fs); it is now converted to ps.

## Results: benzophenone imine (bundle `20261119-000144-10e1dd`, SLURM array 945207; all 3 tasks exit 0)

Same protocol and hardware as the six liquids (CPU, 8 cores per task, double precision); 500 molecules,
12,500 atoms; RESP HF/6-31G\* charges; torsions fitted to the ORCA scans. Mean ± SE over 3 replicas;
ΔHvap raw.

| Liquid | ρ sim (g/cm³) | ρ exp | Dev. | ΔHvap sim (kJ/mol) | ΔHvap exp | Dev. | NPT until settled (ps, per replica) |
|---|---|---|---|---|---|---|---|
| benzophenone imine | 1.0836 ± 0.0005 | 1.080 | +0.33 % | 80.56 ± 0.15 | 75.7 ± 1.0 | +6.4 % | 1500, 2500, 1750 |

- Per replica: ρ 1.0843, 1.0839, 1.0826; ΔHvap 80.69, 80.34, 80.65 kJ/mol. Every replica settled
  inside the 3 ns cap; production density drift 0.002-0.003 g/cm³ per ns.
- ΔHvap is 4.9 kJ/mol above experiment, well outside the experiment's ±1.0. The direction matches the
  esters, ketone and amine above; the same judgment applies (RESP HF/6-31G\* charges, raw ΔHvap).
- The experimental density is a supplier value to 3 figures, so +0.33 % is within its stated precision.
- The two analog impropers (`ca-ca-ce-n2` penalty 37.0, `ca-ca-ca-ce` penalty 21.9; opted in) are
  labelled in every task's parameter file.
- **Cost:** 27.4 h of LAMMPS wall time (8.3, 10.6, 8.5 h) x 8 cores = 219 SUs (projected 187-311).
  Replica 2 took longest because its NPT ran 1 ns longer before settling.
- **Benchmark total, seven liquids:** 539 + 219 = 758 SUs.
- **Gas-phase temperature in the records:** `temperature_mean` reads 310-311 K for the imine and
  358 K for methanol. This is LAMMPS's `Temp`, which divides by 3N-3; the Langevin thermostat acts
  on all 3N degrees of freedom. The records now also carry `temperature_thermostat` (`Temp` x
  (3N-3)/3N): within 1.7 K of each task's target (298.15 K, or 303.15 K for dimethyl disulfide)
  for all 21 runs. Only E_pot enters ΔHvap, so no result changes.

## All seven liquids with errors and z-scores (user request 2026-11-20)

z = (simulated − experiment) / sqrt(SE_sim² + u_exp²). (Methanol's density z was −56 here until 2026-11-29: it used u rounded to 0.5 kg/m³; the source states 0.47, which gives −58. The liquid-validation module, ADR-0028 §7, recomputes every value of this table from the stored task folders.) Where two density sources are listed, the experimental value is
their mean (as in the results above) and u_exp is the first source's stated uncertainty; dimethyl disulfide's density and every Majer & Svoboda ΔvapH are given
without one, so their z uses SE_sim alone; the imine density is a 3-figure supplier value, taken as ±5 kg/m³.
<E_pot,gas>: the local gas-phase runs (3 x 5 ns per liquid, Langevin, mean of 3 replicas ± SE); the thermostat
temperatures are within 1.7 K of the target in all 21 runs.

| Liquid | T (K) | ρ sim ± SE (g/cm³) | ρ exp ± u | Dev. | z | ΔvapH sim ± SE (kJ/mol) | ΔvapH exp | Dev. | z | <E_pot,gas> (kcal/mol) |
|---|---|---|---|---|---|---|---|---|---|---|
| methanol | 298.15 | 0.7528 ± 0.0004 | 0.7872 ± 0.0005 | −4.37 % | −58 | 38.19 ± 0.06 | 37.83 | +1.0 % | +6 | 4.010 ± 0.014 |
| ethanol | 298.15 | 0.7798 ± 0.0003 | 0.7853 ± 0.0005 | −0.71 % | −10 | 43.66 ± 0.08 | 42.46 | +2.8 % | +15 | −19.609 ± 0.019 |
| acetone | 298.15 | 0.7873 ± 0.0003 | 0.7848 ± 0.0002 | +0.32 % | +7 | 34.65 ± 0.08 | 31.27 | +10.8 % | +42 | −4.348 ± 0.019 |
| ethyl acetate | 298.15 | 0.9106 ± 0.0002 | 0.8944 ± 0.0003 | +1.80 % | +43 | 41.93 ± 0.11 | 35.69 | +17.5 % | +57 | −59.997 ± 0.026 |
| dimethyl disulfide | 303.15 | 1.0379 ± 0.0004 | 1.0511 (none) | −1.26 % | −34 | 35.81 ± 0.09 | 38.2 | −6.2 % | −27 | −0.181 ± 0.021 |
| diethylamine | 298.15 | 0.7179 ± 0.0002 | 0.6993 ± 0.0007 | +2.65 % | +25 | 33.91 ± 0.12 | 31.47 | +7.8 % | +20 | −33.953 ± 0.028 |
| benzophenone imine | 298.15 | 1.0836 ± 0.0005 | 1.080 ± 0.005 | +0.33 % | +0.7 | 80.56 ± 0.15 | 75.7 ± 1.0 | +6.4 % | +5 | 52.432 ± 0.032 |

The z-scores are large because the sampling errors are small (3 replicas of 2 ns): every deviation but the imine's
density is resolved, and what remains is the force field's own error (GAFF2 with RESP HF/6-31G\* charges, raw
ΔvapH), not noise.

**SUs:** the two arrays used 539 + 219 = 758 SUs (LAMMPS wall time x 8 cores). The pilot, the speed tests and the
ethanol test were charged too (their estimates are above; the charged amounts were not recorded here). The remaining
balance of the allocation is visible only on the cluster (for example `balance`, or the site's equivalent, on the
login node); MolForge has no access to it.

## Polarisation-corrected ΔvapH (user request 2026-11-22; `scripts/polarisation_correction.py`, `docs/benchmark_polarisation.json`)

**Method.** The polarisation correction of Berendsen, Grigera & Straatsma (J. Phys. Chem. 1987, 91, 6269; the SPC/E
correction). A fixed-charge model keeps its condensed-phase dipole in the gas phase. The cost of polarising a molecule
from its gas dipole to the model's dipole is subtracted from the raw value:

E_pol = (μ_liq − μ_gas)² / (2α),   ΔvapH(corrected) = ΔvapH(raw) − E_pol

with α as a polarisability volume. In kcal/mol, with μ in e·Å and α in Å³: 332.0637 (Δμ)² / (2α). As a check, water
with 2.35 / 1.85 D and 1.445 Å³ gives SPC/E's 1.25 kcal/mol.

- **μ_liq**, the model's dipole in the liquid: |Σ qᵢ rᵢ| of every molecule in the final configuration of each liquid
  task (500 molecules × 3 replicas, unwrapped with their image flags), mean ± SE of the 3 replicas. This samples the
  conformations the liquid visits. The RESP dipole at the single HF minimum (last column of the second table) differs
  for the flexible molecules: diethylamine 1.08 D at its minimum against 1.55 D averaged over the liquid.
- **μ_gas and α:**
  - Experimental values from NIST CCCBDB (per-molecule experimental pages, https://cccbdb.nist.gov/exp2x.asp, read
    2026-11-22) where it lists them.
  - Otherwise QM: ORCA B3LYP-D3(BJ)/def2-TZVPD single point at the RESP geometry, giving the dipole and the isotropic
    static polarisability (coupled-perturbed SCF).
  - QM was run for all seven molecules. Where both exist, it agrees with experiment within 3.5 % for α and within 0.12
    D for μ, except diethylamine. There, the experimental 0.92 D is a dielectric measurement averaged over conformers,
    and the QM 0.63 D is one conformer; the experimental value is used.
- **Sources of the CCCBDB values:**
  - Dipoles: methanol, Sastry, Lees & Van der Linde 1981 (microwave); ethanol, Kakar & Quade 1980 (microwave; CCCBDB
    also lists 1.520 D for CH₃CHDOH); acetone, ethyl acetate and diethylamine, NSRDS-NBS 10 (Nelson, Lide & Maryott
    1967).
  - Polarisabilities: Gussoni, Rui & Zerbi 1998 (a compilation), and for ethanol Gray & Gubbins 1984 (a textbook
    value).
  - CCCBDB has no dipole or polarisability for dimethyl disulfide or benzophenone imine, and no polarisability for
    diethylamine. These use QM.
- **Uncertainty:** the SE of E_pol carries only the SE of μ_liq, because CCCBDB gives no uncertainty for μ_gas or α.

| Liquid | μ liquid, model (D) | μ gas (D) | α (Å³) | E_pol (kJ/mol) | ΔvapH raw | ΔvapH corrected | exp | Dev. raw | Dev. corrected |
|---|---|---|---|---|---|---|---|---|---|
| methanol | 2.284 ± 0.003 | 1.67 (exp) | 3.21 (exp) | 3.51 | 38.19 ± 0.06 | 34.68 ± 0.07 | 37.83 | +1.0 % | -8.3 % |
| ethanol | 2.204 ± 0.005 | 1.68 (exp) | 5.11 (exp) | 1.63 | 43.66 ± 0.08 | 42.03 ± 0.09 | 42.46 | +2.8 % | -1.0 % |
| acetone | 3.291 ± 0.003 | 2.88 (exp) | 6.27 (exp) | 0.81 | 34.65 ± 0.08 | 33.84 ± 0.08 | 31.27 | +10.8 % | +8.2 % |
| ethyl acetate | 2.245 ± 0.009 | 1.78 (exp) | 8.62 (exp) | 0.75 | 41.93 ± 0.11 | 41.18 ± 0.11 | 35.69 | +17.5 % | +15.4 % |
| dimethyl disulfide (303 K) | 2.421 ± 0.003 | 2.03 (QM) | 11.10 (QM) | 0.41 | 35.81 ± 0.09 | 35.40 ± 0.09 | 38.2 | -6.3 % | -7.3 % |
| diethylamine | 1.553 ± 0.002 | 0.92 (exp) | 9.75 (QM) | 1.24 | 33.91 ± 0.12 | 32.67 ± 0.12 | 31.47 | +7.8 % | +3.8 % |
| benzophenone imine | 2.768 ± 0.003 | 1.74 (QM) | 24.39 (QM) | 1.32 | 80.56 ± 0.15 | 79.24 ± 0.15 | 75.7 | +6.4 % | +4.7 % |

| Molecule | μ QM (D) | μ exp (D) | α QM (Å³) | α exp (Å³) | μ RESP at its HF minimum (D) |
|---|---|---|---|---|---|
| methanol | 1.673 | 1.672 | 3.234 | 3.210 | 2.244 |
| ethanol | 1.614 | 1.679 | 5.123 | 5.112 | 2.282 |
| acetone | 2.925 | 2.880 | 6.326 | 6.270 | 3.121 |
| ethyl acetate | 1.901 | 1.780 | 8.925 | 8.620 | 2.341 |
| dimethyl disulfide | 2.032 | not in CCCBDB | 11.099 | not in CCCBDB | 2.344 |
| diethylamine | 0.627 | 0.920 | 9.746 | not in CCCBDB | 1.080 |
| benzophenone imine | 1.735 | not in CCCBDB | 24.387 | not in CCCBDB | 2.087 |

**What it changes.**
- **Neither column is the "true" force-field value.** The raw column ignores the polarisation cost that a fixed-charge
  model pays without being charged for it. The corrected column applies a single-dipole estimate of that cost, which
  is approximate. It assumes linear polarisation by a uniform field, takes α from a different source than the model,
  and is not part of the model's energy. Both are reported side by side so a reader can judge the force field either
  way.
- The correction is 0.4–3.5 kJ/mol. Methanol is the largest, because its gas dipole is small and its polarisability
  smallest. It moves methanol from +1.0 % to −8.3 %, and ethanol from +2.8 % to −1.0 %. **For methanol the correction
  overshoots:** from slightly above experiment it lands 8 % below. Its liquid dipole is 0.61 D above the gas dipole
  and its α is only 3.2 Å³, so the quadratic correction is large. Its raw value is the closer of the two.
- **Ethyl acetate stays +15.4 % too high after the correction (+17.5 % raw).** Its correction is only 0.75 kJ/mol, so
  the ester over-binding is not a polarisation artefact. It is the force field's ester interaction (GAFF2 with RESP
  HF/6-31G\* charges, and the analog ester improper), and acetone (+8.2 % corrected) points the same way for the
  carbonyl. That matters for transesterification networks, which are full of esters (Phase 3b.3; noted in the manual,
  Chapter 4).
- Dimethyl disulfide stays too low (−7.3 %), and the corrected diethylamine (+3.8 %) and imine (+4.7 %) are closer.
- **Benzophenone imine as a liquid-phase check of the fitted C=N torsions** (user, 2026-11-22). The imine ran with its
  two torsions fitted to ORCA scans (`ca-ca-ce-n2`, `ca-ce-n2-hn`; parmchk2's estimates had penalties 551 and 160). Its
  liquid density is +0.33 % (within the 3-figure supplier value) and its ΔvapH +6.4 % raw, +4.7 % corrected, in the
  range of the other liquids. ΔvapH and density test mainly the intermolecular terms. The torsions enter through the
  conformations the molecules adopt, so this is a consistency check that the fitted terms give a normal liquid, not a
  direct test of the torsion barriers. The barriers were checked against the QM scans themselves (RMSE 0.12 and 0.20
  kcal/mol).

## Cost: the pilot (SLURM job 944587) and the budget

**Pilot:** 6 of 6 tasks exit 0; GPU device `NVIDIA A100-PCIE-40GB ... (Mixed Precision)` recorded by
every task; `lj/cut/coul/long` and `pppm` on the GPU; 1 MPI task x 1 core. Speed of the liquid NPT:

| Box | Atoms | ns/day (A100, 1 rank, 1 core) |
|---|---|---|
| methanol | 3,000 | 87.2 |
| ethanol | 4,500 | 60.3 |
| acetone | 5,000 | 47.1 |
| ethyl acetate | 7,000 | 32.1 |
| dimethyl disulfide | 5,000 | 72.9 |
| diethylamine | 8,000 | 31.4 |
| benzophenone imine (not run) | 12,500 | about 19, extrapolated (all boxes ran near 240,000 atom ns/day) |

**Charging:** SLURM charges by elapsed time: job 900001's 18 s run cost 0.39 SU. Its estimate gives
64 SU per hour for 1 GPU and 1 core (the same as a 64-core node), so what a whole node or 16 cores
cost is not yet known; the speed-test bundle answers it.

**Gas phase:** all 18 runs (6 liquids x 3 replicas x 5 ns) ran on this computer in 3.5 minutes.

**Projected SUs** (64 SU per task-hour, the pilot's speeds; the equilibration end is detected, so its
length is known only after the run):

| Option (accuracy cost) | Equil. 1 ns | 2 ns | 4 ns (cap) | + imine (1 ns / 2 ns) |
|---|---|---|---|---|
| base: 3 replicas, 2 ns production | 1,754 | 2,335 | 3,496 | +732 / +970 |
| (i) 2x throughput per GPU (none) | 877 | 1,167 | 1,748 | +366 / +485 |
| (i) 3x throughput per GPU (none) | 585 | 778 | 1,165 | +244 / +323 |
| (iii) 1 ns production (SE about 1.4x larger) | 1,173 | 1,754 | 2,915 | +489 / +727 |
| (iv) 2 replicas (a weaker error bar from 2 values) | 1,169 | 1,556 | 2,331 | +488 / +647 |
| (iii) + (iv) | 782 | 1,169 | 1,944 | +326 / +485 |

(ii) CPU nodes: not yet measured (the speed-test bundle has a 64-core job).

**Speed tests** (bundle `20261118-182833-5b6834`, under about 35 SUs): on one GPU with 16 cores,
methanol and diethylamine 50 ps each as in the pilot, with 4 OpenMP threads, with 4 MPI ranks sharing
the GPU, and 3 replicas at once on the GPU; the same on a 64-core CPU node; and a 2-minute 4-GPU probe
whose SU estimate shows how a whole node is charged. `scripts/charge_benchmark.py PROJECT analyse`
on its results gives the measured version of the table above.

### Speed tests, round 1 (jobs 944660 GPU, 944661 CPU, 944662 probe; all exit 0)

50 ps NPT from the pilot's final states. ns/day:

| Case | methanol (3,000 atoms) | diethylamine (8,000) |
|---|---|---|
| 1 GPU, 1 rank, 1 core (the pilot set-up) | 89.0 | 31.1 |
| 1 GPU, 1 rank, 4 OpenMP threads | 99.6 | 53.8 |
| 1 GPU, 4 MPI ranks sharing it | 28.0 | 24.6 |
| (i) 3 replicas at once on 1 GPU (4 threads each), total | 13.4 (4.4 each) | 43.0 (13.4-15.0 each) |
| (ii) CPU node, 64 MPI ranks (`single` partition) | 151.2 | 69.0 |

**Charging, from the SU estimates:** 1 GPU with 16 cores for 1 h: 64 SU (the same as 1 GPU and 1 core);
4 GPUs with 64 cores for 2 min: 8.53 SU (256 SU/h). The GPU partition charges **64 SU per GPU hour**,
cores free (up to 16 per GPU). A 64-core CPU node for 30 min: 32 SU, also 64 SU per hour; whether a
smaller CPU request costs less (per core) is not yet known.

- **(i) does not work here:** three replicas on one GPU run slower in total than one alone (methanol
  6.6 times slower in total). Ruled out.
- **More threads per GPU is free:** 4 OpenMP threads give +12 % (methanol) and +73 % (diethylamine).
- **(ii) the CPU node is the cheapest per ns** at the same 64 SU/h: methanol 10.2 SU/ns (GPU with 4 threads
  15.4, pilot 17.3), diethylamine 22.3 (28.5, 49.3). It runs in double precision, recorded in each run's
  provenance in place of the GPU's mixed precision.

**Projected SUs, measured options** (six liquids; methanol and diethylamine measured, the other four
interpolated by atom count; in brackets, if those four gain only as much as methanol):

| Option | Equil. 1 ns | 2 ns | 4 ns (cap) | imine (1 / 2 ns) |
|---|---|---|---|---|
| GPU, pilot set-up | 1,753 | 2,334 | 3,495 | 732 / 975 |
| GPU, 4 threads | 1,202 (1,427) | 1,601 (1,900) | 2,397 (2,845) | 424 / 564 |
| (ii) CPU node | 879 (971) | 1,170 (1,293) | 1,752 (1,936) | 331 / 440 |
| (ii) + (iii) 1 ns production | 588 (650) | 879 (971) | 1,461 (1,614) | 221 / 331 |
| (ii) + (iv) 2 replicas | 586 (647) | 780 (862) | 1,168 (1,290) | 220 / 293 |
| (ii) + (iii) + (iv) | 392 (433) | 586 (647) | 974 (1,076) | 147 / 220 |

The imine column uses diethylamine's measured gain on its pilot-extrapolated speed (about 19 ns/day).

**Round 2** (bundle `speed-tests-2`, `charge_benchmark.py PROJECT speed JOB --round 2`): 1 GPU with 8 and
16 threads; CPU runs on 8, 16 and 32 cores, each its own job, so the SU estimates show whether the CPU
partition charges per core. On fewer cores each run is slower but, if charged per core, cheaper per ns.

### Speed tests, round 2 (bundle `20261118-202101-bc5844`, jobs 944878-81; all exit 0)

**The CPU partition charges per core: 1 SU per core hour** (8 cores x 40 min: 5.33 SU; 16: 10.67;
32: 21.33). ns/day and SU per ns:

| Case | methanol ns/day | SU/ns | diethylamine ns/day | SU/ns |
|---|---|---|---|---|
| CPU, 8 cores | 40.6 | 4.7 | 15.2 | 12.6 |
| CPU, 16 cores | 67.0 | 5.7 | 27.0 | 14.2 |
| CPU, 32 cores | 124.3 | 6.2 | 51.2 | 15.0 |
| CPU, 64 cores (round 1) | 151.2 | 10.2 | 69.0 | 22.3 |
| 1 GPU, 8 threads | 96.1 | 16.0 | 57.7 | 26.6 |
| 1 GPU, 16 threads | 78.2 | 19.6 | 54.7 | 28.1 |
| 1 GPU, 4 threads (round 1, the best for methanol) | 99.6 | 15.4 | 53.8 | 28.5 |

Eight-core CPU runs cost a third of the pilot's GPU set-up per ns, with the longest task (diethylamine,
4 ns equilibration) about 10 h, well inside the partition's 7-day limit.

**Projected SUs, 8 cores per task** (six liquids; brackets: if the four unmeasured liquids gain only as
much as methanol; wall time of the longest task):

| Option | Equil. 1 ns | 2 ns | 4 ns (cap) | imine (1 / 2 / 4 ns) |
|---|---|---|---|---|
| full spec: 3 replicas, 2 ns production | 461 (472), 5 h | 614 (629), 6 h | 919 (942), 10 h | 187 / 249 / 373 |
| full spec, equilibration cap 3 ns | 461 | 614 | 767 at most (cap 3 ns) | 187 / 249 / 311 |
| (iii) 1 ns production | 308 (316) | 461 (472) | 766 (785) | 125 / 187 / 311 |
| (iv) 2 replicas | 307 (315) | 409 (419) | 613 (628) | 125 / 166 / 249 |

## OPLS-AA through foyer (ADR-0022 step 2; bundle `20261124-154532-29460d`, exported 2026-11-24, not yet run)

- **Molecules and protocol.** The same six liquids, protocol and hardware as the GAFF2 run (`20261118-205314-b31ae0`,
  8 CPU cores per task). Benzophenone imine is left out: foyer's OPLS-AA has no type for its imine N.
- **Force field.** Typed by foyer 1.3.0 (`oplsaa.xml` sha256 `c78ccb76…`), with the published atom-type charges, not
  RESP; geometric mixing; 1-4 at 0.5/0.5; `dihedral_style opls`; no impropers (foyer's file has none).
- **Reference check.** Before export: LAMMPS on MolForge's files reproduces OpenMM on foyer's parametrisation within
  6×10⁻⁵ kcal/mol per term (ADR-0022, "As built: step 2").
- **Gas phase.** Local: `results/gas_local_oplsaa/`, 18 runs of 5 ns.
- **Cost.** Projected 538.6 SUs on hpc_alloc_A: the GAFF2 run's measured cost for these liquids.

When the results come back: `scripts/charge_benchmark.py PROJECT analyse JOB_ID --ff oplsaa`, then the comparison
against GAFF2 and experiment, with raw and polarisation-corrected ΔvapH (ADR-0022 decision 3).

## Bundles

- Pilot: `20261118-173833-ba7a66` (ran as job 944587). Speed tests: `20261118-182833-5b6834` (jobs 944660-2); round 2: `20261118-202101-bc5844`.
- **Final array: `20261118-205314-b31ae0`** (user decision 2026-11-18: the full spec, 3 replicas and 2 ns
  production, on 8-core CPU runs, equilibration cap 3 ns): 18 tasks, partition `single`, 8 cores, 14 h wall
  time each (the longest is expected to take about 8 h). Projected 461 SUs if every box settles in 1 ns,
  614 at 2 ns, at most 767 at the cap. The imine follows as its own bundle once its torsions are fitted.
- The cluster array holds liquid boxes only; the gas phase runs on this computer (`run_gas_local`).
- One SLURM job array; each task unpacks its files into `tNN/`, runs the gas phase on the CPU and the
  liquid on the GPU, and writes its own exit code and status; `status.sh` lists them all.
- Before export, every task's inputs pass a LAMMPS dry run here (`-skiprun`); the whole chain (export,
  the job script for each array task with the local LAMMPS, analysis, Import Results) is tested.
