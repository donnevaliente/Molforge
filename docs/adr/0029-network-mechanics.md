# ADR-0029: Network mechanics: tensile test, elastic constants, shape-memory cycle

**Status:** Accepted 2026-11-29. The user's go-ahead after the results of ADR-0028 steps 2–4, and the rules the
user set on 2026-11-29 (ADR-0028, *The new modules*). Each protocol is a property module of ADR-0028, so it has
`needs`, analysis settings with re-analysis, labels, a feasibility estimate, its report, and a worked example in
Chapter 13. The defaults below are MolForge's own choices, every one a setting; the user's rules are marked
**(user)**.

## Context

Network mechanics is the user's first priority (2026-11-29), before interfaces and liquids. The step-strain lesson
of docs/phase3b.md §19 applies to all three protocols: at a few thousand atoms, the scatter between networks can
hide a signal of a few MPa. So each protocol starts with its feasibility estimate, and its replicas are separate
networks.

## Decision

### 1. Tensile test (`tensile`)

**Jobs, per replica (one):**

- NPT at T (`heat_equilibrate`), then a constant engineering strain rate along x (`uniaxial`, `fix deform x erate`).
- The side directions y and z are held at P by the barostat **(user)**, so the sides contract freely and Poisson's
  ratio is measured. The barostat is not volume conserving.
- One axis per replica: the three axes of one network are not independent **(user)**, so replicas are separate
  networks (ADR-0023).
- The file `tensile_<tag>.dat` holds the strain, the stress diagonal and the box lengths, every `out_ps`.

| Setting | Default | Note |
|---|---|---|
| T, P | 300 K, 1 atm | |
| rate | 0.2 /ns (2 × 10⁸ s⁻¹) | in every result **(user)**; MD rates are 10⁶–10⁹ times an experiment's |
| strain_max | 0.15 | |
| out_ps | 1 ps | |

**Analysis:**

| Quantity | How it is measured |
|---|---|
| Young's modulus E | Least-squares slope of σ_xx against ε_x over [0, `fit_strain`] (default 0.02). |
| Poisson's ratio ν | −d ln(1 + ε_lateral) / d ln(1 + ε_x) over [0, `poisson_strain`] (default 0.02), the mean of y and z. |
| Yield | The first maximum of the stress, after averaging over `smooth_strain` (default 0.005). If the stress only rises, "no yield within the strain range" (a rubber). |
| Peak stress | The largest smoothed stress. |

Per replica, then mean ± SE over the networks. The labels give the strain rate in s⁻¹, T, the pulling axis and
"sides at P (barostat)".

**Feasibility:**

- **Thermal part:** from the σ_xx noise of an NPT pilot at T. For a slope fitted over a strain range Δε covered in a
  time t, SE(E) ≈ √12 · SE_σ(t) / Δε.
- **Scatter between replicas:** from the registry (no reference case yet).
- **Signal:** a measured E with its source (`references.json` key `youngs_modulus`), or an earlier group;
  otherwise unknown.

### 2. Elastic constants (`elastic_constants`)

**Jobs, per replica (one):** NPT at T and the box set to its mean volume, then 12 strained states (`strain_state`).

- **The strains:** ±ε (default 0.01) for each of the six Voigt components. Each state starts from the same
  equilibrated box (restored from `eq.data`) and is made triclinic. A normal strain scales one length; a shear
  strain tilts by ε times the box length, so ε is the engineering shear strain.
- **At temperature** (the default) **(user):** NVT for `eq_ps` (20 ps), then the stress tensor averaged over
  `avg_ps` (100 ps), written every 0.1 ps to `elastic_<tag>.dat`.
- **At 0 K** (`minimise` = 1): each strained box is minimised and its stress read once. The result is labelled
  **"0 K, minimised"** **(user)**.
- **No Born / fluctuation route** **(user).**

**Analysis:**

- C_ij = [σ_i(+ε_j) − σ_i(−ε_j)] / 2ε, with σ = −P, in GPa.
- Each stress has its block SE, from which each C_ij gets its own SE.
- C is symmetrised. Its asymmetry, max |C_ij − C_ji| against its SE, is reported as a check, because a large
  asymmetry means noise or a box that was not at equilibrium. The threshold is 3 SE, because the largest of 15
  pairs exceeds 2 SE by chance too often.
- From C and its inverse S: the bulk and shear moduli as the Voigt, Reuss and Hill averages, and E and ν from Hill.

**Feasibility:**

- SE(C_ij) = √2 · SE_σ(avg_ps) / 2ε, from the noise pilot.
- The signal is a reference modulus with its source, or an earlier group; otherwise the smallest resolvable C.

### 3. Shape-memory cycle (`shape_memory`)

**Jobs, per replica: two, *off* and *on*,** with the exchange reactions **(user).** Both start from the same
network.

**The cycle** **(user):** heat above Tg → deform → cool under load → unload → reheat.

1. NPT at `T_high` (`heat_equilibrate`).
2. **Deform** at `T_high` to ε_m along x at `rate`, the sides at P.
3. **Hold** at `T_high` for `hold_ps` at fixed strain. This is where exchange relaxes the stress.
4. **Cool under load** to `T_low` over `cool_ps`, still at fixed strain.
5. **Unload** at `T_low`: x is free at P for `unload_ps`. The mean strain over its last half is ε_u.
6. **Reheat** to `T_high` over `reheat_ps`, free at P, then hold `recover_ps`. The mean strain over its last half
   is ε_p.

**How it runs:**

- One stage, `sm_cycle`, runs all five phases (2–6). Each phase is a column of `sm_<tag>.dat`, so the analysis reads
  the phase from the file.
- The pressure is controlled by `fix press/berendsen` on the free directions, in both jobs, with the thermostat on
  the integrator. `fix bond/react`'s stabilisation needs its own integration group, and a Nosé–Hoover barostat on a
  subgroup is not reliable. Berendsen gives the right mean pressure, not the right volume fluctuations, which a
  strain measured as a mean does not need. The record and the labels say so.
- The Berendsen barostat assumes a bulk modulus, a setting (`bulk_modulus`, 30,000 atm ≈ 3 GPa, a polymer's order),
  which sets only how fast the pressure is corrected. LAMMPS's default of 10 atm made the vitrimer's box blow up in
  the smoke test: each correction was thousands of times too large.

| Setting | Default |
|---|---|
| T_high, T_low | 600 K, 300 K |
| strain (ε_m) | 0.30 |
| rate | 1 /ns |
| hold_ps | 200 |
| cool_ps | 300 |
| unload_ps | 200 |
| reheat_ps | 300 |
| recover_ps | 500 |

- **The temperature gate:** T_high must be at least Tg + 50 K, and T_low at most Tg − 50 K. Tg comes from the
  project's Tg scan, or a value with its source. Below the margins the export asks for a confirmation, as for
  stress relaxation.
- **Analysis:**
  - shape fixity R_f = ε_u / ε_m, and recovery R_r = (ε_m − ε_p) / ε_m, the first cycle in the usual definitions
    (Lendlein and Kelch 2002);
  - each per replica, with SEs from the block errors of the strain means;
  - exchange on against off, paired by network, under the three-outcome rule (2 SE).
- **Feasibility:**
  - the SEs of ε_u and ε_p from the strain noise of an NPT pilot at `T_high`;
  - the scatter between replicas from the registry;
  - the signal of on against off is unknown, so the check gives the smallest resolvable difference in R_f and R_r.

### 4. Shared

- **Registered** in `PROTOCOLS` and `PROPERTIES`, with the smoke test's scaling and expected outputs, and in the
  Property panel's curves (σ–ε, and the strain against time through the phases).
- **The noise pilot** also records the box lengths, so a strain's noise can be measured.
- **Worked examples in Chapter 13:** the tensile test and the elastic constants on the epoxy network of §13.7, and
  the shape-memory cycle on the vitrimer of §13.8. Each is run here with short lengths and goes through its
  feasibility check.

## Alternatives

- **Volume-conserving tension**, as in step strain. Rejected for the tensile test: Poisson's ratio would be 0.5 by
  construction **(user: barostat in the side directions).**
- **Elastic constants from strain fluctuations or the Born term.** Rejected **(user).**
- **Three axes of one network as three samples.** Rejected **(user).**
- **A Nosé–Hoover barostat in the shape-memory cycle.** Rejected: it does not work with bond/react's integration
  group (§3).

## Consequences

- Every mechanics result names its strain rate (tensile), or its temperature or "0 K, minimised" (elastic
  constants).
- Shape memory compares exchange on with off on the same networks, with the same barostat in both jobs.
- Each protocol says before export whether its signal is resolvable at the box size.

## As built (2026-11-29)

**What was built:**

- **Stages** `uniaxial`, `strain_state` and `sm_cycle`, with their smoke-test scaling and expected outputs.
- **Protocols** `tensile`, `elastic_constants` and `shape_memory`, and their modules in `core/properties/`
  (`tensile.py`, `elastic.py`, `shape_memory.py`).
- **The shape-memory temperature gate** in `export.check_tg`, and the reference `youngs_modulus` in
  `references.json`.
- **Tests:** `tests/test_mechanics.py` checks each analysis on synthetic output with a known answer (an isotropic C,
  a σ–ε curve with a known E, ν and yield, a cycle with known strains). The argon smoke test runs all four jobs
  through LAMMPS, the elastic constants at T and minimised.

**What the first real runs found** (Chapter 13 §13.15, one network each, short lengths):

- **The elastic constants** with PPPM stopped in their smoke test. After the box turns triclinic, LAMMPS needs
  `kspace_style` again, so the stage now repeats the system's kspace lines. The argon test has no long-range
  solver and could not show this.
- **The shape-memory cycle** blew up in its smoke test on the vitrimer. `fix press/berendsen` assumes a bulk modulus
  of 10 atm, so each correction was thousands of times too large. The barostat now takes `bulk_modulus`
  (30,000 atm).
- **The cycle's measured strain** first shared its name with the strain setting, so the deformation ran 0 steps. It
  is now `_eps`.
- **The dry-run validation** of a local run scaled the box by 0 wherever the volume is averaged, because nothing is
  averaged in a dry run. This is older than today and affected step strain too. The factor is now guarded.
- **The epoxy tensile test** (1520 atoms, 10⁹ s⁻¹, 50 ps of equilibration) started at −64 ± 8 MPa, and its sides
  lagged the extension for about 2 % strain. Two checks now report both, and fit-start settings let a re-analysis
  fit later: E 6.83 ± 0.97 GPa from 0 to 0.02, and 4.89 ± 0.53 GPa from 0.01 to 0.04.
- **The epoxy elastic constants** (20 ps per box) were not resolved: G (Hill) came out −0.17 GPa. The strained
  boxes' stresses differed by tens of MPa where they should not have, which 20 ps block errors do not show. The
  **isotropy null test** was added for this: the 12 constants an isotropic network does not have measure the real
  noise (0.78 GPa here, 2.2 times the block SE). With the stability and symmetry checks, the report says the run is
  not resolved before any modulus.
- **The shape-memory feasibility check** on the vitrimer: the smallest resolvable on − off difference is 0.0065 in
  R_f and 0.0041 in R_r. That is from thermal noise alone, a lower bound: no group exists yet for the scatter
  between networks.
