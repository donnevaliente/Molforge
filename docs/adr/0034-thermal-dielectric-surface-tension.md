# ADR-0034: Thermal conductivity, dielectric constant, surface tension

**Status:** Accepted 2026-12-05: the user took the recommended option of each question (*Answers*, at the
end). Proposed 2026-12-05. Roadmap Phase 7.1–7.3 (`docs/roadmap.md`): the first three properties of the
deferred list (ADR-0028's plan of 2026-11-29; ADR-0033's "then the deferred list"). Each is a property module
(ADR-0028) with its protocol, analysis, feasibility check, report, re-analysis and a Chapter 13 example.

## Context

**What exists that these reuse:**
- **The transport stage** (`transport_produce`, ADR-0033): settle under NPT, scale the box to the mean volume, then an
  NVT production that writes per-step quantities to a file through `fix ave/time`. The analysis runs here from the
  files, so it can change without a rerun.
- **Replicas and the noise registry** (ADR-0028 §4): the SE between replicas, learned from the first group.
- **The non-bonded policy** (`ff/nonbonded.py`, ADR-0006): `lj/cut/coul/long` with tail corrections by default;
  `pppm/disp` (Ewald-summed dispersion) offered where a box has an interface.

**Three cautions:**
1. **Thermal conductivity in a molecular system needs the right heat flux.** LAMMPS's `compute heat/flux` with the
   ordinary per-atom stress is wrong for angle, dihedral and improper terms; the centroid form
   (`compute centroid/stress/atom`) is the correct one for molecules (Surblys, Matsubara, Kikugawa and Ohara, Phys.
   Rev. E 2019, 99, 051301). Classical MD also gives every vibrational mode its full k_B T, so a polymer's computed
   κ includes high-frequency modes that are frozen at room temperature: the result is labelled classical.
2. **A fixed-charge model has no electronic polarisation.** The dipole-fluctuation route gives the static dielectric
   constant of the model, which lacks the electronic part (ε∞ about 2 for organics). In a glassy network the dipoles
   barely reorient within a run, so ε from fluctuations there is not converged and is refused or labelled.
3. **Surface tension depends on the dispersion cutoff.** A slab is inhomogeneous, so the bulk tail correction does not
   apply; `pppm/disp` removes the cutoff dependence (Isele-Holder, Mitchell and Ismail, J. Chem. Phys. 2012, 137,
   174107).

## Decision (proposed)

### 1. Thermal conductivity (`thermal_conductivity`)

- **Two routes (⚑ a):**
  - **Reverse non-equilibrium MD** (Müller-Plathe, J. Chem. Phys. 1997, 106, 6082; LAMMPS `fix
    thermal/conductivity`): kinetic-energy swaps between two slabs impose a heat flux along z; κ = flux / gradient
    from the steady temperature profile, its linear parts fitted away from the swap slabs. Robust for amorphous
    polymers and networks; the swap rate is checked to keep ΔT within 5–20 K.
  - **Green–Kubo** on the heat-flux autocorrelation with the centroid stress (caution 1), integrated like the
    viscosity (many replicas, running integral, the cut stated). Better for liquids; noisier.
- **Box length:** rNEMD κ depends on L_z for crystals; for amorphous systems the dependence is small but checked by a
  second length when the feasibility check says it is resolvable (extrapolation in 1/L, Schelling, Phillpot and
  Keblinski, Phys. Rev. B 2002, 65, 144306).
- **Defaults:** rNEMD, a box elongated 3× along z, 1 ns to steady state then 2 ns averaged, 3 replicas.

### 2. Dielectric constant (`dielectric_constant`)

- **Route:** the total dipole moment M of the box every 10 fs in NVT; ε = 1 + (⟨M²⟩ − ⟨M⟩²) / (3 ε₀ V k_B T), for
  Ewald sums with conducting boundary conditions (Neumann, Mol. Phys. 1983, 50, 841). The running value of ε against
  time is reported, since its convergence is slow (nanoseconds for polar liquids).
- **The electronic part (⚑ b):** report the model's ε as computed; optionally ε + (ε∞ − 1) with ε∞ from a refractive
  index the user gives with its source, labelled. Never a built-in ε∞.
- **Scope:** liquids and uncured mixtures; networks below Tg refused with the reason (caution 2), unless the user
  asks for the labelled value.
- **Defaults:** 3 replicas × 5 ns, M every 10 fs.

### 3. Surface tension (`surface_tension`)

- **Route:** the settled liquid box placed in a cell elongated along z (two free surfaces), NVT; γ = (L_z / 2) ⟨P_zz
  − (P_xx + P_yy) / 2⟩ (Kirkwood and Buff 1949), with the density profile written to check that both interfaces are
  sharp and the slab's middle reaches the bulk density.
- **Dispersion (⚑ c):** `pppm/disp` (recommended); or the cutoff with no correction, labelled.
- **Defaults:** slab thickness ≥ 4 nm, vacuum 2× the slab, 0.5 ns equilibration and 2 ns averaged, 3 replicas.

### 4. Shared

- Each module: `needs`, an analysis schema, a feasibility check from a pilot (the SE of the quantity against its
  expected size), a report section, `molforge reanalyse`, the smoke test shrinking its stages.
- **References:** `references.json` keys `thermal_conductivity`, `dielectric_constant`, `surface_tension`, each with
  source and temperature; none shipped until the user supplies or accepts them (as ADR-0033 ⚑ e).

## Alternatives

- **eHEX** (Wirnsberger, Frenkel and Dellago, J. Chem. Phys. 2015, 143, 124104) instead of rNEMD: an imposed flux by
  heat sources and sinks, with less disturbance of the velocity distribution. Offered later if rNEMD's swaps prove
  too disruptive.
- **Approach-to-equilibrium** thermal conductivity: cheap but model-dependent in its fit; not proposed.
- **Polarisable models** (Drude) for ε: beyond GAFF2's family; a separate decision.
- **Test-area method** for γ: equivalent in principle, more runs; not proposed.

## Consequences

- **Cost (estimates from the speed registry, about 4,500 atoms):** κ by rNEMD with a 3× box (about 13,500 atoms):
  3 replicas × 3 ns, roughly 150–250 SUs; ε: 3 × 5 ns of a 4,500-atom liquid, roughly 150 SUs; γ: 3 × 2.5 ns,
  roughly 100 SUs plus the `pppm/disp` overhead (often 1.5–2× the PPPM cost).
- **New LAMMPS needs:** `fix thermal/conductivity` (core), `compute centroid/stress/atom` (core since 2020) and
  `kspace_style pppm/disp` (KSPACE). The preflight checks the cluster's build for each (ADR-0024).

## Questions for the user (answered below)

- **⚑ a. Thermal-conductivity route:** (1) rNEMD by default for every system, Green–Kubo as an option for liquids
  (recommended); (2) Green–Kubo by default; (3) both always, compared.
- **⚑ b. Dielectric constant's electronic part:** (1) the model's ε only, plus the labelled ε∞ correction when the user
  gives a refractive index with its source (recommended); (2) the model's ε only.
- **⚑ c. Surface tension's dispersion:** (1) `pppm/disp` by default (recommended); (2) the plain cutoff, labelled.
- **⚑ d. Worked examples:** (1) ethanol for all three (κ, ε and γ have well-measured values; reuses §13.18's model)
  plus κ of the §13.7 epoxy network (recommended); (2) another liquid of the seven.

## Answers (user, 2026-12-05)

"Go ahead with your recommendations":
- **⚑ a:** (1) rNEMD by default for every system; Green–Kubo with the centroid stress as an option for liquids.
- **⚑ b:** (1) the model's ε, plus the labelled ε∞ correction only when the user gives a refractive index with its
  source.
- **⚑ c:** (1) `pppm/disp` by default for surface tension.
- **⚑ d:** (1) ethanol for all three, plus κ of the §13.7 epoxy network.

## As built (2026-12-05)

Three protocols (`protocol/properties.py`), two new stages (`protocol/property_stages.py`) and three modules
(`properties/thermal_conductivity.py`, `dielectric.py`, `surface_tension.py`), registered with the smoke test, the
cost model and the reference keys. Every protocol starts from liquid validation's settling (minimise, NVT, NPT until
the density settles). Tests: `tests/test_heat_dielectric_surface.py` (synthetic data with known answers; one slow test
that runs all four jobs in this LAMMPS on methanol and analyses them).

**Thermal conductivity (`thermal_conductivity`, route `rnemd` by default).**
- `rnemd_produce`: the volume averaged under NPT and the box scaled to it, `replicate 1 1 n_z` (3; with `bond/periodic`
  on a crosslinked network, whose bonds wrap the box and whose image flags cannot all be consistent, 2026-12-07), NVT, then NVE with
  `fix thermal/conductivity` (one swap every 1500 steps since 2026-12-06, 20 slabs; 200 gave ΔT ≈ 100 K on the ethanol box). The profile (`fix ave/chunk`, per-atom kinetic
  temperature in the swap's own slabs) is defined before the swap fix, so it samples velocities from before a swap.
  It writes `rnemd_profile.dat` and `rnemd_energy.dat` (the swapped energy, cumulative), written at the first swap step at or past each
  block: the fix updates it only on swap steps, and LAMMPS refuses to read it on any other step. 1500 does not
  divide the 100 ps block, and the reruns of 2026-12-06 stopped at the first block).
- Analysis: the first `steady_ps` (1 ns) is dropped. J = (dE/dt) / (2A). Each half's gradient is fitted with the swap
  slabs and one slab beside each left out; κ = J / mean |dT/dz|, with an SE from four time blocks.
- Checks: ΔT between the swap slabs within 5–20 K (otherwise it says which way to change `swap_every`); the two halves'
  gradients within 20 %; one box length (not extrapolated), labelled.
- Green–Kubo (`route = green_kubo`, refused for networks): `transport_produce` with `heatflux_every` (2 steps),
  production NVE. **The k-space part:** this LAMMPS (29 Aug 2024) refuses `compute centroid/stress/atom` with a
  `pppm` k-space term, so the heat flux is `compute heat/flux` with the centroid stress for the pair, bonded and fix
  terms, plus −Σ S_k·v / nktv2p from the ordinary per-atom k-space stress (`compute stress/atom NULL kspace`, summed
  by `compute reduce`). This is labelled in the result.
- Running integral 1/(3 V k_B T²) ∫⟨J·J⟩, read at 10 ps. The unit conversion matches the LAMMPS manual's (tested on
  an exponential autocorrelation).
- Every κ is labelled classical.

**Dielectric constant (`dielectric_constant`).**
- `transport_produce` with `dipole_every` (10 fs), a 5 ns NVT production. `compute dipole` uses unwrapped coordinates,
  so with neutral molecules M is the sum of whole molecules' dipoles.
- ε = 1 + (⟨M²⟩ − ⟨M⟩²) / (3 ε₀ V k_B T). The running ε(t) is kept, the halves are compared (within 20 % of ε − 1),
  and an SE comes from four blocks.
- A box with charged molecules is refused (each molecule's net charge is read from the data file).
- A network is refused unless T is above a given Tg, or `allow_glass` asks for the value labelled not converged.
- ε + (n² − 1) is reported only with a refractive index and its source (`n_refractive`, `n_source`), labelled.

**Surface tension (`surface_tension`).**
- `slab_produce` builds the slab in four steps:
  1. Each molecule is made whole, with its centre inside the box along z (`chunk/spread/atom` of the molecules'
     centres, `fix store/state`).
  2. The box is stretched by `vacuum` heights on each side (1: vacuum twice the slab in all).
  3. z is set and the z image flags cleared, in that order: stretching first keeps a molecule just outside the old
     box from being wrapped across it.
  4. The pair style is switched to `lj/long/coul/long long long` with `pppm/disp` (the system's cutoff and mixing
     kept). With `pppm_disp = 0` it is the plain cutoff with `tail no`, labelled.
  Then NVT for 0.5 ns and 2 ns averaged, writing `slab_pressure.dat` (P_xx, P_yy, P_zz block means) and
  `slab_density.dat` (1 Å slabs). A system that is not `lj/cut/coul/long` is refused.
- Analysis: γ = (L_z/2)⟨P_zz − (P_xx+P_yy)/2⟩ × 0.0101325 mN/m per atm·Å, with an SE from ten batches. Each density
  block is re-centred on the slab (circular mean) before averaging.
- Checks: thickness at half density ≥ 40 Å (ADR §3); the middle half's density within 3 %; vapour below 1 % of the
  bulk; both 10–90 widths reported.

**References.** `references.json` keys `thermal_conductivity` (`kappa_W_mK`), `dielectric_constant` (`epsilon`) and
`surface_tension` (`gamma_mN_m`), each with `T_K` and `source`; none shipped.

**Not done yet.**
- The second box length for κ (the extrapolation in 1/L).

**Worked examples (⚑ d), all as cluster bundles at 298.15 K, 3 replicas each.**
- Ethanol, 4500 atoms: ε 15.5 ± 0.8 (2026-12-06; not converged in one replica); γ 23.28 ± 0.43 mN/m (2026-12-06,
  the rerun with the finer dispersion grid, every check passed); κ 0.227 ± 0.014 W/(m·K) (2026-12-07, rNEMD,
  classical; ΔT 16.6, 17.1, 15.1 K; the halves' gradients 25, 17 and 8 % apart, a warning on the first replica;
  0.226 ± 0.013 with `exclude_bins = 2`). Against measured values (collected 2026-12-09, in the project's
  `references.json`, re-analysed at the defaults): κ +36 % (0.1669, Assael et al. 2013, z = +4.2), ε + (n² − 1) with
  n = 1.3596 −33 % (24.35, Uosaki et al. 2006, z = −10.1), γ +7 % (21.74, Segade et al. 2003, z = +3.4).
- Epoxy, the §13.7 network (1520 atoms, one replica network per replica, tripled along z to 4560 atoms and 72.0 Å):
  κ 0.260 ± 0.007 W/(m·K) (2026-12-09, rNEMD, classical; replicas 0.258, 0.273, 0.250; ΔT 17.5, 17.9, 17.7 K;
  the halves' gradients 12, 1 and 25 % apart, a warning on the third replica; 0.277 ± 0.005 with
  `exclude_bins = 2`, a larger shift than ethanol's, so the profile bends near the slabs). The first export's smoke
  run failed until a network replicates by minimum-image bonds (`replicate ... bond/periodic`, 2026-12-07). Total
  energy rose 35–48 kcal/mol of about 12 500 over each 3 ns. No sourced reference for this network, so none is
  compared; one box length, so no 1/L extrapolation.
