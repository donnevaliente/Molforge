# ADR-0052: Reactive MD set-up: ReaxFF thermal degradation (roadmap 8.10)

**Status:** Proposed 2026-12-22. The chemistry was chosen by the user on 2026-12-22: epoxy thermal degradation. The
parameter set and the published numbers the example is checked against wait for the papers (§5).

## Context

ReaxFF already exists as a potential kind (`core/potentials/kinds.py`, `ReaxFF`): the Potential Manager imports an
`ffield` (and an optional control file), assigns it to a box, and writes `pair_style reaxff` with
`fix qeq/reaxff` every step in `units real`, `atom_style charge`. What is missing for research use:

1. a protocol suited to ReaxFF: a short time step (0.1–0.25 fs), a short thermostat damping, a heating ramp or
   isothermal holds at the high temperatures ReaxFF pyrolysis studies use (2,000–3,500 K, to see bond breaking
   within hundreds of ps);
2. the molecules formed over time, from ReaxFF's bond orders (`fix reaxff/species`, bond-order cutoff 0.3 by
   default);
3. an analysis: products against time and temperature, when each product first appears, products grouped by
   carbon count (gas, tar, heavy), the volatilised mass fraction, its onset temperature on a ramp, and first-order
   rate constants from isothermal holds with an Arrhenius fit;
4. its own speed in the cost model (ReaxFF is roughly two orders of magnitude slower per atom-step than a fixed-charge
   force field, so its runs must not be mixed with classical `md` speeds);
5. a validated example.

The published studies closest to MolForge's networks:

- Li et al., *Comput. Theor. Chem.* 1200, 113240 (2021): crosslinked DGEBA + DETDA; pyrolysis starts with the
  crosslinks and ether bonds breaking, then polycondensation and carbonisation; an activation energy of the first
  stage from the volatilised carbon.
- Diao et al., *J. Anal. Appl. Pyrolysis* 104, 618 (2013): a DGEBA model compound; ether C–O cleavage first; H₂O,
  CO and H₂ the main small products.
- Huang et al. (2022, SSRN preprint 4009393): the effect of diamine curing agents on thermo-oxidative pyrolysis.

## Decision (proposed; revised the same day from the papers)

1. **Protocol `reaxff_pyrolysis`** (*Thermal degradation (ReaxFF)*), for a box assigned to a ReaxFF potential (refused
   otherwise). Each job: ReaxFF minimisation; equilibration with ReaxFF at `T_start` (NPT at `equil_P`, default
   110 ps at 0 atm, damping 25 fs / 250 fs, as Li et al. 2021; NVT at the box's density with `equil_P` < 0); then a
   *pyrolysis stage* that writes the species and the temperature. Two modes:
   - `ramp`: one job heating at `rate` K/ps from `T_start` to `T_end` (default 300 → 3,000 K at 10 K/ps), with an
     optional hold at `T_end` (Diao et al. 2013 heated at 100-500 K/ps);
   - `isothermal`: one job per temperature (`T_iso`, default Li's 1,400-2,100 K by 100 K), the velocities drawn at
     that temperature (Li reset them) or heated in `heat_ps`, then held `iso_ps` (default Li's 500 ps).
   `thermostat`: `nh` (Nosé–Hoover, 25 fs) or `qtb`, the quantum thermal bath (Dammak et al. 2009; LAMMPS
   `fix qtb` with `fix nve`; Li's damping 200 fs, cutoff 0.6 fs⁻¹, 100 bins), for holds. Li's Ea is from the
   quantum bath; without it their first stage at 2,000 K was 2.8 times longer (t_m 249.2 against 90.2 ps).
   Defaults: time step 0.25 fs, species every 0.1 ps.
2. **Stage `reax_pyrolysis`**: `fix reaxff/species` (default bond-order cutoff 0.3; bond orders averaged over the
   last 20 steps, `5 4 N`) into `species.out`. LAMMPS stops neighbour rebuilds while it averages and then rebuilds
   every N steps without the distance check (fix_reaxff_species.cpp, the warning "Resetting reneighboring
   criteria"); averaging over the whole output interval would rebuild only every 100 fs at 3,000 K, so the window
   is kept at 5 fs (found in the rehearsal on 2026-12-22). Li et al. give no species settings; Diao et al. 2013 the
   0.3 cutoff. Also the
   temperature into `pyro_temp.dat`, an optional velocity reset, the ramp and the hold (Nosé–Hoover or the quantum
   bath), the final state into `pyro_end.data`.
3. **Module `reaxff_pyrolysis`**, following Li et al. 2021 §3: per job, products against time and T, the first
   appearance of each product, molecule counts as inorganic / C1 / C2 / C3 / C4+ (their Fig. 3), the carbons of the
   largest cluster and the mean carbons of the C4+ species (Fig. 4), and the residual mass β(t): the mass in
   molecules with at least `volatile_below_C` carbons (a molecule with fewer is gas, their n < I; default I = 6, the
   value of their Fig. 9; their Ea changes by 4 kJ/mol over I = 6-12). On a ramp, the programmed temperatures where
   β falls to 95 % and 50 %. For holds: per temperature, the replicas' β and C4+ means are averaged; t_m, the end of
   the first stage, is the minimum of the (smoothed) C4+ mean, or the run's end when it is not reached (as Li did at
   1,400-1,600 K); k is the rate of dβ/dt = −k[β − β(t_m)] that maximises the correlation with β over t ≤ t_m; Ea
   and A from ln k against 1/T up to `arrhenius_T_max` (2,100 K, Li's range). Each replica's k with the same t_m
   gives the spread, and a second Ea. A project reference `reaxff_pyrolysis` (`Ea_kJ_mol`) is compared when set.
   ReaxFF high-temperature kinetics are accelerated by design; every result names its rate or temperatures.
4. **Speed kind `reaxff`** in the registry, recognised from `pair_style reaxff` in the log; the jobs' time is costed
   as `reaxff`, so the first export asks for a pilot.
5. **`molforge potential-assign`**: the command-line route to the window's Force Field › Potential (library, types,
   data file, include, a minimise → NVT → NPT protocol), so the example runs through MolForge.
6. **Validated example**: Li et al. 2021's system, DGEBA cured with DETDA (20 + 10 molecules, C₅₃₀H₆₆₀O₈₀N₂₀, 1,290
   atoms; they built it with COMPASS in Materials Studio, density 1.09 g/cm³), here built by MolForge's crosslinker
   with GAFF2/RESP (DETDA as its main isomer, 3,5-diethyltoluene-2,4-diamine), then given Li's parameter set:
   Strachan et al., *Phys. Rev. Lett.* 91, 098301 (2003), which is LAMMPS's `ffield.reax.rdx` (the same parameters as
   LAMMPS's `examples/reaxff/ffield.reax`; only the header differs). Checked against: Ea of the first stage
   104.5-108.9 kJ/mol (I = 6-12, quantum bath, 1,400-2,100 K, 10 trajectories per temperature); the first reactions
   (crosslink C-N and ether C-O breaking); the main small products (H₂O and H₂; CH₄, CH₂O, C₂H₄, CH₃CHO, C₃H₆; some CO
   and NH₃); and, without the quantum bath, t_m 249.2 ps at 2,000 K and 5.2 ps at 3,000 K.

## Answered

- ⚑ a (2026-12-22): the user put Li et al. 2021 and Diao et al. 2013 in `articles/`.
- ⚑ b (2026-12-22, from Li et al. 2021): Li's classes replace the proposed gas/tar/heavy: inorganic, C1, C2, C3, C4+
  for counts, and the gas criterion n < I (default 6) for the residual mass.
