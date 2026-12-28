# pair rann (bundled ML-RANN): equivalent atoms in a perfect crystal get different energies, and the total changes with cell size, neighbour skin and a rigid translation

**Where to post:** matsci.org › LAMMPS (Development). ML-RANN was removed from LAMMPS in July 2026 ([PR #5090](https://github.com/lammps/lammps/pull/5090)); its developers maintain [ranndip/ML-RANN](https://github.com/ranndip/ML-RANN). This report is for people still running the copy that shipped with LAMMPS: every stable release from 23Jun2022 to 22Jul2025 has the code below. stable_30Sep2026 does not include ML-RANN.

---

**LAMMPS version:** 29 Aug 2024 – Update 3 (stable_29Aug2024_update3), Windows build, serial (MPI STUBS), with ML-RANN as shipped. The lines quoted below are identical in stable_23Jun2022_update4, stable_2Aug2023_update4, stable_29Aug2024_update4 and stable_22Jul2025_update6.

**Potential:** `potentials/Ti.rann` from the LAMMPS distribution. Cutoff 8 Å, screening Cmin 0.49, Cmax 0.9.

## What happens

The input below builds a perfect hcp Ti crystal: `lattice hcp 2.936`, an n×n×n block, then `run 0`. Every atom is equivalent, so all per-atom energies should be equal. The energy per atom should not depend on n, on the neighbour skin, or on a rigid translation of the whole crystal. All three change it:

| n | skin (Å) | translation (Å) | atoms | PE/atom (eV) | atoms above the minimum per-atom energy |
|---|---|---|---|---|---|
| 4 | 1.0 | 0 | 256 | −4.92867200 | 8 |
| 6 | 1.0 | 0 | 864 | −4.93013707 | 12 |
| 8 | 1.0 | 0 | 2048 | −4.93062669 | 18 |
| 8 | 0.3 | 0 | 2048 | −4.93062669 | 18 |
| 8 | 2.0 | 0 | 2048 | −4.93071044 | 16 |
| 8 | 4.0 | 0 | 2048 | −4.93066857 | 17 |
| 4 | 1.0 | (0.1, 0.2, 0.3) | 256 | −4.92104148 | 72 |
| 8 | 1.0 | (0.1, 0.2, 0.3) | 2048 | −4.92828063 | 165 |

- **Per-atom spread:** in every run the per-atom energies range from −4.93131 to −4.81726 eV. Most atoms sit at −4.93131. A few rows of atoms take one of a handful of higher values (−4.9076, −4.87658, −4.81726 and others).
- **Translation:** moving the whole crystal by (0.1, 0.2, 0.3) Å changes the total energy of the 256-atom cell by 1.95 eV.
- **Ghost atoms ruled out:** `comm_modify cutoff 12` or `20` changes nothing, so the ghost shell is not the cause.

## Cause, from reading `PairRANN::screening` (src/ML-RANN/pair_rann.cpp)

```cpp
if (rik+rjk<=rij) {continue;}//bond angle > 90 degrees
if (rik+rij<=rjk) {continue;}//bond angle > 90 degrees
...
temp1 = rij-rjk;
Cd = temp1*temp1-rik*rik;
Cijk = Cn/Cd;
C = (Cijk-Cmin)/(Cmax-Cmin);
if (C>=1) {continue;}
else if (C<=0) {
  Bij[kk]=false;
  break;
}
```

A crystal has many exact right angles at i or k, and there `Cd` is exactly 0. In exact arithmetic those triples are caught by the two angle tests above, or give C → +∞ (unscreened). In floating point, the comparison `rik+rij<=rjk` and the sign of `Cd` are rounded separately. Some triples pass both tests, but `Cd` comes out as +0 or a tiny positive number. Then C → −∞, and neighbour k is marked fully screened and dropped.

Which triples flip depends on the last bits of the coordinates. That explains why a rigid translation, the cell size, or (through the neighbour order) the skin changes the result. A second, order-dependent effect makes this worse: an atom already marked `Bij[jj]==false` is no longer used as a screener for later pairs.

**Replay check:** `replay_screening.py` repeats this arithmetic in NumPy on the crystal that `in.rann` dumps.
- With the 29Aug2024 logic, the 256 atoms fall into 4 different screened environments. Every atom LAMMPS puts at −4.93131 eV is in the environment with the regular 114 fully screened neighbours. The higher-energy atoms have 115–118.
- After the translation, there are 5 environments.

`pair meam` avoids the problem by deciding with the sign of the denominator itself (`a = 1 - (xik - xjk)*(xik - xjk); if (a <= 0.0) continue;`, src/MEAM/meam_dens_init.cpp). The sign of the denominator is the case test, so the two can never disagree.

## Status in the developers' fork

[ranndip/ML-RANN](https://github.com/ranndip/ML-RANN) (commit 8e456cd, 2024-11-11) changes these lines:
- the tests become `rik+rjk-rij<1e-13` and `rik+rij-rjk<1e-13`;
- a fully screened neighbour gets `Sik = 0` instead of being dropped;
- the `Bij` masking is commented out.

I have not built the fork. With its logic, the NumPy replay gives one screened environment for all 256 atoms, translated or not. Anyone using RANN potentials should build from the fork rather than use the copy bundled with stable_22Jul2025 or earlier. The same sensitivity probably explains why `examples/PACKAGES/rann` with TiZr_2.rann changes by about 0.6 eV when its atoms are displaced by 10⁻⁶ Å.

## Input (`in.rann`)

```
units           metal
atom_style      atomic
boundary        p p p
lattice         hcp 2.936
region          box block 0 ${n} 0 ${n} 0 ${n}
create_box      1 box
create_atoms    1 box
mass            1 47.867
displace_atoms  all move $(v_shift) $(2*v_shift) $(3*v_shift) units box
pair_style      rann
pair_coeff      * * Ti.rann Ti
neighbor        ${skin} bin
neigh_modify    delay 0 every 1 check yes
compute         e all pe/atom
compute         emin all reduce min c_e
compute         emax all reduce max c_e
variable        off atom "c_e > -4.9313"
compute         noff all reduce sum v_off
thermo_style    custom step atoms pe c_emin c_emax c_noff
dump            d all custom 1 dump.rann id x y z c_e
dump_modify     d format float %.17g
run             0
print           "RESULT n ${n} skin ${skin} shift ${shift}: pe/atom $(pe/atoms:%.8f) min $(c_emin:%.5f) max $(c_emax:%.5f) above-min $(c_noff)"
```

```
lmp -in in.rann -var n 4 -var skin 1.0 -var shift 0.0
lmp -in in.rann -var n 8 -var skin 1.0 -var shift 0.0
lmp -in in.rann -var n 8 -var skin 2.0 -var shift 0.0
lmp -in in.rann -var n 4 -var skin 1.0 -var shift 0.1
python replay_screening.py dump.rann
```
