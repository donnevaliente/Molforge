"""Replay pair rann's screening (PairRANN::screening) in NumPy on the crystal that in.rann writes to dump.rann.

For each atom it computes the screening factor S_ik of every neighbour k within the 8 A cutoff, once with the logic
of LAMMPS 29Aug2024 (src/ML-RANN/pair_rann.cpp) and once with the logic of github.com/ranndip/ML-RANN (commit
8e456cd, 2024-11-11), and counts the distinct sets of S_ik values. Every atom of a perfect crystal is equivalent, so
the correct count is 1. The neighbour order is this script's, not LAMMPS's; the fork's logic does not depend on it.

    python replay_screening.py dump.rann
"""
import sys

import numpy as np

CMIN, CMAX, RC2 = 0.49, 0.9, 64.0          # Ti.rann: screening Cmin, Cmax; fingerprint cutoff 8 A


def read_dump(path):
    lines = open(path).read().splitlines()
    lo_hi = np.array([[float(t) for t in lines[i].split()[:2]] for i in (5, 6, 7)])
    d = np.array([[float(t) for t in ln.split()] for ln in lines[9:]])
    return lo_hi[:, 1] - lo_hi[:, 0], d[:, 1:4], d[:, 4]


def screening(nb, fork):
    r2 = (nb * nb).sum(1)
    s = np.ones(len(nb))
    alive = np.ones(len(nb), bool)                 # Bij: 29Aug2024 drops fully screened atoms as screeners
    for k in range(len(nb)):
        if not fork and not alive[k]:
            continue
        rik = r2[k]
        rjk = ((nb[k] - nb) ** 2).sum(1)
        for j in range(len(nb)):
            if j == k or (not fork and not alive[j]):
                continue
            rij = r2[j]
            if fork:
                if rik + rjk[j] - rij < 1e-13 or rik + rij - rjk[j] < 1e-13:
                    continue
            elif rik + rjk[j] <= rij or rik + rij <= rjk[j]:
                continue
            cn = (rij - rik + rjk[j]) ** 2 - 4 * rij * rjk[j]
            cd = (rij - rjk[j]) ** 2 - rik * rik       # exactly 0 at a right angle at i or k
            cijk = cn / cd if cd != 0 else (np.inf if cn > 0 else -np.inf)
            c = (cijk - CMIN) / (CMAX - CMIN)
            if c >= 1:
                continue
            if c <= 0:
                s[k] = 0.0
                alive[k] = False
                break
            s[k] *= (1 - (1 - c) ** 4) ** 2
    return tuple(np.sort(np.round(s, 12)))


def main(path):
    prd, x, e = read_dump(path)
    shifts = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)], float)
    images = np.concatenate([x + sh * prd for sh in shifts])        # ghost coordinates as LAMMPS forms them
    for fork in (False, True):
        envs = {}
        for i in range(len(x)):
            dl = x[i] - images                                       # delx = xtmp - x[j], as cull_neighbor_list
            r2 = (dl * dl).sum(1)
            envs.setdefault(screening(dl[(r2 <= RC2) & (r2 > 0)], fork), []).append(e[i])
        name = "ranndip/ML-RANN" if fork else "LAMMPS 29Aug2024"
        print(f"{name}: {len(envs)} distinct screened environment(s) among {len(x)} equivalent atoms")
        if not fork:
            for k, (env, en) in enumerate(sorted(envs.items(), key=lambda t: -len(t[1]))):
                print(f"   environment {k + 1}: {len(en)} atoms, {int(np.sum(np.array(env) == 0))} neighbours fully "
                      f"screened; LAMMPS per-atom energies {sorted(set(np.round(en, 5)))}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "dump.rann")
