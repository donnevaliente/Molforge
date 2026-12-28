"""LAMMPS inputs for sorption on a rigid host (ADR-0039 §1): grand-canonical Monte Carlo (``fix gcmc``) and Widom
insertion (``fix widom``), pure Monte Carlo with no integrator.

Facts from the LAMMPS 29 Aug 2024 source (``src/MC/fix_gcmc.cpp``) this relies on:
- ``full_energy`` switches on by itself with k-space, ``pair hybrid``/``eam``, a pair style without ``single()``, or
  tail corrections; every move then recomputes the whole system's energy.
- With ``full_energy``, molecule translation/rotation moves (``movemode == MOVEMOL``) refuse more than one MPI
  process; a charged molecular sorbate therefore runs each point on one core. Atom moves are not restricted.
- ``nmcmoves > 0`` with ``mol`` and no ``mcmoves`` keyword means half translations, half rotations.

Framework–framework pairs are left out of the neighbour list (the framework never moves, so they are a constant).
Intramolecular pairs of the sorbate are excluded by its template's bonds with ``special_bonds lj/coul 0 0 0``.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .framework import System

ATM_PER_BAR = 1.0 / 1.01325


@dataclass
class MCSettings:
    steps: int = 20000              # Monte Carlo steps (no time integration)
    exchanges: int = 10             # insertion/deletion attempts per step
    moves: int = 10                 # translation (and rotation) attempts per step
    sample: int = 20                # write N and U every this many steps
    displace: float = 1.0           # Å, largest translation
    max_angle: float = 30.0         # degrees, largest rotation
    kspace: str = "auto"            # auto: PPPM for a charged host (several times cheaper per whole-system energy,
                                    # checked against Ewald at 1e-7 in the tests), Ewald when only the gas is charged
    kspace_accuracy: float = 1e-5
    kspace_modify: str = ""         # explicit "gewald g mesh nx ny nz order n" or "gewald g kmax/ewald kx ky kz",
                                    # set by run.kspace_probe so that the production run and its self-energy
                                    # measurement use the very same k-space
    frames: int = 200               # sorbate configurations saved to sites.lammpstrj over the run, for the site map
                                    # (0: none); the sorbate's atoms only, a few MB per run
    checkpoint: int = 5000          # steps between checkpoint.data writes (a run stopped by the wall time can be
                                    # continued from the last one; final.data is written at the end)
    skin: float | None = None       # Å; fix gcmc's whole-system energies rebuild the neighbour list on every call, so
                                    # a skin only adds pairs (no time integration moves atoms between calls)


def ewald_fixed(s: System, cfg: MCSettings) -> str:
    """Ewald sized without charges, for a host with none (an empty start has nothing for LAMMPS's own estimate).

    g = (1.35 − 0.15 ln δ)/r_c (LAMMPS's own choice when its estimate fails), and per direction the smallest k_max
    with exp(−(2π k_max/L)²/(4g²)) ≤ δ, so the reciprocal sum is converged to the requested accuracy δ whatever the
    charges that arrive later."""
    acc = cfg.kspace_accuracy
    g = (1.35 - 0.15 * math.log(acc)) / s.cutoff
    if cfg.kspace not in ("ewald", "auto"):       # auto resolves to Ewald for an uncharged host
        return f"kspace_modify gewald {g:.6f}"
    k = [max(1, math.ceil(g * L * math.sqrt(-math.log(acc)) / math.pi)) for L in s.lengths]
    return f"kspace_modify gewald {g:.6f} kmax/ewald {k[0]} {k[1]} {k[2]}"


def _setup(s: System, cfg: MCSettings) -> list[str]:
    pair = f"lj/cut/coul/long {s.cutoff:g}" if s.charged else f"lj/cut {s.cutoff:g}"
    lines = ["# MolForge sorption (ADR-0039): pure Monte Carlo on a rigid host", "units real", "atom_style full",
             "boundary p p p", "special_bonds lj/coul 0.0 0.0 0.0", f"pair_style {pair}"]
    if s.molecule:
        lines.append("bond_style zero")
    lines.append("read_data system.data")
    if s.molecule:
        lines.append("bond_coeff * 1.0  # intramolecular bonds carry no energy: they only mark excluded pairs")
    # every pair written out by Lorentz–Berthelot (so an override of one pair never changes another through mixing)
    over = {(min(i, j), max(i, j)): v for (i, j), v in s.pair_overrides.items()}
    ts = sorted(s.params)
    for k, i in enumerate(ts):
        for j in ts[k:]:
            if (i, j) in over:
                eps, sig = over[(i, j)]
                note = "explicit (override)"
            else:
                eps = (s.params[i][0] * s.params[j][0]) ** 0.5
                sig = 0.5 * (s.params[i][1] + s.params[j][1])
                note = "Lorentz-Berthelot" if i != j else s.types[i - 1].encode("ascii", "replace").decode()
            lines.append(f"pair_coeff {i} {j} {eps:.8f} {sig:.6f}  # {note}")
    lines.append(f"pair_modify mix arithmetic tail {'yes' if s.tail else 'no'}")
    if s.charged:
        ks = cfg.kspace if cfg.kspace != "auto" else ("pppm" if s.framework_charged else "ewald")
        lines.append(f"kspace_style {ks} {cfg.kspace_accuracy:g}")
        if cfg.kspace_modify:
            lines.append(f"kspace_modify {cfg.kspace_modify}")
        elif not s.framework_charged:
            if ks != "ewald":
                raise ValueError("an uncharged host takes Ewald (sized without charges): set kspace to ewald or auto")
            lines.append(ewald_fixed(s, cfg))
    if s.molecule:
        lines.append("molecule sorb sorbate.mol")
    fw = s.framework_types
    lines.append(f"group framework type {' '.join(map(str, fw))}")
    lines.append(f"group gas type {' '.join(map(str, s.sorbate_types))}")
    excl = " ".join(f"exclude type {a} {b}" for k, a in enumerate(fw) for b in fw[k:])
    if cfg.skin is not None:                      # LAMMPS's default otherwise (2 Å in real units)
        lines.append(f"neighbor {cfg.skin:g} bin")
    lines.append(f"neigh_modify every 1 delay 0 check yes {excl}".rstrip())
    return lines


def gcmc_input(s: System, T: float, P_bar: float, phi: float, seed: int, n_sites: int,
               cfg: MCSettings | None = None, sorbate_charge: float = 0.0) -> str:
    cfg = cfg or MCSettings()
    lines = _setup(s, cfg)
    ex_type = 0 if s.molecule else s.site_types[0]
    args = (f"fix mc gas gcmc 1 {cfg.exchanges} {cfg.moves} {ex_type} {seed} {T:g} 0.0 {cfg.displace:g} "
            f"pressure {P_bar * ATM_PER_BAR:.8g} fugacity_coeff {phi:.8f}")
    if s.molecule:
        args += f" mol sorb maxangle {cfg.max_angle:g}"
        if cfg.moves:
            args += " mcmoves 0 0.5 0.5"
    else:
        if cfg.moves:
            args += " mcmoves 1 0 0"
        if abs(sorbate_charge) > 0:
            args += f" charge {sorbate_charge:g}"
    lines += [f"variable n equal count(gas)/{n_sites}", args,
              f"thermo {cfg.sample}", "thermo_style custom step v_n pe f_mc[3] f_mc[4] f_mc[5] f_mc[6]",
              "thermo_modify norm no",
              f'fix out all print {cfg.sample} "$(step) $(v_n:%.0f) $(pe:%.8f)" file samples.txt screen no '
              'title "# step N U(kcal/mol)"']
    if cfg.frames > 0:
        every = max(cfg.sample, cfg.steps // cfg.frames // cfg.sample * cfg.sample)
        lines += [f"dump sites gas custom {every} sites.lammpstrj id mol type x y z", "dump_modify sites sort id"]
    lines += [(f'run {cfg.steps} every {cfg.checkpoint} "write_data checkpoint.data nocoeff"'
               if 0 < cfg.checkpoint < cfg.steps else f"run {cfg.steps}"),
              'print "$(f_mc[1]) $(f_mc[2]) $(f_mc[3]) $(f_mc[4]) $(f_mc[5]) $(f_mc[6]) $(f_mc[7]) $(f_mc[8])" '
              'file acceptance.txt screen no',
              "write_data final.data nocoeff"]
    return "\n".join(lines) + "\n"


def widom_input(s: System, T: float, seed: int, insertions: int = 1000, steps: int = 200,
                cfg: MCSettings | None = None, sorbate_charge: float = 0.0) -> str:
    """Widom insertion of the sorbate into the host as it is (empty, for a Henry constant or a void fraction).
    ``samples.txt`` gets the step's excess chemical potential (kcal/mol) over its ``insertions`` trials."""
    cfg = cfg or MCSettings()
    lines = _setup(s, cfg)
    ex_type = 0 if s.molecule else s.site_types[0]
    args = f"fix w all widom 1 {insertions} {ex_type} {seed} {T:g}"
    if s.molecule:
        args += " mol sorb"
    elif abs(sorbate_charge) > 0:
        args += f" charge {sorbate_charge:g}"
    if s.charged or s.tail:
        args += " full_energy"
    lines += [args, "thermo 1", "thermo_style custom step f_w[1] f_w[2] f_w[3]",
              'fix out all print 1 "$(step) $(f_w[1]:%.10g) $(f_w[2]:%.10g) $(f_w[3]:%.10g)" file samples.txt '
              'screen no title "# step mu_ex(kcal/mol) <exp(-beta dU)> V(A3)"',
              f"run {steps}"]
    return "\n".join(lines) + "\n"
