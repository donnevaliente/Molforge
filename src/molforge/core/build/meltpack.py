"""Long chains placed at melt density, then pushed apart (Auhl et al., J. Chem. Phys. 119, 12718, 2003).

Packmol moves each chain as a rigid copy and needs a box wider than the longest chain, so a box of walked
(unfolded) chains was packed dilute (``copolymer.pack``: 0.18 g/cm³ for ten 40-unit polyisoprene chains) and left
to NPT to compress. The chains did not survive it: in the dilute box each chain collapsed on itself during the
minimisation and NVT warm-up (⟨R²⟩/M fell from the walk's 0.69 to 0.18-0.22 Å² mol/g against 0.679 measured,
Fetters et al., Macromolecules 27, 4639, 1994, Table 2; 2026-12-25).

Here each chain keeps its walked conformation and is placed whole, at the target density, at the centre and
orientation (of ``TRIES`` random ones) that overlaps least with the chains already placed and with its own periodic
images. The remaining overlaps are removed by a short push-off with LAMMPS's ``pair_style soft`` (no charges), its
prefactor ramped from 0 while the bonded terms stay on and each atom moves at most ``LIMIT`` Å per step: the
"slow push-off" of Auhl et al., which keeps chain conformations on the scales that matter. Then every bond is checked
for piercing a ring (``tangles``); a pierced box is placed again with another seed.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from ..model.system import Cell, System

AVOGADRO = 6.02214076e23
TRIES = 60              # random centre + orientation trials per chain; the least-overlapping one is kept
CONTACT = 2.0           # Å: atom pairs closer than this count as an overlap while placing
SOFT_CUTOFF = 2.2       # Å, pair_style soft
SOFT_A = 60.0           # kcal/mol, the soft prefactor at the end of the ramp
LIMIT = 0.1             # Å per step, fix nve/limit
PUSH_STEPS = 20000      # 1 fs steps
ATTEMPTS = 3            # placements tried when the pushed box has a pierced ring


class MeltPackError(RuntimeError):
    pass


@dataclass
class MeltResult:
    system: System
    box_length: float
    density_g_cm3: float
    min_distance: float
    overlaps_placed: int         # atom pairs closer than CONTACT after placement, before the push-off
    attempts: int


def box_length(chains: list[System], density: float) -> float:
    mass = sum(c.total_mass_amu() for c in chains)
    return float((mass / AVOGADRO / (density * 1e-24)) ** (1.0 / 3.0))


def _image_contacts(x: np.ndarray, L: float, d: float) -> int:
    """Pairs of one chain closer than ``d`` through the periodic boundary but not directly."""
    t = cKDTree(np.mod(x, L), boxsize=L)
    p = t.query_pairs(d, output_type="ndarray")
    if not len(p):
        return 0
    direct = np.linalg.norm(x[p[:, 0]] - x[p[:, 1]], axis=1)
    return int(np.count_nonzero(direct > d))


def place(chains: list[System], density: float, seed: int = 1, tries: int = TRIES, contact: float = CONTACT):
    """Positions for every chain (unwrapped, each chain whole) in a cube at ``density``, and the overlap count."""
    L = box_length(chains, density)
    rng = np.random.default_rng(seed)
    placed: list[np.ndarray] = []
    wrapped = np.zeros((0, 3))
    total = 0
    for c in chains:
        x0 = np.asarray(c.positions, float)
        x0 = x0 - x0.mean(axis=0)
        tree = cKDTree(wrapped, boxsize=L) if len(wrapped) else None
        best, best_n = None, None
        for _ in range(tries):
            x = Rotation.random(random_state=rng).apply(x0) + rng.uniform(0, L, 3)
            n = _image_contacts(x, L, contact)
            if tree is not None:
                n += int(sum(len(v) for v in tree.query_ball_point(np.mod(x, L), contact)))
            if best_n is None or n < best_n:
                best, best_n = x, n
                if n == 0:
                    break
        placed.append(best)
        wrapped = np.vstack([wrapped, np.mod(best, L)])
        total += best_n
    return placed, L, total


def assemble(chains: list[System], positions: list[np.ndarray], L: float, name: str) -> System:
    from .packmol import combine_forcefields
    out = System(name)
    combine_forcefields(out, chains, True)
    for c, x in zip(chains, positions):
        out.replicate_molecule(c, [x])
    out.cell = Cell.orthorhombic(L, L, L)
    return out


_STYLE_KEEP = ("units", "atom_style", "bond_style", "angle_style", "dihedral_style", "improper_style",
               "special_bonds")


def push_script(styles: list[str], data: str, params: str, T: float, seed: int, steps: int = PUSH_STEPS) -> str:
    keep = [s for s in styles if s.split()[0] in _STYLE_KEEP]
    return "\n".join([
        "# MolForge melt push-off (Auhl et al. 2003): soft pairs ramped up, bonded terms on, no charges",
        *keep,
        f"pair_style      soft {SOFT_CUTOFF}",
        f"read_data       {data}",
        f"include         {params}",
        f"pair_coeff      * * 0.0 {SOFT_CUTOFF}",
        "neighbor        2.0 bin",
        "neigh_modify    delay 0 every 1 check yes",
        f"velocity        all create {T!r} {seed} mom yes rot yes dist gaussian",
        f"variable        A equal ramp(0.0,{SOFT_A})",
        "fix             push all adapt 1 pair soft a * * v_A",
        f"fix             lim all nve/limit {LIMIT}",
        f"fix             lang all langevin {T!r} {T!r} 100.0 {seed}",
        "timestep        1.0",
        "thermo          1000",
        f"run             {int(steps)}",
        "write_dump      all custom pushed.dump id xu yu zu modify sort id",
        "",
    ])


def _read_pushed(path: Path, n: int) -> np.ndarray:
    lines = path.read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.startswith("ITEM: ATOMS"))
    a = np.array([ln.split() for ln in lines[i + 1:i + 1 + n]], float)
    if len(a) != n:
        raise MeltPackError(f"the push-off wrote {len(a)} of {n} atoms")
    x = np.zeros((n, 3))
    x[a[:, 0].astype(int) - 1] = a[:, 1:4]
    return x


def push_off(box: System, workdir: Path, T: float = 300.0, seed: int = 1, steps: int = PUSH_STEPS,
             lmp: Path | None = None) -> np.ndarray:
    """Run the push-off on ``box`` in ``workdir``; the pushed positions (unwrapped)."""
    from .. import tools
    from ..ff.lammps_params import style_block, write_params
    from ..io.lammps_data import write_data
    workdir.mkdir(parents=True, exist_ok=True)
    write_data(box, workdir / "melt.data", "full")
    write_params(box, workdir / "melt.params")
    (workdir / "in.push").write_text(push_script(style_block(box), "melt.data", "melt.params", T, seed, steps),
                                     encoding="utf-8", newline="\n")
    exe = Path(lmp) if lmp else tools.lammps().require()
    r = tools.run([str(exe), "-in", "in.push", "-log", "log.push", "-screen", "none"], cwd=workdir, timeout=7200)
    log = (workdir / "log.push").read_text(errors="replace") if (workdir / "log.push").exists() else ""
    if r.returncode != 0 or "ERROR" in log or not (workdir / "pushed.dump").exists():
        err = [ln for ln in log.splitlines() if "ERROR" in ln] or [(r.stderr or "")[-400:]]
        raise MeltPackError(f"the push-off failed in {workdir}: {err[0]}")
    return _read_pushed(workdir / "pushed.dump", box.n_atoms)


def min_distance(s: System) -> float:
    L = float(s.cell.matrix[0][0])
    mol = s.atoms["mol"]
    t = cKDTree(np.mod(s.positions, L), boxsize=L)
    p = t.query_pairs(3.0, output_type="ndarray")
    if not len(p):
        return 3.0
    bonded = set(map(tuple, np.sort(s.topology["bonds"]["atoms"], axis=1)))
    xw = np.mod(s.positions, L)
    d = xw[p[:, 0]] - xw[p[:, 1]]
    d -= L * np.round(d / L)
    r = np.linalg.norm(d, axis=1)
    keep = [k for k, (i, j) in enumerate(p) if mol[i] != mol[j] or (i, j) not in bonded]
    return float(r[keep].min()) if keep else 3.0


def pack(chains: list[System], density: float, workdir: Path, T: float = 300.0, seed: int = 1, name: str = "melt",
         log=None, lmp: Path | None = None, steps: int = PUSH_STEPS) -> MeltResult:
    """Chains at ``density``: placed (``place``), pushed off (``push_off``), checked for pierced rings."""
    from . import tangles
    say = log or (lambda m: None)
    last = None
    for k in range(ATTEMPTS):
        pos, L, n = place(chains, density, seed=seed + 1009 * k)
        box = assemble(chains, pos, L, name)
        say(f"placed {len(chains)} molecules whole at {density:g} g/cm³ (box {L:.2f} Å): {n} atom pairs closer than "
            f"{CONTACT} Å; pushing them apart (soft pairs, {steps / 1000:g} ps)")
        box.atoms["position"] = push_off(box, workdir / f"push{k + 1}", T, seed + k, steps, lmp)
        tg = tangles.find_in_system(box)
        if not tg.pierced:
            box.meta["packing"] = {"tool": "MolForge melt placement + soft push-off (Auhl et al. 2003)",
                                   "seed": seed + 1009 * k, "box_length": L, "overlaps_placed": n,
                                   "push_off": {"pair": f"soft {SOFT_CUTOFF} Å, A 0 to {SOFT_A} kcal/mol",
                                                "steps": steps, "limit_A_per_step": LIMIT}}
            rho = box.total_mass_amu() / AVOGADRO / (L ** 3 * 1e-24)
            dmin = min_distance(box)
            say(f"pushed off: closest non-bonded pair {dmin:.2f} Å, no bond through a ring")
            return MeltResult(box, L, rho, dmin, n, k + 1)
        last = tg
        say(f"the pushed box has {len(tg.pierced)} bond(s) through a ring: placing again with another seed")
    raise MeltPackError(f"after {ATTEMPTS} placements the pushed box still had {len(last.pierced)} bond(s) through "
                        "a ring; build at a lower density with the dilute Packmol route (--packing packmol)")
