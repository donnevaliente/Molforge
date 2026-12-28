"""Interfaces: a periodic slab (a mineral surface, a metal, any typed periodic structure) with a liquid or other
molecules packed against it (ADR-0022 step 4, the use INTERFACE FF is for).

**Geometry: the periodic sandwich.** The slab keeps its in-plane lattice (a, b) and gets a new c perpendicular to it.
The molecules fill the layer between the slab's top face and its periodic image's bottom face, so both faces are in
contact with the liquid. The box stays periodic in all three directions, so no vacuum and no slab correction to the
Ewald sum are needed. This is how IFF's mineral-water models are simulated.

**The slab** must not be bonded across c: a bulk crystal (silica bonded through c) has no surface and is refused;
take a surface model. Its atoms are unwrapped along c (bonded groups kept whole), and the largest empty range of c is
put at the boundary.

**Packing:** Packmol (with ``pbc``) fills a rectangle of the in-plane cell and the layer's height. A tilted in-plane
cell (b not along y) has images that Packmol's rectangular ``pbc`` does not see, so the rectangle then keeps half the
tolerance from its y faces. Contacts are then checked under the true cell: every atom of the molecules against every
other atom and its images, closer than the tolerance being an error.

The force-field record and the mixing guard are ``pack``'s (``combine_forcefields``): the slab and the molecules must
come from one force field or a documented combination (PCFF-IFF slab, PCFF-IFF water, PCFF organics where IFF gives
them the same parameters).
"""
from __future__ import annotations

import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .. import tools
from ..model.system import Cell, System
from .packmol import AVOGADRO, PackError, PackSpec, _write_xyz, combine_forcefields, tool_label


@dataclass
class InterfaceResult:
    system: System
    slab_thickness: float        # Å, top atom minus bottom atom
    layer_thickness: float       # Å, the height the molecules were packed into
    gap: float                   # Å, from each slab face to the packed layer
    area: float                  # Å², the in-plane cell
    density_g_cm3: float         # of the molecules over the packed layer
    min_distance: float          # Å, shortest contact of a packed atom with any other molecule (minimum image)
    input_file: Path


class InterfaceError(ValueError):
    pass


MIN_EMPTY = 5.0          # Å of empty c below which a slab is a bulk cell


def unwrap_slab(slab: System) -> tuple[np.ndarray, float, float]:
    """Fractional coordinates of ``slab`` with its bonded groups whole and the largest empty range of c at the cell
    boundary; and the slab's c range (lowest, highest fractional c). Raises ``InterfaceError`` when bonds cross c
    (a bulk crystal: no surface)."""
    if slab.cell is None:
        raise InterfaceError(f"{slab.name} has no cell: an interface needs a periodic slab")
    frac = slab.cell.to_fractional(slab.positions)
    n = slab.n_atoms
    nbrs = slab.neighbors()
    u = np.array(frac, float)
    seen = np.zeros(n, bool)
    for start in range(n):
        if seen[start]:
            continue
        seen[start] = True
        u[start] = frac[start] - np.floor(frac[start])
        stack = [start]
        while stack:
            i = stack.pop()
            for j in nbrs[i]:
                d = frac[j] - frac[i]
                d -= np.round(d)                         # minimum image
                want = u[i] + d
                if not seen[j]:
                    seen[j] = True
                    u[j] = want
                    stack.append(j)
                elif abs(u[j][2] - want[2]) > 0.5:       # a ring closes only through a c translation
                    raise InterfaceError(
                        f"{slab.name} is bonded across c (atoms {i + 1} and {j + 1}): a bulk crystal has no surface; "
                        "use a surface model (for INTERFACE FF, a *_surface or *_layer structure)")
    # each bonded group's centre in [0, 1) along c, then the largest empty range of c to the boundary
    comp = -np.ones(n, int)
    k = 0
    for start in range(n):
        if comp[start] >= 0:
            continue
        stack = [start]
        comp[start] = k
        while stack:
            i = stack.pop()
            for j in nbrs[i]:
                if comp[j] < 0:
                    comp[j] = k
                    stack.append(j)
        k += 1
    for c in range(k):
        idx = comp == c
        u[idx, 2] -= np.floor(u[idx, 2].mean())
    cz = np.sort(u[:, 2] % 1.0)
    gaps = np.diff(np.concatenate([cz, [cz[0] + 1.0]]))
    g = int(np.argmax(gaps))
    lo = cz[(g + 1) % len(cz)]                           # the slab starts after the largest empty range
    for c in range(k):                                   # move whole groups: c in [lo, lo + 1)
        idx = comp == c
        centre = u[idx, 2].mean()
        # 1e-9: a perfectly flat group at lo (a graphite sheet) has its mean a rounding error below lo, and floor()
        # would move it a whole period up (2026-12-09: a two-sheet slab measured as a bulk cell)
        u[idx, 2] -= np.floor(centre - lo + 1e-9)
    # only c is unwrapped: a network periodic in a and b, followed bond by bond, would walk cells away; its in-plane
    # coordinates stay in the cell (each bond's minimum image is unchanged)
    u[:, :2] = frac[:, :2] - np.floor(frac[:, :2])
    return u, float(u[:, 2].min()), float(u[:, 2].max())


def build_interface(slab: System, specs: list[PackSpec], *, density_g_cm3: float | None = None,
                    thickness: float | None = None, gap: float = 2.5, tolerance: float = 2.0, seed: int = 1234,
                    name: str = "interface", workdir: str | Path | None = None, timeout: float = 3600,
                    allow_cleave: bool = False) -> InterfaceResult:
    """``slab`` (typed, periodic) with the molecules of ``specs`` packed against it in a periodic sandwich. Give the
    layer's ``density_g_cm3`` (its thickness then follows from the molecules' mass and the slab's area) or its
    ``thickness`` (Å). ``gap``: the distance from each slab face to the packed layer.

    A slab with less than ``MIN_EMPTY`` Å of empty space along c is a bulk cell (an ionic crystal has no bonds across c
    to show it): cutting it there makes surfaces whose termination and ions are not the model's, so it is refused
    unless ``allow_cleave``. IFF gives surface models for that (``*_surface``, ``*_single_layer``)."""
    if (density_g_cm3 is None) == (thickness is None):
        raise ValueError("give exactly one of density_g_cm3 or thickness")
    if not len(slab.types["atom"]):
        raise InterfaceError(f"{slab.name} is not typed: assign its force field first")
    if gap < tolerance / 2:
        raise ValueError(f"gap {gap} Å is less than half the tolerance {tolerance} Å")
    m = np.asarray(slab.cell.matrix, float)
    if not np.allclose([m[0, 1], m[0, 2], m[1, 2]], 0.0):
        raise InterfaceError("the slab's cell must be in restricted triclinic form (a along x, b in the xy plane)")
    lx, xy, ly = m[0, 0], m[1, 0], m[1, 1]
    area = lx * ly
    u, c_lo, c_hi = unwrap_slab(slab)
    empty = (1.0 - (c_hi - c_lo)) * m[2, 2]
    if empty < MIN_EMPTY and not allow_cleave:
        raise InterfaceError(
            f"{slab.name} fills its cell along c (only {empty:.1f} Å empty): a bulk cell, not a surface model. Cutting "
            "it gives surfaces whose termination and ion distribution are not the model's; use a surface model, or "
            "allow_cleave=True to cut it where the largest empty range is")
    pos = u @ m                                           # Cartesian, slab whole; z from c only (lower triangular)
    z0 = pos[:, 2].min()
    pos[:, 2] -= z0
    t = float(pos[:, 2].max())
    mass_g = sum(sp.count * sp.molecule.total_mass_amu() for sp in specs) / AVOGADRO
    layer = thickness if thickness is not None else mass_g / density_g_cm3 * 1e24 / area
    H = t + 2 * gap + layer
    exe = tools.packmol().require()
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_interface_"))
    wd.mkdir(parents=True, exist_ok=True)
    tilted = abs(xy) > 1e-6
    y0, y1 = (tolerance / 2, ly - tolerance / 2) if tilted else (0.0, ly)
    box = f"0. {y0:.6f} {t + gap:.6f} {lx:.6f} {y1:.6f} {t + gap + layer:.6f}"
    inp = [f"# Packmol input written by MolForge ({name}: molecules against {slab.name})", f"tolerance {tolerance}",
           f"seed {seed}", "filetype xyz", "output packed.xyz", f"pbc 0. 0. 0. {lx:.6f} {ly:.6f} {H:.6f}", ""]
    for k, sp in enumerate(specs):
        f = f"mol{k}.xyz"
        _write_xyz(sp.molecule, wd / f)
        inp += [f"structure {f}", f"  number {sp.count}", f"  inside box {box}", "end structure", ""]
    (wd / "pack.inp").write_text("\n".join(inp), encoding="utf-8")
    r = tools.run([exe], cwd=wd, stdin_path=wd / "pack.inp", timeout=timeout)
    (wd / "packmol.log").write_text(r.stdout, encoding="utf-8")
    if r.returncode != 0 or "Success!" not in r.stdout or not (wd / "packed.xyz").exists():
        raise PackError(f"Packmol failed (exit {r.returncode}); see {wd / 'packmol.log'}\n{r.stdout[-1000:]}")
    xyz = np.loadtxt(wd / "packed.xyz", skiprows=2, usecols=(1, 2, 3)).reshape(-1, 3)

    out = System(name)
    combine_forcefields(out, [slab] + [sp.molecule for sp in specs])
    flat = slab.copy()
    flat.cell = None
    flat.atoms["position"] = pos
    flat.set_column("mol", np.ones(slab.n_atoms, np.int64))
    out.replicate_molecule(flat, [pos])
    n_slab = slab.n_atoms
    cursor = 0
    for sp in specs:
        nm = sp.molecule.n_atoms
        out.replicate_molecule(sp.molecule, [xyz[cursor + i * nm: cursor + (i + 1) * nm] for i in range(sp.count)])
        cursor += nm * sp.count
    out.cell = Cell(np.array([[lx, 0.0, 0.0], [xy, ly, 0.0], [0.0, 0.0, H]], float))
    dmin, close = _contacts(out, n_slab, tolerance * 0.98)
    if close:
        raise PackError(f"{close} contacts of packed atoms closer than {tolerance * 0.98:.2f} Å under the slab's "
                        "periodic cell")
    rho = mass_g / (area * layer * 1e-24)
    out.meta["packing"] = {"tool": tool_label(r.stdout), "tolerance": tolerance, "seed": seed,
                           "counts": {sp.molecule.name: sp.count for sp in specs}}
    for k in ("nonbonded", "silanols", "cellulose"):    # the slab's validated cutoff (AMBER-IFF) and its surface
        if slab.meta.get(k):
            out.meta[k] = slab.meta[k]
    out.meta["interface"] = {
        "slab": slab.name, "slab_atoms": n_slab, "slab_source": slab.meta.get("iff_model") or (slab.meta.get("cellulose") or {}).get("label"),
        "geometry": "periodic sandwich: the layer between the slab and its periodic image along c",
        "cleaved_bulk_cell": bool(empty < MIN_EMPTY),
        "slab_thickness_A": round(t, 4), "layer_thickness_A": round(layer, 4), "gap_A": gap,
        "area_A2": round(area, 4), "layer_density_g_cm3": round(rho, 5)}
    return InterfaceResult(out, t, layer, gap, area, rho, dmin, wd / "pack.inp")


def _contacts(s: System, first_packed: int, cut: float) -> tuple[float, int]:
    """The shortest distance (minimum image, any periodic cell) from a packed atom to an atom of another molecule, and
    how many such pairs are closer than ``cut``."""
    m = np.asarray(s.cell.matrix, float)
    pos = np.asarray(s.positions, float)
    frac = s.cell.to_fractional(pos)
    pos = (frac - np.floor(frac)) @ m
    mol = np.asarray(s.atoms["mol"])
    shifts = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float) @ m
    images = (pos[None, :, :] + shifts[:, None, :]).reshape(-1, 3)
    owner = np.tile(np.arange(len(pos)), len(shifts))
    tree = cKDTree(images)
    packed = np.arange(first_packed, len(pos))
    best, close = np.inf, 0
    reach = max(cut, 4.0)
    for i, near in zip(packed, tree.query_ball_point(pos[packed], reach)):
        js = owner[near]
        other = mol[js] != mol[i]
        if not other.any():
            continue
        d = np.linalg.norm(images[np.asarray(near)[other]] - pos[i], axis=1)
        best = min(best, float(d.min()))
        close += int((d < cut).sum())
    return best, close
