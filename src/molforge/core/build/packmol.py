"""Amorphous packing with the locally built Packmol (m3g/packmol 21.2.3, MIT).

Always uses Packmol's ``pbc`` keyword: without it, molecules packed flush against opposite faces
overlap once the box is periodic (observed: 134 pairs < 2 Å vs 0 with pbc; docs/environment.md).
The minimum-image intermolecular distance is checked after packing.
"""
from __future__ import annotations

import re
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .. import tools
from ..model.system import Cell, System, TypeRow, label_conflict, same_parameters

AVOGADRO = 6.02214076e23


@dataclass
class PackSpec:
    molecule: System
    count: int


@dataclass
class PackResult:
    system: System
    box_length: float
    density_g_cm3: float
    min_distance: float
    input_file: Path


class PackError(RuntimeError):
    pass


SHIPPED_VERSION = "21.2.3"


def tool_label(stdout: str) -> str:
    """Which Packmol packed the box, from the version it prints: MolForge builds and bundles 21.2.3; another binary
    (``MOLFORGE_PACKMOL``) is named as such."""
    m = re.search(r"Version\s+(\d+(?:\.\d+)+)", stdout or "")
    if not m:
        return "Packmol (version not reported)"
    v = m.group(1)
    return f"Packmol {v}" + (" (local build)" if v == SHIPPED_VERSION else
                             f" (not the version MolForge ships, {SHIPPED_VERSION})")


def box_length_for_density(specs: list[PackSpec], density_g_cm3: float) -> float:
    mass_g = sum(sp.count * sp.molecule.total_mass_amu() for sp in specs) / AVOGADRO
    vol_A3 = mass_g / density_g_cm3 * 1e24
    return vol_A3 ** (1 / 3)


def check_type_labels(molecules: list[System]) -> None:
    """A box merges its species' type tables by label (``System.replicate_molecule``), so one label must mean one set
    of parameters. Checked here before Packmol runs, naming the label and both species (for example a term fitted for
    one species and the force field's own for another); ``PackError`` otherwise."""
    seen: dict[tuple[str, str], tuple[str, TypeRow]] = {}
    for m in molecules:
        for kind, table in m.types.items():
            for r in table:
                first = seen.setdefault((kind, r.label), (m.name, r))
                if not same_parameters(first[1], r):
                    raise PackError(str(label_conflict(kind, first[1], r, first[0], m.name)))


def pretyped(m: System) -> bool:
    """A species that comes typed and charged: a water model (``ff/water.py``) or a species of the user's parameter
    file (``ff/paramfile.py``). It is never re-typed, and never gives the box its force-field record."""
    return bool(m.meta.get("water_model") or m.meta.get("param_file"))


def combine_forcefields(out: System, molecules: list[System], check_types: bool = True) -> None:
    """The force-field record of a box made of ``molecules``: the mixing guard (ADR-0022 §4: different force fields
    only in a documented combination, whose conditions are checked on these molecules; raises ``MixingError``), then
    the main force field's styles, charges and citation, and the combination used."""
    from ..ff import plugins
    ff_ids = sorted({plugins.plugin_id_of(m) for m in molecules})
    combo = plugins.check_mixture(ff_ids)
    pots = sorted({(m.meta.get("forcefield") or {}).get("potential") for m in molecules} - {None})
    if len(pots) > 1:                       # one potential describes the whole box
        raise plugins.MixingError(f"{len(pots)} different potentials in one box ({', '.join(p[:12] for p in pots)}): "
                                  "a potential describes every interaction in the box; use one")
    if combo is not None and combo.verify is not None:
        problems = combo.verify([(plugins.plugin_id_of(m), m) for m in molecules])
        if problems:
            raise plugins.MixingError("; ".join(problems))
    if check_types:
        check_type_labels(molecules)
    keep = ("styles", "styles_source", "forcefield", "charges", "units")
    # the box's force-field record is its main force field's: a water model joins it (core/ff/water.py); a
    # combination may name the main one (PCFF-IFF over PCFF)
    main = next((m for m in molecules if not pretyped(m)), molecules[0])
    if combo is not None and combo.main:
        main = next((m for m in molecules if plugins.plugin_id_of(m) == combo.main), main)
    out.meta.update({k: v for k, v in main.meta.items() if k in keep})
    if len(ff_ids) > 1:
        out.meta["forcefields"] = {"plugins": ff_ids, "combination": combo.citation, "cross": combo.cross}
        if combo.own_mixing:                  # e.g. UFF's geometric rule among UFF atom types (ADR-0043 c)
            pid, rule = combo.own_mixing
            labels = sorted({r.label for m in molecules if plugins.plugin_id_of(m) == pid for r in m.types["atom"]})
            out.meta["forcefields"]["own_mixing"] = {"plugin": pid, "rule": rule, "labels": labels}
        if combo.conditions:
            out.meta["forcefields"]["label"] = combo.conditions
    bodies = [r for m in molecules for r in m.meta.get("rigid_bodies", [])]
    if bodies:                              # rigid ions (ADR-0051 §2): fix rigid/small in every stage
        out.meta["rigid_bodies"] = [r for i, r in enumerate(bodies) if r not in bodies[:i]]
    pfs = []
    for m in molecules:                     # the user's published ion sets, with their sources and any scaling
        if m.meta.get("param_file"):
            row = {**m.meta["param_file"], "charge_scaling": m.meta.get("charge_scaling")}
            if row not in pfs:
                pfs.append(row)
    if pfs:
        out.meta["param_files"] = pfs
        zs = sorted({m.meta["charge_scaling"] for m in molecules if m.meta.get("charge_scaling")})
        if zs:
            out.meta["charge_scaling"] = zs[0] if len(zs) == 1 else zs
    rigid = [r for m in molecules for r in m.meta.get("rigid", [])]
    if rigid:
        out.meta["rigid"] = [r for i, r in enumerate(rigid) if r not in rigid[:i]]
    models = sorted({m.meta["water_model"] for m in molecules if m.meta.get("water_model")})
    if models:
        out.meta["water_model"] = ", ".join(models)


def _write_xyz(s: System, path: Path) -> None:
    lines = [str(s.n_atoms), s.name]
    for sym, (x, y, z) in zip(s.symbols(), s.positions):
        lines.append(f"{sym} {x:.6f} {y:.6f} {z:.6f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


MAX_ATOMS = 5_000_000            # above this Packmol and the box's own tables run out of memory on a desktop


def _check_inputs(specs, density, box_length) -> None:
    """Refuse what Packmol would fail on with only an exit code (or Python with a division by zero)."""
    if not specs:
        raise PackError("nothing to pack: add at least one molecule with a count of 1 or more")
    for sp in specs:
        n = sp.count
        if not isinstance(n, (int, np.integer)) or n < 1:
            raise PackError(f"the count of {sp.molecule.name} is {n!r}: give a whole number of 1 or more "
                            "(leave a species out instead of packing 0 of it)")
        if sp.molecule.n_atoms == 0:
            raise PackError(f"{sp.molecule.name} has no atoms")
        if not np.all(np.isfinite(sp.molecule.positions)):
            raise PackError(f"{sp.molecule.name} has coordinates that are not numbers (NaN or infinite): rebuild or "
                            "re-import it")
    total = sum(int(sp.count) * sp.molecule.n_atoms for sp in specs)
    if total > MAX_ATOMS:
        raise PackError(f"{total:,} atoms are too many to pack (at most {MAX_ATOMS:,}): use fewer molecules")
    if density is not None and not (np.isfinite(density) and density > 0):
        raise PackError(f"the density is {density!r}: give a positive number in g/cm³ (about 0.5 to 1.5 for "
                        "organic liquids before the NPT stage)")
    if box_length is not None and not (np.isfinite(box_length) and box_length > 0):
        raise PackError(f"the box length is {box_length!r}: give a positive number in Å")


def pack(specs: list[PackSpec], *, density_g_cm3: float | None = None, box_length: float | None = None,
         tolerance: float = 2.0, seed: int = 1234, name: str = "box", workdir: str | Path | None = None,
         timeout: float = 3600, check_types: bool = True) -> PackResult:
    """``check_types=False`` only for a box re-typed at once from one type set (a network's mixture)."""
    if (density_g_cm3 is None) == (box_length is None):
        raise ValueError("give exactly one of density_g_cm3 or box_length")
    _check_inputs(specs, density_g_cm3, box_length)
    exe = tools.packmol().require()
    L = box_length if box_length is not None else box_length_for_density(specs, density_g_cm3)
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_packmol_"))
    wd.mkdir(parents=True, exist_ok=True)
    inp = [f"# Packmol input written by MolForge ({name})", f"tolerance {tolerance}", f"seed {seed}",
           "filetype xyz", "output packed.xyz", f"pbc 0. 0. 0. {L:.6f} {L:.6f} {L:.6f}", ""]
    for k, sp in enumerate(specs):
        f = f"mol{k}.xyz"
        _write_xyz(sp.molecule, wd / f)
        inp += [f"structure {f}", f"  number {sp.count}", f"  inside box 0. 0. 0. {L:.6f} {L:.6f} {L:.6f}",
                "end structure", ""]
    (wd / "pack.inp").write_text("\n".join(inp), encoding="utf-8")
    r = tools.run([exe], cwd=wd, stdin_path=wd / "pack.inp", timeout=timeout)
    (wd / "packmol.log").write_text(r.stdout, encoding="utf-8")
    if "ENDED WITHOUT PERFECT PACKING" in r.stdout:
        what = ", ".join(f"{sp.count} × {sp.molecule.name}" for sp in specs)
        at = f"{density_g_cm3:g} g/cm³" if density_g_cm3 is not None else f"a {L:.1f} Å box"
        raise PackError(f"Packmol could not fit {what} at {at} (box {L:.1f} Å) without overlaps: it moves each "
                        "molecule as a rigid copy, so long or bulky molecules need room. Pack at a lower density "
                        f"(the NPT stage compresses the box afterwards). Packmol's log: {wd / 'packmol.log'}")
    if "unable to put the molecules" in r.stdout:
        size = max(float(np.ptp(sp.molecule.positions, axis=0).max()) for sp in specs)
        raise PackError(f"Packmol could not place the molecules inside the {L:.1f} Å box at all: the largest is "
                        f"{size:.1f} Å across. Pack at a lower density or with more molecules, so the box is larger "
                        f"than the molecules. Packmol's log: {wd / 'packmol.log'}")
    if r.returncode != 0 or "Success!" not in r.stdout or not (wd / "packed.xyz").exists():
        raise PackError(f"Packmol failed (exit {r.returncode}); see {wd / 'packmol.log'}\n{r.stdout[-1000:]}")
    xyz = np.loadtxt(wd / "packed.xyz", skiprows=2, usecols=(1, 2, 3)).reshape(-1, 3)

    out = System(name)
    combine_forcefields(out, [sp.molecule for sp in specs], check_types)
    cursor = 0
    for sp in specs:
        n = sp.molecule.n_atoms
        coords = [xyz[cursor + i * n: cursor + (i + 1) * n] for i in range(sp.count)]
        cursor += n * sp.count
        out.replicate_molecule(sp.molecule, coords, check_types)
    out.cell = Cell.orthorhombic(L, L, L)
    # periodic minimum-image check of intermolecular contacts
    mol = out.atoms["mol"]
    tree = cKDTree(np.mod(out.positions, L), boxsize=L)
    pairs = tree.query_pairs(tolerance * 0.98, output_type="ndarray")
    inter = pairs[mol[pairs[:, 0]] != mol[pairs[:, 1]]] if len(pairs) else pairs
    dmin = _min_intermolecular(tree, out.positions, mol, L)
    if len(inter):
        raise PackError(f"{len(inter)} intermolecular pairs closer than {tolerance * 0.98:.2f} Å under PBC")
    rho = out.total_mass_amu() / AVOGADRO / (L ** 3 * 1e-24)
    out.meta["packing"] = {"tool": tool_label(r.stdout), "tolerance": tolerance, "seed": seed,
                           "counts": {sp.molecule.name: sp.count for sp in specs}, "box_length": L}
    return PackResult(out, L, rho, dmin, wd / "pack.inp")


SLAB_MARGIN = 3.0      # Å between the packed region and each z face: about a wall's sigma (wall/lj93 minimum 0.86 sigma)


@dataclass
class SlabResult:
    system: System
    lateral: float             # Å, the square in-plane cell edge
    height: float              # Å, the box along z (wall face to wall face)
    packed_height: float       # Å, the region the molecules were packed into
    density_g_cm3: float       # in the packed region
    input_file: Path


def slab_dims(specs: list[PackSpec], density_g_cm3: float, lateral: float | None = None,
              aspect: float = 1.0) -> tuple[float, float]:
    """(in-plane edge, packed height) of a slab of ``specs`` at ``density_g_cm3``. ``lateral`` fixes the in-plane
    edge (both slabs of a weld share it); otherwise the packed region is ``aspect`` times as high as it is wide."""
    vol = box_length_for_density(specs, density_g_cm3) ** 3
    if lateral is None:
        if aspect <= 0:
            raise ValueError("aspect must be positive")
        lateral = (vol / aspect) ** (1 / 3)
    return float(lateral), float(vol / lateral ** 2)


def pack_slab(specs: list[PackSpec], *, density_g_cm3: float, lateral: float | None = None, aspect: float = 1.0,
              margin: float = SLAB_MARGIN, tolerance: float = 2.0, seed: int = 1234, name: str = "slab",
              workdir: str | Path | None = None, timeout: float = 3600, check_types: bool = True) -> SlabResult:
    """A slab for a wall-bounded cure (ADR-0025): periodic in x and y, closed along z. The molecules fill a square
    in-plane cell and a height that gives ``density_g_cm3``, ``margin`` Å from each z face, where the walls go.
    The cell is marked non-periodic along z, so the non-bonded rules leave the tail correction off."""
    exe = tools.packmol().require()
    L, h = slab_dims(specs, density_g_cm3, lateral, aspect)
    H = h + 2 * margin
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_packmol_"))
    wd.mkdir(parents=True, exist_ok=True)
    # Packmol's pbc is periodic in all three directions: its z range is made far larger than the box, so nothing
    # is wrapped along z; "inside box" keeps every atom between the margins
    inp = [f"# Packmol input written by MolForge ({name}, slab)", f"tolerance {tolerance}", f"seed {seed}",
           "filetype xyz", "output packed.xyz", f"pbc 0. 0. {-10 * H:.6f} {L:.6f} {L:.6f} {11 * H:.6f}", ""]
    for k, sp in enumerate(specs):
        f = f"mol{k}.xyz"
        _write_xyz(sp.molecule, wd / f)
        inp += [f"structure {f}", f"  number {sp.count}",
                f"  inside box 0. 0. {margin:.6f} {L:.6f} {L:.6f} {H - margin:.6f}", "end structure", ""]
    (wd / "pack.inp").write_text("\n".join(inp), encoding="utf-8")
    r = tools.run([exe], cwd=wd, stdin_path=wd / "pack.inp", timeout=timeout)
    (wd / "packmol.log").write_text(r.stdout, encoding="utf-8")
    if r.returncode != 0 or "Success!" not in r.stdout or not (wd / "packed.xyz").exists():
        raise PackError(f"Packmol failed (exit {r.returncode}); see {wd / 'packmol.log'}\n{r.stdout[-1000:]}")
    xyz = np.loadtxt(wd / "packed.xyz", skiprows=2, usecols=(1, 2, 3)).reshape(-1, 3)
    out = System(name)
    combine_forcefields(out, [sp.molecule for sp in specs], check_types)
    cursor = 0
    for sp in specs:
        n = sp.molecule.n_atoms
        out.replicate_molecule(sp.molecule, [xyz[cursor + i * n: cursor + (i + 1) * n] for i in range(sp.count)],
                               check_types)
        cursor += n * sp.count
    z = out.positions[:, 2]
    if z.min() < margin - 0.5 or z.max() > H - margin + 0.5:     # Packmol's box restraint is soft (~0.1 Å)
        raise PackError(f"Packmol put atoms outside the slab region ({z.min():.2f}-{z.max():.2f} Å)")
    cell = Cell.orthorhombic(L, L, H)
    cell.pbc = (True, True, False)
    out.cell = cell
    mol = out.atoms["mol"]                    # contacts: periodic in x and y only
    pos = out.positions.copy()
    pos[:, :2] = np.mod(pos[:, :2], L)
    tree = cKDTree(pos, boxsize=[L, L, 20 * H])
    pairs = tree.query_pairs(tolerance * 0.98, output_type="ndarray")
    inter = pairs[mol[pairs[:, 0]] != mol[pairs[:, 1]]] if len(pairs) else pairs
    if len(inter):
        raise PackError(f"{len(inter)} intermolecular pairs closer than {tolerance * 0.98:.2f} Å")
    rho = out.total_mass_amu() / AVOGADRO / (L * L * h * 1e-24)
    out.meta["packing"] = {"tool": tool_label(r.stdout), "tolerance": tolerance, "seed": seed,
                           "counts": {sp.molecule.name: sp.count for sp in specs}, "slab": {
                               "lateral": L, "height": H, "packed_height": h, "margin": margin}}
    return SlabResult(out, L, H, h, rho, wd / "pack.inp")


def _min_intermolecular(tree: cKDTree, pos: np.ndarray, mol: np.ndarray, L: float) -> float:
    d, idx = tree.query(np.mod(pos, L), k=min(24, len(pos)))
    best = np.inf
    for i in range(len(pos)):
        for dist, j in zip(d[i][1:], idx[i][1:]):
            if mol[j] != mol[i]:
                best = min(best, dist)
                break
    return float(best)
