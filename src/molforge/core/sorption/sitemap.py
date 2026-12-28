"""Where the sorbate sits (ADR-0039 §7): a density map of the molecules' centres in one unit cell.

The configurations come from each run folder: the frames of ``sites.lammpstrj`` (written by runs made from
2026-12-12) from the run's production start on, else its ``final.data`` and last ``checkpoint.data``. Each molecule
becomes its centre of mass (a single-site sorbate: the site), folded into one unit cell of the simulation cell (the
repeats are found from the framework itself), and copied by the crystal's own symmetry operations (spglib on the
framework, so a P1 file of a symmetric crystal gets them too). The centres are binned on a grid and smoothed with a
periodic Gaussian; the density is in molecules per Å³, and its integral over the cell is the mean loading per unit
cell. Sites are the map's local maxima, each with the population within ``radius`` of it (per unit cell), grouped
into symmetry-equivalent sets.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import analysis


class SiteMapError(ValueError):
    pass


@dataclass
class Frame:
    lengths: np.ndarray             # the LAMMPS cell's box (lower-triangular rows a, b, c)
    centres: np.ndarray             # (n, 3) Cartesian


@dataclass
class SiteMap:
    cell: np.ndarray                # the unit cell (rows a, b, c), Å
    density: np.ndarray             # (na, nb, nc) molecules per Å³
    framework_frac: np.ndarray      # the unit cell's framework atoms, fractional
    framework_z: np.ndarray         # their element numbers (from the masses)
    configurations: int
    molecules: int                  # centres before the symmetry copies
    symmetry_ops: int
    repeats: tuple[int, int, int]
    loading_per_cell: float
    sites: list[dict] = field(default_factory=list)
    sources: list[str] = field(default_factory=list)

    @property
    def voxel(self) -> float:
        return abs(float(np.linalg.det(self.cell))) / self.density.size

    def projection(self, axis: int) -> np.ndarray:
        """The column density (molecules per Å² of the projected face) along cell axis 0, 1 or 2."""
        i, j = [k for k in range(3) if k != axis]
        pixel = _face_area(self.cell, axis) / (self.density.shape[i] * self.density.shape[j])
        return self.density.sum(axis=axis) * self.voxel / pixel


def _face_area(cell: np.ndarray, axis: int) -> float:
    i, j = [k for k in range(3) if k != axis]
    return float(np.linalg.norm(np.cross(cell[i], cell[j])))


# --------------------------------------------------------------------------- reading
def _data_file(path: Path) -> tuple[np.ndarray, dict[int, float], np.ndarray]:
    """A LAMMPS data file: (box rows, masses by type, atoms [id, mol, type, x, y, z])."""
    lines = Path(path).read_text(encoding="ascii", errors="replace").splitlines()
    lo_hi, tilt = {}, (0.0, 0.0, 0.0)
    masses, atoms = {}, []
    sec = None
    for ln in lines[1:]:
        s = ln.split("#")[0].strip()
        if not s:
            continue
        w = s.split()
        if w[-1] in ("xhi", "yhi", "zhi"):
            lo_hi[w[-1][0]] = (float(w[0]), float(w[1]))
            continue
        if w[-1] == "yz" and len(w) == 6:
            tilt = tuple(float(v) for v in w[:3])
            continue
        if w[0][0].isalpha():
            sec = w[0]
            continue
        if sec == "Masses":
            masses[int(w[0])] = float(w[1])
        elif sec == "Atoms":
            atoms.append((int(w[0]), int(w[1]), int(w[2]), float(w[4]), float(w[5]), float(w[6])))
    if len(lo_hi) != 3:
        raise SiteMapError(f"{path}: no box")
    lx, ly, lz = (lo_hi[k][1] - lo_hi[k][0] for k in "xyz")
    xy, xz, yz = tilt
    box = np.array([[lx, 0, 0], [xy, ly, 0], [xz, yz, lz]])
    return box, masses, np.array(atoms, float).reshape(-1, 6)


def _dump_frames(path: Path, after_step: int = 0):
    """``sites.lammpstrj`` frames from ``after_step`` on: (step, box rows, atoms [id, mol, type, x, y, z])."""
    seen = set()
    with open(path, encoding="ascii", errors="replace") as fh:
        while True:
            ln = fh.readline()
            if not ln:
                return
            if not ln.startswith("ITEM: TIMESTEP"):
                continue
            step = int(fh.readline())
            fh.readline()
            n = int(fh.readline())
            head = fh.readline()
            bounds = [[float(v) for v in fh.readline().split()] for _ in range(3)]
            cols = fh.readline().split()[2:]
            rows = [fh.readline().split() for _ in range(n)]
            if step in seen or step < after_step:        # a chunk boundary's frame comes twice
                continue
            seen.add(step)
            if "xy" in head:
                (xlo_b, xhi_b, xy), (ylo_b, yhi_b, xz), (zlo, zhi, yz) = bounds
                xlo = xlo_b - min(0.0, xy, xz, xy + xz)
                xhi = xhi_b - max(0.0, xy, xz, xy + xz)
                ylo, yhi = ylo_b - min(0.0, yz), yhi_b - max(0.0, yz)
            else:
                (xlo, xhi), (ylo, yhi), (zlo, zhi) = [b[:2] for b in bounds]
                xy = xz = yz = 0.0
            box = np.array([[xhi - xlo, 0, 0], [xy, yhi - ylo, 0], [xz, yz, zhi - zlo]])
            k = {c: i for i, c in enumerate(cols)}
            a = np.array([[float(r[k[c]]) for c in ("id", "mol", "type", "x", "y", "z")] for r in rows]).reshape(-1, 6)
            yield step, box, a


def _centres(atoms: np.ndarray, box: np.ndarray, sorbate_types: set[int], masses: dict[int, float]) -> np.ndarray:
    """Centres of mass of the sorbate molecules (atoms grouped by molecule ID; ID 0 = one atom each), each molecule
    made whole by the minimum image about its first site."""
    sel = atoms[np.isin(atoms[:, 2].astype(int), list(sorbate_types))]
    if not len(sel):
        return np.zeros((0, 3))
    inv = np.linalg.inv(box)
    out = []
    mol = sel[:, 1].astype(int)
    for m in np.unique(mol):
        rows = sel[mol == m]
        if m == 0:
            out.extend(rows[:, 3:6])
            continue
        x = rows[:, 3:6]
        d = (x - x[0]) @ inv
        x = x[0] + (d - np.round(d)) @ box
        w = np.array([masses.get(int(t), 1.0) for t in rows[:, 2]])
        out.append((w[:, None] * x).sum(axis=0) / w.sum())
    return np.asarray(out, float).reshape(-1, 3)


def configurations(run: Path) -> tuple[list[Frame], list[str], np.ndarray, dict[int, float], np.ndarray]:
    """A run folder's configurations (``sites.lammpstrj`` after the production start, else final.data and
    checkpoint.data), with the framework of ``system.data``: (frames, sources, framework atoms, masses, box)."""
    run = Path(run)
    box, masses, start = _data_file(run / "system.data")
    fw = start[start[:, 1] == 0] if len(start) else start
    fw_types = set(fw[:, 2].astype(int))
    sorb = set(masses) - fw_types
    frames, sources = [], []
    if (run / "sites.lammpstrj").exists():
        after = 0
        if (run / "samples.txt").exists():
            rows = analysis.read_samples(run / "samples.txt")
            before = analysis.read_samples(run / "samples_before.txt") if (run / "samples_before.txt").exists() \
                else np.zeros((0, 3))
            whole = np.vstack([before, rows]) if len(before) and len(rows) else rows
            if len(rows):
                t0 = analysis.equilibration_start(whole[:, 1]) - len(before)   # a continued run: its own steps
                after = int(rows[t0, 0]) if t0 > 0 else 0
        for _, b, a in _dump_frames(run / "sites.lammpstrj", after):
            frames.append(Frame(b, _centres(a, b, sorb, masses)))
        sources.append(f"{run.name}/sites.lammpstrj ({len(frames)} frames from step {after})")
    if not frames:
        for f in ("final.data", "checkpoint.data"):
            if (run / f).exists():
                b, m, a = _data_file(run / f)
                frames.append(Frame(b, _centres(a, b, sorb, {**masses, **m})))
                sources.append(f"{run.name}/{f}")
    return frames, sources, fw, masses, box


# --------------------------------------------------------------------------- the crystal
def repeats_of(frac: np.ndarray, types: np.ndarray, cells: int, tol: float = 1e-3) -> tuple[int, int, int]:
    """The (na, nb, nc) whose product is ``cells`` and for which the framework repeats itself by 1/n along each
    axis (checked on every atom, in fractional coordinates of the simulation cell)."""
    from scipy.spatial import cKDTree
    tree = cKDTree(np.mod(frac, 1.0), boxsize=1.0 + 1e-12)
    best = None
    divisors = [d for d in range(1, cells + 1) if cells % d == 0]

    def repeats(axis, n):
        if n == 1:
            return True
        shift = np.zeros(3)
        shift[axis] = 1.0 / n
        dist, idx = tree.query(np.mod(frac + shift, 1.0) % (1.0 + 1e-12))
        return bool(np.all(dist < tol) and np.all(types[idx] == types))

    for na in divisors:
        for nb in divisors:
            if cells % (na * nb):
                continue
            nc = cells // (na * nb)
            if repeats(0, na) and repeats(1, nb) and repeats(2, nc):
                if best is None or (na, nb, nc) > best:
                    best = (na, nb, nc)
    if best is None:
        raise SiteMapError(f"the framework does not repeat as {cells} unit cells")
    return best


def symmetry(frac: np.ndarray, types: np.ndarray, symprec: float = 0.05) -> tuple[np.ndarray, np.ndarray]:
    """The framework's own space-group operations in the unit cell's fractional coordinates (rotations, shifts);
    the identity alone when spglib finds none."""
    try:
        import spglib
        ds = spglib.get_symmetry((np.eye(3), frac, types), symprec=symprec)
    except Exception:
        ds = None
    if not ds:
        return np.eye(3, dtype=int)[None], np.zeros((1, 3))
    return np.asarray(ds["rotations"]), np.asarray(ds["translations"])


# --------------------------------------------------------------------------- the map
def site_map(runs: list[Path], cells: int, spacing: float = 0.4, sigma: float = 0.6, radius: float = 1.5,
             min_fraction: float = 0.05, use_symmetry: bool = True) -> SiteMap:
    """The density of the sorbate's centres in one unit cell, from the configurations of ``runs`` (the replicas of
    one pressure, usually). ``spacing`` (Å) is the grid, ``sigma`` (Å) the smoothing, ``radius`` (Å) the sphere
    that counts a site's population; peaks below ``min_fraction`` of the highest are not listed."""
    from scipy import ndimage
    frames, sources, fw, masses, box = [], [], None, None, None
    for r in runs:
        f, s, fw_r, m, b = configurations(r)
        frames += f
        sources += s
        if fw is None:
            fw, masses, box = fw_r, m, b
    if not frames:
        raise SiteMapError("no configurations: the runs have no sites.lammpstrj, final.data or checkpoint.data")
    inv = np.linalg.inv(box)
    fw_frac = np.mod(fw[:, 3:6] @ inv, 1.0)
    fw_types = fw[:, 2].astype(int)
    rep = repeats_of(fw_frac, fw_types, cells)
    R = np.array(rep, float)
    unit = box / R[:, None]
    # the unit cell's own atoms: every atom folded into one cell, the copies of the other cells dropped
    uf = np.mod(fw_frac * R, 1.0)
    key = np.round(uf * 2000).astype(int) % 2000
    _, first = np.unique(key, axis=0, return_index=True)
    first = np.sort(first)
    u_frac, u_types = uf[first], fw_types[first]
    if len(u_frac) * cells != len(fw_frac):
        raise SiteMapError(f"{len(fw_frac)} framework atoms do not fold into {cells} equal unit cells")
    rots, shifts = symmetry(u_frac, u_types) if use_symmetry else (np.eye(3, dtype=int)[None], np.zeros((1, 3)))
    pts = []
    n_mol = 0
    for fr in frames:
        if not len(fr.centres):
            continue
        f = np.mod(fr.centres @ np.linalg.inv(fr.lengths) * R, 1.0)       # folded into one unit cell
        n_mol += len(f)
        pts.append(np.mod(np.einsum("kij,nj->kni", rots, f) + shifts[:, None, :], 1.0).reshape(-1, 3))
    pts = np.vstack(pts) if pts else np.zeros((0, 3))
    lengths = np.linalg.norm(unit, axis=1)
    shape = tuple(max(8, int(round(L / spacing))) for L in lengths)
    H, _ = np.histogramdd(pts, bins=shape, range=[(0, 1)] * 3)
    vol = abs(float(np.linalg.det(unit)))
    voxel = vol / H.size
    norm = len(frames) * cells * len(rots) * voxel
    rho = ndimage.gaussian_filter(H, [sigma / (L / n) for L, n in zip(lengths, shape)], mode="wrap") / norm
    loading = n_mol / len(frames) / cells
    z = np.array([_element(masses.get(int(t), 0.0)) for t in u_types])
    sm = SiteMap(unit, rho, u_frac, z, len(frames), n_mol, len(rots), rep, loading, sources=sources)
    sm.sites = find_sites(sm, rots, shifts, radius, min_fraction)
    return sm


def _element(mass: float) -> int:
    table = {1: 1.008, 6: 12.011, 7: 14.007, 8: 15.999, 13: 26.982, 14: 28.085, 15: 30.974, 16: 32.06, 5: 10.81,
             11: 22.99, 12: 24.305, 19: 39.098, 20: 40.078, 26: 55.845, 29: 63.546, 30: 65.38}
    return min(table, key=lambda k: abs(table[k] - mass)) if mass else 0


def find_sites(sm: SiteMap, rots: np.ndarray, shifts: np.ndarray, radius: float = 1.5,
               min_fraction: float = 0.05) -> list[dict]:
    """The map's local maxima, grouped into symmetry-equivalent sets: per set one representative (fractional and
    Cartesian), the peak density, its multiplicity in the unit cell and the population within ``radius`` (molecules
    per unit cell, summed over the set)."""
    from scipy import ndimage
    rho = sm.density
    if rho.max() <= 0:
        return []
    peak = (rho == ndimage.maximum_filter(rho, size=3, mode="wrap")) & (rho >= min_fraction * rho.max())
    idx = np.argwhere(peak)
    shape = np.array(rho.shape)
    # each peak refined to the density centroid of its 3 x 3 x 3 neighbourhood (periodic), so a site on a special
    # position lands on it rather than half a voxel off
    off = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    frac = np.empty((len(idx), 3))
    for n, v in enumerate(idx):
        w = rho[tuple(((v + off) % shape).T)]
        frac[n] = np.mod((v + 0.5 + (w[:, None] * off).sum(axis=0) / w.sum()) / shape, 1.0)
    edge = float(np.max(np.linalg.norm(sm.cell, axis=1) / shape))
    tol = max(0.6, 1.8 * edge)
    order = np.argsort(-rho[tuple(idx.T)])
    frac, idx = frac[order], idx[order]
    # population within the radius: a sphere of voxels, periodic
    cart_grid = np.stack(np.meshgrid(*[(np.arange(n) + 0.5) / n for n in shape], indexing="ij"), -1)
    G = sm.cell

    def population(f):
        d = cart_grid - f
        d -= np.round(d)
        r = np.linalg.norm(d @ G, axis=-1)
        return float(rho[r <= radius].sum() * sm.voxel)

    groups: list[dict] = []
    taken = np.zeros(len(frac), bool)
    for i, f in enumerate(frac):
        if taken[i]:
            continue
        images = np.mod(np.einsum("kij,j->ki", rots, f) + shifts, 1.0)
        members = []
        for j in range(i, len(frac)):
            if taken[j]:
                continue
            d = images - frac[j]
            d -= np.round(d)
            if np.min(np.linalg.norm(d @ G, axis=1)) < tol:
                taken[j] = True
                members.append(j)
        # merge peaks closer than the radius to an earlier, higher set (a shoulder of the same site)
        if groups:
            seen = np.vstack([g["images"] for g in groups])
            d = seen - f
            d -= np.round(d)
            if np.min(np.linalg.norm(d @ G, axis=1)) < radius:
                continue
        # the distinct images (closer than tol counts as one: a site on or near a special position)
        uniq: list[np.ndarray] = []
        for im in np.mod(images, 1.0):
            if not any(np.linalg.norm(((im - u) - np.round(im - u)) @ G) < tol for u in uniq):
                uniq.append(im)
        # shown at the image farthest from the cell's faces, so its label sits inside the cell
        rep = max(uniq, key=lambda u: float(np.min(np.minimum(u, 1 - u) * np.linalg.norm(G, axis=1))))
        groups.append({"frac": [float(v) for v in rep], "xyz": [float(v) for v in rep @ G],
                       "density": float(rho[tuple(idx[i])]), "multiplicity": int(len(uniq)),
                       "population": population(f) * len(uniq), "images": np.array(uniq)})
    for g in groups:
        g["images"] = g["images"].tolist()
    total = sm.loading_per_cell
    for g in groups:
        g["share"] = g["population"] / total if total else float("nan")
    return groups


# --------------------------------------------------------------------------- output
def write_cube(sm: SiteMap, path: Path, title: str = "MolForge sorption site map") -> Path:
    """A Gaussian cube of the density (molecules per Å³, in bohr units as the format wants) with the framework."""
    bohr = 0.529177210903
    shape = sm.density.shape
    lines = [title, "density of sorbate centres (molecules/bohr^3)"]
    lines.append(f"{len(sm.framework_frac):5d} {0.0:12.6f} {0.0:12.6f} {0.0:12.6f}")
    for k in range(3):
        v = sm.cell[k] / shape[k] / bohr
        lines.append(f"{shape[k]:5d} {v[0]:12.6f} {v[1]:12.6f} {v[2]:12.6f}")
    for z, f in zip(sm.framework_z, sm.framework_frac):
        x = f @ sm.cell / bohr
        lines.append(f"{int(z):5d} {0.0:12.6f} {x[0]:12.6f} {x[1]:12.6f} {x[2]:12.6f}")
    data = (sm.density * bohr ** 3).ravel(order="C")
    body = []
    per = shape[2]
    for start in range(0, len(data), per):
        row = data[start:start + per]
        body += [" ".join(f"{v:12.5e}" for v in row[i:i + 6]) for i in range(0, len(row), 6)]
    Path(path).write_text("\n".join(lines + body) + "\n", encoding="ascii", newline="\n")
    return Path(path)


def write_sites(sm: SiteMap, path: Path) -> Path:
    head = "site,frac_a,frac_b,frac_c,x_A,y_A,z_A,peak_density_per_A3,multiplicity,population_per_cell,share"
    rows = [head] + [f"{k + 1},{s['frac'][0]:.4f},{s['frac'][1]:.4f},{s['frac'][2]:.4f},{s['xyz'][0]:.3f},"
                     f"{s['xyz'][1]:.3f},{s['xyz'][2]:.3f},{s['density']:.5g},{s['multiplicity']},"
                     f"{s['population']:.4f},{s['share']:.4f}" for k, s in enumerate(sm.sites)]
    Path(path).write_text("\n".join(rows) + "\n", encoding="utf-8")
    return Path(path)


AXES = "abc"


def label_at(site: dict, i: int, j: int) -> tuple[float, float]:
    """The fractional (i, j) of the site's image that lies farthest inside the projected face."""
    ims = np.asarray(site.get("images") or [site["frac"]], float)
    k = int(np.argmax(np.minimum(np.minimum(ims[:, i], 1 - ims[:, i]), np.minimum(ims[:, j], 1 - ims[:, j]))))
    return float(ims[k, i]), float(ims[k, j])


def plot(sm: SiteMap, path: Path, title: str = "", axes: str = "abc", sites: int = 6) -> list[Path]:
    """The column density projected along each of ``axes``, the framework's T atoms (heaviest element) as dots and
    the first ``sites`` sites numbered. PNG and SVG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(axes)
    fig, axs = plt.subplots(1, n, figsize=(4.2 * n, 4.0), squeeze=False)
    heavy = sm.framework_z == sm.framework_z.max() if len(sm.framework_z) else np.zeros(0, bool)
    for ax, name in zip(axs[0], axes):
        k = AXES.index(name)
        i, j = [m for m in range(3) if m != k]
        img = sm.projection(k)
        Li, Lj = np.linalg.norm(sm.cell[i]), np.linalg.norm(sm.cell[j])
        im = ax.imshow(img.T, origin="lower", extent=(0, Li, 0, Lj), cmap="viridis", interpolation="bilinear")
        f = sm.framework_frac[heavy]
        ax.scatter(f[:, i] * Li, f[:, j] * Lj, s=6, c="white", edgecolors="none", alpha=0.8)
        for m, s in enumerate(sm.sites[:sites]):
            u, v = label_at(s, i, j)
            ax.text(u * Li, v * Lj, str(m + 1), color="#ff7f0e", fontsize=9, ha="center", va="center",
                    fontweight="bold")
        ax.set_xlabel(f"{AXES[i]} (Å)")
        ax.set_ylabel(f"{AXES[j]} (Å)")
        ax.set_title(f"along {name}")
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="molecules per Å²")
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    out = []
    for ext in ("png", "svg"):
        p = Path(path).with_suffix("." + ext)
        fig.savefig(p, dpi=200)
        out.append(p)
    plt.close(fig)
    return out


def has_configurations(run: Path) -> bool:
    return any((Path(run) / f).exists() for f in ("sites.lammpstrj", "final.data", "checkpoint.data")) \
        and (Path(run) / "system.data").exists()


def by_pressure(runs: list[Path]) -> dict[float, list[Path]]:
    """GCMC run folders grouped by pressure (from their meta.json), lowest first."""
    import json
    out: dict[float, list[Path]] = {}
    for r in runs:
        m = json.loads((Path(r) / "meta.json").read_text(encoding="utf-8"))
        if m.get("kind", "gcmc") == "gcmc" and m.get("framework") != "empty box":
            out.setdefault(float(m["P_bar"]), []).append(Path(r))
    return dict(sorted(out.items()))


def make_maps(folder: Path, pressures: list[float] | None = None, out: Path | None = None, **kw) -> list[dict]:
    """A site map per pressure of a sorption folder (a returned bundle or a local isotherm folder): the cube, the
    sites table and the projections in ``out`` (default ``<folder>/sitemap``). Returns one record per pressure."""
    import json

    from ..properties.sorption import run_folders
    folder = Path(folder)
    groups = by_pressure(run_folders(folder))
    if not groups:
        raise SiteMapError(f"{folder} holds no GCMC runs in a framework")
    if pressures:
        want = {float(p) for p in pressures}
        missing = want - set(groups)
        if missing:
            raise SiteMapError(f"no runs at {', '.join(f'{p:g}' for p in sorted(missing))} bar "
                               f"(the folder has {', '.join(f'{p:g}' for p in groups)})")
        groups = {p: r for p, r in groups.items() if p in want}
    out = Path(out) if out else folder / "sitemap"
    out.mkdir(parents=True, exist_ok=True)
    records = []
    for P, runs in groups.items():
        meta = json.loads((runs[0] / "meta.json").read_text(encoding="utf-8"))
        sm = site_map(runs, int(meta.get("cells", 1)), **kw)
        stem = out / f"sitemap_{P:g}bar"
        host = meta.get("crystal") or f"the {meta.get('framework', '')} host"
        title = f"{meta.get('sorbate', '').upper()} in {host}, {meta['T']:g} K, {P:g} bar"
        files = [write_cube(sm, stem.with_suffix(".cube"), title), write_sites(sm, stem.with_name(stem.name + "_sites.csv")),
                 *plot(sm, stem, title)]
        records.append({"P_bar": P, "map": sm, "files": files, "title": title})
    return records


def report(sm: SiteMap, P: float, sites: int = 8) -> list[str]:
    lines = [f"{P:g} bar: {sm.loading_per_cell:.2f} molecules per unit cell from {sm.configurations} configuration(s) "
             f"({sm.molecules} molecules, x{sm.symmetry_ops} by symmetry; unit cell {sm.repeats[0]}x{sm.repeats[1]}x"
             f"{sm.repeats[2]} in the box)"]
    for k, s in enumerate(sm.sites[:sites]):
        f = s["frac"]
        lines.append(f"  site {k + 1}: ({f[0]:.3f}, {f[1]:.3f}, {f[2]:.3f}) x{s['multiplicity']}, "
                     f"{s['population']:.2f} per cell ({100 * s['share']:.0f} %)")
    listed = sum(s["share"] for s in sm.sites[:sites])
    lines.append(f"  the listed sites hold {100 * listed:.0f} % within {1.5:g} Å; the rest lies between them")
    if sm.configurations < 20:
        lines.append(f"  warning: only {sm.configurations} configurations (runs before 2026-12-12 saved no frames): "
                     "the map shows where molecules sit, the populations are rough")
    return lines
