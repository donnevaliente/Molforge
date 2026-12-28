"""Score charge sets against a periodic DFT electrostatic potential (ADR-0046, the check of fragment charges).

A CP2K ``charges`` job writes its Hartree potential as a cube (``V_HARTREE_CUBE``). This module picks the points
CP2K's RESP module fits to (sphere sampling: outside every atom's scaled UFF radius, within the largest scaled
radius of one, on the grid points whose indices are multiples of the RESP stride) and computes, for any set of
atomic charges, the potential CP2K's periodic RESP fit uses: Gaussian charges of width ``WIDTH`` (exp(-eta r^2),
eta 11.249 Å^-2 by default) in the periodic cell, without the G = 0 term. With the REPEAT offset (the constant that
fits best, so the potential's arbitrary zero drops out) the errors are the ones CP2K prints:

    RMS  = sqrt( sum (V_QM - V_q - offset)^2 / n )
    RRMS = sqrt( sum (V_QM - V_q - offset)^2 / sum V_QM^2 )

(CP2K 2022.1, qs_resp.F, print_pot_from_resp_charges; V_QM is minus the printed cube, which holds the potential of
CP2K's electron-positive density). Implemented here from that description, not from CP2K's code. The check of the
whole chain is to score CP2K's own fitted charges: the RRMS must come out as the one CP2K printed.

The potential is an Ewald split: the short part [erf(sqrt(eta) r) - erf(sqrt(beta) r)] / r summed over images
within ``rc``, the smooth part 4 pi / V exp(-G^2 / 4 beta) / G^2 on an FFT grid, interpolated to the points with a
periodic cubic spline. Constants (each part's G = 0 term) are left out: the offset absorbs them.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np

BOHR = 0.529177210903          # Å
HARTREE_EV = 27.211386245988
COULOMB_EV_A = 14.399645478425  # e^2 / (4 pi eps0) in eV Å: the potential of a unit charge at 1 Å, in V
WIDTH_DEFAULT = 11.249          # Å^-2, CP2K's RESP WIDTH default


@dataclass
class Cube:
    origin: np.ndarray         # Å
    voxel: np.ndarray          # 3 x 3, Å (rows: the step along each grid axis)
    data: np.ndarray           # values as written (hartree for a CP2K potential cube)
    numbers: np.ndarray        # atomic numbers
    positions: np.ndarray      # Å


def read_cube(path: Path) -> Cube:
    """A Gaussian cube file (CP2K's layout: bohr, x slowest, z fastest)."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        fh.readline()
        t = fh.readline().split()
        nat, origin = int(t[0]), np.array([float(x) for x in t[1:4]])
        shape, vox = [], []
        for _ in range(3):
            t = fh.readline().split()
            shape.append(int(t[0]))
            vox.append([float(x) for x in t[1:4]])
        unit = BOHR if shape[0] > 0 else 1.0
        shape = [abs(n) for n in shape]
        nums, pos = [], []
        for _ in range(abs(nat)):
            t = fh.readline().split()
            nums.append(int(float(t[0])))
            pos.append([float(x) for x in t[2:5]])
        data = np.array(fh.read().split(), dtype=float)
    if data.size != np.prod(shape):
        raise ValueError(f"{path}: {data.size} values for a {shape[0]} x {shape[1]} x {shape[2]} grid")
    return Cube(origin * unit, np.array(vox) * unit, data.reshape(shape), np.array(nums),
                np.array(pos) * unit)


def uff_radius(symbol: str) -> float:
    """The UFF van der Waals radius x_i / 2 in Å (Rappé 1992, through RDKit's UFF table), rounded to three decimals
    half up, as CP2K's AUTO_VDW_RADII_TABLE UFF lists it (C 1.926, O 1.750, H 1.443)."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")
    try:
        m = Chem.MolFromSmiles(f"[{symbol}]")
        p = AllChem.GetUFFVdWParams(Chem.AddHs(m), 0, 0) if m is not None else None
    finally:
        RDLogger.EnableLog("rdApp.*")
    if not p:
        raise ValueError(f"no UFF radius for {symbol} (RDKit cannot type the neutral atom); give the radii")
    return float((Decimal(repr(p[0])) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def _wrap(d: np.ndarray, cell: np.ndarray, inv: np.ndarray) -> np.ndarray:
    """Vectors reduced by rounding their fractional coordinates (CP2K's pbc())."""
    s = d @ inv
    s -= np.round(s)
    return s @ cell


def fit_points(cube: Cube, cell: np.ndarray, symbols: list[str], positions: np.ndarray, *, cube_stride: int = 1,
               resp_stride: int = 2, rmin_scale: float = 1.0, rmax_scale: float = 100.0,
               radii: dict | None = None, chunk: int = 200_000, slab: list[dict] | None = None,
               slab_range=(3.0, 5.0), slab_length: float = 3.0) -> np.ndarray:
    """Indices (into ``cube.data.ravel()``) of the points CP2K's sphere sampling fits to; with ``slab`` (CP2K's
    SLAB_SAMPLING sections, ``{"atoms" (1-based), "direction"}``), its slab sampling's instead: a point is kept when,
    for some listed atom, its minimum-image offset from the atom along the section's axis (signed: Z counts up,
    -Z down) lies strictly inside ``slab_range`` Å and both other components are under ``slab_length`` Å in size.
    No atom is excluded around in slab sampling (CP2K 2022.1 qs_resp.F, get_fitting_points).

    The full grid has N_i = cube_stride x |a_i| / |voxel_i| points per axis, indexed from -N_i / 2 (Fortran's
    integer division); CP2K keeps the indices that are multiples of ``resp_stride``, and the cube holds every
    ``cube_stride``-th point from the lowest. When the two strides do not line up, the points kept are the cube's
    points on the same rule, the nearest equivalent set."""
    cell = np.asarray(cell, float)
    shape = cube.data.shape
    full = [int(round(cube_stride * np.linalg.norm(cell[i]) / np.linalg.norm(cube.voxel[i]))) for i in range(3)]
    keep_axis = []
    for i in range(3):
        lb = -(full[i] // 2)
        j = lb + cube_stride * np.arange(shape[i])
        ok = (j % resp_stride) == 0
        if not ok.any():                    # strides that never meet: every resp_stride-th cube point instead
            ok = (np.arange(shape[i]) % max(1, resp_stride // cube_stride)) == 0
        keep_axis.append(np.nonzero(ok)[0])
    radii = radii or {}
    rmin_el = {s: (radii.get(s) or uff_radius(s)) * rmin_scale for s in set(symbols)}
    rmin = np.array([rmin_el[s] for s in symbols])
    rmax = np.maximum(rmin, rmin * rmax_scale)
    inv = np.linalg.inv(cell)
    ii, jj, kk = np.meshgrid(*keep_axis, indexing="ij")
    ijk = np.stack([ii.ravel(), jj.ravel(), kk.ravel()], 1)
    out = []
    for c0 in range(0, len(ijk), chunk):
        g = ijk[c0:c0 + chunk]
        r = cube.origin + g @ cube.voxel
        if slab:
            lo, hi = (float(x) for x in slab_range)
            keep = np.zeros(len(g), bool)
            for sec in slab:
                d = str(sec["direction"]).upper()
                ax = "XYZ".index(d.lstrip("-"))
                sign = -1.0 if d.startswith("-") else 1.0
                lat = [i for i in range(3) if i != ax]
                for a in sec["atoms"]:
                    v = _wrap(r - positions[int(a) - 1], cell, inv)
                    keep |= ((sign * v[:, ax] > lo) & (sign * v[:, ax] < hi)
                             & (np.abs(v[:, lat[0]]) < slab_length) & (np.abs(v[:, lat[1]]) < slab_length))
            out.append(np.ravel_multi_index(g[keep].T, shape))
            continue
        inside = np.zeros(len(g), bool)
        near = np.zeros(len(g), bool)
        for a in range(len(symbols)):
            d = np.linalg.norm(_wrap(r - positions[a], cell, inv), axis=1)
            inside |= d < rmin[a] + 1e-13 * BOHR
            near |= d <= rmax[a] - 1e-13 * BOHR
        sel = g[~inside & near]
        out.append(np.ravel_multi_index(sel.T, shape))
    return np.concatenate(out) if out else np.zeros(0, int)


def _shifts(cell: np.ndarray, rc: float) -> np.ndarray:
    """Lattice translations that can bring an image within ``rc`` of a point (after rounding).

    After rounding, a vector's fractional coordinates lie in [-1/2, 1/2], so a shift of n along axis i moves it at
    least (|n| - 1/2) h_i from the planes through the point (h_i the cell's height along i): only |n| up to
    ceil(rc / h_i - 1/2) can come within ``rc``. A box higher than 2 rc on every axis needs the nearest image only."""
    vol = abs(np.linalg.det(cell))
    heights = [vol / np.linalg.norm(np.cross(cell[(i + 1) % 3], cell[(i + 2) % 3])) for i in range(3)]
    n = [max(0, int(np.ceil(rc / h - 0.5))) for h in heights]
    rng = [np.arange(-k, k + 1) for k in n]
    m = np.stack(np.meshgrid(*rng, indexing="ij"), -1).reshape(-1, 3)
    return m @ cell


def potential(points: np.ndarray, cell: np.ndarray, positions: np.ndarray, charges: np.ndarray, *,
              eta: float = WIDTH_DEFAULT, beta: float = 0.3, rc: float | None = None, spacing: float = 0.15,
              chunk: int = 100_000) -> np.ndarray:
    """The periodic potential (volts, i.e. eV per e) at ``points`` (Å) of Gaussian charges exp(-eta r^2)
    (normalised, eta in Å^-2) at ``positions``, up to a constant. ``beta`` (Å^-2) splits short from smooth."""
    from scipy.ndimage import map_coordinates, spline_filter
    from scipy.special import erf
    cell = np.asarray(cell, float)
    q = np.asarray(charges, float)
    rc = rc or 4.0 / np.sqrt(beta)          # erfc(4) = 1.5e-8
    inv = np.linalg.inv(cell)
    se, sb = np.sqrt(eta), np.sqrt(beta)
    shifts = _shifts(cell, rc)
    V = np.zeros(len(points))
    for c0 in range(0, len(points), chunk):
        p = points[c0:c0 + chunk]
        acc = np.zeros(len(p))
        for a in range(len(q)):
            if q[a] == 0.0:
                continue
            d0 = _wrap(p - positions[a], cell, inv)
            for t in shifts:
                r = np.linalg.norm(d0 + t, axis=1)
                m = r < rc
                if not m.any():
                    continue
                rr = r[m]
                small = rr < 1e-8
                f = np.empty_like(rr)
                f[~small] = (erf(se * rr[~small]) - erf(sb * rr[~small])) / rr[~small]
                f[small] = 2.0 / np.sqrt(np.pi) * (se - sb)
                acc[m] += q[a] * f
        V[c0:c0 + chunk] = acc
    # the smooth part on an FFT grid
    lengths = np.linalg.norm(cell, axis=1)
    M = [int(2 * np.ceil(L / spacing / 2)) for L in lengths]
    rec = 2 * np.pi * inv.T                 # rows: reciprocal vectors
    h = [np.fft.fftfreq(m, 1.0 / m) for m in M]
    H, K, L3 = np.meshgrid(*h, indexing="ij")
    G = H[..., None] * rec[0] + K[..., None] * rec[1] + L3[..., None] * rec[2]
    G2 = np.einsum("...i,...i", G, G)
    frac = positions @ inv
    Sg = np.zeros(G2.shape, complex)
    for a in range(len(q)):
        if q[a] != 0.0:
            Sg += q[a] * np.exp(-2j * np.pi * (H * frac[a, 0] + K * frac[a, 1] + L3 * frac[a, 2]))
    vol = abs(np.linalg.det(cell))
    with np.errstate(divide="ignore", invalid="ignore"):
        kern = np.where(G2 > 0, 4 * np.pi / vol * np.exp(-G2 / (4 * beta)) / G2, 0.0)
    grid = np.real(np.fft.ifftn(kern * Sg)) * np.prod(M)
    coef = spline_filter(grid, order=3, mode="grid-wrap")
    f = (points @ inv) * np.array(M)
    smooth = map_coordinates(coef, f.T, order=3, mode="grid-wrap", prefilter=False)
    return (V + smooth) * COULOMB_EV_A


def score(v_qm: np.ndarray, v_q: np.ndarray) -> dict:
    """RMS (V), RRMS and the REPEAT offset (V) of a charge set's potential against the DFT one on the same points."""
    off = float(np.mean(v_qm - v_q))
    diff = v_qm - v_q - off
    return {"rms_V": float(np.sqrt(np.mean(diff ** 2))), "rrms": float(np.sqrt(np.sum(diff ** 2) / np.sum(v_qm ** 2))),
            "offset_V": off, "points": int(len(v_qm))}


def score_sets(cube: Cube, cell: np.ndarray, symbols: list[str], positions: np.ndarray, sets: dict[str, np.ndarray],
               *, cube_stride: int = 1, resp: dict | None = None, eta: float = WIDTH_DEFAULT) -> dict:
    """Every charge set of ``sets`` (one charge per atom, in the cube's atom order) scored on CP2K's fit points."""
    r = resp or {}
    slab = None
    if r.get("sampling") == "slab":
        from molforge.core.dft.cp2k import slab_sections
        slab = r.get("sections") or slab_sections(r, positions)
    idx = fit_points(cube, cell, symbols, positions, cube_stride=cube_stride, resp_stride=int(r.get("stride", 2)),
                     rmin_scale=float(r.get("rmin_scale", 1.0)), rmax_scale=float(r.get("rmax_scale", 100.0)),
                     slab=slab, slab_range=r.get("slab_range", (3.0, 5.0)),
                     slab_length=float(r.get("slab_length", 3.0)))
    shape = cube.data.shape
    ijk = np.stack(np.unravel_index(idx, shape), 1)
    pts = cube.origin + ijk @ cube.voxel
    v_qm = -cube.data.ravel()[idx] * HARTREE_EV
    out = {}
    for name, q in sets.items():
        q = np.asarray(q, float)
        if len(q) != len(symbols):
            raise ValueError(f"charge set {name!r}: {len(q)} charges for {len(symbols)} atoms")
        out[name] = {**score(v_qm, potential(pts, cell, positions, q, eta=eta)), "total_charge": float(q.sum())}
    return {"points": int(len(idx)), "sets": out}


def read_charges(path: Path) -> np.ndarray:
    """A charge set: a JSON list, a JSON object with ``charges``, or text with one number per line (# comments)."""
    import json
    text = Path(path).read_text(encoding="utf-8")
    try:
        obj = json.loads(text)
    except ValueError:
        vals = [ln.split("#")[0].strip() for ln in text.splitlines()]
        return np.array([float(v) for v in vals if v], float)
    if isinstance(obj, dict):
        obj = obj.get("charges")
    if not isinstance(obj, list):
        raise ValueError(f"{path}: a list of charges, or an object with 'charges'")
    return np.array(obj, float)


def read_slab_sections(inp: str) -> dict | None:
    """The &SLAB_SAMPLING sections of a CP2K input: ``{"sections": [{"atoms", "direction"}], "range", "length"}``
    (one RANGE and LENGTH, as MolForge writes them), or None for sphere sampling."""
    import re
    secs, rng, length = [], None, 3.0
    for b in re.findall(r"&SLAB_SAMPLING(.*?)&END SLAB_SAMPLING", inp, flags=re.S | re.I):
        kv = {ln.split()[0].upper(): ln.split()[1:] for ln in b.strip().splitlines() if ln.split()}
        atoms = []
        for tok in kv.get("ATOM_LIST", []):
            a, _, b2 = tok.partition("..")
            atoms += list(range(int(a), int(b2) + 1)) if b2 else [int(a)]
        secs.append({"atoms": atoms, "direction": (kv.get("SURF_DIRECTION") or ["Z"])[0].upper()})
        if "RANGE" in kv:
            rng = tuple(float(x) for x in kv["RANGE"][:2])
        if "LENGTH" in kv:
            length = float(kv["LENGTH"][0])
    if not secs:
        return None
    if rng is None:
        raise ValueError("SLAB_SAMPLING without RANGE")
    return {"sections": secs, "range": rng, "length": length}


def score_job(results: Path, sets: dict[str, np.ndarray] | None = None) -> dict:
    """Score charge sets on a finished CP2K ``charges`` job's potential (``results/<job>``): CP2K's own fit (with
    the RRMS CP2K printed beside it: the check that the points and the potential are CP2K's), no charges at all
    (the offset alone), and every set of ``sets``. Saves ``esp_scores.json`` in the job folder."""
    import json
    import re

    from ase.data import chemical_symbols

    from molforge.core.dft.cp2k import RESP_DEFAULTS
    results = Path(results)
    plan = json.loads((results / "dft_plan.json").read_text(encoding="utf-8"))
    report = json.loads((results / "dft_report.json").read_text(encoding="utf-8"))
    if plan.get("task") != "charges" or not report.get("charges"):
        raise ValueError(f"{results.name}: not a finished CP2K charges job (task {plan.get('task')!r})")
    cubes = sorted(results.glob("*v_hartree*.cube"))
    if not cubes:
        raise FileNotFoundError(f"{results.name}: no Hartree potential cube. Charges jobs exported before "
                                "2026-12-16 did not write one: export the job again")
    inp = (results / "run.inp").read_text(encoding="utf-8")
    m = re.search(r"&V_HARTREE_CUBE\s+STRIDE\s+(\d+)", inp)
    cstride = int(m.group(1)) if m else 1
    cube = read_cube(cubes[-1])
    cell = np.array(plan["runs"][0]["cell"], float)
    symbols = [chemical_symbols[z] for z in cube.numbers]
    fit = report["charges"]
    resp = {**RESP_DEFAULTS, **(plan["settings"].get("resp") or {})}
    slab = read_slab_sections(inp)
    if slab:                                  # the sections CP2K ran, from its input (older jobs: one direction)
        resp.update(sampling="slab", sections=slab["sections"], slab_range=slab["range"], slab_length=slab["length"])
    all_sets = {"CP2K fit": np.array(fit["charges"], float), "no charges": np.zeros(len(symbols))}
    all_sets.update(sets or {})
    out = score_sets(cube, cell, symbols, cube.positions, all_sets, cube_stride=cstride, resp=resp,
                     eta=float(resp.get("width", WIDTH_DEFAULT)))
    base = out["sets"]["no charges"]["rms_V"]
    for v in out["sets"].values():   # the part of the potential that depends on the charges, left unexplained
        v["rms_vs_no_charges"] = v["rms_V"] / base if base > 0 else None
    out.update({"job": results.name, "cube": cubes[-1].name, "cube_stride": cstride,
                "cp2k": {"rrms": fit.get("rrms"), "points": fit.get("points")},
                "note": "RRMS = sqrt(sum (V_QM - V_q - offset)^2 / sum V_QM^2) on CP2K's fit points (sphere or slab sampling), "
                        "Gaussian charges (CP2K's RESP WIDTH) in the periodic cell, the best constant offset "
                        "(REPEAT). 'CP2K fit' must reproduce the RRMS CP2K printed (cp2k.rrms). RRMS is normalised by the whole "
                        "potential, whose mean over the fit points can be large (the voids of a crystal); "
                        "rms_vs_no_charges is each set's RMS over the RMS with no charges at all, the share of the "
                        "charge-dependent potential the set leaves unexplained."})
    (results / "esp_scores.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out
