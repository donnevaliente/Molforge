"""Interfaces (ADR-0030; user, 2026-11-30): the work of adhesion as the surface–matrix interaction energy, and the
interfacial shear strength by spring-driven sliding, for a network cured against a silica surface.

**Work of adhesion (``adhesion``).**

- **Per run** (``adhesion_<tag>.dat``): W_int = −⟨U_surface–matrix⟩ / 2A over the averaging window, after the first
  ``skip_ps``, in mJ/m². The sandwich has two faces, hence 2A. The SE is the block error of the mean.
- **The label:** "potential-energy interaction, not the thermodynamic work of adhesion". It has no entropy, and the
  surfaces do not relax as they would after a separation. The thermodynamic W_adh is deferred to a later ADR.
- **With the opt-in pull** (``pull.dat``): the peak stress, the work of separation ∫σ dz per area, the rate, and
  where it broke (weld analysis: at the interface, or in the matrix, which gives a lower bound).

**Interfacial shear strength (``interfacial_shear``).**

- **Per run** (``slide_<tag>.dat``): τ = F / 2A against the matrix's displacement over the surface.
- **The IFSS:** the first maximum of τ after averaging over ``smooth_A`` bins of displacement.
- **The sliding stress:** the mean τ over the last ``tail_fraction`` of the slide.
- **The normal stress:** −pzz, held at ``P_normal``, as mean ± SE.
- **Where it slid** (from ``<tag>_start.data`` and ``slide_<tag>.data``): the matrix atoms within ``layer_A`` of a
  silica face, and how far they moved with the silica (fraction 1) or with the matrix (fraction 0). Below 0.5 it
  slid at the silica face; above, inside the matrix, a cohesive failure, so the IFSS is a lower bound.

**What every result states:** the sliding velocity, the spring stiffness, the normal pressure and the surface: its
name from the project's interface record and, for silica, its silanol density (user, 2026-11-30). A bare-silica
result also notes: "untreated surface; silane-treated fibres would bind more strongly." A cellulose slab cut at the
crystal's cell, not the cell the lattice check relaxed to, says so with the strain along the chains. Replicas are
separate networks. (2026-12-09: the first cellulose results were labelled as silica, its hydroxyls counted as SiOH.)
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import stats
from ..protocol import references as refs
from ..protocol.properties import Adhesion, InterfacialShear
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se

ATM_TO_MPA = 0.101325
KCAL_PER_A2_TO_MJ_M2 = fz.KCAL_PER_A2_TO_MJ_M2
KCAL_PER_A3_TO_MPA = fz.KCAL_PER_A3_TO_MPA
W_LABEL = "potential-energy interaction, not the thermodynamic work of adhesion"
SILANE_NOTE = "untreated surface; silane-treated fibres would bind more strongly"


# --------------------------------------------------------------------------- the surface of a run folder
def surface_atoms(folder: Path) -> int | None:
    """The slab's atom count, from the run's input (``group <id>_surf id 1:N``, property_stages.interface_groups)."""
    p = Path(folder) / "in.protocol"
    if not p.exists():
        return None
    m = re.search(r"^group\s+\S+_surf id 1:(\d+)", p.read_text(encoding="utf-8", errors="replace"), re.M)
    return int(m.group(1)) if m else None


def silanol_density(data_file: Path, n_surface: int) -> dict | None:
    """Silanols (O of the slab bonded to an H) per nm² of one face of the slab in a data file: the box's in-plane
    area, two faces."""
    from ..io.lammps_data import read_data
    if not Path(data_file).exists() or not n_surface:
        return None
    s = read_data(data_file)
    el = np.asarray(s.atoms["element"])
    nb = s.neighbors()
    n = sum(1 for i in range(min(n_surface, s.n_atoms)) if el[i] == 8 and any(el[j] == 1 for j in nb[i]))
    m = np.asarray(s.cell.matrix, float)
    area = float(np.linalg.norm(np.cross(m[0], m[1]))) / 100.0
    return {"silanols": n, "faces": 2, "area_nm2": area, "per_nm2": n / (2 * area)}


def _first_data(folder: Path, names) -> Path | None:
    for n in names:
        if (Path(folder) / n).exists():
            return Path(folder) / n
    return None


def _slab_elements(data_file: Path | None, n_surface: int | None) -> list[str]:
    if not data_file or not n_surface:
        return []
    from ..io.lammps_data import read_data
    from ..model.elements import SYMBOL
    el = np.asarray(read_data(data_file).atoms["element"])[:n_surface]
    return sorted({SYMBOL[int(z)] for z in el})


def _surface_record(folder: Path) -> dict:
    """The slab's atom count and elements; its silanol density only when it is silica (a slab with silicon): an
    organic slab's hydroxyls run through its bulk, so per face they would mean nothing."""
    n = surface_atoms(folder)
    d = _first_data(folder, ["eq.data", "interaction.data", "x_start.data"])
    els = _slab_elements(d, n)
    return {"surface_atoms": n, "surface_elements": els,
            "silanols": silanol_density(d, n) if d and n and "Si" in els else None}


def surface_of(project) -> dict:
    """The surface of the project's interface, from its system record: ``name`` (what to call it in a report),
    ``silica`` and, for a cellulose slab, ``cell``: the strain along the chains when the slab was cut at the crystal's
    cell rather than the one its lattice check relaxed to (for graphite, in-plane against its carbon check's). Empty when the project has no record (a run imported on
    its own)."""
    import json
    if project is None:
        return {}
    try:
        p = project.path("system", "system.cjson")
        d = json.loads(Path(p).read_text(encoding="utf-8"))
    except (OSError, ValueError, AttributeError, TypeError):
        return {}
    meta = (d.get("molforge") or {}).get("meta") or {}
    surf = meta.get("surface") or {}
    if not surf:
        return {}
    cel = surf.get("cellulose")
    carbon = surf.get("carbon")
    out = {"name": surf.get("name", "the surface"), "silica": bool(surf.get("silanols")) or
           "silica" in str(surf.get("name", "")).lower(), "short": "silica"}
    if cel:
        label = cel.get("label") or "cellulose"
        out.update({"name": label, "silica": False, "short": f"cellulose ({cel.get('face', '')})".replace(" ()", "")})
        lc = cel.get("lattice_check") or {}
        cells = (d.get("unitCell") or {})
        try:
            cv = [float(x) for x in cells["cellVectors"][:3]]           # the box's first vector: along the chains
            c_box = math.sqrt(sum(x * x for x in cv)) / float(cel["reps"][0])
            c_relaxed = float(lc["cell"]["c"][0])
            strain = c_box / c_relaxed - 1.0
            if abs(strain) > 0.002:
                out["cell"] = (f"the slab is cut at the crystal's cell: {100 * strain:+.2f} % along the chains against "
                               f"the cell its lattice check relaxed to (c {c_box:.3f} Å, relaxed {c_relaxed:.3f} Å)")
        except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError):
            pass
    if carbon:
        out.update({"name": carbon.get("label") or "graphite (001)", "silica": False,
                    "short": "oxidised graphite (001)" if carbon.get("oxidation") else "graphite (001)"})
        try:
            a_box, a_rel = float(carbon["a_A"]), float(carbon["check"]["a_A"])
            strain = a_box / a_rel - 1.0
            if abs(strain) > 0.002:
                out["cell"] = (f"the slab is built at the crystal's cell: {100 * strain:+.2f} % in-plane against the "
                               f"cell its carbon check relaxed to (a {a_box:.3f} Å, relaxed {a_rel:.3f} Å)")
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            pass
    return out


def _surface_checks(g: dict, shear: bool) -> list[dict]:
    """The "surface" line of a report: the surface's name, its silanol density (silica), the silane note (silica,
    shear) and the cell's strain (cellulose)."""
    sf = g.get("surface") or {}
    silica = sf.get("silica", bool(g.get("silanols")))
    parts = [sf["name"]] if sf.get("name") and not silica else []
    parts += [g.get("silanols")] if silica and g.get("silanols") else []
    if shear and silica:
        parts.append(SILANE_NOTE)
    out = [{"name": "surface", "outcome": "reported", "text": "; ".join(x for x in parts if x)}] if parts else []
    if sf.get("cell"):
        out.append({"name": "cell", "outcome": "reported", "text": sf["cell"]})
    return out


def _surface_labels(g: dict, shear: bool) -> dict:
    sf = g.get("surface") or {}
    silica = sf.get("silica", bool(g.get("silanols")))
    out = {"surface": sf.get("name")} if sf.get("name") else {}
    if silica:
        out["surface_silanols"] = g.get("silanols")
        if shear:
            out["note"] = SILANE_NOTE
    if sf.get("cell"):
        out["cell"] = sf["cell"]
    return out


def _silanol_text(results: list[dict]) -> str | None:
    vals = sorted({round(r["silanols"]["per_nm2"], 2) for r in results if r.get("silanols")})
    return ", ".join(f"{v:.2f}" for v in vals) + " SiOH per nm²" if vals else None


# --------------------------------------------------------------------------- work of adhesion
def read_adhesion(path: Path, timestep_fs: float = 1.0) -> dict:
    d = np.loadtxt(path, comments="#", ndmin=2)
    if not d.size:
        raise ValueError(f"{path}: empty (the run stopped before its first output)")
    return {"t_ps": d[:, 0] * timestep_fs / 1000.0, "u": d[:, 1], "pzz": d[:, 2], "area": d[:, 3]}


def adhesion_job(folder: Path, run: dict, analysis: dict) -> dict:
    from ..analysis import weld as wa
    folder = Path(folder)
    files = sorted(folder.glob("adhesion_*.dat"))
    c = read_adhesion(files[0])
    keep = c["t_ps"] - c["t_ps"][0] >= float(analysis["skip_ps"])
    if keep.sum() < 4:
        keep = np.ones(len(c["t_ps"]), bool)
    w = -c["u"][keep] / (2 * c["area"][keep]) * KCAL_PER_A2_TO_MJ_M2
    st = stats.replica_stat(w, c["t_ps"][keep], drop_fraction=0.0)
    half = len(w) // 2
    drift = float(w[half:].mean() - w[:half].mean()) if half >= 2 else float("nan")
    out = {"kind": "adhesion", "T": float(run["T"]), "file": files[0].name, "W_mJ_m2": [float(w.mean()), float(st.se)],
           "window_ps": float(c["t_ps"][keep][-1] - c["t_ps"][keep][0]) if keep.sum() > 1 else 0.0,
           "drift_mJ_m2": drift, "area_A2": float(c["area"][0]),
           "curve": [[float(a), float(b)] for a, b in zip(c["t_ps"][:: max(1, len(w) // 400)],
                                                         (-c["u"] / (2 * c["area"]) * KCAL_PER_A2_TO_MJ_M2)
                                                         [:: max(1, len(w) // 400)])],
           **_surface_record(folder)}
    pull = folder / "pull.dat"
    end = folder / "interaction.data"
    if pull.exists() and end.exists():
        out["pull"] = wa.pull_metrics(pull, wa.data_box(end)["lz"])
        out["pull"]["rate_per_ns"] = float(run.get("pull_rate", 1.0))
        n = out.get("surface_atoms")
        out["break"] = wa.break_location(folder / "pull.data", n) if n and (folder / "pull.data").exists() else None
    return out


def adhesion_group(results: list[dict]) -> dict:
    one = len(results) == 1
    out = {"property": "adhesion", "n": len(results), "T": results[0]["T"],
           "W_mJ_m2": results[0]["W_mJ_m2"] if one else mean_se([r["W_mJ_m2"][0] for r in results]),
           "W_per_replica": [r["W_mJ_m2"][0] for r in results],
           "drift": [(r["W_mJ_m2"][1], r.get("drift_mJ_m2")) for r in results],
           "silanols": _silanol_text(results)}
    pulls = [r["pull"] for r in results if r.get("pull")]
    if pulls:
        out["pull_work_mJ_m2"] = mean_se([p["work_mJ_m2"] for p in pulls])
        out["pull_peak_MPa"] = mean_se([p["peak_MPa"] for p in pulls])
        out["pull_rate_per_ns"] = pulls[0]["rate_per_ns"]
        out["breaks"] = [(r.get("break") or {}).get("where") for r in results if r.get("pull")]
    out["scatter"] = {"W": {"values": out["W_per_replica"], "thermal_se": [r["W_mJ_m2"][1] for r in results],
                            "unit": "mJ/m²"}}
    out["text"] = (f"W_int {out['W_mJ_m2'][0]:.1f} ± {out['W_mJ_m2'][1]:.1f} mJ/m² ({W_LABEL}) at {out['T']:g} K, "
                   f"{len(results)} networks")
    return out


class AdhesionModule(PropertyModule):
    id = "adhesion"
    name = "Work of adhesion (surface–matrix interaction energy)"
    property = "adhesion"
    version = "1"
    protocol = Adhesion
    analysis_schema: ClassVar[Schema] = {
        "skip_ps": (100.0, "ps", "the start of the interaction run left out (settling)"),
    }

    def default_job(self) -> str:
        return "adhesion"

    def needs(self, run, job):
        out = [Need("adhesion_*.dat", "the surface–matrix interaction energy and the in-plane area",
                    f"{run.get('out_ps', 1)} ps", "the interaction stage"),
               Need("in.protocol", "the surface's atom count (its group line); without it, no silanol density or slip "
                    "location", "", "the job's input", optional=True)]
        if int(run.get("pull", 0)):
            out.append(Need("pull.dat", "strain and stress of the pull", "", "the pull stage (opt-in)"))
        return out

    def analyse_run(self, folder, run, job, analysis):
        return adhesion_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        return {**adhesion_group(results), "surface": surface_of(project)}

    def values(self, g):
        out = [{"name": "W_int (interaction energy per area)", "value": g["W_mJ_m2"][0], "se": g["W_mJ_m2"][1],
                "unit": "mJ/m²"}]
        if g.get("pull_work_mJ_m2"):
            out += [{"name": "work of separation (pull)", "value": g["pull_work_mJ_m2"][0],
                     "se": g["pull_work_mJ_m2"][1], "unit": "mJ/m²"},
                    {"name": "peak stress (pull)", "value": g["pull_peak_MPa"][0], "se": g["pull_peak_MPa"][1],
                     "unit": "MPa"}]
        return out

    def checks(self, g):
        out = [{"name": "what it is", "outcome": "reported", "text": W_LABEL + " (no entropy, no surface relaxation "
                "after separation); the thermodynamic W_adh is a later ADR"}]
        drift = [(se, d) for se, d in g.get("drift") or [] if d is not None and math.isfinite(d) and se
                 and abs(d) > 4 * se]
        if drift:
            out.append({"name": "drift", "outcome": "warning",
                        "text": "the interaction energy still changes between the halves of the run ("
                                + ", ".join(f"{d:+.1f} mJ/m²" for _se, d in drift)
                                + "): equilibrate longer, or leave more out (skip_ps)"})
        if g["n"] == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one network: the SE is the run's own block error, a lower bound"})
        if g.get("breaks"):
            where = g["breaks"]
            matrix = sum(1 for w in where if w and w != "interface")
            whole = sum(1 for w in where if not w)
            parts = [f"at the interface in {sum(1 for w in where if w == 'interface')} of {len(where)} networks"]
            if matrix:
                parts.append(f"in the matrix in {matrix}: their work of separation is a lower bound on the "
                             "interface's")
            if whole:
                parts.append(f"not broken within the pull in {whole}: pull further (pull_strain)")
            out.append({"name": "where the pull broke", "outcome": "warning" if matrix or whole else "reported",
                        "text": "; ".join(parts)})
            out.append({"name": "pull rate", "outcome": "reported",
                        "text": f"{g['pull_rate_per_ns']:g} /ns: the work of separation depends on it"})
        return out + _surface_checks(g, shear=False)

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group["T"], "what": W_LABEL,
                **_surface_labels(group, shear=False),
                **({"pull_rate_per_ns": group["pull_rate_per_ns"]} if group.get("pull_rate_per_ns") else {})}

    def series(self, r):
        if not r.get("curve"):
            return {}
        c = np.array(r["curve"])
        return {"x": "time (ps)", "y": "−U / 2A (mJ/m²)",
                "curves": [{"name": "interaction energy per area", "x": c[:, 0].tolist(), "y": c[:, 1].tolist(),
                            "style": "line"}]}

    def noise_run(self, run):
        return float(run["T"]), 0

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        ns = noise.get("interaction_per_area")
        win = max(float(run["avg_ps"]) - self.analysis_values()["skip_ps"], 1.0)
        th = ns.se(win, atoms) if ns else None
        ref = refs.get(project, "work_of_adhesion") if project is not None else None
        sig = float(ref["W_mJ_m2"]) if ref else None
        basis = f"measured W {sig:g} mJ/m² at {ref['T_K']:g} K ({ref['source']})" if ref else ""
        tb = f"thermal {th:.3g} per network: the pilot's interaction energy over {win:g} ps" if th is not None else ""
        return [fz.verdict("W_int", "mJ/m²", sig, basis, th, fz.replica_scatter(self.id, "W", atoms), replicas, atoms,
                           cost_su, tb)]


# --------------------------------------------------------------------------- interfacial shear strength
def read_slide(path: Path, timestep_fs: float = 1.0) -> dict:
    d = np.loadtxt(path, comments="#", ndmin=2)
    if not d.size:
        raise ValueError(f"{path}: empty (the run stopped before its first output)")
    return {"t_ps": d[:, 0] * timestep_fs / 1000.0, "disp": d[:, 1], "force": d[:, 2], "pzz": d[:, 3],
            "pxz": d[:, 4], "lz": d[:, 5]}


def first_maximum(x: np.ndarray, y: np.ndarray, width: float) -> dict:
    """y averaged in bins of x of ``width``: its first maximum (the next two bins lower) and the largest."""
    if len(x) < 3 or width <= 0:
        return {"bins": [], "first": None, "peak": None}
    lo = float(np.floor(x.min() / width) * width)
    edges = np.arange(lo, x.max() + width, width)
    bins = [(float(0.5 * (a + b)), float(y[(x >= a) & (x < b)].mean())) for a, b in zip(edges[:-1], edges[1:])
            if ((x >= a) & (x < b)).any()]
    ys = [v for _, v in bins]
    first = next((bins[k] for k in range(1, len(bins) - 2) if ys[k] > ys[k + 1] and ys[k] > ys[k + 2]
                  and ys[k] >= max(ys[:k + 1])), None)
    k = int(np.argmax(ys)) if ys else 0
    return {"bins": bins, "first": first, "peak": bins[k] if bins else None,
            "peak_at_end": bool(bins) and k == len(bins) - 1}


def slip_location(start: Path, end: Path, n_surface: int, layer_A: float) -> dict | None:
    """How far the matrix atoms within ``layer_A`` of a silica face moved with the silica, relative to the matrix
    (unwrapped x displacements, centres of mass removed): 0 = with the matrix (it slid at the face), 1 = with the
    silica (it slid inside the matrix)."""
    from ..io.lammps_data import read_data
    if not (Path(start).exists() and Path(end).exists()):
        return None
    a, b = read_data(start), read_data(end)
    if a.n_atoms != b.n_atoms or not n_surface:
        return None

    def unwrapped(s):
        m = np.asarray(s.cell.matrix, float)
        img = np.asarray(s.atoms.get("image", np.zeros((s.n_atoms, 3))), float)
        return np.asarray(s.positions, float) + img @ m
    xa, xb = unwrapped(a), unwrapped(b)
    mass = np.asarray(a.masses(), float)
    surf = np.zeros(a.n_atoms, bool)
    surf[:n_surface] = True
    dx = xb[:, 0] - xa[:, 0]
    d_mat = float(np.average(dx[~surf], weights=mass[~surf]))
    d_surf = float(np.average(dx[surf], weights=mass[surf]))
    rel = d_surf - d_mat
    if abs(rel) < 0.5:
        return {"slid_A": rel, "fraction": None, "where": None,
                "text": f"the surface moved {rel:.2f} Å relative to the matrix: too little to say where it slid"}
    lz = float(np.asarray(a.cell.matrix, float)[2, 2])
    z = np.mod(xa[:, 2], lz)
    zs = z[surf]
    # the slab's two faces, along z: the edges of its largest gap's complement (the slab is whole in z)
    zs_sorted = np.sort(zs)
    gaps = np.diff(np.concatenate([zs_sorted, [zs_sorted[0] + lz]]))
    k = int(np.argmax(gaps))
    top, bottom = zs_sorted[k], zs_sorted[(k + 1) % len(zs_sorted)]
    dz_top = np.mod(z - top, lz)                       # above the top face
    dz_bot = np.mod(bottom - z, lz)                    # below the bottom face (through the boundary)
    near = (~surf) & ((dz_top <= layer_A) | (dz_bot <= layer_A))
    if not near.any():
        return None
    f = float((np.average(dx[near], weights=mass[near]) - d_mat) / rel)
    where = "at the surface" if f < 0.5 else "inside the matrix"
    return {"slid_A": rel, "fraction": f, "where": where, "near_atoms": int(near.sum()),
            "text": f"the matrix within {layer_A:g} Å of the faces moved {f:.2f} of the way with the surface: slid "
                    + where}


def shear_job(folder: Path, run: dict, analysis: dict) -> dict:
    from ..analysis import weld as wa
    folder = Path(folder)
    files = sorted(folder.glob("slide_*.dat"))
    c = read_slide(files[0])
    start = _first_data(folder, sorted(p.name for p in folder.glob("*_start.data")))
    area = wa.data_box(start)["lx"] * wa.data_box(start)["ly"] if start else None
    if not area:
        raise ValueError(f"{folder}: no *_start.data for the in-plane area")
    tau = c["force"] / (2 * area) * KCAL_PER_A3_TO_MPA
    mx = first_maximum(c["disp"], tau, float(analysis["smooth_A"]))
    tail = c["disp"] >= c["disp"].max() * (1 - float(analysis["tail_fraction"]))
    sliding = (float(tau[tail].mean()), float(stats.replica_stat(tau[tail], c["t_ps"][tail], drop_fraction=0.0).se)
               if tail.sum() > 3 else float("nan"))
    # the stress noise of the slide: the scatter of the binned stress while sliding, the size a fluctuation of the
    # spring force reaches; a first maximum not clear of it is noise, not a static shear strength
    cut = c["disp"].max() * (1 - float(analysis["tail_fraction"]))
    tail_bins = [v for x, v in mx["bins"] if x >= cut]
    noise = float(np.std(tail_bins, ddof=1)) if len(tail_bins) >= 3 else None
    sn = -c["pzz"] * ATM_TO_MPA
    sn_st = stats.replica_stat(sn, c["t_ps"], drop_fraction=0.0)
    rec = _surface_record(folder)
    end = folder / files[0].name.replace(".dat", ".data")
    loc = slip_location(start, end, rec["surface_atoms"], float(analysis["layer_A"])) if rec["surface_atoms"] else None
    step = max(1, len(tau) // 400)
    return {"kind": "interfacial_shear", "T": float(run["T"]), "v_m_s": float(run["v"]), "k": float(run["k"]),
            "P_normal_atm": float(run["P_normal"]), "file": files[0].name, "area_A2": float(area),
            "ifss_MPa": mx["first"][1] if mx["first"] else None,
            "ifss_disp_A": mx["first"][0] if mx["first"] else None,
            "peak_MPa": mx["peak"][1] if mx["peak"] else None, "peak_at_end": mx["peak_at_end"],
            "sliding_MPa": list(sliding), "bin_noise_MPa": noise, "normal_MPa": [float(sn.mean()), float(sn_st.se)],
            "slid_A": float(c["disp"][-1]), "location": loc,
            "curve": [[float(a), float(b)] for a, b in zip(c["disp"][::step], tau[::step])], "smoothed": mx["bins"],
            **rec}


NOISE_SIGMAS = 2.0     # a first maximum must stand this many times its slide's binned-stress scatter above the sliding


def shear_group(results: list[dict]) -> dict:
    found = [r for r in results if r.get("ifss_MPa") is not None]
    out = {"property": "interfacial_shear", "n": len(results), "T": results[0]["T"], "v_m_s": results[0]["v_m_s"],
           "k": results[0]["k"], "P_normal_atm": results[0]["P_normal_atm"], "ifss_found": len(found),
           "silanols": _silanol_text(results)}
    if found:
        out["ifss_MPa"] = mean_se([r["ifss_MPa"] for r in found]) if len(found) > 1 else (found[0]["ifss_MPa"], None)
        out["ifss_per_replica"] = [r["ifss_MPa"] for r in found]
    peaks = [r["peak_MPa"] for r in results if r.get("peak_MPa") is not None]
    out["peak_MPa"] = mean_se(peaks) if len(peaks) > 1 else ((peaks[0], None) if peaks else None)
    sl = [r["sliding_MPa"][0] for r in results if r.get("sliding_MPa") and math.isfinite(r["sliding_MPa"][0])]
    out["sliding_MPa"] = mean_se(sl) if len(sl) > 1 else ((sl[0], results[0]["sliding_MPa"][1]) if sl else None)
    out["normal_MPa"] = [r["normal_MPa"] for r in results]
    # each first maximum against its own slide's stress noise: resolved when it stands NOISE_SIGMAS of that noise
    # above the sliding stress (None: no noise recorded, a result analysed before 2026-12-10)
    out["resolved"] = [None if r.get("bin_noise_MPa") is None or not r.get("sliding_MPa") else
                       bool(r["ifss_MPa"] - r["sliding_MPa"][0] > NOISE_SIGMAS * r["bin_noise_MPa"]) for r in found]
    out["noise_MPa"] = [r.get("bin_noise_MPa") for r in results]
    out["noise_detail"] = [f"{r['ifss_MPa']:.1f} over a sliding {r['sliding_MPa'][0]:.1f}, noise "
                           f"{r['bin_noise_MPa']:.1f}" for r in found
                           if r.get("bin_noise_MPa") is not None and r.get("sliding_MPa")]
    out["locations"] = [(r.get("location") or {}).get("where") for r in results]
    out["location_text"] = [(r.get("location") or {}).get("text") for r in results]
    out["slid_A"] = [r["slid_A"] for r in results]
    out["scatter"] = ({"IFSS": {"values": out["ifss_per_replica"], "thermal_se": [None] * len(found), "unit": "MPa"}}
                      if found else {})
    v = out.get("ifss_MPa")
    out["text"] = ((f"IFSS {v[0]:.1f}" + (f" ± {v[1]:.1f}" if v[1] is not None else "") + " MPa" if v else
                    "no stress maximum") + f" at {out['v_m_s']:g} m/s, spring {out['k']:g} kcal/mol/Å², "
                   f"{out['T']:g} K, {len(results)} networks")
    return out


class InterfacialShearModule(PropertyModule):
    id = "interfacial_shear"
    name = "Interfacial shear strength (spring-driven sliding)"
    property = "interfacial_shear"
    version = "1"
    protocol = InterfacialShear
    analysis_schema: ClassVar[Schema] = {
        "smooth_A": (0.5, "Å", "the stress is averaged over displacement bins this wide to find its first maximum"),
        "tail_fraction": (0.5, "", "the sliding stress: the mean over this last part of the slide"),
        "layer_A": (5.0, "Å", "where it slid: the matrix atoms within this of a surface face"),
    }

    def default_job(self) -> str:
        return "shear"

    def needs(self, run, job):
        return [Need("slide_*.dat", "displacement, spring force, pzz, pxz and lz along the slide",
                     f"{run.get('out_ps', 1)} ps", "the interface_slide stage"),
                Need("*_start.data", "the state before the slide (in-plane area, where it slid)", "",
                     "the interface_slide stage"),
                Need("in.protocol", "the surface's atom count (its group line); without it, no silanol density or slip "
                    "location", "", "the job's input", optional=True)]

    def analyse_run(self, folder, run, job, analysis):
        return shear_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        return {**shear_group(results), "surface": surface_of(project)}

    def values(self, g):
        out = []
        if g.get("ifss_MPa"):
            k, n = g.get("ifss_found", g["n"]), g["n"]
            out.append({"name": "IFSS (first stress maximum" + (f", {k} of {n} networks" if k < n else "") + ")",
                        "value": g["ifss_MPa"][0], "se": g["ifss_MPa"][1], "unit": "MPa"})
        if g.get("peak_MPa"):
            out.append({"name": "peak shear stress", "value": g["peak_MPa"][0], "se": g["peak_MPa"][1], "unit": "MPa"})
        if g.get("sliding_MPa"):
            out.append({"name": "sliding stress (after the peak)", "value": g["sliding_MPa"][0],
                        "se": g["sliding_MPa"][1], "unit": "MPa"})
        return out

    def checks(self, g):
        n = g["n"]
        out = []
        if not g["ifss_found"]:
            out.append({"name": "IFSS", "outcome": "warning",
                        "text": "no first stress maximum within the slide (the stress only rises: slide further, or "
                                "the spring is too soft for this distance)"})
        if 0 < g["ifss_found"] < n:
            out.append({"name": "IFSS", "outcome": "warning",
                        "text": f"from {g['ifss_found']} of {n} networks: in the others the stress rose to no first "
                                "maximum (it slid from the start), so the IFSS is the mean of those that had one"})
        res = [x for x in g.get("resolved") or [] if x is not None]
        if res:
            detail = "; ".join(g.get("noise_detail") or []) + " MPa"
            rule = (f"a first maximum must stand {NOISE_SIGMAS:g} times its slide's stress noise (the scatter of the "
                    "stress bins while sliding) above the sliding stress")
            if not any(res):
                out.append({"name": "IFSS above the noise", "outcome": "warning",
                            "text": f"no ({detail}): {rule}, so no static shear strength is resolved above thermal "
                                    "noise: the sliding stress is the result"})
            elif not all(res):
                out.append({"name": "IFSS above the noise", "outcome": "warning",
                            "text": f"in {sum(res)} of {len(res)} networks with a first maximum ({detail}): {rule}"})
            else:
                out.append({"name": "IFSS above the noise", "outcome": "reported",
                            "text": f"yes, in every network ({detail})"})
        if n == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one network: no SE between networks (a single slide's peak has no block error)"})
        target = -g["P_normal_atm"] * ATM_TO_MPA                  # σ_zz = −pzz, compression negative
        bad = [(m, s) for m, s in g.get("normal_MPa") or [] if s and abs(m - target) > max(3 * s, 5.0)]
        out.append({"name": "normal stress", "outcome": "warning" if bad else "reported",
                    "text": "σ_zz during the slide " + ", ".join(f"{m:+.1f} ± {s:.1f} MPa" for m, s in
                                                                 g.get("normal_MPa") or [])
                            + f" (held at {g['P_normal_atm']:g} atm)"
                            + ("; it was not held: lengthen Pdamp's settling or the equilibration" if bad else "")})
        locs = [w for w in g.get("locations") or [] if w]
        if locs:
            inside = sum(1 for w in locs if w == "inside the matrix")
            face = (g.get("surface") or {}).get("short", "the surface")
            out.append({"name": "where it slid", "outcome": "warning" if inside else "reported",
                        "text": f"at the {face} face in {len(locs) - inside} of {len(locs)} networks"
                                + (f"; inside the matrix in {inside}: their IFSS is a lower bound (cohesive "
                                   "failure)" if inside else "")})
        out += [{"name": "rate", "outcome": "reported",
                 "text": f"{g['v_m_s']:g} m/s with a {g['k']:g} kcal/mol/Å² spring: MD sliding is many orders faster "
                         "than a fibre test, so the IFSS is higher than a measured one"}]
        return out + _surface_checks(g, shear=True)

    def labels(self, results, group):
        return {**super().labels(results, group), "velocity_m_s": group["v_m_s"], "spring_kcal_mol_A2": group["k"],
                "P_normal_atm": group["P_normal_atm"], "T_K": group["T"], **_surface_labels(group, shear=True)}

    def series(self, r):
        if not r.get("curve"):
            return {}
        c = np.array(r["curve"])
        out = [{"name": "τ = F / 2A", "x": c[:, 0].tolist(), "y": c[:, 1].tolist(), "style": "line"}]
        if r.get("ifss_MPa") is not None:
            out.append({"name": f"IFSS {r['ifss_MPa']:.0f} MPa", "x": [r["ifss_disp_A"]], "y": [r["ifss_MPa"]],
                        "style": "points"})
        return {"x": "displacement of the matrix over the surface (Å)", "y": "shear stress (MPa)", "curves": out}

    def noise_run(self, run):
        return float(run["T"]), 0

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        """The thermal SE of the smoothed stress at the peak: the pilot's surface force along x, at rest, over the
        time one ``smooth_A`` bin takes at ``v``."""
        ns = noise.get("interfacial_shear_stress")
        win = self.analysis_values()["smooth_A"] / (float(run["v"]) * 0.01)          # ps
        th = ns.se(win, atoms) if ns else None
        ref = refs.get(project, "interfacial_shear_strength") if project is not None else None
        sig = float(ref["IFSS_MPa"]) if ref else None
        basis = f"measured IFSS {sig:g} MPa at {ref['T_K']:g} K ({ref['source']})" if ref else ""
        tb = (f"thermal {th:.3g} per network: the pilot's surface force along x over the {win:g} ps one "
              f"{self.analysis_values()['smooth_A']:g} Å bin takes at {float(run['v']):g} m/s" if th is not None else "")
        return [fz.verdict("IFSS", "MPa", sig, basis, th, fz.replica_scatter(self.id, "IFSS", atoms), replicas,
                           atoms, cost_su, tb)]
