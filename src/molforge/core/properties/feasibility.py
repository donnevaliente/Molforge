"""The feasibility check (ADR-0028 §4): before an export, the signal a module is trying to measure against the SE it
will have for the box, the run lengths and the replica count.

**The SE has two parts** (docs/phase3b.md §19 showed that one alone misleads):

1. *Thermal noise within a run*, SE ≈ s·√(2τ / t_window), with s and τ of the measured quantity from the **noise
   pilot** (a short run at the protocol's temperature on replica 1's system; ``NoisePilot``), or from a stored run of
   the same system. s scales with the box as N^(−1/2).
2. *Scatter between replicas* (different networks: residual stress, topology), which no single run shows. From the
   **noise registry** (every analysed group, per module and quantity; ``MOLFORGE_HOME/noise.json``), else the
   module's reference case, labelled; else unknown, and the SE is then a lower bound, labelled so.

For n replicas, SE² = (SE_thermal² + s_rep²) / n.

**The scaling of the scatter with the box is an assumption, and is said so:** it assumes that the residual stress (or
density, or energy) of a network averages over independent regions, so the scatter of an intensive quantity falls as
N_atoms^(−1/2). Once the registry holds groups of one module at two box sizes, the exponent is fitted and reported
against −1/2, and the fitted one is used, labelled as measured (user, 2026-11-29).

**The signal comes from something real, or it is not stated:** the system's structure (the phantom-network modulus
G = (ν − μ)kT, the lower bound of the two classical estimates; the affine νkT is reported beside it; user, 2026-11-29),
a reference value with its source, or an earlier group. Otherwise the check states the SE and the smallest signal it
could resolve (2 SE).

**The verdict** (user, 2026-11-29): signal ≥ 4 SE resolvable (ok); 2–4 SE marginal (warning); < 2 SE not resolvable
(the user must confirm, and the confirmation is written into the run record and the README).
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from ..analysis import stats

K_B = 1.380649e-23            # J/K (exact, 2019 SI)
N_A = 6.02214076e23
ATM_TO_MPA = 0.101325
ASSUMED_EXPONENT = -0.5
LOCAL_PILOT_MAX_ATOMS = 40000   # larger boxes: the noise pilot as a small cluster bundle (user, 2026-11-29)
THRESHOLDS = ((4.0, "ok", "resolvable"), (2.0, "warning", "marginal"))
SCALING_TEXT = ("assumed: the scatter between replicas of an intensive quantity falls as N_atoms^(−1/2) (independent "
                "regions of residual stress); checked once groups exist at two box sizes")


# --------------------------------------------------------------------------- thermal noise
@dataclass
class Noise:
    """s and τ of one quantity, measured on a system of ``atoms`` atoms at ``T``."""
    quantity: str
    unit: str
    sd: float
    tau_ps: float
    run_ps: float
    atoms: int
    T: float
    source: str

    def se(self, window_ps: float, atoms: int | None = None) -> float:
        """SE of the quantity's mean over ``window_ps`` on a box of ``atoms`` atoms: s·√(N₀/N)·√(2τ/t)."""
        s = self.sd * math.sqrt(self.atoms / atoms) if atoms else self.sd
        return s * math.sqrt(2.0 * max(self.tau_ps, 1e-6) / max(window_ps, 1e-9))

    def to_dict(self) -> dict:
        return asdict(self)


def series_noise(t_ps: np.ndarray, x: np.ndarray, quantity: str, unit: str, atoms: int, T: float,
                 source: str) -> Noise:
    """s from the series, τ from its block-averaged SE (``stats.replica_stat``): SE² = s²·2τ/t_total."""
    t_ps, x = np.asarray(t_ps, float), np.asarray(x, float)
    st = stats.replica_stat(x, t_ps, drop_fraction=0.0)
    sd = float(np.std(x, ddof=1))
    span = float(t_ps[-1] - t_ps[0]) if len(t_ps) > 1 else 0.0
    tau = st.se ** 2 * span / (2.0 * sd ** 2) if sd > 0 and span > 0 else 0.0
    dt = float(np.median(np.diff(t_ps))) if len(t_ps) > 1 else 0.0
    return Noise(quantity, unit, sd, max(tau, dt / 2.0), span, int(atoms), float(T), source)


KCAL_PER_A2_TO_MJ_M2 = 4184.0 / 6.02214076e23 / 1e-20 * 1e3       # kcal/mol per Å² -> mJ/m² (694.77)
KCAL_PER_A3_TO_MPA = 4184.0 / 6.02214076e23 / 1e-30 / 1e6         # kcal/mol per Å³ -> MPa (6947.7)


def pilot_noise(folder: Path, atoms: int, T: float, timestep_fs: float = 1.0) -> dict[str, Noise]:
    """Every quantity of a noise pilot's ``noise_pilot.dat``: the deviatoric stress σ_xx − (σ_yy + σ_zz)/2 and the
    shear stresses (MPa), the density (g/cm³), the potential energy per atom (kcal/mol)."""
    from ..protocol.property_stages import NOISE_COLUMNS, NOISE_FILE
    d = np.loadtxt(Path(folder) / NOISE_FILE, comments="#", ndmin=2)
    c = {name: d[:, k] for k, name in enumerate(NOISE_COLUMNS) if k < d.shape[1]}     # older pilots: no lengths
    t = c["step"] * timestep_fs / 1000.0
    src = f"noise pilot {Path(folder).name}: {t[-1] - t[0]:.0f} ps at {T:g} K, {atoms} atoms"
    dev = -(c["pxx"] - 0.5 * (c["pyy"] + c["pzz"])) * ATM_TO_MPA
    out = {"deviatoric_stress": series_noise(t, dev, "deviatoric stress", "MPa", atoms, T, src),
           "shear_stress": series_noise(t, -c["pxy"] * ATM_TO_MPA, "shear stress σ_xy", "MPa", atoms, T, src),
           "density": series_noise(t, c["density"], "density", "g/cm³", atoms, T, src),
           "pe_per_atom": series_noise(t, c["pe"] / atoms, "potential energy per atom", "kcal/mol", atoms, T, src),
           "normal_stress": series_noise(t, -c["pxx"] * ATM_TO_MPA, "normal stress σ_xx", "MPa", atoms, T, src)}
    if "lx" in c:                                     # a strain's noise (shape memory): lx about its mean
        out["strain_x"] = series_noise(t, c["lx"] / c["lx"].mean() - 1.0, "strain along x", "", atoms, T, src)
    if d.shape[1] >= len(NOISE_COLUMNS) + 2:          # an interface box (ADR-0030): the surface–matrix terms
        area = c["lx"] * c["ly"]
        u, fx = d[:, len(NOISE_COLUMNS)], d[:, len(NOISE_COLUMNS) + 1]
        out["interaction_per_area"] = series_noise(t, -u / (2 * area) * KCAL_PER_A2_TO_MJ_M2,
                                                   "interaction energy per area", "mJ/m²", atoms, T, src)
        out["interfacial_shear_stress"] = series_noise(t, fx / (2 * area) * KCAL_PER_A3_TO_MPA,
                                                       "surface force along x per area", "MPa", atoms, T, src)
    return out


def stress_series_noise(paths: list[Path], atoms: int, T: float, timestep_fs: float = 1.0) -> Noise:
    """The deviatoric stress of a stored hold (``stress_<tag>.dat``, 1 ps averages) as a noise source: a run of the
    same system, labelled as such."""
    from ..analysis import step_strain as ss
    steps, sig = ss.read_stress(paths)
    t = steps * timestep_fs / 1000.0
    return series_noise(t, sig, "deviatoric stress", "MPa", atoms, T,
                        f"stored hold {Path(paths[0]).parent.name}/{Path(paths[0]).name}: {t[-1] - t[0]:.0f} ps, "
                        f"1 ps averages")


# --------------------------------------------------------------------------- the pilot's store (per project)
def system_key(data_file: Path, T: float, npt: int) -> str:
    h = hashlib.sha256(Path(data_file).read_bytes()).hexdigest()[:16]
    return f"{h}_{float(T):g}K_{'npt' if npt else 'nvt'}"


def pilot_record_path(project, key: str) -> Path:
    return project.path("analysis", "noise", f"{key}.json")


def stored_pilot(project, data_file: Path, T: float, npt: int) -> dict | None:
    """The noise pilot recorded for this system (data file checksum), temperature and ensemble, or its recorded
    skip; None when neither exists."""
    p = pilot_record_path(project, system_key(data_file, T, npt))
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def record_pilot(project, data_file: Path, T: float, npt: int, noise: dict[str, Noise] | None = None,
                 skipped: str | None = None, folder: str = "") -> dict:
    rec = {"data_file": str(data_file), "T": float(T), "npt": int(npt), "created": _now(), "folder": folder}
    if skipped is not None:
        if not skipped.strip():
            raise ValueError("skipping the noise pilot needs a reason; it is recorded in the run record and README")
        rec["skipped"] = skipped
    else:
        rec["noise"] = {k: v.to_dict() for k, v in (noise or {}).items()}
    p = pilot_record_path(project, system_key(data_file, T, npt))
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return rec


def noise_of(rec: dict | None) -> dict[str, Noise]:
    return {k: Noise(**v) for k, v in ((rec or {}).get("noise") or {}).items()}


def run_pilot_here(project, settings, files: dict[str, Path], T: float, npt: int = 0, run_ps: float = 100.0,
                   threads: int = 4, log=None, ctx: dict | None = None) -> dict:
    """The noise pilot on this computer, recorded for the system. ``files``: replica 1's input files by the name the
    protocol reads; ``ctx``: the box's protocol context. 2026-12-02 (the chapter 13 interface example): it was always
    {}, so an interface box's pilot had no silica–matrix columns and its IFSS and W_int feasibility read "not known"."""
    import shutil

    from ..engine import lammps as engine
    from ..protocol.properties import NoisePilot
    from ..remote import speeds as sp
    say = log or (lambda m: None)
    data = Path(files[settings.data_file])
    atoms = sp.atoms_in_data(data)
    key = system_key(data, T, npt)
    d = project.path(".molforge", "cache", "noise_pilot", key)
    d.mkdir(parents=True, exist_ok=True)
    for name, f in files.items():
        shutil.copyfile(f, d / name)
    (job,) = NoisePilot().jobs(settings, ctx or {}, T=T, npt=npt, run_ps=run_ps)
    (d / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
    say(f"noise pilot: {run_ps:g} ps {'NPT' if npt else 'NVT'} at {T:g} K on {atoms} atoms, here")
    r = engine.run(d, "in.protocol", accel="omp", threads=threads)   # as the local property runs
    if r.returncode != 0 or r.errors:
        raise RuntimeError(f"the noise pilot failed: {r.errors[:3] or r.returncode}")
    noise = pilot_noise(d, atoms, T)
    return record_pilot(project, data, T, npt, noise, folder=str(d))


# --------------------------------------------------------------------------- the noise registry (per user)
def registry_file() -> Path:
    from ..home import molforge_home
    return molforge_home() / "noise.json"


def _load_registry() -> dict:
    f = registry_file()
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}


def scatter_entry(values: list[float], thermal_se: list[float] | None, atoms: int, group: str, project: str,
                  T: float | None = None, unit: str = "", window_ps: float | None = None) -> dict:
    """One group's scatter of a quantity between replicas: the observed SD of the per-replica values, the mean
    thermal SE of one replica (its block error), and the scatter beyond it, s_rep² = s_obs² − ⟨SE_th²⟩ (≥ 0)."""
    v = np.asarray(values, float)
    s_obs = float(np.std(v, ddof=1)) if len(v) > 1 else float("nan")
    known = [float(s) for s in thermal_se or [] if s is not None and math.isfinite(float(s))]
    th = float(np.sqrt(np.mean(np.square(known)))) if known else 0.0     # none known (a peak): all of s_obs counts
    s_rep = float(math.sqrt(max(s_obs ** 2 - th ** 2, 0.0))) if math.isfinite(s_obs) else float("nan")
    return {"group": group, "project": project, "atoms": int(atoms), "replicas": int(len(v)), "s_obs": s_obs,
            "thermal_se_per_replica": th, "window_ps": window_ps, "s_rep": s_rep, "T": T, "unit": unit,
            "thermal_included": not known, "recorded": _now()}


def thermal_included(entry: dict | None) -> bool:
    """The entry's s_rep still holds the thermal part: its group had no per-replica thermal errors (a peak), so
    s_rep is the whole observed scatter. Entries recorded before the flag: a registry group (it has s_obs) whose
    thermal SE is zero."""
    e = entry or {}
    if "thermal_included" in e:
        return bool(e["thermal_included"])
    return "s_obs" in e and not e.get("thermal_se_per_replica")


def record_scatter(module_id: str, quantity: str, entry: dict) -> None:
    """Add (or replace, by group) a group's entry in the noise registry."""
    if not math.isfinite(entry.get("s_rep", float("nan"))):
        return
    reg = _load_registry()
    rows = [e for e in reg.setdefault(module_id, {}).setdefault(quantity, []) if e.get("group") != entry["group"]]
    reg[module_id][quantity] = [*rows, entry]
    f = registry_file()
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(reg, indent=1), encoding="utf-8")


def scaling_exponent(entries: list[dict]) -> dict | None:
    """With entries at two or more box sizes: the fitted exponent of s_rep against N_atoms (log-log), against the
    assumed −1/2. None with one size."""
    pts = [(e["atoms"], e["s_rep"]) for e in entries if e.get("s_rep", 0) > 0 and e.get("atoms")]
    if len({a for a, _ in pts}) < 2:
        return None
    x, y = np.log([a for a, _ in pts]), np.log([s for _, s in pts])
    k = float(np.polyfit(x, y, 1)[0])
    return {"exponent": k, "assumed": ASSUMED_EXPONENT, "sizes": sorted({a for a, _ in pts}),
            "text": f"measured exponent {k:+.2f} from {len(pts)} groups at {len({a for a, _ in pts})} box sizes "
                    f"(assumed {ASSUMED_EXPONENT:+.1f})"}


def current_entries(entries: list[dict]) -> tuple[list[dict], list[tuple[dict, dict]]]:
    """A rerun replaces the run before it: of one project's groups at one box size only the newest counts (a group's
    id begins with its export time). The ethanol κ rerun of 2026-12-06 (ΔT 15–17 K) sat in the registry beside the
    run it replaced (ΔT 100 K, set aside), and the check took the older one. Returns (the entries that count,
    [(replaced, by), ...])."""
    newest: dict[tuple, dict] = {}
    for e in entries:
        k = (e.get("project", ""), e.get("atoms"))
        if k not in newest or str(e.get("group", "")) >= str(newest[k].get("group", "")):
            newest[k] = e
    kept = [e for e in entries if newest[(e.get("project", ""), e.get("atoms"))] is e]
    return kept, [(e, newest[(e.get("project", ""), e.get("atoms"))]) for e in entries if not any(e is k for k in kept)]


def pooled_entry(entries: list[dict]) -> dict:
    """Groups of different projects at one box size as one entry: s_rep and the thermal SE per replica pooled over
    their degrees of freedom (replicas − 1), the thermal SEs first scaled to the first group's window. Groups whose
    s_rep holds the thermal part (peaks) are pooled only when no group separates the two."""
    sep = [e for e in entries if not thermal_included(e)]
    use = sep or entries
    if len(use) == 1:
        return use[0]
    w = [max(int(e.get("replicas", 2)) - 1, 1) for e in use]
    w0 = next((e.get("window_ps") for e in use if e.get("window_ps")), None)
    th = [float(e.get("thermal_se_per_replica") or 0.0) * (math.sqrt(e["window_ps"] / w0)
                                                           if w0 and e.get("window_ps") else 1.0) for e in use]
    return {"group": ", ".join(e["group"] for e in use), "project": ", ".join(e.get("project", "") for e in use),
            "atoms": use[0]["atoms"], "replicas": sum(int(e.get("replicas", 0)) for e in use),
            "s_rep": float(math.sqrt(np.average([e["s_rep"] ** 2 for e in use], weights=w))),
            "thermal_se_per_replica": float(math.sqrt(np.average(np.square(th), weights=w))),
            "window_ps": w0, "unit": use[0].get("unit", ""), "thermal_included": not sep, "pooled": len(use)}


def replica_scatter(module_id: str, quantity: str, atoms: int, reference: dict | None = None) -> dict | None:
    """s_rep for a box of ``atoms`` atoms: from the registry (the groups nearest in size, scaled; a project's rerun
    replaces its earlier group at that size, and other projects' groups at that size are pooled), else the
    module's reference case (``reference``: an entry, with its ``source``), else None. Says how it was scaled."""
    entries, replaced = current_entries(list(_load_registry().get(module_id, {}).get(quantity, [])))
    fit = scaling_exponent(entries)
    k = fit["exponent"] if fit else ASSUMED_EXPONENT
    basis = fit["text"] + ": the measured one is used" if fit else SCALING_TEXT
    if entries:
        near = min(entries, key=lambda e: abs(math.log(e["atoms"] / atoms)))["atoms"]
        e = pooled_entry([x for x in entries if x["atoms"] == near])
        s = e["s_rep"] * (atoms / e["atoms"]) ** k
        name = (f"groups {e['group']} pooled" if e.get("pooled") else f"group {e['group']}")
        old = [f"{a['group']} (replaced by the newer {b['group']} of the same project and box size)"
               for a, b in replaced if a["atoms"] == near]
        return {"s_rep": s, "from": f"noise registry: {name} ({e['replicas']} replicas, {e['atoms']} "
                                    f"atoms, s_rep {e['s_rep']:.3g} {e.get('unit', '')})"
                                    + (f"; not used: {', '.join(old)}" if old else ""), "scaling": basis,
                "groups": len(entries), "exponent": k, "measured_exponent": bool(fit), "entry": e}
    if reference:
        s = reference["s_rep"] * (atoms / reference["atoms"]) ** k
        return {"s_rep": s, "from": f"reference case, no group in the registry yet: {reference['source']} "
                                    f"({reference['atoms']} atoms, s_rep {reference['s_rep']:.3g} "
                                    f"{reference.get('unit', '')})", "scaling": basis, "groups": 0, "exponent": k,
                "measured_exponent": False, "entry": reference}
    return None


def measured_thermal(scatter: dict | None, atoms: int, window_ps: float) -> float | None:
    """The block error per replica that the registry's group (or the reference case) measured on real runs, scaled
    to this box (N^(−1/2)) and window ((t₀/t)^(1/2)); None without one."""
    e = (scatter or {}).get("entry") or {}
    th, w = e.get("thermal_se_per_replica"), e.get("window_ps")
    if not th or not w or not e.get("atoms"):
        return None
    return float(th) * math.sqrt(e["atoms"] / atoms) * math.sqrt(float(w) / window_ps)


def production_window_ps(run: dict | None) -> float | None:
    """The averaging window of a run whose protocol has ``prod_ns`` (ps), else None."""
    try:
        w = 1000.0 * float((run or {}).get("prod_ns"))
    except (TypeError, ValueError):
        return None
    return w if w > 0 else None


def mean_window(results: list[dict]) -> float | None:
    """The replicas' mean averaging window (ps), None unless every replica has one."""
    ws = [r.get("window_ps") for r in results]
    return float(np.mean(ws)) if ws and all(w for w in ws) else None


def thermal_part(pilot_se: float | None, scatter: dict | None, atoms: int, window_ps: float) -> tuple[float | None,
                                                                                                         str]:
    """The thermal SE per replica the check uses: the larger of the noise pilot's estimate and the block error the
    registry measured on real runs (a 100 ps pilot misses fluctuations slower than itself: on the 2026-11-24 holds it
    gave a third of the measured block error), with the reason."""
    reg = measured_thermal(scatter, atoms, window_ps) if window_ps else None
    if pilot_se is None and reg is None:
        return None, "thermal part not measured (no noise pilot, no measured block error)"
    if reg is not None and (pilot_se is None or reg > pilot_se):
        return reg, (f"thermal {reg:.3g} per replica: the block error measured on real runs, scaled"
                     + (f" (the noise pilot gives {pilot_se:.3g}: it misses slower fluctuations)" if pilot_se else ""))
    return pilot_se, f"thermal {pilot_se:.3g} per replica from the noise pilot" + (
        f" (the measured block error, scaled, is {reg:.3g})" if reg is not None else "")


# --------------------------------------------------------------------------- the signal from structure
_STRUCTURE: dict = {}


def network_structure(data_file: Path, units: Path | None = None) -> dict:
    """Elastically effective strands and junctions of a network (the crosslink-density analysis, ADR-0026 §3) and
    the box volume. ``units``: the precursor IDs (the sidecar MolForge writes beside a cured network is found by
    itself). Kept per file and modification time: the preflight asks often."""
    p = Path(data_file)
    key = (str(p.resolve()), p.stat().st_mtime_ns, str(units))
    if key not in _STRUCTURE:
        _STRUCTURE[key] = _network_structure(p, units)
    return dict(_STRUCTURE[key])


def _network_structure(data_file: Path, units: Path | None = None) -> dict:
    from ..analysis.pipeline.modifiers.network import CrosslinkDensity
    from ..analysis.pipeline.sources import DataSource
    src = DataSource(data_file, units=units)
    f = CrosslinkDensity().evaluate(src.frame(0), None)
    a = f.attributes
    if src.units_file() is None:
        raise ValueError(f"{data_file}: no precursor units (the .units sidecar of the cured network, or the cure's "
                         "starting data file): without them each cured cluster counts as one unit")
    return {"strands": int(a["effective_strands"]), "junctions": int(a["effective_junctions"]),
            "volume_A3": float(f.cell.volume), "nu_mol_m3": float(a["nu_mol_m3"]), "units": int(a["units"]),
            "data_file": str(data_file)}


def rubber_modulus(structure: dict, T: float) -> dict:
    """G (MPa) of the network at T: phantom (ν − μ)kT, the lower bound, used by the check; affine νkT beside it."""
    v = structure["volume_A3"] * 1e-30
    ph = (structure["strands"] - structure["junctions"]) * K_B * T / v / 1e6
    af = structure["strands"] * K_B * T / v / 1e6
    return {"phantom_MPa": ph, "affine_MPa": af, "basis":
            f"phantom network G = (ν − μ)kT = {ph:.3g} MPa ({structure['strands']} effective strands, "
            f"{structure['junctions']} junctions in {structure['volume_A3']:.0f} Å³ at {T:g} K; the lower bound, "
            f"used here); affine νkT = {af:.3g} MPa (the upper)"}


# --------------------------------------------------------------------------- the verdict
def verdict(quantity: str, unit: str, signal: float | None, signal_basis: str, se_thermal: float | None,
            scatter: dict | None, n: int, atoms: int, cost_su: float | None = None, thermal_basis: str = "") -> dict:
    """The check's result: SE for n replicas, signal/SE, level and text, and what would make an unresolvable
    signal resolvable (atoms × k, more replicas) with its cost, scaled from this export's."""
    if se_thermal is None and scatter is None:          # nothing measured yet: say so, never "SE 0"
        return {"quantity": quantity, "unit": unit, "replicas": n, "atoms": atoms, "se": None,
                "se_thermal_per_replica": None, "s_rep": None, "scatter": None, "signal": signal,
                "signal_basis": signal_basis, "thermal_basis": thermal_basis, "lower_bound": True,
                "smallest_resolvable": None, "level": "info", "outcome": "SE unknown", "ratio": None,
                "text": f"{quantity}: the SE is not known yet (no noise pilot for this system, and no group of this "
                        "protocol in the noise registry); run the noise pilot to estimate it"}
    th = se_thermal or 0.0
    s_rep = scatter["s_rep"] if scatter else None
    net = ""
    if s_rep is not None and th > 0 and thermal_included(scatter.get("entry")):
        # the group's scatter is all of its replicas' scatter, thermal part included: count that part once
        whole, s_rep = s_rep, math.sqrt(max(s_rep ** 2 - th ** 2, 0.0))
        net = (f"; the group had no per-replica thermal errors, so its scatter {whole:.3g} includes the thermal part, "
               f"which is taken out (√({whole:.3g}² − {th:.3g}²) = {s_rep:.3g})")
    se = math.sqrt((th ** 2 + (s_rep or 0.0) ** 2) / max(n, 1))
    tb = thermal_basis or (f"thermal {th:.3g} per replica" if se_thermal is not None else
                           "thermal part not measured")
    out = {"quantity": quantity, "unit": unit, "replicas": n, "atoms": atoms, "se": se, "se_thermal_per_replica": th,
           "s_rep": s_rep, "scatter": {k: v for k, v in (scatter or {}).items() if k != "entry"} or None,
           "signal": signal, "signal_basis": signal_basis, "thermal_basis": tb,
           "lower_bound": scatter is None or se_thermal is None, "smallest_resolvable": 2.0 * se}
    parts = (f"SE {se:.3g} {unit} for {n} replicas of {atoms} atoms ({tb}"
             + (f"; scatter between replicas {s_rep:.3g}, {scatter['from']}; {scatter['scaling']}{net})" if scatter
                else
                "; the scatter between replicas is unknown: no group in the registry and no reference case, so "
                "this SE is a lower bound)"))
    if signal is None:
        out.update(level="info", outcome="signal unknown", ratio=None,
                   text=f"{quantity}: signal unknown (no structure estimate, sourced reference or earlier group); "
                        f"{parts}. The smallest signal it could resolve is {2 * se:.3g} {unit} (2 SE).")
        return out
    ratio = abs(signal) / se if se > 0 else math.inf
    level, word = next(((lv, w) for thr, lv, w in THRESHOLDS if ratio >= thr), ("confirm", "not resolvable"))
    out.update(level=level, outcome=word, ratio=ratio)
    text = f"{quantity}: {word} — signal {signal:.3g} {unit} ({signal_basis}) is {ratio:.2g} SE; {parts}."
    if level != "ok" and se > 0:
        need = (4.0 * se / abs(signal)) ** 2               # (k·n'/n) needed for 4 SE, with SE ∝ 1/√(N·n)
        k_atoms = need if s_rep is not None or th > 0 else None
        opts = [f"× {need:.1f} atoms ({atoms * need:,.0f}) at {n} replicas", f"{math.ceil(n * need)} replicas at "
                f"{atoms} atoms", f"× {math.sqrt(need):.1f} atoms and {math.ceil(n * math.sqrt(need))} replicas"]
        if s_rep is None and th > 0:
            opts.append(f"a longer window, × {need:.1f} (the thermal part alone is known)")
        cost = f"; about {cost_su * need:,.0f} SUs against {cost_su:,.0f} for this export (cost scaled with atoms × " \
               "replicas)" if cost_su else ""
        out["to_resolve"] = {"factor": need, "options": opts, "su": cost_su * need if cost_su else None,
                             "atoms_factor": k_atoms}
        text += " To reach 4 SE: " + "; or ".join(opts) + cost + "."
    out["text"] = text
    return out


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


# --------------------------------------------------------------------------- the check
_ORDER = {"ok": 0, "info": 1, "warning": 2, "confirm": 3}


def check(project, module, run: dict, data_file: Path, replicas: int, noise: dict | None = None,
          units: Path | None = None, cost_su: float | None = None) -> dict:
    """The feasibility check of one export: the noise pilot of the system (or ``noise``), the network's structure
    where the module's signal needs it, and the module's verdict per quantity. ``level``: the worst of them
    (``confirm`` = not resolvable, for the user to confirm)."""
    from ..remote import speeds as sp
    atoms = sp.atoms_in_data(data_file)
    nr = module.noise_run(run)
    pilot = None
    if noise is None and nr is not None:
        pilot = stored_pilot(project, data_file, *nr)
    nz = noise if noise is not None else noise_of(pilot)
    if noise is not None:
        pilot_state = "given"
    elif nr is None:
        pilot_state = "not needed"
    elif pilot is None:
        pilot_state = "not run"
    elif pilot.get("skipped"):
        pilot_state = f"skipped: {pilot['skipped']}"
    else:
        pilot_state = f"measured {pilot['created']}"
    structure, structure_note = None, ""
    if module.needs_structure:
        try:
            structure = network_structure(Path(data_file), units)
        except Exception as e:                               # no units sidecar, no percolating network
            structure_note = str(e)
    qs = module.feasibility(project, run, replicas, atoms, nz, structure, cost_su)
    level = max((q["level"] for q in qs), key=lambda lv: _ORDER[lv], default="info")
    lines = [q["text"] for q in qs] or [f"{module.name}: no feasibility estimate yet (no thermal model of its "
                                        "quantities); the scatter between replicas is learnt from its groups"]
    if pilot_state == "not run":
        lines.insert(0, f"noise pilot not run for this system yet: it runs before the export ({atoms} atoms; "
                        + ("here: 100 ps took about 6 minutes for 1,600 atoms on 4 threads" if atoms <= LOCAL_PILOT_MAX_ATOMS else
                           "as a small cluster bundle at this size") + "), or skip it with a reason")
    elif pilot_state.startswith("skipped"):
        lines.insert(0, f"noise pilot {pilot_state}: the thermal part is not measured")
    if structure_note:
        lines.append(f"no structure estimate of the signal: {structure_note}")
    return {"module": module.id, "atoms": atoms, "replicas": replicas, "pilot": pilot_state,
            "noise": {k: v.to_dict() for k, v in nz.items()}, "structure": structure, "quantities": qs,
            "level": level, "text": " ".join(lines), "scaling": SCALING_TEXT}


def record_line(feas: dict, confirmed: bool) -> str:
    """The README's and the run record's line: the verdict of each quantity, and the user's confirmation."""
    qs = "; ".join(f"{q['quantity']}: {q['outcome']}" + (f" ({q['ratio']:.2g} SE)" if q.get("ratio") is not None
                                                         else "") for q in feas["quantities"])
    out = f"Feasibility check (ADR-0028): {qs}. Noise pilot: {feas['pilot']}."
    if feas["level"] == "confirm":
        out += (" The user CONFIRMED this export although the signal is not resolvable at this size."
                if confirmed else " Not confirmed.")
    return out


def summary_of(feas: dict, confirmed: bool) -> dict:
    """What the run record keeps of a check."""
    return {"level": feas["level"], "pilot": feas["pilot"], "confirmed_unresolvable": bool(confirmed),
            "atoms": feas["atoms"], "replicas": feas["replicas"],
            "quantities": [{k: q.get(k) for k in ("quantity", "unit", "outcome", "ratio", "signal", "se",
                                                  "se_thermal_per_replica", "s_rep", "signal_basis", "lower_bound")}
                           for q in feas["quantities"]], "text": feas["text"]}


def record_group(project, gid: str, module, summary: dict) -> int:
    """Put an analysed group's scatter into the noise registry; the number of quantities recorded."""
    atoms = (summary.get("labels") or {}).get("atoms")
    if not isinstance(atoms, int):
        return 0
    n = 0
    T = (summary.get("labels") or {}).get("T_K")
    for q, e in module.scatter_quantities(summary).items():
        if len(e.get("values") or []) < 2:
            continue
        record_scatter(module.id, q, scatter_entry(e["values"], e.get("thermal_se"), atoms, gid,
                                                   project.root.name if project is not None else "",
                                                   T if isinstance(T, (int, float)) else None, e.get("unit", ""),
                                                   e.get("window_ps")))
        n += 1
    return n


def import_pilot(project, folder: Path, record: dict) -> dict | None:
    """A noise pilot's results copied back from the cluster: recorded for the system its bundle carried."""
    from ..remote import speeds as sp
    s = record.get("settings") or {}
    data = Path(folder) / record.get("data_file", "")
    if not data.is_file() or not (Path(folder) / "noise_pilot.dat").exists():
        return None
    T, npt = float(s.get("T", 0.0)), int(s.get("npt", 0))
    noise = pilot_noise(folder, sp.atoms_in_data(data), T)
    return record_pilot(project, data, T, npt, noise, folder=str(folder))
