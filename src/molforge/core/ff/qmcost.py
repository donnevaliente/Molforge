"""A cost estimate for the HF/6-31G* steps of RESP, shown before anything expensive starts.

The pipeline (user decision 2026-11-16) is: xtb conformers in the window, HF/6-31G* single points
on all of them, full HF/6-31G* optimisation of the best 2–4, RESP on the lowest. Its cost is

    n_single_points × t_scf  +  n_optimisations × n_cycles × t_cycle

This module estimates the three unknowns. It is an **estimate**, with a range, from timings
measured on real runs:

* ``t_cycle`` (one optimisation cycle: SCF + gradient) as a power law in the number of basis
  functions, fitted to the timings in ``REFERENCE`` and to this computer's own history
  (``~/.molforge/qm_timings.json``, appended after every optimisation MolForge runs).
* ``n_cycles`` from the atom count (``CYCLES``), fitted to the same runs.
* The upper end of the range uses the formal scaling exponent beyond the largest measured size
  and twice the cycles, because flexible molecules can take many more steps.

Nothing here is a force-field parameter or a physical constant; it only predicts wall time.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

# (basis functions, cores, seconds per optimisation cycle), measured with ORCA HF/6-31G* TightSCF Opt
# on the development PC on 2026-11-15/16: ethanol (25 runs, 4-7 cycles, 9.6-23 s in total) and
# isophorone diamine (4 runs, 7-8 cycles, 207-237 s in total). See docs/phase2_2.md.
REFERENCE = ((54, 4, 2.5), (212, 4, 28.0))
CYCLES = (5.0, 0.1)            # cycles ≈ 5 + 0.1 × atoms: 9 atoms -> 4-7 measured, 34 atoms -> 7-8 measured
FORMAL_EXPONENT = 3.0          # upper bound for extrapolation beyond the measured sizes
SCF_PER_CYCLE = 1.0            # a from-scratch SCF costs about one optimisation cycle (SCF restart + gradient)
LARGE_ATOMS = 40               # above this, MolForge offers to export the QM as a job bundle (decision 2026-11-16)
BUNDLE_SECONDS = 30 * 60       # ...and above this estimate on this computer too (user request 2026-11-20)
PARALLEL_EXPONENT = 0.8        # time ∝ cores^-0.8 (imperfect scaling; only used to rescale between core counts)


_QM_CORES: int | None = None


def physical_cores() -> int:
    try:
        import psutil
        n = psutil.cpu_count(logical=False)
        if n:
            return int(n)
    except Exception:
        pass
    import os
    return max(1, (os.cpu_count() or 2) // 2)


def default_nprocs() -> int:
    """Cores for MolForge's local QM (ORCA %pal, xtb): set_default_nprocs, else MOLFORGE_QM_CORES, else this
    computer's physical cores (the hyperthreads are not counted; ORCA gains nothing from them)."""
    import os
    if _QM_CORES:
        return _QM_CORES
    env = os.environ.get("MOLFORGE_QM_CORES", "").strip()
    if env.isdigit() and int(env) > 0:
        return int(env)
    return physical_cores()


# HF/6-31G* energy + gradient on an idle 8-core PC (2026-12-27), seconds on 1 / 2 / 4 / 8 cores: water (18 basis
# functions) 2.3 / 2.9 / 2.9 / 3.4, ethanol (54) 3.2 / 3.4 / 3.4 / 3.9, propanol (72) 6.1 / 5.2 / 4.3 / 4.4, ethyl acetate
# (100) 15 / 10 / 7 / 6.6, butyl acetate (136) 35 / 20 / 12 / 9.6, diphenylmethane (206) 106 / 50 / 33 / 21. Beside another
# program the small ones lose much more: water took 8 s on 1 core and 33 s on 8.
USEFUL_CORES = ((60, 1), (110, 4))              # (up to this many basis functions, no more cores than this)


def useful_cores(nbf: int, nprocs: int) -> int:
    """``nprocs``, or fewer for a molecule too small to gain from them."""
    return min([max(1, nprocs), *(n for top, n in USEFUL_CORES if nbf <= top)])


def nprocs_for(elements) -> int:
    """Cores for a local HF/6-31G* run of this molecule: at most :func:`default_nprocs`."""
    try:
        return useful_cores(n_basis_631gs(elements), default_nprocs())
    except ValueError:                          # an element 6-31G* lacks here: ORCA decides, on all the cores
        return default_nprocs()


def set_default_nprocs(n: int | None) -> None:
    global _QM_CORES
    _QM_CORES = int(n) if n else None


def n_basis_631gs(elements) -> int:
    """Basis functions of 6-31G* with spherical d functions (ORCA's default): H, He 2; Li-Ne 14; Na-Ar 18."""
    n = 0
    for z in elements:
        z = int(z)
        if z <= 2:
            n += 2
        elif z <= 10:
            n += 14
        elif z <= 18:
            n += 18
        else:
            raise ValueError(f"no 6-31G* basis-function count for element Z={z}")
    return n


MIN_S_PER_CYCLE = 0.5   # below this a "timing" was a reused run read back, not an HF optimisation cycle (2026-12-12)


def history_file() -> Path:
    from ..home import molforge_home
    return molforge_home() / "qm_timings.json"


def load_history() -> list[tuple[int, int, float]]:
    try:
        rows = json.loads(history_file().read_text(encoding="utf-8"))
        return [(int(r["nbf"]), int(r["nprocs"]), float(r["s_per_cycle"])) for r in rows
                if float(r["s_per_cycle"]) >= MIN_S_PER_CYCLE and int(r["nprocs"]) > 0 and int(r["nbf"]) > 0][-200:]
    except (OSError, ValueError, KeyError, TypeError):
        return []


def record(nbf: int, nprocs: int, seconds: float, cycles: int) -> None:
    """Remember a finished optimisation's timing so later estimates fit this computer."""
    if cycles < 1 or seconds <= 0 or seconds / cycles < MIN_S_PER_CYCLE:
        return
    try:
        f = history_file()
        rows = json.loads(f.read_text(encoding="utf-8")) if f.exists() else []
        rows.append({"nbf": nbf, "nprocs": nprocs, "s_per_cycle": round(seconds / cycles, 3), "cycles": cycles})
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(rows[-200:]), encoding="utf-8")
    except (OSError, ValueError):
        pass                                   # an estimate aid; never a reason to fail a charge calculation


def _fit(points: list[tuple[int, int, float]], nprocs: int) -> tuple[float, float, int]:
    """Least-squares power law ln t = ln c + p ln nbf, all timings rescaled to ``nprocs`` cores (as far as a molecule
    of that size gains from them).
    Returns (c, p, largest measured nbf)."""
    xs, ys = [], []
    for nbf, npr, t in points:
        xs.append(math.log(nbf))
        ys.append(math.log(t * (useful_cores(nbf, npr) / useful_cores(nbf, nprocs)) ** PARALLEL_EXPONENT))
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    p = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx if sxx > 1e-9 else 2.0
    p = min(max(p, 1.5), FORMAL_EXPONENT)
    return math.exp(my - p * mx), p, max(n for n, _, _ in points)


@dataclass
class CostEstimate:
    n_atoms: int
    n_basis: int
    n_single_points: int
    n_optimisations: int
    nprocs: int
    seconds: float
    low: float
    high: float
    cycles: float
    exponent: float
    measured_up_to: int
    own_timings: int
    notes: list[str] = field(default_factory=list)

    @property
    def large(self) -> bool:
        return self.n_atoms > LARGE_ATOMS

    @property
    def offer_bundle(self) -> bool:
        """Offer to run the QM steps on a cluster instead: a large molecule, or a long estimate here."""
        return self.large or self.seconds > BUNDLE_SECONDS

    @property
    def extrapolated(self) -> bool:
        return self.n_basis > self.measured_up_to

    def text(self) -> str:
        parts = []
        if self.n_single_points:
            parts.append(f"{self.n_single_points} single point{'s' if self.n_single_points != 1 else ''}")
        parts.append(f"{self.n_optimisations} optimisation{'s' if self.n_optimisations != 1 else ''}")
        src = (f"timings measured for up to {self.measured_up_to} basis functions"
               + (f", {self.own_timings} of them on this computer" if self.own_timings else
                  " on the development PC, not yet on this computer"))
        s = (f"Estimated HF/6-31G* time: about {human(self.seconds)} (range {human(self.low)} to {human(self.high)}) "
             f"on {self.nprocs} core{'s' if self.nprocs != 1 else ''}: {' + '.join(parts)}, {self.n_atoms} atoms, "
             f"{self.n_basis} basis functions. An estimate from {src}"
             + ("; this molecule is larger, so the time is extrapolated." if self.extrapolated else "."))
        if self.offer_bundle:
            why = (f"The molecule has more than {LARGE_ATOMS} atoms" if self.large else
                   f"This is more than {human(BUNDLE_SECONDS)} here")
            s += (f" {why}: you can export the QM steps as a job bundle and run them on a cluster with more cores "
                  "instead.")
        return s

    def to_dict(self) -> dict:
        return {k: getattr(self, k) for k in ("n_atoms", "n_basis", "n_single_points", "n_optimisations", "nprocs",
                                              "seconds", "low", "high", "cycles", "exponent", "measured_up_to",
                                              "own_timings")}


def human(seconds: float) -> str:
    if seconds < 90:
        return f"{max(1, round(seconds / 5) * 5):.0f} s" if seconds >= 10 else f"{max(1, round(seconds)):.0f} s"
    if seconds < 5400:
        return f"{seconds / 60:.0f} min"
    return f"{seconds / 3600:.1f} h"


def estimate(elements, n_single_points: int, n_optimisations: int, nprocs: int = 4,
             history: list[tuple[int, int, float]] | None = None) -> CostEstimate:
    own = load_history() if history is None else list(history)
    c, p, top = _fit([*REFERENCE, *own], nprocs)
    nbf, n_atoms = n_basis_631gs(elements), len(elements)
    cycles = CYCLES[0] + CYCLES[1] * n_atoms

    def t_cycle(exponent_beyond: float) -> float:
        if nbf <= top:
            return c * nbf ** p
        return c * top ** p * (nbf / top) ** exponent_beyond

    def total(tc: float, cyc: float) -> float:
        return n_single_points * SCF_PER_CYCLE * tc + n_optimisations * cyc * tc

    mid = total(t_cycle(p), cycles)
    return CostEstimate(n_atoms, nbf, n_single_points, n_optimisations, nprocs, mid, 0.6 * mid,
                        max(2.0 * mid, total(t_cycle(FORMAL_EXPONENT), 2 * cycles)), cycles, p, top, len(own))
