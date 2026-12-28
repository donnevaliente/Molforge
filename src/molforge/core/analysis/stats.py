"""Property statistics: equilibration drop, block-averaged standard error, replicas.

The rules (user decisions 2026-11-15 and 2026-11-16) apply to every property MolForge reports:

1. **Drop equilibration.** The first ``DROP_FRACTION`` (25 %) of the production stage is discarded.
   For the default 200 ps NPT stage that is 50 ps, as in the Phase 1.5 and 2 benchmarks.
2. **Block-averaged standard error per replica** (Flyvbjerg & Petersen, J. Chem. Phys. 1989, 91,
   461). The series is cut into blocks of increasing length. The SE taken is the **largest** over
   the block lengths that still leave at least ``MIN_BLOCKS`` (5) blocks, a conservative plateau
   estimate.
3. **Replicas.** Property protocols (density, Tg, modulus) run ``DEFAULT_REPLICAS`` (3)
   independent replicas with different velocity seeds. The reported value is the mean of the
   replica means. Its SE is the larger of:
   - the SE between replicas, std(ddof=1)/√n;
   - the propagated per-replica block SEs, √Σse²/n.

   GPU and OpenMP runs are not bitwise reproducible, so only replicas give an honest error bar.
4. **Comparisons** use Δ = b − a and σ_Δ = √(se_a² + se_b²), and say whether |Δ| > 2σ.
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field

import numpy as np

DEFAULT_REPLICAS = 3
DROP_FRACTION = 0.25
MIN_BLOCKS = 5
PROPERTY_PROTOCOLS = ("density", "tg", "modulus")


@dataclass
class ReplicaStat:
    mean: float
    se: float                       # block-averaged SE (largest over eligible block lengths)
    n_samples: int
    window: tuple[float, float]     # (start, end) of the analysed window, in the series' x units
    block_scan: dict = field(default_factory=dict)   # block length -> {n_blocks, se}

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class GroupStat:
    mean: float
    se: float
    n: int
    se_between: float | None
    se_propagated: float
    replicas: list[ReplicaStat]

    def to_dict(self) -> dict:
        d = asdict(self)
        d["replicas"] = [r.to_dict() for r in self.replicas]
        return d

    def text(self, unit: str = "", digits: int = 4) -> str:
        what = f"{self.n} replicas" if self.n > 1 else "1 replica: block SE only, run replicas for an honest error"
        return f"{self.mean:.{digits}f} ± {self.se:.{digits}f}{(' ' + unit) if unit else ''} (mean ± SE, {what})"


def block_se(x: np.ndarray, t: np.ndarray | None = None, min_blocks: int = MIN_BLOCKS) -> tuple[float, dict]:
    """Largest block-average SE over block lengths leaving >= ``min_blocks`` blocks.

    Block lengths double from one sample (or, with ``t``, from the sampling interval). If the
    series is too short for ``min_blocks`` blocks of 2 samples, the naive SE is returned."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 2:
        return float("nan"), {}
    scan = {}
    size = 1
    while n // size >= 2:
        nb = n // size
        means = x[:nb * size].reshape(nb, size).mean(axis=1)
        key = round(float(size * (t[1] - t[0])), 6) if t is not None and len(t) > 1 else size
        scan[key] = {"n_blocks": int(nb), "se": float(np.std(means, ddof=1) / math.sqrt(nb))}
        size *= 2
    eligible = [v["se"] for v in scan.values() if v["n_blocks"] >= min_blocks]
    se = max(eligible) if eligible else float(np.std(x, ddof=1) / math.sqrt(n))
    return float(se), scan


def replica_stat(x: np.ndarray, t: np.ndarray | None = None, drop_fraction: float = DROP_FRACTION) -> ReplicaStat:
    x = np.asarray(x, float)
    k = int(len(x) * drop_fraction)
    xs = x[k:]
    ts = None if t is None else np.asarray(t, float)[k:]
    se, scan = block_se(xs, ts)
    w = (float(ts[0]), float(ts[-1])) if ts is not None and len(ts) else (float(k), float(len(x) - 1))
    return ReplicaStat(float(xs.mean()), se, int(len(xs)), w, scan)


def combine(reps: list[ReplicaStat]) -> GroupStat:
    if not reps:
        raise ValueError("no replicas")
    means = np.array([r.mean for r in reps])
    se_prop = math.sqrt(sum(r.se ** 2 for r in reps)) / len(reps)
    se_between = float(np.std(means, ddof=1) / math.sqrt(len(reps))) if len(reps) > 1 else None
    return GroupStat(float(means.mean()), max(se_prop, se_between or 0.0), len(reps), se_between, se_prop, reps)


def compare(a: GroupStat, b: GroupStat) -> dict:
    d = b.mean - a.mean
    sd = math.hypot(a.se, b.se)
    return {"delta": d, "sigma_delta": sd, "z": d / sd if sd else float("inf"), "beyond_2sigma": abs(d) > 2 * sd}


def replica_seeds(base: int, n: int) -> list[int]:
    """Velocity seeds for ``n`` replicas. Replica 1 keeps the protocol's own seed; the others are
    spread deterministically and stay within LAMMPS's valid range (1 … 2³¹−2)."""
    return [1 + (int(base) - 1 + k * 1_000_003) % 2_147_483_646 for k in range(n)]


def production_series(parser, column: str = "Density"):
    """(t_ps, values) of ``column`` in the last MD block of a parsed log (the production stage)."""
    md = [b for b in parser.blocks if b.kind == "md" and column in b.columns]
    if not md:
        return None, None
    blk = md[-1]
    v = blk.column(column)
    t = blk.column("Time") / 1000.0 if "Time" in blk.columns else None
    return t, v
