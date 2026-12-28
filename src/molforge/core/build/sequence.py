"""Copolymer sequences and their statistics (ADR-0041; user 2026-12-11).

A sequence is a list of monomer names, head to tail. The architectures:

* **random** (Bernoulli): each unit drawn independently with the composition's probabilities.
* **terminal** (Mayo–Lewis terminal model): the probability of monomer j after a unit of monomer i is
  P(j | i) ∝ f_j / r_ij, with r_ij = k_ii / k_ij the reactivity ratios (r_ii = 1) and f the feed. A batch reaction
  uses the feed up as it goes, so chains made later have another composition (drift between chains, not along
  one: a free-radical chain grows in a fraction of a second). Each chain draws the conversion at which it was made
  uniformly in [0, X]; the feed at that conversion comes from integrating the copolymer composition over the
  conversion (Skeist 1946), the copolymer composition at a feed being the stationary distribution of P.
* **pattern** (alternating and longer repeats): the pattern repeated to the chain's length.
* **block**: the blocks in order, each a monomer and its length.
* **gradient**: the composition interpolated linearly from the head's to the tail's, each unit drawn independently.
* **explicit**: the sequence as given.

Statistics of built sequences (``stats``): the composition, the ordered dyad and triad fractions, the mean run length
of each monomer and the run number (runs per 100 units, Harwood and Ritchey 1964), with what the statistics predicts:
Bernoulli p_i p_j and 1 / (1 − p_i); the terminal model π_i P(j | i) and 1 / (1 − P(i | i)), π the stationary
distribution; pattern, block and explicit sequences have no prediction (they are exact).
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

import numpy as np

ARCHITECTURES = ("random", "terminal", "pattern", "block", "gradient", "explicit")


class SequenceError(ValueError):
    pass


@dataclass
class SequenceSpec:
    """How the backbone's sequence is drawn. ``monomers``: the names, in a fixed order. Only the fields of the
    chosen ``architecture`` are used."""
    architecture: str
    monomers: list[str]
    n: int = 0                                                # units per chain (pattern: to this length)
    composition: dict[str, float] = field(default_factory=dict)          # random; terminal: the initial feed
    ratios: dict[str, float] = field(default_factory=dict)    # terminal: {"A,B": r_AB, ...} (r_ii = 1)
    ratios_source: str = ""                                   # terminal: where the ratios come from (required)
    conversion: float = 0.0                                   # terminal: the batch's final conversion X (0 = the
    #                                                           initial feed only, no drift)
    pattern: list[str] = field(default_factory=list)          # pattern
    blocks: list[tuple[str, int]] = field(default_factory=list)           # block
    gradient: tuple[dict[str, float], dict[str, float]] | None = None    # gradient: (head, tail) compositions
    sequences: list[list[str]] = field(default_factory=list)  # explicit: one per chain (or one for all)

    def check(self) -> None:
        a = self.architecture
        if a not in ARCHITECTURES:
            raise SequenceError(f"architecture must be one of {ARCHITECTURES}")
        if len(set(self.monomers)) != len(self.monomers) or not self.monomers:
            raise SequenceError("the monomers need distinct names")
        known = set(self.monomers)
        if a in ("random", "terminal"):
            _probabilities(self.composition, self.monomers)
        if a == "terminal":
            if not self.ratios_source.strip():
                raise SequenceError("the terminal model needs the source of its reactivity ratios")
            _ratio_matrix(self.ratios, self.monomers)
            if not 0.0 <= self.conversion < 1.0:
                raise SequenceError("the conversion must be in [0, 1)")
        if a == "pattern" and (not self.pattern or set(self.pattern) - known):
            raise SequenceError("a pattern needs monomers from the list")
        if a == "block":
            if not self.blocks or any(m not in known or int(k) < 1 for m, k in self.blocks):
                raise SequenceError("each block needs a monomer from the list and a length of at least 1")
        if a == "gradient":
            if not self.gradient:
                raise SequenceError("a gradient needs the head's and the tail's composition")
            for c in self.gradient:
                _probabilities(c, self.monomers)
        if a == "explicit":
            if not self.sequences or any(not s or set(s) - known for s in self.sequences):
                raise SequenceError("an explicit sequence needs monomers from the list")
        if a in ("random", "terminal", "pattern", "gradient") and self.n < 1:
            raise SequenceError("the chain needs a length of at least 1 unit")

    def length(self) -> int:
        if self.architecture == "block":
            return sum(int(k) for _, k in self.blocks)
        if self.architecture == "explicit":
            return len(self.sequences[0])
        return int(self.n)

    def to_dict(self) -> dict:
        d = {"architecture": self.architecture, "monomers": list(self.monomers), "n": self.length()}
        if self.architecture in ("random", "terminal"):
            d["composition"] = dict(self.composition)
        if self.architecture == "terminal":
            d.update(ratios=dict(self.ratios), ratios_source=self.ratios_source, conversion=self.conversion)
        if self.architecture == "pattern":
            d["pattern"] = list(self.pattern)
        if self.architecture == "block":
            d["blocks"] = [[m, int(k)] for m, k in self.blocks]
        if self.architecture == "gradient":
            d["gradient"] = [dict(c) for c in self.gradient]
        if self.architecture == "explicit":
            d["sequences"] = [list(s) for s in self.sequences]
        return d

    @classmethod
    def from_dict(cls, d: dict) -> SequenceSpec:
        g = d.get("gradient")
        return cls(d["architecture"], list(d["monomers"]), int(d.get("n", 0)), dict(d.get("composition", {})),
                   dict(d.get("ratios", {})), d.get("ratios_source", ""), float(d.get("conversion", 0.0)),
                   list(d.get("pattern", [])), [(m, int(k)) for m, k in d.get("blocks", [])],
                   (dict(g[0]), dict(g[1])) if g else None, [list(s) for s in d.get("sequences", [])])


def _probabilities(comp: dict[str, float], monomers: list[str]) -> np.ndarray:
    if set(comp) - set(monomers):
        raise SequenceError(f"the composition names monomers not in the list: {sorted(set(comp) - set(monomers))}")
    p = np.array([float(comp.get(m, 0.0)) for m in monomers])
    if (p < 0).any() or p.sum() <= 0:
        raise SequenceError("a composition needs non-negative fractions with a positive sum")
    return p / p.sum()


def _ratio_matrix(ratios: dict[str, float], monomers: list[str]) -> np.ndarray:
    """r[i, j] = k_ii / k_ij (r_ii = 1). Every ordered pair of different monomers must be given, as "A,B"."""
    k = len(monomers)
    r = np.ones((k, k))
    for i, j in itertools.permutations(range(k), 2):
        key = f"{monomers[i]},{monomers[j]}"
        if key not in ratios:
            raise SequenceError(f"the terminal model needs r_{monomers[i]}{monomers[j]} (given as '{key}')")
        v = float(ratios[key])
        if v <= 0:
            raise SequenceError(f"r_{monomers[i]}{monomers[j]} must be positive")
        r[i, j] = v
    return r


def transition(feed: np.ndarray, r: np.ndarray) -> np.ndarray:
    """P[i, j]: the probability that a unit of monomer j follows one of monomer i at this feed (terminal model)."""
    w = feed[None, :] / r
    s = w.sum(axis=1, keepdims=True)
    return np.where(s > 0, w / np.where(s > 0, s, 1.0), 1.0 / len(feed))


def stationary(P: np.ndarray) -> np.ndarray:
    """The stationary distribution π of a transition matrix (π P = π): the copolymer composition."""
    k = len(P)
    a = np.vstack([P.T - np.eye(k), np.ones(k)])
    b = np.zeros(k + 1)
    b[-1] = 1.0
    pi = np.linalg.lstsq(a, b, rcond=None)[0]
    pi = np.clip(pi, 0.0, None)
    return pi / pi.sum()


def feed_at(feed0: np.ndarray, r: np.ndarray, x: float, steps: int = 2000) -> np.ndarray:
    """The unreacted feed's composition at conversion ``x`` (Skeist): each step removes monomer in the
    proportions of the copolymer made at the current feed."""
    n = feed0.astype(float).copy()                            # moles, total 1 at x = 0
    if x <= 0:
        return n / n.sum()
    dx = x / steps
    for _ in range(steps):
        f = n / n.sum()
        n = np.clip(n - dx * stationary(transition(f, r)), 0.0, None)
        if n.sum() <= 1e-12:
            break
    return n / n.sum()


def draw(spec: SequenceSpec, n_chains: int, seed: int) -> tuple[list[list[str]], list[dict]]:
    """One sequence per chain, each with its own seed (``seed`` + 1009·k); returns the sequences and, per chain,
    what was drawn ({"seed": …}, plus "conversion" and "feed" for the terminal model)."""
    spec.check()
    if n_chains < 1:
        raise SequenceError("at least one chain")
    m = spec.monomers
    out, info = [], []
    for c in range(n_chains):
        s = int(seed) + 1009 * c
        rng = np.random.default_rng(s)
        rec: dict = {"seed": s}
        a = spec.architecture
        if a == "random":
            p = _probabilities(spec.composition, m)
            seq = [m[i] for i in rng.choice(len(m), size=spec.n, p=p)]
        elif a == "terminal":
            r = _ratio_matrix(spec.ratios, m)
            x = float(rng.uniform(0.0, spec.conversion)) if spec.conversion > 0 else 0.0
            f = feed_at(_probabilities(spec.composition, m), r, x)
            P = transition(f, r)
            i = int(rng.choice(len(m), p=f))                  # the first unit: the initiator meets the feed
            idx = [i]
            for _ in range(spec.n - 1):
                i = int(rng.choice(len(m), p=P[i]))
                idx.append(i)
            seq = [m[i] for i in idx]
            rec.update(conversion=x, feed={m[k]: float(f[k]) for k in range(len(m))})
        elif a == "pattern":
            seq = [spec.pattern[k % len(spec.pattern)] for k in range(spec.n)]
        elif a == "block":
            seq = [mm for mm, k in spec.blocks for _ in range(int(k))]
        elif a == "gradient":
            p0, p1 = (_probabilities(g, m) for g in spec.gradient)
            seq = []
            for k in range(spec.n):
                t = k / (spec.n - 1) if spec.n > 1 else 0.0
                seq.append(m[int(rng.choice(len(m), p=(1 - t) * p0 + t * p1))])
        else:
            seq = list(spec.sequences[c % len(spec.sequences)])
        out.append(seq)
        info.append(rec)
    return out, info


# ----------------------------------------------------------------------------------------------------------- stats
def _runs(seq: list[str]) -> list[tuple[str, int]]:
    return [(k, len(list(g))) for k, g in itertools.groupby(seq)]


def stats(sequences: list[list[str]], spec: SequenceSpec) -> dict:
    """Composition, dyads, triads, run lengths and run number of the built sequences, pooled over the chains, with
    the prediction of the statistics where there is one, and the composition's expected scatter for this many units
    (Bernoulli: √(p(1 − p)/N); the terminal model with two monomers: times √((1 + λ)/(1 − λ)), λ = P_AA + P_BB − 1)."""
    m = spec.monomers
    units = sum(len(s) for s in sequences)
    comp = {x: sum(s.count(x) for s in sequences) / units for x in m}
    dy: dict[str, int] = {f"{a}{'-'}{b}": 0 for a in m for b in m}
    tri: dict[str, int] = {"-".join(t): 0 for t in itertools.product(m, repeat=3)}
    nd = nt = 0
    runs: dict[str, list[int]] = {x: [] for x in m}
    for s in sequences:
        for a, b in zip(s, s[1:]):
            dy[f"{a}-{b}"] += 1
            nd += 1
        for t in zip(s, s[1:], s[2:]):
            tri["-".join(t)] += 1
            nt += 1
        for k, L in _runs(s):
            runs[k].append(L)
    out = {
        "chains": len(sequences), "units": units, "composition": comp,
        "dyads": {k: v / nd for k, v in dy.items()} if nd else {},
        "triads": {k: v / nt for k, v in tri.items() if v} if nt else {},
        "mean_run": {x: (float(np.mean(runs[x])) if runs[x] else 0.0) for x in m},
        "run_number": 100.0 * sum(len(_runs(s)) for s in sequences) / units,
        "per_chain_composition": [{x: s.count(x) / len(s) for x in m} for s in sequences],
    }
    pred = predict(spec)
    if pred:
        out["predicted"] = pred
        lam = pred.get("lambda", 0.0)
        infl = math.sqrt((1 + lam) / (1 - lam)) if abs(lam) < 1 else float("inf")
        out["composition_scatter"] = {x: math.sqrt(max(pred["composition"][x] * (1 - pred["composition"][x]), 0.0)
                                                   / units) * infl for x in m}
    return out


def predict(spec: SequenceSpec) -> dict | None:
    """What the statistics predicts (random, terminal without drift); None for the exact architectures, and for a
    terminal model with drift and a gradient (the composition varies between chains or along them)."""
    m = spec.monomers
    if spec.architecture == "random":
        p = _probabilities(spec.composition, m)
        P = np.tile(p, (len(m), 1))
    elif spec.architecture == "terminal" and spec.conversion == 0.0:
        P = transition(_probabilities(spec.composition, m), _ratio_matrix(spec.ratios, m))
        p = stationary(P)
    else:
        return None
    out = {"composition": {m[i]: float(p[i]) for i in range(len(m))},
           "dyads": {f"{m[i]}-{m[j]}": float(p[i] * P[i, j]) for i in range(len(m)) for j in range(len(m))},
           "mean_run": {m[i]: float(1.0 / (1.0 - P[i, i])) if P[i, i] < 1 else float("inf") for i in range(len(m))},
           "run_number": float(100.0 * (1.0 - sum(p[i] * P[i, i] for i in range(len(m)))))}
    if len(m) == 2:
        out["lambda"] = float(P[0, 0] + P[1, 1] - 1.0)
    return out
