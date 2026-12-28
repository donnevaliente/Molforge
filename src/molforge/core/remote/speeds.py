"""Measured cluster speeds for SU projections (ADR-0023 §4; user decision 2026-11-23: a registry of measured speeds,
with a pilot offered only when none fits).

Every run of a finished job is read from its LAMMPS logs: "Loop time of T on P procs for S steps with A atoms", then
"Performance: X ns/day". A run counts as ``exchange`` when a ``fix bond/react`` is active (or its thermo prints
``f_rxn``), ``reaxff`` under ``pair_style reaxff`` (ADR-0052 §4), otherwise ``md``. Runs shorter than ``MIN_STEPS`` are left out (start-up dominates them).
A fairchem (UMA) job's stages count as ``fairchem-<precision>`` (FP32 and TF32 differ about twofold), on one
process (LAMMPS on one process, the model on the GPU), and from ``FC_MIN_STEPS``: the loop time leaves out the
model's loading, so a short stage times the model well.

Stored in ``~/.molforge/speeds.json`` (``MOLFORGE_HOME`` overrides), per cluster profile. A lookup scales each
measured speed to the requested atom count (cost proportional to atoms) and uses only measurements within
``ATOM_TOLERANCE`` of it; the median of the matches is the estimate.
"""
from __future__ import annotations

import datetime as _dt
import json
import re
import statistics
from dataclasses import dataclass
from pathlib import Path

from ..io import atomic
from .profile import molforge_home

MIN_STEPS = 20000
FC_MIN_STEPS = 1000
ATOM_TOLERANCE = 0.30
CORE_RULE = 0.20          # the user's rule: the fastest count costing at most 20 % more SUs per ns than the cheapest
CORE_TOLERANCE = 0.02     # user, 2026-11-23: within 20 +- 2 %, prefer the faster count (a 1 % speed difference must
                          # not halve or double the wall time)
_LOOP = re.compile(r"^Loop time of\s+(\S+)\s+on\s+(\d+)\s+procs(?:\s+for\s+(\d+)\s+steps\s+with\s+(\d+)\s+atoms)?")
_PERF = re.compile(r"^Performance:\s+([\d.eE+-]+)\s+ns/day")


def _path() -> Path:
    return molforge_home() / "speeds.json"


def load() -> dict:
    p = _path()
    if not p.exists():
        return {"entries": []}
    return json.loads(p.read_text(encoding="utf-8"))


def _save(d: dict) -> None:
    p = _path()
    p.parent.mkdir(parents=True, exist_ok=True)
    atomic.write_text(p, json.dumps(d, indent=1))


def runs_from_log(text: str) -> list[dict]:
    """Each run of a LAMMPS log with its procs, steps, atoms, ns/day and kind."""
    out, active, rxn_thermo, pending, reax = [], set(), False, None, False
    lines = text.splitlines()
    for k, ln in enumerate(lines):
        s = ln.strip()
        w = s.split()
        if not w:
            continue
        if w[0] == "fix" and len(w) > 3 and "bond/react" in w[3]:
            active.add(w[1])
        elif w[0] == "unfix" and len(w) > 1:
            active.discard(w[1])
        elif w[0] == "pair_style" and len(w) > 1:
            reax = w[1].split("/")[0] in ("reaxff", "reax")
        elif w[0] == "clear":
            active.clear()
            rxn_thermo = reax = False
        elif w[0] == "Step" and len(w) > 1:
            rxn_thermo = any(t.startswith("f_rxn") for t in w)
        m = _LOOP.match(s)
        if m:
            pending = {"procs": int(m.group(2)), "steps": int(m.group(3) or 0), "atoms": int(m.group(4) or 0),
                       "kind": "reaxff" if reax else "exchange" if (active or rxn_thermo) else "md",
                       "line": k + 1}
            continue
        m = _PERF.match(s)
        if m and pending is not None:
            pending["ns_per_day"] = float(m.group(1))
            out.append(pending)
            pending = None
    return out


def fc_kind(folder: str | Path) -> str | None:
    """``fairchem-<precision>`` for a fairchem chain job (its ``fc_chain.json``), else None; ``-ckpt`` added when it
    ran with activation checkpointing (slower)."""
    p = Path(folder) / "fc_chain.json"
    if not p.exists():
        return None
    try:
        o = json.loads(p.read_text(encoding="utf-8")).get("options") or {}
    except (OSError, ValueError):
        o = {}
    return fc_kind_of(o.get("precision") or "fp32", bool(o.get("activation_checkpointing")))


def fc_kind_of(precision: str, activation_checkpointing: bool = False) -> str:
    """The speed-registry kind of a fairchem run: ``fairchem-tf32``, ``fairchem-fp32``, ``-ckpt`` with activation
    checkpointing."""
    return f"fairchem-{precision}" + ("-ckpt" if activation_checkpointing else "")


def harvest(cluster: str, folder: str | Path, job: str, date: str | None = None) -> list[dict]:
    """Record the runs of every LAMMPS log in a finished job's folder (``*.lammps``); returns the new entries."""
    d = load()
    seen = {(e["job"], e["file"], e["line"]) for e in d["entries"]}
    new = []
    fc = fc_kind(folder)                              # a fairchem (UMA) job: its stage logs, joined in log.lammps too
    for f in sorted(Path(folder).glob("*.lammps")):
        if fc and f.name == "log.lammps":
            continue
        for r in runs_from_log(f.read_text(encoding="utf-8", errors="replace")):
            if fc:
                r["kind"], r["procs"] = fc, 1
            if r["steps"] < (FC_MIN_STEPS if fc else MIN_STEPS) or not r["atoms"] or (job, f.name, r["line"]) in seen:
                continue
            e = {"cluster": cluster, "cores": r["procs"], "kind": r["kind"], "atoms": r["atoms"],
                 "ns_per_day": r["ns_per_day"], "steps": r["steps"], "job": job, "file": f.name, "line": r["line"],
                 "date": date or _dt.date.today().isoformat()}
            d["entries"].append(e)
            new.append(e)
    if new:
        _save(d)
    return new


@dataclass
class Speed:
    ns_per_day: float
    n: int
    basis: str


def lookup(cluster: str, cores: int, kind: str, atoms: int) -> Speed | None:
    """The median measured speed scaled to ``atoms``, from runs within ±30 % of it; None if nothing fits."""
    m = [e for e in load()["entries"] if e["cluster"] == cluster and e["cores"] == cores and e["kind"] == kind
         and abs(e["atoms"] - atoms) <= ATOM_TOLERANCE * atoms]
    if not m:
        return None
    v = statistics.median(e["ns_per_day"] * e["atoms"] / atoms for e in m)
    jobs = sorted({e["job"] for e in m})
    where = "one GPU" if kind.startswith("fairchem") else f"{cores} cores"
    return Speed(v, len(m), f"median of {len(m)} measured {kind} run(s) on {where} at {min(e['atoms'] for e in m)}"
                            f"-{max(e['atoms'] for e in m)} atoms, scaled to {atoms} (jobs {', '.join(jobs[:4])}"
                            f"{'…' if len(jobs) > 4 else ''})")


def su_per_ns(cores: int, ns_per_day: float) -> float:
    return 24.0 * cores / ns_per_day


def choose_cores(cluster: str, kind: str, atoms: int, candidates: tuple[int, ...] = (8, 16, 32)) -> tuple[int, Speed] | None:
    """The user's rule over the candidates: the fastest core count costing at most 20 % more SUs per ns than the
    cheapest, with a 2 % tolerance (user, 2026-11-23). None when any candidate has no measured speed (then a pilot
    is offered)."""
    sp = {c: lookup(cluster, c, kind, atoms) for c in candidates}
    if any(v is None for v in sp.values()):
        return None
    cheapest = min(su_per_ns(c, v.ns_per_day) for c, v in sp.items())
    ok = [c for c, v in sp.items() if su_per_ns(c, v.ns_per_day) <= cheapest * (1 + CORE_RULE + CORE_TOLERANCE) + 1e-9]
    best = max(ok, key=lambda c: sp[c].ns_per_day)
    return best, sp[best]


def atoms_in_data(path: str | Path) -> int:
    """The atom count from a LAMMPS data file's header."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        for _ in range(40):
            ln = fh.readline()
            m = re.match(r"^\s*(\d+)\s+atoms\s*$", ln)
            if m:
                return int(m.group(1))
    raise ValueError(f"no atom count in the header of {path}")
