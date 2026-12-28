"""Welding of two slabs, exchange off and on, with a pull test (ADR-0025, ADR-0028).

Per job: the density profiles of the two slabs along z, the bonds that cross an interface (at the end and over the
hold), the conservation check, and the pull's stress, peak and work, and where it broke. Per group, in order: the
baseline check (no bond crosses an interface with exchange off), then exchange on against off paired by replica
stack, for the crossing bonds per nm² of interface, the interdiffusion width and overlap at the end of the hold, the
pull's peak stress and the work of separation, each by the three-outcome rule; and where each pull broke.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import ClassVar

from ..protocol.properties import Weld
from ..protocol.stages import Schema
from . import runfiles as rf
from .base import Need, PropertyModule, mean_se


def weld_n_a(folder: Path) -> int:
    """Slab A's atom count: the job's ``weld.groups`` (else a ``variable <id>_n_a`` in its input)."""
    from ..react.weld import GROUPS_FILE, read_groups
    if (Path(folder) / GROUPS_FILE).exists():
        return read_groups(Path(folder) / GROUPS_FILE)
    f = Path(folder) / "in.protocol"
    m = re.search(r"^variable\s+\w+_n_a\s+equal\s+(\d+)", f.read_text(encoding="utf-8", errors="replace"), re.M) \
        if f.exists() else None
    if m is None:
        raise FileNotFoundError(f"{folder}: no weld hold (variable <id>_n_a) in in.protocol")
    return int(m.group(1))


def weld_job(folder: Path, settings: dict, job: str) -> dict:
    """One weld job (exchange ``off`` or ``on``): the profiles, the crossing bonds, conservation, and the pull."""
    from ..analysis import weld as wa
    from ..react import exchange as xc
    folder = Path(folder)
    n_a = weld_n_a(folder)
    tag = f"weld_{job}"
    box = wa.data_box(folder / "eq.data")
    area_nm2 = box["lx"] * box["ly"] / 100.0
    out = {"kind": "weld", "job": job, "T": float(settings.get("T", 0.0)), "n_a": n_a, "box": box,
           "interface_area_nm2": area_nm2,
           "profiles": wa.profile_series(rf.files(folder, f"profile_a_{tag}", "dat"),
                                         rf.files(folder, f"profile_b_{tag}", "dat"), box["lz"])}
    end = folder / f"{tag}.data"
    if end.exists():
        n = wa.crossing_in_data(end, n_a)
        out["crossing_end"] = n
        out["crossing_per_nm2"] = n / (2 * area_nm2)              # per interface: the stack has two
    fs = rf.bond_files(folder, tag)
    if fs:
        types = rf.declared_bond_types(folder) or rf.all_bond_types(fs[0])
        out["crossing_series"] = wa.crossing_series(xc.read_bond_dumps(fs, types), n_a)
        out["conservation"] = rf.hold_conservation(folder, tag)
    pend = folder / f"pull_{job}.data"
    if end.exists() and (folder / f"pull_{job}.dat").exists():
        out["pull"] = wa.pull_metrics(folder / f"pull_{job}.dat", wa.data_box(end)["lz"])
        out["break"] = wa.break_location(pend, n_a) if pend.exists() else None
    return out


METRICS = {"crossing_per_nm2": ("the crossing bonds", "per nm² of interface", lambda r: r.get("crossing_per_nm2")),
           "width_A": ("the interdiffusion width", "Å", lambda r: (r.get("profiles") or {}).get("last", {})
                       .get("width_A")),
           "overlap_A": ("the overlap", "Å", lambda r: (r.get("profiles") or {}).get("last", {}).get("overlap_A")),
           "peak_MPa": ("the pull's peak stress", "MPa", lambda r: (r.get("pull") or {}).get("peak_MPa")),
           "work_mJ_m2": ("the work of separation", "mJ/m²", lambda r: (r.get("pull") or {}).get("work_mJ_m2"))}


def weld_group(results: list[dict]) -> dict:
    """The weld group's checks, in order: the exchange-off baseline (no crossing bond), then on against off paired by
    replica stack, then where the pulls broke."""
    from ..analysis import weld as wa
    offs = sorted((r for r in results if r["job"] == "off"), key=lambda r: r.get("replica") or 0)
    ons = sorted((r for r in results if r["job"] == "on"), key=lambda r: r.get("replica") or 0)
    out = {"property": "weld", "n_off": len(offs), "n_on": len(ons)}
    dirty = [r.get("replica") for r in offs if (r.get("crossing_end") or 0) > 0]
    out["baseline_check"] = {"outcome": "pass" if not dirty else "fail",
                             "text": ("no bond crosses an interface with exchange off" if not dirty else
                                      f"bonds cross an interface with exchange off (replicas {dirty}): the stack or "
                                      "the slab ids are wrong; nothing below can be read as welding")}
    by_rep = {r.get("replica"): r for r in offs}
    out["on_vs_off"] = {}
    for key, (what, unit, get) in METRICS.items():
        pairs = []
        for k, r in enumerate(ons):
            o = by_rep.get(r.get("replica")) if r.get("replica") is not None else (offs[k] if k < len(offs) else None)
            if o is not None and get(o) is not None and get(r) is not None:
                pairs.append((get(o), get(r)))
        if pairs:
            out["on_vs_off"][key] = wa.contrast([a for a, _ in pairs], [b for _, b in pairs], what, unit)
    out["off"] = {k: mean_se([get(r) for r in offs if get(r) is not None])
                  for k, (_w, _u, get) in METRICS.items() if sum(get(r) is not None for r in offs)}
    out["on"] = {k: mean_se([get(r) for r in ons if get(r) is not None])
                 for k, (_w, _u, get) in METRICS.items() if sum(get(r) is not None for r in ons)}
    out["breaks"] = {f"{r['job']} {r.get('replica')}": (r.get("break") or {}).get("where") for r in offs + ons}
    cons = [r.get("conservation") for r in ons if r.get("conservation")]
    out["conserved"] = all(c.get("conserved", True) for c in cons) if cons else None
    first = out["baseline_check"]["outcome"]
    out["report_first"] = f"baseline check (exchange off, no crossing bonds): {first}"
    out["interpret_exchange"] = first == "pass"
    return out


class WeldModule(PropertyModule):
    id = "weld"
    name = "Welding of two slabs (exchange off and on; pull test)"
    property = "weld"
    version = "2"
    protocol = Weld
    analysis_schema: ClassVar[Schema] = {}

    def default_job(self) -> str:
        return "off"

    def needs(self, run: dict, job: str) -> list[Need]:
        tag = f"weld_{job}"
        out = [Need("eq.data", "the stack the hold starts from"),
               Need("weld.groups", "which atoms are slab A's", optional=True),
               Need(f"profile_a_{tag}.dat", "slab A's number density along z", f"{run.get('profile_ps', '')} ps",
                    "profile_ps"),
               Need(f"profile_b_{tag}.dat", "slab B's number density along z", f"{run.get('profile_ps', '')} ps",
                    "profile_ps"),
               Need(f"{tag}.data", "the stack at the hold's end")]
        if job == "on":
            out.append(Need(f"bonds.{tag}.dump", "the dynamic bonds", "bond_dump_ps", "bond_dump_ps"))
        if int(run.get("pull", 1)):
            out.append(Need(f"pull_{job}.dat", "the pull's strain and stress", setting="pull"))
        return out

    def analyse_run(self, folder, run, job, analysis):
        return weld_job(folder, run, job)

    def summarise(self, project, results, analysis):
        return weld_group(results)

    def values(self, g):
        out = []
        for side in ("off", "on"):
            for k, (m, se) in g.get(side, {}).items():
                what, unit, _get = METRICS[k]
                out.append({"name": f"{what}, exchange {side}", "value": m, "se": se, "unit": unit})
        return out

    def checks(self, g):
        out = [{"name": "baseline (exchange off)", "outcome": g["baseline_check"]["outcome"],
                "text": g["baseline_check"]["text"]}]
        for k, c in g.get("on_vs_off", {}).items():
            out.append({"name": f"{METRICS[k][0]}, on against off", "outcome": c.get("outcome", ""),
                        "text": c.get("text", "")})
        if g.get("conserved") is not None:
            out.append({"name": "network conservation", "outcome": "pass" if g["conserved"] else "fail", "text": ""})
        return out

    def labels(self, results, group):
        T = sorted({r["T"] for r in results})
        return {**super().labels(results, group), "T_K": T[0] if len(T) == 1 else T}
