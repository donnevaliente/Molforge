"""Analysis of property-protocol results on Import Results and after a local run (ADR-0023 §5).

Since ADR-0028 the analysis of each property lives in its property module (``core/properties``): its files
(``needs``), its analysis settings, the per-job and group analysis, labels and report. This module keeps the calls
the rest of MolForge makes (``analyse_job``, ``group_summary``) and the names older code and scripts import; each is
the module's own.

``conservation_report`` gathers the conservation checks of every exchange hold in the project, per mechanism: a
project report, not a property (ADR-0028 §1).
"""
from __future__ import annotations

from .. import properties as props
from ..properties.exchange_rate import R_J, arrhenius_fit, rate_group, rate_job
from ..properties.runfiles import PARTNER_CHANGES_WANTED, declared_bond_types, exchange_topology, hold_conservation, mechanisms
from ..properties.runfiles import all_bond_types as _all_types
from ..properties.runfiles import bond_files as _bond_files
from ..properties.runfiles import files as _files
from ..properties.runfiles import merged as _merged
from ..properties.step_strain import arrhenius_mapping, hold_stress, paired_stress, strain_group, strain_job
from ..properties.tg import tg_group, tg_job, tg_points
from ..properties.weld import weld_group, weld_job, weld_n_a

__all__ = ["PARTNER_CHANGES_WANTED", "R_J", "_all_types", "_bond_files", "_files", "_merged", "analyse_job",
           "arrhenius_fit", "arrhenius_mapping", "conservation_report", "conservation_text", "declared_bond_types",
           "exchange_topology", "group_summary", "hold_conservation", "hold_stress", "mechanisms", "paired_stress",
           "rate_group", "rate_job", "strain_group", "strain_job", "tg_group", "tg_job", "tg_points", "weld_group",
           "weld_job", "weld_n_a"]

def _mean_se(x):
    return props.mean_se(x)


def analyse_job(folder, record: dict) -> dict | None:
    """The analysis of one finished job from its protocol record (the job's provenance ``protocol``), by its property
    module; None for a job of no property module."""
    m = props.for_record(record)
    return m.analyse(folder, record) if m is not None else None


def conservation_report(project) -> dict:
    """The conservation check of every analysed exchange hold in the project, per mechanism (ADR-0023 §5)."""
    import json
    runs = []
    for row in project.jobs():
        if row["status"] != "completed" or not row.get("summary"):
            continue
        res = json.loads(row["summary"]).get("protocol_result") or {}
        holds = []
        if res.get("kind") == "exchange_rate":
            holds = [(res["tag"], res.get("conservation"), res.get("mechanisms") or [])]
        elif res.get("kind") == "step_strain":
            folder = project.path(row["results_dir"]) if row.get("results_dir") else None
            holds = [(tag, h.get("conservation"), mechanisms(folder) if folder else [])
                     for tag, h in res.get("holds", {}).items() if h.get("exchange")]
        for tag, c, mech in holds:
            runs.append({"job": row["id"], "name": row["name"], "hold": tag, "mechanisms": mech or ["(unknown)"],
                         "checked": c is not None, "conserved": bool(c and c["conserved"]),
                         "failures": (c or {}).get("failures", []),
                         "exchanged_fraction": (c or {}).get("exchanged_fraction"),
                         "net_charge_change": (c or {}).get("net_charge_change"),
                         "max_charge_change": (c or {}).get("max_charge_change")})
    per = {}
    for r in runs:
        for m in r["mechanisms"]:
            d = per.setdefault(m, {"runs": 0, "checked": 0, "conserved": 0, "failures": [], "exchanged_fraction": []})
            d["runs"] += 1
            d["checked"] += r["checked"]
            d["conserved"] += r["conserved"]
            d["failures"] += [f"{r['job']} {r['hold']}: {f}" for f in r["failures"]]
            if r["exchanged_fraction"] is not None:
                d["exchanged_fraction"].append(r["exchanged_fraction"])
    for d in per.values():
        fr = d.pop("exchanged_fraction")
        d["exchanged_fraction_range"] = [min(fr), max(fr)] if fr else None
        d["verdict"] = ("conserved in every checked run" if d["checked"] and d["conserved"] == d["checked"] else
                        "NOT CONSERVED in some runs" if d["failures"] else "not checked")
    out = {"runs": runs, "mechanisms": per}
    f = project.path("analysis", "network_conservation.json")
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    return out


def conservation_text(report: dict) -> str:
    """The report as lines for the status bar, a dialog or the terminal."""
    if not report["runs"]:
        return "No analysed exchange holds in this project yet."
    lines = []
    for m, d in sorted(report["mechanisms"].items()):
        fr = d["exchanged_fraction_range"]
        lines.append(f"{m}: {d['verdict']} ({d['conserved']} of {d['checked']} checked, {d['runs']} run(s)"
                     + (f"; exchanged {fr[0]:.0%}-{fr[1]:.0%} of the original dynamic bonds" if fr else "") + ")")
        lines += [f"  {x}" for x in d["failures"]]
    return "\n".join(lines)


def group_summary(project, gid: str) -> dict | None:
    """Mean ± SE over a protocol group's completed jobs, by its property module; stored on the group (with the
    re-analyses it already has, ADR-0028 §3). None for groups of other kinds."""
    import json
    g = project.group(gid)
    if g is None:
        return None
    rows = [j for j in g["jobs"] if j["status"] == "completed" and j.get("summary")]
    results = [(json.loads(j["summary"]).get("protocol_result"), j.get("replica")) for j in rows]
    results = [r | {"replica": rep} for r, rep in results if r]
    if not results:
        return None
    m = props.for_result(results[0])
    if m is None:
        return None
    out = m.summary(project, results)
    out["jobs_completed"] = len(results)
    out["n_planned"] = g["n"]
    old = g.get("summary") or {}
    if isinstance(old, str):
        old = json.loads(old or "{}")
    if old.get("reanalyses"):
        out["reanalyses"] = old["reanalyses"]
    project.set_group_summary(gid, out)
    try:                                    # the noise registry learns from every analysed group (ADR-0028 §4)
        from ..properties import feasibility
        feasibility.record_group(project, gid, m, out)
    except Exception:                       # the registry must never stop an import
        pass
    return out
