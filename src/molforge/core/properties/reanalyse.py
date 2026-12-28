"""Re-analysis with other analysis settings, and analysis of any run folder (ADR-0028 §2-3).

A re-analysis never replaces the result made on import: it is saved as a version,
``analysis/properties/<group id>/<n>.json`` (the per-job results, the group summary and the settings), and listed in
the group's summary under ``reanalyses``. It costs no simulation.
"""
from __future__ import annotations

import datetime as _dt
import json
from pathlib import Path

from . import for_record, module


def _job_inputs(project, gid: str) -> list[tuple[dict, Path, dict]]:
    """(job row, its folder: the fetched results when there are any, its protocol record) of each completed job."""
    g = project.group(gid)
    if g is None:
        raise KeyError(f"no replica group {gid}")
    out = []
    for j in g["jobs"]:
        rec = json.loads(j.get("provenance") or "{}").get("protocol")
        if j["status"] != "completed" or not rec:
            continue
        folder = project.path(j["results_dir"]) if j.get("results_dir") else project.job_dir(j)
        out.append((j, folder, rec))
    return out


def reanalyse(project, gid: str, analysis: dict | None = None) -> dict:
    """Every completed job of the group, then the group, with ``analysis`` settings; saved as the next version.
    Returns ``{"file", "version", "summary", "jobs"}``."""
    rows = _job_inputs(project, gid)
    if not rows:
        raise ValueError(f"group {gid} has no completed property job to analyse")
    m = for_record(rows[0][2])
    if m is None:
        raise ValueError(f"group {gid} is not a property protocol's")
    results, per_job = [], {}
    for j, folder, rec in rows:
        r = m.analyse(folder, rec, analysis) | {"replica": j.get("replica")}
        results.append(r)
        per_job[j["id"]] = r
    summary = m.summary(project, results, analysis)
    summary["jobs_completed"] = len(results)
    d = project.path("analysis", "properties", gid)
    d.mkdir(parents=True, exist_ok=True)
    n = 1 + max((int(p.stem) for p in d.glob("*.json") if p.stem.isdigit()), default=0)
    f = d / f"{n}.json"
    created = _dt.datetime.now().isoformat(timespec="seconds")
    f.write_text(json.dumps({"module": m.id, "module_version": m.version, "created": created,
                             "analysis_settings": summary["analysis_settings"], "summary": summary,
                             "jobs": per_job}, indent=1, default=str), encoding="utf-8")
    g = project.group(gid)
    s = g.get("summary") or {}
    if isinstance(s, str):
        s = json.loads(s or "{}")
    s.setdefault("reanalyses", []).append({"version": n, "file": f.relative_to(project.root).as_posix(),
                                           "created": created, "analysis_settings": summary["analysis_settings"],
                                           "report": m.report(summary)[:3]})
    project.set_group_summary(gid, s)
    return {"file": f, "version": n, "summary": summary, "jobs": per_job}


def versions(project, gid: str) -> list[dict]:
    """The group's re-analyses, oldest first (the import-time result is the group's own summary)."""
    g = project.group(gid) or {}
    s = g.get("summary") or {}
    if isinstance(s, str):
        s = json.loads(s or "{}")
    return list(s.get("reanalyses") or [])


def analyse_folder(pid: str, folder: Path, job: str = "", run: dict | None = None,
                   analysis: dict | None = None) -> dict:
    """A module on any run folder that has the files it needs (a run from outside a protocol, an imported one).
    ``run``: the settings it was run with, over the protocol's defaults."""
    m = module(pid)
    if run is None:
        run = settings_from_input(pid, Path(folder))
    rec = {"id": pid, "job": job or m.default_job(), "settings": run or {}}
    return m.analyse(Path(folder), rec, analysis)


def settings_from_input(pid: str, folder: Path) -> dict:
    """The run settings a folder's ``in.protocol`` was made with, where its stages' parameters carry the protocol's
    setting names (a cooling scan's T_high, step, ps_per_step): for a run from outside a protocol group. Empty
    without one."""
    from ..protocol.script import Protocol
    f = Path(folder) / "in.protocol"
    m = module(pid)
    if not f.exists() or m.protocol is None:
        return {}
    try:
        p = Protocol.from_script(f.read_text(encoding="utf-8", errors="replace"))
    except Exception:
        return {}
    schema, got = m.protocol.schema, {}
    for st in p.stages():
        for k, v in st.params.items():
            if k in schema and k not in got:
                got[k] = v
    return got


# --------------------------------------------------------------------------- versions in every report (ADR-0028 §3)
def _summary(project, gid: str) -> dict:
    g = project.group(gid) or {}
    s = g.get("summary") or {}
    return json.loads(s or "{}") if isinstance(s, str) else dict(s)


def version_summary(project, gid: str, version: int = 0) -> dict:
    """Version 0: the import-time result (the group's own summary); n: re-analysis n."""
    if version == 0:
        return _summary(project, gid)
    f = project.path("analysis", "properties", gid, f"{version}.json")
    if not f.exists():
        raise KeyError(f"group {gid} has no re-analysis {version}")
    return json.loads(f.read_text(encoding="utf-8"))["summary"]


def _empty(summary: dict) -> bool:
    """An import-time result that holds no module result: its summary failed at import (only re-analyses listed)."""
    return not any(k != "reanalyses" for k in summary or {})


def _headline(m, summary: dict) -> list[dict]:
    if _empty(summary):
        return []
    return summary.get("values") or m.values(summary)


def report_versions(project, gid: str, shown: int = 0, why: str | None = None) -> dict:
    """What every report says about its version (user, 2026-11-29): which one it shows and why, how many exist,
    the spread of their headline values; the import-time result is always listed. ``lines`` for the text."""
    from . import PROPERTIES, for_result
    base = _summary(project, gid)
    m = module(base["module"]) if base.get("module") in PROPERTIES else None
    if m is None:
        rows = [j for j in (project.group(gid) or {}).get("jobs", []) if j.get("summary")]
        res = next((json.loads(j["summary"]).get("protocol_result") for j in rows
                    if json.loads(j["summary"]).get("protocol_result")), None)
        m = for_result(res) if res else None
    if m is None:
        raise ValueError(f"group {gid} is not a property module's")
    vers = [{"version": 0, "label": "import-time result", "summary": base,
             "analysis_settings": base.get("analysis_settings") or m.analysis_values()}]
    for v in versions(project, gid):
        s = version_summary(project, gid, v["version"])
        vers.append({"version": v["version"], "label": f"re-analysis {v['version']} ({v['created']})", "summary": s,
                     "analysis_settings": v["analysis_settings"]})
    cur = next((v for v in vers if v["version"] == shown), None)
    if cur is None:
        raise KeyError(f"group {gid} has no version {shown}")
    changed = {k: x for k, x in cur["analysis_settings"].items()
               if k in m.analysis_schema and x != m.analysis_schema[k][0]}
    why = why or ("the default: the result made on import, with the module's default analysis settings"
           if shown == 0 else "chosen by the user; analysis settings that differ from the defaults: "
           + (", ".join(f"{k} {x}" for k, x in changed.items()) or "none"))
    spread = {}
    for v in vers:
        for h in _headline(m, v["summary"]):
            if isinstance(h.get("value"), (int, float)):
                spread.setdefault(h["name"], []).append((v["version"], float(h["value"]), h.get("unit", "")))
    lines = [f"Shown: {cur['label']}; why: {why}.",
             f"Versions: {len(vers)} (the import-time result"
             + (f" and {len(vers) - 1} re-analys{'is' if len(vers) == 2 else 'es'}" if len(vers) > 1
                else ", no re-analysis") + "); the import-time result is always kept."]
    same = []
    for name, pts in spread.items():
        if len(pts) > 1:
            vals = [p[1] for p in pts]
            if max(vals) == min(vals):
                same.append(name)
                continue
            lines.append(f"Spread of {name} across the {len(pts)} versions: {min(vals):.4g} to {max(vals):.4g} "
                         f"{pts[0][2]} (range {max(vals) - min(vals):.3g}); import-time {pts[0][1]:.4g}".rstrip())
    if same:
        lines.append("The same in every version: " + ", ".join(same) + ".")
    return {"module": m.id, "shown": shown, "why": why, "versions": [
        {"version": v["version"], "label": v["label"], "analysis_settings": v["analysis_settings"],
         "values": _headline(m, v["summary"])} for v in vers], "spread": spread, "lines": lines,
        "summary": cur["summary"],
        "report": ["(no result: the summary failed at import; a re-analysis with the defaults makes one)"]
        if _empty(cur["summary"]) else m.report(cur["summary"])}


def job_for_folder(project, folder: Path) -> dict | None:
    """The project's job whose folder (its job folder, or its fetched results) is ``folder``."""
    try:
        target = Path(folder).resolve()
    except OSError:
        return None
    for j in project.jobs():
        for p in ([project.path(j["results_dir"])] if j.get("results_dir") else []) + [project.job_dir(j)]:
            try:
                if p.resolve() == target:
                    return j
            except OSError:
                continue
    return None


def export_result(project, gid: str, out_dir: Path, shown: int = 0) -> dict[str, Path]:
    """The group's result (the version shown) as JSON and CSV, and ``citations.bib`` with the module's cites."""
    import csv

    from .. import citations
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rv = report_versions(project, gid, shown)
    m = module(rv["module"])
    stem = f"{rv['module']}_{gid}" + (f"_v{shown}" if shown else "")
    js = out_dir / f"{stem}.json"
    js.write_text(json.dumps({"group": gid, "module": m.id, "module_version": m.version, "version": rv["shown"],
                              "why": rv["why"], "versions": rv["versions"], "report": rv["report"],
                              "version_lines": rv["lines"], "summary": rv["summary"]}, indent=1, default=str),
                  encoding="utf-8")
    cs = out_dir / f"{stem}.csv"
    with cs.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        f.write(f"# {m.name} ({m.id} v{m.version}), group {gid}, version {rv['shown']}: {rv['why']}\n")
        for ln in rv["lines"][1:]:
            f.write(f"# {ln}\n")
        w.writerow(["quantity", "value", "se", "unit"])
        for v in rv["versions"][[x["version"] for x in rv["versions"]].index(shown)]["values"]:
            w.writerow([v["name"], v["value"], v.get("se", ""), v.get("unit", "")])
        for c in rv["summary"].get("checks") or m.checks(rv["summary"]):
            f.write(f"# check {c['name']}: {c['outcome']} ({c.get('text', '')})\n")
    out = {"json": js, "csv": cs}
    keys = [k for k in m.cites if k in citations.REFS]
    if keys:
        bib = out_dir / "citations.bib"
        bib.write_text("\n\n".join(citations.REFS[k] for k in keys) + "\n", encoding="utf-8")
        out["bib"] = bib
    return out
