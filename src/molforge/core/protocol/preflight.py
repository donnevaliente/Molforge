"""Preflight of a property protocol: what the Protocol page shows before Run Locally or Export Bundles (ADR-0023 §3,
§4, §6). It reports; the export and the local run apply the same guards again and refuse what is marked an error.

Checks, in the order shown:

1. charges (preview charges refused), and the charge set of fitted terms against the system's (a warning when they
   differ; user decision 2026-11-25);
2. the exchange templates, for a protocol with an exchange-on job;
3. the temperature gate (Tg from the project's Tg scan, else a reference value with its source; Tg + 50 K);
4. replica networks (each replica its own network, built before the protocol; user, 2026-11-23);
5. the feasibility check (ADR-0028 §4): the expected signal against its SE for this box, run length and replica
   count, with the state of the system's noise pilot;
6. the smoke test (mandatory; an explicit skip is recorded);
7. the cost from measured speeds, the core count, and what is left of the allocation (with a cluster and account).
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path

from . import export as ex
from . import references as refs


@dataclass
class Check:
    name: str
    level: str                 # ok | info | warning | error
    text: str

    def to_dict(self) -> dict:
        return asdict(self)


def tg_source(project) -> tuple[float, str] | None:
    """The Tg for the temperature gate: the newest Tg scan of the project (bilinear mean), else the project's reference
    value with its source; None when neither exists."""
    for g in project.groups():
        s = g.get("summary") or {}
        if g.get("property") == "tg_scan" and (s.get("bilinear") or {}).get("Tg_mean") is not None:
            return float(s["bilinear"]["Tg_mean"]), (f"Tg scan {g['id']} (bilinear, {s.get('jobs_completed', '?')} "
                                                      f"replicas, {s.get('cooling_rate_K_per_ns', '?')} K/ns)")
    r = refs.get(project, "tg")
    if r:
        return float(r["Tg_K"]), str(r["source"])
    return None


def yield_source(project) -> tuple[float, str] | None:
    """The yield stress for the creep protocol's stress fractions (ADR-0040): the newest tensile test of the project
    with a yield (the mean over its networks), else the project's reference value with its source; None otherwise."""
    for g in project.groups():
        s = g.get("summary") or {}
        if g.get("property") == "tensile" and s.get("yield_MPa"):
            return float(s["yield_MPa"][0]), (f"tensile test {g['id']} ({s.get('yield_found', '?')} of "
                                              f"{s.get('n', '?')} networks, {float(s.get('rate_per_s', 0)):.2g} /s, "
                                              f"{float(s.get('T', 0)):g} K)")
    r = refs.get(project, "yield_stress")
    if r:
        return float(r["yield_MPa"]), str(r["source"]) + (f", {float(r['strain_rate_per_s']):.2g} /s"
                                                          if r.get("strain_rate_per_s") else "")
    return None


def preflight(project, proto, values: dict, settings, ctx: dict, replicas: list[dict], edited: dict | None = None,
              smoke: dict | None = None, skip_smoke: str | None = None, profile=None, account: str = "",
              exchange_error: str | None = None, networked: bool = True) -> dict:
    """``replicas``: ``networks.replicas`` (per replica its files or None). ``smoke``: {job name: record} of smoke
    tests run on the Protocol page. ``networked``: the system is a crosslinked network, so each replica needs its own
    network. Returns ``{"checks", "jobs", "cost", "ready", "tg"}``; ``ready`` is False while
    any check is an error."""
    values = proto.values(**values)
    checks: list[Check] = []
    first = replicas[0]["files"] if replicas and replicas[0]["files"] else None
    if first is None:
        checks.append(Check("System", "error", "no system: build or open one on the Build page"))
        return {"checks": [c.to_dict() for c in checks], "jobs": [], "cost": None, "ready": False, "tg": None}
    try:
        method = ex.check_charges(Path(first[settings.params_file]))
        checks.append(Check("Charges", "ok", f"{method or 'not recorded'}"))
    except ex.ExportRefused as e:
        checks.append(Check("Charges", "error", str(e)))
    from ..ff.lammps_params import params_fit_checks
    for lvl, text in params_fit_checks(Path(first[settings.params_file]).read_text(encoding="utf-8", errors="replace")):
        checks.append(Check("Fitted terms", "warning" if lvl == "warning" else "info", text))
    jobs = []
    values = ex.with_tg(proto, values, tg_source(project))
    values = ex.with_yield(proto, values, yield_source(project))
    try:
        srec = ex.check_stresses(proto, values)
        if srec is not None:
            checks.append(Check("Stresses", "warning" if srec["above_yield"] else "ok", srec["text"]))
    except ex.ExportRefused as e:
        checks.append(Check("Stresses", "error", str(e)))
    try:
        jobs = ex.replica_jobs(proto, settings, ctx, values, int(values["seed"]), edited)
        if proto.uses_exchange(values):
            sc = (ctx.get("exchange") or {}).get("site_check")
            if sc and not sc["with_site"]:
                checks.append(Check("Exchange", "error",
                                    f"none of the {sc['templates']} exchange templates has a site in this network: "
                                    "their model compounds do not look like the network out to 3 bonds, so no exchange "
                                    "can happen. Use model compounds that match the monomers (for example the acyl "
                                    "chain of a transesterification recipe)"))
            else:
                n = f"; {len(sc['with_site'])} of {sc['templates']} templates have a site now" if sc else ""
                checks.append(Check("Exchange", "ok", "the recipe's exchange reactions run in the exchange holds" + n))
    except KeyError as e:
        what = "Exchange" if proto.uses_exchange(values) else "Settings"
        checks.append(Check(what, "error", (exchange_error if what == "Exchange" else None) or str(e).strip("'\"")))
    tg = tg_source(project)
    try:
        rec = ex.check_tg(proto, values, tg, confirm=True)
        if rec is not None:
            if rec["confirmed_below"] and rec.get("text"):
                checks.append(Check("Temperature", "warning", rec["text"] + ". You will be asked to confirm."))
            elif not rec["confirmed_below"] and rec.get("text"):
                checks.append(Check("Temperature", "ok", rec["text"]))
            elif rec["confirmed_below"]:
                checks.append(Check("Temperature", "warning",
                                    f"{rec['T']:g} K is less than Tg + {rec['margin']:g} K = {rec['Tg'] + rec['margin']:g} K "
                                    f"(Tg {rec['Tg']:.0f} K, {rec['Tg_source']}). The network may still be a glass on "
                                    "the simulation's time scale; you will be asked to confirm."))
            else:
                checks.append(Check("Temperature", "ok", f"{rec['T']:g} K is at least Tg + {rec['margin']:g} K "
                                                         f"(Tg {rec['Tg']:.0f} K, {rec['Tg_source']})"))
    except ex.ExportRefused as e:
        checks.append(Check("Temperature", "error", str(e)))
    n = len(replicas)
    ready = [r for r in replicas if r["files"]]
    if not networked:
        own = [r["k"] for r in replicas if r["k"] > 1 and r.get("source") not in (None, "the project's box")]
        checks.append(Check("Replicas", "ok", f"{n} replica(s) of the same system, each with its own velocity seed"
                            + (f"; replica(s) {', '.join(map(str, own))} start from their own equilibrated state"
                               if own else "")))
    elif n > 1:
        missing = [r for r in replicas if not r["files"]]
        if missing:
            pend = [f"{r['k']} (cure bundle {r['pending']} exported)" for r in missing if r.get("pending")]
            checks.append(Check("Replica networks", "error",
                                f"{len(ready)} of {n} ready; build the others here or as cure bundles"
                                + (f"; waiting for {', '.join(pend)}" if pend else "")))
        else:
            checks.append(Check("Replica networks", "ok", f"{n} of {n} ready, each replica its own network"))
    feas = None
    try:
        feas = ex.feasibility_for(project, proto, values, settings, first, n, run_pilot=False)
    except Exception as e:                       # the check reports; it never stops the preflight
        checks.append(Check("Feasibility", "warning", f"the feasibility check failed: {type(e).__name__}: {e}"))
    if feas is not None:
        lvl = {"ok": "ok", "info": "info", "warning": "warning", "confirm": "warning"}[feas["level"]]
        checks.append(Check("Feasibility", lvl, feas["text"] + (" You will be asked to confirm the export."
                                                                if feas["level"] == "confirm" else "")))
    smoke = smoke or {}
    if skip_smoke is not None:
        checks.append(Check("Smoke test", "warning" if skip_smoke.strip() else "error",
                            f"skipped: {skip_smoke}" if skip_smoke.strip() else "a skip needs a reason"))
    elif jobs:
        state = []
        level = "ok"
        for j in jobs:
            r = smoke.get(j.name)
            if r and r.get("sha") == ex.script_sha(j.script()) and r.get("passed"):
                state.append(f"{j.name} passed ({r['wall_s']:.0f} s, LAMMPS {r['lammps']})")
            elif r and r.get("sha") == ex.script_sha(j.script()):
                state.append(f"{j.name} FAILED: {r.get('error', '')}")
                level = "error"
            else:
                state.append(f"{j.name} not run" + (" since the script changed" if r else ""))
                level = "info" if level == "ok" else level
        checks.append(Check("Smoke test", level, "; ".join(state)
                            + ("" if level == "ok" else ". It runs before every run or export.")))
    cost = None
    if profile is not None and jobs:
        from ..remote import allocations
        from ..remote import speeds as sp
        try:
            atoms = sp.atoms_in_data(first[settings.data_file])
            per = [ex.cost(profile.alias, j, atoms) for j in jobs]
            total = sum(c["su"] for c in per) * n
            cost = {"atoms": atoms, "jobs": per, "replicas": n, "SU_total": total}
            text = "; ".join(f"{c['job']} {c['su']:.1f} SUs on {c['cores']} cores, wall {c['walltime_min']} min"
                             for c in per) + f"; {n} replica(s): {total:.1f} SUs"
            level = "ok"
            if account:
                a = allocations.summary(account)
                if a is not None:
                    cost["allocation"] = a
                    left = a["left"] - total
                    text += f". {account}: {a['left']:.0f} SUs left, {left:.0f} after this export"
                    level = "ok" if left >= 0 else "error"
                else:
                    text += f". No balance recorded for {account}"
            else:
                level = "warning"
                text += ". Name the allocation to charge"
            checks.append(Check("Cost", level, text))
        except ex.NeedPilot as e:
            checks.append(Check("Cost", "warning", str(e)))
            cost = {"need_pilot": e.missing}
    return {"checks": [c.to_dict() for c in checks], "jobs": [j.name for j in jobs], "cost": cost,
            "ready": not any(c.level == "error" for c in checks), "tg": tg, "feasibility": feas}
