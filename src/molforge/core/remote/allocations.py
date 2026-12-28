"""A ledger of the SUs MolForge's bundles charge to each allocation (user request 2026-11-22).

MolForge never connects to a cluster for bundles, so it cannot read a balance. The user gives one (``set_balance``,
with the date it was read); every bundle exported with an account and a projection is recorded (``record``); when its
results come back the actual use replaces the projection (``set_actual``). ``summary`` gives the running total that
each bundle's README shows. Allocations are often shared by a group: other members' use is not seen, which the README
says.

Stored in ``~/.molforge/allocations.json`` (``MOLFORGE_HOME`` overrides), next to the cluster profiles.
"""
from __future__ import annotations

import datetime as _dt
import json
from pathlib import Path

from ..io import atomic
from .profile import molforge_home


def _path() -> Path:
    return molforge_home() / "allocations.json"


def load() -> dict:
    p = _path()
    if p.exists():
        try:
            return json.loads(p.read_text(encoding="utf-8"))
        except json.JSONDecodeError as e:          # never replaced by an empty ledger: it holds the charges so far
            raise ValueError(f"the allocation ledger {p} is damaged ({e}); repair it, or move it away to start a new "
                             "one") from e
    return {"allocations": {}, "charges": []}


def _save(d: dict) -> None:
    p = _path()
    p.parent.mkdir(parents=True, exist_ok=True)
    atomic.write_text(p, json.dumps(d, indent=1))


def _now() -> str:
    return _dt.datetime.now().replace(microsecond=0).isoformat()


def set_balance(name: str, balance: float, as_of: str | None = None, expires: str | None = None,
                shared: bool = True) -> None:
    """The balance the user read, and when (an ISO date or date and time; default now). Charges recorded at or after
    ``as_of`` count against it; earlier ones are taken to be in it already. Give the time when bundles were recorded
    on the same day: a date alone counts every charge of that day (2026-12-27: a job charged that morning was
    counted twice against a balance read in the afternoon)."""
    as_of = as_of or _now()
    d = load()
    d["allocations"][name] = {"balance": float(balance), "as_of": as_of, "expires": expires, "shared": shared}
    _save(d)


def record(job: str, allocation: str, projected: float, what: str = "", date: str | None = None) -> None:
    """A bundle charged to ``allocation`` with its projected SUs (replaces an earlier record of the same job)."""
    d = load()
    d["charges"] = [c for c in d["charges"] if c["job"] != job]
    d["charges"].append({"job": job, "allocation": allocation, "projected": float(projected), "actual": None,
                         "what": what, "date": date or _now()})
    _save(d)


def withdraw(job: str) -> dict | None:
    """Take a bundle that was exported but will not be submitted off the ledger; returns its record, or None when the
    job was never recorded. A bundle with actual SUs (it ran) is refused: its use is real."""
    d = load()
    hit = next((c for c in d["charges"] if c["job"] == job), None)
    if hit is None:
        return None
    if hit["actual"] is not None:
        raise ValueError(f"job {job} already has {hit['actual']:g} SUs used: it ran, so it stays on the ledger")
    d["charges"] = [c for c in d["charges"] if c["job"] != job]
    _save(d)
    return hit


def set_actual(job: str, su: float) -> None:
    d = load()
    for c in d["charges"]:
        if c["job"] == job:
            c["actual"] = float(su)
    _save(d)


def summary(name: str) -> dict | None:
    """Balance as given, SUs committed by MolForge bundles recorded since it was read (actual where known, else
    projected), and what is left. None when no balance was given for ``name``. Dates and times compare as ISO
    strings, so an older record with a date only sorts before a balance read later that day."""
    d = load()
    a = d["allocations"].get(name)
    if a is None:
        return None
    rows = [c for c in d["charges"] if c["allocation"] == name and c["date"] >= a["as_of"]]
    used = sum(c["actual"] if c["actual"] is not None else c["projected"] for c in rows)
    return {**a, "name": name, "committed": used, "left": a["balance"] - used, "bundles": len(rows),
            "projected_only": sum(1 for c in rows if c["actual"] is None)}


def readme_line(name: str) -> str:
    s = summary(name)
    if s is None:
        return f"Ledger:     no balance recorded for {name}; MolForge cannot see it (run your site's balance command)."
    shared = " Shared allocation: other members' use is not counted." if s["shared"] else ""
    return (f"Ledger:     {name}: {s['balance']:,.2f} SUs on {s['as_of'].replace('T', ' ')[:16]} (as you gave it); MolForge bundles since "
            f"then, this one included: {s['committed']:,.1f} SUs ({s['bundles']} bundles, {s['projected_only']} "
            f"still projected); about {s['left']:,.1f} SUs left.{shared}")
