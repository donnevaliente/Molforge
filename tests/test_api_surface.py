"""What a plugin can reach is changed only on purpose (roadmap 6.7, ADR-0036): the running ``molforge.api`` must match
the recorded surface, ``docs/api/surface_v1.json``. After a deliberate change, rerun ``python scripts/api_snapshot.py``
and name the change in the CHANGELOG."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("api_snapshot", ROOT / "scripts" / "api_snapshot.py")
snap = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(snap)


def test_the_api_matches_its_recorded_surface():
    recorded = json.loads(snap.RECORD.read_text(encoding="utf-8"))
    lines = snap.diff(recorded, snap.surface())
    assert not lines, ("molforge.api differs from docs/api/surface_v1.json. If the change is meant, run "
                       "`python scripts/api_snapshot.py` and name it in the CHANGELOG:\n" + "\n".join(lines))


def test_the_diff_names_removals_changes_and_additions():
    old = {"api_version": "1.0", "names": {
        "Stage": {"kind": "class", "bases": [], "init": "()", "members": {"body": "method (self, ctx)", "id": "field"}},
        "walltime": {"kind": "function", "signature": "(minutes)"}}}
    new = {"api_version": "1.1", "names": {
        "Stage": {"kind": "class", "bases": [], "init": "()",
                  "members": {"body": "method (self, ctx, extra)", "title": "attribute: str"}},
        "Frame": {"kind": "class", "bases": [], "init": "()", "members": {}}}}
    lines = snap.diff(old, new)
    assert "changed  API_VERSION: 1.0 -> 1.1" in lines
    assert "removed  walltime" in lines and "added    Frame" in lines
    assert "removed  Stage.id" in lines and "added    Stage.title: attribute: str" in lines
    assert "changed  Stage.body: method (self, ctx) -> method (self, ctx, extra)" in lines
    assert snap.diff(old, old) == []


def test_python_s_own_members_are_not_part_of_the_surface():
    s = snap.surface()["names"]
    assert s["PluginError"]["kind"] == "exception" and "args" not in s["PluginError"]["members"]
    assert "body" in s["Stage"]["members"] and "positions" in s["System"]["members"]   # set in __init__
