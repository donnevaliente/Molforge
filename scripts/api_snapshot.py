"""The surface of ``molforge.api``, recorded (roadmap 6.7, ADR-0036).

    python scripts/api_snapshot.py            write docs/api/surface_v1.json from the running code
    python scripts/api_snapshot.py --check    print what differs from the recorded file (exit 1 if anything)
    python scripts/api_snapshot.py --major    write it even though promised members went (MolForge 2.0 only)

The surface is every name ``molforge.api`` exports and, for each class, its public members: methods and functions
with their signatures, properties, dataclass fields and the attributes ``__init__`` sets, and class attributes with
their type; each class lists which members are promised (``core.plugins.contract``). The console's promised ``mf``
members are recorded too. ``tests/test_api_surface.py`` fails when the running code differs from the recorded file,
so a change to what plugins can reach is made on purpose: rerun this script and name the change in the CHANGELOG.

Once the API is stable (``API_STATUS``, from MolForge 1.0.0), the script refuses to record a promised member removed
or changed incompatibly (ADR-0036): deprecate it instead. An addition, or a new optional keyword argument, is
recorded; raise ``API_VERSION``'s minor number with it.
"""
from __future__ import annotations

import argparse
import ast
import dataclasses
import inspect
import json
import sys
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT / "docs" / "api" / "surface_v1.json"


def _sig(obj) -> str:
    try:
        return str(inspect.signature(obj))
    except (TypeError, ValueError):
        return "(…)"


def _init_attributes(cls) -> list[str]:
    """Public attributes ``__init__`` assigns on ``self`` (a class that is not a dataclass keeps its state there)."""
    init = cls.__dict__.get("__init__")
    if init is None or not inspect.isfunction(init):
        return []
    try:
        tree = ast.parse(textwrap.dedent(inspect.getsource(init)))
    except (OSError, TypeError, SyntaxError):
        return []
    out = set()
    for n in ast.walk(tree):
        targets = n.targets if isinstance(n, ast.Assign) else [n.target] if isinstance(n, ast.AnnAssign) else []
        for t in targets:
            if (isinstance(t, ast.Attribute) and isinstance(t.value, ast.Name) and t.value.id == "self"
                    and not t.attr.startswith("_")):
                out.add(t.attr)
    return sorted(out)


def _class_surface(cls) -> dict:
    members: dict[str, str] = {}
    fields = {f.name for f in dataclasses.fields(cls)} if dataclasses.is_dataclass(cls) else set()
    for name in fields:
        if not name.startswith("_"):
            members[name] = "field"
    for name in _init_attributes(cls):
        members.setdefault(name, "attribute")
    for name in dir(cls):
        if name.startswith("_") or name in members:
            continue
        raw = inspect.getattr_static(cls, name)
        if any(b.__module__ == "builtins" and inspect.getattr_static(b, name, None) is raw for b in cls.__mro__[1:]):
            continue                                    # Python's own (an exception's args), not MolForge's to promise
        if isinstance(raw, property):
            members[name] = "property"
        elif isinstance(raw, classmethod | staticmethod):
            members[name] = f"{type(raw).__name__} {_sig(getattr(cls, name))}"
        elif inspect.isfunction(raw):
            members[name] = f"method {_sig(raw)}"
        elif inspect.isclass(raw):
            members[name] = "class"
        else:
            members[name] = f"attribute: {type(raw).__name__}"
    bases = [b.__name__ for b in cls.__mro__[1:] if b is not object]
    return {"kind": "exception" if issubclass(cls, BaseException) else "class", "bases": bases,
            "init": _sig(cls), "members": dict(sorted(members.items()))}


def _console_surface() -> dict:
    """The console's promised ``mf`` members (ADR-0036 §4); empty where Qt cannot be imported."""
    from molforge.core.plugins.contract import CONSOLE_PROMISED
    try:
        from molforge.gui.console import ConsoleSession
    except Exception:
        return {}
    out = {}
    for name in CONSOLE_PROMISED:
        raw = inspect.getattr_static(ConsoleSession, name, None)
        out[name] = ("missing" if raw is None else "property" if isinstance(raw, property)
                     else f"method {_sig(raw)}" if inspect.isfunction(raw) else f"attribute: {type(raw).__name__}")
    return out


def surface() -> dict:
    import molforge.api as api
    from molforge.core.plugins.contract import promised
    out = {}
    for name in sorted(api.__all__):
        obj = getattr(api, name)
        if inspect.isclass(obj):
            out[name] = _class_surface(obj)
            out[name]["promised"] = sorted(m for m in out[name]["members"] if promised(name, m))
        elif inspect.isfunction(obj):
            out[name] = {"kind": "function", "signature": _sig(obj)}
        else:
            out[name] = {"kind": "value", "type": type(obj).__name__}
    return {"api_version": api.API_VERSION, "api_status": api.API_STATUS, "names": out,
            "console": _console_surface()}


def _params(sig: str):
    """``(parameters, return annotation)`` of a recorded signature, or None when it cannot be read back."""
    s = sig.split(" ", 1)[1] if sig.split(" ", 1)[0] in ("method", "classmethod", "staticmethod") else sig
    try:
        fn = ast.parse(f"def f{s.split(' -> ')[0]}: pass").body[0]
    except SyntaxError:
        return None
    a = fn.args
    pos = a.posonlyargs + a.args
    defaults = [None] * (len(pos) - len(a.defaults)) + list(a.defaults)
    params = [(x.arg, "pos", d is not None) for x, d in zip(pos, defaults, strict=True)]
    params += [(x.arg, "kw", d is not None) for x, d in zip(a.kwonlyargs, a.kw_defaults, strict=True)]
    params += [(a.vararg.arg, "*", True)] if a.vararg else []
    params += [(a.kwarg.arg, "**", True)] if a.kwarg else []
    return params, (s.split(" -> ", 1)[1] if " -> " in s else "")


def compatible(old: str, new: str) -> bool:
    """Whether a promised member's new entry keeps the old one working (ADR-0036 §1): the same kind; a callable keeps
    every parameter in place and its return annotation, and any new parameter has a default."""
    if old == new:
        return True
    if old.split(" ", 1)[0] != new.split(" ", 1)[0] or " " not in old:
        return False
    po, pn = _params(old), _params(new)
    if po is None or pn is None or po[1] != pn[1]:
        return False
    (o, _), (n, _) = po, pn
    names = [x[0] for x in n]
    for k, (name, kind, has_default) in enumerate(o):
        if name not in names:
            return False
        j = names.index(name)
        if n[j][1] != kind or (kind == "pos" and j != k) or (has_default and not n[j][2]):
            return False
    return all(x[2] for x in n if x[0] not in {y[0] for y in o})


def broken_promises(recorded: dict, live: dict) -> list[str]:
    """Promised names and members (and the console's) removed or changed incompatibly since the record."""
    out = []
    old, new = recorded.get("names", {}), live["names"]
    for name, a in old.items():
        b = new.get(name)
        if b is None:
            out.append(f"{name} removed")
            continue
        for m in a.get("promised", []):
            was, now = a["members"].get(m), b.get("members", {}).get(m)
            if now is None:
                out.append(f"{name}.{m} removed")
            elif not compatible(was, now):
                out.append(f"{name}.{m}: {was} -> {now}")
        if a.get("signature") and not compatible(a["signature"], b.get("signature", "")):
            out.append(f"{name}: {a['signature']} -> {b.get('signature')}")
    for m, was in recorded.get("console", {}).items():
        now = live.get("console", {}).get(m)
        if live.get("console") and (now in (None, "missing") or not compatible(was, now)):
            out.append(f"mf.{m}: {was} -> {now}")
    return out


def diff(recorded: dict, live: dict) -> list[str]:
    """Each difference as a line: ``removed``, ``changed`` or ``added``, name by name and member by member; a
    promised member is marked ``[promised]``."""
    lines = []
    for key in ("api_version", "api_status"):
        if recorded.get(key) != live.get(key):
            lines.append(f"changed  {key.upper()}: {recorded.get(key)} -> {live.get(key)}")
    old, new = recorded.get("names", {}), live["names"]
    for name in sorted(set(old) | set(new)):
        a, b = old.get(name), new.get(name)
        if a is None:
            lines.append(f"added    {name}")
            continue
        if b is None:
            lines.append(f"removed  {name}")
            continue
        for key in ("kind", "signature", "init", "bases", "type"):
            if a.get(key) != b.get(key):
                lines.append(f"changed  {name} {key}: {a.get(key)} -> {b.get(key)}")
        ma, mb = a.get("members", {}), b.get("members", {})
        for m in sorted(set(ma) | set(mb)):
            tag = " [promised]" if m in a.get("promised", []) or m in b.get("promised", []) else ""
            if m not in mb:
                lines.append(f"removed  {name}.{m}{tag}")
            elif m not in ma:
                lines.append(f"added    {name}.{m}{tag}: {mb[m]}")
            elif ma[m] != mb[m]:
                lines.append(f"changed  {name}.{m}{tag}: {ma[m]} -> {mb[m]}")
        if sorted(a.get("promised", [])) != sorted(b.get("promised", [])):
            lines.append(f"changed  {name} promised: {a.get('promised', [])} -> {b.get('promised', [])}")
    ca, cb = recorded.get("console", {}), live.get("console", {})
    if cb:                                      # not where Qt cannot be imported
        for m in sorted(set(ca) | set(cb)):
            if ca.get(m) != cb.get(m):
                lines.append(f"changed  mf.{m} [promised]: {ca.get(m)} -> {cb.get(m)}")
    return lines


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="compare with the recorded file instead of writing it")
    ap.add_argument("--major", action="store_true", help="record removed promises anyway (MolForge 2.0 only)")
    a = ap.parse_args()
    sys.path.insert(0, str(ROOT / "src"))
    live = surface()
    recorded = json.loads(RECORD.read_text(encoding="utf-8")) if RECORD.exists() else None
    if a.check:
        lines = diff(recorded or {}, live)
        print("\n".join(lines) or "no difference")
        return 1 if lines else 0
    broken = broken_promises(recorded, live) if recorded else []
    if broken and live["api_status"] == "stable" and not a.major:
        print("Refused: plugin API v1 is stable, and these promised members were removed or changed incompatibly "
              "(ADR-0036). Deprecate them instead (core.plugins.deprecated), or record with --major for 2.0:")
        print("\n".join("  " + b for b in broken))
        return 2
    if not live["console"]:
        print("the console (Qt) cannot be imported here: its promised members are kept as recorded")
        live["console"] = (recorded or {}).get("console", {})
    RECORD.write_text(json.dumps(live, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    n = sum(len(v.get("members", {})) for v in live["names"].values())
    shown = RECORD.relative_to(ROOT) if RECORD.is_relative_to(ROOT) else RECORD
    print(f"wrote {shown}: {len(live['names'])} names, {n} class members")
    return 0


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))
    from molforge.core.home import isolate
    isolate()   # its own MolForge home, never the user's (core.home); not in main(), which the tests call
    raise SystemExit(main())
