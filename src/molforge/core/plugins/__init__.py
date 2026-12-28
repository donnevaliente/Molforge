"""Plugins (ADR-0012, ADR-0027): discovery, the user's approval, loading with failure isolation, and registration.

Kinds and their entry-point groups (plugin API v1, provisional during 0.x):

======================  ==========================  ====================================================
group                   kind                        a plugin class derives from (``molforge.api``)
======================  ==========================  ====================================================
``molforge.forcefields`` force fields              ``ForceFieldPlugin`` (ADR-0022)
``molforge.stages``      protocol stages            ``Stage``
``molforge.modifiers``   analysis modifiers         ``Modifier``
``molforge.io``          readers and writers        ``StructureReader``, ``StructureWriter``, ``TrajectoryReader``
``molforge.backends``    job schedulers             ``Backend``
======================  ==========================  ====================================================

A **source** is one entry point of an installed distribution, or one ``*.py`` file in the drop-in folder that lists
its classes in ``PLUGINS``. Sources are listed **without importing them**, because importing runs their code: a new
source starts **disabled**, and runs only after the user enables it (Window › Plugins, or ``molforge plugins
enable``), having seen its name and path. The approval is tied to the source's fingerprint (the drop-in file's
SHA-256, or the distribution's name and version), so a changed source is disabled again until it is approved again.

A source that fails to import, or a class that fails its checks, is reported and left out; it never stops MolForge
or the other plugins. The built-in force fields, stages, modifiers, formats and schedulers are registered through
the same functions, without an approval.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import re
import sys
import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path

API_VERSION = "1.0"
API_STATUS = "provisional"          # until 1.0.0 (user, 2026-11-27): it may still change
API_LABEL = f"v{API_VERSION.split('.')[0]} (provisional)"

GROUPS = {"forcefields": "molforge.forcefields", "stages": "molforge.stages", "modifiers": "molforge.modifiers",
          "io": "molforge.io", "backends": "molforge.backends"}
KIND_TITLES = {"forcefields": "Force field", "stages": "Protocol stage", "modifiers": "Analysis modifier",
               "io": "Reader / writer", "backends": "Job scheduler"}


class PluginError(ValueError):
    """A plugin class that cannot be registered: the message says why."""


class MolForgeDeprecationWarning(DeprecationWarning):
    """A promised member of plugin API v1 that is deprecated (ADR-0036 §3): it keeps working until MolForge 2.0. The
    message names the replacement. MolForge shows it once per plugin, on the plugin's row in Window › Plugins and in
    ``molforge plugins list``, and once per console session for the console's ``mf``."""


# shown once per place it comes from, wherever that is (Python hides a DeprecationWarning outside __main__)
warnings.filterwarnings("default", category=MolForgeDeprecationWarning)


@dataclass
class Registered:
    """One class a source added."""
    kind: str
    id: str
    title: str


@dataclass
class Source:
    key: str                         # "entry:<group>:<name>" or "file:<path>"
    name: str
    kind: str                        # "entry point" | "drop-in file"
    path: str                        # where its code is, as far as can be told without importing it
    fingerprint: str                 # file sha256, or "<distribution>==<version>"
    group: str = ""                  # the entry-point group (entry points only)
    target: str = ""                 # "module:attribute" (entry points only)
    distribution: str = ""
    version: str = ""
    status: str = "new"              # new | changed | disabled | enabled | failed
    error: str = ""
    registered: list[Registered] = field(default_factory=list)
    deprecations: dict[str, str] = field(default_factory=dict)   # what it uses -> the message (ADR-0036 §3)

    @property
    def needs_decision(self) -> bool:
        return self.status in ("new", "changed")

    def summary(self) -> str:
        what = ", ".join(f"{KIND_TITLES.get(r.kind, r.kind)} {r.title}" for r in self.registered)
        return f"{self.name} ({self.path})" + (f": {what}" if what else "")


@dataclass
class Problem:
    origin: str
    message: str


# --------------------------------------------------------------------------- where things are
def drop_in_folder() -> Path:
    from ..remote.profile import molforge_home
    return Path(os.environ.get("MOLFORGE_PLUGIN_DIR") or molforge_home() / "plugins")


def approvals_file() -> Path:
    from ..remote.profile import molforge_home
    return molforge_home() / "plugins.json"


def _read_approvals() -> dict:
    try:
        return json.loads(approvals_file().read_text(encoding="utf-8")).get("sources", {})
    except (OSError, ValueError):
        return {}


def _write_approvals(d: dict) -> None:
    p = approvals_file()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps({"sources": d}, indent=1, sort_keys=True), encoding="utf-8")
    os.replace(tmp, p)


# --------------------------------------------------------------------------- discovery (imports nothing)
def _entry_point_path(ep) -> str:
    module = ep.value.split(":")[0].strip()
    dist = getattr(ep, "dist", None)
    if dist is not None:
        rel = module.replace(".", "/")
        for cand in (rel + ".py", rel + "/__init__.py"):
            try:
                p = Path(dist.locate_file(cand))
                if p.is_file():
                    return str(p)
            except Exception:
                pass
        try:
            return f"module {module} of {dist.metadata['Name']} {dist.version} ({dist.locate_file('')})"
        except Exception:
            pass
    return f"module {module}"


def discover() -> list[Source]:
    """Every third-party source, with its status from the approvals file. Imports no plugin code."""
    from importlib.metadata import entry_points
    approved = _read_approvals()
    out: list[Source] = []
    for kind, group in GROUPS.items():
        try:
            eps = list(entry_points(group=group))
        except Exception:
            eps = []
        for ep in eps:
            dist = getattr(ep, "dist", None)
            dname = (dist.metadata["Name"] if dist is not None else "") or ""
            if dname.lower() == "molforge":
                continue                                    # MolForge's own: built in
            ver = dist.version if dist is not None else ""
            out.append(Source(key=f"entry:{group}:{ep.name}", name=ep.name, kind="entry point",
                              path=_entry_point_path(ep), fingerprint=f"{dname}=={ver}", group=group,
                              target=ep.value, distribution=dname, version=ver))
    folder = drop_in_folder()
    if folder.is_dir():
        for f in sorted(folder.glob("*.py")):
            try:
                digest = hashlib.sha256(f.read_bytes()).hexdigest()
            except OSError as e:
                out.append(Source(key=f"file:{f.resolve()}", name=f.stem, kind="drop-in file", path=str(f.resolve()),
                                  fingerprint="", status="failed", error=f"cannot be read: {e}"))
                continue
            out.append(Source(key=f"file:{f.resolve()}", name=f.stem, kind="drop-in file", path=str(f.resolve()),
                              fingerprint=f"sha256:{digest}"))
    for s in out:
        if s.status == "failed":
            continue
        rec = approved.get(s.key)
        if rec is None:
            s.status = "new"
        elif rec.get("fingerprint") != s.fingerprint:
            s.status = "changed"
        else:
            s.status = "enabled" if rec.get("enabled") else "disabled"
            s.deprecations = dict(rec.get("deprecations") or {})
    return out


# --------------------------------------------------------------------------- registration of one class
def api_compatible(declared, api: str | None = None) -> bool:
    """Whether a plugin's ``molforge_api`` fits this MolForge's plugin API (``api``: another version, for tests).

    ``declared`` is a version or a specifier. A version ``"1.N"`` means ``">=1.N,<2"`` (ADR-0036 §2): the plugin may
    use what API 1.N added, so it needs at least 1.N, and 2.0 may remove what 1.x deprecated. A specifier
    (``">=1,<2"``) is read as written."""
    api = api or API_VERSION
    d = str(declared).strip()
    m = re.fullmatch(r"(\d+)(?:\.(\d+))?(?:\.\d+)*", d)
    if m:
        a_major, a_minor = (int(x) for x in (api.split(".") + ["0"])[:2])
        return int(m.group(1)) == a_major and int(m.group(2) or 0) <= a_minor
    if re.match(r"^\d", d):
        return False
    from packaging.specifiers import InvalidSpecifier, SpecifierSet
    try:
        return SpecifierSet(d).contains(api, prereleases=True)
    except InvalidSpecifier:
        return False


# --------------------------------------------------------------------------- deprecation (ADR-0036 §3)
DEPRECATED_HOOKS: dict[tuple[str, str], tuple[str, str]] = {}
"""Base-class hooks of API v1 that are deprecated: ``{(base class name, hook): (since, use instead)}``. A plugin that
overrides one is told when it loads (MolForge never calls into its override to notice). None yet."""

_module_sources: dict[str, str] = {}      # a loaded plugin's top-level module -> its source key
_console_seen: set[str] = set()
CONSOLE = "console"


def deprecation_message(what: str, since: str, use: str) -> str:
    return f"{what} is deprecated since plugin API {since} and is removed in MolForge 2.0: use {use} instead"


def deprecated(what: str, since: str, use: str, origin: str | None = None, stacklevel: int = 2) -> None:
    """Called by a deprecated promised member (or ``deprecated_member``): warn once for the plugin that called it,
    and record it on that plugin's source (Window › Plugins, ``molforge plugins list``). ``origin`` ``"console"``
    is the console's ``mf``: warned once per session, in the console. A call from MolForge's own code is warned
    once, unattributed."""
    msg = deprecation_message(what, since, use)
    key = origin or _calling_source(stacklevel + 1)
    if key == CONSOLE or key is None:
        tag = f"{key}:{what}"
        if tag in _console_seen:
            return
        _console_seen.add(tag)
    elif not _record(key, what, msg):
        return
    warnings.warn(msg, MolForgeDeprecationWarning, stacklevel=stacklevel + 1)


def deprecated_member(since: str, use: str, origin: str | None = None, what: str | None = None):
    """Decorator for a deprecated promised method or function: it keeps working and calls ``deprecated``. ``what``:
    the name a plugin knows it by (``"Frame.tables"``; default: its qualified name)."""
    def wrap(fn):
        import functools
        name = what or getattr(fn, "__qualname__", getattr(fn, "__name__", str(fn)))

        @functools.wraps(fn)
        def inner(*a, **k):
            deprecated(name, since, use, origin, stacklevel=2)       # the warning points at the caller's line
            return fn(*a, **k)
        inner.__deprecated__ = (since, use)
        return inner
    return wrap


def _calling_source(depth: int) -> str | None:
    """The source key of the nearest plugin module on the call stack, or None."""
    f = sys._getframe(depth)
    while f is not None:
        mod = (f.f_globals.get("__name__") or "").split(".")[0]
        if mod in _module_sources:
            return _module_sources[mod]
        f = f.f_back
    return None


def _record(key: str, what: str, msg: str) -> bool:
    """Record a deprecation on a source (once): on the loaded source, and in the approvals file with the source's
    fingerprint, so ``molforge plugins list`` and the next start show it until the plugin changes."""
    src = next((s for s in _sources if s.key == key), None)
    if src is None or what in src.deprecations:
        return False
    src.deprecations[what] = msg
    d = _read_approvals()
    rec = d.get(key)
    if rec is not None and rec.get("fingerprint") == src.fingerprint:
        rec["deprecations"] = dict(src.deprecations)
        _write_approvals(d)
    return True


def _hook_deprecations(cls) -> list[tuple[str, str]]:
    """``(what, message)`` for each deprecated base-class hook ``cls`` overrides."""
    out = []
    for (base, hook), (since, use) in DEPRECATED_HOOKS.items():
        for c in cls.__mro__:
            if c.__name__ == base and c.__module__.startswith("molforge."):
                break
            if hook in vars(c):
                out.append((f"{base}.{hook}", deprecation_message(f"{base}.{hook}", since, use)))
                break
    return out


def _declared_api(cls, base) -> str | None:
    """The ``molforge_api`` the class (or a parent below ``base``) declares itself; None if it only inherits the
    base class's."""
    for c in cls.__mro__:
        if c is base:
            return None
        if "molforge_api" in vars(c):
            return vars(c)["molforge_api"]
    return None


def _same(a, b) -> bool:
    """The same class, or the same definition loaded again (a plugin source reloaded)."""
    return a is b or (a.__module__, a.__qualname__) == (b.__module__, b.__qualname__)


def register_class(cls, origin: str = "register()", builtin: bool = False) -> Registered:
    """Check one plugin class and add it to its kind's registry. ``PluginError`` says what is wrong."""
    from ..analysis.pipeline.pipeline import MODIFIERS, Modifier
    from ..ff import plugins as ffp
    from ..ff.plugins.base import ForceFieldPlugin
    from ..io import formats
    from ..protocol.stages import STAGE_TYPES, RawBlock, Stage
    from ..remote import scheduler
    if not isinstance(cls, type):
        raise PluginError(f"{cls!r} is not a class")
    bases = ((ForceFieldPlugin, "forcefields"), (Stage, "stages"), (Modifier, "modifiers"),
             (formats.StructureReader, "io"), (formats.StructureWriter, "io"), (formats.TrajectoryReader, "io"),
             (scheduler.Backend, "backends"))
    base, kind = next(((b, k) for b, k in bases if issubclass(cls, b) and cls is not b), (None, None))
    if base is None:
        raise PluginError(f"{cls.__name__} derives from none of the plugin base classes in molforge.api")
    if not builtin:
        declared = _declared_api(cls, base)
        if declared is None:
            raise PluginError(f"{cls.__name__} does not declare molforge_api (for example molforge_api = \"1.0\")")
        if not api_compatible(declared):
            raise PluginError(f"{cls.__name__} is written for plugin API {declared}; this MolForge has {API_VERSION}")
    if kind == "forcefields":
        n = len(ffp._problems)
        ffp._accept(cls, origin)
        if len(ffp._problems) > n:
            raise PluginError(ffp._problems.pop().message)
        p = ffp._registry[cls().id]
        return Registered(kind, p.id, p.name)
    if kind == "stages":
        k = getattr(cls, "kind", "")
        if not k or k in ("stage", RawBlock.kind) or not re.match(r"^[a-z][a-z0-9_]*$", k):
            raise PluginError(f"{cls.__name__}: kind {k!r} must be a lower-case identifier of its own")
        if k in STAGE_TYPES and not _same(STAGE_TYPES[k], cls):
            raise PluginError(f"{cls.__name__}: a stage of kind {k!r} exists already ({STAGE_TYPES[k].__name__})")
        if cls.body is Stage.body:
            raise PluginError(f"{cls.__name__} does not define body()")
        try:
            cls().body({})                     # the defaults must give a script
        except Exception as e:
            raise PluginError(f"{cls.__name__}: body() fails on its defaults: {type(e).__name__}: {e}") from None
        STAGE_TYPES[k] = cls
        return Registered(kind, k, getattr(cls, "title", k))
    if kind == "modifiers":
        import dataclasses
        if not dataclasses.is_dataclass(cls):
            raise PluginError(f"{cls.__name__} must be a dataclass (its fields are its settings)")
        if cls.__name__ in MODIFIERS and not _same(MODIFIERS[cls.__name__], cls):
            raise PluginError(f"a modifier named {cls.__name__} exists already")
        try:
            cls()
        except Exception as e:
            raise PluginError(f"{cls.__name__}() fails: every setting needs a default ({e})") from None
        MODIFIERS[cls.__name__] = cls
        return Registered(kind, cls.__name__, getattr(cls, "title", cls.__name__))
    if kind == "io":
        r = formats.register(cls)
        return Registered(kind, r, getattr(cls, "description", cls.__name__))
    name = scheduler.register_backend(cls)
    return Registered(kind, name, getattr(cls, "label", name))


# --------------------------------------------------------------------------- loading
_sources: list[Source] = []
_problems: list[Problem] = []
_loaded_keys: set[str] = set()
_loaded = False


def _classes_of(src: Source):
    if src.kind == "entry point":
        from importlib.metadata import entry_points
        ep = next((e for e in entry_points(group=src.group) if e.name == src.name), None)
        if ep is None:
            raise PluginError("the entry point is no longer installed")
        obj = ep.load()
        return list(obj) if isinstance(obj, (list, tuple)) else [obj]
    path = Path(src.path)
    mod_name = "molforge_dropin_" + re.sub(r"\W", "_", path.stem)
    spec = importlib.util.spec_from_file_location(mod_name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod                   # dataclasses look their module up while the file runs
    try:
        spec.loader.exec_module(mod)
    except BaseException:
        sys.modules.pop(mod_name, None)
        raise
    classes = getattr(mod, "PLUGINS", None)
    if not classes:
        raise PluginError("the file defines no PLUGINS list")
    return list(classes)


def _load_source(src: Source) -> None:
    if src.key in _loaded_keys:
        return
    _loaded_keys.add(src.key)
    src.registered = []
    try:
        classes = _classes_of(src)
    except KeyboardInterrupt:
        raise
    except BaseException as e:                    # failure isolation (ADR-0012), a plugin's sys.exit() included
        src.status, src.error = "failed", f"{type(e).__name__}: {e}"
        _problems.append(Problem(src.name, src.error))
        return
    errors = []
    for cls in classes:
        mod = (getattr(cls, "__module__", "") or "").split(".")[0]
        if mod and mod != "molforge":
            _module_sources[mod] = src.key           # calls from this plugin's code (body() on registering) are its
        try:
            src.registered.append(register_class(cls, f"{src.kind} {src.name}"))
        except Exception as e:
            errors.append(f"{getattr(cls, '__name__', cls)}: {e}")
            continue
        for what, msg in _hook_deprecations(cls):
            if _record(src.key, what, msg):
                warnings.warn(f"{src.name}: {msg}", MolForgeDeprecationWarning, stacklevel=2)
    if errors:
        src.error = "; ".join(errors)
        _problems.append(Problem(src.name, src.error))
        if not src.registered:
            src.status = "failed"


def load() -> list[Source]:
    """Discover the sources and load the enabled ones (once). Returns every source with its status."""
    global _loaded, _sources
    if _loaded:
        return list(_sources)
    _loaded = True
    from ..ff import plugins as ffp
    ffp._load()                                   # the built-in force fields
    _sources = discover()
    for s in _sources:
        if s.status == "enabled":
            _load_source(s)
    return list(_sources)


def sources() -> list[Source]:
    return load()


def pending() -> list[Source]:
    """Sources the user has not decided on: new ones, and approved ones that changed since."""
    return [s for s in load() if s.needs_decision]


def problems() -> list[Problem]:
    load()
    return list(_problems)


def set_enabled(key: str, enabled: bool) -> Source:
    """Record the user's decision for one source (with its current fingerprint) and load it at once if enabled.
    Disabling takes effect the next time MolForge starts: classes already in use stay until then."""
    src = next((s for s in load() if s.key == key), None)
    if src is None:
        raise PluginError(f"no plugin source {key!r}")
    d = _read_approvals()
    old = d.get(key) or {}
    d[key] = {"enabled": bool(enabled), "fingerprint": src.fingerprint, "name": src.name, "path": src.path,
              "decided": time.strftime("%Y-%m-%dT%H:%M:%S")}
    if old.get("fingerprint") == src.fingerprint and old.get("deprecations"):
        d[key]["deprecations"] = old["deprecations"]          # the same code still uses them
    _write_approvals(d)
    if enabled:
        src.status, src.error = "enabled", ""
        _load_source(src)
    else:
        src.status = "disabled"
    return src


def find(name_or_key: str) -> Source:
    """A source by key, name or path (for the command line)."""
    hits = [s for s in load() if name_or_key in (s.key, s.name, s.path)]
    if len(hits) != 1:
        have = ", ".join(s.name for s in load()) or "none"
        raise PluginError(f"{'no' if not hits else 'more than one'} plugin source {name_or_key!r} (have: {have})")
    return hits[0]


def reset() -> None:
    """Forget what was loaded (tests). Registered classes stay in their registries."""
    global _loaded, _sources
    _loaded = False
    _sources = []
    _problems.clear()
    _loaded_keys.clear()
    _module_sources.clear()
    _console_seen.clear()
