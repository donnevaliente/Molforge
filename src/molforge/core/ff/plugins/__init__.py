"""Force fields as plugins (ADR-0022): the registry, which plugin typed a molecule, the mixing guard, and the check of
an edited input against the plugin's conventions.

Plugins are found as ADR-0012 says: the built-in ones (GAFF2, GAFF, TIP3P, OPLS-AA, PCFF, COMPASS, PCFF-IFF, potentials),
then the ``molforge.forcefields`` entry points and the drop-in files that the user enabled (``molforge.core.plugins``,
ADR-0027: a new source starts disabled). A plugin that fails to load, or declares another major API version, is left
out and reported; it never stops the others.
"""
from __future__ import annotations

from pathlib import Path

from .base import (
    API_VERSION,
    FAMILIES,
    Combination,
    Conventions,
    ForceFieldError,
    ForceFieldPlugin,
    MixingError,
    Problem,
    Source,
)

__all__ = ["API_VERSION", "FAMILIES", "Combination", "Conventions", "ForceFieldError", "ForceFieldPlugin",
           "MixingError", "Problem", "Source", "all_plugins", "check_mixture", "check_styles", "conventions_of",
           "get", "plugin_id_of", "plugin_of_script", "problems", "register", "reload"]

ENTRY_POINT_GROUP = "molforge.forcefields"
DEFAULT_ID = "gaff2"           # ADR-0022 Consequences: molecules without a plugin record are GAFF/GAFF2

_registry: dict[str, ForceFieldPlugin] = {}
_problems: list[Problem] = []
_loaded = False


def drop_in_folder() -> Path:
    from ...plugins import drop_in_folder as folder
    return folder()


def _accept(cls, origin: str) -> None:
    try:
        p = cls()
        if not p.id:
            raise ForceFieldError("the plugin has no id")
        if str(p.molforge_api).split(".")[0] != API_VERSION.split(".")[0]:
            raise ForceFieldError(f"written for plugin API {p.molforge_api}; this MolForge has {API_VERSION}")
        if p.family not in FAMILIES:
            raise ForceFieldError(f"unknown family {p.family!r} (one of {', '.join(FAMILIES)})")
        p.conventions()                                  # a plugin without conventions cannot run
        if p.id in _registry and type(_registry[p.id]) is not cls:
            raise ForceFieldError(f"a force field with id {p.id!r} is already registered")
        _registry[p.id] = p
    except Exception as e:                               # failure isolation (ADR-0012)
        _problems.append(Problem(origin, f"{getattr(cls, '__name__', cls)}: {e}"))


def register(cls, origin: str = "register()") -> None:
    """Add a plugin class (tests, scripts)."""
    _load()
    _accept(cls, origin)


def _load() -> None:
    global _loaded
    if _loaded:
        return
    _loaded = True
    from .amber_family import BUILTIN
    from .amber_iff import AmberIff
    from .carbon import Gaff2Carbon
    from .cellulose import Gaff2Cellulose
    from .dreiding import Dreiding
    from .ligpargen import LigParGen
    from .mlip import Potential
    from .opls import OplsAA
    from .pcff import CompassPublished, Pcff, PcffIff
    from .uff import Uff
    for cls in (*BUILTIN, OplsAA, LigParGen, Pcff, CompassPublished, PcffIff, AmberIff, Gaff2Cellulose, Gaff2Carbon, Potential,
                Uff, Dreiding):
        _accept(cls, "built-in")
    # entry points and drop-in files, once the user enabled them
    from ... import plugins as registry
    registry.load()


def reload() -> None:
    """Forget every plugin and load them again (after installing one)."""
    global _loaded
    from ... import plugins as registry
    _registry.clear()
    _problems.clear()
    _loaded = False
    registry.reset()
    _load()


def all_plugins() -> list[ForceFieldPlugin]:
    _load()
    return list(_registry.values())


def problems() -> list[Problem]:
    _load()
    return list(_problems)


def get(plugin_id: str) -> ForceFieldPlugin:
    _load()
    try:
        return _registry[plugin_id]
    except KeyError:
        raise ForceFieldError(f"no force-field plugin {plugin_id!r} (have: {', '.join(sorted(_registry))})") from None


# names molecules recorded before plugins existed (System.meta["forcefield"]["name"])
_LEGACY = {"GAFF2": "gaff2", "GAFF": "gaff", "TIP3P": "tip3p", "OPLS-AA": "oplsaa", "PCFF": "pcff",
           "PCFF-IFF": "pcff_iff", "COMPASS": "compass_published"}   # "COMPASS (published subset)": first word


def plugin_id_of(system) -> str:
    """The plugin that typed ``system``: its record, else the force-field name it recorded before plugins existed,
    else GAFF2 (the only force field before ADR-0022)."""
    ff = (system.meta or {}).get("forcefield") or {}
    if ff.get("plugin"):
        return str(ff["plugin"])
    return _LEGACY.get(str(ff.get("name", "")).upper(), DEFAULT_ID)


def conventions_of(system) -> Conventions:
    return get(plugin_id_of(system)).conventions()


def check_mixture(ids) -> Combination | None:
    """Refuse molecules from different force fields in one box unless a documented combination allows them (ADR-0022
    §4). Returns the combination used (None for a single force field); raises ``MixingError`` naming the two force
    fields otherwise. There is no opt-in: no label makes an undefined combination meaningful."""
    found = sorted(set(ids))
    if len(found) <= 1:
        return None
    if len(found) > 2:
        raise MixingError(f"a box with molecules from {len(found)} force fields ({', '.join(found)}): no documented "
                          "combination covers more than two")
    a, b = found
    for pid in (a, b):
        for c in get(pid).combines_with:
            if c.covers(a, b):
                return c
    names = [get(x).name if x in _registry else x for x in (a, b)]
    raise MixingError(f"{names[0]} and {names[1]} in one box: no documented combination defines their cross "
                      "interactions (ADR-0022 §4). Type every molecule with the same force field")


def check_styles(text: str, conventions: Conventions, name: str = "") -> list[tuple[str, str]]:
    """``(severity, message)`` for style commands in an (edited) input that differ from the force field's conventions
    (ADR-0022 §2): a Warning naming the line. The per-box non-bonded choice (cutoff, tail, pppm/disp, the switched
    LJ) is MolForge's own and is not flagged; the mixing rule, the 1-4 scaling and the bonded styles are."""
    want = {"bond_style": conventions.bond_style, "angle_style": conventions.angle_style,
            "dihedral_style": conventions.dihedral_style, "improper_style": conventions.improper_style,
            "special_bonds": conventions.special_bonds, "units": conventions.units}
    ff = name or "the force field"
    out = []
    for k, raw in enumerate(text.splitlines(), 1):
        s = raw.split("#", 1)[0].strip()
        if not s:
            continue
        w = s.split()
        if w[0] in want and len(w) > 2 and w[1] == "hybrid" and want[w[0]].split()[0] in w[2:]:
            continue                 # hybrid bonded styles (UFF's angles, mixed boxes): the parameter file names each
        if w[0] in want and " ".join(w[1:]) != want[w[0]]:
            out.append(("warning", f"line {k}: {s!r} differs from {ff}'s convention '{w[0]} {want[w[0]]}'"))
        if w[0] == "pair_modify" and "mix" in w:
            i = w.index("mix")
            if i + 1 < len(w) and w[i + 1] != conventions.mix:
                out.append(("warning", f"line {k}: {s!r}: {ff} uses 'mix {conventions.mix}'"))
    return out


def plugin_of_script(text: str, folder: Path | str, files: dict | None = None) -> ForceFieldPlugin | None:
    """The plugin of the parameter file an input script includes, read from that file's "# Force field: NAME"
    header (``lammps_params.write_params``), for checking an edited input against its conventions. None when the
    script includes no MolForge parameter file or names a force field no plugin knows."""
    import re
    for raw in text.splitlines():
        m = re.match(r"\s*include\s+(\S+)", raw.split("#", 1)[0])
        if not m:
            continue
        f = Path((files or {}).get(m.group(1)) or Path(folder) / m.group(1))   # files: a job's {name: path}
        if not f.is_file():
            continue
        for ln in f.read_text(encoding="utf-8", errors="replace").splitlines()[:6]:
            h = re.match(r"# Force field: (\S+)", ln)
            if h:
                pid = _LEGACY.get(h.group(1).upper(), h.group(1).lower())
                _load()
                return _registry.get(pid)
    return None
