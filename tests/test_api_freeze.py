"""Freezing plugin API v1 (ADR-0036, accepted 2026-12-07): versions within 1.x, deprecation attributed to the plugin
that uses a deprecated member and kept until 2.0, the promised tier, and the console's promise."""
from __future__ import annotations

import importlib.util
import json
import sys
import types
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


snap = _load("api_snapshot", ROOT / "scripts" / "api_snapshot.py")
registry = _load("_plugin_api_fixtures", ROOT / "tests" / "test_plugin_api.py").registry   # the isolated registry


# --------------------------------------------------------------------------- versions (§2)
@pytest.mark.parametrize(("declared", "api", "ok"), [
    ("1.0", "1.0", True), ("1", "1.0", True), ("1.0.3", "1.0", True),
    ("1.1", "1.0", False),                       # needs what 1.1 added: refused by 1.0 (it used to register)
    ("1.1", "1.2", True), ("1.0", "1.2", True),
    ("2.0", "1.2", False), ("1.0", "2.0", False),
    (">=1,<2", "1.4", True), (">=1.3,<2", "1.2", False), ("0.9", "1.0", False), ("one", "1.0", False),
])
def test_a_declared_version_1_n_means_at_least_1_n_below_2(declared, api, ok):
    from molforge.api import api_compatible
    assert api_compatible(declared, api) is ok


def test_a_plugin_written_for_a_later_minor_version_is_refused_with_both_versions(registry):
    from dataclasses import dataclass

    from molforge.api import Modifier, PluginError, register

    @dataclass
    class Later(Modifier):
        molforge_api = "1.7"

    with pytest.raises(PluginError, match=r"written for plugin API 1\.7; this MolForge has 1\.0"):
        register(Later)


# --------------------------------------------------------------------------- deprecation (§3)
@pytest.fixture
def old_api(monkeypatch):
    """A stand-in for a deprecated promised member: ``mf_test_api.old_helper()``, replaced by ``new_helper()``."""
    from molforge.core.plugins import deprecated_member
    mod = types.ModuleType("mf_test_api")
    mod.old_helper = deprecated_member("1.1", "new_helper()", what="old_helper()")(lambda: 42)
    monkeypatch.setitem(sys.modules, "mf_test_api", mod)
    return mod


def _dropin(tmp: Path, name: str, body: str) -> None:
    d = tmp / "dropins"
    d.mkdir(exist_ok=True)
    (d / f"{name}.py").write_text(body, encoding="utf-8")


STAGE_USING_OLD = (
    "from dataclasses import dataclass\nfrom typing import ClassVar\nfrom molforge.api import Stage\n"
    "import mf_test_api\n"
    "@dataclass\nclass Hold(Stage):\n    molforge_api: ClassVar[str] = '1.0'\n    kind: ClassVar[str] = 'hold_dep'\n"
    "    def body(self, ctx):\n        return [f'# {mf_test_api.old_helper()}']\n"
    "PLUGINS = [Hold]\n")


def test_a_deprecated_member_keeps_working_and_is_shown_on_the_plugin_s_row(registry, old_api):
    plugins, _, tmp = registry
    _dropin(tmp, "uses_old", STAGE_USING_OLD)
    src = plugins.find("uses_old")
    with pytest.warns(plugins.MolForgeDeprecationWarning, match=r"old_helper\(\) is deprecated since plugin API "
                                                                 r"1\.1.*removed in MolForge 2\.0: use new_helper\(\)") as w:
        plugins.set_enabled(src.key, True)        # registering runs body() on its defaults: the first use
    assert Path(w[0].filename).name == "uses_old.py"                       # it points at the plugin's own line
    src = plugins.find("uses_old")
    assert src.status == "enabled" and not src.error                       # it still works
    assert list(src.deprecations) == ["old_helper()"]
    from molforge.core.protocol.stages import STAGE_TYPES
    with warnings.catch_warnings():
        warnings.simplefilter("error", plugins.MolForgeDeprecationWarning)
        assert STAGE_TYPES["hold_dep"]().body({}) == ["# 42"]             # once per plugin: no second warning
    # kept with the source's fingerprint: the next start and the command line show it
    rec = json.loads(plugins.approvals_file().read_text(encoding="utf-8"))["sources"][src.key]
    assert any("new_helper()" in m for m in rec["deprecations"].values())
    plugins.reset()
    assert plugins.find("uses_old").deprecations == src.deprecations
    from typer.testing import CliRunner

    from molforge.cli import app
    out = CliRunner().invoke(app, ["plugins", "list"]).output
    assert "deprecated: " in out and "new_helper()" in out
    # a changed plugin starts clean: it may have moved off the deprecated member
    (tmp / "dropins" / "uses_old.py").write_text(STAGE_USING_OLD.replace("old_helper()", "42"), encoding="utf-8")
    plugins.reset()
    changed = plugins.find("uses_old")
    assert changed.status == "changed" and changed.deprecations == {}


def test_overriding_a_deprecated_hook_is_reported_when_the_plugin_loads(registry, monkeypatch):
    plugins, _, tmp = registry
    monkeypatch.setitem(plugins.DEPRECATED_HOOKS, ("Modifier", "figures"), ("1.1", "Modifier.plots"))
    _dropin(tmp, "hooks", "from dataclasses import dataclass\nfrom molforge.api import Modifier\n"
                          "@dataclass\nclass Old(Modifier):\n    molforge_api = '1.0'\n    title = 'Old'\n"
                          "    def figures(self, tables, stem):\n        return []\n"
                          "@dataclass\nclass Fine(Modifier):\n    molforge_api = '1.0'\n    title = 'Fine'\n"
                          "PLUGINS = [Old, Fine]\n")
    with pytest.warns(plugins.MolForgeDeprecationWarning, match="Modifier.figures"):
        plugins.set_enabled(plugins.find("hooks").key, True)
    src = plugins.find("hooks")
    assert len(src.registered) == 2 and list(src.deprecations) == ["Modifier.figures"]
    assert "Modifier.plots" in src.deprecations["Modifier.figures"]


def test_a_deprecated_console_function_warns_once_per_session():
    from molforge.core import plugins
    plugins._console_seen.clear()
    with pytest.warns(plugins.MolForgeDeprecationWarning, match=r"mf\.old_pack .* use mf\.pack"):
        plugins.deprecated("mf.old_pack", "1.1", "mf.pack", origin=plugins.CONSOLE)
    with warnings.catch_warnings():
        warnings.simplefilter("error", plugins.MolForgeDeprecationWarning)
        plugins.deprecated("mf.old_pack", "1.1", "mf.pack", origin=plugins.CONSOLE)
    plugins._console_seen.clear()


# --------------------------------------------------------------------------- the promised tier (§1, §5)
def test_every_promised_name_and_member_exists():
    from molforge import api
    from molforge.core.plugins.contract import CONSOLE_PROMISED, PROMISED
    assert sorted(PROMISED) == sorted(api.__all__)                     # every exported name is promised
    live = snap.surface()
    for name, tier in PROMISED.items():
        if isinstance(tier, tuple):
            missing = [m for m in tier if m not in live["names"][name]["members"]]
            assert missing == [], f"{name}: promised but absent: {missing}"
    assert "Bonds" in api.__all__ and live["names"]["Frame"]["promised"].count("bonds") == 1
    assert set(live["console"]) == set(CONSOLE_PROMISED) and "missing" not in live["console"].values()


def test_the_console_s_promised_functions_are_documented():
    from molforge.core.plugins.contract import CONSOLE_PROMISED
    from molforge.gui.console import ConsoleSession
    undocumented = [m for m in CONSOLE_PROMISED if not (getattr(ConsoleSession, m).__doc__ or "").strip()]
    assert undocumented == [] or all(isinstance(getattr(ConsoleSession, m), property) for m in undocumented)


@pytest.mark.parametrize(("old", "new", "ok"), [
    ("method (self, ctx: 'dict') -> 'list[str]'", "method (self, ctx: 'dict') -> 'list[str]'", True),
    ("method (self, ctx: 'dict') -> 'list[str]'", "method (self, ctx: 'dict', extra: 'int' = 0) -> 'list[str]'", True),
    ("method (self, ctx: 'dict') -> 'list[str]'", "method (self, ctx: 'dict', extra: 'int') -> 'list[str]'", False),
    ("method (self, ctx: 'dict') -> 'list[str]'", "method (self, context: 'dict') -> 'list[str]'", False),
    ("method (self, a, b=1)", "method (self, b=1, a=None)", False),           # positions moved
    ("method (self, a, b=1)", "method (self, a, b)", False),                  # a default taken away
    ("method (self, ctx) -> 'list[str]'", "method (self, ctx) -> 'tuple'", False),
    ("method (self, a)", "method (self, a, *, flag=False)", True),
    ("field", "field", True), ("field", "property", False), ("property", "method (self)", False),
])
def test_a_promised_member_may_only_gain_optional_arguments(old, new, ok):
    assert snap.compatible(old, new) is ok


def test_once_stable_a_broken_promise_is_not_recorded(tmp_path, monkeypatch, capsys):
    """From 1.0.0 the script refuses to record a promised member removed or changed incompatibly (deprecate it); a
    reachable member may change, and --major (2.0) records anyway."""
    rec = snap.surface()
    rec["names"]["Stage"]["members"]["body"] = "method (self, ctx: 'dict', extra) -> 'list[str]'"   # a parameter dropped
    rec["names"]["Stage"]["members"]["var_lines"] = "method (self, names: 'list[str]', old) -> 'list[str]'"   # likewise
    rec["names"]["System"]["members"]["summary"] = "method (self, verbose)"                         # reachable
    record = tmp_path / "surface.json"
    record.write_text(json.dumps(rec), encoding="utf-8")
    live = snap.surface()
    live["api_status"] = "stable"
    monkeypatch.setattr(snap, "RECORD", record)
    monkeypatch.setattr(snap, "surface", lambda: live)
    broken = snap.broken_promises(rec, live)
    assert any(b.startswith("Stage.var_lines") for b in broken) and not any("summary" in b for b in broken)
    monkeypatch.setattr(sys, "argv", ["api_snapshot.py"])
    assert snap.main() == 2 and "Refused" in capsys.readouterr().out
    assert json.loads(record.read_text(encoding="utf-8")) == rec                       # left as it was
    monkeypatch.setattr(sys, "argv", ["api_snapshot.py", "--major"])
    assert snap.main() == 0
