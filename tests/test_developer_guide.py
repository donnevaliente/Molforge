"""The developer guide's code is code that runs (roadmap 6.5, 2026-12-06): each class in the guide is the example
plugin's class, each block of chapter 6 is quoted from the headless example script, every block parses, every link
resolves, and the script itself runs."""
from __future__ import annotations

import ast
import importlib.util
import re
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
GUIDE = ROOT / "docs" / "developer"
PLUGIN = ROOT / "examples" / "molforge-example-plugin" / "src" / "molforge_example"
SCRIPT = ROOT / "examples" / "scripts" / "ethanol_headless.py"
BLOCK = re.compile(r"```(\w*)\n(.*?)```", re.S)


def _blocks(lang: str) -> list[tuple[str, str]]:
    return [(md.name, body) for md in sorted(GUIDE.glob("*.md"))
            for kind, body in BLOCK.findall(md.read_text(encoding="utf-8")) if kind == lang]


def _without_docstrings(node: ast.AST) -> str:
    for n in ast.walk(node):
        body = getattr(n, "body", None)
        if (isinstance(body, list) and body and isinstance(body[0], ast.Expr)
                and isinstance(body[0].value, ast.Constant) and isinstance(body[0].value.value, str)):
            n.body = body[1:] or [ast.Pass()]
    return ast.dump(node)


def _example_classes() -> dict[str, str]:
    out = {}
    for f in PLUGIN.glob("*.py"):
        for n in ast.parse(f.read_text(encoding="utf-8")).body:
            if isinstance(n, ast.ClassDef):
                out[n.name] = _without_docstrings(n)
    return out


def test_every_python_block_of_the_guide_parses():
    blocks = _blocks("python")
    assert blocks
    for name, body in blocks:
        ast.parse(textwrap.dedent(body), filename=name)        # raises with the chapter's name


def test_each_class_in_the_guide_is_the_example_plugins_class():
    """The guide shows the example's classes without their docstrings; any other difference is a guide gone stale."""
    example = _example_classes()
    shown = [(name, n) for name, body in _blocks("python")
             for n in ast.parse(textwrap.dedent(body)).body if isinstance(n, ast.ClassDef)]
    assert {n.name for _, n in shown} >= {"NVELimit", "CenterOfMass"}
    for name, n in shown:
        assert n.name in example, f"{name}: class {n.name} is not in the example plugin"
        assert _without_docstrings(n) == example[n.name], f"{name}: class {n.name} differs from the example plugin"


def test_chapter_6_quotes_the_headless_script():
    script = SCRIPT.read_text(encoding="utf-8")
    blocks = [b for name, b in _blocks("python") if name.startswith("06-")]
    assert len(blocks) >= 4
    for b in blocks:
        assert b.rstrip("\n") in script, f"chapter 6 quotes a block that is not in {SCRIPT.name}:\n{b}"


def test_every_relative_link_of_the_guide_resolves():
    broken = []
    for md in GUIDE.glob("*.md"):
        for target in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", md.read_text(encoding="utf-8")):
            if "://" not in target and not (md.parent / target).exists():
                broken.append(f"{md.name}: {target}")
    assert broken == []


@pytest.mark.amber
@pytest.mark.packmol
def test_the_headless_example_script_runs(tmp_path):
    spec = importlib.util.spec_from_file_location("ethanol_headless", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lines: list[str] = []
    out = mod.build_project(tmp_path / "eth", count=30, log=lines.append)
    assert out["files"].data.exists() and out["files"].params.exists() and out["files"].protocol.exists()
    assert any(p.suffix == ".csv" for p in out["exported"])
    assert 1.0 < out["oo_peak_A"] <= 6.0
    assert any("Gasteiger" in ln for ln in lines)               # the preview label reaches the log


def test_every_molforge_command_the_guide_names_exists():
    """Found 2026-12-06: chapter 4 named `molforge reanalyse`, a command that never existed (it is
    `molforge property analyse`)."""
    import typer.main

    from molforge.cli import app
    top = typer.main.get_command(app)
    unknown = []
    for md in GUIDE.glob("*.md"):
        for words in re.findall(r"`molforge ([a-z][a-z-]*(?: [a-z][a-z-]*)?)", md.read_text(encoding="utf-8")):
            first, _, sub = words.partition(" ")
            cmd = top.commands.get(first)
            if cmd is None or (sub and hasattr(cmd, "commands") and sub not in cmd.commands):
                unknown.append(f"{md.name}: molforge {words}")
    assert unknown == []
