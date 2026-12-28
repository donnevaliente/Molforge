"""Pipelines as readable Python files: ``analysis/analysis_<name>.py`` (ADR-0011; the recognised/raw approach of
ADR-0005).

The file calls the core API and runs on its own (``python analysis/analysis_<name>.py`` from the project folder,
or ``molforge analyse PROJECT NAME``). MolForge reads it back without running it when the file is only a source and
a list of modifiers with literal settings (*recognised*). A file edited into anything else (loops, variables,
functions) is *raw*: it still runs as written, and the Analyze view shows it read-only.
"""
from __future__ import annotations

import ast
import inspect
import os
import re
from dataclasses import MISSING, dataclass, fields
from pathlib import Path

from .pipeline import MODIFIERS, Pipeline
from .sources import SOURCES

NAME = re.compile(r"^[A-Za-z0-9_-]+$")
HEADER = '''"""MolForge analysis pipeline: {name}

Run it headless from the project folder:  molforge analyse . {name}
Edit it here or in the Analyze view. MolForge reads back a source and a list of modifiers with literal settings;
anything else is kept and run as written.
"""
'''


class ScriptError(ValueError):
    pass


def path_for(project_root: str | Path, name: str) -> Path:
    if not NAME.match(name):
        raise ScriptError(f"pipeline name {name!r}: letters, digits, '-' and '_' only")
    return Path(project_root) / "analysis" / f"analysis_{name}.py"


def _kwargs(obj, settings: dict) -> str:
    """``key=value`` for the settings that differ from the constructor's defaults, in signature order."""
    sig = inspect.signature(type(obj).__init__)
    parts = []
    for k, v in settings.items():
        p = sig.parameters.get(k)
        if p is not None and p.default is not inspect.Parameter.empty and (p.default == v or (
                p.default is None and v == [])):
            continue
        if isinstance(v, list) and len(v) == 1 and k in ("dump", "bonds", "log"):
            v = v[0]                        # one file: written as a string (the source takes either)
        parts.append(f"{k}={v!r}")
    return ", ".join(parts)


def _modifier_kwargs(m) -> str:
    """``key=value`` for the modifier's fields that differ from their defaults, in field order."""
    parts = []
    for f in fields(m):
        v = getattr(m, f.name)
        if f.default is not MISSING:
            default = f.default
        elif f.default_factory is not MISSING:
            default = f.default_factory()
        else:
            default = MISSING
        if v != default:
            parts.append(f"{f.name}={v!r}")
    return ", ".join(parts)


def dumps(pipeline: Pipeline, name: str) -> str:
    src = pipeline.source
    used = sorted({"Pipeline", type(src).__name__} | {type(m).__name__ for m in pipeline.modifiers})
    lines = [HEADER.format(name=name), f"from molforge.core.analysis.pipeline import {', '.join(used)}", "",
             f"source = {type(src).__name__}({_kwargs(src, src.settings())})", "pipeline = Pipeline(source, ["]
    for m in pipeline.modifiers:
        lines.append(f"    {type(m).__name__}({_modifier_kwargs(m)}),")
    lines.append(f"], name={name!r})")
    lines += ["", 'if __name__ == "__main__":', "    from molforge.core.analysis.pipeline.export import export_results",
              f'    for p in export_results(pipeline, "results/analysis/{name}"):', "        print(p)", ""]
    return "\n".join(lines)


def save(pipeline: Pipeline, project_root: str | Path, name: str) -> Path:
    p = path_for(project_root, name)
    p.parent.mkdir(parents=True, exist_ok=True)
    text = dumps(pipeline, name)
    p.write_text(text, encoding="utf-8", newline="\n")
    from ... import trust
    trust.add("script", trust.sha256_text(text), p, "written by MolForge")
    pipeline.name = name
    return p


@dataclass
class Loaded:
    pipeline: Pipeline
    recognised: bool          # False: the file is raw (it ran as written; the GUI shows it read-only)
    path: Path
    reason: str = ""


def _literal_call(node: ast.AST, known: dict) -> tuple[type, dict]:
    if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in known):
        raise ScriptError(f"not a known call: {ast.unparse(node)[:80]}")
    if node.args:
        raise ScriptError(f"{node.func.id}: positional arguments")
    return known[node.func.id], {kw.arg: ast.literal_eval(kw.value) for kw in node.keywords}


def parse(text: str, root: str | Path | None) -> Pipeline:
    """The pipeline a recognised file describes, without running it; ``ScriptError`` when the file is raw."""
    from ...plugins import load
    load()                                     # modifier plugins the user enabled are recognised too
    tree = ast.parse(text)
    source = pipeline = None
    for st in tree.body:
        if isinstance(st, ast.Expr) and isinstance(st.value, ast.Constant) and isinstance(st.value.value, str):
            continue                                            # the docstring
        if isinstance(st, ast.ImportFrom | ast.Import):
            continue
        if isinstance(st, ast.If) and ast.unparse(st.test) == "__name__ == '__main__'":
            continue
        if isinstance(st, ast.Assign) and len(st.targets) == 1 and isinstance(st.targets[0], ast.Name):
            target = st.targets[0].id
            if target == "source" and source is None:
                cls, kw = _literal_call(st.value, SOURCES)
                try:
                    source = cls(**kw, root=root)
                except TypeError as e:
                    raise ScriptError(f"{cls.__name__}: {e}") from e
                continue
            if target == "pipeline" and pipeline is None and source is not None:
                v = st.value
                if not (isinstance(v, ast.Call) and isinstance(v.func, ast.Name) and v.func.id == "Pipeline"):
                    raise ScriptError("pipeline = ... is not a Pipeline(...) call")
                if len(v.args) != 2 or not (isinstance(v.args[0], ast.Name) and v.args[0].id == "source") \
                        or not isinstance(v.args[1], ast.List):
                    raise ScriptError("Pipeline(source, [modifiers...]) expected")
                mods = []
                for el in v.args[1].elts:
                    cls, kw = _literal_call(el, MODIFIERS)
                    try:
                        mods.append(cls(**kw))
                    except TypeError as e:
                        raise ScriptError(f"{cls.__name__}: {e}") from e
                kws = {kw.arg: ast.literal_eval(kw.value) for kw in v.keywords}
                pipeline = Pipeline(source, mods, name=kws.get("name", ""))
                continue
        raise ScriptError(f"line {st.lineno}: {ast.unparse(st).splitlines()[0][:80]}")
    if pipeline is None:
        raise ScriptError("no 'source = ...' and 'pipeline = Pipeline(source, [...])'")
    return pipeline


def load(project_root: str | Path, name: str, trust: bool = False) -> Loaded:
    """Read a saved pipeline. A recognised file is parsed, never run. A raw file runs as Python, so it must be on
    the person's trusted list (ADR-0056 A1): otherwise :class:`molforge.core.trust.Untrusted` is raised, and
    ``trust=True`` (the person said yes) adds it first."""
    p = path_for(project_root, name)
    text = p.read_text(encoding="utf-8")
    try:
        return Loaded(parse(text, project_root), True, p)
    except (ScriptError, ValueError, SyntaxError) as e:
        reason = str(e)
    # raw: run the file as written, from the project folder, and take its 'pipeline'
    from ... import trust as _trust
    _trust.require("script", p, _trust.sha256_text(text), trust=trust)
    ns: dict = {"__name__": "molforge_analysis", "__file__": str(p)}
    here = os.getcwd()
    try:
        os.chdir(project_root)
        exec(compile(text, str(p), "exec"), ns)
    finally:
        os.chdir(here)
    pl = ns.get("pipeline")
    if not isinstance(pl, Pipeline):
        raise ScriptError(f"{p.name} defines no 'pipeline' ({reason})")
    if pl.source.root is None:
        pl.source.root = Path(project_root)
    return Loaded(pl, False, p, reason)


def names(project_root: str | Path) -> list[str]:
    d = Path(project_root) / "analysis"
    return sorted(q.stem[len("analysis_"):] for q in d.glob("analysis_*.py")) if d.is_dir() else []
