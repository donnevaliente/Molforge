"""Command-line sweep: every `molforge` command against projects and paths a user can get wrong, each command in its
own process with its own MolForge home, offline. A case ends in one of:

  ok        exit code 0
  refused   a message and a non-zero exit code
  BUG       an exception that is not MolForge's own: the user would see a Python traceback
  HANG      no result within the timeout (long real work, or a loop): looked at by hand

    .venv\\Scripts\\python.exe scripts\\cli_sweep.py [--only COMMAND ...] [--out FILE.json] [--jobs 3]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

TIMEOUT = 100
# not swept: they install programs, compile, or write outside the folder they are given
SKIP = {"tools install", "tools install-pack", "report", "doctor"}


def leaves(cmd, prefix=()):
    subs = getattr(cmd, "commands", None)
    if subs is None:
        yield prefix, cmd
        return
    for name, c in sorted(subs.items()):
        yield from leaves(c, (*prefix, name))


def states(root: Path) -> dict[str, Path]:
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.project import Project
    from molforge.core.session import save
    out = {"missing": root / "missing"}
    (root / "a_file.txt").write_text("not a project\n")
    out["file"] = root / "a_file.txt"
    (root / "garbage.json").write_bytes(b'{"half": [1, 2')
    out["garbage"] = root / "garbage.json"
    (root / "plain").mkdir()
    out["plain"] = root / "plain"
    Project.create(root / "empty")
    out["empty"] = root / "empty"
    p = Project.create(root / "mol")
    save(p, from_smiles("CCO", "ethanol"))
    out["mol"] = root / "mol"
    p = Project.create(root / "broken")
    save(p, from_smiles("CCO", "ethanol"))
    for f in (p.root / ".molforge").glob("*.json"):
        f.write_text('{"cut off')
    for f in (p.root / "structures").glob("*"):
        f.write_text('{"cut off')
    out["broken"] = root / "broken"
    return out


def value(param, base: Path) -> str:
    t = str(getattr(getattr(param, "type_descriptor", None), "annotation", None) or getattr(param, "type", ""))
    if "Path" in t or param.name in ("directory", "folder"):
        return str(base)
    if "int" in t.lower():
        return "2"
    if "float" in t.lower():
        return "1.0"
    return "CCO" if param.name == "smiles" else "nope"


def child(name: str) -> None:
    from molforge.core.home import isolate
    isolate()
    import typer
    from typer.testing import CliRunner

    from molforge.cli import app
    cmd = dict(leaves(typer.main.get_command(app)))[tuple(name.split())]
    root = Path(tempfile.mkdtemp(prefix="mf_cli_sweep_"))
    os.chdir(root)
    res = []
    for state, base in states(root).items():
        args = name.split()
        for p in cmd.params:
            if not p.required:
                continue
            v = value(p, base)
            args += [v] if "Argument" in type(p).__name__ else [p.opts[-1], v]
        print("CASE " + json.dumps([state, args]), flush=True)
        r = CliRunner().invoke(app, args)
        e = r.exception
        if e is None or (isinstance(e, SystemExit) and not e.code):
            kind = "ok"
        elif isinstance(e, SystemExit | OSError) or type(e).__module__.startswith("molforge."):
            kind = "refused"                          # cli.main turns these into a message
        else:
            kind = "BUG"
        import traceback
        tb = "".join(traceback.format_tb(e.__traceback__)[-3:]) if kind == "BUG" else ""
        text = (r.output or "")[-300:] or (str(e) if not isinstance(e, SystemExit) else "")
        res.append({"command": name, "state": state, "kind": kind, "code": r.exit_code, "text": text,
                    "error": f"{type(e).__name__}: {e}"[:300] if kind == "BUG" else "", "tb": tb})
    print("RESULT " + json.dumps(res), flush=True)


def run_tree(cmd: list[str], timeout: float, env: dict) -> tuple[str, str, int | str]:
    """The command's output and exit code; at the timeout the whole process tree is ended (LAMMPS, Open Babel)."""
    import psutil
    with tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as o, \
            tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as e:
        p = subprocess.Popen(cmd, stdout=o, stderr=e, env=env)
        try:
            rc: int | str = p.wait(timeout)
        except subprocess.TimeoutExpired:
            for c in (*psutil.Process(p.pid).children(recursive=True), p):
                try:
                    c.kill()
                except psutil.NoSuchProcess:
                    pass
            p.wait()
            rc = "timeout"
        o.seek(0)
        e.seek(0)
        return o.read(), e.read(), rc


def run(name: str) -> list[dict]:
    env = {**os.environ, "MOLFORGE_OFFLINE": "1", "QT_QPA_PLATFORM": "offscreen", "PYTHONIOENCODING": "utf-8"}
    out, err, rc = run_tree([sys.executable, __file__, "--child", name], TIMEOUT, env)
    if rc == "timeout":
        last = [ln for ln in out.splitlines() if ln.startswith("CASE ")]
        return [{"command": name, "state": last[-1][5:] if last else "?", "kind": "HANG", "error": "", "tb": ""}]
    for ln in out.splitlines():
        if ln.startswith("RESULT "):
            return json.loads(ln[7:])
    return [{"command": name, "state": "?", "kind": "BUG", "error": "the process died", "tb": err[-1500:]}]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--child")
    a = ap.parse_args()
    if a.child:
        child(a.child)
        return 0
    import typer

    from molforge.cli import app
    names = [" ".join(p) for p, _ in leaves(typer.main.get_command(app))]
    names = [n for n in names if n not in SKIP and (not a.only or n in a.only)]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = [r for rs in ex.map(run, names) for r in rs]
    if a.out:
        a.out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    n = {k: sum(r["kind"] == k for r in res) for k in ("ok", "refused", "BUG", "HANG")}
    print(f"{len(names)} commands, {len(res)} cases: {n}")
    for r in res:
        if r["kind"] in ("BUG", "HANG"):
            print(f"{r['kind']} {r['command']} [{r['state']}] {r['error']}")
    return 1 if n["BUG"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
