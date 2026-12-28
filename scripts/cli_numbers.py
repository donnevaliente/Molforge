"""Extreme numbers on the command line: 0, -1, nan and a very large value in every numeric option of commands that work
otherwise. Each case is its own process (its own MolForge home, offline) with a time and a memory limit.

  ok        exit code 0 (the value is harmless, or the command corrected it)
  refused   a message and a non-zero exit code
  BUG       a Python traceback
  LONG      still working at the time limit; for a value that cannot make sense that is a missing check
  MEMORY    ended at the memory limit

    .venv\\Scripts\\python.exe scripts\\cli_numbers.py [--only COMMAND ...] [--jobs 3] [--out FILE.json]
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from molforge.core.home import isolate

isolate()
ROOT = Path(__file__).resolve().parents[1]
CIF = ROOT / "tests" / "fixtures" / "crystals"
TIMEOUT, MEMORY_MB = 60, 3000
BASE = {      # a working command line; {o} is a new folder, {slab} a cleaved NaCl slab
    "carbon": ["graphite"], "cleave": [str(CIF / "urea_cod9017316.cif"), "1,1,0"], "crystal": [str(CIF / "nacl.cif")],
    "debye": [str(CIF / "nacl.cif")], "fibre": [str(CIF / "urea_cod9017316.cif")], "xrd": [str(CIF / "quartz_alpha.cif")],
    "morphology": [str(CIF / "urea_cod9017316.cif")], "polymer": ["{o}", "--repeat", "[*:1]OCC[*:2]", "--units", "4", "--chains", "3", "--charges", "gasteiger"],
    "slice": ["{o}", "--no-run", "--charges", "gasteiger"], "stack": ["{slab}", "{slab}"],
    "cg-dpd": ["{o}", "--chi", "0.02", "--v-ref", "100", "--box", "10", "--beads", "10", "--no-run"],
}


SLAB: list[str] = []


def numeric(command: str) -> list[tuple[str, bool]]:
    import typer

    sys.path.insert(0, str(Path(__file__).parent))
    from cli_sweep import leaves

    from molforge.cli import app
    cmd = dict(leaves(typer.main.get_command(app)))[tuple(command.split())]
    out = []
    for p in cmd.params:
        t = str(getattr(getattr(p, "type_descriptor", None), "annotation", None))
        if ("int" in t or "float" in t) and getattr(p, "opts", None) and p.opts[-1].startswith("--") and p.name not in BASE:
            out.append((p.opts[-1], "int" in t))
    return out


def slab(folder: Path) -> str:
    """A (001) slab of NaCl, cleaved into a project in ``folder``."""
    shutil.copy(CIF / "nacl.cif", folder)
    subprocess.run([sys.executable, "-c", "from molforge.cli import main; main()", "cleave", "nacl.cif", "--hkl", "001",
                    "--directory", "p", "--name", "slab"], cwd=folder, check=True, capture_output=True)
    return str(next((folder / "p").rglob("slab*.cjson")))


def one(case) -> dict:
    import psutil
    command, opt, val = case
    work = Path(tempfile.mkdtemp(prefix="mf_cli_num_"))
    args = [a.replace("{o}", str(work / "out")).replace("{slab}", SLAB[0] if SLAB else "") for a in BASE[command]]
    for k, a in enumerate(args):                      # some commands write beside the file they read
        if a.endswith(".cif"):
            args[k] = shutil.copy(a, work)
    if opt:
        if opt in args:
            args[args.index(opt) + 1] = val
        else:
            args += [f"{opt}={val}"]
    env = {**os.environ, "MOLFORGE_OFFLINE": "1", "PYTHONIOENCODING": "utf-8"}
    env.pop("MOLFORGE_HOME", None)
    kind, t0 = None, time.time()
    with open(work / "log.txt", "w+", encoding="utf-8", errors="replace") as log:
        p = subprocess.Popen([sys.executable, "-c", "from molforge.cli import main; main()", *command.split(), *args], cwd=work, stdout=log,
                             stderr=subprocess.STDOUT, env=env)
        while p.poll() is None:
            time.sleep(0.2)
            try:
                tree = [psutil.Process(p.pid), *psutil.Process(p.pid).children(recursive=True)]
                mb = sum(q.memory_info().rss for q in tree) / 1e6
            except psutil.Error:
                continue
            kind = "MEMORY" if mb > MEMORY_MB else "LONG" if time.time() - t0 > TIMEOUT else None
            if kind:
                for q in tree:
                    try:
                        q.kill()
                    except psutil.Error:
                        pass
                break
        p.wait()
        log.seek(0)
        text = log.read()
    kind = kind or ("BUG" if "Traceback (most recent call last)" in text else "ok" if p.returncode == 0 else "refused")
    shutil.rmtree(work, ignore_errors=True)
    return {"command": command, "option": opt, "value": val, "kind": kind, "s": round(time.time() - t0, 1),
            "text": text.strip()[-300:]}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    cases = []
    for c in a.only or BASE:
        cases.append((c, "", ""))
        for opt, whole in numeric(c):
            cases += [(c, opt, v) for v in (("0", "-1", "1000000") if whole else ("0", "-1", "nan", "1000000"))]
    made = Path(tempfile.mkdtemp(prefix="mf_cli_slab_"))
    if any(c == "stack" for c, _, _ in cases):
        SLAB.append(slab(made))
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(one, cases))
    shutil.rmtree(made, ignore_errors=True)
    if a.out:
        a.out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(f"{len(res)} cases:", {k: sum(r["kind"] == k for r in res) for k in ("ok", "refused", "BUG", "LONG", "MEMORY")})
    for r in res:
        if r["kind"] in ("BUG", "LONG", "MEMORY") or not r["option"]:
            last = r["text"].splitlines()[-1][:170] if r["text"] else ""
            print(f"{r['kind']:8s}{r['command']} {r['option']} {r['value']}  {r['s']} s  {last}")
    return 1 if any(r["kind"] == "BUG" for r in res) else 0


if __name__ == "__main__":
    raise SystemExit(main())
