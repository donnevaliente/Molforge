"""Check the example projects' force fields (workspace/examples): each project, in a copy, is

1. opened as the window opens it (session.load);
2. run in LAMMPS as stored: its protocol's settings block (styles, data file, parameter file) and ``run 0``, the
   energy terms finite;
3. written again: the stored system's data and parameter files from today's writers, compared with the stored ones
   (comment lines left out), so a change in the writers shows;
4. typed again: each small molecule (under 300 atoms, not a network) with the force field it was typed with, Gasteiger
   charges, its atom types compared with the stored ones.

    .venv\\Scripts\\python.exe scripts\\ff_examples_check.py [project ...]
"""
from __future__ import annotations

import json
import math
import os
import re
import shutil
import stat
import subprocess
import sys
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

from molforge.core.home import isolate  # noqa: E402

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)
EXAMPLES = ROOT / "workspace" / "examples"
OUT = ROOT / "workspace" / "ff_stress" / "examples"


def settings_block(text: str) -> str:
    m = re.search(r"#== settings =+\n(.*?)#== end settings", text, re.S)
    return m.group(1) if m else ""


def body(path: Path) -> list[str]:
    return [ln.split("#")[0].rstrip() for ln in path.read_text(encoding="utf-8", errors="replace").splitlines()
            if ln.split("#")[0].strip()]


def run0(wd: Path, settings: str) -> dict:
    from molforge.core import tools
    lines = [ln for ln in settings.splitlines() if not ln.startswith("velocity")]
    lines += ["thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul elong press", "run 0"]
    (wd / "in.run0").write_text("\n".join(lines) + "\n", encoding="utf-8")
    exe = tools.lammps().require()
    r = subprocess.run([str(exe), "-in", "in.run0", "-log", "log.run0", "-screen", "none"], cwd=wd,
                       capture_output=True, text=True, timeout=900)
    log = (wd / "log.run0").read_text(encoding="utf-8", errors="replace") if (wd / "log.run0").exists() else ""
    errs = [ln for ln in (log + r.stdout + r.stderr).splitlines() if ln.startswith("ERROR")]
    vals = None
    for i, ln in enumerate(log.splitlines()):
        if ln.split()[:2] == ["Step", "PotEng"]:
            vals = dict(zip(ln.split(), map(float, log.splitlines()[i + 1].split()), strict=False))
    finite = vals is not None and all(math.isfinite(v) for v in vals.values())
    return {"ok": r.returncode == 0 and not errs and finite, "rc": r.returncode, "errors": errs[:3],
            "energies": vals}


def check(proj: Path) -> dict:
    from molforge.core import session
    from molforge.core import workflow as wf
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.cjson import read_cjson
    from molforge.core.io.lammps_data import write_data
    from molforge.core.project import Project
    rep: dict = {"project": proj.name}
    wd = OUT / proj.relative_to(EXAMPLES).as_posix().replace("/", "__")
    def _writable(fn, path, _exc):                 # git's object files are read-only on Windows
        os.chmod(path, stat.S_IWRITE)
        fn(path)
    if wd.exists():
        shutil.rmtree(wd, onexc=_writable)
    shutil.copytree(proj, wd, ignore=shutil.ignore_patterns(".git", "jobs", "results", "analysis", "*.lammpstrj",
                                                            "*.nc"))
    # 1. open
    try:
        st = session.load(Project.open(wd))
        rep["open"] = {"ok": True, "notes": st.notes[-4:]}
    except Exception as e:
        rep["open"] = {"ok": False, "error": f"{type(e).__name__}: {e}", "tb": traceback.format_exc()[-1500:]}
    # 2. run as stored, every protocol
    rep["run0"] = {}
    for pf in sorted((wd / "protocol").glob("in.*")):
        st_text = settings_block(pf.read_text(encoding="utf-8", errors="replace"))
        if not st_text:
            rep["run0"][pf.name] = {"ok": None, "note": "no settings block"}
            continue
        sys_dir = wd / "system"
        for f in wd.glob("forcefield/*"):
            shutil.copy(f, sys_dir / f.name)
        try:
            rep["run0"][pf.name] = run0(sys_dir, st_text)
        except Exception as e:
            rep["run0"][pf.name] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
    # 3. write again and compare
    boxf = wd / "system" / "system.cjson"
    if boxf.exists():
        try:
            box = read_cjson(boxf)
            stored_data = sorted((wd / "system").glob("data.*"))
            stored_data = [p for p in stored_data if p.suffix not in (".units",)]
            stored_params = sorted((wd / "forcefield").glob("*.params"))
            from molforge.core.ff.plugins.mlip import is_potential_system
            if is_potential_system(box):
                rep["rewrite"] = {"note": "ML potential"}
            else:
                nd = write_data(box, wd / "rewrite.data", "full")
                np_ = write_params(box, wd / "rewrite.params")
                cmp = {}
                if stored_params:
                    a, b = body(stored_params[0]), body(np_)
                    cmp["params_same"] = a == b
                    if a != b:
                        cmp["params_diff"] = [(x, y) for x, y in zip(a, b, strict=False) if x != y][:4] or \
                            f"{len(a)} against {len(b)} lines"
                if stored_data:
                    a, b = body(stored_data[0]), body(nd)
                    cmp["data_same"] = a == b
                    if a != b:
                        cmp["data_diff"] = [(x, y) for x, y in zip(a, b, strict=False) if x != y][:3] or \
                            f"{len(a)} against {len(b)} lines"
                rep["rewrite"] = cmp
        except Exception as e:
            rep["rewrite"] = {"error": f"{type(e).__name__}: {e}", "tb": traceback.format_exc()[-1500:]}
    # 4. type again
    rep["retype"] = {}
    for mf in sorted((wd / "structures").glob("*.cjson")):
        try:
            s = read_cjson(mf)
        except Exception as e:
            rep["retype"][mf.name] = {"ok": False, "error": f"read: {type(e).__name__}: {e}"}
            continue
        pid = (s.meta.get("forcefield") or {}).get("plugin")
        if s.n_atoms >= 300 or s.meta.get("crosslink") or not pid or "gaff_type" not in s.atoms or \
                s.meta.get("typed_from") == "car":
            continue
        old = list(s.atoms["gaff_type"])
        try:
            wf.drop_typing(s)
            from molforge.core.ff import plugins
            charge = "gasteiger" if "gasteiger" in plugins.get(pid).charge_methods() else \
                list(plugins.get(pid).charge_methods())[0]
            tr = wf.parametrize(s, charge, allow_analogs=True, version=pid, workdir=wd / "retype" / mf.stem)
            new = list(s.atoms.get("gaff_type", []))
            diff = [(i, a, b) for i, (a, b) in enumerate(zip(old, new, strict=False)) if a != b]
            rep["retype"][mf.name] = {"ok": tr.ok and not diff and len(old) == len(new), "ff": pid,
                                      "errors": [i.message for i in tr.issues if i.severity == "error"][:3],
                                      "type_changes": diff[:6]}
        except Exception as e:
            rep["retype"][mf.name] = {"ok": False, "ff": pid, "error": f"{type(e).__name__}: {e}",
                                      "tb": traceback.format_exc()[-1500:]}
    return rep


def main() -> None:
    names = sys.argv[1:] or sorted(p.parent.relative_to(EXAMPLES).as_posix()
                                   for p in [*EXAMPLES.glob("*/molforge.toml"), *EXAMPLES.glob("*/*/molforge.toml")])
    OUT.mkdir(parents=True, exist_ok=True)
    allrep = []
    for n in names:
        rep = check(EXAMPLES / n)
        allrep.append(rep)
        r0 = rep.get("run0", {})
        bad0 = [k for k, v in r0.items() if v.get("ok") is False]
        rw = rep.get("rewrite", {})
        rt = rep.get("retype", {})
        print(f"{n:<22} open {'ok' if rep['open']['ok'] else 'FAIL'} | run0 {len(r0) - len(bad0)}/{len(r0)} ok"
              f"{' FAIL ' + ','.join(bad0) if bad0 else ''} | rewrite params "
              f"{rw.get('params_same', rw.get('note', rw.get('error', '-')))} data {rw.get('data_same', '-')} | "
              f"retype {sum(v.get('ok', False) for v in rt.values())}/{len(rt)}", flush=True)
    (OUT / "report.json").write_text(json.dumps(allrep, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
