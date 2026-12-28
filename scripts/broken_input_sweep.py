"""Broken-input sweep (ADR-0056 C): feed damaged structure files to MolForge's importer, each case in its own
process, and check that every one ends in a clear refusal (or a correct read), never a crash, a hang or a stray
Python error that would reach the window.

Outcomes, as in scripts/ff_stress.py:
  read      the importer read it (the damage left a valid file)
  refused   MolForge declined with its own error and a message
  BUG       any other Python error (IndexError, KeyError, ...): a defect to fix
  CRASH     the process died without a result (a native crash)
  HANG      no result within the timeout

    .venv\\Scripts\\python.exe scripts\\broken_input_sweep.py [--out workspace/broken_inputs] [--only FMT ...]
"""
from __future__ import annotations

import argparse
import json
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

from molforge.core.home import isolate  # noqa: E402

isolate()   # its own MolForge home, never the user's; the children inherit it
CLEAN = {"StructureImportError", "ImportRefused", "UnsupportedElement", "ToolMissing", "ToolNotFound",
         "MissingToolError", "ToolError", "ChargeError"}
TIMEOUT = 90

CHILD = r'''
import json, sys, traceback
out = {"outcome": None}
try:
    from molforge.core.io.importers import read_structure
    r = read_structure(sys.argv[1], charge=0)
    out = {"outcome": "read", "atoms": sum(len(m.atoms["element"]) for m in getattr(r, "molecules", [])) or None}
except BaseException as e:
    out = {"outcome": "error", "type": type(e).__name__, "error": str(e)[:300],
           "where": traceback.format_exc(limit=-2)[-600:]}
print("RESULT " + json.dumps(out))
'''


def samples(folder: Path) -> dict[str, Path]:
    """Valid ethanol files in every format the importer reads (written here, so the sweep needs no fixtures)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.io import cjson, importers, lammps_data
    folder.mkdir(parents=True, exist_ok=True)
    m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(m, randomSeed=7)
    s = from_smiles("CCO", "ethanol")
    out = {}
    (folder / "ethanol.mol").write_text(Chem.MolToMolBlock(m))
    out["mol"] = folder / "ethanol.mol"
    w = Chem.SDWriter(str(folder / "ethanol.sdf"))
    w.write(m)
    w.write(m)
    w.close()
    out["sdf"] = folder / "ethanol.sdf"
    (folder / "ethanol.pdb").write_text(Chem.MolToPDBBlock(m))
    out["pdb"] = folder / "ethanol.pdb"
    (folder / "ethanol.xyz").write_text(Chem.MolToXYZBlock(m))
    out["xyz"] = folder / "ethanol.xyz"
    conf = m.GetConformer()
    lines = ["@<TRIPOS>MOLECULE", "ethanol", f"{m.GetNumAtoms()} {m.GetNumBonds()} 1 0 0", "SMALL", "NO_CHARGES", "",
             "@<TRIPOS>ATOM"]
    for a in m.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        t = {"C": "C.3", "O": "O.3", "H": "H"}[a.GetSymbol()]
        lines.append(f"{a.GetIdx() + 1} {a.GetSymbol()}{a.GetIdx() + 1} {p.x:.4f} {p.y:.4f} {p.z:.4f} {t} 1 MOL 0.0000")
    lines.append("@<TRIPOS>BOND")
    for b in m.GetBonds():
        lines.append(f"{b.GetIdx() + 1} {b.GetBeginAtomIdx() + 1} {b.GetEndAtomIdx() + 1} 1")
    (folder / "ethanol.mol2").write_text("\n".join(lines) + "\n")
    out["mol2"] = folder / "ethanol.mol2"
    (folder / "ethanol.cml").write_text(importers.cml_text(s))
    out["cml"] = folder / "ethanol.cml"
    cjson.write_cjson(s, folder / "ethanol.cjson")
    out["cjson"] = folder / "ethanol.cjson"
    from molforge.core.model.system import Cell
    s.cell = Cell.orthorhombic(20.0, 20.0, 20.0)
    lammps_data.write_data(s, folder / "ethanol.data")
    out["lammps"] = folder / "ethanol.data"
    for name, src in (("cif", ROOT / "tests/fixtures/crystals/urea_cod9017316.cif"),
                      ("orca", ROOT / "tests/fixtures/import/ethanol_orca6.out"),
                      ("gaussian", ROOT / "tests/fixtures/import/acetate_gaussian16.log")):
        dst = folder / src.name
        dst.write_bytes(src.read_bytes())
        out[name] = dst
    return out


def damaged(fmt: str, src: Path, folder: Path) -> list[tuple[str, Path]]:
    """About ten damaged copies of one valid file, all with its extension."""
    rnd = random.Random(hash(fmt) & 0xFFFF)
    data = src.read_bytes()
    text = data.decode("utf-8", errors="replace")
    lines = text.splitlines(keepends=True)
    ext = src.name[src.name.index("."):] if fmt != "lammps" else ".data"
    cases: dict[str, bytes] = {
        "empty": b"",
        "random_bytes": bytes(rnd.randrange(256) for _ in range(2048)),
        "cut_25": "".join(lines[: max(1, len(lines) // 4)]).encode(),
        "cut_50": "".join(lines[: max(1, len(lines) // 2)]).encode(),
        "cut_90pct_bytes": data[: int(len(data) * 0.9)],
        "numbers_nan": _numbers(text, lambda t: "nan").encode(),
        "numbers_huge": _numbers(text, lambda t: "1e309").encode(),
        "numbers_negative": _numbers(text, lambda t: "-" + t.lstrip("-")).encode(),
        "count_huge": _first_int(text, "999999999").encode(),
        "lines_shuffled": "".join(rnd.sample(lines, len(lines))).encode(),
        "bad_utf8": data[: len(data) // 2] + b"\xff\xfe\xc3\x28" + data[len(data) // 2:],
        "only_header": "".join(lines[:3]).encode(),
    }
    folder.mkdir(parents=True, exist_ok=True)
    out = []
    for name, b in cases.items():
        p = folder / f"{fmt}__{name}{ext}"
        p.write_bytes(b)
        out.append((name, p))
    return out


def _numbers(text: str, f) -> str:
    import re
    return re.sub(r"(?<![A-Za-z_])-?\d+\.\d+(?:[eE][-+]?\d+)?", lambda m: f(m.group(0)), text)


def _first_int(text: str, new: str) -> str:
    import re
    return re.sub(r"(?m)^\s*\d+\b", new, text, count=1)


def run_case(path: Path) -> dict:
    t0 = time.time()
    try:
        r = subprocess.run([sys.executable, "-I", "-c", CHILD, str(path)], capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=TIMEOUT, cwd=ROOT,
                           env={**__import__("os").environ, "MOLFORGE_OFFLINE": "1", "PYTHONIOENCODING": "utf-8",
                                "PYTHONPATH": str(ROOT / "src")})
    except subprocess.TimeoutExpired:
        return {"outcome": "HANG", "seconds": TIMEOUT}
    line = next((ln for ln in r.stdout.splitlines() if ln.startswith("RESULT ")), None)
    if line is None:
        return {"outcome": "CRASH", "rc": r.returncode, "stderr": r.stderr[-600:]}
    res = json.loads(line[7:])
    if res["outcome"] == "error":
        res["outcome"] = "refused" if res["type"] in CLEAN else "BUG"
    res["seconds"] = round(time.time() - t0, 1)
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "workspace" / "broken_inputs"))
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args(argv)
    out = Path(a.out)
    smp = samples(out / "valid")
    cases = []
    for fmt, src in smp.items():
        if a.only and fmt not in a.only:
            continue
        cases.append((fmt, "valid", src))
        cases += [(fmt, name, p) for name, p in damaged(fmt, src, out / "cases")]
    with ThreadPoolExecutor(a.jobs) as ex:
        results = list(ex.map(lambda c: {"format": c[0], "case": c[1], "file": c[2].name, **run_case(c[2])}, cases))
    (out / "results.json").write_text(json.dumps(results, indent=1))
    counts: dict[str, int] = {}
    for r in results:
        counts[r["outcome"]] = counts.get(r["outcome"], 0) + 1
    print(json.dumps(counts))
    for r in results:
        if r["outcome"] in ("BUG", "CRASH", "HANG") or (r["case"] == "valid" and r["outcome"] != "read"):
            print(f"{r['outcome']:7s} {r['format']:9s} {r['case']:17s} {r.get('type', '')}: {r.get('error', '')[:150]}")
    return 0 if all(r["outcome"] in ("read", "refused") for r in results) else 1


if __name__ == "__main__":
    sys.exit(main())
