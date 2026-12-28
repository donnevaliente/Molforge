"""Force-field stress test: type many molecules with every force field, run each result in LAMMPS, and push the
force-field code at its edges (bad input, missing tools, unsupported elements), each case in its own process.

A case's outcome is one of:
  pass       typed, written, and LAMMPS ran it (minimise + short MD) with finite energies
  refused    MolForge declined with a clear message (an expected outcome for unsupported input)
  BUG        an unexpected Python error (KeyError, IndexError, TypeError, ...): a defect to fix
  CRASH      the process died without a result (a native crash): it would take the window with it
  HANG       no result within the timeout
  LMP-FAIL   typed and written, but LAMMPS errored or gave non-finite energies

    .venv\\Scripts\\python.exe scripts\\ff_stress.py run [--only ID ...] [--group G] [--out workspace/ff_stress]
    .venv\\Scripts\\python.exe scripts\\ff_stress.py list
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

from molforge.core.home import isolate  # noqa: E402

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)
EXAMPLES = ROOT / "workspace" / "examples"

# errors MolForge raises on purpose, with a message for the user: a clean refusal, not a defect
CLEAN = {"ForceFieldError", "TypingError", "StructureImportError", "PackError", "ToolMissing", "ToolNotFound",
         "ChargeError", "QMError", "PreviewChargesError", "NoLocalRoute", "RESPError", "UserCancelled",
         "PotentialError", "OligomerError", "UnsupportedElement", "MissingToolError", "ToolError"}


def C(cid, kind, inp, ff="gaff2", charge="gasteiger", group="gaff2", expect="pass", n=6, **kw):
    return dict(id=cid, kind=kind, input=inp, ff=ff, charge=charge, group=group, expect=expect, n=n, **kw)


SMILES = {
    "ethanol": "CCO", "benzene": "c1ccccc1", "acetic_acid": "CC(=O)O", "acetate": "CC(=O)[O-]",
    "methylammonium": "C[NH3+]", "glycine_zw": "[NH3+]CC(=O)[O-]", "water": "O", "methane": "C",
    "co2": "O=C=O", "dmso": "CS(=O)C", "methanethiol": "CS", "dimethyl_disulfide": "CSSC",
    "methanesulfonate": "CS(=O)(=O)[O-]", "dimethyl_phosphate": "COP(=O)([O-])OC", "nitromethane": "C[N+](=O)[O-]",
    "acetonitrile": "CC#N", "methyl_azide": "CN=[N+]=[N-]", "methyl_isocyanate": "CN=C=O", "propyne": "C#CC",
    "allene": "C=C=C", "cf4": "FC(F)(F)F", "chlorobenzene": "Clc1ccccc1", "bromoethane": "BrCC",
    "iodoethane": "ICC", "pyridine": "c1ccncc1", "thiophene": "c1ccsc1", "imidazole": "c1cnc[nH]1",
    "furan": "c1ccoc1", "ethylene_oxide": "C1OC1", "cyclopropane": "C1CC1", "cubane": "C12C3C4C1C5C2C3C45",
    "adamantane": "C1C2CC3CC1CC(C2)C3", "urea": "NC(N)=O", "guanidinium": "NC(N)=[NH2+]", "peroxide": "COOC",
    "crown18_6": "C1COCCOCCOCCOCCOCCO1", "ec": "C1COC(=O)O1", "dmc": "COC(=O)OC", "mma": "C=C(C)C(=O)OC",
    "styrene": "C=Cc1ccccc1", "e_difluoroethene": "F/C=C/F", "deuterated_methanol": "[2H]OC",
    "dgeba": "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1", "hmda": "NCCCCCCN", "c30": "C" * 30,
    "naphthalene": "c1ccc2ccccc2c1", "phenol": "Oc1ccccc1", "acetamide": "CC(N)=O", "ketene": "C=C=O",
    "triethylamine": "CCN(CC)CC", "tetramethylammonium": "C[N+](C)(C)C", "pf6": "F[P-](F)(F)(F)(F)F",
    "perchlorate": "[O-]Cl(=O)(=O)=O", "hexamethyldisiloxane": "C[Si](C)(C)O[Si](C)(C)C",
    "phenylboronic_acid": "OB(O)c1ccccc1", "sodium": "[Na+]", "chloride": "[Cl-]", "argon": "[Ar]",
    "hydrogen": "[H][H]", "zinc": "[Zn+2]", "dimethylmercury": "C[Hg]C", "methyl_radical": "[CH3]",
    "nacl_pair": "[Na+].[Cl-]", "ethanol_water": "CCO.O", "c200": "C" * 200,
}

CASES: list[dict] = []
# GAFF2 with Gasteiger charges (fast; RESP is tested separately): the whole molecule list
# refused by GAFF2 itself (elements, lone ions, radicals, no-analog placeholders: H2's ha-ha bond, perchlorate's
# o-cl-o angle); pf6: RDKit has no Gasteiger parameters for P(VI)
EXPECT_REFUSE_GAFF = {"hexamethyldisiloxane", "phenylboronic_acid", "zinc", "dimethylmercury", "methyl_radical",
                      "argon", "sodium", "chloride", "nacl_pair", "hydrogen", "pf6", "perchlorate"}
for k, smi in SMILES.items():
    CASES.append(C(f"gaff2/{k}", "smiles", smi, expect="refuse" if k in EXPECT_REFUSE_GAFF else "pass",
                   n=2 if k in ("c200", "dgeba", "crown18_6", "c30") else 6))
# GAFF (1)
for k in ("ethanol", "benzene", "acetate", "dgeba", "pyridine"):
    CASES.append(C(f"gaff/{k}", "smiles", SMILES[k], ff="gaff", group="gaff"))
# OPLS-AA (foyer, its own charges)
for k in ("ethanol", "benzene", "acetate", "dmso", "pyridine", "methylammonium", "water", "dmc", "ec", "mma",
          "styrene", "chlorobenzene", "acetonitrile", "phenol", "hexamethyldisiloxane", "dgeba", "triethylamine"):
    CASES.append(C(f"oplsaa/{k}", "smiles", SMILES[k], ff="oplsaa", charge="opls", group="oplsaa", expect="either"))
# PCFF, COMPASS (published), PCFF-IFF: bond-increment charges
for ff in ("pcff", "compass_published", "pcff_iff"):
    for k in ("ethanol", "benzene", "dmc", "mma", "styrene", "hmda", "acetamide", "dgeba", "hexamethyldisiloxane",
              "acetate", "chlorobenzene", "cyclopropane"):
        CASES.append(C(f"{ff}/{k}", "smiles", SMILES[k], ff=ff, charge="increments", group=ff, expect="either"))
# UFF and DREIDING: any element; Gasteiger and QEq
for ff in ("uff", "dreiding"):
    for k in ("ethanol", "benzene", "hexamethyldisiloxane", "phenylboronic_acid", "dimethylmercury", "acetate",
              "zinc", "pf6", "cubane", "dmso"):
        CASES.append(C(f"{ff}/{k}", "smiles", SMILES[k], ff=ff, group=ff, expect="either"))
    for k in ("ethanol", "hexamethyldisiloxane", "acetate"):
        CASES.append(C(f"{ff}-qeq/{k}", "smiles", SMILES[k], ff=ff, charge="qeq", group=ff, expect="either"))
# RESP / CHELPG (ORCA): small molecules only
CASES += [C("resp/ethanol", "smiles", "CCO", charge="resp", group="qm", n=6, timeout=3600),
          C("resp/acetate", "smiles", "CC(=O)[O-]", charge="resp", group="qm", n=6, timeout=3600),
          C("chelpg/methylamine", "smiles", "CN", charge="chelpg", group="qm", n=6, timeout=3600)]

# breaking points: every one must end as pass or a clean refusal, never BUG / CRASH / HANG
BAD = ROOT / "workspace" / "ff_stress" / "inputs"
CASES += [
    C("edge/empty_smiles", "smiles", "", group="edge", expect="refuse"),
    C("edge/invalid_smiles", "smiles", "C1CC(", group="edge", expect="refuse"),
    C("edge/nonsense_smiles", "smiles", "hello world", group="edge", expect="refuse"),
    C("edge/valence_error", "smiles", "C(C)(C)(C)(C)C", group="edge", expect="refuse"),
    C("edge/uranium", "smiles", "[U]", group="edge", expect="refuse"),
    C("edge/unknown_ff", "smiles", "CCO", ff="no_such_ff", group="edge", expect="refuse"),
    C("edge/opls_with_gasteiger", "smiles", "CCO", ff="oplsaa", charge="gasteiger", group="edge", expect="refuse"),
    C("edge/gaff2_with_increments", "smiles", "CCO", ff="gaff2", charge="increments", group="edge", expect="refuse"),
    C("edge/unknown_charge", "smiles", "CCO", charge="magic", group="edge", expect="refuse"),
    C("edge/xyz_empty", "file", "empty.xyz", group="edge", expect="refuse"),
    C("edge/xyz_garbage", "file", "garbage.xyz", group="edge", expect="refuse"),
    C("edge/xyz_all_at_origin", "file", "origin.xyz", group="edge", expect="refuse", total_charge=0),
    C("edge/xyz_overlapping", "file", "overlap.xyz", group="edge", expect="either", total_charge=0),
    C("edge/xyz_no_charge", "file", "ethanol.xyz", group="edge", expect="refuse"),
    C("edge/xyz_wrong_charge", "file", "ethanol.xyz", group="edge", expect="either", total_charge=3),
    C("edge/pdb_ethanol", "file", "ethanol.pdb", group="edge", expect="either", total_charge=0),
    C("edge/mol_no_hydrogens", "file", "benzene_noH.mol", group="edge", expect="either"),
    C("edge/cjson_truncated", "file", "truncated.cjson", group="edge", expect="refuse"),
    C("edge/no_antechamber", "smiles", "CCO", group="edge", expect="refuse", env={"MOLFORGE_TOOLS": "@empty",
                                                                                  "MOLFORGE_AMBERHOME": "@empty"}),
    C("edge/no_packmol", "smiles", "CCO", group="edge", expect="refuse", env={"MOLFORGE_PACKMOL": "@missing",
                                                                              "MOLFORGE_TOOLS": "@empty",
                                                                              "MOLFORGE_AMBERHOME": "@amber"}),
    C("edge/no_orca_resp", "smiles", "CCO", charge="resp", group="edge", expect="refuse",
      env={"MOLFORGE_ORCA": "@missing", "PATH": "@nopath"}, timeout=900),
    C("edge/no_lammps", "smiles", "CCO", group="edge", expect="refuse", env={"MOLFORGE_LAMMPS": "@missing",
                                                                             "LOCALAPPDATA": "@empty",
                                                                             "PATH": "@nopath"}),
    # the default path (no analog opt-in): what GAFF2 lacks must be refused
    *[C(f"strict/{k}", "smiles", SMILES[k], group="strict", expect="refuse", allow_analogs=False)
      for k in ("hexamethyldisiloxane", "phenylboronic_acid", "zinc", "chloride", "sodium", "hydrogen", "argon",
                "methyl_radical", "nacl_pair")],
    *[C(f"strict-optin/{k}", "smiles", SMILES[k], group="strict", expect="refuse")
      for k in ("hexamethyldisiloxane", "phenylboronic_acid", "zinc", "chloride", "hydrogen")],
    C("uncharged/methane_uff_zero", "smiles", "C", ff="uff", charge="qeq", group="strict", expect="either"),
    C("edge/workdir_is_a_file", "smiles", "CCO", group="edge", expect="refuse", workdir_file=True),
    C("edge/c200_resp_cost", "smiles", "C" * 200, charge="resp", group="edge", expect="refuse", decline_qm=True,
      timeout=900),
    C("edge/retype_other_ff", "retype", "CCO", group="edge", expect="pass", ff="oplsaa", charge="opls",
      first_ff="pcff", first_charge="increments"),
    C("edge/retype_after_fail", "retype", "C[Si](C)(C)O[Si](C)(C)C", group="edge", expect="either", ff="gaff2",
      first_ff="pcff", first_charge="increments"),
]


def write_bad_inputs() -> None:
    BAD.mkdir(parents=True, exist_ok=True)
    (BAD / "empty.xyz").write_text("")
    (BAD / "garbage.xyz").write_text("this is not\na structure file\n\x00\x01\x02 at all\n")
    (BAD / "origin.xyz").write_text("3\nall at origin\nO 0 0 0\nH 0 0 0\nH 0 0 0\n")
    eth = ("9\nethanol\nC -0.0487 0.0039 0.0144\nC 1.4573 0.0071 -0.0127\nO 1.9233 1.3418 -0.0283\n"
           "H -0.4157 -1.0233 0.0274\nH -0.4204 0.5196 0.9031\nH -0.4469 0.5016 -0.8737\n"
           "H 1.8292 -0.5154 0.8737\nH 1.8346 -0.5054 -0.9031\nH 2.8936 1.3218 -0.0422\n")
    (BAD / "ethanol.xyz").write_text(eth)
    (BAD / "overlap.xyz").write_text(eth.replace("9\nethanol", "10\nethanol, one H twice") +
                                     "H 2.8936 1.3218 -0.0422\n")
    (BAD / "ethanol.pdb").write_text(
        "HETATM    1  C1  ETH     1      -0.049   0.004   0.014  1.00  0.00           C\n"
        "HETATM    2  C2  ETH     1       1.457   0.007  -0.013  1.00  0.00           C\n"
        "HETATM    3  O1  ETH     1       1.923   1.342  -0.028  1.00  0.00           O\n"
        "HETATM    4  H1  ETH     1      -0.416  -1.023   0.027  1.00  0.00           H\n"
        "HETATM    5  H2  ETH     1      -0.420   0.520   0.903  1.00  0.00           H\n"
        "HETATM    6  H3  ETH     1      -0.447   0.502  -0.874  1.00  0.00           H\n"
        "HETATM    7  H4  ETH     1       1.829  -0.515   0.874  1.00  0.00           H\n"
        "HETATM    8  H5  ETH     1       1.835  -0.505  -0.903  1.00  0.00           H\n"
        "HETATM    9  H6  ETH     1       2.894   1.322  -0.042  1.00  0.00           H\n"
        "CONECT    1    2    4    5    6\nCONECT    2    1    3    7    8\nCONECT    3    2    9\nEND\n")
    (BAD / "benzene_noH.mol").write_text(
        "benzene\n  manual\n\n  6  6  0  0  0  0  0  0  0  0999 V2000\n"
        "    1.3970    0.0000    0.0000 C   0  0\n    0.6985    1.2098    0.0000 C   0  0\n"
        "   -0.6985    1.2098    0.0000 C   0  0\n   -1.3970    0.0000    0.0000 C   0  0\n"
        "   -0.6985   -1.2098    0.0000 C   0  0\n    0.6985   -1.2098    0.0000 C   0  0\n"
        "  1  2  2  0\n  2  3  1  0\n  3  4  2  0\n  4  5  1  0\n  5  6  2  0\n  6  1  1  0\nM  END\n")
    src = EXAMPLES / "ethanol_transport" / "structures" / "ethanol.cjson"
    if src.exists():
        t = src.read_text(encoding="utf-8")
        (BAD / "truncated.cjson").write_text(t[: len(t) // 2], encoding="utf-8")
    (BAD / "empty_dir").mkdir(exist_ok=True)


# ------------------------------------------------------------------------------------------------ one case
def _lmp_check(box, wd: Path, log) -> dict:
    """Write the box's data and parameter files and the default protocol, shortened; dry-run it, then run it."""
    from molforge.core import workflow as wf
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    write_data(box, wd / "data.sys", "full")
    write_params(box, wd / "sys.params")
    p = wf.default_protocol(box, "data.sys", "sys.params", nvt_steps=500, npt_steps=500, dump_every=0,
                            thermo_every=50, log=log)
    text = p.to_script().replace("s1_maxiter      equal 5000", "s1_maxiter      equal 500")
    (wd / "in.protocol").write_text(text, encoding="utf-8")
    v = engine.validate(wd, "in.protocol", accel="cpu", threads=1, timeout=300)
    if not v.ok:
        return {"lmp": "fail", "lmp_errors": v.errors[:4], "stage": "validate"}
    r = engine.run(wd, "in.protocol", accel="omp", threads=2)
    logtxt = (wd / "log.lammps").read_text(encoding="utf-8", errors="replace") if (wd / "log.lammps").exists() else ""
    errs = [ln for ln in logtxt.splitlines() if ln.startswith("ERROR") or "Lost atoms" in ln]
    nums = re.findall(r"(?i)\b(nan|-?inf)\b", "\n".join(ln for ln in logtxt.splitlines() if not ln.startswith("#")))
    pe = _last_pe(logtxt)
    bad = r.returncode != 0 or errs or nums or pe is None or not math.isfinite(pe)
    return {"lmp": "fail" if bad else "ok", "lmp_rc": r.returncode, "lmp_errors": errs[:4], "nan": bool(nums),
            "pe_final": pe, "atoms": box.n_atoms}


def _last_pe(text: str):
    head, pe = None, None
    for ln in text.splitlines():
        w = ln.split()
        if w and w[0] == "Step":
            head = w
            continue
        if head and len(w) == len(head) and w[0].lstrip("-").isdigit():
            try:
                pe = float(w[head.index("PotEng")]) if "PotEng" in head else None
            except ValueError:
                pe = float("nan")
        elif w and not w[0].lstrip("-").isdigit():
            head = None if w[0] in ("Loop", "WARNING", "ERROR") else head
    return pe


def run_one(case: dict, out: Path) -> dict:
    from molforge.core import workflow as wf
    from molforge.core.ff import plugins
    wd = out / "work" / case["id"].replace("/", "__")
    shutil.rmtree(wd, ignore_errors=True)
    wd.mkdir(parents=True)
    msgs: list[str] = []
    log = msgs.append
    res: dict = {"id": case["id"], "stage": "build"}
    s = None
    if case["kind"] == "smiles" or case["kind"] == "retype":
        s = wf.build_molecule(case["input"], re.sub(r"\W+", "_", case["id"].split("/")[-1])[:24], log=log)
    elif case["kind"] == "file":
        s = wf.molecule_from_file(BAD / case["input"], charge=case.get("total_charge"), log=log)
    res.update(atoms=s.n_atoms, stage="type")
    ffwd = wd / "ff"
    if case.get("workdir_file"):
        ffwd = wd / "a_file"
        ffwd.write_text("not a folder")
    confirm = None
    if case.get("decline_qm"):
        class Decline:
            choice = "cancel"

            def __call__(self, *a, **k):
                return False
        confirm = Decline()
    if case["kind"] == "retype":
        r0 = wf.parametrize(s, case["first_charge"], version=case["first_ff"], log=log, workdir=wd / "ff0")
        res["first_ok"] = r0.ok
    plugins.get(case["ff"]) if case["ff"] != "no_such_ff" else plugins.get("no_such_ff")
    tr = wf.parametrize(s, case["charge"], allow_analogs=case.get("allow_analogs", True), version=case["ff"],
                        log=log, workdir=ffwd,
                        confirm=confirm)
    res["issues"] = [f"{i.severity}: {i.message}"[:300] for i in tr.issues if i.severity in ("error", "warning")][:6]
    res["types"] = sorted(set(s.atoms.get("gaff_type", []))) if "gaff_type" in s.atoms else []
    res["net_charge"] = round(float(s.net_charge()), 6) if "charge" in s.atoms else None
    if not tr.ok:
        res.update(outcome="refused", why="typing errors: " + "; ".join(i.message for i in tr.issues
                                                                      if i.severity == "error")[:400])
        return res
    if res["net_charge"] is not None and abs(res["net_charge"] - round(res["net_charge"])) > 1e-3:
        res["warn_net"] = "net charge not an integer"
    res["stage"] = "pack"
    n = case["n"]
    if s.net_charge() and abs(s.net_charge()) > 0.5:     # a neutral box: pair a charged molecule with counter-ions
        n = 2
    box = wf.pack_mixture([(s, n)], 0.3, log=log, workdir=wd / "pack").system
    res["stage"] = "lammps"
    res.update(_lmp_check(box, wd, log))
    res["outcome"] = "pass" if res["lmp"] == "ok" else "LMP-FAIL"
    return res


def worker(case_id: str, out: Path) -> None:
    case = next(c for c in CASES if c["id"] == case_id)
    rf = out / "results" / (case_id.replace("/", "__") + ".json")
    rf.parent.mkdir(parents=True, exist_ok=True)
    try:
        res = run_one(case, out)
    except Exception as e:
        name = type(e).__name__
        tb = traceback.format_exc()
        mf = [ln for ln in tb.splitlines() if "molforge" in ln and "File" in ln]
        clean = name in CLEAN or (isinstance(e, (RuntimeError, ValueError, OSError, FileNotFoundError)) and
                                  _reads_like_message(str(e)))
        res = {"id": case_id, "outcome": "refused" if clean else "BUG", "error": f"{name}: {e}"[:600],
               "where": mf[-1].strip() if mf else "", "traceback": tb[-3000:]}
    rf.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")


def _reads_like_message(m: str) -> bool:
    """A RuntimeError/ValueError written for a person (says what is wrong in a sentence), not an internal one."""
    m = m.strip()
    return len(m) > 25 and " " in m and not re.match(r"^(list index|tuple index|could not convert|cannot convert|invalid literal|"
                                                     r"'NoneType'|unsupported operand|too many values|not enough)", m)


# ------------------------------------------------------------------------------------------------ the runner
def _env_for(case: dict, out: Path) -> dict:
    env = os.environ.copy()
    env.update({"MOLFORGE_OFFLINE": "1", "PYTHONIOENCODING": "utf-8", "MOLFORGE_ISOLATED": "1",
                "MOLFORGE_HOME": str(out / "home")})
    for k, v in (case.get("env") or {}).items():
        env[k] = {"@empty": str(BAD / "empty_dir"), "@missing": str(BAD / "no_such_file.exe"),
                  "@nopath": r"C:\Windows\System32", "@amber": str(ROOT / "tools" / "amber")}.get(v, v)
    return env


def judge(case: dict, res: dict) -> str:
    o = res["outcome"]
    if o in ("BUG", "CRASH", "HANG", "LMP-FAIL"):
        return "FAIL"
    if case["expect"] == "pass" and o != "pass":
        return "FAIL"
    if case["expect"] == "refuse" and o == "pass":
        return "FAIL"
    return "ok"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("run", "list", "one"))
    ap.add_argument("ids", nargs="*")
    ap.add_argument("--group", action="append")
    ap.add_argument("--out", default=str(ROOT / "workspace" / "ff_stress"))
    ap.add_argument("--timeout", type=float, default=900)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    out = Path(a.out)
    if a.cmd == "one":
        worker(a.ids[0], out)
        return
    sel = [c for c in CASES if (not a.ids or c["id"] in a.ids or any(c["id"].startswith(i) for i in a.ids))
           and (not a.group or c["group"] in a.group)]
    if a.cmd == "list":
        for c in sel:
            print(c["id"], c["group"], c["expect"])
        return
    write_bad_inputs()
    (out / "results").mkdir(parents=True, exist_ok=True)
    pending, running, summary = list(sel), [], []
    while pending or running:
        while pending and len(running) < a.jobs:
            c = pending.pop(0)
            rf = out / "results" / (c["id"].replace("/", "__") + ".json")
            rf.unlink(missing_ok=True)
            lf = open(out / "results" / (c["id"].replace("/", "__") + ".log"), "w", encoding="utf-8")
            p = subprocess.Popen([sys.executable, __file__, "one", c["id"], "--out", str(out)], cwd=ROOT,
                                 env=_env_for(c, out), stdout=lf, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
            running.append((c, p, time.time(), rf, lf))
        time.sleep(0.5)
        for item in list(running):
            c, p, t0, rf, lf = item
            limit = c.get("timeout", a.timeout)
            if p.poll() is None and time.time() - t0 < limit:
                continue
            if p.poll() is None:
                subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
                res = {"id": c["id"], "outcome": "HANG", "error": f"no result in {limit:.0f} s"}
            elif rf.exists():
                res = json.loads(rf.read_text(encoding="utf-8"))
            else:
                res = {"id": c["id"], "outcome": "CRASH", "error": f"exit code {p.returncode} with no result"}
            lf.close()
            res["seconds"] = round(time.time() - t0, 1)
            res["verdict"] = judge(c, res)
            rf.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
            running.remove(item)
            summary.append(res)
            tag = res["outcome"] + ("" if res["verdict"] == "ok" else "  <-- " + res["verdict"])
            print(f"{c['id']:<40} {tag:<24} {res['seconds']:>6}s  {(res.get('error') or res.get('why') or '')[:110]}",
                  flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=str), encoding="utf-8")
    fails = [r for r in summary if r["verdict"] != "ok"]
    print(f"\n{len(summary)} cases, {len(fails)} need attention")


if __name__ == "__main__":
    main()
