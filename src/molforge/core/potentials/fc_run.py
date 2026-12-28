"""Runs a protocol's lmp_fc stages in order (MolForge, ADR-0050 step A3). Copied into each fairchem job; standard
library only, run with the fairchem environment's Python: ``python -I fc_run.py fc_chain.json``.

For each step of the chain (written by ``fc_chain.write``):

- ``minimize``: the data file to extended XYZ (elements from the chain's type list), MolForge's ``ase_worker`` relaxes
  the positions with fairchem's ASE calculator (FIRE), and the relaxed positions go back into a copy of the data file;
- ``md``: ``lmp_fc`` on the stage's input with MolForge's config. The stage fails on a non-zero exit, a Python
  traceback in its output (fairchem issue #2384: an exception in the force callback leaves LAMMPS running on stale
  forces, exit status 0), a log without thermo rows, a non-finite or unchanging PotEng, or a missing restart.

At the end the stage logs are joined into ``log.lammps`` (as one protocol's log reads), and ``fc_chain_result.json``
records each step's status and time. Exit status: 0, or the failing step's code (70 + its index).
"""
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

TRACEBACK = "Traceback (most recent call last)"


SECTIONS = ("Atom Type Labels", "Masses", "Atoms", "Velocities")


def _sections(lines):
    """Index of each data-file section header this driver reads (``Atoms  # atomic`` counts as ``Atoms``)."""
    out = {}
    for i, ln in enumerate(lines[1:], start=1):            # line 0 is the title
        name = " ".join(ln.split("#", 1)[0].split())
        if name in SECTIONS and name not in out:
            out[name] = i
    return out


def _atoms_rows(lines, start):
    i = start + 1
    while i < len(lines) and not lines[i].strip():
        i += 1
    rows = []
    while i < len(lines) and lines[i].strip():
        rows.append(i)
        i += 1
    return rows


def data_to_extxyz(data: Path, elements, out: Path) -> list:
    """An atomic-style LAMMPS data file as extended XYZ; returns the Atoms lines' indices (in file order)."""
    lines = data.read_text(encoding="utf-8").splitlines()
    box = {}
    for ln in lines[:40]:
        w = ln.split("#", 1)[0].split()
        if len(w) == 4 and w[2:] in (["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
            box[w[2][0]] = (float(w[0]), float(w[1]))
        elif len(w) == 6 and w[3:] == ["xy", "xz", "yz"]:
            box["tilt"] = tuple(float(x) for x in w[:3])
    xy, xz, yz = box.get("tilt", (0.0, 0.0, 0.0))
    lx, ly, lz = (box[a][1] - box[a][0] for a in "xyz")
    sec = _sections(lines)
    labels = {}
    if "Atom Type Labels" in sec:
        for j in _atoms_rows(lines, sec["Atom Type Labels"]):
            n, lab = lines[j].split()[:2]
            labels[lab] = int(n)
    rows = _atoms_rows(lines, sec["Atoms"])
    body = []
    for j in rows:
        w = lines[j].split("#", 1)[0].split()
        t = int(w[1]) if w[1].lstrip("-").isdigit() else labels[w[1]]
        x, y, z = (float(v) for v in w[2:5])
        body.append(f"{elements[t - 1]} {x - box['x'][0]:.10f} {y - box['y'][0]:.10f} {z - box['z'][0]:.10f}")
    lat = f"{lx} 0 0 {xy} {ly} 0 {xz} {yz} {lz}"
    out.write_text(f"{len(body)}\nLattice=\"{lat}\" Properties=species:S:1:pos:R:3 pbc=\"T T T\"\n"
                   + "\n".join(body) + "\n", encoding="utf-8")
    return rows


def extxyz_into_data(data: Path, xyz: Path, out: Path) -> None:
    """``data`` with its Atoms positions replaced by the relaxed ones in ``xyz`` (same order), image flags zeroed
    (read_data wraps atoms back into the box)."""
    lines = data.read_text(encoding="utf-8").splitlines()
    rows = _atoms_rows(lines, _sections(lines)["Atoms"])
    x0 = {}
    for ln in lines[:40]:
        w = ln.split("#", 1)[0].split()
        if len(w) == 4 and w[2:] in (["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
            x0[w[2][0]] = float(w[0])
    pos = [ln.split()[1:4] for ln in xyz.read_text(encoding="utf-8").splitlines()[2:] if ln.strip()]
    if len(pos) != len(rows):
        raise SystemExit(f"{xyz}: {len(pos)} atoms, the data file {len(rows)}")
    for j, p in zip(rows, pos):
        w = lines[j].split("#", 1)[0].split()
        x, y, z = (float(p[0]) + x0["x"], float(p[1]) + x0["y"], float(p[2]) + x0["z"])
        lines[j] = " ".join(w[:2] + [f"{x:.6f}", f"{y:.6f}", f"{z:.6f}"] + (["0", "0", "0"] if len(w) >= 8 else []))
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def thermo_rows(log: Path) -> tuple[list, list]:
    """The thermo header and its numeric rows from a LAMMPS log."""
    head, cols, rows = [], [], []
    for ln in log.read_text(encoding="utf-8", errors="replace").splitlines():
        w = ln.split()
        if w and w[0] == "Step":
            head = w
            continue
        if head and len(w) == len(head):
            try:
                row = [float(v) for v in w]
            except ValueError:
                head = []
                continue
            if head != cols:                    # a new thermo block with other columns: keep the latest one's rows
                cols, rows = head, []
            rows.append(row)
        elif head and w and not w[0].lstrip("-").isdigit():
            head = []
    return cols, rows


def check_md(step: dict, out_text: str) -> str | None:
    """Why an MD stage failed, or None."""
    if TRACEBACK in out_text:
        why = "a Python traceback in lmp_fc's output (the model's force callback failed; LAMMPS may have run on " \
              "stale forces)"
        if "OutOfMemoryError" in out_text or "CUDA out of memory" in out_text:
            why += ": the GPU ran out of memory. Export again with activation checkpointing (" \
                   "--fc-activation-checkpointing, or Save GPU memory in the lmp_fc dialog), or on a larger GPU"
        return why
    log = Path(step["log"])
    if not log.exists():
        return f"no {log.name}"
    head, rows = thermo_rows(log)
    if "PotEng" not in head or not rows:
        return f"{log.name} has no thermo rows with PotEng"
    pe = [r[head.index("PotEng")] for r in rows]
    if not all(math.isfinite(v) for v in pe):
        return "PotEng is not finite"
    if len(pe) >= 3 and max(pe) == min(pe):
        return f"PotEng stays at {pe[0]} over {len(pe)} thermo rows: the model's energy is not reaching LAMMPS"
    if not Path(step["restart"]).exists():
        return f"no {step['restart']} at the end of the run"
    return None


def run_minimize(step: dict, chain: dict) -> str | None:
    work = Path(f"min.{step['name']}")
    work.mkdir(exist_ok=True)
    xyz = work / "start.extxyz"
    data_to_extxyz(Path(step["data_in"]), chain["type_elements"], xyz)
    o = chain["options"]
    job = {"action": "run", "kind": "fairchem", "model": str(Path(chain["checkpoint"]).resolve()),
           "device": o["device"], "dtype": "float32", "execution_mode": o.get("execution_mode"),
           "structure": str(xyz.resolve()), "workdir": str(work.resolve()),
           "result": str((work / "result.json").resolve()), "task": "relax",
           "fairchem": {"task": o["task"], "charge": o["charge"], "spin": o["spin"]},
           "params": {"optimizer": "fire", "fmax": step["fmax_eV_A"], "steps": step["steps"], "every": 10}}
    (work / "job.json").write_text(json.dumps(job), encoding="utf-8")
    with open(f"out.{step['name']}.txt", "w", encoding="utf-8") as f:
        rc = subprocess.call([sys.executable, "-I", "ase_worker.py", str(work / "job.json")], stdout=f,
                             stderr=subprocess.STDOUT)
    if rc != 0:
        return f"the ASE minimisation exited with {rc}"
    res = json.loads((work / "result.json").read_text(encoding="utf-8"))
    step["converged"] = bool(res["rows"][-1].get("converged")) if res.get("rows") else False
    step["energy_eV"], step["max_force_eV_A"] = res.get("energy_eV"), res.get("max_force_eV_A")
    extxyz_into_data(Path(step["data_in"]), work / "final.extxyz", Path(step["data_out"]))
    return None


def run_md(step: dict, chain: dict) -> str | None:
    exe = os.environ.get("MOLFORGE_LMP_FC") or chain.get("lmp_fc", "lmp_fc")
    cmd = [exe, "-cp", str(Path.cwd()), "-cn", chain["config"], f"lmp_in={step['input']}", "hydra.run.dir=.",
           "hydra.output_subdir=null"]
    out = Path(f"out.{step['name']}.txt")
    with open(out, "w", encoding="utf-8") as f:
        rc = subprocess.call(cmd, stdout=f, stderr=subprocess.STDOUT)
    text = out.read_text(encoding="utf-8", errors="replace")
    if rc != 0:
        tail = [ln for ln in text.splitlines() if ln.strip()][-3:]
        return f"lmp_fc exited with {rc}: " + " / ".join(tail)
    return check_md(step, text)


def check_checkpoint(chain: dict) -> str | None:
    """The checkpoint the chain names, there and unchanged (its sha256), or why not. On a cluster it is the one copy
    under the job area's ``checkpoints/`` (named by its sha256), uploaded once rather than with every bundle."""
    import hashlib
    p = Path(chain["checkpoint"])
    if not p.is_file():
        return (f"the model checkpoint {p} is not there: upload it once with `molforge cluster upload-checkpoint "
                f"<cluster> {chain['checkpoint_sha256'][:12]}` (molforge submit-bundle does it for you)")
    want = chain.get("checkpoint_sha256")
    if want:
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for block in iter(lambda: f.read(1 << 22), b""):
                h.update(block)
        if h.hexdigest() != want:
            return f"the model checkpoint {p} has sha256 {h.hexdigest()}, not {want}: upload it again"
    return None


def main() -> int:
    chain = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    result = {"steps": []}
    code = 0
    why = check_checkpoint(chain)
    if why:
        print(f"MolForge: {why}", flush=True)
        result["error"] = why
        Path("fc_chain_result.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
        return 69
    for k, step in enumerate(chain["steps"]):
        t0 = time.time()
        print(f"MolForge: step {step['name']} ({step['kind']}: {step.get('title', '')})", flush=True)
        why = (run_minimize if step["kind"] == "minimize" else run_md)(step, chain)
        rec = {k2: v for k2, v in step.items() if k2 != "text"}
        rec.update(seconds=round(time.time() - t0, 1), status="failed" if why else "completed")
        if why:
            rec["error"] = why
        result["steps"].append(rec)
        Path("fc_chain_result.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
        if why:
            print(f"MolForge: step {step['name']} failed: {why}", flush=True)
            code = 70 + k
            break
    logs = [Path(s["log"]) for s in chain["steps"] if s["kind"] == "md" and Path(s["log"]).exists()]
    with open("log.lammps", "w", encoding="utf-8") as f:
        for p in logs:
            f.write(p.read_text(encoding="utf-8", errors="replace"))
    return code


if __name__ == "__main__":
    sys.exit(main())
