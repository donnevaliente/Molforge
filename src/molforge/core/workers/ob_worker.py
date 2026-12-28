"""Isolated Open Babel worker process (ADR-0016: GPL-2.0-only Open Babel is never imported into the
GUI process). Protocol: one JSON request on stdin, JSON lines on stdout.

Request:  {"op": "optimize", "molblock": str, "ff": "uff"|"mmff94"|"gaff", "steps": int, "every": int,
           "algorithm": "cg"|"sd", "econv": float}
Replies:  {"frame": i, "step": n, "energy": E, "unit": "kJ/mol", "positions": [[x,y,z],...]}  (streamed)
          {"done": true, "energy": E, "unit": ..., "positions": ..., "converged": bool}
          {"error": "message"}
Run: python -m molforge.core.workers.ob_worker
"""
from __future__ import annotations

import json
import os
import sys


def _emit(obj) -> None:
    sys.stdout.write(json.dumps(obj) + "\n")
    sys.stdout.flush()


def _positions(mol) -> list[list[float]]:
    from openbabel import openbabel as ob
    return [[a.GetX(), a.GetY(), a.GetZ()] for a in ob.OBMolAtomIter(mol)]


def _data_dir() -> None:
    """Point Open Babel at its data. The Windows wheel sets BABEL_DATADIR to an empty folder and keeps the data in
    bin/data (docs/environment.md); the Linux and macOS wheels set it correctly themselves (share/openbabel/<ver>).
    2026-11-27: overriding it everywhere broke UFF on Linux ("UFF setup failed", CI)."""
    # conda-forge's Open Babel (MolForge's own environment, Phase 5.5) is set up by activation scripts, which a Python
    # started directly does not run: its plugins (*.obf) are in <env>/Library/bin (Windows) and its data in
    # <env>/share/openbabel; set both before Open Babel loads its plugins
    plug = os.path.join(sys.prefix, "Library", "bin")
    if os.path.isfile(os.path.join(plug, "formats_common.obf")):
        os.environ["BABEL_LIBDIR"] = plug
        os.environ["PATH"] = plug + os.pathsep + os.environ.get("PATH", "")
        data = os.path.join(sys.prefix, "share", "openbabel")
        if os.path.isfile(os.path.join(data, "UFF.prm")):
            os.environ["BABEL_DATADIR"] = data
        return
    import openbabel
    win = os.path.join(os.path.dirname(openbabel.__file__), "bin", "data")
    if os.path.isfile(os.path.join(win, "UFF.prm")):
        os.environ["BABEL_DATADIR"] = win
        return
    # conda-forge's Open Babel (MolForge's own environment, Phase 5.5) sets BABEL_DATADIR in an activation script,
    # which a Python started directly does not run: its data is in <env>/share/openbabel (Library/ on Windows)
    if not os.path.isfile(os.path.join(os.environ.get("BABEL_DATADIR", ""), "UFF.prm")):
        for cand in (os.path.join(sys.prefix, "share", "openbabel"),
                     os.path.join(sys.prefix, "Library", "share", "openbabel")):
            if os.path.isfile(os.path.join(cand, "UFF.prm")):
                os.environ["BABEL_DATADIR"] = cand
                return


def optimize(req: dict) -> None:
    _data_dir()
    from openbabel import openbabel as ob

    conv = ob.OBConversion()
    conv.SetInFormat("mdl")
    mol = ob.OBMol()
    if not conv.ReadString(mol, req["molblock"]):
        _emit({"error": "Open Babel could not read the molecule"})
        return
    name = req.get("ff", "uff").lower()
    ff = ob.OBForceField.FindForceField(name)
    if ff is None:
        _emit({"error": f"force field {name!r} not available"})
        return
    if not ff.Setup(mol):
        # A failed Setup still yields plausible-looking fallback types; never continue silently.
        _emit({"error": f"{name.upper()} setup failed (missing parameters or atom types)"})
        return
    unit = ff.GetUnit()
    steps, every = int(req.get("steps", 500)), max(1, int(req.get("every", 10)))
    econv = float(req.get("econv", 1e-6))
    algo = req.get("algorithm", "cg")
    if algo == "sd":
        ff.SteepestDescentInitialize(steps, econv)
        take = ff.SteepestDescentTakeNSteps
    else:
        ff.ConjugateGradientsInitialize(steps, econv)
        take = ff.ConjugateGradientsTakeNSteps
    _emit({"frame": 0, "step": 0, "energy": ff.Energy(), "unit": unit, "positions": _positions_ff(ff, mol)})
    done, frame, converged = 0, 0, False
    while done < steps:
        n = min(every, steps - done)
        more = take(n)
        done += n
        frame += 1
        _emit({"frame": frame, "step": done, "energy": ff.Energy(), "unit": unit, "positions": _positions_ff(ff, mol)})
        if not more:
            converged = True
            break
    ff.GetCoordinates(mol)
    _emit({"done": True, "energy": ff.Energy(), "unit": unit, "positions": _positions(mol), "converged": converged,
           "force_field": name})


def _positions_ff(ff, mol) -> list[list[float]]:
    ff.GetCoordinates(mol)
    return _positions(mol)


def convert(req: dict) -> None:
    """Read ``text`` in Open Babel format ``in`` and write it as ``out`` (default SDF), every molecule of a
    multi-molecule file. ``addh``: add hydrogens (all, not only polar; no pH model). Open Babel's readers
    for formats without bonds (xyz, pdb without CONECT) connect atoms by distance and perceive bond orders
    themselves; ``perceive`` forces that on formats that carry bonds too."""
    _data_dir()
    from openbabel import openbabel as ob

    conv = ob.OBConversion()
    if not conv.SetInFormat(req["in"]):
        _emit({"error": f"Open Babel has no reader for {req['in']!r}"})
        return
    conv.SetOutFormat(req.get("out", "sdf"))
    mol = ob.OBMol()
    out, n = [], 0
    more = conv.ReadString(mol, req["text"])
    while more:
        # a record without atoms is not a structure, and some readers (txt: every line is a title) return empty records
        # for ever at the end of the text: the first one ends the file (2026-12-26: importing a .txt hung for 10 min)
        if mol.NumAtoms() == 0:
            break
        n += 1
        if req.get("perceive"):
            mol.ConnectTheDots()
            mol.PerceiveBondOrders()
        added = 0
        if req.get("addh"):
            before = mol.NumAtoms()
            # readers of coordinate-only formats leave every implicit-H count at 0: fill typical valences first
            for a in ob.OBMolAtomIter(mol):
                if a.GetAtomicNum() != 1 and a.GetImplicitHCount() == 0:
                    ob.OBAtomAssignTypicalImplicitHydrogens(a)
            mol.AddHydrogens(False, False)
            added = mol.NumAtoms() - before
        out.append({"text": conv.WriteString(mol), "added_h": added, "title": mol.GetTitle(),
                    "charge": mol.GetTotalCharge()})
        mol = ob.OBMol()
        more = conv.Read(mol)
    if not n:
        _emit({"error": f"Open Babel found no structure in the file, read as {req['in']}"})
        return
    _emit({"done": True, "molecules": out})


def main() -> None:
    try:
        req = json.loads(sys.stdin.read())
        if req.get("op") == "optimize":
            optimize(req)
        elif req.get("op") == "convert":
            convert(req)
        else:
            _emit({"error": f"unknown op {req.get('op')!r}"})
    except Exception as e:  # report, never crash silently
        _emit({"error": f"{type(e).__name__}: {e}"})


if __name__ == "__main__":
    main()
