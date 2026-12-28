"""OPLS-AA typing with foyer, run in foyer's own environment (ADR-0022 §5: an optional dependency in its own process;
``tools/.pixi/envs/foyer``). It does not import MolForge.

    <foyer python> foyer_worker.py IN.json OUT.json

IN.json: ``{"name", "elements": [atomic numbers], "positions": [[x, y, z] A], "bonds": [[i, j], ...]}``.
OUT.json: every atom's type and class, charge, sigma (A) and epsilon (kcal/mol); every bond, angle and Ryckaert-Bellemans
torsion with its parameters (parmed's units: kcal/mol, A, degrees; bonds and angles in the AMBER form E = k (x - x0)^2);
for each, the line of foyer's ``oplsaa.xml`` it came from; the impropers foyer could not parametrise; and the
non-bonded conventions the file states (combining rule, 1-4 scales). Errors are returned, not raised.
"""
from __future__ import annotations

import hashlib
import json
import sys
import traceback
import warnings


def _xml_index(path: str) -> dict:
    """Source lines of the force field's entries: types, non-bonded, bonds, angles and RB propers by class."""
    from lxml import etree
    root = etree.parse(path).getroot()
    idx = {"type": {}, "class": {}, "nb": {}, "bond": [], "angle": [], "rb": []}
    for t in root.iter("Type"):
        idx["type"][t.get("name")] = {"line": t.sourceline, "class": t.get("class"), "desc": t.get("desc", ""),
                                      "doi": t.get("doi", "")}
    for a in root.iter("Atom"):
        if a.get("type"):
            idx["nb"][a.get("type")] = a.sourceline
    for b in root.iter("Bond"):
        idx["bond"].append(((b.get("class1") or b.get("type1"), b.get("class2") or b.get("type2")), b.sourceline))
    for a in root.iter("Angle"):
        idx["angle"].append(((a.get("class1") or a.get("type1"), a.get("class2") or a.get("type2"),
                              a.get("class3") or a.get("type3")), a.sourceline))
    rb = root.find("RBTorsionForce")
    if rb is not None:
        for p in rb.iter("Proper"):
            idx["rb"].append((tuple(p.get(f"class{k}") if p.get(f"class{k}") is not None else p.get(f"type{k}")
                                    for k in range(1, 5)), p.sourceline))
    return idx


def _line(entries, names: tuple, types: tuple) -> int | None:
    """The first entry whose classes (or types; "" a wildcard) match the term in either direction: OpenMM's order of
    preference is the file's order for equal specificity, exact matches before wildcards."""
    best = None
    for key, line in entries:
        for cand, tps in ((names, types), (names[::-1], types[::-1])):
            ok, wild = True, 0
            for k, c, t in zip(key, cand, tps):
                if k in ("", None):
                    wild += 1
                elif k not in (c, t):
                    ok = False
                    break
            if ok and (best is None or wild < best[0]):
                best = (wild, line)
    return best[1] if best else None


def run(inp: dict) -> dict:
    warnings.filterwarnings("ignore")
    import foyer
    import parmed
    from foyer import Forcefield
    out = {"foyer_version": foyer.__version__, "parmed_version": parmed.__version__, "errors": [], "warnings": []}
    ff = Forcefield(name="oplsaa")
    import os
    xml = os.path.join(os.path.dirname(foyer.__file__), "forcefields", "xml", "oplsaa.xml")
    out["xml"] = xml
    with open(xml, "rb") as f:
        out["xml_sha256"] = hashlib.sha256(f.read()).hexdigest()
    out["ff_name"], out["ff_version"] = ff.name, ff.version
    s = parmed.Structure()
    for k, (z, xyz) in enumerate(zip(inp["elements"], inp["positions"])):
        a = parmed.Atom(name=f"{parmed.periodic_table.Element[int(z)]}{k + 1}", atomic_number=int(z))
        a.xx, a.xy, a.xz = (float(v) for v in xyz)
        s.add_atom(a, "MOL", 1)
    for i, j in inp["bonds"]:
        s.bonds.append(parmed.Bond(s.atoms[int(i)], s.atoms[int(j)]))
    caught = []

    class _Grab:                                      # foyer logs the improper count as a warning
        def write(self, m):
            caught.append(m)
    import logging
    h = logging.StreamHandler(_Grab())
    logging.getLogger("foyer").addHandler(h)
    try:
        t = ff.apply(s, assert_bond_params=True, assert_angle_params=True, assert_dihedral_params=True,
                     assert_improper_params=False)
    except Exception as e:                            # typing or a missing parameter: reported, not raised
        out["errors"].append(f"{type(e).__name__}: {e}")
        return out
    idx = _xml_index(xml)
    cls = {n: v["class"] for n, v in idx["type"].items()}
    out["atoms"] = [{"type": a.type, "class": cls.get(a.type), "charge": float(a.charge),
                     "sigma": float(a.atom_type.sigma), "epsilon": float(a.atom_type.epsilon),
                     "mass": float(a.atom_type.mass), "line": idx["type"].get(a.type, {}).get("line"),
                     "nb_line": idx["nb"].get(a.type), "desc": idx["type"].get(a.type, {}).get("desc", ""),
                     "doi": idx["type"].get(a.type, {}).get("doi", "")} for a in t.atoms]

    def names(atoms):
        return tuple(cls.get(a.type) for a in atoms), tuple(a.type for a in atoms)
    out["bonds"] = [{"atoms": [b.atom1.idx, b.atom2.idx], "k": float(b.type.k), "r0": float(b.type.req),
                     "line": _line(idx["bond"], *names((b.atom1, b.atom2)))} for b in t.bonds]
    out["angles"] = [{"atoms": [a.atom1.idx, a.atom2.idx, a.atom3.idx], "k": float(a.type.k),
                      "theta0": float(a.type.theteq), "line": _line(idx["angle"], *names((a.atom1, a.atom2, a.atom3)))}
                     for a in t.angles]
    out["rb"] = [{"atoms": [d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx],
                  "c": [float(d.type.c0), float(d.type.c1), float(d.type.c2), float(d.type.c3), float(d.type.c4),
                        float(d.type.c5)],
                  "line": _line(idx["rb"], *names((d.atom1, d.atom2, d.atom3, d.atom4)))} for d in t.rb_torsions]
    out["periodic"] = [{"atoms": [d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx], "improper": bool(d.improper)}
                       for d in t.dihedrals]
    out["impropers_unparametrised"] = sum(1 for m in caught if "impropers" in m and "Parameterized impropers: 0" in m)
    out["foyer_messages"] = [m.strip() for m in caught if m.strip()]
    d = t.defaults
    out["combining_rule"] = t.combining_rule
    out["lj14"], out["coul14"] = float(d.fudgeLJ), float(d.fudgeQQ)
    out["net_charge"] = float(sum(a.charge for a in t.atoms))
    if inp.get("energies"):
        out["energies_kcal_mol"] = _energies(t)
    return out


def _energies(t) -> dict:
    """Single-point energy per term of the typed molecule in OpenMM, no cutoff (the reference MolForge's LAMMPS files
    are checked against): bonds, angles, RB torsions, periodic torsions, non-bonded (LJ + Coulomb with the 1-4
    exceptions)."""
    import openmm
    from openmm import app, unit
    system = t.createSystem(nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    names = {}
    for k, f in enumerate(system.getForces()):
        f.setForceGroup(k)
        names[k] = type(f).__name__
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(t.positions)
    out = {}
    for k, n in names.items():
        e = ctx.getState(getEnergy=True, groups={k}).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
        out[n] = out.get(n, 0.0) + float(e)
    return out


if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    try:
        with open(src, encoding="utf-8") as f:
            result = run(json.load(f))
    except Exception:                                 # the caller reads the error from the file
        result = {"errors": [traceback.format_exc()]}
    with open(dst, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=1)
