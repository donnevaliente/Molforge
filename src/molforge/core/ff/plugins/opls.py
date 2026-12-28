"""OPLS-AA through foyer (ADR-0022 step 2; user, 2026-11-24: foyer the default route).

**Typing** runs in foyer's own environment (``tools/.pixi/envs/foyer``, installed by ``bootstrap_tools.py foyer``) as a
separate process (``ff/foyer_worker.py``): SMARTS-based atom types from foyer's ``oplsaa.xml``, and every bond, angle and
torsion parameter with the file line it came from. A molecule foyer cannot type, or a term it has no parameter for, is
an error: nothing is estimated (the source has no penalty tiers).

**Data and terms (read 2026-11-24).** foyer is MIT. Its ``oplsaa.xml`` says its atom types are "imported from the
gromacs atomtypes file" (``share/top/oplsaa.ff/atomtypes.atp`` at GROMACS commit aa66efd); GROMACS's COPYING puts the
whole package under the LGPL-2.1-or-later, with no separate notice on the OPLS files. MolForge does not bundle either: the
file arrives with foyer from conda-forge, and its sha256 is recorded with every typed molecule.

**Conventions** (GROMACS ``oplsaa.ff/forcefield.itp`` [defaults]: comb-rule 3, fudgeLJ 0.5, fudgeQQ 0.5; foyer's
NonbondedForce coulomb14scale and lj14scale 0.5, combining_rule geometric):

* geometric mixing of sigma and epsilon (``pair_modify mix geometric``);
* 1-4 LJ and Coulomb scaled by 0.5 (``special_bonds lj/coul 0.0 0.0 0.5``);
* bonds and angles ``harmonic`` (parmed gives them in the AMBER form E = K (x - x0)^2, kcal/mol and A, which is LAMMPS's);
* torsions: foyer's Ryckaert-Bellemans C0..C5 (psi = phi - 180) converted exactly to ``dihedral_style opls`` K1..K4,
  K1 = -2 C1 - 3/2 C3, K2 = -C2 - C4, K3 = -C3/2, K4 = -C4/4, which needs C5 = 0 and C0 + ... + C4 = 0 (the
  Fourier form has no constant at phi = 180); a torsion that is not of that form is an error;
* no impropers: foyer's ``oplsaa.xml`` has none (GROMACS defines OPLS-AA impropers in residue topologies, not by atom
  type), so sp2 centres are kept planar by their torsions only; each typed molecule says how many it has;
* charges: the published atom-type charges from the same file; their sum must be an integer.

The non-bonded cutoff and the tail correction are chosen per box by ``ff/nonbonded.py``, as for GAFF2.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np

from .base import Conventions, ForceFieldError, ForceFieldPlugin, Source

OPLS_CITATION = ("Jorgensen, Maxwell, Tirado-Rives, J. Am. Chem. Soc. 1996, 118, 11225-11236 (OPLS-AA); typed with "
                 "foyer: Klein, Summers, Thompson, Gilmer, McCabe, Cummings, Sallai, Iacovella, Comput. Mater. Sci. 2019 "
                 "(arXiv:1812.06779)")
OPLS_SOURCE = ("OPLS-AA conventions from GROMACS share/top/oplsaa.ff/forcefield.itp [defaults] (comb-rule 3, fudgeLJ 0.5, "
               "fudgeQQ 0.5) and foyer oplsaa.xml; Ryckaert-Bellemans torsions converted exactly to dihedral_style opls; "
               "non-bonded cutoff and dispersion correction chosen per box")
OPLS_CONVENTIONS = Conventions(
    units="real", atom_style="full", bond_style="harmonic", angle_style="harmonic", dihedral_style="opls",
    improper_style="harmonic", pair_style="lj/cut/coul/long 10.0", mix="geometric",
    special_bonds="lj/coul 0.0 0.0 0.5", lj_14=0.5, coul_14=0.5, kspace_style="pppm 1.0e-4", tail="bulk",
    source=OPLS_SOURCE)
NATIVE_CHARGES = "opls"
HEADER_NOTES = ["# Every line ends with its provenance: <source>:<line> (foyer's oplsaa.xml). OPLS-AA has no estimated",
                "# terms: a molecule foyer cannot type completely is refused."]
TOL = 1e-6


def rb_to_opls(c: list[float]) -> tuple[float, float, float, float]:
    """Ryckaert-Bellemans C0..C5 (kcal/mol, psi = phi - 180) -> LAMMPS ``dihedral_style opls`` K1..K4 (kcal/mol), exactly;
    ValueError when the torsion has no OPLS Fourier form."""
    c0, c1, c2, c3, c4, c5 = (float(x) for x in c)
    if abs(c5) > TOL or abs(c0 + c1 + c2 + c3 + c4) > 1e-4:
        raise ValueError(f"RB torsion {c} has no OPLS Fourier form (needs C5 = 0 and C0+...+C4 = 0)")
    return (-2.0 * c1 - 1.5 * c3, -c2 - c4, -0.5 * c3, -0.25 * c4)


def _which_atom(system, error: str) -> str:
    """The atom a foyer error names, as the Force Field view numbers it (from 1) with its neighbours and ring.
    foyer numbers atoms from 0 ("Found no types for atom numbered 9": DGEBA's epoxide CH carbon, atom 10 here); its
    oplsaa.xml has no SMARTS rule for some groups, and MolForge adds none."""
    import re
    m = re.search(r"atom (?:numbered )?(\d+)", error)
    if not m or int(m.group(1)) >= system.n_atoms:
        return ""
    i = int(m.group(1))
    sym = system.symbols()
    nb = system.neighbors()
    ring = ""
    try:
        from ...build.rdkit_bridge import rdkit_from_system
        mol = rdkit_from_system(system)     # kept: a temporary's ring info is empty once the molecule is freed
        sizes = sorted({len(r) for r in mol.GetRingInfo().AtomRings() if i in r})
        ring = f", in a {'- and '.join(map(str, sizes))}-membered ring" if sizes else ""
    except Exception:                       # the description is a courtesy; the error stands without it
        pass
    what = "more than one type matches it" if "multiple types" in error else "foyer's oplsaa.xml has no type for it"
    return f"atom {i + 1} ({sym[i]} bonded to {', '.join(sym[j] + str(j + 1) for j in sorted(nb[i]))}{ring}): {what}"


OPLS_FIX = ("OPLS-AA (foyer's oplsaa.xml) covers common organic groups and a few ions; MolForge adds no rules to it. "
            "Use GAFF2 for other organic molecules, or UFF or DREIDING for elements OPLS-AA lacks (Si, B, metals).")
TYPE_CHARGE_SUM = "the OPLS-AA atom-type charges of"
NON_NATIVE_FIX = "Use charges not native to OPLS-AA (RESP or CHELPG, labelled)"


def _trigonal_centres(system) -> int:
    """C and N atoms with three neighbours that are sp2 (planar). 2026-12-02: every N with three neighbours was counted,
    so IPDA and DETA (sp3 amines only) were said to have trigonal centres without an improper."""
    nbs = system.neighbors()
    el = system.atoms["element"]
    try:
        from rdkit import Chem

        from ...build.rdkit_bridge import rdkit_from_system
        mol = rdkit_from_system(system)
        sp2 = [a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP2 for a in mol.GetAtoms()]
    except Exception:                           # without RDKit's view: carbons with three neighbours only
        sp2 = [int(e) == 6 for e in el]
    return sum(1 for i, nb in enumerate(nbs) if int(el[i]) in (6, 7) and len(nb) == 3 and sp2[i])


def _clean(x: float) -> float:
    """Round away float noise from the conversion (1e-12) so equal parameters give one type."""
    r = round(float(x), 10)
    return 0.0 if r == 0 else r


class OplsAA(ForceFieldPlugin):
    id = "oplsaa"
    name = "OPLS-AA"
    version = "foyer 1.3.0 / oplsaa.xml 0.1.0"
    family = "opls"
    citation = OPLS_CITATION
    licence = "foyer MIT; oplsaa.xml from GROMACS share/top/oplsaa.ff (GROMACS: LGPL-2.1-or-later); not bundled"
    combines_with = ()            # OPLS-AA + TIP3P/TIP4P needs a citation that defines it (ADR-0022 §4): refused

    def conventions(self) -> Conventions:
        return OPLS_CONVENTIONS

    def sources(self) -> list[Source]:
        return [Source("oplsaa.xml (foyer 1.3.0)", url="https://github.com/mosdef-hub/foyer (conda-forge foyer 1.3.0)",
                       bundled=False, licence=self.licence)]

    def requires(self) -> dict:
        r = super().requires()
        r["tools"] = ["foyer (tools/.pixi/envs/foyer)"]
        r["styles"]["improper"] = []                       # none are written
        return r

    def charge_methods(self) -> dict[str, str]:
        return {NATIVE_CHARGES: "OPLS-AA atom-type charges (foyer oplsaa.xml; the published values)"}

    def non_native_charge_methods(self) -> dict[str, str]:
        from ..charges import METHODS
        return {k: v for k, v in METHODS.items() if k != "gasteiger"}

    def type(self, system, allow_analogs: bool = False, workdir=None, allow_equivalents: bool = True):
        from ... import tools
        from ...model.system import Provenance, TypeRow, TypeTable
        from ..gaff import Issue, TypingResult
        exe = tools.foyer().require()
        wd = (Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_foyer_"))).resolve()
        wd.mkdir(parents=True, exist_ok=True)
        inp = {"name": system.name, "elements": [int(z) for z in system.atoms["element"]],
               "positions": np.asarray(system.positions, float).tolist(),
               "bonds": np.asarray(system.topology["bonds"]["atoms"]).tolist()}
        (wd / "foyer_in.json").write_text(json.dumps(inp), encoding="utf-8")
        worker = Path(__file__).resolve().parent.parent / "foyer_worker.py"
        r = tools.run([exe, "-I", worker, wd / "foyer_in.json", wd / "foyer_out.json"], cwd=wd, timeout=600)
        if not (wd / "foyer_out.json").exists():
            raise ForceFieldError(f"foyer did not run (exit {r.returncode}): {(r.stdout + r.stderr)[-800:]}")
        out = json.loads((wd / "foyer_out.json").read_text(encoding="utf-8"))
        res = TypingResult(system, workdir=wd)
        if out.get("errors"):
            for e in out["errors"]:
                first = e.splitlines()[0]
                why = ("an atom matches more than one OPLS-AA type" if "multiple types" in e else
                       "an atom has no OPLS-AA type" if "Found no types" in e else first)
                where = _which_atom(system, e)       # no fix=: that field is for an opt-in the view can apply
                res.issues.append(Issue("error", f"OPLS-AA cannot type {system.name}: {why}",
                                        f"{where}. {OPLS_FIX}" if where else OPLS_FIX))
            return res
        src = f"oplsaa.xml (foyer {out['foyer_version']})"
        sha = out["xml_sha256"]

        def prov(line, note=None):
            return Provenance(src, line, sha, OPLS_CITATION, False, note)
        # ---- atoms: type, LJ, charge
        at = TypeTable()
        labels = []
        for a in out["atoms"]:
            labels.append(a["type"])
            at.get_or_add(TypeRow(a["type"], (a["epsilon"], a["sigma"]), "lj", a["mass"],
                                  prov(a["nb_line"], f"{a['class']}: {a['desc']}" if a["desc"] else a["class"])))
        system.types["atom"] = at
        system.set_column("type", np.array([at.index(t) for t in labels], np.int32))
        # the per-atom type column keeps its historical name: every network and reaction tool reads gaff_type
        system.set_column("gaff_type", np.array(labels, dtype=object))
        system.atoms["charge"] = np.array([a["charge"] for a in out["atoms"]], float)
        cls = [a["class"] for a in out["atoms"]]

        def label(atoms):
            names = [cls[i] for i in atoms]
            return "-".join(names if names <= names[::-1] else names[::-1])
        # ---- bonds and angles in the order of the System's topology
        system.perceive_topology()
        for kind, key, style, vals in (("bonds", "bonds", "harmonic", ("k", "r0")),
                                       ("angles", "angles", "harmonic", ("k", "theta0"))):
            terms = {tuple(t["atoms"]): t for t in out[key]}
            topo = system.topology[kind]
            tt, types = TypeTable(), []
            for row in topo["atoms"]:
                t = terms.get(tuple(int(x) for x in row)) or terms.get(tuple(int(x) for x in row[::-1]))
                if t is None:
                    res.issues.append(Issue("error", f"no OPLS-AA {kind[:-1]} parameter for {label(list(row))}",
                                            f"atoms {'-'.join(str(int(x) + 1) for x in row)}"))
                    types.append(tt.get_or_add(TypeRow(label(list(row)), (0.0, 0.0), style)))
                    continue
                types.append(tt.get_or_add(TypeRow(label(list(row)), (t[vals[0]], t[vals[1]]), style,
                                                   provenance=prov(t["line"]))))
            topo["type"] = np.array(types, np.int32)
            system.types[kind[:-1]] = tt
        # ---- torsions: RB -> opls
        terms = {tuple(t["atoms"]): t for t in out["rb"]}
        d = system.topology["dihedrals"]
        tt, types = TypeTable(), []
        for row in d["atoms"]:
            t = terms.get(tuple(int(x) for x in row)) or terms.get(tuple(int(x) for x in row[::-1]))
            lab = label(list(row))
            if t is None:
                res.issues.append(Issue("error", f"no OPLS-AA torsion parameter for {lab}",
                                        f"atoms {'-'.join(str(int(x) + 1) for x in row)}"))
                types.append(tt.get_or_add(TypeRow(lab, (0.0, 0.0, 0.0, 0.0), "opls")))
                continue
            try:
                k = tuple(_clean(x) for x in rb_to_opls(t["c"]))
            except ValueError as e:
                res.issues.append(Issue("error", f"{lab}: {e}"))
                k = (0.0, 0.0, 0.0, 0.0)
            # one type per distinct parameter set; the label is the class quadruple
            lab_k = lab if lab not in tt.labels() or tt[tt.index(lab)].params == k else f"{lab}#{len(tt) + 1}"
            types.append(tt.get_or_add(TypeRow(lab_k, k, "opls", provenance=prov(t["line"], "RB torsion converted "
                                                                                   "exactly to dihedral_style opls"))))
        d["type"] = np.array(types, np.int32)
        system.types["dihedral"] = tt
        system.set_impropers([])
        system.types["improper"] = TypeTable()
        trig = _trigonal_centres(system)
        if trig:
            res.issues.append(Issue("info", f"{trig} trigonal C/N centre(s) without an improper: foyer's oplsaa.xml has "
                                            "no impropers, so planarity comes from the torsions alone"))
        net = float(np.sum(system.atoms["charge"]))
        if abs(net - round(net)) > 1e-4:
            # 2026-12-02: DDM (aromatic NH2 typed as an aliphatic amine, opls_900) and bisphenol A (its C(CH3)2
            # bridge a plain alkane C beside two ipso carbons at -0.115 e)
            res.issues.append(Issue("error", f"{TYPE_CHARGE_SUM} {system.name} sum to {net:+.4f} e, not an integer: "
                                             "a type is used outside the group it was fitted in (the atom table gives "
                                             "each atom's type and charge); foyer's oplsaa.xml has no better type for "
                                             "that group and MolForge adds none", fix=NON_NATIVE_FIX))
        system.meta["styles"] = OPLS_CONVENTIONS.styles()
        system.meta["styles_source"] = OPLS_SOURCE
        system.meta["forcefield"] = {"name": "OPLS-AA", "file": src, "sha256": sha, "citation": OPLS_CITATION,
                                     "plugin": self.id, "plugin_version": f"foyer {out['foyer_version']}",
                                     "header_notes": HEADER_NOTES, "combining_rule": out["combining_rule"],
                                     "lj14": out["lj14"], "coul14": out["coul14"]}
        system.meta["charges"] = {"method": "OPLS-AA atom-type charges (foyer oplsaa.xml)",
                                  "note": "the published per-type charges; not fitted to this molecule"}
        system.meta["opls_types"] = [{"type": a["type"], "class": a["class"], "desc": a["desc"], "doi": a["doi"]}
                                     for a in out["atoms"]]
        if out["lj14"] != 0.5 or out["coul14"] != 0.5 or out["combining_rule"] != "geometric":
            res.issues.append(Issue("error", f"foyer's file states {out['combining_rule']} mixing and 1-4 scales "
                                             f"{out['lj14']}/{out['coul14']}, not the OPLS-AA conventions this plugin "
                                             "writes"))
        return res


def energy_check(system, workdir, tol_kcal: float = 1e-3) -> dict:
    """The reference check of this plugin's LAMMPS output (ADR-0022 §2: each convention row checked against the
    force field's own reference): the single-point energy per term of ``system`` (typed by this plugin) from MolForge's
    data and parameter files in LAMMPS, against OpenMM on foyer's own typed structure (``foyer_worker``, no cutoff).
    LAMMPS runs in a 200 A box with plain cutoff Coulomb and LJ at 90 A (every intramolecular pair, no image within
    reach), the plugin's special_bonds and mixing. Returns both sets and their differences; ``ok`` when every term
    agrees within ``tol_kcal`` (kcal/mol)."""
    import re

    from ... import tools
    from ...io.lammps_data import write_data
    from ...model.system import Cell
    from ..lammps_params import write_params
    wd = Path(workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    s = system.copy()
    centre = np.asarray(s.positions, float).mean(axis=0)
    s.atoms["position"] = np.asarray(s.positions, float) - centre + 100.0
    s.cell = Cell.orthorhombic(200.0, 200.0, 200.0)
    write_data(s, wd / "check.data", "full")
    write_params(s, wd / "check.params")
    c = OPLS_CONVENTIONS
    has_imp = len(s.types["improper"]) > 0
    lines = [f"units {c.units}", f"atom_style {c.atom_style}", f"bond_style {c.bond_style}",
             f"angle_style {c.angle_style}", f"dihedral_style {c.dihedral_style}",
             *( [f"improper_style {c.improper_style}"] if has_imp else []),
             "pair_style lj/cut/coul/cut 90.0", f"pair_modify mix {c.mix}", f"special_bonds {c.special_bonds}",
             "read_data check.data", "include check.params",
             "thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul", "thermo_modify format float %.10f",
             "run 0"]
    (wd / "check.in").write_text("\n".join(lines) + "\n", encoding="utf-8")
    r = tools.run([tools.lammps().require(), "-in", "check.in", "-log", "check.log", "-screen", "none"], cwd=wd,
                  timeout=300)
    log = (wd / "check.log").read_text(encoding="utf-8", errors="replace") if (wd / "check.log").exists() else ""
    m = re.search(r"Step\s+PotEng\s+E_bond\s+E_angle\s+E_dihed\s+E_impro\s+E_vdwl\s+E_coul\s*\n\s*0\s+(.+)", log)
    if not m:
        raise ForceFieldError(f"the LAMMPS single point did not run (exit {r.returncode}); see {wd / 'check.log'}")
    pe, eb, ea, ed, ei, ev, ec = (float(x) for x in m.group(1).split()[:7])
    lmp = {"bond": eb, "angle": ea, "torsion": ed + ei, "nonbonded": ev + ec, "total": pe}
    inp = {"name": s.name, "elements": [int(z) for z in system.atoms["element"]],
           "positions": np.asarray(system.positions, float).tolist(),
           "bonds": np.asarray(system.topology["bonds"]["atoms"]).tolist(), "energies": True}
    (wd / "ref_in.json").write_text(json.dumps(inp), encoding="utf-8")
    worker = Path(__file__).resolve().parent.parent / "foyer_worker.py"
    tools.run([tools.foyer().require(), "-I", worker, wd / "ref_in.json", wd / "ref_out.json"], cwd=wd, timeout=600)
    ref = json.loads((wd / "ref_out.json").read_text(encoding="utf-8"))
    if ref.get("errors"):
        raise ForceFieldError(f"OpenMM reference failed: {ref['errors'][0][:300]}")
    e = ref["energies_kcal_mol"]
    omm = {"bond": e.get("HarmonicBondForce", 0.0), "angle": e.get("HarmonicAngleForce", 0.0),
           "torsion": e.get("RBTorsionForce", 0.0) + e.get("PeriodicTorsionForce", 0.0),
           # parmed puts geometric-combined LJ in a CustomNonbondedForce (and 1-4 pairs, where used, in a
           # CustomBondForce): all of them are the non-bonded energy
           "nonbonded": sum(v for k, v in e.items() if "Nonbonded" in k or k == "CustomBondForce")}
    omm["total"] = sum(omm.values())
    diff = {k: lmp[k] - omm[k] for k in omm}
    return {"lammps": lmp, "openmm": omm, "difference": diff, "tolerance_kcal_mol": tol_kcal,
            "ok": all(abs(v) <= tol_kcal for v in diff.values()), "openmm_forces": e}
