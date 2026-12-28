"""DREIDING, the generic force field of Mayo, Olafson and Goddard (ADR-0043; user, 2026-12-12: UFF first, then
Dreiding, with MolForge's own typing rules from the paper).

**Source.** Mayo, Olafson, Goddard, *J. Phys. Chem.* 1990, 94, 8897-8909. Every number below is the paper's:
bond radii and angles from Table I, van der Waals R0 and D0 from Table II, force constants from Table III and
eq 7, 9, 12 and 29, torsions from eq 14-23 (Table IV). Typing follows the paper's description of the labels
(section II.A and footnote 8); the rules are MolForge's own, as for PCFF, and are listed in ``type_atom``.

**The paper's tested standard** (its Tables VIII-XI: "harmonic form of bond stretch, the harmonic theta form (11)
for angle bend, the single term torsional form (13), the spectroscopic inversion (29), the Lennard-Jones 12-6
nonbond form, and no charges"). Section D introduces the cosine-harmonic angle (10a) as the form "all angle bend
terms are taken of", but every result the paper reports uses harmonic θ, so MolForge writes harmonic θ:

* bonds: E = ½ k (r − r0)², k = 700 n (kcal/mol)/Å² for bond order n (1.5 for an aromatic bond), r0 = R_I + R_J −
  0.01 Å → ``bond_style harmonic``, K = k/2;
* angles: E = ½ K (θ − θ0)², K = 100 (kcal/mol)/rad², θ0 the centre's Table I angle → ``angle_style harmonic``,
  K/2;
* torsions: E = ½ V [1 − cos n(φ − φ0)], V shared by every torsion about the bond (those of zero V included) →
  ``dihedral_style harmonic``, E = K [1 + d cos nφ] with K = V/2 and d = −cos nφ0;
* inversions about a three-coordinate X_2 or X_R centre: E = K_I [1 − cos Ψ] with K_I = 40 (kcal/mol)/rad²,
  "all three possible inversion terms with each weighted by a factor of 1/3" → ``improper_style umbrella`` with
  ω0 = 0 and K = 40/3, one improper per axis, the centre first (LAMMPS's ω is the angle of the I-L bond to the
  I-J-K plane, the paper's Ψ). Nitrogen-column X_3 centres take K_I = 0 (eq 29 b): no term;
* van der Waals: E = D0 [(R0/r)¹² − 2 (R0/r)⁶] → ``lj`` with ε = D0 and σ = R0 / 2^(1/6); the paper's defaults
  for unlike pairs are D0 geometric (36a) and R0 arithmetic (36c), so ``pair_modify mix arithmetic`` (σ arithmetic
  is R0 arithmetic): the same rule as GAFF2's;
* 1-2 and 1-3 pairs excluded, 1-4 pairs in full ("the default is to include the full value for all 1,4 terms"):
  ``special_bonds lj/coul 0.0 0.0 1.0``.

**Hydrogen bonds.** A hydrogen on N, O or F is always H___HB, with its own Table II van der Waals parameters
(D0 0.0001 kcal/mol), as the paper types it: its Table XI barriers about C-N and C-O bonds (CH3-NH2 2.085,
CH3-OH 2.117, NH2-CH=O 24.506 kcal/mol) come out with H___HB and not with H_ (checked 2026-12-13). The explicit
hydrogen-bond term (eq 38) is off by default (ADR-0043 d) and not available yet.

**Refused**, never guessed: an element the paper does not parametrise; a charged atom in a resonance group
(carboxylate, nitro: the paper's labels do not say which oxygen is which); an atom with fewer neighbours than its
type needs (a radical or a missing hydrogen).
"""
from __future__ import annotations

import math

import numpy as np

from .base import Combination, Conventions, ForceFieldPlugin, Source

DREIDING_CITATION = ("Mayo, Olafson, Goddard, J. Phys. Chem. 1990, 94, 8897-8909 (DREIDING); typing rules MolForge's "
                     "own, from the paper's description of its labels")
DREIDING_SOURCE = ("DREIDING as the paper tested it (Tables VIII-XI standard): bonds harmonic (700 n), angles harmonic "
                   "theta (100), torsions eq 13-23 shared about each bond, inversions eq 28c (40, three axes /3), LJ "
                   "12-6 from Table II with D0 geometric and R0 arithmetic, 1-4 pairs in full; hydrogen bonds off")
DREIDING_CONVENTIONS = Conventions(
    units="real", atom_style="full", bond_style="harmonic", angle_style="harmonic", dihedral_style="harmonic",
    improper_style="umbrella", pair_style="lj/cut/coul/long 10.0", mix="arithmetic",
    special_bonds="lj/coul 0.0 0.0 1.0", lj_14=1.0, coul_14=1.0, kspace_style="pppm 1.0e-4", tail="bulk",
    source=DREIDING_SOURCE)
HEADER_NOTES = ["# Every line ends with its provenance: the table or equation of Mayo, Olafson, Goddard 1990 it comes",
                "# from. DREIDING has no estimated terms: an atom the rules cannot type is refused."]
PAPER = "Mayo, Olafson, Goddard 1990"
TWO_SIXTH = 2.0 ** (1.0 / 6.0)

# Table I: bond radius R0_I (Å) and bond angle θ0 (deg) of each label
TABLE_I = {
    "H_": (0.330, 180.0), "H___HB": (0.330, 180.0), "H_b": (0.510, 90.0),
    "B_3": (0.880, 109.471), "B_2": (0.790, 120.0),
    "C_3": (0.770, 109.471), "C_R": (0.700, 120.0), "C_2": (0.670, 120.0), "C_1": (0.602, 180.0),
    "N_3": (0.702, 106.7), "N_R": (0.650, 120.0), "N_2": (0.615, 120.0), "N_1": (0.556, 180.0),
    "O_3": (0.660, 104.51), "O_R": (0.660, 120.0), "O_2": (0.560, 120.0), "O_1": (0.528, 180.0),
    "F_": (0.611, 180.0), "Al3": (1.047, 109.471), "Si3": (0.937, 109.471), "P_3": (0.890, 93.3),
    "S_3": (1.040, 92.1), "Cl": (0.997, 180.0), "Ga3": (1.210, 109.471), "Ge3": (1.210, 109.471),
    "As3": (1.210, 92.1), "Se3": (1.210, 90.6), "Br": (1.167, 180.0), "In3": (1.390, 109.471),
    "Sn3": (1.373, 109.471), "Sb3": (1.432, 91.6), "Te3": (1.280, 90.3), "I_": (1.360, 180.0),
    "Na": (1.860, 90.0), "Ca": (1.940, 90.0), "Fe": (1.285, 90.0), "Zn": (1.330, 109.471),
}
# Table II: van der Waals R0 (Å) and D0 (kcal/mol) by element (H by its three labels; ions by element)
TABLE_II = {
    "H_": (3.195, 0.0152), "H_b": (3.195, 0.0152), "H___HB": (3.195, 0.0001),
    "B": (4.02, 0.095), "C": (3.8983, 0.0951), "N": (3.6621, 0.0774), "O": (3.4046, 0.0957), "F": (3.4720, 0.0725),
    "Al": (4.39, 0.31), "Si": (4.27, 0.31), "P": (4.1500, 0.3200), "S": (4.0300, 0.3440), "Cl": (3.9503, 0.2833),
    "Ga": (4.39, 0.40), "Ge": (4.27, 0.40), "As": (4.15, 0.41), "Se": (4.03, 0.43), "Br": (3.95, 0.37),
    "In": (4.59, 0.55), "Sn": (4.47, 0.55), "Sb": (4.35, 0.55), "Te": (4.23, 0.57), "I": (4.15, 0.51),
    "Na": (3.144, 0.5), "Ca": (3.472, 0.05), "Fe": (4.54, 0.055), "Zn": (4.54, 0.055),
}
K_BOND = 700.0          # (kcal/mol)/Å² per unit bond order, eq 7 and 9a
K_ANGLE = 100.0         # (kcal/mol)/rad², eq 12
K_INVERSION = 40.0      # (kcal/mol)/rad², eq 29a
DELTA = 0.01            # Å, eq 6
COLUMN16 = ("O", "S", "Se", "Te")
MONOVALENT_OR_METAL = ("H", "F", "Cl", "Br", "I", "Na", "Ca", "Fe", "Zn")
# elements with a single, tetrahedral-or-Table-I label whatever the bonding: the third character is fixed
FIXED = {"Al": "Al3", "Si": "Si3", "P": "P_3", "S": "S_3", "Ga": "Ga3", "Ge": "Ge3", "As": "As3", "Se": "Se3",
         "In": "In3", "Sn": "Sn3", "Sb": "Sb3", "Te": "Te3", "F": "F_", "Cl": "Cl", "Br": "Br", "I": "I_",
         "Na": "Na", "Ca": "Ca", "Fe": "Fe", "Zn": "Zn"}
NEIGHBOURS = {"C_3": (4,), "C_2": (3,), "C_R": (3,), "C_1": (2,), "N_3": (3, 4), "N_R": (2, 3), "N_2": (2,),
              "N_1": (1,), "O_3": (2,), "O_R": (2,), "O_2": (1,), "O_1": (1,), "B_3": (4,), "B_2": (3,)}


def _r(x: float) -> float:
    """Round away float noise, so equal parameters give one type."""
    v = round(float(x), 8)
    return 0.0 if v == 0 else v


def element(lab: str) -> str:
    """The element of a DREIDING label (``C_R`` → C, ``Si3`` → Si, ``H___HB`` → H)."""
    head = lab[:2].rstrip("_0123")
    return head if head[:1].isalpha() and (len(head) == 1 or head[1].islower()) else lab[:1]


def hybrid(lab: str) -> str:
    """The label's geometry character: '1', '2', 'R', '3', or '' for a monovalent atom or an ion."""
    third = lab[2:3]
    return third if third in ("1", "2", "R", "3") else ""


def _amide_like(atom) -> bool:
    """A carbon with a double bond to O, S or N (the carbonyl of an amide, thioamide or amidine)."""
    if atom.GetSymbol() != "C":
        return False
    return any(b.GetBondTypeAsDouble() == 2.0 and b.GetOtherAtom(atom).GetSymbol() in ("O", "S", "N")
               for b in atom.GetBonds())


def type_atom(atom) -> str:
    """The DREIDING label of an RDKit atom (explicit hydrogens), by these rules:

    * H: two neighbours → H_b (bridging, diborane); on N, O or F → H___HB (the paper's typing, whether or not the
      hydrogen-bond term is on); else H_.
    * an aromatic atom (RDKit's aromaticity) → X_R; a three-coordinate N or a two-coordinate O bonded to an aromatic
      atom (footnote 8: aniline, phenol, aryl ethers) → N_R, O_R; the N of an amide (N single-bonded to a carbon
      that has a double bond to O, S or N) and that carbon → N_R, C_R ("an sp2 atom involved in a resonance
      situation"; the paper's formamide barrier, 24.5 kcal/mol, is the X_R-X_R value).
    * otherwise by the bonds: a triple bond or two double bonds → X_1, one double bond → X_2, none → X_3; B with
      three neighbours → B_2, four → B_3.
    * Al, Si, P, S, Ga, Ge, As, Se, In, Sn, Sb, Te, the halogens and Na, Ca, Fe, Zn have one label each (Table I).
    """
    sym = atom.GetSymbol()
    if sym == "H":
        if atom.GetDegree() == 2:
            return "H_b"
        if any(n.GetSymbol() in ("N", "O", "F") for n in atom.GetNeighbors()):
            return "H___HB"
        return "H_"
    if sym in FIXED:
        return FIXED[sym]
    if sym == "B":
        return "B_3" if atom.GetDegree() == 4 else "B_2"
    if sym not in ("C", "N", "O"):
        return ""
    head = sym + "_"
    if atom.GetIsAromatic():
        return head + "R"
    orders = [b.GetBondTypeAsDouble() for b in atom.GetBonds()]
    if 3.0 in orders or orders.count(2.0) >= 2:
        return head + "1"
    if 2.0 in orders:
        if _amide_like(atom) and any(n.GetSymbol() == "N" and n.GetDegree() == 3 and not n.GetIsAromatic()
                                     and all(b.GetBondTypeAsDouble() == 1.0 for b in n.GetBonds())
                                     for n in atom.GetNeighbors()):
            return "C_R"
        return head + "2"
    if sym == "N" and atom.GetDegree() == 3:
        for n in atom.GetNeighbors():
            if n.GetIsAromatic() or _amide_like(n):
                return "N_R"
    if sym == "O" and atom.GetDegree() == 2 and any(n.GetIsAromatic() for n in atom.GetNeighbors()):
        return "O_R"
    return head + "3"


def bond_order(bond) -> float:
    """The DREIDING bond order: 1.5 for an aromatic bond ("resonance bond (bond order = 1.5)"), else RDKit's."""
    return 1.5 if bond.GetIsAromatic() else float(bond.GetBondTypeAsDouble())


def torsion_rule(lj: str, lk: str, li: str, order: float, in_ring: bool, ring_j: bool, ring_k: bool,
                 ) -> tuple[float, int, float, str]:
    """(V kcal/mol, n, φ0 deg, rule) of one torsion I-J-K-L about the bond J-K, before V is shared (eq 14-23).
    ``ring_j``/``ring_k``: J, K in an aromatic ring; ``in_ring``: the bond J-K itself in a ring."""
    hj, hk = hybrid(lj), hybrid(lk)
    ej, ek = element(lj), element(lk)
    if "1" in (hj, hk) or ej in MONOVALENT_OR_METAL or ek in MONOVALENT_OR_METAL or "" in (hj, hk):
        return 0.0, 1, 0.0, "(g) sp1, monovalent or metal"
    sp2 = ("2", "R")
    if hj == "3" and hk == "3":
        if ej in COLUMN16 and ek in COLUMN16:
            return 2.0, 2, 90.0, "(h) two sp3 oxygen-column atoms"
        return 2.0, 3, 180.0, "(a) sp3-sp3 single bond"
    if hj in sp2 and hk in sp2:
        if order == 2.0 and hj == "2" and hk == "2":
            return 45.0, 2, 180.0, "(c) double bond"
        if hj == "R" and hk == "R" and order == 1.5:
            return 25.0, 2, 180.0, "(d) resonance bond"
        if hj == "R" and hk == "R" and ring_j and ring_k and not in_ring:
            return 10.0, 2, 180.0, "(f) exocyclic bond between two aromatic atoms"
        if hj == "R" and hk == "R" and not ring_j and not ring_k:
            return 25.0, 2, 180.0, "(d) resonance bond (amide)"
        return 5.0, 2, 180.0, "(e) single bond between two sp2/resonant atoms"
    # one sp3 (K) and one sp2 (J)
    if hj == "3":
        lj, lk, hj, hk, ej, ek = lk, lj, hk, hj, ek, ej
    if ek in COLUMN16 and ej not in COLUMN16:
        return 2.0, 2, 180.0, "(i) sp3 oxygen-column atom with an sp2 atom"
    if hybrid(li) in sp2:
        return 1.0, 6, 0.0, "(b) sp2-sp3 single bond"
    return 2.0, 3, 180.0, "(j) sp2-sp3 single bond, I not sp2"


MIXED_STATEMENT = ("DREIDING and GAFF2 molecules in one box (ADR-0043 c, as for UFF, user decision 2026-12-12): each "
                   "molecule wholly in one force field; no published parametrisation defines this pairing")
MIXED_CROSS = ("DREIDING-GAFF2 pairs: Lorentz-Berthelot, which is both force fields' own rule (DREIDING eq 36a and "
               "36c); GAFF2's 1-4 scaling (LJ 0.5, Coulomb 5/6) for every molecule, DREIDING's included, since "
               "special_bonds is one setting per box")
MIXED_LABEL = ("mixed force fields (DREIDING + GAFF2): DREIDING molecules run with GAFF2's 1-4 scaling, not "
               "DREIDING's full 1-4 pairs")


def _verify_mixed(molecules) -> list[str]:
    """As for UFF: both halves of the box charged on the same footing."""
    from .uff import _verify_mixed as same
    return [p.replace("UFF", "DREIDING") for p in same(molecules)]


class Dreiding(ForceFieldPlugin):
    id = "dreiding"
    name = "DREIDING"
    version = "1990"
    family = "generic"
    citation = DREIDING_CITATION
    licence = "DREIDING parameters as published (Mayo, Olafson, Goddard 1990)"
    combines_with = (Combination("gaff2", "dreiding", MIXED_STATEMENT, MIXED_CROSS, MIXED_LABEL, main="gaff2",
                                 verify=_verify_mixed),)

    def conventions(self) -> Conventions:
        return DREIDING_CONVENTIONS

    def sources(self) -> list[Source]:
        return [Source(f"{PAPER}, Tables I-IV and eq 4-29", url="https://doi.org/10.1021/j100389a010",
                       bundled=True, licence="published parameters")]

    def charge_methods(self) -> dict[str, str]:
        from ..charges import GENERIC_METHODS, METHODS
        return {**METHODS, **GENERIC_METHODS}   # RESP first (ADR-0043 b); QEq as published, the option (2026-12-13)

    # ------------------------------------------------------------------ typing
    def type(self, system, allow_analogs: bool = False, workdir=None, allow_equivalents: bool = True,
             hbond: bool = False):
        from ...build.rdkit_bridge import rdkit_from_system
        from ...model.system import Provenance, TypeRow, TypeTable
        from ..gaff import Issue, TypingResult
        res = TypingResult(system)
        if hbond:
            res.issues.append(Issue("error", "DREIDING's hydrogen-bond term (eq 38) is not available yet; it is off "
                                    "by default (ADR-0043 d)", ""))
            return res
        mol = rdkit_from_system(system)
        n = system.n_atoms
        atoms = list(mol.GetAtoms())
        labels = [type_atom(a) for a in atoms]

        def where(*idx):
            return "atoms " + "-".join(f"{atoms[i].GetSymbol()}{i + 1}" for i in idx)
        for i, a in enumerate(atoms):
            lab = labels[i]
            if not lab or lab not in TABLE_I:
                res.issues.append(Issue("error", f"DREIDING has no type for atom {i + 1} ({a.GetSymbol()}): the paper "
                                        "parametrises H, B, C, N, O, F, Al, Si, P, S, Cl, Ga, Ge, As, Se, Br, In, Sn, "
                                        "Sb, Te, I, Na, Ca, Fe and Zn", where(i)))
                continue
            if a.GetFormalCharge() != 0 and (a.GetDegree() > 0 and any(b.GetIsConjugated() for b in a.GetBonds())):
                res.issues.append(Issue("error", f"atom {i + 1} ({a.GetSymbol()}, charge {a.GetFormalCharge():+d}) is "
                                        "in a charged resonance group (carboxylate, nitro, ...): DREIDING's labels do "
                                        "not say which atom is which there, and MolForge does not guess", where(i)))
            need = NEIGHBOURS.get(lab)
            if need is not None and a.GetDegree() not in need:
                res.issues.append(Issue("error", f"atom {i + 1} typed {lab} has {a.GetDegree()} neighbours, not "
                                        f"{' or '.join(map(str, need))}: a radical or a missing hydrogen", where(i)))
        if not res.ok:
            return res
        src = self.sources()[0].name

        def prov(what, note=None):
            return Provenance(src, None, None, DREIDING_CITATION, False, what + (f"; {note}" if note else ""))
        at = TypeTable()
        types = []
        masses = system.masses()
        for i in range(n):
            lab = labels[i]
            key = lab if lab.startswith("H") else element(lab)
            r0, d0 = TABLE_II[key]
            row = TypeRow(lab, (_r(d0), _r(r0 / TWO_SIXTH)), "lj", float(masses[i]),
                          prov("Table II", f"R0 {r0:g} Å, D0 {d0:g} kcal/mol"))
            types.append(at.get_or_add(row))
        system.types["atom"] = at
        system.set_column("type", np.array(types, np.int32))
        system.set_column("gaff_type", np.array(labels, dtype=object))

        def name(idx):
            names = [labels[i] for i in idx]
            return "-".join(names if names <= names[::-1] else names[::-1])
        system.perceive_topology()
        # ---- bonds
        tt, out = TypeTable(), []
        for i, j in system.topology["bonds"]["atoms"]:
            i, j = int(i), int(j)
            order = bond_order(mol.GetBondBetweenAtoms(i, j))
            r0 = TABLE_I[labels[i]][0] + TABLE_I[labels[j]][0] - DELTA
            out.append(tt.get_or_add(_row(tt, name((i, j)), (_r(K_BOND * order / 2.0), _r(r0)), "harmonic",
                                          prov("Table I radii, eq 6, 7, 9a", f"bond order {order:g}"))))
        system.topology["bonds"]["type"] = np.array(out, np.int32)
        system.types["bond"] = tt
        # ---- angles: the centre's θ0
        tt, out = TypeTable(), []
        for i, j, k in system.topology["angles"]["atoms"]:
            th0 = TABLE_I[labels[int(j)]][1]
            out.append(tt.get_or_add(_row(tt, name((int(i), int(j), int(k))), (_r(K_ANGLE / 2.0), _r(th0)),
                                          "harmonic", prov("Table I angle, eq 11-12", "harmonic theta"))))
        system.topology["angles"]["type"] = np.array(out, np.int32)
        system.types["angle"] = tt
        # ---- torsions: V shared by every torsion about the bond, zero ones included; zero ones not written
        ring = mol.GetRingInfo()
        about: dict[tuple, int] = {}
        quads = [tuple(int(x) for x in q) for q in system.topology["dihedrals"]["atoms"]]
        quads = [q for q in quads if q[0] != q[3]]
        for _, b, c, _ in quads:
            about[tuple(sorted((b, c)))] = about.get(tuple(sorted((b, c))), 0) + 1
        tt, out, keep = TypeTable(), [], []
        for a, b, c, d in quads:
            bond = mol.GetBondBetweenAtoms(b, c)
            # the rule depends on which end is sp2: I is the outer atom on the sp2 end (eq 23)
            jb, kc, ii = (b, c, a) if hybrid(labels[b]) in ("2", "R") else (c, b, d)
            v, nn, phi0, rule = torsion_rule(labels[jb], labels[kc], labels[ii], bond_order(bond), bond.IsInRing(),
                                             atoms[b].GetIsAromatic() and ring.NumAtomRings(b) > 0,
                                             atoms[c].GetIsAromatic() and ring.NumAtomRings(c) > 0)
            if v == 0.0:
                continue
            share = about[tuple(sorted((b, c)))]
            d_sign = -int(round(math.cos(math.radians(nn * phi0))))
            keep.append((a, b, c, d))
            out.append(tt.get_or_add(_row(tt, name((a, b, c, d)), (_r(v / share / 2.0), d_sign, nn), "harmonic",
                                          prov("eq 13-23", f"{rule}: V {v:g} / {share} torsions about the bond, "
                                                           f"n {nn}, phi0 {phi0:g}"))))
        system._set_topo("dihedrals", np.array(keep, int).reshape(-1, 4))
        system.topology["dihedrals"]["type"] = np.array(out, np.int32)
        system.types["dihedral"] = tt
        # ---- inversions: three-coordinate X_2 / X_R centres, three axes at K/3
        rows, tt, out = [], TypeTable(), []
        nbs = system.neighbors()
        for i in range(n):
            if hybrid(labels[i]) not in ("2", "R") or len(nbs[i]) != 3:
                continue
            j, k, m = sorted(int(x) for x in nbs[i])
            for jj, kk, ll in ((j, k, m), (k, m, j), (m, j, k)):
                rows.append((i, jj, kk, ll))
                out.append(tt.get_or_add(_row(tt, f"{labels[i]}(inv)", (_r(K_INVERSION / 3.0), 0.0), "umbrella",
                                              prov("eq 28c-29a", "K 40 / 3 per axis, three axes"))))
        system.set_impropers(np.array(rows, int).reshape(-1, 4))
        system.topology["impropers"]["type"] = np.array(out, np.int32)
        system.types["improper"] = tt
        system.meta["styles"] = DREIDING_CONVENTIONS.styles()
        system.meta["styles_source"] = DREIDING_SOURCE
        system.meta["forcefield"] = {"name": "DREIDING", "file": src, "sha256": "", "citation": DREIDING_CITATION,
                                     "plugin": self.id, "plugin_version": self.version, "header_notes": HEADER_NOTES}
        return res


def _row(tt, lab: str, params: tuple, style: str, provenance):
    from .uff import Uff
    return Uff._row(tt, lab, params, style, provenance)


# ---------------------------------------------------------------------- the independent energy (the check)
def reference_energy(system) -> dict:
    """DREIDING's energy (kcal/mol) of ``system``'s geometry from the paper's formulas, written out here in NumPy from
    the typed system's labels alone (not from its LAMMPS parameters), charges ignored, every non-bonded pair beyond
    1-3 counted in full. ``energy_check`` holds LAMMPS to this, so a slip in turning the paper's forms into LAMMPS
    coefficients shows."""
    from ...build.rdkit_bridge import rdkit_from_system
    mol = rdkit_from_system(system)
    atoms = list(mol.GetAtoms())
    lab = [str(x) for x in system.atoms["gaff_type"]]
    x = np.asarray(system.positions, float)
    ring = mol.GetRingInfo()
    e = {"bond": 0.0, "angle": 0.0, "torsion": 0.0, "inversion": 0.0, "vdw": 0.0}
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        r0 = TABLE_I[lab[i]][0] + TABLE_I[lab[j]][0] - DELTA
        e["bond"] += 0.5 * K_BOND * bond_order(b) * (np.linalg.norm(x[i] - x[j]) - r0) ** 2
    nbs = [[n.GetIdx() for n in a.GetNeighbors()] for a in atoms]

    def ang(i, j, k):
        u, v = x[i] - x[j], x[k] - x[j]
        return math.acos(max(-1.0, min(1.0, float(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))))
    for j in range(len(atoms)):
        for p in range(len(nbs[j])):
            for q in range(p + 1, len(nbs[j])):
                th = ang(nbs[j][p], j, nbs[j][q])
                e["angle"] += 0.5 * K_ANGLE * (th - math.radians(TABLE_I[lab[j]][1])) ** 2

    def dihedral(a, b, c, d):
        b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
        b1n = b1 / np.linalg.norm(b1)
        v = b0 - (b0 @ b1n) * b1n
        w = b2 - (b2 @ b1n) * b1n
        return math.atan2(float(np.cross(b1n, v) @ w), float(v @ w))
    for bnd in mol.GetBonds():
        b, c = bnd.GetBeginAtomIdx(), bnd.GetEndAtomIdx()
        quads = [(a, b, c, d) for a in nbs[b] if a != c for d in nbs[c] if d != b and d != a]
        for a, b_, c_, d in quads:
            jb, kc, ii = (b_, c_, a) if hybrid(lab[b_]) in ("2", "R") else (c_, b_, d)
            v, nn, phi0, _ = torsion_rule(lab[jb], lab[kc], lab[ii], bond_order(bnd), bnd.IsInRing(),
                                          atoms[b_].GetIsAromatic() and ring.NumAtomRings(b_) > 0,
                                          atoms[c_].GetIsAromatic() and ring.NumAtomRings(c_) > 0)
            phi = dihedral(a, b_, c_, d)
            e["torsion"] += 0.5 * (v / len(quads)) * (1.0 - math.cos(nn * (phi - math.radians(phi0))))
    for i in range(len(atoms)):
        if hybrid(lab[i]) not in ("2", "R") or len(nbs[i]) != 3:
            continue
        for ll in nbs[i]:
            j, k = [m for m in nbs[i] if m != ll]
            nrm = np.cross(x[j] - x[i], x[k] - x[i])
            u = x[ll] - x[i]
            psi = math.asin(min(1.0, abs(float(nrm @ u)) / np.linalg.norm(nrm) / np.linalg.norm(u)))
            # Ψ is zero "where the projection of the IL bond onto the JIK plane points away from the bisector of the
            # IJ and IK bonds" (after eq 24): pointing towards it, Ψ is past 90°
            uj, uk = x[j] - x[i], x[k] - x[i]
            if float(u @ (uj / np.linalg.norm(uj) + uk / np.linalg.norm(uk))) > 0.0:
                psi = math.pi - psi
            e["inversion"] += (K_INVERSION / 3.0) * (1.0 - math.cos(psi))
    near = set()
    for i in range(len(atoms)):
        for j in nbs[i]:
            near.add(frozenset((i, j)))
            for k in nbs[j]:
                if k != i:
                    near.add(frozenset((i, k)))
    vdw = [TABLE_II[lb if lb.startswith("H") else element(lb)] for lb in lab]
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            if frozenset((i, j)) in near:
                continue
            r0 = 0.5 * (vdw[i][0] + vdw[j][0])
            d0 = math.sqrt(vdw[i][1] * vdw[j][1])
            rho = r0 / np.linalg.norm(x[i] - x[j])
            e["vdw"] += d0 * (rho ** 12 - 2.0 * rho ** 6)
    e["total"] = sum(e.values())
    return e


def energy_check(system, workdir, tol_kcal: float = 2e-3) -> dict:
    """The reference check: ``system``'s single-point energy in LAMMPS from MolForge's data and parameter files,
    term by term against ``reference_energy`` (the paper's formulas in NumPy). 200 Å box, plain cutoff LJ at 90 Å,
    charges zero. ``ok`` when every term agrees within ``tol_kcal``."""
    import re
    from pathlib import Path

    from ... import tools
    from ...io.lammps_data import write_data
    from ...model.system import Cell
    from ..lammps_params import style_block, write_params
    wd = Path(workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    s = system.copy()
    s.atoms["charge"] = np.zeros(s.n_atoms)
    s.atoms["position"] = np.asarray(s.positions, float) - np.asarray(s.positions, float).mean(axis=0) + 100.0
    s.cell = Cell.orthorhombic(200.0, 200.0, 200.0)
    write_data(s, wd / "check.data", "full")
    write_params(s, wd / "check.params")
    st = {ln.split()[0]: ln for ln in style_block(s)}
    has = {k: len(s.types[k]) > 0 for k in ("bond", "angle", "dihedral", "improper")}
    lines = [st["units"], st["atom_style"], *[st[f"{k}_style"] for k in has if has[k]],
             "pair_style lj/cut 90.0", f"pair_modify mix {DREIDING_CONVENTIONS.mix}",
             f"special_bonds {DREIDING_CONVENTIONS.special_bonds}", "read_data check.data", "include check.params",
             "thermo_style custom step pe ebond eangle edihed eimp evdwl", "thermo_modify format float %.10f", "run 0"]
    (wd / "check.in").write_text("\n".join(lines) + "\n", encoding="utf-8")
    r = tools.run([tools.lammps().require(), "-in", "check.in", "-log", "check.log", "-screen", "none"], cwd=wd,
                  timeout=300)
    log = (wd / "check.log").read_text(encoding="utf-8", errors="replace") if (wd / "check.log").exists() else ""
    m = re.search(r"Step\s+PotEng\s+E_bond\s+E_angle\s+E_dihed\s+E_impro\s+E_vdwl\s*\n\s*0\s+(.+)", log)
    if not m:
        from .base import ForceFieldError
        raise ForceFieldError(f"the LAMMPS single point did not run (exit {r.returncode}); see {wd / 'check.log'}")
    pe, eb, ea, ed, ei, ev = (float(v) for v in m.group(1).split()[:6])
    got = {"bond": eb, "angle": ea, "torsion": ed, "inversion": ei, "vdw": ev, "total": pe}
    ref = reference_energy(system)
    diff = {k: got[k] - ref[k] for k in got}
    return {"lammps": got, "reference": ref, "difference": diff, "tolerance_kcal_mol": tol_kcal,
            "ok": all(abs(v) <= tol_kcal for v in diff.values())}


def _dihedral(x, a, b, c, d) -> float:
    """The dihedral a-b-c-d in degrees (IUPAC: trans 180°, as LAMMPS's dihedral styles measure it)."""
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    return math.degrees(math.atan2(float(np.cross(b1n, v) @ w), float(v @ w)))


def _rotated(x, side, b, c, deg):
    """``x`` with the atoms ``side`` turned by ``deg`` about the b→c axis (Rodrigues, right-handed)."""
    k = (x[c] - x[b]) / np.linalg.norm(x[c] - x[b])
    t = math.radians(deg)
    y = x.copy()
    v = x[side] - x[c]
    y[side] = x[c] + v * math.cos(t) + np.cross(k, v) * math.sin(t) + np.outer(v @ k, k) * (1 - math.cos(t))
    return y


def barrier_scan(system, quad, workdir, step_deg: float = 15.0, span_deg: float = 360.0,
                 k_restrain: float = 20000.0) -> dict:
    """A relaxed scan of the dihedral ``quad`` (0-based atom indices) in LAMMPS, as the paper computes its rotational
    barriers (Table XI). Each point starts from the first geometry with the whole group on the c side of the b-c bond
    turned rigidly to the target angle (a sequential scan can bend a single hydrogen into place and stop in a higher
    minimum), then the dihedral is held by ``fix restrain`` and everything else minimised; the molecule's energy is
    the potential energy without the restraint's. Charges zero and every pair beyond 1-3 counted (the paper's
    standard: "charges not included"). Returns the scan and the barrier, max − min."""
    import re
    from pathlib import Path

    from ... import tools
    from ...io.lammps_data import write_data
    from ...model.system import Cell
    from ..lammps_params import style_block, write_params
    wd = Path(workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    a, b, c, d = (int(v) for v in quad)
    s = system.copy()
    s.atoms["charge"] = np.zeros(s.n_atoms)
    x0 = np.asarray(s.positions, float) - np.asarray(s.positions, float).mean(axis=0) + 100.0
    s.cell = Cell.orthorhombic(200.0, 200.0, 200.0)
    nbs = s.neighbors()
    side, todo = {c}, [c]
    while todo:
        for m in nbs[todo.pop()]:
            m = int(m)
            if m != b and m not in side:
                side.add(m)
                todo.append(m)
    if b in side:
        from .base import ForceFieldError
        raise ForceFieldError("the scanned bond is in a ring: a rigid rotation of one side is not possible")
    side = sorted(side - {c})
    phi0 = _dihedral(x0, a, b, c, d)
    turned = _dihedral(_rotated(x0, side, b, c, 1.0), a, b, c, d) - phi0
    sign = 1.0 if (turned + 180.0) % 360.0 - 180.0 > 0 else -1.0
    n = int(round(span_deg / step_deg)) + 1
    targets = []
    rng = np.random.default_rng(20261213)
    for i in range(n):
        # a 0.01 Å nudge: a rigidly turned start can sit on a symmetric saddle of another rotor, where CG stays
        s.atoms["position"] = _rotated(x0, side, b, c, sign * i * step_deg) + rng.normal(0.0, 0.01, x0.shape)
        # fix restrain dihedral's minimum lies 180° from the angle it is given, as the dihedral styles and
        # _dihedral measure it (probed, LAMMPS 29Aug2024): the scan checks the restraint energy stays small
        targets.append(phi0 + i * step_deg + 180.0)
        write_data(s, wd / f"scan{i:03d}.data", "full")
    write_params(s, wd / "scan.params")
    st = {ln.split()[0]: ln for ln in style_block(s)}
    has = {k: len(s.types[k]) > 0 for k in ("bond", "angle", "dihedral", "improper")}
    head = [st["units"], st["atom_style"], *[st[f"{k}_style"] for k in has if has[k]],
            "pair_style lj/cut 90.0", f"pair_modify mix {DREIDING_CONVENTIONS.mix}",
            f"special_bonds {DREIDING_CONVENTIONS.special_bonds}"]
    lines = [f"variable i loop {n}", "label scan", "clear", *head,
             'read_data scan$(v_i-1:%03.0f).data', "include scan.params",
             "variable t index " + " ".join(f"{t:.6f}" for t in targets),
             "thermo_style custom step pe", "thermo 100000", "min_style cg",
             # soft first, then stiff from there: a stiff restraint alone leaves CG badly conditioned
             f"fix r all restrain dihedral {a + 1} {b + 1} {c + 1} {d + 1} {k_restrain / 10} {k_restrain / 10} ${{t}}",
             "fix_modify r energy yes", "minimize 0.0 1.0e-8 50000 500000", "unfix r",
             f"fix r all restrain dihedral {a + 1} {b + 1} {c + 1} {d + 1} {k_restrain} {k_restrain} ${{t}}",
             "fix_modify r energy yes", "minimize 0.0 1.0e-8 50000 500000",
             'print "SCAN ${t} $(pe-f_r:%.8f) $(f_r:%.8f)"', "next t", "next i", "jump SELF scan"]
    (wd / "scan.in").write_text("\n".join(lines) + "\n", encoding="utf-8")
    r = tools.run([tools.lammps().require(), "-in", "scan.in", "-log", "scan.log", "-screen", "none"], cwd=wd,
                  timeout=1800)
    log = (wd / "scan.log").read_text(encoding="utf-8", errors="replace") if (wd / "scan.log").exists() else ""
    rows = [(float(p), float(e), float(f)) for p, e, f in re.findall(r"^SCAN (\S+) (\S+) (\S+)$", log, re.M)]
    if len(rows) != n:
        from .base import ForceFieldError
        raise ForceFieldError(f"the LAMMPS scan stopped after {len(rows)} of {n} points (exit {r.returncode}); see "
                              f"{wd / 'scan.log'}")
    worst = max(x[2] for x in rows)
    if worst > 0.5:
        from .base import ForceFieldError
        raise ForceFieldError(f"the dihedral restraint held {worst:.2f} kcal/mol at one point: the scan did not reach "
                              f"its target angles; see {wd / 'scan.log'}")
    e = np.array([x[1] for x in rows])
    return {"phi": [x[0] - 180.0 - phi0 for x in rows], "phi_start": phi0, "energy": e.tolist(),
            "restraint": [x[2] for x in rows], "barrier": float(e.max() - e.min()),
            "max_restraint_kcal": float(max(x[2] for x in rows))}
