"""UFF, the Universal Force Field (ADR-0043; user, 2026-12-12: UFF first, from RDKit).

**Source.** Rappé, Casewit, Colwell, Goddard, Skiff, *J. Am. Chem. Soc.* 1992, 114, 10024. MolForge does not keep a
parameter table: RDKit (BSD-3, already a dependency) types each atom and returns every term's parameters
(``GetUFFBondStretchParams``, ``GetUFFAngleBendParams``, ``GetUFFTorsionParams``, ``GetUFFInversionParams``,
``GetUFFVdWParams``). The forms below follow RDKit's own code (read 2026-12-12 from rdkit/rdkit master:
``Code/ForceField/UFF/{BondStretch,AngleBend,TorsionAngle,Inversion,Nonbonded,Utils}.cpp`` and
``Code/GraphMol/ForceFieldHelpers/UFF/{Builder,AtomTyper}.cpp``), so ``energy_check`` can hold MolForge's LAMMPS
energy to RDKit's, term by term.

**Terms, as LAMMPS writes them:**

* bonds: E = ½ k (r − r0)² → ``bond_style harmonic`` with K = k/2;
* angles about a centre of RDKit "order" 0 (every centre but sp, sp2 and sp3d2): E = k [C0 + C1 cos θ + C2 cos 2θ],
  C2 = 1/(4 sin²θ0), C1 = −4 C2 cos θ0, C0 = C2 (2 cos²θ0 + 1) → ``angle_style fourier`` with K = k;
* angles about an sp (order 1), sp2 (3) or sp3d2 (4) centre: E = k/n² [1 − s cos nθ], s = −1 for n = 1 and +1
  otherwise → ``angle_style cosine/periodic``, E = (2/n²) C [1 − B (−1)ⁿ cos nθ], so C = k/2 and B = s (−1)ⁿ;
  RDKit's exponential penalty below 30° (OpenBabel's, not UFF's) is not written: it acts only on collapsing angles;
* torsions about a single, double or aromatic bond between two sp2/sp3 centres (not about or next to a triple bond):
  E = V/2 [1 − cos(nφ0) cos(nφ)], V divided by the number of torsions about that bond, with n and cos(nφ0) from the
  centres' hybridisation (sp3–sp3: 3, −1; group-6 single bond: 2, −1; sp2–sp2: 2, +1; sp2–sp3: 6, +1, or 2, −1 when
  the sp3 atom is group 6 and the sp2 is not, or 3, −1 when an end atom is sp2) → ``dihedral_style harmonic``,
  E = K [1 + d cos nφ], so K = V/2 and d = −cos(nφ0);
* inversions about sp2 C, N, O and three-coordinate P, As, Sb, Bi: E = K [C0 + C1 cos ω + C2 cos 2ω] for each of the
  three axes, K already divided by 3 → ``improper_style fourier`` with ``all`` 1, the centre first;
* van der Waals: E = D [(x/r)¹² − 2 (x/r)⁶], x and D geometric means → ``lj`` with ε = D and σ = x / 2^(1/6) and
  ``pair_modify mix geometric`` (σ and ε both geometric, as x and D are);
* 1-2 and 1-3 pairs excluded, 1-4 pairs and beyond in full: ``special_bonds lj/coul 0.0 0.0 1.0``.

**Refused**, never guessed: an atom RDKit has no UFF type for; an sp2 centre in a 3- or 4-membered ring (RDKit
replaces θ0 there by hand, and its getter does not); a five-coordinate (sp3d) centre (RDKit's special cases).

**Charges** are not part of UFF: RESP by default where HF/6-31G* covers every element, as for GAFF2 (ADR-0043 b).
"""
from __future__ import annotations

import math

import numpy as np

from .base import Combination, Conventions, ForceFieldPlugin, Source

UFF_CITATION = ("Rappé, Casewit, Colwell, Goddard, Skiff, J. Am. Chem. Soc. 1992, 114, 10024-10035 (UFF); "
                "typed and parametrised with RDKit's UFF implementation")
UFF_SOURCE = ("UFF as RDKit implements it (Code/ForceField/UFF): bonds harmonic, angles fourier (general) and "
              "cosine/periodic (sp, sp2, sp3d2 centres), torsions harmonic, inversions improper fourier (all three "
              "axes), LJ 12-6 from x and D with geometric mixing, 1-4 pairs in full; non-bonded cutoff and dispersion "
              "correction chosen per box")
UFF_CONVENTIONS = Conventions(
    units="real", atom_style="full", bond_style="harmonic", angle_style="fourier", dihedral_style="harmonic",
    improper_style="fourier", pair_style="lj/cut/coul/long 10.0", mix="geometric",
    special_bonds="lj/coul 0.0 0.0 1.0", lj_14=1.0, coul_14=1.0, kspace_style="pppm 1.0e-4", tail="bulk",
    source=UFF_SOURCE)
HEADER_NOTES = ["# Every line ends with its provenance: the RDKit UFF getter and the UFF atom labels it was computed",
                "# for. UFF has no estimated terms: a molecule RDKit cannot type completely is refused."]
GROUP6 = (8, 16, 34, 52, 84)
TWO_SIXTH = 2.0 ** (1.0 / 6.0)
# RDKit's angle order by the centre's hybridisation (Builder.cpp addAngles); everything else is 0
ORDER_BY_HYB = {"SP": 1, "SP2": 3, "SP3D2": 4}
INVERSION_CENTRES = (6, 7, 8, 15, 33, 51, 83)
# elements whose RDKit UFF label always takes '3' (or '1' for Hg), whatever the hybridisation (AtomTyper.cpp)
_ALWAYS3 = (12, 13, 14, 15, 50, 51, 52, 81, 82, 83, 84)


def _r(x: float) -> float:
    """Round away float noise, so equal parameters give one type."""
    v = round(float(x), 8)
    return 0.0 if v == 0 else v


def label(atom) -> str:
    """The UFF atom label as RDKit's ``getAtomLabel`` builds it (element, '_' for a one-letter symbol, then the
    hybridisation: 1, 2, R for conjugated C/N/O/S, 3, 4, 5, 6), without the charge flags metals take; the parameters
    come from RDKit's own typing, so the flags change only this name."""
    from rdkit import Chem
    z = atom.GetAtomicNum()
    key = atom.GetSymbol() + ("_" if len(atom.GetSymbol()) == 1 else "")
    pt = Chem.GetPeriodicTable()
    if pt.GetDefaultValence(z) == -1 or pt.GetNOuterElecs(z) not in (1, 7):
        if z in _ALWAYS3:
            return key + "3"
        if z == 80:
            return key + "1"
        h = str(atom.GetHybridization())
        if h == "SP":
            return key + "1"
        if h == "SP2":
            conj = atom.GetIsAromatic() or any(b.GetIsConjugated() for b in atom.GetBonds())
            return key + ("R" if conj and z in (6, 7, 8, 16) else "2")
        return key + {"SP3": "3", "SP2D": "4", "SP3D": "5", "SP3D2": "6"}.get(h, "")
    return key


def torsion_form(hyb2: str, hyb3: str, z2: int, z3: int, bond_order: float, end_sp2: bool) -> tuple[int, float]:
    """(n, cos nφ0) of a UFF torsion about the bond 2-3 (RDKit TorsionAngle.cpp ``calcTorsionParams``)."""
    single = int(bond_order * 10) == 10
    if hyb2 == "SP3" and hyb3 == "SP3":
        if single and z2 in GROUP6 and z3 in GROUP6:
            return 2, -1.0
        return 3, -1.0
    if hyb2 == "SP2" and hyb3 == "SP2":
        return 2, 1.0
    if single:
        if (hyb2 == "SP3" and z2 in GROUP6 and z3 not in GROUP6) or (hyb3 == "SP3" and z3 in GROUP6
                                                                      and z2 not in GROUP6):
            return 2, -1.0
        if end_sp2:
            return 3, -1.0
    return 6, 1.0


def inversion_coefficients(z: int) -> tuple[float, float, float]:
    """(C0, C1, C2) of a UFF inversion about an atom of element ``z`` (RDKit Utils.cpp
    ``calcInversionCoefficientsAndForceConstant``)."""
    if z in (6, 7, 8):
        return 1.0, -1.0, 0.0
    w0 = math.radians({15: 84.4339, 33: 86.9735, 51: 87.7047, 83: 90.0}[z])
    c2 = 1.0
    c1 = -4.0 * math.cos(w0)
    c0 = -(c1 * math.cos(w0) + c2 * math.cos(2.0 * w0))
    return c0, c1, c2


MIXED_STATEMENT = ("UFF and GAFF2 molecules in one box (ADR-0043 c, user decision 2026-12-12): each molecule wholly in "
                   "one force field; no published parametrisation defines this pairing")
MIXED_CROSS = ("UFF-GAFF2 pairs: Lorentz-Berthelot (GAFF2's arithmetic rule, the box's pair_modify); UFF-UFF pairs keep "
               "UFF's geometric rule (explicit pair_coeff lines); GAFF2's 1-4 scaling (LJ 0.5, Coulomb 5/6) for every "
               "molecule, UFF's included, since special_bonds is one setting per box")
MIXED_LABEL = ("mixed force fields (UFF + GAFF2): UFF molecules run with GAFF2's 1-4 scaling, not UFF's full 1-4 "
               "pairs; molforge uff-scaling-check measures the difference")


def _verify_mixed(molecules) -> list[str]:
    """Each molecule is wholly in one force field already (packing copies molecules); the two halves of the box must
    be charged on the same footing: preview (Gasteiger) charges on one side and fitted ones on the other are refused."""
    preview = {m.name: str((m.meta.get("charges") or {}).get("method", "")) for _, m in molecules}
    gas = sorted(n for n, meth in preview.items() if "gasteiger" in meth.lower())
    if gas and len(gas) < len(preview):
        return [f"{', '.join(gas)} carry preview (Gasteiger) charges and the other molecules fitted ones: charge every "
                "molecule of a mixed UFF + GAFF2 box the same way (RESP by default)"]
    return []


class Uff(ForceFieldPlugin):
    id = "uff"
    name = "UFF"
    family = "generic"
    citation = UFF_CITATION
    licence = "UFF parameters as published (Rappé et al. 1992); RDKit BSD-3"
    combines_with = (Combination("gaff2", "uff", MIXED_STATEMENT, MIXED_CROSS, MIXED_LABEL, main="gaff2",
                                 verify=_verify_mixed, own_mixing=("uff", "geometric")),)

    @property
    def version(self) -> str:                   # type: ignore[override]
        import rdkit
        return f"RDKit {rdkit.__version__}"

    def conventions(self) -> Conventions:
        return UFF_CONVENTIONS

    def sources(self) -> list[Source]:
        import rdkit
        return [Source(f"RDKit {rdkit.__version__} UFF parameters (Code/ForceField/UFF/Params.cpp)",
                       url="https://github.com/rdkit/rdkit", bundled=True, licence="BSD-3")]

    def requires(self) -> dict:
        r = super().requires()
        r["styles"]["angle"] = ["fourier", "cosine/periodic"]
        return r

    def charge_methods(self) -> dict[str, str]:
        from ..charges import GENERIC_METHODS, METHODS
        return {**METHODS, **GENERIC_METHODS}   # RESP first (ADR-0043 b); QEq as published, the option (2026-12-13)

    # ------------------------------------------------------------------ typing
    def type(self, system, allow_analogs: bool = False, workdir=None, allow_equivalents: bool = True):
        from rdkit.Chem import AllChem

        from ...build.rdkit_bridge import rdkit_from_system
        from ...model.system import Provenance, TypeRow, TypeTable
        from ..gaff import Issue, TypingResult
        res = TypingResult(system)
        mol = rdkit_from_system(system)
        n = system.n_atoms
        labels = [label(a) for a in mol.GetAtoms()]
        hyb = [str(a.GetHybridization()) for a in mol.GetAtoms()]
        z = [a.GetAtomicNum() for a in mol.GetAtoms()]
        src = self.sources()[0].name

        def prov(what, note=None):
            return Provenance(src, None, None, UFF_CITATION, False, f"{what}" + (f"; {note}" if note else ""))

        def where(*idx):
            return "atoms " + "-".join(f"{labels[i]}{i + 1}" for i in idx)
        # ---- atoms: every atom typed, and no case RDKit handles by hand
        vdw = [AllChem.GetUFFVdWParams(mol, i, i) for i in range(n)]
        for i in range(n):
            if vdw[i] is None:
                res.issues.append(Issue("error", f"UFF (RDKit) has no type for atom {i + 1} ({mol.GetAtomWithIdx(i)
                                        .GetSymbol()}, {hyb[i].lower()}, {mol.GetAtomWithIdx(i).GetDegree()} "
                                        "neighbours)", where(i)))
        ri = mol.GetRingInfo()
        for i in range(n):
            if hyb[i] == "SP2" and (ri.IsAtomInRingOfSize(i, 3) or ri.IsAtomInRingOfSize(i, 4)):
                res.issues.append(Issue("error", "an sp2 centre in a 3- or 4-membered ring: RDKit sets its UFF angles "
                                        "by hand there, and MolForge cannot reproduce them yet", where(i)))
            if hyb[i] == "SP3D" and mol.GetAtomWithIdx(i).GetDegree() == 5:
                res.issues.append(Issue("error", "a five-coordinate (trigonal bipyramidal) centre: RDKit's special "
                                        "angle cases are not reproduced yet", where(i)))
        if not res.ok:
            return res
        at = TypeTable()
        types = []
        masses = system.masses()
        for i in range(n):
            x, d = vdw[i]
            lab = labels[i]
            row = TypeRow(lab, (_r(d), _r(x / TWO_SIXTH)), "lj", float(masses[i]),
                          prov("GetUFFVdWParams", f"x {x:g} Å, D {d:g} kcal/mol"))
            if lab in at.labels() and at[at.index(lab)].params != row.params:
                row = TypeRow(f"{lab}#{len(at) + 1}", row.params, "lj", row.mass, row.provenance)
            types.append(at.get_or_add(row))
        system.types["atom"] = at
        system.set_column("type", np.array(types, np.int32))
        system.set_column("gaff_type", np.array([at[t].label for t in types], dtype=object))
        tl = [at[t].label for t in types]

        def name(idx):
            names = [tl[i] for i in idx]
            return "-".join(names if names <= names[::-1] else names[::-1])

        def bond_order(i, j) -> float:
            return mol.GetBondBetweenAtoms(int(i), int(j)).GetBondTypeAsDouble()
        system.perceive_topology()
        # ---- bonds
        tt, out = TypeTable(), []
        for i, j in system.topology["bonds"]["atoms"]:
            k, r0 = AllChem.GetUFFBondStretchParams(mol, int(i), int(j))
            out.append(tt.get_or_add(self._row(tt, name((i, j)), (_r(k / 2.0), _r(r0)), "harmonic",
                                               prov("GetUFFBondStretchParams", f"bond order {bond_order(i, j):g}"))))
        system.topology["bonds"]["type"] = np.array(out, np.int32)
        system.types["bond"] = tt
        # ---- angles
        tt, out = TypeTable(), []
        for i, j, k in system.topology["angles"]["atoms"]:
            ka, th0 = AllChem.GetUFFAngleBendParams(mol, int(i), int(j), int(k))
            order = ORDER_BY_HYB.get(hyb[j], 0)
            if order == 0:
                t0 = math.radians(th0)
                c2 = 1.0 / (4.0 * max(math.sin(t0) ** 2, 1e-8))
                c1 = -4.0 * c2 * math.cos(t0)
                c0 = c2 * (2.0 * math.cos(t0) ** 2 + 1.0)
                row = (_r(ka), _r(c0), _r(c1), _r(c2)), "fourier"
                note = f"general form, theta0 {th0:g}"
            else:
                s = -1 if order == 1 else 1
                row = (_r(ka / 2.0), int(s * (-1) ** order), order), "cosine/periodic"
                note = f"{hyb[j].lower()} centre, n = {order}"
            out.append(tt.get_or_add(self._row(tt, name((i, j, k)), row[0], row[1],
                                               prov("GetUFFAngleBendParams", note))))
        system.topology["angles"]["type"] = np.array(out, np.int32)
        system.types["angle"] = tt
        # ---- torsions: RDKit's set (Builder.cpp addTorsions), V shared by the torsions about each bond
        triple = {i for b in mol.GetBonds() if b.GetBondTypeAsDouble() == 3.0
                  for i in (b.GetBeginAtomIdx(), b.GetEndAtomIdx())}
        keep = []
        for a, b, c, d in system.topology["dihedrals"]["atoms"]:
            a, b, c, d = int(a), int(b), int(c), int(d)
            if b in triple or c in triple or hyb[b] not in ("SP2", "SP3") or hyb[c] not in ("SP2", "SP3") or a == d:
                continue
            keep.append((a, b, c, d))
        about: dict[tuple, int] = {}
        for a, b, c, d in keep:
            about[tuple(sorted((b, c)))] = about.get(tuple(sorted((b, c))), 0) + 1
        tt, out = TypeTable(), []
        for a, b, c, d in keep:
            v = AllChem.GetUFFTorsionParams(mol, a, b, c, d)
            nn, cos0 = torsion_form(hyb[b], hyb[c], z[b], z[c], bond_order(b, c), hyb[a] == "SP2" or hyb[d] == "SP2")
            share = about[tuple(sorted((b, c)))]
            row = (_r(v / share / 2.0), int(-cos0), nn)
            out.append(tt.get_or_add(self._row(tt, name((a, b, c, d)), row, "harmonic",
                                               prov("GetUFFTorsionParams", f"V {v:g} / {share} torsions about the bond, "
                                                                           f"n {nn}"))))
        system._set_topo("dihedrals", np.array(keep, int).reshape(-1, 4))
        system.topology["dihedrals"]["type"] = np.array(out, np.int32)
        system.types["dihedral"] = tt
        # ---- inversions: one improper per centre, all three axes (improper fourier, all = 1)
        rows, tt, out = [], TypeTable(), []
        nbs = system.neighbors()
        for i in range(n):
            if z[i] not in INVERSION_CENTRES or len(nbs[i]) != 3 or (z[i] in (6, 7, 8) and hyb[i] != "SP2"):
                continue
            j, k, m = sorted(nbs[i])
            kk = AllChem.GetUFFInversionParams(mol, j, i, k, m)
            c0, c1, c2 = inversion_coefficients(z[i])
            rows.append((i, j, k, m))
            out.append(tt.get_or_add(self._row(tt, f"{tl[i]}(inv)", (_r(kk), _r(c0), _r(c1), _r(c2), 1), "fourier",
                                               prov("GetUFFInversionParams", "K per axis, three axes"))))
        system.set_impropers(np.array(rows, int).reshape(-1, 4))
        system.topology["impropers"]["type"] = np.array(out, np.int32)
        system.types["improper"] = tt
        # ---- the record
        styles = UFF_CONVENTIONS.styles()
        for kind in ("bond", "angle", "dihedral", "improper"):     # the style the types use (hybrid: style_block)
            used = {r.style for r in system.types[kind]}
            if len(used) == 1:
                styles[f"{kind}_style"] = used.pop()
        system.meta["styles"] = styles
        system.meta["styles_source"] = UFF_SOURCE
        system.meta["forcefield"] = {"name": "UFF", "file": src, "sha256": "", "citation": UFF_CITATION,
                                     "plugin": self.id, "plugin_version": self.version, "header_notes": HEADER_NOTES}
        return res

    @staticmethod
    def _row(tt, lab: str, params: tuple, style: str, provenance):
        """A type row named by its atom labels; a second parameter set under one name gets ``#k``."""
        from ...model.system import TypeRow
        if lab in tt.labels() and (tt[tt.index(lab)].params != tuple(params) or tt[tt.index(lab)].style != style):
            base, k = lab, 2
            while f"{base}#{k}" in tt.labels() and (tt[tt.index(f"{base}#{k}")].params != tuple(params)
                                                    or tt[tt.index(f"{base}#{k}")].style != style):
                k += 1
            lab = f"{base}#{k}"
        return TypeRow(lab, tuple(params), style, provenance=provenance)


def rdkit_energy(system, vdw_thresh: float = 1000.0) -> float:
    """RDKit's UFF energy (kcal/mol) of ``system``'s geometry, every van der Waals pair included."""
    from rdkit.Chem import AllChem

    from ...build.rdkit_bridge import rdkit_from_system
    mol = rdkit_from_system(system)
    ff = AllChem.UFFGetMoleculeForceField(mol, vdwThresh=vdw_thresh)
    return float(ff.CalcEnergy())


def energy_check(system, workdir, tol_kcal: float = 1e-3) -> dict:
    """The reference check (ADR-0043 a): the single-point energy of ``system`` (typed by this plugin, charges
    ignored) from MolForge's data and parameter files in LAMMPS, against RDKit's UFF energy of the same geometry.
    LAMMPS runs in a 200 Å box with plain cutoff LJ at 90 Å (every intramolecular pair) and UFF's special_bonds and
    mixing. ``ok`` when the totals agree within ``tol_kcal``."""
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
    lines = [st["units"], st["atom_style"], *[st[f"{k}_style"] for k in ("bond", "angle", "dihedral", "improper")
                                              if has[k]],
             "pair_style lj/cut 90.0", f"pair_modify mix {UFF_CONVENTIONS.mix}",
             f"special_bonds {UFF_CONVENTIONS.special_bonds}", "read_data check.data", "include check.params",
             "thermo_style custom step pe ebond eangle edihed eimp evdwl", "thermo_modify format float %.10f", "run 0"]
    (wd / "check.in").write_text("\n".join(lines) + "\n", encoding="utf-8")
    r = tools.run([tools.lammps().require(), "-in", "check.in", "-log", "check.log", "-screen", "none"], cwd=wd,
                  timeout=300)
    log = (wd / "check.log").read_text(encoding="utf-8", errors="replace") if (wd / "check.log").exists() else ""
    m = re.search(r"Step\s+PotEng\s+E_bond\s+E_angle\s+E_dihed\s+E_impro\s+E_vdwl\s*\n\s*0\s+(.+)", log)
    if not m:
        from .base import ForceFieldError
        raise ForceFieldError(f"the LAMMPS single point did not run (exit {r.returncode}); see {wd / 'check.log'}")
    pe, eb, ea, ed, ei, ev = (float(x) for x in m.group(1).split()[:6])
    ref = rdkit_energy(system)
    return {"lammps": {"bond": eb, "angle": ea, "torsion": ed, "inversion": ei, "vdw": ev, "total": pe},
            "rdkit_total": ref, "difference": pe - ref, "tolerance_kcal_mol": tol_kcal, "ok": abs(pe - ref) <= tol_kcal}


R_KCAL_UFF = 8.314462618 / 4184.0      # kcal/(mol K)
SCALINGS = {"uff": ("lj/coul 0.0 0.0 1.0", "UFF's own: 1-4 pairs in full"),
            "gaff2": ("amber", "GAFF2's, a mixed box's: 1-4 LJ x 0.5, Coulomb x 5/6")}


def scaling_check(system, workdir, conformers: int = 20, seed: int = 61453) -> dict:
    """What GAFF2's 1-4 scaling does to a UFF molecule (ADR-0043 c follow-up, user decision 2026-12-12: a mixed box
    takes GAFF2's special_bonds, and the effect is measured). RDKit embeds up to ``conformers`` conformers (ETKDG,
    ``seed``) and minimises them with UFF; LAMMPS gives each one's energy with the molecule's own charges under both
    scalings (vacuum: every pair inside 90 Å, Coulomb unscreened). Reported: each scaling's conformer energies
    relative to its own lowest, how far they move (max and RMS), and whether the lowest conformer changes."""
    import re
    from pathlib import Path

    from rdkit import Chem
    from rdkit.Chem import AllChem

    from ... import tools
    from ...build.rdkit_bridge import rdkit_from_system
    from ...io.lammps_data import write_data
    from ...model.system import Cell
    from ..lammps_params import style_block, write_params
    wd = Path(workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    mol = Chem.Mol(rdkit_from_system(system))
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=int(conformers), params=params))
    if not ids:
        from .base import ForceFieldError
        raise ForceFieldError(f"{system.name}: RDKit embedded no conformer")
    AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=2000)
    lmp = tools.lammps().require()
    st = {ln.split()[0]: ln for ln in style_block(system)}
    has = {k: len(system.types[k]) > 0 for k in ("bond", "angle", "dihedral", "improper")}
    rows = []
    for cid in ids:
        s = system.copy()
        pos = np.array(mol.GetConformer(cid).GetPositions(), float)
        s.atoms["position"] = pos - pos.mean(axis=0) + 100.0
        s.cell = Cell.orthorhombic(200.0, 200.0, 200.0)
        d = wd / f"conf{cid:03d}"
        d.mkdir(exist_ok=True)
        write_data(s, d / "c.data", "full")
        write_params(s, d / "c.params")
        e = {}
        for key, (sb, _) in SCALINGS.items():
            lines = [st["units"], st["atom_style"], *[st[f"{k}_style"] for k in has if has[k]],
                     "pair_style lj/cut/coul/cut 90.0", f"pair_modify mix {UFF_CONVENTIONS.mix}",
                     f"special_bonds {sb}", "read_data c.data", "include c.params",
                     "thermo_style custom step pe", "thermo_modify format float %.10f", "run 0"]
            (d / f"{key}.in").write_text("\n".join(lines) + "\n", encoding="utf-8")
            tools.run([lmp, "-in", f"{key}.in", "-log", f"{key}.log", "-screen", "none"], cwd=d, timeout=300)
            log = (d / f"{key}.log").read_text(encoding="utf-8", errors="replace") if (d / f"{key}.log").exists() else ""
            m = re.search(r"Step\s+PotEng\s*\n\s*0\s+(\S+)", log)
            if not m:
                from .base import ForceFieldError
                raise ForceFieldError(f"the LAMMPS single point did not run; see {d / (key + '.log')}")
            e[key] = float(m.group(1))
        rows.append({"conformer": int(cid), **{f"E_{k}": v for k, v in e.items()}})
    eu = np.array([r["E_uff"] for r in rows])
    eg = np.array([r["E_gaff2"] for r in rows])
    du, dg = eu - eu.min(), eg - eg.min()
    for r, a, b in zip(rows, du, dg):
        r.update(dE_uff=float(a), dE_gaff2=float(b), shift=float(b - a))
    shift = dg - du
    out = {"molecule": system.name, "conformers": len(rows), "seed": int(seed), "rows": rows,
           "scalings": {k: v[1] for k, v in SCALINGS.items()},
           "max_shift_kcal": float(np.abs(shift).max()), "rms_shift_kcal": float(np.sqrt((shift ** 2).mean())),
           "spread_uff_kcal": float(du.max()),
           # ties (symmetry copies of one minimum) are not a change: the GAFF2-scaled lowest must lie above UFF's
           "lowest_changes": bool(du[int(dg.argmin())] > 0.05),
           "distinct_minima": len({(round(a, 2), round(b, 2)) for a, b in zip(du, dg)})}
    n_min = out["distinct_minima"]
    mx = out["max_shift_kcal"]
    rt = R_KCAL_UFF * 298.15
    verdict = ("well below RT at 298 K: the conformer populations stay nearly as UFF has them" if mx < 0.5 * rt else
               "comparable to RT at 298 K: the populations of the conformers that move change noticeably"
               if mx < 2 * rt else "above RT at 298 K: the mixed box's conformer populations differ from UFF's")
    out["verdict"] = verdict
    out["text"] = (f"{system.name}: {len(rows)} UFF conformers ({n_min} distinct minim{'um' if n_min == 1 else 'a'}); "
                   f"relative energies under GAFF2's 1-4 scaling move by up to {mx:.2f} kcal/mol (RMS "
                   f"{out['rms_shift_kcal']:.2f}) against UFF's full 1-4 pairs, over a spread of "
                   f"{out['spread_uff_kcal']:.2f} kcal/mol; the lowest conformer "
                   + ("changes" if out["lowest_changes"] else "stays the same") + f"; {verdict}.")
    return out
