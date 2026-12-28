"""Deterministic conformer search: RDKit ETKDG sampling → MMFF94 pre-optimisation → GFN2-xTB optimisation.

This is the "xtb conformer search" behind RESP's lowest-energy conformer (docs/phase2_1.md). CREST,
xtb's own metadynamics search, has no Windows build (conda-forge ships it for Linux and macOS
only), so the search samples with RDKit and ranks with GFN2-xTB:

1. **Canonical atom order.** The molecule is renumbered by RDKit canonical ranks before embedding,
   and the coordinates are mapped back afterwards. The same molecule therefore gives the same
   candidates whatever its input atom order.
2. **Sampling.** ETKDGv3 with a fixed seed; the number of embeddings grows with the number of
   rotatable bonds, counting hydroxyl and amine rotors (``n_embed``).
3. **MMFF94** pre-optimisation (UFF where MMFF has no parameters). Duplicates are removed by
   symmetry-aware all-atom RMSD, and the ``max_xtb`` lowest within ``mmff_window`` kcal/mol are kept.
4. **GFN2-xTB** ``--opt tight`` for each candidate, one thread each (``OMP_NUM_THREADS=1``, so the
   result does not depend on thread scheduling). A candidate whose bonding changes during the
   optimisation is dropped, with a note.
5. **Dedupe and rank** by GFN2 energy. Two structures are the same minimum when their energies agree
   within 0.05 kcal/mol and their symmetry-aware RMSD is below 0.1 Å (``Matcher``: minimum over
   graph automorphisms, proper rotations only). Mirror-image conformers (ethanol g+ and g-)
   therefore stay distinct, as they are distinct states. Ties are broken by energy, then by
   torsion values, never by run order.

References: ETKDG, Riniker & Landrum, J. Chem. Inf. Model. 2015, 55, 2562; GFN2-xTB, Bannwarth,
Ehlert & Grimme, J. Chem. Theory Comput. 2019, 15, 1652.
"""
from __future__ import annotations

import re
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import tools
from ..model.system import System

HARTREE_KCAL = 627.5094740631
R_KCAL = 0.0019872043          # kcal/(mol K)


class ConformerError(RuntimeError):
    pass


@dataclass(eq=False)     # identity, not array comparison
class Conformer:
    xyz: np.ndarray            # Å, in the System's atom order
    energy: float              # Eh, GFN2-xTB
    label: str = ""
    torsions: dict = field(default_factory=dict)   # "i-j-k-l" (1-based) -> degrees
    signature: float = 0.0                         # chirality_signature (mirror images: opposite sign)


@dataclass
class SearchResult:
    conformers: list[Conformer]        # sorted, lowest GFN2 energy first
    method: str
    n_embedded: int
    n_optimised: int
    notes: list[str] = field(default_factory=list)

    def relative_kcal(self) -> list[float]:
        e0 = self.conformers[0].energy
        return [(c.energy - e0) * HARTREE_KCAL for c in self.conformers]

    def table(self) -> list[dict]:
        return [{"rank": i + 1, "dE_kcal": round(d, 3), "E_h": round(c.energy, 8), "torsions": c.torsions}
                for i, (c, d) in enumerate(zip(self.conformers, self.relative_kcal()))]


# --------------------------------------------------------------------------- geometry helpers
def dihedral(p0, p1, p2, p3) -> float:
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - b0.dot(b1) * b1, b2 - b2.dot(b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v).dot(w), v.dot(w))))


def rotor_quads(s: System) -> list[tuple[int, int, int, int]]:
    """One torsion i-j-k-l per rotatable single bond j-k (non-ring, both ends with another neighbour).
    The outer atoms are the heaviest neighbours (lowest index on ties), so the choice is canonical
    for a given atom order. Hydroxyl, thiol and amine rotors count; their outer atom is the H."""
    from ..build.rdkit_bridge import rdkit_from_system
    mol = rdkit_from_system(s)
    ring = mol.GetRingInfo()
    out = []
    for b in mol.GetBonds():
        if b.GetBondTypeAsDouble() != 1.0 or ring.NumBondRings(b.GetIdx()):
            continue
        j, k = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        nj = [a for a in mol.GetAtomWithIdx(j).GetNeighbors() if a.GetIdx() != k]
        nk = [a for a in mol.GetAtomWithIdx(k).GetNeighbors() if a.GetIdx() != j]
        if not nj or not nk:
            continue
        pick = lambda ns: min(ns, key=lambda a: (-a.GetAtomicNum(), a.GetIdx())).GetIdx()
        i, l_ = pick(nj), pick(nk)
        out.append((i, j, k, l_) if j < k else (l_, k, j, i))
    return sorted(out, key=lambda q: (q[1], q[2]))


def torsions_of(xyz: np.ndarray, quads) -> dict:
    return {"-".join(str(a + 1) for a in q): round(dihedral(*xyz[list(q)]), 1) for q in quads}


def stereo_signature(s: System, xyz: np.ndarray) -> tuple:
    """R/S of every stereocentre and E/Z of every stereo double bond, perceived from 3D coordinates
    (this also covers ring cis/trans, which shows up as a pair of stereocentres)."""
    from rdkit import Chem

    from ..build.rdkit_bridge import rdkit_from_system
    m = Chem.Mol(rdkit_from_system(s))
    conf = m.GetConformer()
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, p.tolist())
    Chem.AssignStereochemistryFrom3D(m)
    centres = tuple(Chem.FindMolChiralCenters(m, includeUnassigned=False, useLegacyImplementation=False))
    bonds = tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetStereo())) for b in m.GetBonds()
                         if b.GetStereo() != Chem.BondStereo.STEREONONE))
    return centres, bonds


def _bonded_ok(s: System, xyz: np.ndarray) -> bool:
    """Same bonding as the System: bonded pairs < 1.35 × covalent sum, no non-bonded pair < 1.0 × sum."""
    from rdkit import Chem
    pt = Chem.GetPeriodicTable()
    r = np.array([pt.GetRcovalent(int(z)) for z in s.elements])
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
    lim = r[:, None] + r[None]
    bonded = np.zeros_like(d, dtype=bool)
    for a, b in s.topology["bonds"]["atoms"]:
        bonded[int(a), int(b)] = bonded[int(b), int(a)] = True
    if np.any(d[bonded] > 1.35 * lim[bonded]):
        return False
    np.fill_diagonal(d, np.inf)
    return not np.any((d < 1.0 * lim) & ~bonded)


MIRROR = np.array([-1.0, 1.0, 1.0])


class Matcher:
    """Symmetry-aware RMSD between two geometries of one molecule.

    The minimum over the molecule's graph automorphisms (equivalent atoms may swap labels, such as the
    three methyl hydrogens) of the Kabsch RMSD after a *proper* rotation. Reflection is not allowed,
    so mirror-image conformers are told apart."""

    def __init__(self, s: System, max_matches: int = 20000):
        from rdkit import Chem

        from ..build.rdkit_bridge import rdkit_from_system
        mol = Chem.Mol(rdkit_from_system(s))
        self.perms = np.array(mol.GetSubstructMatches(mol, uniquify=False, useChirality=False,
                                                      maxMatches=max_matches), dtype=int)
        if not len(self.perms):
            self.perms = np.arange(s.n_atoms)[None]

    def rms(self, xa: np.ndarray, xb: np.ndarray) -> float:
        a = xa - xa.mean(0)
        best = np.inf
        for chunk in np.array_split(self.perms, max(1, len(self.perms) // 2000)):
            b = xb[chunk] - xb.mean(0)                                   # (m, n, 3)
            h = np.einsum("ni,mnj->mij", a, b)
            u, _, vt = np.linalg.svd(h)
            d = np.sign(np.linalg.det(np.einsum("mij,mjk->mik", u, vt)))
            u[:, :, -1] *= d[:, None]                                     # proper rotation only
            r = np.einsum("mij,mjk->mik", u, vt)
            diff = np.einsum("ni,mij->mnj", a, r) - b
            best = min(best, float(np.sqrt((diff ** 2).sum(axis=(1, 2)).min() / len(a))))
        return best


def same_minimum(a: Conformer, b: Conformer, matcher: Matcher, e_tol_kcal: float = 0.05, rms_tol: float = 0.1) -> bool:
    """Same minimum: energies within ``e_tol_kcal`` and symmetry-aware RMSD below ``rms_tol`` Å."""
    if abs(a.energy - b.energy) * HARTREE_KCAL > e_tol_kcal:
        return False
    return matcher.rms(a.xyz, b.xyz) < rms_tol


def chirality_signature(s: System, xyz: np.ndarray, quads) -> float:
    """Σ over rotor bonds j-k and all neighbour pairs (i of j, l of k) of Z_i·Z_l·sin φ_ijkl.
    It does not change when equivalent atoms swap labels or the atom order changes, and it flips
    sign under reflection. That orders mirror-image conformers (g+ before g-) canonically."""
    nb = s.neighbors()
    z = s.elements
    tot = 0.0
    for _, j, k, _ in quads:
        for i in nb[j]:
            if i == k:
                continue
            for l_ in nb[k]:
                if l_ != j:
                    tot += float(z[i] * z[l_]) * np.sin(np.radians(dihedral(xyz[i], xyz[j], xyz[k], xyz[l_])))
    return tot


def _sort_key(c: Conformer) -> tuple:
    # energy to 1e-6 Eh (xtb opt tight converges to ~1e-7), then the chirality signature (orders
    # mirror images), never the order in which runs finished or the input atom order
    return (round(c.energy, 6), -round(c.signature, 2))


def is_chiral_conformer(xyz: np.ndarray, matcher: Matcher, rms_tol: float = 0.1) -> bool:
    """True if the mirror image cannot be rotated onto the conformer, i.e. it is a distinct state."""
    return matcher.rms(xyz, xyz * MIRROR) >= rms_tol


def mirror_partner(c: Conformer, others: list[Conformer], matcher: Matcher, e_tol_kcal: float = 0.05) -> Conformer | None:
    """The conformer in ``others`` that is ``c``'s mirror image (same energy, reflected geometry), if any."""
    if not is_chiral_conformer(c.xyz, matcher):
        return None
    m = Conformer(c.xyz * MIRROR, c.energy)
    for o in others:
        if o is not c and same_minimum(m, o, matcher, e_tol_kcal=e_tol_kcal):
            return o
    return None


# --------------------------------------------------------------------------- xtb
def _xtb_env() -> dict:
    return {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_STACKSIZE": "500M",
            "XTBHOME": str(tools.xtb().path.parent) if tools.xtb().ok else ""}


def xtb_optimise(symbols, xyz: np.ndarray, charge: int, uhf: int, wd: Path, timeout: float = 600) -> tuple[np.ndarray, float]:
    """GFN2-xTB ``--opt tight`` in ``wd``; returns (xyz Å, energy Eh)."""
    xtb = tools.xtb().require()
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "start.xyz").write_text(f"{len(xyz)}\n\n" + "\n".join(
        f"{s:2s} {x:16.10f} {y:16.10f} {z:16.10f}" for s, (x, y, z) in zip(symbols, xyz)) + "\n", encoding="ascii")
    # --norestart: xtb otherwise starts its SCF from an xtbrestart left in the folder by an earlier run, and the
    # minimum comes out a little different (0.01-0.04 kcal/mol here), so a rerun no longer matched the first run and
    # none of RESP's finished ORCA steps could be reused (2026-12-11). A stale xtbopt.xyz is removed for the same reason.
    (wd / "xtbopt.xyz").unlink(missing_ok=True)
    r = tools.run([xtb, "start.xyz", "--gfn", "2", "--opt", "tight", "--chrg", str(charge), "--uhf", str(uhf),
                   "--norestart"], cwd=wd, env=_xtb_env(), timeout=timeout)
    (wd / "xtb.out").write_text(r.stdout + r.stderr, encoding="utf-8")
    opt = wd / "xtbopt.xyz"
    if r.returncode != 0 or not opt.exists():
        raise ConformerError(f"xtb failed (exit {r.returncode}) in {wd}: {(r.stdout + r.stderr)[-600:]}")
    lines = opt.read_text().splitlines()
    n = int(lines[0])
    m = re.search(r"energy:\s*([-\d.]+)", lines[1])
    if not m:
        raise ConformerError(f"no energy in {opt}")
    return np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2:2 + n]]), float(m.group(1))


# --------------------------------------------------------------------------- search
def n_embed_for(n_rotors: int) -> int:
    return int(min(300, 30 + 30 * n_rotors))


def search(s: System, seed: int = 0xF00D, n_embed: int | None = None, max_xtb: int = 20, mmff_window: float = 10.0,
           rmsd: float = 0.25, nprocs: int | None = None, workdir: str | Path | None = None, log=None) -> SearchResult:
    """Distinct GFN2-xTB minima of ``s``, lowest first. Deterministic for a given molecule."""
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign

    from ..build.rdkit_bridge import rdkit_from_system
    from . import qmcost
    nprocs = nprocs or qmcost.default_nprocs()
    say = log or (lambda m: None)
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_conf_"))
    wd.mkdir(parents=True, exist_ok=True)
    notes: list[str] = []
    mol0 = Chem.Mol(rdkit_from_system(s))
    # The built geometry fixes the stereochemistry (R/S centres, E/Z bonds, ring cis/trans). Take it
    # from the 3D coordinates BEFORE dropping them, so ETKDG embeds that stereoisomer only.
    Chem.AssignStereochemistryFrom3D(mol0)
    ref_stereo = stereo_signature(s, s.positions)
    ranks = list(Chem.CanonicalRankAtoms(mol0, breakTies=True))
    order = sorted(range(mol0.GetNumAtoms()), key=lambda i: ranks[i])     # canonical position -> original index
    mol = Chem.RenumberAtoms(mol0, order)
    mol.RemoveAllConformers()
    quads = rotor_quads(s)
    ne = n_embed or n_embed_for(len(quads))
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.numThreads = 1
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=ne, params=ps))
    if not cids:
        raise ConformerError("RDKit could not embed any conformer")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=5000, numThreads=1)
        ff = "MMFF94"
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=5000, numThreads=1)
        ff = "UFF"
        notes.append("MMFF94 has no parameters for this molecule; UFF used for pre-optimisation")
    e = [r[1] if r[0] != -1 else 1e9 for r in res]
    idx = sorted(range(len(cids)), key=lambda k: (round(e[k], 6), k))
    emin = e[idx[0]]
    keep: list[int] = []
    for k in idx:
        if e[k] - emin > mmff_window:
            break
        if all(rdMolAlign.GetBestRMS(mol, mol, cids[j], cids[k], maxMatches=2000) > rmsd for j in keep):
            keep.append(k)
        if len(keep) == max_xtb:
            break
    inv = np.argsort(order)                     # original index -> canonical position

    def orig_xyz(cid: int) -> np.ndarray:
        return np.array(mol.GetConformer(cid).GetPositions())[inv]

    net = int(s.atoms.get("formal_charge", np.zeros(1)).sum())
    uhf = (int(s.elements.sum()) - net) % 2
    syms = s.symbols()
    say(f"Conformers: {len(cids)} ETKDG embeddings, {len(keep)} distinct {ff} minima -> GFN2-xTB")

    def run(n_k):
        n, k = n_k
        try:
            xyz, en = xtb_optimise(syms, orig_xyz(cids[k]), net, uhf, wd / f"cand{n + 1:03d}")
            return n, xyz, en, None
        except ConformerError as exc:
            return n, None, None, str(exc)
    with ThreadPoolExecutor(max_workers=max(1, nprocs)) as pool:
        results = sorted(pool.map(run, enumerate(keep)), key=lambda r: r[0])
    found: list[Conformer] = []
    matcher = Matcher(s)
    for n, xyz, en, err in results:
        if err:
            notes.append(f"candidate {n + 1}: {err.splitlines()[0]}")
            continue
        if not _bonded_ok(s, xyz):
            notes.append(f"candidate {n + 1}: bonding changed during GFN2-xTB optimisation; dropped")
            continue
        if stereo_signature(s, xyz) != ref_stereo:
            notes.append(f"candidate {n + 1}: stereochemistry differs from the built molecule; dropped")
            continue
        c = Conformer(xyz, en, torsions=torsions_of(xyz, quads), signature=chirality_signature(s, xyz, quads))
        if not any(same_minimum(c, f, matcher) for f in found):
            found.append(c)
    if not found:
        raise ConformerError("no GFN2-xTB conformer survived; see " + str(wd))
    found.sort(key=_sort_key)
    for i, c in enumerate(found):
        c.label = f"xtb{i + 1}"
    out = SearchResult(found, f"RDKit ETKDGv3 (seed {seed}, {len(cids)} embeddings) + {ff} + GFN2-xTB opt tight "
                       f"(xtb {xtb_version()})", len(cids), len(keep), notes)
    say("Conformers: " + ", ".join(f"{c.label} {d:+.2f} kcal/mol" for c, d in zip(found, out.relative_kcal())))
    return out


def xtb_version() -> str:
    t = tools.xtb()
    if not t.ok:
        return "?"
    r = tools.run([t.path, "--version"], env=_xtb_env(), timeout=60)
    m = re.search(r"version\s+([\d.]+)", r.stdout + r.stderr)
    return m.group(1) if m else "?"


def boltzmann(energies_eh: list[float], T: float = 298.15) -> np.ndarray:
    e = np.array(energies_eh)
    w = np.exp(-(e - e.min()) * HARTREE_KCAL / (R_KCAL * T))
    return w / w.sum()

