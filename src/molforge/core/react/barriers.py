"""Exchange barriers from QM (Si/B stage 0; user decisions 2026-11-25, docs/si_b_plan.md).

Model reactions of the exchange chemistries for Si and B vitrimers, each an atom-mapped elementary step. Where the
literature disputes the mechanism, both pathways are computed:

* **Dioxaborolanes** (Röttger et al., Science 356 (2017) 62).
  - **1a, direct metathesis:** the four-centre B2O2 step (Röttger's proposal goes through a zwitterionic adduct).
  - **1b, nucleophile-assisted ring opening:** by an alcohol (Brunet et al. found metathesis unlikely; Teotonico et
    al., Polym. Chem. 2024, DOI 10.1039/d3py01047c, found both possible for dioxaborinanes, the nucleophile much
    faster).
* **Silyl ethers** (Nishimura, Chung, Muradyan, Guan, J. Am. Chem. Soc. 139 (2017) 14881). The mechanism was called
  unclear by the same group in 2019.
  - **2a:** direct silyl ether metathesis.
  - **2b:** exchange with a free alcohol.
* **Siloxanes** (Zheng, McCarthy, J. Am. Chem. Soc. 134 (2012) 2024: equilibration by a silanolate).
  - **3a:** uncatalysed disiloxane metathesis.
  - **3b:** silanolate attack on a disiloxane; the bare anion, so the barrier is measured from the ion-molecule
    complex.

The substituents are small (methyl, ethyl) to keep stage 0 cheap; the report says so.

The work here is all GFN2-xTB and costs nothing:
1. reactants built and optimised; several reactant-complex poses;
2. each pose's product complex reached by driving the bond changes with xtb distance constraints;
3. NEB-TS (ORCA with xtb);
4. a frequency check (exactly one imaginary mode);
5. an IRC that must reach the reactant on one side and the product on the other.

The poses that pass give the TS conformers. Monomer conformers come from repeated embeddings and xtb optimisations.
The DFT and DLPNO-CCSD(T) work on the cluster is ``export``'s job.
"""
from __future__ import annotations

import json
import math
import os
import re
import shutil
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from .. import tools

COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "Si": 1.11, "S": 1.05}   # Å (Cordero et al. 2008)
BOND_SCALE = 1.25          # a bond: distance below 1.25 x the sum of covalent radii
APPROACH = 2.8             # Å between the two reacting atoms in a reactant-complex pose
BREAK_TO = 3.1             # Å: a breaking bond driven to this length when the product complex is made


class BarrierError(RuntimeError):
    pass


@dataclass
class Pathway:
    id: str
    chemistry: int                          # 1 dioxaborolane, 2 silyl ether, 3 siloxane (the user's priority order)
    title: str
    reactants: list[str]                    # SMILES with atom maps on the reacting atoms (and a moving H)
    form: list[tuple[int, int]]             # map numbers
    break_: list[tuple[int, int]]
    charge: int = 0
    mult: int = 1
    citation: str = ""
    note: str = ""


CHEMISTRY = {1: "dioxaborolane metathesis (Röttger et al., Science 356 (2017) 62)",
             2: "silyl ether exchange (Nishimura et al., J. Am. Chem. Soc. 139 (2017) 14881)",
             3: "siloxane equilibration (Zheng & McCarthy, J. Am. Chem. Soc. 134 (2012) 2024)"}

PATHWAYS = [
    Pathway("1a", 1, "dioxaborolane metathesis, direct (four-centre B2O2 step)",
            ["C[B:1]1[O:2]CCO1", "C[B:3]1[O:4]CCO1"], [(1, 4), (3, 2)], [(1, 2), (3, 4)],
            citation="Röttger et al., Science 356 (2017) 62",
            note="the first B-O/B-O exchange; it opens both rings into one ten-membered ring"),
    Pathway("1b", 1, "dioxaborolane ring opening by an alcohol (nucleophile-assisted)",
            ["C[B:1]1[O:2]CCO1", "C[O:3][H:4]"], [(1, 3), (2, 4)], [(1, 2), (3, 4)],
            citation="Brunet et al.; Teotonico et al., Polym. Chem. 2024, 10.1039/d3py01047c",
            note="methanol as the network's free hydroxyl"),
    Pathway("2a", 2, "silyl ether metathesis, direct (four-centre Si2O2 step)",
            ["C[Si:1](C)(C)[O:2]C", "C[Si:3](C)(C)[O:4]CC"], [(1, 4), (3, 2)], [(1, 2), (3, 4)],
            citation="Nishimura et al., J. Am. Chem. Soc. 139 (2017) 14881"),
    Pathway("2b", 2, "silyl ether exchange with a free alcohol",
            ["C[Si:1](C)(C)[O:2]C", "CC[O:3][H:4]"], [(1, 3), (2, 4)], [(1, 2), (3, 4)],
            citation="Nishimura et al., J. Am. Chem. Soc. 139 (2017) 14881",
            note="uncatalysed; the 2019 follow-up found camphorsulfonic acid the most active catalyst"),
    Pathway("3a", 3, "disiloxane metathesis, uncatalysed (four-centre Si2O2 step)",
            ["C[Si:1](C)(C)[O:2][Si](C)(C)C", "C[Si:3](C)(C)[O:4][Si](C)(C)C"], [(1, 4), (3, 2)], [(1, 2), (3, 4)],
            citation="Zheng & McCarthy, J. Am. Chem. Soc. 134 (2012) 2024 (without the catalyst)"),
    Pathway("3b", 3, "disiloxane exchange by a silanolate (anionic, catalysed)",
            ["C[Si:1](C)(C)[O:2][Si](C)(C)C", "C[Si](C)(C)[O-:3]"], [(1, 3)], [(1, 2)], charge=-1,
            citation="Zheng & McCarthy, J. Am. Chem. Soc. 134 (2012) 2024",
            note="the bare silanolate (no counter-ion): the barrier is taken from the ion-molecule complex"),
]
BY_ID = {p.id: p for p in PATHWAYS}


# --------------------------------------------------------------------------- molecules
@dataclass
class Mol:
    symbols: list[str]
    xyz: np.ndarray
    charge: int
    maps: dict[int, int]                    # map number -> atom index
    smiles: str


def build(smiles: str, seed: int = 7) -> Mol:
    """3D structure of a mapped SMILES (RDKit ETKDG, mapped hydrogens kept), not yet optimised."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    ps = Chem.SmilesParserParams()
    ps.removeHs = False                                    # a mapped [H:n] (the hydrogen that moves) must stay
    m = Chem.MolFromSmiles(smiles, ps)
    if m is None:
        raise BarrierError(f"bad SMILES {smiles}")
    m = Chem.AddHs(m)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    if AllChem.EmbedMolecule(m, p) != 0:
        raise BarrierError(f"no 3D embedding for {smiles}")
    xyz = m.GetConformer().GetPositions()
    maps = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    charge = sum(a.GetFormalCharge() for a in m.GetAtoms())
    return Mol([a.GetSymbol() for a in m.GetAtoms()], np.asarray(xyz, float), int(charge), maps, smiles)


def bonds_of(symbols: list[str], xyz: np.ndarray) -> set[tuple[int, int]]:
    x = np.asarray(xyz, float)
    d = np.linalg.norm(x[:, None] - x[None], axis=2)
    r = np.array([COV.get(s, 0.8) for s in symbols])
    lim = BOND_SCALE * (r[:, None] + r[None])
    i, j = np.nonzero(np.triu(d < lim, 1))
    return {(int(a), int(b)) for a, b in zip(i, j)}


def write_xyz(path: Path, symbols, xyz, comment: str = "") -> Path:
    path = Path(path)
    path.write_text(f"{len(symbols)}\n{comment}\n" + "".join(
        f"{s:2s} {x:16.10f} {y:16.10f} {z:16.10f}\n" for s, (x, y, z) in zip(symbols, xyz)), encoding="ascii",
        newline="\n")
    return path


def read_xyz(path: Path) -> tuple[list[str], np.ndarray, str]:
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    n = int(lines[0])
    rows = [ln.split() for ln in lines[2:2 + n]]
    return [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows]), lines[1]


# --------------------------------------------------------------------------- xtb
def _xtb_env() -> dict:
    from ..ff.conformers import _xtb_env as env
    return env()


def xtb_opt(symbols, xyz, charge: int, wd: Path, constraints: list[tuple[int, int, float]] | None = None,
            mult: int = 1, timeout: float = 1200) -> tuple[np.ndarray, float]:
    """GFN2-xTB optimisation (``--opt tight``), optionally with distance constraints (0-based atoms, Å)."""
    xtb = tools.xtb().require()
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    write_xyz(wd / "start.xyz", symbols, xyz)
    args = [xtb, "start.xyz", "--gfn", "2", "--opt", "tight", "--chrg", str(charge), "--uhf", str(mult - 1)]
    if constraints:
        lines = ["$constrain", "  force constant=1.0"] + [f"  distance: {i + 1}, {j + 1}, {d:.4f}" for i, j, d in
                                                           constraints] + ["$end"]
        (wd / "constrain.inp").write_text("\n".join(lines) + "\n", encoding="ascii")
        args += ["--input", "constrain.inp"]
    r = tools.run(args, cwd=wd, env=_xtb_env(), timeout=timeout)
    (wd / "xtb.out").write_text(r.stdout + r.stderr, encoding="utf-8")
    if r.returncode != 0 or not (wd / "xtbopt.xyz").exists():
        raise BarrierError(f"xtb failed in {wd}: {(r.stdout + r.stderr)[-400:]}")
    _s, x, comment = read_xyz(wd / "xtbopt.xyz")
    m = re.search(r"energy:\s*([-\d.]+)", comment)
    return x, float(m.group(1)) if m else float("nan")


def otool_xtb_dir() -> Path:
    """The folder with ``otool_xtb``, the name ORCA calls xtb by: a copy of MolForge's xtb, made once."""
    x = Path(tools.xtb().require())
    name = "otool_xtb.exe" if os.name == "nt" else "otool_xtb"
    if not (x.parent / name).exists():
        shutil.copy2(x, x.parent / name)
    return x.parent


def orca(inp: str, wd: Path, name: str, timeout: float = 7200) -> str:
    """Run a local ORCA input (``name``.inp) in ``wd`` with xtb reachable; returns the output text."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    (wd / f"{name}.inp").write_text(inp, encoding="ascii", newline="\n")
    env = {**os.environ, **_xtb_env(), "PATH": str(otool_xtb_dir()) + os.pathsep + os.environ.get("PATH", "")}
    exe = tools.orca().require()
    r = tools.run([exe, f"{name}.inp"], cwd=wd, env=env, timeout=timeout)
    out = (r.stdout or "") + (r.stderr or "")
    (wd / f"{name}.out").write_text(out, encoding="utf-8")
    return out


def frequencies(out: str) -> list[float]:
    """The vibrational frequencies (cm-1) of an ORCA output, imaginary ones negative, the six (or five) zeros left out."""
    blk = out.rsplit("VIBRATIONAL FREQUENCIES", 1)
    if len(blk) < 2:
        return []
    f = [float(m.group(1)) for m in re.finditer(r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1", blk[1].split("NORMAL MODES")[0],
                                                re.M)]
    return [w for w in f if abs(w) > 1e-6]


# --------------------------------------------------------------------------- the path search
@dataclass
class Step:
    """One elementary step of a path: its TS (GFN2-xTB) and the minima its IRC connects ("R", "I" or "P")."""
    ts_xyz: list
    energy: float                           # Eh
    imag: float                             # cm-1
    frm: str
    to: str


@dataclass
class Candidate:
    """One pose's path from the reactant complex to the product complex: one step, or two through an intermediate
    (a dioxaborolane metathesis at xtb goes through a B2O2-bridged dimer, 2026-11-26)."""
    pose: int
    steps: list
    reactant_xyz: list                      # the reactant complex (an IRC end, optimised)
    product_xyz: list
    e_reactant: float
    e_product: float
    intermediate_xyz: list | None = None
    e_intermediate: float | None = None
    intermediate_bonds: list | None = None

    @property
    def energy(self) -> float:              # the rate-limiting TS
        return max(s["energy"] if isinstance(s, dict) else s.energy for s in self.steps)

    @property
    def imag(self) -> float:
        top = max(self.steps, key=lambda s: s["energy"] if isinstance(s, dict) else s.energy)
        return top["imag"] if isinstance(top, dict) else top.imag


@dataclass
class Prepared:
    pathway: dict
    symbols: list[str]
    reactant_bonds: list
    product_bonds: list
    candidates: list[Candidate] = field(default_factory=list)
    monomers: list[dict] = field(default_factory=list)      # per reactant: symbols, charge, conformers [(xyz, e)]
    notes: list[str] = field(default_factory=list)

    def barrier_xtb_kcal(self) -> float | None:
        if not self.candidates:
            return None
        c = self.candidates[0]
        return (c.energy - c.e_reactant) * 627.509474

    def n_steps(self) -> int:
        return len(self.candidates[0].steps) if self.candidates else 0

    def to_dict(self) -> dict:
        return asdict(self)


def _rotation(rng) -> np.ndarray:
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
                     [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
                     [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]])


def open_directions(x1: np.ndarray, a1: int, n: int, rng) -> list[np.ndarray]:
    """``n`` well-separated approach directions to atom ``a1``, the most open first: a point APPROACH Å out along each
    is as far as possible from molecule 1's other atoms (a trigonal boron's open face, a silicon's free side)."""
    others = np.delete(x1, a1, axis=0)
    u = rng.normal(size=(2000, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    pts = x1[a1] + APPROACH * u
    clear = np.linalg.norm(pts[:, None] - others[None], axis=2).min(1) if len(others) else np.full(len(u), 9.0)
    out = []
    for k in np.argsort(-clear):
        if all(np.dot(u[k], v) < 0.8 for v in out):                    # at least ~37 degrees apart
            out.append(u[k])
        if len(out) == n:
            break
    return out


def _pose(x1: np.ndarray, x2: np.ndarray, a1: int, a2: int, u: np.ndarray, rng) -> np.ndarray | None:
    """Molecule 2 placed with its atom a2 at APPROACH Å from molecule 1's atom a1 along ``u``, turned so that it
    clashes with nothing and its bulk points away from molecule 1; None after 300 tries."""
    c1 = x1.mean(0)
    # a crowded centre (silicon with three methyls, 2026-11-26) may need the partner a little further out: xtb
    # optimises the complex afterwards, so the pose only has to be free of clashes
    for dist in (APPROACH, APPROACH + 0.4, APPROACH + 0.8):
        target = x1[a1] + dist * u
        for _ in range(300):
            y = (x2 - x2[a2]) @ _rotation(rng).T + target
            d = np.linalg.norm(x1[:, None] - y[None], axis=2)
            d[a1, a2] = 10.0
            if d.min() > 1.5 and np.linalg.norm(y.mean(0) - c1) >= np.linalg.norm(target - c1):
                return y
    return None


def _ts_search(d: Path, tag: str, symbols, start, end, charge: int, mult: int, threads: int) -> dict | str:
    """NEB-TS from ``start`` to ``end`` (xtb), the frequency check and the IRC; the IRC ends optimised. Returns the TS
    and its ends (xyz, energy, bonds), or the reason it failed."""
    d = Path(d) / tag
    d.mkdir(parents=True, exist_ok=True)
    write_xyz(d / "start.xyz", symbols, start)
    write_xyz(d / "end.xyz", symbols, end)
    neb = orca(f"! XTB2 NEB-TS\n%pal nprocs {threads} end\n%neb NEB_End_XYZFile \"end.xyz\" Nimages 10 end\n"
               f"* xyzfile {charge} {mult} start.xyz\n", d, "neb")
    ts_file = d / "neb_NEB-TS_converged.xyz"
    if "THE TS OPTIMIZATION HAS CONVERGED" not in neb or not ts_file.exists():
        return "NEB-TS did not converge"
    _s, xt, _c = read_xyz(ts_file)
    write_xyz(d / "ts.xyz", symbols, xt)
    fq = orca(f"! XTB2 Freq\n%pal nprocs {threads} end\n* xyzfile {charge} {mult} ts.xyz\n", d, "ts_freq")
    imag = [w for w in frequencies(fq) if w < -20.0]
    if len(imag) != 1:
        return f"the TS has {len(imag)} imaginary modes ({imag[:3]})"
    et = float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", fq)[-1])
    orca(f"! XTB2 IRC\n%pal nprocs {threads} end\n%irc MaxIter 150 end\n* xyzfile {charge} {mult} ts.xyz\n", d, "irc")
    ends = []
    for s in ("F", "B"):
        f = d / f"irc_IRC_{s}.xyz"
        if not f.exists():
            return "the IRC did not finish"
        _s, xe, _c = read_xyz(f)
        xo, eo = xtb_opt(symbols, xe, charge, d / f"end_{s}", mult=mult)
        ends.append((xo, eo, bonds_of(symbols, xo)))
    return {"ts": xt, "e": et, "imag": imag[0], "ends": ends}


def prepare(pw: Pathway, workdir: Path, n_poses: int = 4, n_conf: int = 6, seed: int = 20261125, log=None,
            threads: int = 4) -> Prepared:
    """The xtb part of stage 0 for one pathway, all here (see the module text). A path may have one step or two:
    when the IRC of the first TS ends at a minimum that is neither the reactant nor the product (an intermediate), the
    missing step is searched too, and both TSs must be confirmed by their IRCs."""
    say = log or (lambda m: None)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    if len(pw.reactants) != 2:
        raise BarrierError("stage 0 pathways are bimolecular")
    mols = [build(s, seed + k) for k, s in enumerate(pw.reactants)]
    opt = []
    for k, m in enumerate(mols):
        x, _e = xtb_opt(m.symbols, m.xyz, m.charge, wd / f"mono{k}" / "start")
        opt.append(x)
    symbols = mols[0].symbols + mols[1].symbols
    off = len(mols[0].symbols)

    def atom(mapno: int) -> int:
        for k, m in enumerate(mols):
            if mapno in m.maps:
                return m.maps[mapno] + (off if k else 0)
        raise BarrierError(f"{pw.id}: map number {mapno} is in no reactant")

    form = [tuple(sorted((atom(i), atom(j)))) for i, j in pw.form]
    brk = [tuple(sorted((atom(i), atom(j)))) for i, j in pw.break_]
    r_bonds = bonds_of(mols[0].symbols, opt[0]) | {(i + off, j + off) for i, j in bonds_of(mols[1].symbols, opt[1])}
    for b in brk:
        if b not in r_bonds:
            raise BarrierError(f"{pw.id}: the breaking bond {b} is not a bond of the reactants")
    p_bonds = (r_bonds - set(brk)) | set(form)
    a1, a2 = next((i, j - off) for i, j in form if i < off <= j)
    out = Prepared(asdict(pw), symbols, sorted(r_bonds), sorted(p_bonds))

    def label(b: set) -> str:
        return "R" if b == r_bonds else "P" if b == p_bonds else "I"

    seen = []
    dirs = open_directions(opt[0], a1, n_poses, rng)
    for k in range(n_poses):
        d = wd / f"pose{k}"
        y = _pose(opt[0], opt[1], a1, a2, dirs[k % len(dirs)], rng)
        if y is None:
            out.notes.append(f"pose {k}: no clash-free placement")
            continue
        x0 = np.vstack([opt[0], y])
        try:
            xr, _er = xtb_opt(symbols, x0, pw.charge, d / "reactant", mult=pw.mult)
            cons = [(i, j, COV[symbols[i]] + COV[symbols[j]]) for i, j in form] + [(i, j, BREAK_TO) for i, j in brk]
            xc, _ = xtb_opt(symbols, xr, pw.charge, d / "drive", cons, mult=pw.mult)
            xp, _ep = xtb_opt(symbols, xc, pw.charge, d / "product", mult=pw.mult)
        except BarrierError as e:
            out.notes.append(f"pose {k}: {e}")
            continue
        if bonds_of(symbols, xr) != r_bonds:
            out.notes.append(f"pose {k}: the reactant complex reacted or fell apart during optimisation")
            continue
        if bonds_of(symbols, xp) != p_bonds:
            out.notes.append(f"pose {k}: the driven product relaxed to another structure")
            continue
        try:
            first = _ts_search(d, "s0", symbols, xr, xp, pw.charge, pw.mult, threads)
        except BarrierError as e:
            first = str(e)
        if isinstance(first, str):
            out.notes.append(f"pose {k}: {first}")
            continue
        labs = [label(b) for _x, _e, b in first["ends"]]
        ends = {lab: (x, e, b) for (x, e, b), lab in zip(first["ends"], labs)}
        st = lambda r, a, b_: Step(r["ts"].tolist(), r["e"], r["imag"], a, b_)
        inter = None
        if sorted(labs) == ["P", "R"]:
            steps = [st(first, "R", "P")]
        elif sorted(labs) in (["I", "P"], ["I", "R"]):
            xi, ei, bi = ends["I"]
            inter = (xi, ei, bi)
            if "P" in ends:                                              # the TS found was I -> P: search R -> I
                try:
                    second = _ts_search(d, "s1", symbols, xr, xi, pw.charge, pw.mult, threads)
                except BarrierError as e:
                    second = str(e)
                want, steps_of = ["I", "R"], lambda s2: [st(s2, "R", "I"), st(first, "I", "P")]
            else:                                                        # the TS found was R -> I: search I -> P
                try:
                    second = _ts_search(d, "s1", symbols, xi, xp, pw.charge, pw.mult, threads)
                except BarrierError as e:
                    second = str(e)
                want, steps_of = ["I", "P"], lambda s2: [st(first, "R", "I"), st(s2, "I", "P")]
            if isinstance(second, str):
                out.notes.append(f"pose {k}: an intermediate; the other step: {second}")
                continue
            labs2 = sorted("I" if b == bi else label(b) for _x, _e, b in second["ends"])
            if labs2 != want:
                out.notes.append(f"pose {k}: an intermediate, but the other step's IRC connects {labs2}, not {want}")
                continue
            for (x, e, b) in second["ends"]:
                lab = "I" if b == bi else label(b)
                ends.setdefault(lab, (x, e, b))
            steps = steps_of(second)
        else:
            out.notes.append(f"pose {k}: the IRC connects {sorted(labs)}")
            continue
        if "R" not in ends or "P" not in ends:
            out.notes.append(f"pose {k}: the path has no reactant or product end")
            continue
        cand = Candidate(k, steps, ends["R"][0].tolist(), ends["P"][0].tolist(), ends["R"][1], ends["P"][1],
                         inter[0].tolist() if inter else None, inter[1] if inter else None,
                         sorted(inter[2]) if inter else None)
        if any(abs(cand.energy - e0) * 627.509474 < 0.05 for e0 in seen):
            out.notes.append(f"pose {k}: the same path as an earlier pose")
            continue
        seen.append(cand.energy)
        out.candidates.append(cand)
        path = " -> ".join([steps[0].frm] + [s.to for s in steps])
        say(f"{pw.id} pose {k}: {path}; rate-limiting TS {cand.imag:.0f}i cm-1, xtb barrier "
            f"{(cand.energy - cand.e_reactant) * 627.509474:.1f} kcal/mol from the reactant complex"
            + (f"; intermediate {(cand.e_intermediate - cand.e_reactant) * 627.509474:+.1f}" if inter else ""))
    # a path's step count must match the best path's (the DFT job refines one mechanism per pathway)
    out.candidates.sort(key=lambda c: c.energy)
    if out.candidates:
        n = len(out.candidates[0].steps)
        dropped = [c.pose for c in out.candidates if len(c.steps) != n]
        out.candidates = [c for c in out.candidates if len(c.steps) == n]
        if dropped:
            out.notes.append(f"poses {dropped}: a path with another number of steps than the lowest one; not sent")
    for k, m in enumerate(mols):                                         # monomer conformers
        confs = []
        for c in range(n_conf):
            mm = build(m.smiles, seed + 100 * (k + 1) + c)
            try:
                x, e = xtb_opt(mm.symbols, mm.xyz, mm.charge, wd / f"mono{k}" / f"c{c}")
            except BarrierError:
                continue
            if bonds_of(mm.symbols, x) != bonds_of(m.symbols, opt[k]):
                continue
            if all(abs(e - e0) * 627.509474 > 0.05 for _x, e0 in confs):
                confs.append((x.tolist(), e))
        confs.sort(key=lambda t: t[1])
        out.monomers.append({"smiles": m.smiles, "symbols": m.symbols, "charge": m.charge, "conformers": confs})
    if not out.candidates:
        out.notes.append("no pose gave a path whose IRCs connect the reactant and the product")
    (wd / "prepared.json").write_text(json.dumps(out.to_dict(), indent=1), encoding="utf-8")
    return out


def load(path: Path) -> Prepared:
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    cands = []
    for c in d["candidates"]:
        if "steps" not in c:                     # a one-step candidate written before 2026-11-26
            c = {"pose": c["pose"], "steps": [{"ts_xyz": c["ts_xyz"], "energy": c["energy"], "imag": c["imag"],
                                               "frm": "R", "to": "P"}],
                 "reactant_xyz": c["reactant_xyz"], "product_xyz": c["product_xyz"], "e_reactant": c["e_reactant"],
                 "e_product": c["e_product"]}
        c["steps"] = [Step(**s) for s in c["steps"]]
        cands.append(Candidate(**c))
    d["candidates"] = cands
    return Prepared(**d)


# --------------------------------------------------------------------------- cost
BF = {"H": 6, "B": 31, "C": 31, "N": 31, "O": 31, "Si": 37, "S": 37}   # def2-TZVP contracted functions per atom
REF_BF, REF_MIN = 536, 2.0       # the user's wB97X-D3/def2-TZVP gradient: 536 functions, ~2 min on 16 cores (2026-11)
GRAD_EQUIV = {"screen": 0.3, "optts": 30, "hessian": 15, "irc": 50, "end_opt": 30, "dlpno": 20}


def n_basis(symbols: list[str]) -> int:
    return int(sum(BF.get(s, 31) for s in symbols))


def minutes_per_gradient(symbols: list[str]) -> float:
    """wB97X-D3/def2-TZVP gradient time on 16 cores, scaled as N^3 from the user's own run."""
    return REF_MIN * (n_basis(symbols) / REF_BF) ** 3


def projected_su(prep: Prepared, cores: int = 16) -> dict:
    """The SU projection of one pathway's cluster job. Gradient equivalents:
    - TS conformer screening: 0.3 each;
    - OptTS: 30 gradients and 3 Hessians;
    - TS frequencies: 1 Hessian;
    - IRC: 50;
    - each minimum: 30 to optimise and 1 Hessian;
    - each monomer, the same, scaled to its size;
    - DLPNO-CCSD(T): about 20 gradients each, on the TS and both minima (the monomers by size).
    A Hessian counts as 15 gradients."""
    g = GRAD_EQUIV
    t = minutes_per_gradient(prep.symbols)
    n_ts = max(1, min(3, len(prep.candidates)))
    steps = max(1, prep.n_steps())
    full = steps * (n_ts * g["screen"] + g["optts"] + 4 * g["hessian"] + g["irc"] + 2 * (g["end_opt"] + g["hessian"])
                    + 3 * g["dlpno"])
    mono = 0.0
    for m in prep.monomers:
        tm = minutes_per_gradient(m["symbols"]) / t
        mono += tm * (min(3, len(m["conformers"])) * g["screen"] + g["end_opt"] + g["hessian"] + g["dlpno"])
    minutes = (full + mono) * t
    hours = minutes / 60
    return {"basis_functions": n_basis(prep.symbols), "min_per_gradient": round(t, 2), "steps": steps,
            "gradient_equivalents": round(full + mono, 1), "hours": round(hours, 2), "su": round(hours * cores, 1),
            "walltime_h": max(2, math.ceil(2 * hours)), "su_cap": max(2, math.ceil(2 * hours)) * cores}


# --------------------------------------------------------------------------- the cluster bundle
LEVEL = "wB97X-D3 def2-TZVP def2/J RIJCOSX"                      # the user's choice, 2026-11-25 (the user's reaction fine-tune's level)
CC_LEVEL = "DLPNO-CCSD(T) def2-TZVP def2-TZVP/C def2/J RIJCOSX TightPNO TightSCF"
MAXCORE_MB = 2500
# the shell functions of both job scripts (stage 0 and its follow-up)
QM_FUNCS = r"""fail() { echo "$2" | tee -a qm_error.txt; echo "$1" > .molforge_exit; echo "failed: $2" > .molforge_status; exit "$1"; }
# ORCA leaves the scratch of an IRC's backward half (*.tmp, 400 MB in pathway 1a): never copied back
trap 'rm -f -- *.tmp' EXIT
ORCA=$(command -v orca)
[ -n "$ORCA" ] || fail 127 "orca is not on PATH after the set-up lines of the job script"
inp() {   # inp BASE XYZ CHARGE KEYWORDS BLOCK MULT
    { echo "! $LEVEL TightSCF $4"; echo "%pal nprocs $NPROCS end"; echo "%maxcore $MAXCORE"
      [ -n "$5" ] && printf '%s\n' "$5"; echo "* xyzfile $3 $6 $2"; } > "$1.inp"
}
cc() {    # cc BASE XYZ CHARGE MULT
    { echo "! $CC_LEVEL"; echo "%pal nprocs $NPROCS end"; echo "%maxcore $MAXCORE"; echo "* xyzfile $3 $4 $2"; } > "$1.inp"
}
run() { "$ORCA" "$1.inp" > "$1.out" 2>&1; grep -q "ORCA TERMINATED NORMALLY" "$1.out"; }
opt() {   # opt BASE XYZ CHARGE KEYWORDS BLOCK MULT: an optimisation that must converge. ORCA prints TERMINATED
          # NORMALLY when it stops at its cycle limit too, and skips the frequencies (stage 0, 2026-11-26): then the
          # run restarts from the last geometry with an exact Hessian, twice at most
    inp "$1" "$2" "$3" "$4" "$5" "$6"; run "$1" || return 1
    local t
    for t in 1 2; do
        grep -q "HURRAY" "$1.out" && return 0
        grep -q "did not converge" "$1.out" || return 1
        echo "$1: stopped at the cycle limit; restart $t from its last geometry"
        cp "$1.xyz" "$1_restart$t.xyz"; mv "$1.out" "$1_try$t.out"
        inp "$1" "$1_restart$t.xyz" "$3" "$4" "${5:-%geom Calc_Hess true MaxIter 200 end}" "$6"; run "$1" || return 1
    done
    grep -q "HURRAY" "$1.out"
}
energy() { grep "FINAL SINGLE POINT ENERGY" "$1.out" | tail -n 1 | awk '{print $5}'; }
pick() {  # pick PREFIX CHARGE MULT: the candidate PREFIX_c*.xyz with the lowest DFT single-point energy
    local best="" be="" f b e
    for f in "$1"_c*.xyz; do
        [ -e "$f" ] || continue
        b="sp_${f%.xyz}"; inp "$b" "$f" "$2" "" "" "$3"
        run "$b" || continue
        e=$(energy "$b")
        if [ -z "$be" ] || awk -v a="$e" -v b="$be" 'BEGIN{exit !(a < b)}'; then be=$e; best=$f; fi
    done
    echo "$best"
}
"""
RUN_SH = r"""#!/bin/bash
# MolForge Si/B stage 0: one exchange pathway (pathway.env). DFT: TS conformer screen, OptTS + frequencies (exactly one
# imaginary mode), IRC to both minima, both minima and the monomers optimised with frequencies; DLPNO-CCSD(T) single
# points on the TS, both minima and the monomers. MolForge reads the results back (molforge barriers-import).
set -uo pipefail
cd "$(dirname "$0")"
source ./pathway.env
""" + QM_FUNCS + r"""echo running > .molforge_status
start=$(date +%s)
for k in $(seq 0 $((NSTEPS - 1))); do     # each elementary step of the path: its TS, IRC and both minima
    TS0=$(pick "ts$k" "$CHARGE" "$MULT"); [ -n "$TS0" ] || fail 2 "step $k: no TS candidate finished its single point"
    cp "$TS0" "ts${k}_start.xyz"
    opt "ts$k" "ts${k}_start.xyz" "$CHARGE" "OptTS Freq" "%geom Calc_Hess true Recalc_Hess 10 MaxIter 150 end" "$MULT" \
        || fail 3 "step $k: the TS optimisation failed or did not converge; see ts$k.out"
    # the last frequency block only: OptTS prints the starting Hessian's modes too (pipeline test, 2026-11-26)
    nimag=$(awk '/VIBRATIONAL FREQUENCIES/{n=0} /imaginary mode/{n++} END{print n+0}' "ts$k.out")
    [ "$nimag" -eq 1 ] || fail 4 "step $k: the DFT TS has $nimag imaginary modes (one wanted); see ts$k.out"
    inp "irc$k" "ts$k.xyz" "$CHARGE" "IRC" "%irc MaxIter 60 InitHess read Hess_Filename \"ts$k.hess\" end" "$MULT"
    run "irc$k" || fail 5 "step $k: the IRC failed; see irc$k.out"
    for s in F B; do
        [ -s "irc${k}_IRC_$s.xyz" ] || fail 5 "step $k: the IRC wrote no irc${k}_IRC_$s.xyz"
        opt "end${k}_$s" "irc${k}_IRC_$s.xyz" "$CHARGE" "TightOpt Freq" "" "$MULT" \
            || fail 6 "step $k: optimising the IRC end $s failed or did not converge; see end${k}_$s.out"
    done
done
k=0
for q in $MONO_CHARGES; do
    B=$(pick "mono$k" "$q" 1); [ -n "$B" ] || fail 7 "no conformer of monomer $k finished"
    cp "$B" "mono${k}_start.xyz"
    opt "mono$k" "mono${k}_start.xyz" "$q" "TightOpt Freq" "" 1 \
        || fail 7 "optimising monomer $k failed or did not converge; see mono$k.out"
    k=$((k + 1))
done
for k in $(seq 0 $((NSTEPS - 1))); do
    cc "cc_ts$k" "ts$k.xyz" "$CHARGE" "$MULT"; run "cc_ts$k" || fail 8 "DLPNO-CCSD(T) on TS $k failed; see cc_ts$k.out"
    for s in F B; do
        cc "cc_end${k}_$s" "end${k}_$s.xyz" "$CHARGE" "$MULT"
        run "cc_end${k}_$s" || fail 8 "DLPNO-CCSD(T) on step $k's end $s failed"
    done
done
k=0
for q in $MONO_CHARGES; do cc "cc_mono$k" "mono$k.xyz" "$q" 1; run "cc_mono$k" || fail 8 "DLPNO-CCSD(T) on monomer $k failed"; k=$((k + 1)); done
echo $(( $(date +%s) - start )) > .molforge_elapsed
echo 0 > .molforge_exit
echo completed > .molforge_status
"""


def write_pathway(prep: Prepared, folder: Path, nprocs: int, level: str = LEVEL, cc_level: str = CC_LEVEL,
                  maxcore: int = MAXCORE_MB) -> Path:
    """One pathway's inputs: TS candidates (``ts_c<k>.xyz``), monomer conformers (``mono<k>_c<j>.xyz``),
    ``pathway.env`` and ``run.sh``. ``level``/``cc_level``: overridable for a cheap local test only."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    pw = prep.pathway
    if not prep.candidates:
        raise BarrierError(f"{pw['id']}: no TS candidate passed the xtb checks; nothing to send")
    n_steps = prep.n_steps()
    for j, c in enumerate(prep.candidates[:3]):
        for k, s in enumerate(c.steps):
            write_xyz(folder / f"ts{k}_c{j + 1}.xyz", prep.symbols, s.ts_xyz,
                      f"xtb TS of step {s.frm}->{s.to}, pose {c.pose}, {s.imag:.0f}i cm-1")
    for m_i, m in enumerate(prep.monomers):
        for j, (x, _e) in enumerate(m["conformers"][:3]):
            write_xyz(folder / f"mono{m_i}_c{j + 1}.xyz", m["symbols"], x, m["smiles"])
    env = {"CHARGE": pw["charge"], "MULT": pw["mult"], "NPROCS": nprocs, "MAXCORE": maxcore, "NSTEPS": n_steps,
           "LEVEL": level, "CC_LEVEL": cc_level, "MONO_CHARGES": " ".join(str(m["charge"]) for m in prep.monomers)}
    (folder / "pathway.env").write_text("".join(f'{k}="{v}"\n' for k, v in env.items()), encoding="ascii",
                                        newline="\n")
    (folder / "run.sh").write_text(RUN_SH, encoding="ascii", newline="\n")
    (folder / "prepared.json").write_text(json.dumps(prep.to_dict(), indent=1), encoding="utf-8")
    return folder


def plan_budget(preps: dict, budget: float = 250.0, cores: int = 16) -> dict:
    """Per chemistry the projected SUs; the chemistries kept within ``budget``, dropped from the bottom of the user's
    priority order (2026-11-25)."""
    per = {}
    for pid, p in preps.items():
        c = p.pathway["chemistry"]
        per.setdefault(c, {"pathways": [], "su": 0.0, "su_cap": 0.0})
        cost = projected_su(p, cores)
        per[c]["pathways"].append(pid)
        per[c]["su"] = round(per[c]["su"] + cost["su"], 1)
        per[c]["su_cap"] += cost["su_cap"]
    keep, total = [], 0.0
    for c in sorted(per):
        if total + per[c]["su"] <= budget:
            keep.append(c)
            total += per[c]["su"]
        else:
            break
    return {"per_chemistry": per, "kept": keep, "total_su": round(total, 1), "budget": budget}


def _job_script(d: Path, profile, partition: str, cores: int, walltime_h: float, account: str, name: str) -> None:
    """``job.slurm``: charged to ``account``, ORCA set up from the profile, then ``bash run.sh``."""
    from ..ff.qmbundle import _header, setup_lines
    from ..remote.scheduler import Resources
    res = Resources(partition=partition, ntasks=cores, walltime_min=60 * walltime_h, account=account)
    header, submit_dir = _header(profile, res, name)
    body = ["#!/bin/bash", header, f'cd "${{{submit_dir}:-$PWD}}"',
            "if ! type module >/dev/null 2>&1; then [ -r /etc/profile ] && . /etc/profile; fi",
            *setup_lines(profile.qm_setup), "bash run.sh", ""]
    (d / "job.slurm").write_text("\n".join(body), encoding="ascii", newline="\n")


from ..remote.guard import LOCK_SH  # noqa: E402

# each pathway's job number goes in its .molforge_jobid; a pathway that has one is skipped (never submitted twice)
SUBMIT_SH = ("#!/bin/bash\n# Submit every pathway's job (each names its account).\n"
             'cd "$(dirname "$0")"\n' + LOCK_SH + 'for d in */; do\n'
             '    [ -f "$d/job.slurm" ] || continue\n'
             '    if [ -s "$d/.molforge_jobid" ]; then echo "$d: already submitted as job $(cat "$d/.molforge_jobid"); '
             'skipped"; continue; fi\n'
             '    out=$(cd "$d" && sbatch --parsable job.slurm 2>&1) || true\n'
             "    id=$(printf '%s\\n' \"$out\" | grep -E '^[0-9]+(;[^ ]*)?$' | tail -n 1)\n"
             "    printf '%s\\n' \"$out\" | grep -Ev '^[0-9]+(;[^ ]*)?$'\n"
             '    if [ -z "$id" ]; then echo "$d: sbatch gave no job number (above): not submitted"; continue; fi\n'
             '    echo "${id%%;*}" > "$d/.molforge_jobid"\n'
             '    echo "$d: ${id%%;*}"\ndone\n')


def export(project, preps: dict, profile, account: str, partition: str = "single", cores: int = 16,
           chemistries: list[int] | None = None, level: str = LEVEL, cc_level: str = CC_LEVEL, log=None) -> dict:
    """The stage 0 bundle: one job per pathway, each charged to ``account`` with its own wall time (twice the
    projection, at least 2 h). No connection is made."""
    import datetime as _dt

    from ..remote import allocations
    from ..remote import bundle as rb
    say = log or (lambda m: None)
    if not account:
        raise BarrierError("name the allocation to charge: every bundle names its account explicitly")
    if not profile.qm_setup:
        raise BarrierError(f"profile {profile.alias} does not say how to find ORCA on the cluster (qm_setup)")
    budget = plan_budget(preps, cores=cores)
    keep = chemistries if chemistries is not None else budget["kept"]
    chosen = {k: p for k, p in preps.items() if p.pathway["chemistry"] in keep and p.candidates}
    if not chosen:
        raise BarrierError("no pathway to send (none within the budget, or none passed the xtb checks)")
    bid = "barriers-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    root = project.root.resolve()
    folder = root / "bundles" / bid
    folder.mkdir(parents=True)
    rdir = str(profile.workdir).rstrip("/") + "/" + bid
    jobs, total = [], 0.0
    for pid, p in sorted(chosen.items()):
        d = write_pathway(p, folder / pid, cores, level, cc_level)
        cost = projected_su(p, cores)
        _job_script(d, profile, partition, cores, cost["walltime_h"], account, f"mf-barrier-{pid}")
        allocations.record(f"{bid}/{pid}", account, cost["su"], f"Si/B stage 0 pathway {pid}")
        jobs.append({"pathway": pid, "chemistry": p.pathway["chemistry"], **cost})
        total += cost["su"]
    (folder / "submit.sh").write_text(SUBMIT_SH, encoding="ascii", newline="\n")
    plan = {"id": bid, "account": account, "partition": partition, "cores": cores, "level": level,
            "cc_level": cc_level, "jobs": jobs, "budget": budget, "remote_dir": rdir, "cluster": profile.alias,
            "created": _dt.datetime.now().isoformat(timespec="seconds")}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1, default=str), encoding="utf-8")
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    rows = "\n".join(f"  {j['pathway']}  chemistry {j['chemistry']}  {j['basis_functions']:4d} basis functions  "
                     f"~{j['su']:.0f} SU (cap {j['su_cap']:.0f} SU, {j['walltime_h']} h)" for j in jobs)
    dropped = "\n".join(f"  chemistry {c} ({CHEMISTRY[c]}): ~{v['su']:.0f} SU, not sent ({', '.join(v['pathways'])})"
                        for c, v in sorted(budget["per_chemistry"].items()) if c not in keep) or "  none"
    readme = f"""MolForge Si/B stage 0: exchange barriers
==========================================

Charged to:  allocation {account} (named in every job.slurm)
Level:       {level}; DLPNO-CCSD(T)/def2-TZVP (TightPNO) single points
Jobs:        one per pathway, {cores} cores on {partition or '(default)'}
Projected:   {total:.0f} SU in all
{rows}
Not sent (over the ~250 SU budget, dropped from the bottom of the priority order):
{dropped}

MolForge does not connect to the cluster. Run these yourself:

1. Upload:    {cmds['mkdir']}
              {cmds['upload']}
2. Submit:    {cmds['submit']}
3. Watch:     {cmds['queue']}
              each pathway folder's .molforge_status says running, completed or failed: <why>
4. Copy back: {cmds['sync']}
5. In MolForge: molforge barriers-import "{root}" {bid}
"""
    (folder / "README.txt").write_text(readme, encoding="utf-8", newline="\r\n" if os.name == "nt" else "\n")
    from .. import citations  # citations.bib: xtb for the path searches, ORCA for the bundle
    citations.write_job(None, folder, f"the MolForge barrier bundle {folder.name}", citations.of(
        ("xtb", "the reaction-path searches (GFN2-xTB)"), ("gfn2", "the reaction-path searches"),
        ("orca5", "the DFT and DLPNO-CCSD(T) jobs of this bundle")))
    say(f"stage 0 bundle {bid}: {len(jobs)} pathway job(s), ~{total:.0f} SU on {account}")
    return {"id": bid, "folder": folder, "jobs": jobs, "su": round(total, 1), "budget": budget, "commands": cmds}


# --------------------------------------------------------------------------- reading the results
TEMPS = (450.0, 500.0, 600.0)
SOFT_IMAG = 50.0           # cm-1: a minimum's imaginary mode below this is a flat surface, reported, not refused
MASS = {"H": 1.00794, "B": 10.811, "C": 12.0107, "N": 14.0067, "O": 15.9994, "Si": 28.0855, "S": 32.065}


def hess_frequencies(path: Path) -> list[float]:
    """``$vibrational_frequencies`` of an ORCA .hess file (cm-1), the zeros left out."""
    blk = Path(path).read_text(encoding="utf-8", errors="replace").split("$vibrational_frequencies")[1].split("$")[0]
    w = blk.split()
    n = int(w[0])
    return [float(w[2 + 2 * k]) for k in range(n) if abs(float(w[2 + 2 * k])) > 1e-6]


def final_energy(path: Path) -> float:
    m = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", Path(path).read_text(encoding="utf-8",
                                                                                      errors="replace"))
    if not m:
        raise BarrierError(f"{path}: no final energy")
    return float(m[-1])


OPT_OUT = re.compile(r"^(ts\d+|end\d+_[FB]|mono\d+)\.out$")
NOT_CONVERGED = "did not converge but reached the maximum"


def unconverged(d: Path) -> list[str]:
    """The optimisations of a pathway folder that stopped at ORCA's cycle limit: ORCA still prints TERMINATED
    NORMALLY and skips the frequencies (stage 0, pathways 1a and 1b, 2026-11-26)."""
    return sorted(f.stem for f in Path(d).glob("*.out") if OPT_OUT.match(f.name)
                  and NOT_CONVERGED in f.read_text(encoding="utf-8", errors="replace"))


def _species(d: Path, base: str, cc: str, symmetry: int = 1) -> dict:
    """Energy (DFT and DLPNO-CCSD(T)), geometry, frequencies and thermochemistry of one stationary point."""
    from ..analysis import thermochem as tc
    sym, x, _c = read_xyz(d / f"{base}.xyz")
    f = hess_frequencies(d / f"{base}.hess")
    e = final_energy(d / f"{base}.out")
    out = {"symbols": sym, "xyz": x.tolist(), "freqs": f, "n_imag": sum(1 for w in f if w < 0),
           "e_dft": e, "e_cc": final_energy(d / f"{cc}.out") if (d / f"{cc}.out").exists() else None, "thermo": {}}
    masses = [MASS[s] for s in sym]
    for T in TEMPS:
        out["thermo"][T] = tc.thermo(e, masses, x, f, T, symmetry=symmetry, standard="1M")
    return out


def analyse_pathway(d: Path) -> dict:
    """One pathway's stage 0 result (see the module text); raises BarrierError when a check fails. A path of several
    steps: every TS has exactly one imaginary mode, every IRC connects the minima its step should, and the barrier is
    the highest TS above the reactant complex."""
    from ..analysis import thermochem as tc
    d = Path(d)
    prep = json.loads((d / "prepared.json").read_text(encoding="utf-8"))
    status = (d / ".molforge_status").read_text().strip() if (d / ".molforge_status").exists() else "no status"
    if status != "completed":
        raise BarrierError(f"{d.name}: {status}")
    bad = unconverged(d)
    if bad:
        raise BarrierError(f"{d.name}: {', '.join(bad)} stopped at ORCA's cycle limit (no frequencies); "
                           f"molforge barriers-followup builds the job that finishes them")
    r_bonds = {tuple(b) for b in prep["reactant_bonds"]}
    p_bonds = {tuple(b) for b in prep["product_bonds"]}
    c0 = prep["candidates"][0] if prep.get("candidates") else {}
    i_bonds = {tuple(b) for b in (c0.get("intermediate_bonds") or [])}
    expect = [(s["frm"], s["to"]) for s in c0.get("steps", [])] or [("R", "P")]

    def label(sp):
        b = bonds_of(sp["symbols"], np.array(sp["xyz"]))
        return "R" if b == r_bonds else "P" if b == p_bonds else "I" if i_bonds and b == i_bonds else "other"

    checks, steps, minima = {}, [], {}
    for k, (frm, to) in enumerate(expect):
        ts = _species(d, f"ts{k}", f"cc_ts{k}")
        ends = {s: _species(d, f"end{k}_{s}", f"cc_end{k}_{s}") for s in ("F", "B")}
        labs = {s: label(sp) for s, sp in ends.items()}
        checks[f"step{k}_one_imaginary"] = ts["n_imag"] == 1
        checks[f"step{k}_connects"] = sorted(labs.values()) == sorted([frm, to])
        for s, sp in ends.items():
            checks[f"step{k}_end_{s}_minimum"] = sp["n_imag"] == 0
            lab = labs[s]
            if lab in ("R", "I", "P") and (lab not in minima or sp["e_dft"] < minima[lab]["e_dft"]):
                minima[lab] = sp
        steps.append({"frm": frm, "to": to, "ts": ts, "imag_cm": min(ts["freqs"]), "ends": labs})
    # a minimum with only a soft imaginary mode (a loose complex's flat surface; -31 cm-1 in the pipeline test,
    # 2026-11-26) is reported, not refused: the thermochemistry leaves imaginary modes out
    notes = []
    for k, s in enumerate(steps):
        for e in ("F", "B"):
            if not checks[f"step{k}_end_{e}_minimum"]:
                im = [w for w in _species(d, f"end{k}_{e}", f"cc_end{k}_{e}")["freqs"] if w < 0]
                if all(abs(w) < SOFT_IMAG for w in im):
                    checks[f"step{k}_end_{e}_minimum"] = True
                    notes.append(f"step {k} end {e}: a soft imaginary mode {im} cm-1 (left out of the thermochemistry)")
    failed = [k for k, v in checks.items() if not v and ("imaginary" in k or "connects" in k or "minimum" in k)]
    if failed or "R" not in minima:
        raise BarrierError(f"{d.name}: the DFT checks failed ({', '.join(failed) or 'no reactant minimum'}): "
                           f"{[s['ends'] for s in steps]}")
    rc = minima["R"]
    monos = []
    k = 0
    while (d / f"mono{k}.out").exists():
        monos.append(_species(d, f"mono{k}", f"cc_mono{k}"))
        k += 1
    hk = tc.HARTREE_KCAL
    cc_ok = rc["e_cc"] is not None and all(s["ts"]["e_cc"] is not None for s in steps)
    el = lambda sp: sp["e_cc"] if cc_ok else sp["e_dft"]
    res = {"pathway": prep["pathway"], "checks": checks, "notes": notes, "n_steps": len(steps), "T": {},
           "steps": [{"frm": s["frm"], "to": s["to"], "imag_cm": s["imag_cm"],
                      "dE_dft_kcal": (s["ts"]["e_dft"] - rc["e_dft"]) * hk,
                      "dE_cc_kcal": (s["ts"]["e_cc"] - rc["e_cc"]) * hk if cc_ok else None} for s in steps]}
    top = max(range(len(steps)), key=lambda i: el(steps[i]["ts"]))
    ts = steps[top]["ts"]
    res["rate_limiting_step"] = top
    res["imag_cm"] = steps[top]["imag_cm"]
    res["dE_dft_kcal"] = (ts["e_dft"] - rc["e_dft"]) * hk
    res["dE_cc_kcal"] = (ts["e_cc"] - rc["e_cc"]) * hk if cc_ok else None
    res["cc_minus_dft_kcal"] = res["dE_cc_kcal"] - res["dE_dft_kcal"] if cc_ok else None
    for T in TEMPS:
        g_ts, g_rc = ts["thermo"][T]["g_corr_kcal"], rc["thermo"][T]["g_corr_kcal"]
        dg = (el(ts) - el(rc)) * hk + g_ts - g_rc
        dh = (el(ts) - el(rc)) * hk + ts["thermo"][T]["h_corr_kcal"] - rc["thermo"][T]["h_corr_kcal"]
        ds = ts["thermo"][T]["s_kcal_K"] - rc["thermo"][T]["s_kcal_K"]
        row = {"dG_dft_kcal": res["dE_dft_kcal"] + g_ts - g_rc, "dG_kcal": dg, "dH_kcal": dh, "dS_kcal_K": ds,
               "rate_per_s": tc.eyring_rate(dg, T), "events_per_site_per_ns": tc.eyring_rate(dg, T) * 1e-9,
               "steps_dG_kcal": [(el(s["ts"]) - el(rc)) * hk + s["ts"]["thermo"][T]["g_corr_kcal"] - g_rc
                                 for s in steps]}
        for lab in ("I", "P"):
            if lab in minima:
                row[f"dG_{lab}_kcal"] = (el(minima[lab]) - el(rc)) * hk + minima[lab]["thermo"][T]["g_corr_kcal"] - g_rc
        if len(monos) == 2:
            row["dG_from_separated_1M_kcal"] = (el(ts) - sum(el(m) for m in monos)) * hk + g_ts - sum(
                m["thermo"][T]["g_corr_kcal"] for m in monos)
        res["T"][T] = row
    res["basis"] = ("ΔG‡ of the rate-limiting TS from the reactant complex: DLPNO-CCSD(T)/def2-TZVP electronic barrier "
                    "with wB97X-D3/def2-TZVP thermal corrections (quasi-RRHO, 1 M)" if cc_ok else
                    "ΔG‡ of the rate-limiting TS from the reactant complex at wB97X-D3/def2-TZVP (no DLPNO-CCSD(T))")
    return res


def assess(res: dict) -> dict:
    """Route M (reactive MACE) and the hybrid (classical bond/react with Arrhenius parameters from stage 0)."""
    from ..analysis import thermochem as tc
    row = res["T"][600.0]
    need = tc.dg_for_rate(1e9, 600.0)
    dg = row["dG_kcal"]
    k = row["events_per_site_per_ns"]
    if dg <= need:
        route_m = (f"plain MD can see it: ΔG‡(600 K) = {dg:.1f} kcal/mol ≤ {need:.1f} (one event per site per ns), "
                   f"{k:.2g} events per site per ns")
    else:
        route_m = (f"enhanced sampling needed (metadynamics or umbrella sampling along the exchange coordinate): "
                   f"ΔG‡(600 K) = {dg:.1f} kcal/mol > {need:.1f}; plain MD at 600 K gives {k:.2g} events per site per "
                   f"ns, one per site every {1 / k:.3g} ns" if k > 0 else "enhanced sampling needed")
    a = tc.arrhenius_from(res["T"][500.0]["dH_kcal"], res["T"][500.0]["dS_kcal_K"], 500.0)
    hybrid = (f"Arrhenius parameters for the classical bond/react route (transition state theory at 500 K): Ea = "
              f"{a['Ea_kcal']:.1f} kcal/mol, A = {a['A_per_s']:.2g} s^-1")
    return {"route_m": route_m, "route_m_ok_plain_md": dg <= need, "dG_needed_600K": need, "arrhenius": a,
            "hybrid": hybrid}


def import_results(project, bid: str, source: Path | None = None, log=None) -> dict:
    """Read a finished stage 0 bundle copied back into ``results/<id>/`` (or from ``source``) and write
    ``results/<id>/stage0_report.json``. No connection is made."""
    from ..remote import allocations
    say = log or (lambda m: None)
    dest = project.path("results", bid)
    if source is not None and Path(source).resolve() != dest.resolve():
        shutil.copytree(source, dest, dirs_exist_ok=True)
    if (dest / bid).is_dir():                                           # scp -r into an existing folder
        for f in (dest / bid).iterdir():
            shutil.move(str(f), dest / f.name)
    plan = json.loads((project.root / "bundles" / bid / "plan.json").read_text(encoding="utf-8"))
    if plan.get("followup_of"):
        return _import_followup(project, plan, dest, log)
    out = {"id": bid, "level": plan["level"], "cc_level": plan["cc_level"], "pathways": {}, "problems": []}
    for j in plan["jobs"]:
        pid = j["pathway"]
        d = dest / pid
        el = d / ".molforge_elapsed"
        if el.exists() and el.read_text().strip().isdigit():
            su = round(int(el.read_text().strip()) / 3600 * plan["cores"], 1)
            allocations.set_actual(f"{bid}/{pid}", su)
            j["su_actual"] = su
        try:
            r = analyse_pathway(d)
            r["assessment"] = assess(r)
            out["pathways"][pid] = r
            say(f"{pid}: ΔG‡(600 K) {r['T'][600.0]['dG_kcal']:.1f} kcal/mol; {r['assessment']['route_m']}")
        except (BarrierError, FileNotFoundError, KeyError, IndexError) as e:
            out["problems"].append(f"{pid}: {e}")
    out["jobs"] = plan["jobs"]
    (dest / "stage0_report.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    return out


# --------------------------------------------------------------------------- the follow-up of unconverged minima
# Stage 0 (2026-11-26): the reactant complexes of pathways 1a and 1b stopped at ORCA's cycle limit, so they had no
# frequencies and no ΔG‡ could be given. The follow-up restarts each such minimum from its last geometry with an exact
# Hessian, runs its frequencies and its DLPNO-CCSD(T) single point again; its import merges them into the stage 0
# results (the old files kept in superseded-<id>/) and reads the pathways again.
FOLLOWUP_SH = r"""#!/bin/bash
# MolForge Si/B stage 0 follow-up: minima whose optimisation stopped at ORCA's cycle limit (no frequencies), each
# restarted from its last geometry with an exact Hessian, then its frequencies and its DLPNO-CCSD(T) single point.
set -uo pipefail
cd "$(dirname "$0")"
source ./pathway.env
""" + QM_FUNCS + r"""echo running > .molforge_status
start=$(date +%s)
for it in $ITEMS; do                      # BASE:CHARGE:MULT
    IFS=: read -r b q m <<< "$it"
    opt "$b" "${b}_restart0.xyz" "$q" "TightOpt Freq" "%geom Calc_Hess true MaxIter 200 end" "$m" \
        || fail 6 "optimising $b failed or did not converge; see $b.out"
    cc "cc_$b" "$b.xyz" "$q" "$m"; run "cc_$b" || fail 8 "DLPNO-CCSD(T) on $b failed; see cc_$b.out"
done
echo $(( $(date +%s) - start )) > .molforge_elapsed
echo 0 > .molforge_exit
echo completed > .molforge_status
"""
# gradient equivalents of one item: the exact starting Hessian, the rest of the optimisation, the frequencies, DLPNO
FOLLOWUP_GRAD = 2 * GRAD_EQUIV["hessian"] + GRAD_EQUIV["end_opt"] + GRAD_EQUIV["dlpno"]
REPLACED = ("{b}.out", "{b}.xyz", "{b}.hess", "{b}.inp", "{b}.opt", "{b}_trj.xyz", "cc_{b}.out", "cc_{b}.inp")


def _env(path: Path) -> dict:
    return {k: v.strip().strip('"') for k, v in (ln.split("=", 1) for ln in Path(path).read_text().splitlines()
                                                  if "=" in ln)}


def followup_items(d: Path) -> list[dict]:
    """The unconverged minima of one pathway's results, each with its charge, multiplicity and last geometry. A TS
    that did not converge is refused: its IRC and minima came from it, so the pathway is rerun instead."""
    d = Path(d)
    env = _env(d / "pathway.env")
    mono_q = env.get("MONO_CHARGES", "").split()
    items = []
    for b in unconverged(d):
        if b.startswith("ts"):
            raise BarrierError(f"{d.name}: the TS optimisation {b} did not converge; the pathway has to be rerun")
        q, m = (mono_q[int(b[4:])], "1") if b.startswith("mono") else (env["CHARGE"], env["MULT"])
        sym, x, _ = read_xyz(d / f"{b}.xyz")
        items.append({"base": b, "charge": int(q), "mult": int(m), "symbols": sym, "xyz": x})
    return items


def export_followup(project, bid: str, profile, account: str, partition: str = "single", cores: int = 16,
                    log=None) -> dict:
    """The follow-up bundle of stage 0 bundle ``bid`` (already copied back into ``results/<bid>/``): one job per
    pathway with unconverged minima, charged to ``account``. No connection is made."""
    import datetime as _dt

    from ..remote import allocations
    from ..remote import bundle as rb
    say = log or (lambda m: None)
    if not account:
        raise BarrierError("name the allocation to charge: every bundle names its account explicitly")
    if not profile.qm_setup:
        raise BarrierError(f"profile {profile.alias} does not say how to find ORCA on the cluster (qm_setup)")
    root = project.root.resolve()
    src = project.path("results", bid)
    orig = json.loads((root / "bundles" / bid / "plan.json").read_text(encoding="utf-8"))
    todo = {j["pathway"]: followup_items(src / j["pathway"]) for j in orig["jobs"] if (src / j["pathway"]).is_dir()}
    todo = {k: v for k, v in todo.items() if v}
    if not todo:
        raise BarrierError(f"{bid}: every optimisation converged; nothing to follow up")
    fid = "barriers-fix-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    folder = root / "bundles" / fid
    folder.mkdir(parents=True)
    rdir = str(profile.workdir).rstrip("/") + "/" + fid
    jobs, total = [], 0.0
    for pid, items in sorted(todo.items()):
        d = folder / pid
        d.mkdir()
        for it in items:
            write_xyz(d / f"{it['base']}_restart0.xyz", it["symbols"], it["xyz"], f"{bid}/{pid}: last geometry")
        env = {"NPROCS": cores, "MAXCORE": _env(src / pid / "pathway.env").get("MAXCORE", MAXCORE_MB),
               "LEVEL": orig["level"], "CC_LEVEL": orig["cc_level"],
               "ITEMS": " ".join(f"{i['base']}:{i['charge']}:{i['mult']}" for i in items)}
        (d / "pathway.env").write_text("".join(f'{k}="{v}"\n' for k, v in env.items()), encoding="ascii", newline="\n")
        (d / "run.sh").write_text(FOLLOWUP_SH, encoding="ascii", newline="\n")
        hours = sum(FOLLOWUP_GRAD * minutes_per_gradient(i["symbols"]) for i in items) / 60
        wall = max(2, math.ceil(2 * hours))
        cost = {"items": [i["base"] for i in items], "basis_functions": max(n_basis(i["symbols"]) for i in items),
                "hours": round(hours, 2), "su": round(hours * cores, 1), "walltime_h": wall, "su_cap": wall * cores}
        _job_script(d, profile, partition, cores, wall, account, f"mf-barrier-fix-{pid}")
        allocations.record(f"{fid}/{pid}", account, cost["su"], f"Si/B stage 0 follow-up, pathway {pid}")
        jobs.append({"pathway": pid, **cost})
        total += cost["su"]
    (folder / "submit.sh").write_text(SUBMIT_SH, encoding="ascii", newline="\n")
    plan = {"id": fid, "followup_of": bid, "account": account, "partition": partition, "cores": cores,
            "level": orig["level"], "cc_level": orig["cc_level"], "jobs": jobs, "remote_dir": rdir,
            "cluster": profile.alias, "created": _dt.datetime.now().isoformat(timespec="seconds")}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1, default=str), encoding="utf-8")
    cmds = rb.commands(profile, fid, folder, root / "results", rdir)
    rows = "\n".join(f"  {j['pathway']}  {', '.join(j['items'])}  {j['basis_functions']:4d} basis functions  "
                     f"~{j['su']:.0f} SU (cap {j['su_cap']:.0f} SU, {j['walltime_h']} h)" for j in jobs)
    readme = f"""MolForge Si/B stage 0 follow-up of {bid}
==========================================================

Minima whose optimisation stopped at ORCA's cycle limit (so no frequencies): each restarts from its last geometry
with an exact Hessian, then gets its frequencies and its DLPNO-CCSD(T) single point again.

Charged to:  allocation {account} (named in every job.slurm)
Level:       {orig['level']}; {orig['cc_level']}
Jobs:        one per pathway, {cores} cores on {partition or '(default)'}
Projected:   {total:.0f} SU in all
{rows}

MolForge does not connect to the cluster. Run these yourself:

1. Upload:    {cmds['mkdir']}
              {cmds['upload']}
2. Submit:    {cmds['submit']}
3. Watch:     {cmds['queue']}
              each pathway folder's .molforge_status says running, completed or failed: <why>
4. Copy back: {cmds['sync']}
5. In MolForge: molforge barriers-import "{root}" {fid}
              (merges the new files into results/{bid}/, keeps the old ones in superseded-{fid}/, and reads the
              pathways again)
"""
    (folder / "README.txt").write_text(readme, encoding="utf-8", newline="\r\n" if os.name == "nt" else "\n")
    from .. import citations  # citations.bib: xtb for the path searches, ORCA for the bundle
    citations.write_job(None, folder, f"the MolForge barrier bundle {folder.name}", citations.of(
        ("xtb", "the reaction-path searches (GFN2-xTB)"), ("gfn2", "the reaction-path searches"),
        ("orca5", "the DFT and DLPNO-CCSD(T) jobs of this bundle")))
    say(f"follow-up bundle {fid}: {len(jobs)} job(s), ~{total:.0f} SU on {account}")
    return {"id": fid, "folder": folder, "jobs": jobs, "su": round(total, 1), "commands": cmds}


def _import_followup(project, plan: dict, dest: Path, log=None) -> dict:
    from ..remote import allocations
    fid, bid = plan["id"], plan["followup_of"]
    odest = project.path("results", bid)
    merged, problems = {}, []
    for j in plan["jobs"]:
        pid = j["pathway"]
        d, od = dest / pid, odest / pid
        el = d / ".molforge_elapsed"
        if el.exists() and el.read_text().strip().isdigit():
            allocations.set_actual(f"{fid}/{pid}", round(int(el.read_text().strip()) / 3600 * plan["cores"], 1))
        status = (d / ".molforge_status").read_text().strip() if (d / ".molforge_status").exists() else "no status"
        if status != "completed":
            problems.append(f"{pid} (follow-up {fid}): {status}")
            continue
        keep = od / f"superseded-{fid}"
        keep.mkdir(exist_ok=True)
        for b in j["items"]:
            for pat in REPLACED:
                name = pat.format(b=b)
                if (od / name).exists() and not (keep / name).exists():     # a second import keeps the first's copy
                    shutil.move(str(od / name), keep / name)
                if (d / name).exists():
                    shutil.copy2(d / name, od / name)
        merged[pid] = j["items"]
        note = od / "followups.json"
        rec = json.loads(note.read_text(encoding="utf-8")) if note.exists() else []
        rec = [r for r in rec if r["id"] != fid] + [{"id": fid, "replaced": j["items"], "superseded": keep.name}]
        note.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    rep = import_results(project, bid, log=log)
    rep["followup"] = {"id": fid, "merged": merged}
    rep["problems"] = problems + rep["problems"]
    (odest / "stage0_report.json").write_text(json.dumps(rep, indent=1, default=str), encoding="utf-8")
    return rep
