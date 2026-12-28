"""RESP charges, fully local: ORCA HF/6-31G* → Merz–Kollman ESP → AmberTools ``resp`` (two stages).

Protocol (what GAFF/GAFF2 charges were built around):
* **Level and geometry:** ``HF/6-31G* SCF=tight Pop=MK iop(6/33=2) iop(6/42=6) opt``, the Gaussian
  keyword line AmberTools itself writes for RESP (``antechamber/gcrt.c``). That is: optimise at
  HF/6-31G*, then evaluate the ESP on Merz–Kollman points at **6 points/Å²**. Here ORCA performs
  the optimisation (its final wavefunction is at the optimised geometry) and ``orca_vpot``
  evaluates the ESP on MolForge's MK points.
* **Conformation (user decision 2026-11-16): the lowest-energy conformer.** Steps:
  1. A deterministic xtb conformer search (``conformers.search``: RDKit ETKDG → MMFF94 → GFN2-xTB).
  2. Candidates: every xtb conformer within ``HF_WINDOW`` kcal/mol of the xtb minimum (mirror
     pairs once, at most ``MAX_SP``).
  3. HF/6-31G* **single-point** energies on all candidates, at their xtb geometries. This is the
     cheap step that puts the ranking at the level of theory of the charges (decision 2026-11-16).
     It is skipped when there are no more candidates than ``MIN_OPT``: they are all optimised anyway.
  4. Full HF/6-31G* optimisation of the best ``MIN_OPT`` to ``MAX_HF`` (2 to 4) by single-point
     energy: the best two always, a third and fourth only within ``OPT_WINDOW`` kcal/mol of the
     best (``pick_for_opt``).
  5. The fit uses the lowest optimised HF/6-31G* minimum.
  A cost estimate (``qmcost.estimate``) is given to the caller's ``confirm`` callback after step 2,
  before any HF calculation starts; returning False stops there (``ChargeCancelled``).

  The window exists because GFN2-xTB can misorder near-degenerate conformers. For ethanol it puts
  gauche 1.55 kcal/mol *below* anti, while HF/6-31G* and gas-phase microwave spectroscopy (Kakar &
  Quade, J. Chem. Phys. 1980: gauche 41 cm^-1 higher) put anti lowest by about
  0.1 kcal/mol. ``hf_window=0`` gives the strict "HF-optimise xtb's best" pipeline.
* **Several conformations** (``conformers > 1``, option): the lowest HF minima plus the mirror image
  of each chiral one, fitted together (``respgen -n``, every atom equivalenced across
  conformations).
  - **Weights:** Boltzmann at 298.15 K by default, or equal. ``wtmol`` = sqrt(n·p), because ``resp``
    weights by wtmol²; see ``wtmol_for``.
  - **Effect** (diagnosis in docs/phase2_1.md): one charge set cannot reproduce both the anti and
    the gauche ESP well. The fit compromises, with smaller hydroxyl charges, and the ethanol density
    drops by about 3 %.
* **MK points:** four shells at 1.4, 1.6, 1.8 and 2.0 × the Merz–Kollman atomic radii (Singh &
  Kollman, J. Comput. Chem. 1984, 5, 129; Besler, Merz & Kollman, J. Comput. Chem. 1990, 11, 431),
  points on each atom's sphere at the requested density, keeping only points outside every other
  atom's sphere of the same shell. Elements without an MK radius use Bondi's van der Waals radius
  (Bondi, J. Phys. Chem. 1964, 68, 441); each such use is noted in the result.
* **ESP file:** exactly the layout ``antechamber/espgen.c`` writes: ``%5d%5d%5d`` (atoms, points, 0),
  atom lines ``%32.7E%16.7E%16.7E`` and point lines ``%16.7E`` ×4 (V in Hartree/e; x, y, z),
  all coordinates in **bohr** (``Bohr = 0.529177249`` Å, ``antechamber/define.h``). One block per
  conformation, concatenated.
* **Fit:** AmberTools ``respgen`` writes the standard two-stage inputs from antechamber's ``.ac`` file
  (stage 1: hyperbolic restraint qwt = 0.0005, hydrogens free; stage 2: qwt = 0.001, refits methyl
  and methylene groups with equivalencing), and AmberTools ``resp`` (built locally) fits them.
  Reference: Bayly, Cieplak, Cornell & Kollman, J. Phys. Chem. 1993, 97, 10269.

Checks recorded with every result, per fitted state and on that state's own geometry:
* the ESP relative RMS of both stages, computed here from the ESP blocks;
* the HF/6-31G* dipole (ORCA SCF density) against the dipoles of the stage-1 and final charges.

Stage 1 reproduces the QM dipole closely. Stage 2's equivalencing (methyl and methylene hydrogens)
can move it when the conformer makes those atoms non-equivalent; gauche ethanol goes from 1.80 D
to 2.10 D. The conformer table (xtb and HF energies, torsions, which ones were fitted) is kept too.
"""
from __future__ import annotations

import os
import re
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import tools
from ..build.rdkit_bridge import to_molblock
from ..model.elements import SYMBOL
from ..model.system import System
from .charges import ChargeError, ChargeResult

BOHR = 0.529177249          # Å, antechamber/define.h
DEBYE_PER_AU = 2.541746
# Merz–Kollman radii (Å): Singh & Kollman 1984 / Besler, Merz & Kollman 1990 (as used by Gaussian Pop=MK)
MK_RADII = {1: 1.20, 6: 1.50, 7: 1.50, 8: 1.40, 9: 1.35, 15: 1.80, 16: 1.75, 17: 1.70}
# Bondi 1964 van der Waals radii (Å) for elements without an MK radius
BONDI = {2: 1.40, 5: 1.92, 10: 1.54, 11: 2.27, 12: 1.73, 14: 2.10, 18: 1.88, 19: 2.75, 33: 1.85, 34: 1.90,
         35: 1.85, 36: 2.02, 53: 1.98, 54: 2.16}
LAYERS = (1.4, 1.6, 1.8, 2.0)
DENSITY = 6.0               # points / Å², iop(6/42=6)
PROTOCOL = ("HF/6-31G* optimisation, Merz-Kollman points (4 shells 1.4-2.0, 6 pt/A^2), "
            "two-stage RESP (AmberTools respgen + resp)")
HF_WINDOW = 3.0             # kcal/mol above the xtb minimum that still gets an HF/6-31G* single point
MAX_SP = 20                 # at most this many HF single points (the conformer search keeps at most 20)
MIN_OPT = 2                 # the best two by HF single-point energy are always fully optimised
MAX_HF = 4                  # at most this many full HF optimisations (mirror pairs count once)
OPT_WINDOW = 1.0            # kcal/mol: a 3rd/4th candidate is optimised only this close to the best single point.
#                             A MolForge choice, not a literature value: relaxation from the xtb to the HF geometry
#                             can reorder conformers that lie this close, so they must be optimised to be ranked.


class ChargeCancelled(ChargeError):
    """The caller declined the cost estimate; nothing expensive was run."""


@dataclass
class RespResult(ChargeResult):
    rrms: float | None = None
    stage1_rrms: float | None = None
    qm_dipole_debye: float | None = None
    resp_dipole_debye: float | None = None
    n_points: int = 0
    n_conformers: int = 1
    conformer_dipoles: list = field(default_factory=list)   # (QM, RESP stage 1, RESP final) in Debye
    notes: list[str] = field(default_factory=list)
    optimized_positions: np.ndarray | None = None
    selection: str = ""
    conformer_table: list = field(default_factory=list)   # xtb minima, their HF minima, which were fitted
    states: list = field(default_factory=list)            # per fitted state: population, wtmol, dipoles, RRMS


# --------------------------------------------------------------------------- MK points
def _sphere(n: int) -> np.ndarray:
    """``n`` near-uniform unit vectors (golden spiral)."""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)])


def mk_radii(elements: np.ndarray) -> tuple[np.ndarray, list[str]]:
    notes, r = [], []
    for z in elements:
        z = int(z)
        if z in MK_RADII:
            r.append(MK_RADII[z])
        elif z in BONDI:
            r.append(BONDI[z])
            notes.append(f"{SYMBOL[z]}: no Merz-Kollman radius; Bondi vdW radius {BONDI[z]} A used")
        else:
            raise ChargeError(f"no MK or Bondi radius for element {SYMBOL[z]}")
    return np.array(r), sorted(set(notes))


def mk_points(xyz: np.ndarray, elements: np.ndarray, density: float = DENSITY,
              layers: tuple[float, ...] = LAYERS) -> tuple[np.ndarray, list[str]]:
    """Merz–Kollman fitting points (Å) around a molecule."""
    rad, notes = mk_radii(elements)
    pts = []
    for k in layers:
        R = rad * k
        for i in range(len(xyz)):
            n = max(8, int(round(4 * np.pi * R[i] ** 2 * density)))
            cand = xyz[i] + R[i] * _sphere(n)
            d = np.linalg.norm(cand[:, None, :] - xyz[None, :, :], axis=2)
            inside = d < R[None, :] - 1e-9
            inside[:, i] = False
            pts.append(cand[~inside.any(axis=1)])
    return np.vstack(pts), notes


# --------------------------------------------------------------------------- files
def write_esp(path: Path, xyz_ang: np.ndarray, pts_ang: np.ndarray, v_au: np.ndarray) -> None:
    """ESP file in the exact layout of ``antechamber/espgen.c`` (all coordinates in bohr)."""
    lines = [f"{len(xyz_ang):5d}{len(pts_ang):5d}{0:5d}"]
    for x, y, z in xyz_ang / BOHR:
        lines.append(f"{x:32.7E}{y:16.7E}{z:16.7E}")
    for v, (x, y, z) in zip(v_au, pts_ang / BOHR):
        lines.append(f"{v:16.7E}{x:16.7E}{y:16.7E}{z:16.7E}")
    path.write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")


def read_esp(path: Path) -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """[(atoms Å, points Å, V au)] per conformation block; fixed-width, as resp.F reads it."""
    lines = path.read_text().splitlines()
    out, k = [], 0
    while k < len(lines) and lines[k].strip():
        na, npnt = int(lines[k][0:5]), int(lines[k][5:10])
        atoms = np.array([[float(ln[16 + 16 * j:32 + 16 * j]) for j in range(3)] for ln in lines[k + 1:k + 1 + na]])
        p = np.array([[float(ln[16 * j:16 * (j + 1)]) for j in range(4)]
                      for ln in lines[k + 1 + na:k + 1 + na + npnt]])
        out.append((atoms * BOHR, p[:, 1:] * BOHR, p[:, 0]))
        k += 1 + na + npnt
    return out


def read_qout(path: Path, n: int) -> np.ndarray:
    """``resp -t`` charge file: 8 values per line, %10.6f."""
    vals = [float(x) for x in re.findall(r"-?\d+\.\d+", path.read_text())]
    if len(vals) < n:
        raise ChargeError(f"{path.name}: {len(vals)} charges for {n} atoms")
    return np.array(vals[:n])


def dipole_debye(q: np.ndarray, xyz_ang: np.ndarray) -> float:
    """|Σ q r| in Debye (origin-independent for a neutral molecule; about the centroid otherwise)."""
    r = (xyz_ang - xyz_ang.mean(0)) / BOHR
    return float(np.linalg.norm((q[:, None] * r).sum(0)) * DEBYE_PER_AU)


def _rrms(path: Path) -> float | None:
    m = re.findall(r"ESP relative RMS \(SQRT\(chipot/ssvpot\)\)\s+([\d.]+)", path.read_text())
    return float(m[-1]) if m else None


# --------------------------------------------------------------------------- ORCA steps
def _orca_env(orca: Path) -> dict:
    return {"PATH": str(orca.parent) + os.pathsep + os.environ.get("PATH", "")}


REUSED: list[str] = []          # ORCA runs taken from an earlier, identical run in the work folder (reset per fit)
RESUMED: list[str] = []         # optimisations continued from a stopped run's last geometry


def _orca_input(keywords: str, symbols, xyz, net, mult, nprocs) -> str:
    lines = [f"! {keywords}", f"%pal nprocs {max(1, nprocs)} end", f"* xyz {net} {mult}"]
    lines += [f"{sym:2s} {x:16.10f} {y:16.10f} {z:16.10f}" for sym, (x, y, z) in zip(symbols, xyz)]
    lines += ["*", ""]
    return "\n".join(lines)


def _last_frame(trj: Path, symbols) -> np.ndarray | None:
    """The last geometry of an ORCA optimisation trajectory (``<base>_trj.xyz``, written every cycle), or None when
    there is none or its atoms are not ``symbols`` (a folder reused for another molecule)."""
    if not trj.exists():
        return None
    lines = trj.read_text(encoding="utf-8", errors="replace").splitlines()
    n = len(symbols)
    starts = [i for i, ln in enumerate(lines) if ln.strip() == str(n) and i + 2 + n <= len(lines)]
    if not starts:
        return None
    block = lines[starts[-1] + 2:starts[-1] + 2 + n]
    try:
        if [ln.split()[0] for ln in block] != list(symbols):
            return None
        return np.array([[float(v) for v in ln.split()[1:4]] for ln in block])
    except (IndexError, ValueError):
        return None


def _same_run(a: str, b: str) -> bool:
    """The same input, whatever the number of cores: a result made on 8 cores is not computed again on 1."""
    def bare(t: str) -> str:
        return re.sub(r"(?m)^%pal nprocs \d+ end$", "%pal", t)
    return bare(a) == bare(b)


def _finished(wd: Path, base: str, text: str) -> str | None:
    """The output of a finished ORCA run of exactly this input in ``wd`` (the same input but for the cores, or
    the input a resumed run started from; ended normally; wavefunction still there), else None."""
    inp, out, origin = wd / f"{base}.inp", wd / f"{base}.out", wd / f"{base}.origin"
    if out.exists() and (wd / f"{base}.gbw").exists() and (
            (inp.exists() and _same_run(inp.read_text(encoding="utf-8", errors="replace"), text))
            or (origin.exists() and _same_run(origin.read_text(encoding="utf-8", errors="replace"), text))):
        prev = out.read_text(encoding="utf-8", errors="replace")
        if "ORCA TERMINATED NORMALLY" in prev:
            return prev
    return None


def all_cached(s: System, cands, n_opt: int, wd: Path, net: int, mult: int, nprocs: int) -> bool:
    """Whether every HF step of the plan is already in ``wd`` from earlier identical runs (a copied cache, a rerun):
    every candidate's single point (when single points are planned) and at least ``n_opt`` optimisations. Then the
    cost estimate is not asked about: nothing new runs."""
    syms = s.symbols()
    if len(cands) > MIN_OPT and any(_finished(wd / f"hf_{c.label}", "sp", _orca_input(
            "HF 6-31G* TightSCF", syms, c.xyz, net, mult, nprocs)) is None for c in cands):
        return False
    done = sum(_finished(wd / f"hf_{c.label}", "qm", _orca_input(
        "HF 6-31G* TightSCF Opt", syms, c.xyz, net, mult, nprocs)) is not None for c in cands)
    return done >= n_opt


def _run_orca(orca: Path, wd: Path, base: str, keywords: str, symbols, xyz, net, mult, nprocs, timeout,
              resume: bool = False) -> str:
    """Run ORCA on one geometry in ``wd``. ``resume`` (optimisations): an earlier run of the same input that was
    stopped (a timeout, a closed window) continues from the last geometry of its trajectory; ``<base>.origin`` keeps
    the input it started from, so a finished resumed run is reused like any other."""
    text = _orca_input(keywords, symbols, xyz, net, mult, nprocs)
    inp, out, origin = wd / f"{base}.inp", wd / f"{base}.out", wd / f"{base}.origin"
    # a rerun in the same work folder (a fit stopped later on, or a timeout) takes a finished run whose input is
    # the same (or that resumed one that was), whose output ended normally and whose wavefunction is still
    # there: the same calculation
    prev = _finished(wd, base, text)
    if prev is not None:
        REUSED.append(str(wd.name))
        return prev
    run_text = text
    started = (origin.read_text(encoding="utf-8", errors="replace") if origin.exists()
               else inp.read_text(encoding="utf-8", errors="replace") if inp.exists() else None)
    last = _last_frame(wd / f"{base}_trj.xyz", symbols) if resume and started is not None and _same_run(started, text) else None
    if last is not None:
        run_text = _orca_input(keywords, symbols, last, net, mult, nprocs)
        origin.write_text(text, encoding="utf-8")
        RESUMED.append(str(wd.name))
    else:
        origin.unlink(missing_ok=True)
        (wd / f"{base}_trj.xyz").unlink(missing_ok=True)
    inp.write_text(run_text, encoding="utf-8")
    # ORCA's AutoStart reads <base>.gbw as the guess when it exists; one left from an earlier molecule in a reused
    # folder aborts the run ("Input geometry does not match current geometry"), so a fresh run starts without it.
    (wd / f"{base}.gbw").unlink(missing_ok=True)
    out.unlink(missing_ok=True)          # an output is only ever the record of the input beside it (see above)
    try:
        r = tools.run([orca, f"{base}.inp"], cwd=wd, env=_orca_env(orca), timeout=timeout)
    except subprocess.TimeoutExpired:
        raise ChargeError(f"ORCA ({keywords}) ran longer than {timeout / 3600:g} h in {wd} and was stopped. Finished "
                          "runs in the same work folder are reused when it is run again"
                          + (", and this optimisation continues from its last geometry." if resume else ".")) from None
    (wd / f"{base}.out").write_text(r.stdout, encoding="utf-8")
    if "ORCA TERMINATED NORMALLY" not in r.stdout:
        raise ChargeError(f"ORCA ({keywords}) did not terminate normally; see {wd / (base + '.out')}\n{r.stdout[-1000:]}")
    return r.stdout


def _read_xyz(path: Path) -> np.ndarray:
    lines = path.read_text().splitlines()
    n = int(lines[0])
    return np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2:2 + n]])


SP_KEYWORDS = "HF 6-31G* TightSCF"


def _cached_single_point(folder: Path, keywords: str, xyz: np.ndarray, tol: float = 1e-6) -> str | None:
    """The ORCA output of an earlier single point in ``folder`` when it used ``keywords`` at ``xyz`` (Å) and ended
    normally, with its wavefunction still there; else None (it is run again)."""
    inp, out = folder / "qm.inp", folder / "qm.out"
    if not ((folder / "qm.gbw").exists() and inp.exists() and out.exists()):
        return None
    lines = inp.read_text(encoding="utf-8", errors="replace").splitlines()
    if not lines or lines[0].strip() != f"! {keywords}":
        return None
    start = next((i for i, ln in enumerate(lines) if ln.startswith("* xyz")), None)
    if start is None:
        return None
    try:
        old = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[start + 1:start + 1 + len(xyz)]])
    except ValueError:
        return None
    if old.shape != np.shape(xyz) or float(np.abs(old - xyz).max()) > tol:
        return None
    text = out.read_text(encoding="utf-8", errors="replace")
    return text if "ORCA TERMINATED NORMALLY" in text else None


def _qm_dipole_au(out: str) -> float | None:
    m = re.findall(r"Magnitude \(a\.u\.\)\s*:\s*([-\d.]+)", out)
    return float(m[-1]) if m else None


def _final_energy(out: str) -> float:
    m = re.findall(r"FINAL SINGLE POINT ENERGY\s+([-\d.]+)", out)
    if not m:
        raise ChargeError("no FINAL SINGLE POINT ENERGY in ORCA output")
    return float(m[-1])


# --------------------------------------------------------------------------- weights
def set_weights(text: str, weights: list[float]) -> str:
    """Replace respgen's per-molecule ``wtmol`` lines (``    1.0``, one per conformation after ``&end``)."""
    lines, k = text.splitlines(), 0
    end = next(i for i, ln in enumerate(lines) if ln.strip() == "&end")
    for i in range(end + 1, len(lines)):
        if lines[i].strip() == "1.0" and k < len(weights):
            lines[i] = f"{weights[k]:10.6f}"
            k += 1
    if k != len(weights):
        raise ChargeError(f"respgen input has {k} molecule-weight lines, expected {len(weights)}")
    return "\n".join(lines) + "\n"


def _nmol(lines: list[str]) -> int:
    """The number of molecule blocks a resp input declares (``nmol`` in &cntrl, 1 if absent). After the blocks come
    the charge-group lines, whose "molecule atom" pairs can look like a block's "charge natoms" header (a group
    ending in atom 55 of a 55-atom molecule is the line "1 55"; found 2026-12-12)."""
    for ln in lines:
        m = re.search(r"\bnmol\s*=\s*(\d+)", ln)
        if m:
            return int(m.group(1))
        if ln.strip() == "&end":
            break
    return 1


def untie_groups(text: str, groups: list[tuple[list[int], float]], n_atoms: int) -> str:
    """respgen's symmetry equivalences, kept only inside each charge group (and inside the atoms in no group).

    An equivalence between atoms of different groups can contradict the group constraints. Example (found
    2026-11-29): the oligomer CH3O-(CH2CH2O)3-CH3 is symmetric, so respgen makes the middle unit's oxygen equivalent
    to the tail unit's. With "first unit + cap = 0", "middle unit = 0" and the total 0, that forces that oxygen to
    zero; in stage 2 it is frozen at its stage-1 value, so the constraints cannot all hold and resp returns charges
    that miss the total (by 0.025 e there). Each class of equivalent atoms is split by group: within a group its
    atoms stay equivalent to the class's first atom in that group."""
    block = {int(a) + 1: g for g, (atoms, _) in enumerate(groups) for a in atoms}     # resp's atoms are 1-based
    lines = text.splitlines()
    end = next(i for i, ln in enumerate(lines) if ln.strip() == "&end")
    out, i, seen, nmol = list(lines), end + 1, 0, _nmol(lines)
    while i < len(lines) and seen < nmol:
        f = lines[i].split()
        if len(f) == 2 and f[1] == str(n_atoms) and re.fullmatch(r"-?\d+", f[0]):   # "charge natoms": a molecule
            ivary = {k: int(lines[i + k].split()[1]) for k in range(1, n_atoms + 1)}
            root = {}
            for k in range(1, n_atoms + 1):
                root[k] = root.get(ivary[k], ivary[k]) if ivary[k] > 0 else k
            first: dict[tuple[int, int], int] = {}
            for k in range(1, n_atoms + 1):
                if ivary[k] < 0:                                        # frozen (-99): not in any equivalence
                    continue
                key = (root[k], block.get(k, -1))
                if key not in first:
                    first[key] = k
                    new = 0 if ivary[k] > 0 and block.get(root[k], -1) != block.get(k, -1) else ivary[k]
                else:
                    new = first[key]
                z = lines[i + k].split()[0]
                out[i + k] = f"{int(z):5d}{new:5d}"
            seen += 1
            i += n_atoms + 1
        else:
            i += 1
    return "\n".join(out) + "\n"


def tie_atoms(text: str, sets: list[list[int]], n_atoms: int) -> str:
    """Hold each set of atoms (0-based) to one charge, in every molecule block of a respgen input, merged with the
    equivalences already there (``ivary`` k > 0 means "equal to atom k"; resolved here so every member points at its
    class's lowest atom). The standard way to give chemically identical atoms of different residues one charge
    (Cieplak, Cornell, Bayly and Kollman, J. Comput. Chem. 1995, 16, 1357; GLYCAM fits its residues so). Atoms frozen
    in a stage (-99, stage 2's non-methyl atoms) stay frozen; a set mixing frozen and fitted atoms is refused."""
    lines = text.splitlines()
    end = next(i for i, ln in enumerate(lines) if ln.strip() == "&end")
    out, i, blocks, nmol = list(lines), end + 1, 0, _nmol(lines)
    while i < len(lines) and blocks < nmol:
        f = lines[i].split()
        if len(f) == 2 and f[1] == str(n_atoms) and re.fullmatch(r"-?\d+", f[0]):   # "charge natoms": a molecule
            ivary = {k: int(lines[i + k].split()[1]) for k in range(1, n_atoms + 1)}
            parent = {k: k for k in range(1, n_atoms + 1)}

            def find(k):
                while parent[k] != k:
                    parent[k] = parent[parent[k]]
                    k = parent[k]
                return k

            def union(a, b):
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[max(ra, rb)] = min(ra, rb)

            for k, v in ivary.items():
                if v > 0:
                    union(k, v)
            for s in sets:
                members = [int(a) + 1 for a in s]
                frozen = {ivary[m] < 0 for m in members}
                if len(frozen) > 1:
                    raise ChargeError(f"atoms {[m - 1 for m in members]} are to share one charge, but a RESP stage "
                                      "fits some of them and freezes the others")
                if frozen == {False}:
                    for m in members[1:]:
                        union(members[0], m)
            for k in range(1, n_atoms + 1):
                if ivary[k] < 0:
                    continue
                r = find(k)
                z = lines[i + k].split()[0]
                out[i + k] = f"{int(z):5d}{0 if r == k else r:5d}"
            blocks += 1
            i += n_atoms + 1
        else:
            i += 1
    if not blocks:
        raise ChargeError("the respgen input has no molecule block to tie atoms in")
    return "\n".join(out) + "\n"


def wtmol_for(populations) -> np.ndarray:
    """``resp.F`` weights each conformation's ESP terms by wtmol² (``matpot``) and adds the restraint
    once per centre copy, unscaled (``rstran``). Populations p_k therefore enter as
    wtmol_k = sqrt(n p_k): Σ wtmol² = n keeps the restraint-to-ESP ratio of the equal-weight fit."""
    p = np.asarray(populations, float)
    p = p / p.sum()
    return np.sqrt(len(p) * p)


def esp_rrms(q: np.ndarray, atoms_ang: np.ndarray, pts_ang: np.ndarray, v_au: np.ndarray) -> float:
    """sqrt(Σ(V − V_q)² / Σ V²) of point charges ``q`` on one ESP block. Computed here because the
    RRMS that ``resp`` prints is wrong when wtmol ≠ 1 (weighted ``ssvpot`` vs unweighted ``evlchi``)."""
    vq = (q[None, :] / np.linalg.norm((pts_ang[:, None, :] - atoms_ang[None]) / BOHR, axis=2)).sum(1)
    return float(np.sqrt(((v_au - vq) ** 2).sum() / (v_au ** 2).sum()))


# --------------------------------------------------------------------------- QM minima
@dataclass(eq=False)     # identity, not array comparison
class _Minimum:
    xyz: np.ndarray
    energy: float                 # Eh, HF/6-31G*
    dipole_au: float | None
    folder: Path
    xtb_label: str
    xtb_dE: float | None          # kcal/mol
    torsions: dict
    mirror_of: str | None = None  # label of the minimum this state mirrors (its ESP is reflected)
    label: str = ""


def hf_candidates(s: System, search, hf_window: float, max_sp: int = MAX_SP) -> tuple[list, list[str]]:
    """The xtb conformers that go on to HF/6-31G*: within ``hf_window`` kcal/mol of the xtb minimum,
    mirror pairs once, at most ``max_sp`` (lowest xtb energies first). Always at least the xtb minimum."""
    from . import conformers as cf
    matcher = cf.Matcher(s)
    rel = search.relative_kcal()
    cands: list = []
    left: list[str] = []
    for c, d in zip(search.conformers, rel):
        if d > hf_window and cands:
            break
        if cf.mirror_partner(c, cands, matcher) is not None:
            continue
        if len(cands) < max_sp:
            cands.append(c)
        else:
            left.append(c.label)
    notes = [f"xtb conformers {', '.join(left)} within {hf_window} kcal/mol got no HF single point "
             f"(max_sp={max_sp})"] if left else []
    return cands, notes


def pick_for_opt(sp_kcal: list[float], min_opt: int = MIN_OPT, max_opt: int = MAX_HF,
                 opt_window: float = OPT_WINDOW) -> list[int]:
    """Indices to optimise fully, best first: the ``min_opt`` lowest single-point energies always, then
    further ones (up to ``max_opt``) only within ``opt_window`` kcal/mol of the lowest. Ties keep input order."""
    order = sorted(range(len(sp_kcal)), key=lambda i: (round(sp_kcal[i], 4), i))
    best = sp_kcal[order[0]] if order else 0.0
    return [i for k, i in enumerate(order[:max(1, max_opt)]) if k < min_opt or sp_kcal[i] - best <= opt_window]


def plan(s: System, search, hf_window: float = HF_WINDOW, max_hf: int = MAX_HF, max_sp: int = MAX_SP,
         nprocs: int | None = None):
    """(candidates, notes, cost estimate) for the HF steps. No QM is run."""
    from . import qmcost
    nprocs = nprocs or qmcost.nprocs_for(s.elements)
    cands, notes = hf_candidates(s, search, hf_window, max_sp)
    n_sp = len(cands) if len(cands) > MIN_OPT else 0
    n_opt = min(len(cands), max(1, max_hf))
    return cands, notes, qmcost.estimate(s.elements, n_sp, n_opt, nprocs)


def _opt_cycles(out: str) -> int:
    return len(re.findall(r"GEOMETRY OPTIMIZATION CYCLE", out))


def _hf_minima(s: System, search, orca: Path, wd: Path, net: int, mult: int, nprocs: int, timeout: float,
               hf_window: float, max_hf: int, say, cands=None, notes=None) -> tuple[list[_Minimum], list[str], dict]:
    """HF/6-31G* single points on the candidates, full optimisation of the best 2–4 (``pick_for_opt``);
    returns the distinct optimised minima, lowest first (tie-break by xtb rank), notes, and
    ``{xtb label: single-point energy relative to the best, kcal/mol}``."""
    import time

    from . import conformers as cf
    from . import qmcost
    quads = cf.rotor_quads(s)
    matcher = cf.Matcher(s)
    rel = search.relative_kcal()
    if cands is None:
        cands, notes = hf_candidates(s, search, hf_window)
    notes = list(notes or [])
    syms = s.symbols()
    sp_rel: dict = {}
    if len(cands) > MIN_OPT:
        e = []
        for k, c in enumerate(cands):
            cd = wd / f"hf_{c.label}"
            cd.mkdir(exist_ok=True)
            say(f"RESP: ORCA HF/6-31G* single point on {c.label} ({k + 1}/{len(cands)})")
            e.append(_final_energy(_run_orca(orca, cd, "sp", "HF 6-31G* TightSCF", syms, c.xyz, net, mult, nprocs,
                                             timeout)))
        kcal = [(x - min(e)) * cf.HARTREE_KCAL for x in e]
        sp_rel = {c.label: round(v, 3) for c, v in zip(cands, kcal)}
        chosen = [cands[i] for i in pick_for_opt(kcal, MIN_OPT, max_hf)]
        say("RESP: HF single points (kcal/mol): " + ", ".join(f"{c.label} {v:+.2f}" for c, v in zip(cands, kcal))
            + f"; optimising {', '.join(c.label for c in chosen)}")
    else:
        chosen = cands[:max(1, max_hf)]
    nbf = qmcost.n_basis_631gs(s.elements)
    out: list[_Minimum] = []
    for k, c in enumerate(chosen):
        cd = wd / f"hf_{c.label}"
        cd.mkdir(exist_ok=True)
        say(f"RESP: ORCA HF/6-31G* optimisation of {c.label} ({k + 1}/{len(chosen)})")
        t0, reused, resumed = time.monotonic(), len(REUSED), len(RESUMED)
        res = _run_orca(orca, cd, "qm", "HF 6-31G* TightSCF Opt", syms, c.xyz, net, mult, nprocs, timeout, resume=True)
        if len(RESUMED) > resumed:
            say(f"RESP: {c.label}: continued from the last geometry of the stopped optimisation")
            notes.append(f"{c.label}: HF/6-31G* optimisation continued from a stopped run's last geometry")
        if len(REUSED) == reused and len(RESUMED) == resumed:   # reused or resumed runs give no full timing
            qmcost.record(nbf, nprocs, time.monotonic() - t0, _opt_cycles(res))
        xyz = _read_xyz(cd / "qm.xyz")
        if cf.stereo_signature(s, xyz) != cf.stereo_signature(s, c.xyz):
            notes.append(f"{c.label}: HF/6-31G* optimisation changed the stereochemistry; dropped")
            continue
        m = _Minimum(xyz, _final_energy(res), _qm_dipole_au(res), cd, c.label, rel[search.conformers.index(c)],
                     cf.torsions_of(xyz, quads))
        dup = next((o for o in out if cf.same_minimum(cf.Conformer(m.xyz, m.energy), cf.Conformer(o.xyz, o.energy),
                                                      matcher, e_tol_kcal=0.01)), None)
        if dup is not None:
            notes.append(f"{c.label} optimised at HF/6-31G* to the same minimum as {dup.xtb_label}; merged")
            continue
        out.append(m)
    if not out:
        raise ChargeError("no HF/6-31G* minimum kept the molecule's stereochemistry; " + "; ".join(notes))
    out.sort(key=lambda m: (round(m.energy, 6), int(m.xtb_label[3:])))
    for i, m in enumerate(out):
        m.label = f"hf{i + 1}"
    return out, notes, sp_rel


def _minima_from_results(s: System, search, cands, folder: Path, wd: Path, say) -> tuple[list[_Minimum], list[str], dict]:
    """The optimised minima of a QM job bundle that was run on a cluster (``qmbundle.read_results``),
    checked exactly as local ones are: same molecule, stereochemistry kept, duplicates merged."""
    from . import conformers as cf
    from . import qmbundle
    r = qmbundle.read_results(folder)
    plan_ = r["plan"]
    if plan_["elements"] != [int(z) for z in s.elements]:
        raise ChargeError(f"{folder} holds results for a different molecule (or a different atom order)")
    by_label = {c.label: c for c in cands}
    missing = [lab for lab in r["opt"] if lab not in by_label]
    if missing or plan_["candidates"] != [c.label for c in cands]:
        raise ChargeError(f"{folder}: its conformers do not match this molecule's conformer search "
                          "(was the structure edited after the bundle was exported?)")
    notes = [f"HF/6-31G* single points and optimisations from the QM job bundle {plan_['id']}", *r["errors"]]
    quads, matcher, rel = cf.rotor_quads(s), cf.Matcher(s), search.relative_kcal()
    sp_rel = {}
    if r["sp"]:
        lo = min(r["sp"].values())
        sp_rel = {lab: round((e - lo) * cf.HARTREE_KCAL, 3) for lab, e in r["sp"].items()}
    out: list[_Minimum] = []
    for lab in sorted(r["opt"], key=lambda x: int(x[3:])):
        e, xyz = r["opt"][lab]
        c = by_label[lab]
        if cf.stereo_signature(s, xyz) != cf.stereo_signature(s, c.xyz):
            notes.append(f"{lab}: HF/6-31G* optimisation changed the stereochemistry; dropped")
            continue
        cd = wd / f"hf_{lab}"
        cd.mkdir(exist_ok=True)
        m = _Minimum(xyz, e, None, cd, lab, rel[search.conformers.index(c)], cf.torsions_of(xyz, quads))
        dup = next((o for o in out if cf.same_minimum(cf.Conformer(m.xyz, m.energy), cf.Conformer(o.xyz, o.energy),
                                                      matcher, e_tol_kcal=0.01)), None)
        if dup is not None:
            notes.append(f"{lab} optimised at HF/6-31G* to the same minimum as {dup.xtb_label}; merged")
            continue
        out.append(m)
    if not out:
        raise ChargeError("no HF/6-31G* minimum kept the molecule's stereochemistry; " + "; ".join(notes))
    out.sort(key=lambda m: (round(m.energy, 6), int(m.xtb_label[3:])))
    for i, m in enumerate(out):
        m.label = f"hf{i + 1}"
    say(f"RESP: {len(out)} optimised minima read from {folder}")
    return out, notes, sp_rel


def _esp_block(m: _Minimum, elements, orca: Path, density: float, timeout: float) -> tuple:
    pts, rnotes = mk_points(m.xyz, elements, density)
    cd = m.folder
    (cd / "esp_points.xyz").write_text(f"{len(pts)}\n" + "\n".join(f"{x:.10f} {y:.10f} {z:.10f}"
                                       for x, y, z in pts / BOHR) + "\n", encoding="ascii")
    r = tools.run([orca.parent / "orca_vpot", "qm.gbw", "qm.scfp", "esp_points.xyz", "esp_vpot.out"], cwd=cd,
                  env=_orca_env(orca), timeout=timeout)
    vp = cd / "esp_vpot.out"
    if not vp.exists():
        raise ChargeError(f"orca_vpot failed: {(r.stdout + r.stderr)[-600:]}")
    v = np.loadtxt(vp, skiprows=1).reshape(-1, 4)[:, 3]
    return pts, v, rnotes


# --------------------------------------------------------------------------- main entry
def resp_orca(s: System, optimize: bool = True, conformers: int = 1, nprocs: int | None = None,
              workdir: str | Path | None = None, density: float = DENSITY, timeout: float = 6 * 3600,
              log=None, hf_window: float = HF_WINDOW, max_hf: int = MAX_HF, weighting: str = "boltzmann",
              temperature: float = 298.15, confirm=None, qm_results: str | Path | None = None,
              groups: list[tuple[list[int], float]] | None = None, equivalent: list[list[int]] | None = None,
              mirrors: bool = True) -> RespResult:
    """Two-stage RESP HF/6-31G* on the lowest-energy conformer (default) or on several conformers.

    ``optimize=True`` (default): xtb conformer search (``conformers.search``); HF/6-31G* single
    points on the xtb conformers within ``hf_window`` kcal/mol of the xtb minimum; full HF/6-31G*
    optimisation of the best 2 to ``max_hf`` of them (``hf_window=0`` optimises only xtb's best).
    ``confirm``, if given, is called with the cost estimate (``qmcost.CostEstimate``) after the
    search and before any HF calculation; returning False raises ``ChargeCancelled``.
    ``qm_results`` is a QM job bundle's folder copied back from a cluster (``qmbundle``): its single
    points and optimisations replace the local ones; the ESP and the fit still run here.
    ``conformers=1`` fits the lowest HF minimum. ``conformers>1`` fits the lowest ``conformers`` HF minima together, plus the mirror
    image of each chiral one (a distinct state with the same energy and a reflected ESP), weighted
    by Boltzmann populations at ``temperature`` (``weighting="boltzmann"``) or equally ("equal").
    ``optimize=False`` fits the System's own geometry as it is (single point, explicit choice).
    ``groups``: charge constraints for the fit, as (atom indices, total charge) pairs: the charges of
    each group are constrained to sum to that value in both stages (respgen's additional-input file,
    ``GROUP``/``ATOM`` lines; the standard way to make a residue or a polymer repeat unit carry an
    integer charge).
    ``equivalent``: sets of atom indices held to one charge in both stages (``tie_atoms``), for example the same atom
    of two identical residues. A group constraint that the ties make redundant must be left out by the caller.
    ``mirrors=False``: no mirror images when fitting several minima (a molecule with stereocentres: its mirror image
    is the other enantiomer, not a state of this molecule)."""
    from . import qmcost as _qc
    search_nprocs = nprocs or _qc.default_nprocs()         # xtb: one conformer per core, so all of them help
    nprocs = nprocs or _qc.nprocs_for(s.elements)
    from . import conformers as cf
    say = log or (lambda m: None)
    orca = tools.orca().require()
    tools.amberhome().require()
    if weighting not in ("boltzmann", "equal"):
        raise ValueError(f"weighting must be 'boltzmann' or 'equal', not {weighting!r}")
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_resp_"))
    wd.mkdir(parents=True, exist_ok=True)
    net = int(s.atoms.get("formal_charge", np.zeros(1)).sum())
    nel = int(s.atoms["element"].sum()) - net
    mult = 1 if nel % 2 == 0 else 2
    notes: list[str] = []
    table: list[dict] = []
    REUSED.clear()
    RESUMED.clear()
    if optimize:
        if not tools.xtb().ok:
            raise ChargeError("RESP's conformer search needs xtb (Window › Tools Setup…, or `molforge-cli tools install xtb`); "
                              "the builder geometry is never used silently")
        if confirm is not None and qm_results is None:
            # the conformer search of a large molecule takes long itself (RDKit embeddings and alignments, xtb): when
            # even the fewest HF optimisations RESP runs are long here, ask before it, not only after (a 602-atom
            # alkane ran for over 15 min with no question, and Cancel could not stop it)
            early = _qc.estimate(s.elements, 0, MIN_OPT, nprocs)
            if early.large and early.seconds > _qc.BUNDLE_SECONDS:
                say("RESP (before the conformer search, the least it can cost): " + early.text())
                if not confirm(early):
                    raise ChargeCancelled("stopped at the cost estimate; no conformer search or HF calculation "
                                          "was run")
        search = cf.search(s, nprocs=search_nprocs, workdir=wd / "xtb", log=say)
        notes += search.notes
        cands, cnotes, cost = plan(s, search, hf_window, max_hf, nprocs=nprocs)
        if qm_results is not None:
            minima, hnotes, sp_rel = _minima_from_results(s, search, cands, Path(qm_results), wd, say)
            hnotes = cnotes + hnotes
        else:
            cached = all_cached(s, cands, min(len(cands), max(1, max_hf)), wd, net, mult,
                                nprocs)
            say("RESP: " + ("every HF run is already done here (earlier identical runs); none is repeated"
                            if cached else cost.text()))
            if confirm is not None and not cached and not confirm(cost):
                raise ChargeCancelled("stopped at the cost estimate; no HF calculation was run")
            minima, hnotes, sp_rel = _hf_minima(s, search, orca, wd, net, mult, nprocs, timeout, hf_window,
                                                max_hf, say, cands, cnotes)
        notes += hnotes
        chosen = minima[:max(1, conformers)]
        for c, d in zip(search.conformers, search.relative_kcal()):
            hf = next((m for m in minima if m.xtb_label == c.label), None)
            table.append({"xtb": c.label, "xtb_dE_kcal": round(d, 3), "torsions_xtb": c.torsions,
                          "hf_sp_dE_kcal": sp_rel.get(c.label),
                          "hf": hf.label if hf else None,
                          "hf_dE_kcal": round((hf.energy - minima[0].energy) * cf.HARTREE_KCAL, 3) if hf else None,
                          "torsions_hf": hf.torsions if hf else None,
                          "fitted": bool(hf and hf in chosen)})
        selection = (f"{search.method}; {len(search.conformers)} xtb minima; {len(cands)} within {hf_window} "
                     f"kcal/mol (mirror pairs once)"
                     + (f"; HF/6-31G* single points on all {len(cands)}, full optimisation of the best "
                        f"{MIN_OPT} to {max_hf}" if sp_rel else "; all fully optimised at HF/6-31G*")
                     + f": {len(minima)} distinct HF minima; "
                     + ("fitted the lowest HF minimum" if conformers <= 1 else
                        f"fitted the {len(chosen)} lowest HF minima + mirror images, {weighting} weights"))
    else:
        cd = wd / "hf_input"
        cd.mkdir(exist_ok=True)
        say("RESP: ORCA HF/6-31G* single point on the given geometry")
        res = _run_orca(orca, cd, "qm", "HF 6-31G* TightSCF", s.symbols(), s.positions, net, mult, nprocs, timeout)
        chosen = [_Minimum(s.positions.copy(), _final_energy(res), _qm_dipole_au(res), cd, "input", None, {},
                           None, "input")]
        selection = "the given geometry, unoptimised (explicit choice)"
    # ---- states to fit: chosen minima (+ mirror images when fitting several)
    states: list[tuple] = []   # (minimum, atoms Å, points Å, V au)
    matcher = cf.Matcher(s)
    for m in chosen:
        res = None
        if qm_results is not None:
            # a minimum optimised elsewhere (QM job bundle): its wavefunction is made here, or reused from an earlier
            # import only when that single point was at this same geometry (2026-11-21: reusing it without its
            # dipole made the import fail on every retry; a gbw from another geometry would give wrong charges)
            res = _cached_single_point(m.folder, SP_KEYWORDS, m.xyz)
            if res is None:
                say(f"RESP: ORCA HF/6-31G* single point on {m.label} (optimised on the cluster)")
                res = _run_orca(orca, m.folder, "qm", SP_KEYWORDS, s.symbols(), m.xyz, net, mult, nprocs, timeout)
            else:
                say(f"RESP: reusing this PC's HF/6-31G* single point on {m.label} (same geometry)")
        elif not (m.folder / "qm.gbw").exists():
            raise ChargeError(f"{m.folder}: the HF/6-31G* wavefunction (qm.gbw) is missing")
        if res is not None:
            e_here = _final_energy(res)
            if abs(e_here - m.energy) * cf.HARTREE_KCAL > 0.05:
                notes.append(f"{m.label}: the local HF/6-31G* energy differs from the cluster's by "
                             f"{(e_here - m.energy) * cf.HARTREE_KCAL:+.3f} kcal/mol at the same geometry")
            m.dipole_au = _qm_dipole_au(res)
        pts, v, rnotes = _esp_block(m, s.elements, orca, density, timeout)
        notes += [n for n in rnotes if n not in notes]
        states.append((m, m.xyz, pts, v))
        if conformers > 1 and mirrors and cf.is_chiral_conformer(m.xyz, matcher):
            flip = cf.MIRROR
            mm = _Minimum(m.xyz * flip, m.energy, m.dipole_au, m.folder, m.xtb_label, m.xtb_dE,
                          {k: -t for k, t in m.torsions.items()}, mirror_of=m.label, label=m.label + "*")
            states.append((mm, mm.xyz, pts * flip, v))
    if weighting == "boltzmann" and len(states) > 1:
        pops = cf.boltzmann([st[0].energy for st in states], temperature)
    else:
        pops = np.full(len(states), 1.0 / len(states))
    wts = wtmol_for(pops)
    for k, (m, xyz, pts, v) in enumerate(states):
        write_esp(wd / f"state{k + 1}.esp", xyz, pts, v)
    (wd / "mol.esp").write_text("".join((wd / f"state{k + 1}.esp").read_text() for k in range(len(states))),
                                encoding="ascii", newline="\n")
    npts = sum(len(st[2]) for st in states)
    geo = s.copy()
    geo.atoms["position"] = states[0][1]
    (wd / "mol.mol").write_text(to_molblock(geo), encoding="utf-8")
    env = tools.amberhome().env
    abin = tools.amber_bin
    nst = str(len(states))
    extra: list[str] = []
    if groups:
        lines = []
        for atoms, total in groups:
            lines.append(f"GROUP {len(atoms)} {float(total):.5f}")
            lines += [f"ATOM {int(a) + 1}" for a in atoms]
        (wd / "groups.in").write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
        extra = ["-a", "groups.in"]
    for args in ([abin("antechamber"), "-i", "mol.mol", "-fi", "mdl", "-o", "mol.ac", "-fo", "ac", "-nc", str(net),
                  "-an", "no", "-dr", "no", "-at", "gaff2"],
                 [abin("respgen"), "-i", "mol.ac", "-o", "resp1.in", "-f", "resp1", "-n", nst, *extra],
                 [abin("respgen"), "-i", "mol.ac", "-o", "resp2.in", "-f", "resp2", "-n", nst, *extra]):
        rr = tools.run(args, cwd=wd, env=env, timeout=timeout)
        if rr.returncode != 0:
            raise ChargeError(f"{Path(str(args[0])).name} failed (exit {rr.returncode}): {(rr.stdout + rr.stderr)[-800:]}")
    if len(states) > 1:
        for f in ("resp1.in", "resp2.in"):
            (wd / f).write_text(set_weights((wd / f).read_text(), wts.tolist()), encoding="ascii", newline="\n")
    if groups:
        for f in ("resp1.in", "resp2.in"):
            (wd / f).write_text(untie_groups((wd / f).read_text(), groups, s.n_atoms), encoding="ascii",
                                newline="\n")
    if equivalent:
        for f in ("resp1.in", "resp2.in"):
            (wd / f).write_text(tie_atoms((wd / f).read_text(), equivalent, s.n_atoms), encoding="ascii",
                                newline="\n")
    for args in ([abin("resp"), "-O", "-i", "resp1.in", "-o", "resp1.out", "-p", "resp1.pch", "-t", "resp1.chg",
                  "-e", "mol.esp"],
                 [abin("resp"), "-O", "-i", "resp2.in", "-o", "resp2.out", "-p", "resp2.pch", "-q", "resp1.chg",
                  "-t", "resp2.chg", "-e", "mol.esp"]):
        rr = tools.run(args, cwd=wd, env=env, timeout=timeout)
        if rr.returncode != 0:
            raise ChargeError(f"resp failed (exit {rr.returncode}): {(rr.stdout + rr.stderr)[-800:]}")
    q = read_qout(wd / "resp2.chg", s.n_atoms)
    q1 = read_qout(wd / "resp1.chg", s.n_atoms)
    if abs(q.sum() - net) > 1e-4:
        raise ChargeError(f"RESP charges sum to {q.sum():.6f}, expected {net}")
    for k, (atoms, total) in enumerate(groups or []):
        if abs(q[list(atoms)].sum() - total) > 1e-4:
            raise ChargeError(f"RESP charge group {k + 1} sums to {q[list(atoms)].sum():.6f}, expected {total}")
    for st in equivalent or []:
        if np.ptp(q[list(st)]) > 1e-4:
            raise ChargeError(f"RESP atoms {list(st)} were to share one charge but got {q[list(st)].round(4).tolist()}")
    per_state = []
    for (m, xyz, pts, v), p, w in zip(states, pops, wts):
        per_state.append({"state": m.label, "xtb": m.xtb_label, "torsions": m.torsions, "folder": str(m.folder),
                          "population": round(float(p), 4), "wtmol": round(float(w), 4),
                          "qm_dipole_D": round(m.dipole_au * DEBYE_PER_AU, 3) if m.dipole_au is not None else None,
                          "stage1_dipole_D": round(dipole_debye(q1, xyz), 3),
                          "final_dipole_D": round(dipole_debye(q, xyz), 3),
                          "stage1_rrms": round(esp_rrms(q1, xyz, pts, v), 4),
                          "final_rrms": round(esp_rrms(q, xyz, pts, v), 4)})
    if REUSED:
        msg = (f"{len(REUSED)} ORCA run(s) taken from earlier identical runs in {wd} "
               f"({', '.join(sorted(set(REUSED)))})")
        notes.append(msg)
        say("RESP: " + msg)
    m0, xyz0 = states[0][0], states[0][1]
    res = RespResult(q, "RESP HF/6-31G* (ORCA + AmberTools resp)", "", wd,
                     rrms=float(np.average([d["final_rrms"] for d in per_state], weights=pops)),
                     stage1_rrms=float(np.average([d["stage1_rrms"] for d in per_state], weights=pops)),
                     qm_dipole_debye=m0.dipole_au * DEBYE_PER_AU if m0.dipole_au is not None else None,
                     resp_dipole_debye=dipole_debye(q, xyz0), n_points=npts, n_conformers=len(states),
                     conformer_dipoles=[(d["qm_dipole_D"], d["stage1_dipole_D"], d["final_dipole_D"])
                                        for d in per_state],
                     notes=notes, optimized_positions=xyz0, selection=selection, conformer_table=table,
                     states=per_state)
    ver = re.search(r"Program Version\s+([\d.]+)", (m0.folder / "qm.out").read_text())
    tors = ", ".join(f"{k} {t:.0f}" for k, t in m0.torsions.items())
    res.note = (f"ORCA {ver.group(1) if ver else '?'}; {PROTOCOL}; conformer selection: {selection}; "
                f"fitted {len(states)} state(s) [{m0.label}{' (' + tors + ')' if tors else ''} first], "
                f"{npts} ESP points; RRMS stage 1 {res.stage1_rrms:.4f}, final {res.rrms:.4f}; first state's "
                f"dipole: RESP {res.resp_dipole_debye:.3f} D vs HF/6-31G* "
                + (f"{res.qm_dipole_debye:.3f} D (same geometry)" if res.qm_dipole_debye is not None else "not read")
                + (f"; {len(equivalent)} sets of atoms held equal" if equivalent else "")
                + ("; " + "; ".join(notes) if notes else ""))
    return res
