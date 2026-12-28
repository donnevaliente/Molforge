"""QM results as MolForge reads them back (Phase 5.3): ORCA outputs, Gaussian logs and formatted checkpoints.

Everything a QM calculation reports that MolForge uses, in one record and in the programs' own units:

==================  ========================================================================
``steps``           every geometry (Å) with its energy (Eh) and, where printed, its gradient (Eh/bohr)
``hessian``         the Cartesian Hessian (Eh/bohr²) at ``hessian_geometry`` (Å)
``frequencies``     cm⁻¹, imaginary ones negative, the translations and rotations left out
``charges``         per scheme: ``mulliken``, ``loewdin``, ``hirshfeld``, ``chelpg``, ``esp`` (Gaussian Pop=MK/CHelpG)
``dipole``          Debye (x, y, z)
==================  ========================================================================

Readers:
- **ORCA** (``read_orca``): the ``.out`` file, with ``<base>.engrad`` and ``<base>.hess`` beside it when present.
  Checked against ORCA 6.0.1 outputs made here (tests/test_qm.py).
- **Gaussian log** (``read_gaussian_log``): geometries, SCF energies and forces of every step, Mulliken and ESP
  charges, frequencies, and the Hessian and gradient from the archive block at the end of a frequency job. Checked
  on cclib's Gaussian 16 test files (BSD-3): frequencies recomputed from the parsed Hessian match the printed ones,
  and the parsed gradient is minus the printed forces.
- **Gaussian formatted checkpoint** (``read_fchk``): from Gaussian's documented ``.fchk`` layout. **Not yet checked
  against a real file** (none with a licence that allows shipping it was found; docs/phase5.md §5.3).
"""
from __future__ import annotations

import gzip
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

BOHR = 0.529177210903            # Å (CODATA 2018)
HARTREE_EV = 27.211386245988     # eV (CODATA 2018)
AU_DEBYE = 2.541746473           # Debye per atomic unit of dipole
AMU_ME = 1822.888486209          # electron masses per amu (CODATA 2018)
HARTREE_CM1 = 219474.6313632     # cm⁻¹ per Eh


class QMReadError(ValueError):
    pass


@dataclass
class Step:
    geometry: np.ndarray                 # (n, 3) Å
    energy: float | None = None          # Eh
    gradient: np.ndarray | None = None   # (n, 3) Eh/bohr


@dataclass
class QMResult:
    program: str
    path: str
    symbols: list[str]
    steps: list[Step]
    method: str = ""
    charge: int | None = None
    multiplicity: int | None = None
    hessian: np.ndarray | None = None              # (3n, 3n) Eh/bohr²
    hessian_geometry: np.ndarray | None = None     # Å
    hessian_masses: np.ndarray | None = None       # amu the program used for its frequencies (ORCA's .hess)
    frequencies: list[float] = field(default_factory=list)
    charges: dict = field(default_factory=dict)    # scheme -> (n,) e
    dipole: np.ndarray | None = None               # Debye
    normal: bool = False
    notes: list[str] = field(default_factory=list)

    # ---- convenience
    @property
    def n_atoms(self) -> int:
        return len(self.symbols)

    @property
    def geometry(self) -> np.ndarray:
        """The last geometry (the optimised one for an optimisation)."""
        return self.steps[-1].geometry

    @property
    def energy(self) -> float | None:
        e = [s.energy for s in self.steps if s.energy is not None]
        return e[-1] if e else None

    @property
    def gradient(self) -> np.ndarray | None:
        g = [s.gradient for s in self.steps if s.gradient is not None]
        return g[-1] if g else None

    def summary(self) -> str:
        lines = [f"{Path(self.path).name}: {self.program}{', ' + self.method if self.method else ''}; "
                 f"{self.n_atoms} atoms, charge {self.charge}, multiplicity {self.multiplicity}",
                 f"{len(self.steps)} geometr{'y' if len(self.steps) == 1 else 'ies'}"
                 + (f", final energy {self.energy:.8f} Eh" if self.energy is not None else ", no energy")]
        if self.gradient is not None:
            lines.append(f"gradient: largest component {np.abs(self.gradient).max():.2e} Eh/bohr")
        if self.frequencies:
            imag = [f for f in self.frequencies if f < 0]
            lines.append(f"{len(self.frequencies)} frequencies, {len(imag)} imaginary"
                         + (f" ({', '.join(f'{f:.1f}' for f in imag)} cm-1)" if imag else "")
                         + f"; lowest real {min(f for f in self.frequencies if f > 0):.1f} cm-1"
                         if any(f > 0 for f in self.frequencies) else "")
        if self.hessian is not None:
            lines.append("Hessian: yes")
        for k, q in self.charges.items():
            lines.append(f"{k} charges: sum {float(np.sum(q)):+.4f} e")
        if not self.normal:
            lines.append("did NOT end normally")
        return "\n".join(lines + [f"note: {n}" for n in self.notes])

    # ---- storage
    def to_dict(self) -> dict:
        def arr(a):
            return None if a is None else np.asarray(a).tolist()
        d = {k: v for k, v in asdict(self).items() if k not in ("steps", "hessian", "hessian_geometry", "charges",
                                                                  "dipole", "hessian_masses")}
        d.update(steps=[{"geometry": arr(s.geometry), "energy": s.energy, "gradient": arr(s.gradient)}
                        for s in self.steps],
                 hessian=arr(self.hessian), hessian_geometry=arr(self.hessian_geometry),
                 hessian_masses=arr(self.hessian_masses),
                 charges={k: arr(v) for k, v in self.charges.items()}, dipole=arr(self.dipole), version=1)
        return d

    @classmethod
    def from_dict(cls, d: dict) -> QMResult:
        def a(v):
            return None if v is None else np.asarray(v, float)
        return cls(program=d["program"], path=d["path"], symbols=list(d["symbols"]),
                   steps=[Step(a(s["geometry"]), s["energy"], a(s["gradient"])) for s in d["steps"]],
                   method=d.get("method", ""), charge=d.get("charge"), multiplicity=d.get("multiplicity"),
                   hessian=a(d.get("hessian")), hessian_geometry=a(d.get("hessian_geometry")),
                   hessian_masses=a(d.get("hessian_masses")),
                   frequencies=list(d.get("frequencies", [])),
                   charges={k: a(v) for k, v in (d.get("charges") or {}).items()}, dipole=a(d.get("dipole")),
                   normal=bool(d.get("normal")), notes=list(d.get("notes", [])))

    def save(self, path: Path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(self.to_dict()), encoding="utf-8")
        return path

    @classmethod
    def load(cls, path: Path) -> QMResult:
        try:
            return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))
        except (ValueError, KeyError, TypeError, AttributeError) as e:
            raise QMReadError(f"{Path(path).name}: not a QM result saved by MolForge, or damaged "
                              f"({type(e).__name__}: {str(e)[:120]})") from e

    def system(self, name: str = "qm"):
        """The last geometry as a ``System`` with bonds and orders worked out (the Import window's way), the
        result's charge used for the bond orders."""
        from ..io.importers import _finish, _Raw
        from ..model.elements import Z_OF
        raw = _Raw(np.array([Z_OF[s] for s in self.symbols]), np.asarray(self.geometry, float),
                   charge=self.charge, multiplicity=self.multiplicity, title=name)
        return _finish(Path(self.path), "qm", self.program, [raw], self.charge, name, [], 0).combined


# --------------------------------------------------------------------------- helpers
def _text(path: Path) -> str:
    p = Path(path)
    data = gzip.open(p, "rt", encoding="utf-8", errors="replace").read() if p.suffix == ".gz" else \
        p.read_text(encoding="utf-8", errors="replace")
    return data


def _symbol(tok: str) -> str:
    from ..model.elements import SYMBOL
    t = tok.strip()
    if t.isdigit():
        return SYMBOL[int(t)]
    return t[:1].upper() + t[1:].lower()


def isotope_masses(symbols: list[str]) -> np.ndarray:
    """The most abundant isotope's mass of each element (amu): what Gaussian and ORCA use for frequencies."""
    from rdkit import Chem
    pt = Chem.GetPeriodicTable()
    return np.array([pt.GetMostCommonIsotopeMass(s) for s in symbols])


def frequencies_from_hessian(hessian: np.ndarray, symbols: list[str], geometry: np.ndarray,
                             masses: np.ndarray | None = None) -> np.ndarray:
    """Harmonic frequencies (cm⁻¹, imaginary negative) of a Cartesian Hessian (Eh/bohr²) at ``geometry`` (Å), with
    the translations and rotations projected out (Eckart frame). The independent check of a parsed Hessian.
    ``masses``: amu; default the most abundant isotopes, as Gaussian and ORCA use."""
    m = np.asarray(masses, float) if masses is not None else isotope_masses(symbols)
    x = np.asarray(geometry, float) / BOHR
    n = len(m)
    com = (x * m[:, None]).sum(0) / m.sum()
    r = x - com
    sm = np.sqrt(np.repeat(m, 3))
    basis = []
    for k in range(3):                                  # translations
        v = np.zeros((n, 3))
        v[:, k] = 1.0
        basis.append(v.ravel() * sm)
    for k in range(3):                                  # rotations about the centre of mass
        e = np.zeros(3)
        e[k] = 1.0
        basis.append(np.cross(e, r).ravel() * sm)
    b = np.array(basis).T
    q, s, _ = np.linalg.svd(b, full_matrices=False)
    q = q[:, s > 1e-6 * s.max()]
    proj = np.eye(3 * n) - q @ q.T
    hw = hessian / np.outer(sm, sm) / AMU_ME          # Eh/(bohr² me)
    ev = np.linalg.eigvalsh(proj @ hw @ proj)
    keep = np.argsort(np.abs(ev))[q.shape[1]:]          # drop the 5 or 6 zero modes
    ev = np.sort(ev[keep])
    return np.sign(ev) * np.sqrt(np.abs(ev)) * HARTREE_CM1


# --------------------------------------------------------------------------- ORCA
_O_GEOM = re.compile(r"CARTESIAN COORDINATES \(ANGSTROEM\)\s*\n-+\s*\n(.*?)\n\s*\n", re.S)
_O_GRAD = re.compile(r"CARTESIAN GRADIENT\s*\n-+\s*\n\s*\n(.*?)\n\s*\n", re.S)


def _orca_table(text: str, title: str, pattern: str) -> np.ndarray | None:
    i = text.rfind(title)
    if i < 0:
        return None
    vals = []
    for ln in text[i:].splitlines()[2:]:
        m = re.match(pattern, ln)
        if m is None:
            if vals:
                break
            continue
        vals.append(float(m.group(1)))
    return np.array(vals) if vals else None


def read_orca(path: str | Path) -> QMResult:
    """An ORCA output (``.out``) with the ``.engrad`` and ``.hess`` files of the same base name, when present."""
    p = Path(path)
    text = _text(p)
    if "O   R   C   A" not in text and "* O   R   C   A *" not in text:
        raise QMReadError(f"{p.name} is not an ORCA output")
    starts = [m.start() for m in _O_GEOM.finditer(text)]
    base = p.with_suffix("") if p.suffix != ".gz" else p.with_suffix("").with_suffix("")
    if not starts:                        # ORCA's xTB route prints no geometry: the .engrad file has it
        eg = base.with_suffix(".engrad")
        if not eg.exists():
            raise QMReadError(f"{p.name}: no CARTESIAN COORDINATES (ANGSTROEM) block and no {eg.name}")
        e_eg, g_eg, z_eg, x_eg = _read_engrad(eg, full=True)
        from ..model.elements import SYMBOL
        res = QMResult("ORCA", str(p), [SYMBOL[int(k)] for k in z_eg], [Step(x_eg, e_eg, g_eg)])
        res.notes.append(f"geometry, energy and gradient from {eg.name} (the output prints no geometry)")
        _orca_common(res, text)
        return res
    steps, symbols = [], []
    for k, s0 in enumerate(starts):
        seg = text[s0: starts[k + 1] if k + 1 < len(starts) else len(text)]
        rows = [ln.split() for ln in _O_GEOM.match(seg).group(1).splitlines() if len(ln.split()) == 4]
        symbols = [_symbol(r[0]) for r in rows]
        geo = np.array([[float(v) for v in r[1:]] for r in rows])
        e = re.search(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", seg)
        g = _O_GRAD.search(seg)
        grad = None
        if g is not None:
            grad = np.array([[float(v) for v in ln.split(":")[1].split()] for ln in g.group(1).splitlines()
                             if ":" in ln])
        steps.append(Step(geo, float(e.group(1)) if e else None, grad))
    # ORCA reprints the geometry for the final evaluation at a stationary point: the same geometry twice
    steps = [s for i, s in enumerate(steps) if not (i and s.energy is not None and steps[i - 1].energy is not None
                                                     and np.allclose(s.geometry, steps[i - 1].geometry, atol=1e-6)
                                                     and steps[i - 1].gradient is not None and s.gradient is None)]
    res = QMResult("ORCA", str(p), symbols, steps)
    _orca_common(res, text)
    for key, title, pat in (("mulliken", "MULLIKEN ATOMIC CHARGES", r"^\s*\d+\s+\S+\s*:\s*(-?\d+\.\d+)"),
                            ("loewdin", "LOEWDIN ATOMIC CHARGES", r"^\s*\d+\s+\S+\s*:\s*(-?\d+\.\d+)"),
                            ("hirshfeld", "HIRSHFELD ANALYSIS", r"^\s*\d+\s+[A-Za-z]+\s+(-?\d+\.\d+)\s+-?\d+\.\d+"),
                            ("chelpg", "CHELPG Charges", r"^\s*\d+\s+\S+\s*:\s*(-?\d+\.\d+)")):
        v = _orca_table(text, title, pat)
        if v is not None and len(v) == len(symbols):
            res.charges[key] = v
    d = re.findall(r"Total Dipole Moment\s*:\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", text)
    if d:
        res.dipole = np.array([float(v) for v in d[-1]]) * AU_DEBYE
    blk = text.rsplit("VIBRATIONAL FREQUENCIES", 1)
    if len(blk) == 2:
        f = [float(m.group(1)) for m in re.finditer(r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1", blk[1].split("NORMAL MODES")[0],
                                                    re.M)]
        res.frequencies = [w for w in f if abs(w) > 1e-6]
    eg = base.with_suffix(".engrad")
    if eg.exists() and res.steps and res.steps[-1].gradient is None:
        e_eg, g_eg = _read_engrad(eg)
        if res.steps[-1].energy is not None and abs(e_eg - res.steps[-1].energy) < 1e-8:
            res.steps[-1].gradient = g_eg
            res.notes.append(f"final gradient from {eg.name}")
    hs = base.with_suffix(".hess")
    if hs.exists():
        res.hessian, res.hessian_geometry, res.hessian_masses = _read_hess_raw(hs)
    return res


def _orca_common(res: QMResult, text: str) -> None:
    """What every ORCA output states: normal termination, the keyword line, the charge and multiplicity."""
    res.normal = "ORCA TERMINATED NORMALLY" in text
    kw = re.findall(r"^\|\s*\d+>\s*!(.*)$", text, re.M)
    res.method = " ".join(k.strip() for k in kw)
    q = re.findall(r"Total Charge\s+Charge\s+\.+\s+(-?\d+)", text)
    mu = re.findall(r"Multiplicity\s+Mult\s+\.+\s+(\d+)", text)
    if not q:                                         # the xTB route echoes them only in the input
        m = re.search(r"^\|\s*\d+>\s*\*\s*xyz\s+(-?\d+)\s+(\d+)", text, re.M)
        q, mu = ([m.group(1)], [m.group(2)]) if m else ([], [])
    res.charge = int(q[-1]) if q else None
    res.multiplicity = int(mu[-1]) if mu else None


def _read_engrad(path: Path, full: bool = False):
    """Energy (Eh) and gradient (Eh/bohr) of an ORCA ``.engrad`` file; with ``full`` also its atomic numbers and
    geometry (bohr, converted to Å)."""
    vals = [ln.strip() for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    n = int(vals[0])
    e, g = float(vals[1]), np.array([float(v) for v in vals[2:2 + 3 * n]]).reshape(n, 3)
    if not full:
        return e, g
    rows = [v.split() for v in vals[2 + 3 * n:2 + 4 * n]]
    return e, g, [int(r[0]) for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows]) * BOHR


def _read_hess_raw(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``$hessian`` (Eh/bohr²), and the geometry (bohr, converted to Å) and masses (amu) of ``$atoms``, from an ORCA
    ``.hess`` file."""
    from ..ff.hessian import _blocks
    lines = path.read_text().splitlines()
    h = geo = masses = None
    for i, ln in enumerate(lines):
        s = ln.strip()
        if s == "$hessian":
            h, _ = _blocks(lines, i + 1)
        elif s == "$atoms":
            n = int(lines[i + 1].split()[0])
            rows = [lines[i + 2 + k].split() for k in range(n)]
            geo = np.array([[float(v) for v in r[2:5]] for r in rows]) * BOHR
            masses = np.array([float(r[1]) for r in rows])
    if h is None:
        raise QMReadError(f"{path} has no $hessian block")
    return h, geo, masses


# --------------------------------------------------------------------------- Gaussian log
def _g_orientation(lines: list[str], start: int) -> tuple[list[int], np.ndarray]:
    i = start + 5
    z, pos = [], []
    while i < len(lines) and not lines[i].strip().startswith("---"):
        t = lines[i].split()
        z.append(int(t[1]))
        pos.append([float(t[-3]), float(t[-2]), float(t[-1])])
        i += 1
    return z, np.array(pos)


def _g_archive(text: str) -> list[str] | None:
    i = text.rfind(" 1\\1\\")
    if i < 0:
        return None
    j = text.find("\\\\@", i)
    if j < 0:
        return None
    return "".join(ln[1:] if ln.startswith(" ") else ln for ln in text[i:j].splitlines()).split("\\\\")


def read_gaussian_log(path: str | Path) -> QMResult:
    """A Gaussian output (``.log``/``.out``): every step's geometry (input orientation, where forces are given),
    SCF energy and forces; Mulliken and ESP charges; frequencies; the Hessian and gradient of a frequency job."""
    from ..model.elements import SYMBOL
    p = Path(path)
    text = _text(p)
    if "Entering Gaussian System" not in text and "Gaussian, Inc." not in text:
        raise QMReadError(f"{p.name} is not a Gaussian output")
    lines = text.splitlines()
    orient = "Input orientation:" if any("Input orientation:" in ln for ln in lines) else "Standard orientation:"
    steps, z = [], []
    for i, ln in enumerate(lines):
        if orient in ln:
            z, geo = _g_orientation(lines, i)
            steps.append(Step(geo))
        elif ln.startswith(" SCF Done:") and steps:
            steps[-1].energy = float(re.search(r"=\s*(-?\d+\.\d+)", ln).group(1))
        elif "Forces (Hartrees/Bohr)" in ln and steps:
            f = []
            k = i + 3
            while k < len(lines) and not lines[k].strip().startswith("---"):
                f.append([float(v) for v in lines[k].split()[2:5]])
                k += 1
            steps[-1].gradient = -np.array(f)
    if not steps:
        raise QMReadError(f"{p.name}: no orientation block")
    symbols = [SYMBOL[k] for k in z]
    # a geometry printed again without a new energy (the last step of an optimisation, a frequency job reading
    # the checkpoint) is not a new step
    steps = [s for i, s in enumerate(steps) if not (i and s.energy is None and np.allclose(
        s.geometry, steps[i - 1].geometry, atol=1e-6))]
    res = QMResult("Gaussian", str(p), symbols, steps)
    res.normal = "Normal termination of Gaussian" in text
    cm = re.findall(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", text)
    if cm:
        res.charge, res.multiplicity = int(cm[-1][0]), int(cm[-1][1])
    route = re.search(r"^\s*#[pPnNtT]?\s+(.*)$", text, re.M)
    res.method = route.group(1).strip() if route else ""
    for key, title in (("mulliken", " Mulliken charges:"), ("esp", " ESP charges:")):
        i = text.rfind(title)
        if i >= 0:
            v = []
            for ln in text[i:].splitlines()[2:]:
                t = ln.split()
                if len(t) >= 3 and t[0].isdigit():
                    v.append(float(t[2]))
                else:
                    break
            if len(v) == len(symbols):
                res.charges[key] = np.array(v)
    res.frequencies = [float(v) for ln in lines if ln.startswith(" Frequencies --") for v in ln.split()[2:]]
    d = re.findall(r"Dipole moment \(field-independent basis, Debye\):\s*\n\s*X=\s*(-?\d+\.\d+)\s+Y=\s*(-?\d+\.\d+)"
                   r"\s+Z=\s*(-?\d+\.\d+)", text)
    if d:
        res.dipole = np.array([float(v) for v in d[-1]])
    arch = _g_archive(text)
    if arch is not None and arch[0].count("\\") >= 5:          # 1\1\host\job\method\basis\formula\...
        f = arch[0].split("\\")
        res.method = f"{f[4]}/{f[5]} ({f[3]})"
    if arch is not None and len(arch) > 6 and "NImag=" in arch[4]:
        n = len(symbols)
        atoms = arch[3].split("\\")[1:]
        geo = np.array([[float(v) for v in a.split(",")[-3:]] for a in atoms[:n]])
        tri = np.array([float(v) for v in arch[5].split(",")])
        if len(tri) == 3 * n * (3 * n + 1) // 2:
            h = np.zeros((3 * n, 3 * n))
            h[np.tril_indices(3 * n)] = tri
            res.hessian = h + np.tril(h, -1).T
            res.hessian_geometry = geo
            g = np.array([float(v) for v in arch[6].strip("\\").split(",")])
            if len(g) == 3 * n:
                res.notes.append("Hessian and gradient from the archive block (input orientation)")
                if res.steps[-1].gradient is None:
                    res.steps[-1].gradient = g.reshape(n, 3)
    return res


# --------------------------------------------------------------------------- Gaussian fchk
def read_fchk(path: str | Path) -> QMResult:
    """A Gaussian formatted checkpoint file. Layout from Gaussian's documentation of ``formchk``: a title line, a
    job-type line, then sections ``Name  I|R|C|L  [N=]  value``, an array's values on the lines after its header.
    Not yet checked against a real file (docs/phase5.md §5.3)."""
    from ..model.elements import SYMBOL
    p = Path(path)
    lines = _text(p).splitlines()
    if len(lines) < 3:
        raise QMReadError(f"{p.name} is not a formatted checkpoint")
    data: dict[str, object] = {}
    i = 2
    head = re.compile(r"^(\S.{0,40}?)\s+([IRCL])\s+(N=)?\s*(\S+)\s*$")
    while i < len(lines):
        m = head.match(lines[i])
        i += 1
        if m is None:
            continue
        name, typ, is_arr, val = m.group(1).strip(), m.group(2), m.group(3), m.group(4)
        if not is_arr:
            data[name] = int(val) if typ == "I" else (float(val) if typ == "R" else val)
            continue
        n = int(val)
        vals: list[str] = []
        while len(vals) < n and i < len(lines):
            vals += lines[i].split() if typ in "IRL" else [lines[i]]
            i += 1
        if typ == "I":
            data[name] = np.array([int(v) for v in vals[:n]])
        elif typ == "R":
            data[name] = np.array([float(v.replace("D", "E")) for v in vals[:n]])
    try:
        zz = data["Atomic numbers"]
        xyz = np.asarray(data["Current cartesian coordinates"], float).reshape(-1, 3) * BOHR
    except KeyError as e:
        raise QMReadError(f"{p.name}: no {e.args[0]!r} section") from None
    symbols = [SYMBOL[int(k)] for k in zz]
    n = len(symbols)
    grad = data.get("Cartesian Gradient")
    step = Step(xyz, float(data["Total Energy"]) if "Total Energy" in data else None,
                None if grad is None else np.asarray(grad, float).reshape(n, 3))
    res = QMResult("Gaussian (fchk)", str(p), symbols, [step], method=lines[1].strip(),
                   charge=data.get("Charge"), multiplicity=data.get("Multiplicity"), normal=True)
    fc = data.get("Cartesian Force Constants")
    if fc is not None and len(fc) == 3 * n * (3 * n + 1) // 2:
        h = np.zeros((3 * n, 3 * n))
        h[np.tril_indices(3 * n)] = fc
        res.hessian, res.hessian_geometry = h + np.tril(h, -1).T, xyz
    for key, name in (("mulliken", "Mulliken Charges"), ("esp", "ESP Charges")):
        if name in data and len(data[name]) == n:
            res.charges[key] = np.asarray(data[name], float)
    if "Dipole Moment" in data:
        res.dipole = np.asarray(data["Dipole Moment"], float) * AU_DEBYE
    res.notes.append("formatted checkpoint read from Gaussian's documented layout; not yet checked on a real file")
    return res


# --------------------------------------------------------------------------- any file
def read(path: str | Path) -> QMResult:
    """An ORCA output, a Gaussian log or a formatted checkpoint, by its content."""
    p = Path(path)
    name = p.name.lower().removesuffix(".gz")
    if name.endswith((".fchk", ".fch")):
        return read_fchk(p)
    head = _text(p)[:200000]
    if "O   R   C   A" in head:
        return read_orca(p)
    if "Entering Gaussian System" in head or "Gaussian, Inc." in head:
        return read_gaussian_log(p)
    raise QMReadError(f"{p.name}: not an ORCA output, a Gaussian log or a formatted checkpoint")


# --------------------------------------------------------------------------- training sets
def write_extxyz(results: list[QMResult], path: str | Path, only_with_forces: bool = True) -> int:
    """Every step of ``results`` as an extended XYZ file (ASE's convention: ``energy`` in eV in the comment line,
    ``forces`` in eV/Å per atom), the format MACE trains on. Returns the number of frames written. Each frame also
    records its source file, program, method, charge and multiplicity."""
    out = []
    for r in results:
        for k, s in enumerate(r.steps):
            if s.energy is None or (only_with_forces and s.gradient is None):
                continue
            props = "species:S:1:pos:R:3" + (":forces:R:3" if s.gradient is not None else "")
            info = (f'energy={s.energy * HARTREE_EV:.10f} charge={r.charge if r.charge is not None else 0} '
                    f'multiplicity={r.multiplicity or 1} config_type="{r.program}" '
                    f'source="{Path(r.path).name}#{k}" method="{r.method.strip()}" pbc="F F F"')
            out += [str(r.n_atoms), f"Properties={props} {info}"]
            f = -s.gradient * HARTREE_EV / BOHR if s.gradient is not None else None
            for i, (sym, x) in enumerate(zip(r.symbols, s.geometry, strict=True)):
                line = f"{sym:2s} {x[0]:16.10f} {x[1]:16.10f} {x[2]:16.10f}"
                if f is not None:
                    line += f" {f[i, 0]:16.10f} {f[i, 1]:16.10f} {f[i, 2]:16.10f}"
                out.append(line)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(out) + ("\n" if out else ""), encoding="utf-8")
    return sum(1 for ln in out if ln.startswith("Properties="))
