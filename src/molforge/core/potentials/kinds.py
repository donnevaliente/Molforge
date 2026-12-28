"""Potential kinds (ADR-0017, ADR-0022 §6): what each file format declares, and the LAMMPS lines that use it.

Each kind provides:

- ``classify(paths)``: the role of each file (a SNAP potential is a coefficient file and a parameter file);
- ``inspect(files)``: the elements, units and cutoff the format declares, and the provenance of its header (the
  ``# DATE: … UNITS: … CONTRIBUTOR: … CITATION: …`` line of LAMMPS's potential files);
- ``pair_lines(pot, type_elements, path_of)``: ``pair_style`` and ``pair_coeff`` (and ReaxFF's charge equilibration),
  with every LAMMPS atom type mapped to its element;
- the LAMMPS packages and pair style it needs, and its local ASE route, if any (``ase_route``).

MACE has no LAMMPS route on this machine's or the cluster's build (no ``mace`` style, no PYTHON package for
``mliap unified``): it runs locally through ASE (user, 2026-11-24). fairchem checkpoints (UMA; ADR-0050) run locally
through ASE in their own environment, and in LAMMPS through ``lmp_fc`` on the cluster.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from ..model.elements import SYMBOL, Z_OF


class PotentialError(ValueError):
    pass


@dataclass
class Info:
    elements: list[str]
    units: str | None = None
    cutoff: float | None = None
    citation: str = ""
    contributor: str = ""
    date: str = ""
    notes: list[str] = field(default_factory=list)
    extra: dict = field(default_factory=dict)      # kind-specific (MEAM's library names, MACE's dtype, ...)


HEADER = re.compile(r"#\s*DATE:\s*(?P<date>\S+)\s+UNITS:\s*(?P<units>\S+)(?:\s+CONTRIBUTOR:\s*(?P<who>.*?))?"
                    r"(?:\s+CITATION:\s*(?P<cite>.*))?\s*$")


def header_info(path: Path) -> dict:
    """The provenance line of a LAMMPS potential file, when it has one."""
    try:
        for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines()[:5]:
            m = HEADER.match(ln.strip())
            if m:
                return {"date": m["date"], "units": m["units"], "contributor": (m["who"] or "").strip(),
                        "citation": (m["cite"] or "").strip()}
    except OSError:
        pass
    return {}


def _lines(path: Path) -> list[str]:
    return Path(path).read_text(encoding="utf-8", errors="replace").splitlines()


def _element(sym: str) -> str:
    s = sym.strip().strip("'\"")
    s = s[:1].upper() + s[1:].lower()
    if s not in Z_OF:
        raise PotentialError(f"{sym!r} is not an element")
    return s


class Kind:
    name = ""
    title = ""
    pair_style = ""
    packages: tuple[str, ...] = ()
    units_default: str | None = "metal"
    needs_charge = False
    ase_route: str | None = None
    roles: tuple[str, ...] = ("file",)
    runs_code = False          # its files are pickles that run code when loaded (ADR-0056 A2): trusted list first

    def default_name(self, files: dict[str, Path]) -> str | None:
        """The potential's name when the import gives none (default: the first file's stem)."""
        return None

    def classify(self, paths: list[Path]) -> dict[str, Path]:
        if len(paths) != len(self.roles):
            raise PotentialError(f"a {self.title} potential is {len(self.roles)} file(s) ({', '.join(self.roles)})")
        return dict(zip(self.roles, paths))

    def inspect(self, files: dict[str, Path], options: dict | None = None) -> Info:
        raise NotImplementedError

    def styles(self, pot) -> dict[str, list[str]]:
        """The LAMMPS styles the build must have, by category (``lmp -h``'s sections)."""
        return {"pair": [self.pair_style]}

    def pair_lines(self, pot, type_elements: list[str], path_of) -> list[str]:
        raise NotImplementedError

    def _with_header(self, info: Info, path: Path) -> Info:
        h = header_info(path)
        if h:
            info.units = info.units or h["units"]
            info.citation = info.citation or h["citation"]
            info.contributor, info.date = h["contributor"], h["date"]
        info.units = info.units or self.units_default
        return info


def _map(type_elements: list[str], allowed: list[str], what: str) -> str:
    bad = sorted({e for e in type_elements if e not in allowed})
    if bad:
        raise PotentialError(f"{what} has no parameters for {', '.join(bad)} (it covers {', '.join(allowed)})")
    return " ".join(type_elements)


class EamAlloy(Kind):
    name, title, pair_style, packages = "eam/alloy", "EAM (setfl)", "eam/alloy", ("MANYBODY",)
    ase_route = "eam"

    def inspect(self, files, options=None):
        ln = _lines(files["file"])
        els = [_element(x) for x in ln[3].split()[1:]]
        n = int(ln[3].split()[0])
        if n != len(els):
            raise PotentialError(f"{files['file'].name}: line 4 declares {n} elements, lists {len(els)}")
        cutoff = float(ln[4].split()[4])
        return self._with_header(Info(els, cutoff=cutoff), files["file"])

    def pair_lines(self, pot, type_elements, path_of):
        return [f"pair_style      {self.pair_style}",
                f"pair_coeff      * * {path_of('file')} {_map(type_elements, pot.elements, pot.name)}"]


class EamFs(EamAlloy):
    name, title, pair_style = "eam/fs", "EAM (Finnis-Sinclair setfl)", "eam/fs"


class EamFuncfl(Kind):
    name, title, pair_style, packages = "eam", "EAM (funcfl, one element)", "eam", ("MANYBODY",)
    ase_route = "eam"

    def inspect(self, files, options=None):
        ln = _lines(files["file"])
        z = int(float(ln[1].split()[0]))
        cutoff = float(ln[2].split()[4])
        return self._with_header(Info([SYMBOL[z]], cutoff=cutoff), files["file"])

    def pair_lines(self, pot, type_elements, path_of):
        _map(type_elements, pot.elements, pot.name)
        n = len(type_elements)
        return [f"pair_style      {self.pair_style}"] + [f"pair_coeff      {i} {i} {path_of('file')}"
                                                       for i in range(1, n + 1)]


class Snap(Kind):
    """SNAP: a ``.snapcoeff`` and a ``.snapparam`` file, and optionally the ``.snap`` definition LAMMPS distributes
    with them. When the definition overlays a ZBL core repulsion (``pair_style hybrid/overlay zbl inner outer snap``,
    as Ta06A's does), MolForge writes the same: ``zbl`` between every pair of types with their atomic numbers."""
    name, title, pair_style, packages = "snap", "SNAP", "snap", ("ML-SNAP",)
    roles = ("coeff", "param", "definition")

    def classify(self, paths):
        d = {}
        for p in paths:
            n = p.name.lower()
            role = "coeff" if n.endswith(".snapcoeff") else "param" if n.endswith(".snapparam") else \
                "definition" if n.endswith(".snap") else None
            if role is None or role in d:
                raise PotentialError(f"{p.name}: a SNAP potential is a .snapcoeff, a .snapparam and optionally a .snap")
            d[role] = p
        if not {"coeff", "param"} <= set(d):
            raise PotentialError("a SNAP potential is a .snapcoeff and a .snapparam file (and optionally a .snap)")
        return d

    def styles(self, pot):
        return {"pair": ["snap", *(["zbl", "hybrid/overlay"] if pot.extra.get("zbl") else [])]}

    def inspect(self, files, options=None):
        body = [x for x in _lines(files["coeff"]) if x.strip() and not x.lstrip().startswith("#")]
        nel, ncoef = (int(x) for x in body[0].split()[:2])
        els, radii, k = [], [], 1
        for _ in range(nel):
            w = body[k].split()
            els.append(_element(w[0]))
            radii.append(float(w[1]))
            k += 1 + ncoef
        par = {}
        for x in _lines(files["param"]):
            w = x.split("#", 1)[0].split()
            if len(w) >= 2:
                par[w[0]] = w[1]
        cutoff = 2 * float(par["rcutfac"]) * max(radii)      # r_ij cutoff = rcutfac (R_i + R_j)
        extra = {"twojmax": par.get("twojmax")}
        notes = []
        if "definition" in files:
            text = definition_text(files["definition"])
            zbl = zbl_overlay(text, "snap", els, files["definition"].name)
            if zbl:
                extra["zbl"] = zbl
                notes.append(f"ZBL core repulsion {zbl[0]:g}-{zbl[1]:g} A overlaid (from {files['definition'].name})")
        return self._with_header(Info(els, cutoff=cutoff, extra=extra, notes=notes), files["coeff"])

    def pair_lines(self, pot, type_elements, path_of):
        snap = f"{path_of('coeff')} {path_of('param')} {_map(type_elements, pot.elements, pot.name)}"
        return with_zbl(pot, type_elements, "snap", snap)


def definition_text(path: Path) -> str:
    """A LAMMPS definition file (``Ta06A.snap``, ``Ta06A.mliap``) as one line: comments dropped, ``&`` continuations
    joined, its ``variable … equal|index`` values substituted."""
    text = " ".join(x.split("#", 1)[0] for x in _lines(path)).replace("&", " ")
    var = {m[0]: m[1] for m in re.findall(r"variable\s+(\w+)\s+(?:equal|index)\s+(\S+)", text)}
    return re.sub(r"\$\{(\w+)\}", lambda m: var.get(m[1], m[0]), text)


def zbl_overlay(text: str, style: str, els: list[str], name: str) -> list[float] | None:
    """The ``hybrid/overlay zbl inner outer <style>`` of a definition, as [inner, outer], checked: its ZBL charges
    must be the atomic numbers of the potential's elements. Any other hybrid is refused."""
    m = re.search(rf"pair_style\s+hybrid/overlay\s+zbl\s+(\S+)\s+(\S+)\s+{re.escape(style)}\b", text)
    if not m:
        if "hybrid" in text:
            raise PotentialError(f"{name}: a hybrid definition other than ZBL + {style}")
        return None
    for zi, zj in re.findall(r"pair_coeff\s+\S+\s+\S+\s+zbl\s+(\S+)\s+(\S+)", text):
        zs = {int(float(zi)), int(float(zj))}
        if not zs <= {Z_OF[e] for e in els}:
            raise PotentialError(f"{name}: ZBL charges {sorted(zs)} are not the atomic numbers of {', '.join(els)}")
    return [float(m[1]), float(m[2])]


def with_zbl(pot, type_elements: list[str], style: str, args: str) -> list[str]:
    """``pair_style <style>`` and ``pair_coeff * * <args>``, or, with a ZBL core repulsion, the same overlaid on
    ``zbl`` between every pair of types with their atomic numbers. ``style`` may carry its own arguments."""
    zbl = pot.extra.get("zbl")
    if not zbl:
        return [f"pair_style      {style}", f"pair_coeff      * * {args}"]
    out = [f"pair_style      hybrid/overlay zbl {zbl[0]:g} {zbl[1]:g} {style}"]
    for i, ei in enumerate(type_elements, 1):
        for j, ej in enumerate(type_elements[i - 1:], i):
            out.append(f"pair_coeff      {i} {j} zbl {Z_OF[ei]} {Z_OF[ej]}")
    return out + [f"pair_coeff      * * {style.split()[0]} {args}"]


class Pace(Kind):
    name, title, pair_style, packages = "pace", "ACE (pace)", "pace", ("ML-PACE",)

    def inspect(self, files, options=None):
        text = Path(files["file"]).read_text(encoding="utf-8", errors="replace")
        m = re.search(r"^elements:\s*\[?([^\]\n]+)\]?", text, re.M)
        if not m:
            raise PotentialError(f"{files['file'].name}: no 'elements:' line")
        els = [_element(x) for x in re.split(r"[,\s]+", m.group(1).strip()) if x]
        cuts = [float(x) for x in re.findall(r"(?:cutoffmax|rcut(?:ij)?)\s*[=:]\s*([0-9.eE+-]+)", text)]
        return self._with_header(Info(els, cutoff=max(cuts) if cuts else None), files["file"])

    def pair_lines(self, pot, type_elements, path_of):
        return [f"pair_style      {self.pair_style}",
                f"pair_coeff      * * {path_of('file')} {_map(type_elements, pot.elements, pot.name)}"]


class Tersoff(Kind):
    name, title, pair_style, packages = "tersoff", "Tersoff", "tersoff", ("MANYBODY",)

    def inspect(self, files, options=None):
        es = _entries(files["file"], 17, "Tersoff")
        els = sorted({_element(e[0]) for e in es})
        cut = max(float(e[13]) + float(e[14]) for e in es)            # R + D
        return self._with_header(Info(els, cutoff=cut), files["file"])

    def pair_lines(self, pot, type_elements, path_of):
        return [f"pair_style      {self.pair_style}",
                f"pair_coeff      * * {path_of('file')} {_map(type_elements, pot.elements, pot.name)}"]


class Meam(Kind):
    """MEAM: a library file and an optional parameter file. A library may hold several entries for one element
    ('SiS', 'Si'), and a parameter file is written for particular entries in a particular order, which neither file
    records: with a parameter file the import names them (``entries=["Si", "C"]``, as in ``pair_coeff``). Without
    one, each element's first entry is used. Types map to their element's entry."""
    name, title, pair_style, packages = "meam", "MEAM", "meam", ("MEAM",)
    roles = ("library", "param")

    def classify(self, paths):
        lib = [p for p in paths if "library" in p.name.lower()]
        if len(paths) == 1:
            return {"library": paths[0]}
        if len(lib) != 1 or len(paths) != 2:
            raise PotentialError("a MEAM potential is a library file (named library*) and an optional parameter file")
        return {"library": lib[0], "param": next(p for p in paths if p is not lib[0])}

    def inspect(self, files, options=None):
        body = [x for x in _lines(files["library"]) if x.strip() and not x.lstrip().startswith("#")]
        found = {}                                           # entry name -> element
        for k in range(0, len(body) - 2, 3):
            w = body[k].split()
            if len(w) >= 5 and w[0].startswith("'"):
                found.setdefault(w[0].strip("'"), SYMBOL[int(float(w[3]))])
        want = (options or {}).get("entries")
        if "param" in files and not want:
            raise PotentialError(f"{files['param'].name} is written for particular entries of {files['library'].name}: "
                                 "give them in pair_coeff order (entries=[...])")
        if want:
            bad = [e for e in want if e not in found]
            if bad:
                raise PotentialError(f"{files['library'].name} has no entries {', '.join(bad)}")
            names = {found[e]: e for e in want}
            order = list(want)
        else:
            names = {}
            for e, el in found.items():
                names.setdefault(el, e)
            order = list(names.values())
        return self._with_header(Info(sorted(names), extra={"entries": names, "order": order}), files["library"])

    def pair_lines(self, pot, type_elements, path_of):
        _map(type_elements, pot.elements, pot.name)
        entries = pot.extra.get("entries", {})
        # the library entries in the order the parameter file was written for (its element indices refer to it)
        used = pot.extra.get("order") or list(dict.fromkeys(entries[e] for e in type_elements))
        param = f"{path_of('param')} " if "param" in pot.files else "NULL "
        return [f"pair_style      {self.pair_style}",
                f"pair_coeff      * * {path_of('library')} {' '.join(used)} {param}"
                f"{' '.join(entries[e] for e in type_elements)}"]


class ReaxFF(Kind):
    """ReaxFF: an ``ffield`` file (and an optional control file). Units ``real``; charges equilibrated each step
    (``fix qeq/reaxff``, the force field's own parameters), so ``atom_style charge``."""
    name, title, pair_style, packages = "reaxff", "ReaxFF", "reaxff", ("REAXFF",)
    units_default = "real"
    needs_charge = True
    roles = ("ffield", "control")

    def classify(self, paths):
        ff = [p for p in paths if "ffield" in p.name.lower() or p.suffix.lower() in (".reax", ".ff")]
        if len(paths) == 1:
            return {"ffield": paths[0]}
        if len(ff) != 1 or len(paths) != 2:
            raise PotentialError("a ReaxFF potential is an ffield file and an optional control file")
        return {"ffield": ff[0], "control": next(p for p in paths if p is not ff[0])}

    def styles(self, pot):
        return {"pair": ["reaxff"], "fix": ["qeq/reaxff"]}

    def inspect(self, files, options=None):
        ln = _lines(files["ffield"])
        ngen = int(ln[1].split()[0])
        cutoff = float(ln[2 + 12].split()[0])                # general parameter 13: the upper taper radius
        k = 2 + ngen
        nat = int(ln[k].split()[0])
        k += 4
        els = []
        for _ in range(nat):
            sym = ln[k].split()[0]
            if sym.upper() not in ("X",):
                els.append(_element(sym))
            k += 4
        return self._with_header(Info(els, units="real", cutoff=cutoff), files["ffield"])

    def pair_lines(self, pot, type_elements, path_of):
        ctrl = path_of("control") if "control" in pot.files else "NULL"
        return [f"pair_style      {self.pair_style} {ctrl}",
                f"pair_coeff      * * {path_of('ffield')} {_map(type_elements, pot.elements, pot.name)}",
                "fix             qeq all qeq/reaxff 1 0.0 10.0 1.0e-6 reaxff"]


class Mace(Kind):
    """MACE (``.model``, a TorchScript or pickled torch model). Read in the MACE environment (``ase_worker``): its
    atomic numbers, cutoff (``r_max``) and dtype. Locally it runs through ASE. In LAMMPS it needs one of two routes
    (MACE docs, read 2026-11-25): ``pair_style mace`` (ACEsuit's fork, package ML-MACE; the model converted by
    ``create_lammps_model`` to ``<model>-lammps.pt``) or ``pair_style mliap unified`` (ML-IAP with PYTHON and KOKKOS on
    the GPU; ``--format=mliap`` gives ``<model>-mliap_lammps.pt``). The conversion runs where LAMMPS does (a job's
    first step), with that environment's torch."""
    name, title, pair_style, packages = "mace", "MACE", "mace", ()
    runs_code = True
    ase_route = "mace"
    ROUTES = {"libtorch": {"packages": ("ML-MACE",), "pair": "mace", "suffix": "-lammps.pt"},
              "mliap": {"packages": ("ML-IAP", "PYTHON", "KOKKOS"), "pair": "mliap", "suffix": "-mliap_lammps.pt"}}

    @classmethod
    def route_of(cls, build) -> str | None:
        """The MACE route ``build`` (a ``LammpsInstall``) supports: libtorch first (it also runs on the CPU)."""
        pairs = set((getattr(build, "styles", None) or {}).get("pair", []))
        for r, d in cls.ROUTES.items():
            if all(p in build.packages for p in d["packages"]) and (not pairs or d["pair"] in pairs):
                return r
        return None

    def styles(self, pot):
        return {}

    def pair_lines_for(self, pot, type_elements, path_of, route: str) -> list[str]:
        model = path_of("file") + self.ROUTES[route]["suffix"]
        els = _map(type_elements, pot.elements, pot.name)
        if route == "libtorch":
            return ["pair_style      mace no_domain_decomposition", f"pair_coeff      * * {model} {els}"]
        return [f"pair_style      mliap unified {model} 0", f"pair_coeff      * * {els}"]

    def inspect(self, files, options=None):
        from . import ase_run
        d = ase_run.inspect_mace(files["file"])
        return Info([SYMBOL[z] for z in d["atomic_numbers"]], units="metal", cutoff=d["r_max"],
                    notes=[f"model {d.get('model', '?')}, dtype {d.get('dtype', '?')}"], extra=d)

    def pair_lines(self, pot, type_elements, path_of):
        return self.pair_lines_for(pot, type_elements, path_of, "mliap")


LMP_FC_MARK = "# Driver: lmp_fc (fairchem-lammps), one input per stage (ADR-0050 step A3)"


class Fairchem(Kind):
    """A fairchem checkpoint (ADR-0050): UMA, and fairchem's eSEN and AllScAIP models, one ``.pt`` file holding a
    pickled ``MLIPInferenceCheckpoint`` (model config, weights, task config). It is read in the fairchem environment
    (``ase_worker``), as fairchem reads it: ``torch.load`` with ``weights_only=False``, which runs code stored in the
    file, so import only checkpoints from a source you trust (UMA: facebook/UMA on Hugging Face, after accepting its
    licence there).

    A checkpoint serves one or more *tasks* (fairchem's datasets: ``omol`` molecules, ``omat`` inorganic materials,
    ``oc20`` catalysis, ``odac`` MOFs, ``omc`` molecular crystals), each with the properties it was trained on.
    fairchem adds a stress, by autograd of the energy, to every task without a trained one
    (``auto_add_default_untrained_tasks``, on by default in fairchem-core 2.27.0): the record keeps trained and served
    properties apart, and MolForge refuses a pressure or cell run on an untrained stress (ADR-0050 ⚑ b, undecided).
    The ``omol`` task takes the system's total charge and spin multiplicity. The element embedding covers atomic
    numbers 1 to ``max_num_elements`` - 1; which elements a task was trained on depends on its data set.

    Locally it runs through fairchem-core's ASE calculator (MIT); in LAMMPS through fairchem-lammps' ``lmp_fc`` on the
    cluster (ADR-0050 step A3), not through a pair style."""
    name, title, pair_style, packages = "fairchem", "fairchem (UMA)", "", ()
    runs_code = True
    ase_route = "fairchem"

    def classify(self, paths):
        if len(paths) != 1 or not paths[0].name.lower().endswith((".pt", ".pth")):
            raise PotentialError("a fairchem checkpoint is one .pt file")
        return {"file": paths[0]}

    def inspect(self, files, options=None):
        from . import ase_run
        d = ase_run.inspect_fairchem(files["file"])
        zmax = int(d.get("max_num_elements") or 100) - 1
        els = [SYMBOL[z] for z in range(1, min(zmax, 118) + 1)]
        tasks = []
        for ds in d.get("datasets", []):
            trained, served = d["trained"].get(ds, []), d["served"].get(ds, [])
            untrained = [x for x in served if x not in trained]
            tasks.append(f"{ds}: {', '.join(trained) or 'nothing'} trained"
                         + (f", {', '.join(untrained)} untrained (added by fairchem)" if untrained else ""))
        notes = [f"model {d.get('model_id') or '?'} ({(d.get('backbone') or '?').rsplit('.', 1)[-1]}), "
                 f"{'direct' if d.get('direct_forces') else 'conservative'} forces",
                 *[f"task {t}" for t in tasks],
                 f"element embedding Z 1-{zmax}; the elements each task was trained on depend on its data",
                 f"read with fairchem-core {d.get('fairchem_core', '?')}"]
        return Info(els, units="metal", cutoff=float(d["cutoff"]) if d.get("cutoff") else None, notes=notes, extra=d)

    def styles(self, pot):
        return {}

    def pair_lines(self, pot, type_elements, path_of):
        """No pair style: fairchem-lammps' ``lmp_fc`` adds the model's forces with ``fix external`` when it runs the
        stage inputs MolForge writes from the protocol (``potentials/fc_chain.py``, ADR-0050 step A3). The include is
        comments only, so the checkpoint (its ``# File:`` line) travels with the job."""
        return [LMP_FC_MARK,
                "# No pair_style: the forces and energy come from fix ext_fc, which lmp_fc adds to each stage input"]

    @staticmethod
    def tasks_of(pot) -> list[str]:
        return list(pot.extra.get("datasets", []))

    @staticmethod
    def trained(pot, task: str) -> list[str]:
        return list(pot.extra.get("trained", {}).get(task, []))


def _keyvals(path: Path) -> dict[str, list[str]]:
    """``key value ...`` lines (``#`` comments dropped), the format of POD's, ML-IAP's and n2p2's parameter files.
    A repeated key keeps its first line, except n2p2's symmetry functions, which are collected under ``_sf``."""
    out: dict[str, list[str]] = {"_sf": []}
    for x in _lines(path):
        w = x.split("#", 1)[0].split()
        if not w:
            continue
        if w[0] in ("symfunction_short", "symfunction"):
            out["_sf"].append(w[1:])
        else:
            out.setdefault(w[0], w[1:])
    return out


def _entries(path: Path, n: int, what: str) -> list[list[str]]:
    """A three-body potential file's entries of ``n`` values each (Tersoff 17, Stillinger-Weber 14, Vashishta 17)."""
    toks = []
    for x in _lines(path):
        toks += x.split("#", 1)[0].split()
    if not toks or len(toks) % n:
        raise PotentialError(f"{Path(path).name}: {what} entries are {n} values each")
    return [toks[k: k + n] for k in range(0, len(toks), n)]


def _all_elements(type_elements, pot) -> str:
    return _map(type_elements, pot.elements, pot.name)


class Pod(Kind):
    """POD (proper orthogonal descriptors, ML-POD): the parameter file (``species``, ``rin``, ``rcut``, the basis) and
    the coefficient file that ``fitpod`` writes. Environment-adaptive POD (``number_of_environment_clusters`` above 1)
    also needs fitpod's projection matrix and centroids; MolForge does not write that form and refuses it."""
    name, title, pair_style, packages = "pod", "POD", "pod", ("ML-POD",)
    roles = ("param", "coeff")

    def classify(self, paths):
        par = [p for p in paths if "param" in p.name.lower()]
        if len(paths) != 2 or len(par) != 1:
            raise PotentialError("a POD potential is a parameter file (named *param*.pod) and a coefficient file")
        return {"param": par[0], "coeff": next(p for p in paths if p is not par[0])}

    def default_name(self, files):
        return re.sub(r"_?param(eters)?$", "", files["param"].stem, flags=re.I) or None

    def inspect(self, files, options=None):
        kv = _keyvals(files["param"])
        if "species" not in kv or "rcut" not in kv:
            raise PotentialError(f"{files['param'].name}: no 'species' or 'rcut' line (not a POD parameter file)")
        if int(float(kv.get("number_of_environment_clusters", ["1"])[0])) > 1:
            raise PotentialError(f"{files['param'].name}: environment-adaptive POD (number_of_environment_clusters "
                                 "> 1) needs fitpod's projection matrix and centroids, which MolForge does not write")
        els = [_element(x) for x in kv["species"]]
        return self._with_header(Info(els, cutoff=float(kv["rcut"][0]), extra={"rin": float(kv.get("rin", ["0"])[0])}),
                                 files["param"])

    def pair_lines(self, pot, type_elements, path_of):
        return [f"pair_style      {self.pair_style}",
                f"pair_coeff      * * {path_of('param')} {path_of('coeff')} {_all_elements(type_elements, pot)}"]


class Uf3(Kind):
    """UF3 (ultra-fast force fields, ML-UF3): one file in LAMMPS's combined format, a ``#UF3 POT UNITS: …`` header
    before each ``2B`` (pair) and ``3B`` (triplet) block of B-spline knots and coefficients. ``pair_style uf3 3`` when
    the file has three-body blocks, ``uf3 2`` otherwise; every pair of the system's elements needs a 2B block."""
    name, title, pair_style, packages = "uf3", "UF3", "uf3", ("ML-UF3",)

    def inspect(self, files, options=None):
        ln = _lines(files["file"])
        pairs, triplets, cut, units, cite = set(), set(), 0.0, None, ""
        for i, x in enumerate(ln):
            w = x.split()
            if x.startswith("#UF3 POT"):
                m = re.search(r"UNITS:\s*(\S+)", x)
                units = units or (m[1] if m else None)
                m = re.search(r"CITATION:\s*(.*)$", x)
                cite = cite or (m[1].strip() if m else "")
            elif w and w[0] == "2B":
                pairs.add(tuple(sorted(_element(e) for e in w[1:3])))
                cut = max(cut, float(ln[i + 1].split()[0]))
            elif w and w[0] == "3B":
                triplets.add((_element(w[1]), *sorted(_element(e) for e in w[2:4])))
                cut = max(cut, *(float(v) for v in ln[i + 1].split()[:3]))
        if not pairs:
            raise PotentialError(f"{files['file'].name}: no 2B blocks (a UF3 file in LAMMPS's combined format, "
                                 "'#UF3 POT UNITS: …' before each block, is needed)")
        els = sorted({e for p in pairs for e in p} | {e for t in triplets for e in t})
        extra = {"pairs": ["-".join(p) for p in sorted(pairs)], "body": 3 if triplets else 2,
                 "triplets": ["-".join(t) for t in sorted(triplets)]}
        return Info(els, units=units or self.units_default, cutoff=cut, citation=cite, extra=extra)

    def pair_lines(self, pot, type_elements, path_of):
        have = set(pot.extra.get("pairs", []))
        present = sorted(set(type_elements))
        missing = [f"{a}-{b}" for k, a in enumerate(present) for b in present[k:] if f"{a}-{b}" not in have]
        if missing:
            raise PotentialError(f"{pot.name} has no pair (2B) block for {', '.join(missing)}")
        return [f"pair_style      uf3 {pot.extra.get('body', 2)}",
                f"pair_coeff      * * {path_of('file')} {_all_elements(type_elements, pot)}"]


class Rann(Kind):
    """RANN (rapid artificial neural network, ML-RANN): one ``.rann`` file naming its ``atomtypes:`` and each
    fingerprint's cutoff (``…:rc:``)."""
    name, title, pair_style, packages = "rann", "RANN", "rann", ("ML-RANN",)

    def inspect(self, files, options=None):
        ln = [x.strip() for x in _lines(files["file"])]
        try:
            k = ln.index("atomtypes:")
        except ValueError:
            raise PotentialError(f"{files['file'].name}: no 'atomtypes:' section (not a RANN file)") from None
        els = [_element(x) for x in ln[k + 1].split()]
        cuts = [float(ln[i + 1].split()[0]) for i, x in enumerate(ln[:-1]) if x.endswith(":rc:")]
        return self._with_header(Info(els, cutoff=max(cuts) if cuts else None), files["file"])

    def pair_lines(self, pot, type_elements, path_of):
        return [f"pair_style      {self.pair_style}",
                f"pair_coeff      * * {path_of('file')} {_all_elements(type_elements, pot)}"]


# n2p2's length and energy units, per Å and per eV: LAMMPS's cflength and cfenergy (pair_style hdnnp)
HDNNP_LENGTH = {"angstrom": 1.0, "bohr": 1.8897261328}
HDNNP_ENERGY = {"eV": 1.0, "hartree": 0.0367493254}
# where each n2p2 symmetry function type keeps its cutoff (tokens after symfunction_short: element, type, ...)
_SF_CUTOFF = {2: 5, 3: 7, 9: 7, 12: 4, 13: 6, 20: 4, 21: 5, 22: 5}


class Hdnnp(Kind):
    """HDNNP (high-dimensional neural network potential, n2p2; ML-HDNNP): ``input.nn``, ``scaling.data`` and one
    ``weights.<Z>.data`` per element. n2p2's files do not record their length and energy units, so the import states
    them (``length_unit``: angstrom or bohr, ``energy_unit``: eV or hartree; or ``cflength``/``cfenergy``). The cutoff
    is the largest symmetry-function cutoff. ``max_extrapolation_warnings`` (default 0) is how many structures outside
    the training range LAMMPS accepts before it stops (``maxew``). Second-generation networks only (pair hdnnp)."""
    name, title, pair_style, packages = "hdnnp", "HDNNP (n2p2)", "hdnnp", ("ML-HDNNP",)
    roles = ("input", "scaling")

    def classify(self, paths):
        d = {}
        for p in paths:
            n = p.name.lower()
            role = "input" if n == "input.nn" else "scaling" if n == "scaling.data" else \
                n[:-5] if re.fullmatch(r"weights\.\d{3}\.data", n) else None
            if role is None or role in d:
                raise PotentialError(f"{p.name}: an HDNNP (n2p2) potential is input.nn, scaling.data and one "
                                     "weights.<Z>.data per element")
            d[role] = p
        if not {"input", "scaling"} <= set(d):
            raise PotentialError("an HDNNP (n2p2) potential needs input.nn and scaling.data (and weights.<Z>.data)")
        return d

    def default_name(self, files):
        return files["input"].parent.name or None

    def inspect(self, files, options=None):
        o = dict(options or {})
        kv = _keyvals(files["input"])
        if int(float(kv.get("nnp_generation", ["2"])[0])) != 2:
            raise PotentialError(f"{files['input'].name}: a generation-{kv['nnp_generation'][0]} network; LAMMPS's "
                                 "pair hdnnp runs second-generation networks only")
        n = int(kv["number_of_elements"][0])
        els = [_element(x) for x in kv["elements"][:n]]
        want = {f"weights.{Z_OF[e]:03d}" for e in els}
        have = {r for r in files if r.startswith("weights.")}
        if want - have or have - want:
            raise PotentialError(f"{files['input'].name} is for {', '.join(els)}: it needs "
                                 f"{', '.join(sorted(w + '.data' for w in want))}"
                                 + (f" (missing {', '.join(sorted(w + '.data' for w in want - have))})" if want - have
                                    else f" (not {', '.join(sorted(w + '.data' for w in have - want))})"))
        if "cflength" in o and "cfenergy" in o:
            cfl, cfe = float(o["cflength"]), float(o["cfenergy"])
            unit_note = f"cflength {cfl:g}, cfenergy {cfe:g} (as imported)"
        elif o.get("length_unit") in HDNNP_LENGTH and o.get("energy_unit") in HDNNP_ENERGY:
            cfl, cfe = HDNNP_LENGTH[o["length_unit"]], HDNNP_ENERGY[o["energy_unit"]]
            unit_note = f"network in {o['length_unit']} and {o['energy_unit']} (as imported)"
        else:
            raise PotentialError("n2p2's files do not record their units: give the network's length_unit "
                                 f"({' or '.join(HDNNP_LENGTH)}) and energy_unit ({' or '.join(HDNNP_ENERGY)})")
        if o.get("cutoff"):
            cutoff = float(o["cutoff"])
        else:
            cuts = []
            for t in kv["_sf"]:
                k = _SF_CUTOFF.get(int(t[1])) if len(t) > 1 and t[1].isdigit() else None
                if k is None or len(t) <= k:
                    raise PotentialError(f"{files['input'].name}: symmetry function type {t[1] if len(t) > 1 else '?'} "
                                         "is not one MolForge reads a cutoff from: give cutoff= (Å)")
                cuts.append(float(t[k]))
            if not cuts:
                raise PotentialError(f"{files['input'].name}: no symmetry functions")
            cutoff = max(cuts) / cfl
        maxew = int(o.get("max_extrapolation_warnings", 0))
        extra = {"cflength": cfl, "cfenergy": cfe, "maxew": maxew}
        return Info(els, units="metal", cutoff=cutoff, extra=extra,
                    notes=[unit_note, f"LAMMPS stops after {maxew} extrapolation warnings"])

    def pair_lines(self, pot, type_elements, path_of):
        x = pot.extra
        cut = math.ceil(pot.cutoff * 1e4) / 1e4                    # in LAMMPS's units; never below the largest
        return [f"pair_style      hdnnp {cut:.4f} dir ./ showew no showewsum 1000 resetew no maxew {x['maxew']} "
                f"cflength {x['cflength']:.10g} cfenergy {x['cfenergy']:.10g}",
                f"pair_coeff      * * {_all_elements(type_elements, pot)}"]


class Mliap(Kind):
    """ML-IAP: a model file (``linear``, ``quadratic`` or ``nn``) on a descriptor file (``sna``, the SNAP
    bispectrum, or ``so3``), and optionally the ``.mliap`` definition LAMMPS distributes with them, which names the
    model and may overlay a ZBL core repulsion. Without a definition the model is ``nn`` when its file has a ``NET``
    line; otherwise the import names it (``model=linear|quadratic``). Python models (``mliappy``, ``.pt``) need the
    PYTHON package, which neither build has, and are refused."""
    name, title, pair_style, packages = "mliap", "ML-IAP", "mliap", ("ML-IAP", "ML-SNAP")
    roles = ("model", "descriptor", "definition")
    MODELS = ("linear", "quadratic", "nn")

    def classify(self, paths):
        d = {}
        for p in paths:
            n = p.name.lower()
            if n.endswith((".pt", ".pytorch")):
                raise PotentialError(f"{p.name}: a Python (mliappy) model needs LAMMPS's PYTHON package, which neither "
                                     "build has")
            role = "descriptor" if n.endswith(".descriptor") else "model" if n.endswith(".model") else \
                "definition" if n.endswith(".mliap") else None
            if role is None or role in d:
                raise PotentialError(f"{p.name}: an ML-IAP potential is a .model and a .descriptor file (and optionally "
                                     "the .mliap definition)")
            d[role] = p
        if not {"model", "descriptor"} <= set(d):
            raise PotentialError("an ML-IAP potential is a .model and a .descriptor file (and optionally the .mliap "
                                 "definition)")
        return d

    def default_name(self, files):
        return re.sub(r"\.mliap$", "", files["model"].name[: -len(".model")]) or None

    def inspect(self, files, options=None):
        kv = _keyvals(files["descriptor"])
        if "elems" not in kv or "rcutfac" not in kv:
            raise PotentialError(f"{files['descriptor'].name}: no 'elems' or 'rcutfac' line (not an ML-IAP descriptor)")
        n = int(kv.get("nelems", [len(kv["elems"])])[0])
        els = [_element(x) for x in kv["elems"][:n]]
        rcut = float(kv["rcutfac"][0])
        if "twojmax" in kv:
            desc, cutoff = "sna", 2 * rcut * max(float(r) for r in kv.get("radelems", ["0.5"])[:n])
        elif "nmax" in kv and "lmax" in kv:
            desc, cutoff = "so3", rcut
        else:
            raise PotentialError(f"{files['descriptor'].name}: neither an sna (twojmax) nor an so3 (nmax, lmax) "
                                 "descriptor")
        model, zbl, notes = (options or {}).get("model"), None, []
        if "definition" in files:
            text = definition_text(files["definition"])
            m = re.search(r"mliap\s+model\s+(\w+)\s+(\S+)\s+descriptor\s+(\w+)\s+(\S+)", text)
            if not m:
                raise PotentialError(f"{files['definition'].name}: no 'mliap model … descriptor …' line")
            if (m[2], m[4]) != (files["model"].name, files["descriptor"].name) or m[3] != desc:
                raise PotentialError(f"{files['definition'].name} uses {m[2]} and {m[3]} {m[4]}, not these files")
            if model and model != m[1]:
                raise PotentialError(f"{files['definition'].name} names a {m[1]} model, not {model}")
            model = m[1]
            zbl = zbl_overlay(text, "mliap", els, files["definition"].name)
            if zbl:
                notes.append(f"ZBL core repulsion {zbl[0]:g}-{zbl[1]:g} A overlaid (from {files['definition'].name})")
        if not model and any(x.split()[:1] == ["NET"] for x in _lines(files["model"])):
            model = "nn"
        if model not in self.MODELS:
            raise PotentialError(f"{files['model'].name}: name its model ({', '.join(self.MODELS)}); the file does "
                                 "not say")
        extra = {"model": model, "descriptor": desc, **({"zbl": zbl} if zbl else {})}
        info = Info(els, cutoff=cutoff, extra=extra, notes=[f"{model} model on the {desc} descriptor", *notes])
        return self._with_header(info, files["model"])

    def styles(self, pot):
        return {"pair": ["mliap", *(["zbl", "hybrid/overlay"] if pot.extra.get("zbl") else [])]}

    def pair_lines(self, pot, type_elements, path_of):
        x = pot.extra
        style = f"mliap model {x['model']} {path_of('model')} descriptor {x['descriptor']} {path_of('descriptor')}"
        return with_zbl(pot, type_elements, style, _all_elements(type_elements, pot))


_PAIR_NAME = re.compile(r"([A-Z][a-z]?)[-_]?([A-Z][a-z]?)")


class Table(Kind):
    """A tabulated pair potential (``pair_style table linear N``): a file of sections, each a keyword, an ``N …``
    line and N rows of ``index r energy force``. Which element pair each section is for is not part of the format:
    a keyword that is two element symbols (``WHe``, ``He_He``) is read as that pair (and noted), otherwise the import
    maps them (``pairs={"He-W": "WHe"}``). Every pair of the system's elements needs a section."""
    name, title, pair_style, packages = "table", "Tabulated pair", "table", ()

    def inspect(self, files, options=None):
        ln = _lines(files["file"])
        sections: dict[str, dict] = {}
        for i, x in enumerate(ln[:-1]):
            w = x.split("#", 1)[0].split()
            nxt = ln[i + 1].split()
            if len(w) == 1 and nxt[:1] == ["N"] and not _is_number(w[0]):
                n = int(nxt[1])
                rows = [r.split() for r in ln[i + 2:] if r.split() and not r.lstrip().startswith("#")][:n]
                sections[w[0]] = {"n": n, "rmax": float(rows[-1][1]) if rows else None}
        if not sections:
            raise PotentialError(f"{files['file'].name}: no sections (a keyword line followed by 'N …')")
        given = (options or {}).get("pairs")
        pairs, notes = {}, []
        if given:
            for key, kw in given.items():
                a, b = (_element(e) for e in re.split(r"[-_ ]", key.strip()))
                if kw not in sections:
                    raise PotentialError(f"{files['file'].name} has no section {kw} (it has {', '.join(sections)})")
                pairs["-".join(sorted((a, b)))] = kw
        else:
            for kw in sections:
                m = _PAIR_NAME.fullmatch(kw)
                if not m or m[1] not in Z_OF or m[2] not in Z_OF:
                    raise PotentialError(f"{files['file'].name}: section {kw} is not named by an element pair: map "
                                         f"each section to its pair (pairs={{'A-B': '{kw}'}})")
                key = "-".join(sorted((m[1], m[2])))
                pairs[key] = kw
                notes.append(f"section {kw} read as the {key} pair")
        els = sorted({e for k in pairs for e in k.split("-")})
        used = set(pairs.values())
        rmax = [s["rmax"] for k, s in sections.items() if k in used and s["rmax"]]
        extra = {"pairs": pairs, "n": max(s["n"] for k, s in sections.items() if k in used)}
        return self._with_header(Info(els, cutoff=max(rmax) if rmax else None, extra=extra, notes=notes),
                                 files["file"])

    def pair_lines(self, pot, type_elements, path_of):
        _map(type_elements, pot.elements, pot.name)
        pairs = pot.extra["pairs"]
        out, missing = [f"pair_style      table linear {pot.extra['n']}"], []
        for i, ei in enumerate(type_elements, 1):
            for j, ej in enumerate(type_elements[i - 1:], i):
                kw = pairs.get("-".join(sorted((ei, ej))))
                if kw is None:
                    missing.append(f"{ei}-{ej}")
                else:
                    out.append(f"pair_coeff      {i} {j} {path_of('file')} {kw}")
        if missing:
            raise PotentialError(f"{pot.name} has no table for {', '.join(sorted(set(missing)))}")
        return out


def _is_number(s: str) -> bool:
    try:
        float(s)
    except ValueError:
        return False
    return True


class StillingerWeber(Kind):
    """Stillinger-Weber (MANYBODY): entries of 14 values (three elements, epsilon, sigma, a, lambda, gamma,
    cos theta0, A, B, p, q, tol); the cutoff is a times sigma."""
    name, title, pair_style, packages = "sw", "Stillinger-Weber", "sw", ("MANYBODY",)

    def inspect(self, files, options=None):
        es = _entries(files["file"], 14, "Stillinger-Weber")
        els = sorted({_element(x) for e in es for x in e[:3]})
        return self._with_header(Info(els, cutoff=max(float(e[4]) * float(e[5]) for e in es)), files["file"])

    def pair_lines(self, pot, type_elements, path_of):
        return [f"pair_style      {self.pair_style}",
                f"pair_coeff      * * {path_of('file')} {_all_elements(type_elements, pot)}"]


class Vashishta(StillingerWeber):
    """Vashishta (MANYBODY): entries of 17 values (three elements, H, eta, Zi, Zj, lambda1, D, lambda4, W, rc, B,
    gamma, r0, C, cos theta); the two-body cutoff rc is the larger."""
    name, title, pair_style = "vashishta", "Vashishta", "vashishta"

    def inspect(self, files, options=None):
        es = _entries(files["file"], 17, "Vashishta")
        els = sorted({_element(x) for e in es for x in e[:3]})
        cut = max(max(float(e[11]), float(e[14])) for e in es)
        return self._with_header(Info(els, cutoff=cut), files["file"])


KINDS: dict[str, Kind] = {k.name: k for k in (EamAlloy(), EamFs(), EamFuncfl(), Snap(), Pace(), Tersoff(), Meam(),
                                              ReaxFF(), Mace(), Pod(), Uf3(), Rann(), Hdnnp(), Mliap(), Table(),
                                              StillingerWeber(), Vashishta(), Fairchem())}


def guess_kind(paths: list[Path]) -> Kind:
    """The kind of a set of files, from their names."""
    names = [p.name.lower() for p in paths]
    if any(n.endswith((".mliap", ".mliap.model", ".mliap.descriptor", ".descriptor")) for n in names):
        return KINDS["mliap"]
    if any(n == "input.nn" or n == "scaling.data" or re.fullmatch(r"weights\.\d{3}\.data", n) for n in names):
        return KINDS["hdnnp"]
    if any(n.endswith(".pod") for n in names):
        return KINDS["pod"]
    if any(n.endswith(".uf3") for n in names):
        return KINDS["uf3"]
    if any(n.endswith(".rann") for n in names):
        return KINDS["rann"]
    if any(n.endswith(".table") for n in names):
        return KINDS["table"]
    if any(n.endswith(".sw") for n in names):
        return KINDS["sw"]
    if any(n.endswith(".vashishta") for n in names):
        return KINDS["vashishta"]
    if any(n.endswith(".eam.alloy") or n.endswith(".setfl") for n in names):
        return KINDS["eam/alloy"]
    if any(n.endswith(".eam.fs") for n in names):
        return KINDS["eam/fs"]
    if any(n.endswith(".eam") for n in names):
        return KINDS["eam"]
    if any(n.endswith((".snapcoeff", ".snapparam")) for n in names):
        return KINDS["snap"]
    if any(n.endswith((".yace", ".ace")) for n in names):
        return KINDS["pace"]
    if any(n.endswith(".tersoff") for n in names):
        return KINDS["tersoff"]
    if any(n.endswith(".meam") for n in names):
        return KINDS["meam"]
    if any("ffield" in n for n in names):
        return KINDS["reaxff"]
    if any(n.endswith(".model") for n in names):
        return KINDS["mace"]
    if any(n.endswith((".pt", ".pth")) for n in names):
        return KINDS["fairchem"]
    raise PotentialError(f"cannot tell the kind of {', '.join(names)}: give kind= ({', '.join(KINDS)})")
