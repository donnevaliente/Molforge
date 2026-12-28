"""Species from a published parameter set the user supplies (ADR-0051; ADR-0033 ⚑ d: no ion set is built in).

A ``*.mfparams.toml`` file holds one or more species (ions, typically) with every number its paper gives: charges,
Lennard-Jones σ and ε, the geometry, and the source. MolForge reads it as it is: it adds no parameter, converts only
units, and refuses a file that is incomplete or inconsistent. Each species comes out typed and charged, like a water
model (``ff/water.py``), ready to pack beside molecules typed by the force field whose conventions the file names.

The format::

    forcefield = "oplsaa"        # whose conventions it follows (mixing rule, 1-4 scaling, pair and k-space styles)
    energy_unit = "kJ/mol"       # or "kcal/mol"; lengths are always Å (top-level keys come before any [table])

    [source]
    citation = "Canongia Lopes, Deschamps, Pádua, J. Phys. Chem. B 108, 2038 (2004)"
    doi = "10.1021/jp0362133"
    tables = "Table 2 (P–F 1.560 Å, bold), Table 4 (charges, LJ)"

    [[species]]
    name = "PF6-"
    charge = -1
    rigid = true                 # held rigid in MD (no bonded constants needed)
    atoms = [                    # element, type label, x, y, z (Å), charge (e), sigma (Å), epsilon (energy_unit)
      ["P", "P_PF6", 0.0, 0.0, 0.0, 1.34, 3.7400, 0.8368],
      ["F", "F_PF6", 1.560, 0.0, 0.0, -0.39, 3.1181, 0.2552],
      ...
    ]

A species of more than one atom needs ``rigid = true``: the file format has no bonded terms, so a flexible
polyatomic species cannot be described (a published flexible set goes through a force-field plugin instead). A rigid
species' bonds are perceived from the geometry and written with zero force constants at that geometry, for the
force field's exclusions only.
"""
from __future__ import annotations

import hashlib
import tomllib
from itertools import combinations
from pathlib import Path

import numpy as np

from ..model.elements import MASS, Z_OF
from ..model.system import Provenance, System, TypeRow, TypeTable

SUFFIX = ".mfparams.toml"
KJ_PER_KCAL = 4.184
ENERGY_UNITS = {"kcal/mol": 1.0, "kj/mol": 1.0 / KJ_PER_KCAL}
BOND_TOL = 1.25          # × the sum of covalent radii: atoms closer than this are bonded (a rigid species' geometry)


class ParamFileError(ValueError):
    """The parameter file is incomplete or inconsistent; the message says what and where."""


def _covalent(sym: str) -> float:
    from rdkit import Chem
    return float(Chem.GetPeriodicTable().GetRcovalent(Z_OF[sym]))


def read(path: str | Path) -> dict:
    """The file's content, checked; the species as dicts (energies already in kcal/mol)."""
    p = Path(path)
    raw = p.read_bytes()
    try:
        d = tomllib.loads(raw.decode("utf-8"))
    except (tomllib.TOMLDecodeError, UnicodeDecodeError) as e:
        raise ParamFileError(f"{p.name}: not a readable TOML file ({e})") from None
    src = d.get("source") or {}
    if not src.get("citation"):
        raise ParamFileError(f"{p.name}: [source] citation is required: every parameter needs its paper")
    ff = str(d.get("forcefield", "")).strip()
    if not ff:
        raise ParamFileError(f"{p.name}: forcefield = \"...\" names the force field whose conventions the set follows "
                             "(e.g. oplsaa)")
    unit = str(d.get("energy_unit", "")).strip().lower()
    if unit not in ENERGY_UNITS:
        raise ParamFileError(f"{p.name}: energy_unit is one of kcal/mol, kJ/mol, not {d.get('energy_unit')!r}")
    f = ENERGY_UNITS[unit]
    species = d.get("species") or []
    if not species:
        raise ParamFileError(f"{p.name}: no [[species]]")
    out, labels = [], {}
    for k, sp in enumerate(species, 1):
        name = str(sp.get("name", "")).strip()
        where = f"{p.name}, species {k} ({name or 'no name'})"
        if not name:
            raise ParamFileError(f"{where}: name is required")
        atoms = sp.get("atoms") or []
        if not atoms:
            raise ParamFileError(f"{where}: no atoms")
        rows = []
        for j, a in enumerate(atoms, 1):
            if len(a) != 8:
                raise ParamFileError(f"{where}, atom {j}: write it as [element, type, x, y, z, charge, sigma, epsilon] "
                                     f"({len(a)} values given)")
            el, lab = str(a[0]), str(a[1])
            try:
                if el not in Z_OF or Z_OF[el] == 0:
                    raise KeyError(el)
                x, y, z, q, sig, eps = (float(v) for v in a[2:])
            except (KeyError, ValueError, TypeError):
                raise ParamFileError(f"{where}, atom {j}: {a!r} is not element, type and six numbers") from None
            if sig <= 0 or eps < 0:
                raise ParamFileError(f"{where}, atom {j}: sigma must be > 0 and epsilon >= 0")
            row = {"element": el, "type": lab, "xyz": (x, y, z), "charge": q, "sigma": sig, "epsilon": eps * f}
            prev = labels.get(lab)
            if prev is not None and (prev["element"], prev["charge"], prev["sigma"], prev["epsilon"]) != \
                    (el, q, sig, eps * f):
                raise ParamFileError(f"{where}, atom {j}: type {lab} is given two different parameter sets")
            labels[lab] = row
            rows.append(row)
        charge = sp.get("charge")
        if charge is None:
            raise ParamFileError(f"{where}: charge (the species' net charge) is required")
        net = sum(r["charge"] for r in rows)
        if abs(net - float(charge)) > 1e-6:
            raise ParamFileError(f"{where}: the atom charges sum to {net:+.6f} e, not the species' charge "
                                 f"{float(charge):+g}")
        rigid = bool(sp.get("rigid", False))
        if len(rows) > 1 and not rigid:
            raise ParamFileError(f"{where}: a species of {len(rows)} atoms needs rigid = true; this format has no "
                                 "bonded terms, so a flexible one comes from a force-field plugin")
        out.append({"name": name, "charge": float(charge), "rigid": rigid, "atoms": rows})
    names = [s["name"] for s in out]
    if len(set(names)) != len(names):
        raise ParamFileError(f"{p.name}: two species share a name")
    return {"path": str(p), "name": p.name, "sha256": hashlib.sha256(raw).hexdigest(), "source": dict(src),
            "forcefield": ff, "energy_unit": unit, "species": out}


def species_names(path: str | Path) -> list[str]:
    return [s["name"] for s in read(path)["species"]]


def _bonds(rows) -> list[tuple[int, int]]:
    pos = np.array([r["xyz"] for r in rows], float)
    out = []
    for i, j in combinations(range(len(rows)), 2):
        cut = BOND_TOL * (_covalent(rows[i]["element"]) + _covalent(rows[j]["element"]))
        if np.linalg.norm(pos[i] - pos[j]) < cut:
            out.append((i, j))
    return out


def species(path: str | Path, name: str) -> System:
    """The named species of the file, typed and charged with the file's numbers, its record pointing at the file and
    its paper. Rigid species carry ``meta["rigid_bodies"]`` (the protocol holds them rigid, ADR-0051 §2)."""
    from . import plugins
    d = read(path)
    sp = next((s for s in d["species"] if s["name"] == name), None)
    if sp is None:
        raise ParamFileError(f"{d['name']} has no species {name!r} (it has {', '.join(species_names(path))})")
    try:
        ffp = plugins.get(d["forcefield"])
    except Exception:
        raise ParamFileError(f"{d['name']}: forcefield {d['forcefield']!r} is not a MolForge force field") from None
    conv = ffp.conventions()
    src = d["source"]
    cite = src["citation"] + (f", doi {src['doi']}" if src.get("doi") else "")
    note = f"{src['tables']}" if src.get("tables") else None
    prov = Provenance(d["name"], None, d["sha256"], cite, False, note)
    rows = sp["atoms"]
    s = System(re_name(name))
    s.add_atoms([r["element"] for r in rows], np.array([r["xyz"] for r in rows], float),
                charge=np.array([r["charge"] for r in rows], float))
    bonds = _bonds(rows) if sp["rigid"] else []
    if sp["rigid"] and len(rows) > 1:
        if not bonds:
            raise ParamFileError(f"{d['name']}, {name}: no two atoms are close enough to be bonded; check the geometry")
        s.add_bonds([list(b) for b in bonds])
        s.perceive_topology()
    at = TypeTable()
    for r in rows:
        at.get_or_add(TypeRow(r["type"], (r["epsilon"], r["sigma"]), "lj", MASS[Z_OF[r["element"]]], prov))
    s.types["atom"] = at
    s.set_column("type", np.array([at.index(r["type"]) for r in rows], np.int32))
    s.set_column("gaff_type", np.array([r["type"] for r in rows], dtype=object))
    rnote = "rigid body (exclusions only; held by fix rigid/small)"
    for kind, width in (("bond", 2), ("angle", 3)):
        topo = s.topology[kind + "s"]
        tt, types = TypeTable(), []
        pos = s.positions
        for row in topo["atoms"]:
            row = [int(x) for x in row]
            lab = "-".join(rows[i]["type"] for i in row)
            if kind == "bond":
                val = round(float(np.linalg.norm(pos[row[0]] - pos[row[1]])), 4)
            else:
                a, b = pos[row[0]] - pos[row[1]], pos[row[2]] - pos[row[1]]
                val = round(float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b),
                                                               -1, 1)))), 2)
            lab = f"{lab}@{val:g}"
            types.append(tt.get_or_add(TypeRow(lab, (0.0, val), "harmonic",
                                               provenance=Provenance(d["name"], None, d["sha256"], cite, False,
                                                                     rnote))))
        topo["type"] = np.array(types, np.int32)
        s.types[kind] = tt
    s.set_impropers([])
    s.meta.update({
        "styles": conv.styles(),
        "styles_source": f"{ffp.name}'s conventions, as {d['name']} states",
        "forcefield": {"name": f"{d['name']} ({ffp.name} conventions)", "file": d["name"], "sha256": d["sha256"],
                       "citation": cite, "plugin": ffp.id, "param_file": d["name"]},
        "charges": {"method": f"published charges ({d['name']})", "note": cite},
        "param_file": {"file": d["name"], "sha256": d["sha256"], "species": name, "citation": cite,
                       "energy_unit": d["energy_unit"]},
        "ion": True,
    })
    if sp["rigid"] and len(rows) > 1:
        s.meta["rigid_bodies"] = [{"species": name, "labels": sorted({r["type"] for r in rows}), "source": cite}]
    return s


def re_name(name: str) -> str:
    """A file-safe name for a species (``PF6-`` → ``PF6m``, ``Li+`` → ``Lip``)."""
    return name.replace("+", "p").replace("-", "m").replace(" ", "_")


def scale_charges(s: System, zeta: float) -> None:
    """Charge scaling (ADR-0051 §3, opt-in): an ion species' charges × ``zeta``, recorded on the species."""
    if not 0.0 < zeta <= 1.0:
        raise ParamFileError(f"the charge-scaling factor must be in (0, 1], not {zeta:g}")
    s.atoms["charge"] = np.asarray(s.atoms["charge"], float) * zeta
    s.meta["charge_scaling"] = zeta
    ch = dict(s.meta.get("charges") or {})
    ch["method"] = f"{ch.get('method', 'charges')} × {zeta:g} (charge scaling, opt-in)"
    s.meta["charges"] = ch
