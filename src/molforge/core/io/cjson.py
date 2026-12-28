"""Chemical JSON (CJSON, Avogadro 2's native format) with a documented ``molforge`` extension block.

ADR-0005: ``system/system.cjson`` is the structure of record. The standard part (elements, 3-D
coordinates, bonds with orders, formal and partial charges, unit cell) opens in Avogadro 2; the
``molforge`` block carries what CJSON has no field for, so a project reopens losslessly:

=====================  ====================================================================
key                    content
=====================  ====================================================================
``version``            extension schema version (1)
``atom_columns``       every extra per-atom column: ``{name: {"dtype": str, "data": [...]}}``
                       (uid, type, gaff_type, charge, mol, name, ...)
``bond_uid``           stable bond uids; ``bond_type`` numeric bond types (0-based)
``topology``           angles / dihedrals / impropers: ``{"atoms": [[i, j, ...]], "type": [...]}``
``types``              type tables per kind: label, params, style, mass, provenance (all fields)
``cell``               full matrix, origin and periodic flags (CJSON's cell has no origin/pbc)
``next_uid``           uid counters, so uids are never reused after reopening
``meta``               the System's metadata (force-field record, charges, packing, typing result)
=====================  ====================================================================

Numbers keep their Python type (an int stays an int), so derived files regenerate byte for byte.
"""
from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path

import numpy as np

from ..model.system import Cell, Provenance, System, TypeRow, TypeTable
from . import atomic

EXT_VERSION = 1
_STANDARD = ("element", "position")


def _py(v):
    """JSON-safe conversion that preserves int vs float."""
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, np.ndarray):
        return v.tolist() if v.dtype.kind in "biufUS" else [_py(x) for x in v.tolist()]
    if isinstance(v, (list, tuple)):
        return [_py(x) for x in v]
    if isinstance(v, dict):
        return {str(k): _py(x) for k, x in v.items()}
    if isinstance(v, Path):
        return str(v)
    return v


def to_dict(s: System) -> dict:
    n = s.n_atoms
    b = s.topology["bonds"]
    d: dict = {
        "chemicalJson": 1,
        "name": s.name,
        "atoms": {
            "elements": {"number": _py(s.atoms["element"])},
            "coords": {"3d": _py(s.positions.reshape(-1))},
        },
        "bonds": {"connections": {"index": _py(b["atoms"].reshape(-1))}, "order": [int(round(o)) for o in b["order"]]},
    }
    if "formal_charge" in s.atoms:
        d["atoms"]["formalCharges"] = _py(s.atoms["formal_charge"])
    if "charge" in s.atoms:
        d["partialCharges"] = {s.meta.get("charges", {}).get("method", "MolForge"): _py(s.atoms["charge"])}
    if s.cell is not None:
        d["unitCell"] = {"cellVectors": _py(s.cell.matrix.reshape(-1))}
    cols = {}
    for k, v in s.atoms.items():
        if k in _STANDARD:
            continue
        cols[k] = {"dtype": "object" if v.dtype == object else v.dtype.str, "shape": list(v.shape[1:]), "data": _py(v)}
    ext = {
        "version": EXT_VERSION,
        "atom_columns": cols,
        "bond_uid": _py(b["uid"]),
        "bond_type": _py(b["type"]),
        "bond_order_exact": _py(b["order"]),
        "topology": {k: {"atoms": _py(s.topology[k]["atoms"]), "type": _py(s.topology[k]["type"])}
                     for k in ("angles", "dihedrals", "impropers")},
        "types": {kind: [{"label": r.label, "params": _py(r.params), "style": r.style, "mass": _py(r.mass),
                          "provenance": asdict(r.provenance) if r.provenance else None,
                          **({"extra": [[kw, _py(v), c] for kw, v, c in r.extra]} if r.extra else {})} for r in tt]
                  for kind, tt in s.types.items()},
        "cell": None if s.cell is None else {"matrix": _py(s.cell.matrix), "origin": _py(s.cell.origin),
                                             "pbc": list(s.cell.pbc)},
        "next_uid": [s._next_uid, s._next_bond_uid],
        "meta": _py(s.meta),
        "n_atoms": n,
    }
    d["molforge"] = ext
    return d


def from_dict(d: dict) -> System:
    if "chemicalJson" not in d and "chemical json" not in d:   # Avogadro 2 writes "chemicalJson": 1 (old: "chemical json": 0)
        raise ValueError("not a Chemical JSON document")
    s = System(d.get("name", "system"))
    z = np.asarray(d["atoms"]["elements"]["number"], np.int16)
    pos = np.asarray(d["atoms"]["coords"]["3d"], float).reshape(-1, 3)
    ext = d.get("molforge")
    if ext is None:                                  # plain CJSON (e.g. saved by Avogadro 2)
        s.add_atoms(z, pos)
        conn = np.asarray(d.get("bonds", {}).get("connections", {}).get("index", []), np.int64).reshape(-1, 2)
        if len(conn):
            s.add_bonds(conn, d["bonds"].get("order"))
        if "formalCharges" in d["atoms"]:
            s.set_column("formal_charge", np.asarray(d["atoms"]["formalCharges"], np.int32))
        if "unitCell" in d and "cellVectors" in d["unitCell"]:
            s.cell = Cell(np.asarray(d["unitCell"]["cellVectors"], float).reshape(3, 3))
        return s
    if ext.get("version", 0) > EXT_VERSION:
        raise ValueError(f"molforge extension version {ext['version']} is newer than this MolForge ({EXT_VERSION})")
    s.atoms = {"element": z, "position": pos}
    for k, c in ext["atom_columns"].items():
        dt = object if c["dtype"] == "object" else np.dtype(c["dtype"])
        arr = np.array(c["data"], dtype=dt) if len(c["data"]) else np.zeros((0, *c.get("shape", [])), dtype=dt)
        s.atoms[k] = arr.reshape(len(z), *c.get("shape", []))
    s.atoms = {"uid": s.atoms.pop("uid"), **s.atoms}
    conn = np.asarray(d["bonds"]["connections"]["index"], np.int64).reshape(-1, 2)
    s.topology["bonds"] = {"atoms": conn, "type": np.asarray(ext["bond_type"], np.int32),
                           "order": np.asarray(ext.get("bond_order_exact", d["bonds"]["order"]), np.float32),
                           "uid": np.asarray(ext["bond_uid"], np.int64)}
    widths = {"angles": 3, "dihedrals": 4, "impropers": 4}
    for k, t in ext["topology"].items():
        s.topology[k] = {"atoms": np.asarray(t["atoms"], np.int64).reshape(-1, widths[k]),
                         "type": np.asarray(t["type"], np.int32)}
    for kind, rows in ext["types"].items():
        s.types[kind] = TypeTable(TypeRow(r["label"], tuple(r["params"]), r["style"], r["mass"],
                                          Provenance(**r["provenance"]) if r["provenance"] else None,
                                          tuple((kw, tuple(v), c) for kw, v, c in r.get("extra", [])))
                                  for r in rows)
    c = ext.get("cell")
    if c:
        s.cell = Cell(np.asarray(c["matrix"], float), np.asarray(c["origin"], float), tuple(bool(x) for x in c["pbc"]))
    s._next_uid, s._next_bond_uid = ext["next_uid"]
    s.meta = ext.get("meta", {})
    return s


READABLE_ATOMS = 2000        # larger structures are written compactly


def write_cjson(s: System, path: str | Path) -> Path:
    # indented, one number per line, for a molecule a person may read or compare; a box of 30 000 atoms took 3.7 s that
    # way, on the window's thread at every autosave
    indent = 1 if s.n_atoms <= READABLE_ATOMS else None
    return atomic.write_text(path, json.dumps(to_dict(s), indent=indent, ensure_ascii=True) + "\n")


class CJSONError(ValueError):
    """A CJSON file that cannot be read: the message names the file and what is wrong with it."""


def read_cjson(path: str | Path) -> System:
    try:
        return from_dict(json.loads(Path(path).read_text(encoding="utf-8")))
    except (ValueError, KeyError, TypeError, IndexError, AttributeError) as e:
        raise CJSONError(f"{Path(path).name}: not a structure MolForge can read; it may be damaged or cut short "
                         f"({type(e).__name__}: {str(e)[:120]})") from e
