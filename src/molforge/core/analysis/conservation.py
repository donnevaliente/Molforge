"""Network conservation of an exchange run from its LAMMPS data files (ADR-0023 §5; the checks of
``react/exchange.conservation`` without a typed network).

An associative exchange (disulfide metathesis, thiol-disulfide, transesterification, ...) swaps partners but must keep
the network: the same atoms, the same number of atoms of each type, the same number of bonds of each type, the same
number of dynamic bonds, and the same net charge. Individual atoms may change type and charge: in an exchange that
moves a hydrogen (thiol-disulfide: sh <-> ss) the two heteroatoms swap types, so ``atoms_retyped`` and
``max_charge_change`` are reported, not judged; in disulfide metathesis both are 0. ``compare`` reads the data file written before the exchange hold and the one written after it
(atoms matched by their IDs) and reports each of these, plus how many of the original dynamic-bond pairs remain,
the largest change of an atom's charge, and the molecule count. Angles, dihedrals and impropers are reported, not
judged: a mechanism may legitimately change them.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

NET_CHARGE_TOL = 1e-4       # e: the net charge must not drift by more than rounding
CHARGE_TOL = 1e-6           # e: an atom's charge change below this counts as unchanged


def _components(n: int, bonds: np.ndarray) -> np.ndarray:
    """Connected-component label of every atom (union-find over the bonds)."""
    parent = np.arange(n)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for a, b in bonds:
        ra, rb = find(int(a)), find(int(b))
        if ra != rb:
            parent[ra] = rb
    return np.array([find(i) for i in range(n)])


def _summary(s, dyn_types: set[int]) -> dict:
    """Counts of one data file. ``dyn_types``: 0-based bond types of the dynamic bonds."""
    uid = np.asarray(s.atoms["uid"])
    bonds = np.asarray(s.topology["bonds"]["atoms"]).reshape(-1, 2)
    btype = np.asarray(s.topology["bonds"]["type"]) if len(bonds) else np.zeros(0, int)
    pairs = {(min(int(uid[a]), int(uid[b])), max(int(uid[a]), int(uid[b])))
             for (a, b), t in zip(bonds, btype) if int(t) in dyn_types}
    comp = _components(s.n_atoms, bonds)
    sizes = np.unique(comp, return_counts=True)[1]
    labels = s.types["bond"].labels() if hasattr(s.types["bond"], "labels") else []
    per_type = {(labels[int(t)] if int(t) < len(labels) else str(int(t) + 1)): int(c)
                for t, c in zip(*np.unique(btype, return_counts=True))}
    return {"atoms": int(s.n_atoms), "bonds": int(len(bonds)), "bonds_per_type": per_type,
            "angles": int(len(s.topology["angles"]["atoms"])), "dihedrals": int(len(s.topology["dihedrals"]["atoms"])),
            "impropers": int(len(s.topology["impropers"]["atoms"])), "dynamic_pairs": pairs,
            "molecules": int(len(sizes)), "largest_fraction": float(sizes.max() / s.n_atoms) if len(sizes) else 0.0,
            "net_charge": float(np.sum(np.asarray(s.atoms["charge"], float)))}


def _label_counts(s) -> dict:
    """Atom-type and bond-label counts by type label (``react.exchange.counts``'s form)."""
    from collections import Counter
    al = s.types["atom"].labels()
    t = [al[int(x)] if int(x) < len(al) else str(int(x) + 1) for x in np.asarray(s.atoms["type"])]
    bonds = np.asarray(s.topology["bonds"]["atoms"]).reshape(-1, 2)
    return {"types": dict(Counter(t)), "bonds": dict(Counter("-".join(sorted((t[int(a)], t[int(b)]))) for a, b in bonds))}


def compare(before: str | Path, after: str | Path, dyn_bond_types: list[int], balance: dict | None = None) -> dict:
    """The conservation report of an exchange hold. ``dyn_bond_types``: LAMMPS bond types (from 1) of the dynamic
    bonds, as in the hold's bond dump. ``balance``: a dissociative mechanism's per-event changes
    (``{"reactions": {name: reaction.event_delta}}``, the job's ``exchange_balance.json``): then the type and bond
    counts may change, by a whole number of net events (``reaction.balance``), and the atoms and net charge may not."""
    from ..io.lammps_data import read_data
    a, b = read_data(before), read_data(after)
    dyn = {int(t) - 1 for t in dyn_bond_types}
    sa, sb = _summary(a, dyn), _summary(b, dyn)
    ua, ub = np.asarray(a.atoms["uid"]), np.asarray(b.atoms["uid"])
    same_atoms = sa["atoms"] == sb["atoms"] and set(ua.tolist()) == set(ub.tolist())
    ta, tb = np.asarray(a.atoms["type"]), np.asarray(b.atoms["type"])
    type_counts_unchanged = bool(np.array_equal(np.bincount(ta, minlength=max(ta.max(initial=0), tb.max(initial=0)) + 1),
                                                np.bincount(tb, minlength=max(ta.max(initial=0), tb.max(initial=0)) + 1)))
    retyped = charge_max = None
    if same_atoms:
        ia, ib = np.argsort(ua), np.argsort(ub)
        retyped = int(np.sum(ta[ia] != tb[ib]))
        dq = np.abs(np.asarray(a.atoms["charge"], float)[ia] - np.asarray(b.atoms["charge"], float)[ib])
        charge_max = float(dq.max()) if len(dq) else 0.0
    kept = len(sa["dynamic_pairs"] & sb["dynamic_pairs"])
    nd0, nd1 = len(sa["dynamic_pairs"]), len(sb["dynamic_pairs"])
    out = {"before": Path(before).name, "after": Path(after).name, "dynamic_bond_types": sorted(dyn_bond_types),
           "atoms_before": sa["atoms"], "atoms_after": sb["atoms"], "same_atoms": same_atoms,
           "type_counts_unchanged": type_counts_unchanged, "atoms_retyped": retyped,
           "bonds_before": sa["bonds"], "bonds_after": sb["bonds"],
           "bonds_per_type_unchanged": sa["bonds_per_type"] == sb["bonds_per_type"],
           "dynamic_bonds_before": nd0, "dynamic_bonds_after": nd1, "original_dynamic_bonds_kept": kept,
           "exchanged_fraction": round(1.0 - kept / nd0, 4) if nd0 else 0.0,
           "net_charge_change": sb["net_charge"] - sa["net_charge"], "max_charge_change": charge_max,
           "molecules_before": sa["molecules"], "molecules_after": sb["molecules"],
           "largest_fraction_before": round(sa["largest_fraction"], 4),
           "largest_fraction_after": round(sb["largest_fraction"], 4),
           "angles": [sa["angles"], sb["angles"]], "dihedrals": [sa["dihedrals"], sb["dihedrals"]],
           "impropers": [sa["impropers"], sb["impropers"]]}
    failed = []
    if not same_atoms:
        failed.append(f"atoms {sa['atoms']} -> {sb['atoms']}")
    if balance is not None:
        from ..react.exchange import count_change
        from ..react.reaction import balance as check_balance
        bal = check_balance(count_change(_label_counts(a), _label_counts(b)), balance["reactions"])
        out["balance"] = bal
        out["dissociative"] = True
        if not bal["balanced"]:
            failed.append(f"count changes no whole number of events explains: {bal['unexplained']}")
        if abs(out["net_charge_change"]) > NET_CHARGE_TOL:
            failed.append(f"net charge {out['net_charge_change']:+.2e} e")
        out["conserved"] = not failed
        out["failures"] = failed
        return out
    if not type_counts_unchanged:
        failed.append("the number of atoms of some type changed")
    if not out["bonds_per_type_unchanged"]:
        failed.append(f"bonds {sa['bonds']} -> {sb['bonds']} (per type changed)")
    if nd0 != nd1:
        failed.append(f"dynamic bonds {nd0} -> {nd1}")
    if abs(out["net_charge_change"]) > NET_CHARGE_TOL:
        failed.append(f"net charge {out['net_charge_change']:+.2e} e")
    if nd0 == 0:
        failed.append("no dynamic bonds of these types in the data file")
    out["conserved"] = not failed
    out["failures"] = failed
    return out
