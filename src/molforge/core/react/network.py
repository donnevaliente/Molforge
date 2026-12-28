"""What the two crosslinking engines share: one closed set of force-field types, the starting
mixture, the LAMMPS header, and the bookkeeping of a cured network.

``NetworkFF`` is the important part. ``fix bond/react`` cannot add a type during a run, so every
atom, bond, angle, dihedral and improper type a reaction can produce has to be in the data file
from the start. The set is built once from the monomers and the model adducts (GAFF2 through
parmchk2, like any molecule), and both engines use it with the same type numbers. A structure
that needs a term outside the set is an error (``NotClosed``), never a silently added type.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..build.packmol import PackSpec, pack
from ..ff import gaff
from ..ff import nonbonded as nb
from ..ff.lammps_params import style_block
from ..model.system import System
from .reaction import Template, adjacency, concat

KINDS = ("atom", "bond", "angle", "dihedral", "improper")


class NotClosed(RuntimeError):
    """A structure needs a force-field term that the network's type set does not contain."""


@dataclass
class Surface:
    """A non-reacting surface a network is cured against (ADR-0030 ⚑ b): the box's first ``n_atoms`` atoms (the
    interface builder puts the slab first), with its own force field's types and its fixed topology. Its rows follow
    the network's in every type table, so the network's type numbers (and bond/react's templates) are unchanged."""
    n_atoms: int
    types: dict                      # kind -> TypeTable of the surface's own rows
    topology: dict                   # topology kind -> {"atoms": local indices, "labels": [type label per row]}
    record: dict = field(default_factory=dict)


@dataclass
class NetworkFF:
    types: dict                      # kind -> TypeTable; row order = LAMMPS type numbers, fixed
    frcmod: object                   # the parmchk2 result covering every term of ``types``
    members: list[str]               # names of the molecules it was built from
    analog_terms: list[str] = field(default_factory=list)
    refit_terms: list[str] = field(default_factory=list)       # analog terms with penalty > 50
    equivalent_terms: list[str] = field(default_factory=list)
    fitted_terms: list[str] = field(default_factory=list)   # "kind label" fitted to QM scans (ff/torsion_fit.py)
    surface: Surface | None = None

    def counts(self) -> dict:
        return {k: len(self.types[k]) for k in KINDS}

    def with_surface(self, slab: System) -> NetworkFF:
        """This type set with a non-reacting surface added after it (``Surface``): ``slab`` typed by its own force
        field (AMBER-IFF silica), whose labels must not be the network's."""
        from dataclasses import replace

        from ..model.system import TypeTable
        clash = sorted(set(slab.types["atom"].labels()) & set(self.types["atom"].labels()))
        if clash:
            raise NotClosed(f"the surface's atom types {clash} are also the network's: one label, one parameter set")
        types = {k: TypeTable(list(self.types[k].copy()) + list(slab.types[k].copy())) for k in KINDS}
        topo = {}
        for kind, tk in (("bonds", "bond"), ("angles", "angle"), ("dihedrals", "dihedral"), ("impropers", "improper")):
            tt = slab.topology[kind]
            topo[kind] = {"atoms": np.array(tt["atoms"], np.int64).copy(),
                          "labels": [slab.types[tk][int(x)].label for x in tt["type"]]}
        rec = {"name": slab.name, "atoms": slab.n_atoms, "forcefield": (slab.meta.get("forcefield") or {}).get("name"),
               "silanols": slab.meta.get("silanols"), "model": slab.meta.get("iff_model"),
               **({"cellulose": slab.meta["cellulose"]} if slab.meta.get("cellulose") else {}),
               **({"carbon": slab.meta["carbon"]} if slab.meta.get("carbon") else {})}
        return replace(self, types=types, surface=Surface(slab.n_atoms, {k: slab.types[k].copy() for k in KINDS},
                                                          topo, rec))

    def retype(self, s: System):
        """Rebuild the topology of ``s`` from its bonds and assign types from the fixed set.
        ``s`` must carry a ``gaff_type`` column. Returns the typing result (issues, analog terms). With a
        ``surface``, its atoms (the first ones) keep their own types and topology and are not retyped."""
        own = set(self.surface.types["atom"].labels()) if self.surface is not None else set()
        if own & set(np.asarray(s.atoms["gaff_type"]).astype(str)):     # a template or model has no surface atom
            return self._retype_with_surface(s)
        return self._retype(s)

    def _retype_with_surface(self, s: System):
        sf = self.surface
        n = sf.n_atoms
        lab = np.asarray(s.atoms["gaff_type"]).astype(str)
        own = set(sf.types["atom"].labels())
        if n > s.n_atoms or set(lab[:n]) - own or set(lab[n:]) & own:
            raise NotClosed(f"{s.name}: the surface must be the box's first {n} atoms, with its own types only")
        b = np.asarray(s.topology["bonds"]["atoms"], np.int64).reshape(-1, 2)
        cross = int(((b < n).sum(axis=1) == 1).sum())
        if cross:
            raise NotClosed(f"{s.name}: {cross} bonds join the surface to the network; the surface does not react")
        resin = s.copy()
        resin.delete_atoms(np.arange(n))
        res = self._retype(resin)
        T = resin.types
        s.types = {k: T[k].copy() for k in KINDS}
        s.set_column("type", np.concatenate([np.array([T["atom"].index(x) for x in lab[:n]], np.int32),
                                             np.asarray(resin.atoms["type"], np.int32)]))
        surf_bonds = (b < n).all(axis=1)
        for kind, tk in (("bonds", "bond"), ("angles", "angle"), ("dihedrals", "dihedral"), ("impropers", "improper")):
            r = resin.topology[kind]
            if kind == "bonds":
                old = s.topology["bonds"]
                top = {c: np.asarray(old[c])[surf_bonds] for c in old}
                top["atoms"] = b[surf_bonds]
                top["type"] = np.array([T[tk].index(x) for x in
                                        (f"{'-'.join(sorted((lab[i], lab[j])))}" for i, j in b[surf_bonds])],
                                       np.int32)
            else:
                top = {"atoms": np.asarray(sf.topology[kind]["atoms"], np.int64).reshape(-1, r["atoms"].shape[1]),
                       "type": np.array([T[tk].index(x) for x in sf.topology[kind]["labels"]], np.int32)}
            merged = {}
            for c in r:
                extra = np.asarray(r[c])
                if c == "atoms":
                    extra = extra + n
                base = top.get(c, np.zeros((0,) + extra.shape[1:], extra.dtype))
                merged[c] = np.concatenate([base.astype(extra.dtype) if base.size else base.reshape(
                    (0,) + extra.shape[1:]).astype(extra.dtype), extra])
            s.topology[kind] = merged
        return res

    def _retype(self, s: System):
        unknown = sorted(set(s.atoms["gaff_type"].astype(str)) - set(self.types["atom"].labels()))
        if unknown:
            raise NotClosed(f"{s.name}: atom types outside the network's type set: {', '.join(unknown)}")
        res = gaff.parametrize_typed(s, base_types=self.types, frcmod=self.frcmod, allow_analogs=True)
        errors = [i.message for i in res.issues if i.severity == "error"]
        grown = {k: s.types[k].labels()[len(self.types[k]):] for k in KINDS if len(s.types[k]) > len(self.types[k])}
        if errors or grown:
            raise NotClosed(f"{s.name}: terms outside the network's type set: {grown or ''} {errors[:5] or ''}. "
                            "Add a model compound that contains them and rebuild the type set.")
        return res


def _active_project():
    from ..project import Project
    return Project.active


def build_ff(molecules: list[System], workdir: str | Path | None = None, fits: list | None = None) -> NetworkFF:
    """The closed type set of a network, from typed molecules (monomers and model adducts). ``fits``: torsion or
    improper terms fitted to QM scans (``ff/torsion_fit.FitResult``); each replaces the GAFF2/parmchk2 row of its
    label, or is added when GAFF2 left the term out (a generic zero-barrier dihedral), so every structure retyped
    with this set carries the fitted terms."""
    from ..ff import torsion_fit as tf
    from ..model.system import TypeTable
    union = concat([m.copy() for m in molecules], "network-types")
    res = gaff.parametrize_typed(union, allow_analogs=True, workdir=workdir)
    errors = [i.message for i in res.issues if i.severity == "error"]
    if errors:
        raise gaff.TypingError("the network's molecules cannot be parametrised: " + "; ".join(errors[:5]))
    fm = gaff.parse_frcmod(Path(res.workdir) / "all.frcmod")
    if "b3" in [str(t) for t in union.atoms["gaff_type"]]:      # parmchk2 saw a stand-in for boron: the boron set's
        from ..ff import boron  # terms in its place (ADR-0053)
        fm, _ = boron._frcmod(fm, boron.boron_sets(_active_project()))
    types = {k: union.types[k].copy() for k in KINDS}
    fitted = []
    checked = []
    for f in fits or []:
        rows = list(types[f.kind])
        at = next((i for i, r in enumerate(rows) if r.label == f.label), None)
        if f.role == "checked":                          # an analog value kept after a QM check: marked, not replaced
            if at is not None:
                new = tf.row_for(f, rows[at])
                if new is not rows[at]:
                    rows[at] = new
                    checked.append(f"{f.kind} {f.label}")
            types[f.kind] = TypeTable(rows)
            continue
        if at is None:
            rows.append(tf.fitted_row(f))
        else:
            rows[at] = tf.fitted_row(f, rows[at].style)
        types[f.kind] = TypeTable(rows)
        fitted.append(f"{f.kind} {f.label}")
    fitted += checked
    refit = [x for x in res.refit_terms if x not in fitted]
    analog = [x for x in res.analog_terms if x not in fitted]
    out = NetworkFF(types, fm, [m.name for m in molecules], analog, refit, list(res.equivalent_terms))
    out.fitted_terms = fitted
    return out


def mixture(monomers: list[tuple[System, int]], density: float, ff: NetworkFF, seed: int = 1234,
            name: str = "mixture", workdir: str | Path | None = None) -> System:
    """Pack the monomers into a periodic box and give the box the network's type numbering."""
    r = pack([PackSpec(m, n) for m, n in monomers], density_g_cm3=density, seed=seed, name=name, workdir=workdir,
             check_types=False)                 # re-typed below from the network's one type set
    box = r.system
    ff.retype(box)
    box.meta["mixture"] = {"counts": {m.name: n for m, n in monomers}, "density_g_cm3": density, "seed": seed}
    return box


def slab(monomers: list[tuple[System, int]], density: float, ff: NetworkFF, seed: int = 1234, lateral: float | None = None,
         aspect: float = 1.0, name: str = "slab", workdir: str | Path | None = None) -> System:
    """Pack the monomers into a slab for a wall-bounded cure (ADR-0025): periodic in x and y, closed along z, with the
    network's type numbering. ``lateral``: the in-plane edge, the same for both slabs of a weld."""
    from ..build.packmol import pack_slab
    r = pack_slab([PackSpec(m, n) for m, n in monomers], density_g_cm3=density, lateral=lateral, aspect=aspect,
                  seed=seed, name=name, workdir=workdir, check_types=False)
    s = r.system
    ff.retype(s)
    s.meta["mixture"] = {"counts": {m.name: n for m, n in monomers}, "density_g_cm3": density, "seed": seed,
                         "slab": {"lateral": r.lateral, "height": r.height, "packed_height": r.packed_height}}
    return s


def header(s: System, data_file: str, params_file: str, extra: str = "") -> list[str]:
    """Styles, data file and parameters, with the project's non-bonded rules (``ff/nonbonded.py``)."""
    choice = nb.choose(s, "auto")
    lines = nb.apply_to_styles(style_block(s), choice)
    lines += [f"read_data       {data_file}{(' ' + extra) if extra else ''}",
              f"include         {params_file}",
              "neighbor        2.0 bin",
              "neigh_modify    delay 0 every 1 check yes"]
    return lines


# --------------------------------------------------------------------------- reactive sites and conversion
def initiator_types(templates: list[Template]) -> tuple[set[str], set[str]]:
    """GAFF types of the two initiator roles over all templates (for example amine N, epoxide CH2)."""
    a, b = set(), set()
    for t in templates:
        m1, m2 = t.rdef.initiators
        a.add(t.pre_types[t.maps[m1]])
        b.add(t.pre_types[t.maps[m2]])
    return a, b


def limiting_sites(s: System, templates: list[Template]) -> int:
    """Number of atoms that can play the second initiator role (for an epoxy-amine system, the epoxide
    CH2 carbons that an amine attacks): the denominator of the conversion. An atom counts when it has the
    initiator's GAFF type and its neighbours have the types they have in the template (the CH carbon of the ring has
    the same type as the CH2 carbon, but it is not a site; a furan's ring carbons have the types of a maleimide's C=C,
    cc and cd, but not its neighbours)."""
    nbrs = adjacency(s)
    gt = s.atoms["gaff_type"].astype(str)
    sigs = set()
    for t in templates:
        q = t.maps[t.rdef.initiators[1]]
        tn = adjacency(t.pre)
        sigs.add((t.pre_types[q], tuple(sorted(t.pre_types[j] for j in tn[q]))))
    return sum(1 for i in range(s.n_atoms)
               if (gt[i], tuple(sorted(gt[j] for j in nbrs[i]))) in sigs)


def network_stats(s: System) -> dict:
    """Molecule count, the largest molecule's share of the atoms, and counts per GAFF type."""
    mol = s.molecule_ids()
    sizes = np.bincount(mol)[1:]
    gt, n = np.unique(s.atoms["gaff_type"].astype(str), return_counts=True)
    return {"molecules": int(len(sizes)), "largest_fraction": float(sizes.max() / s.n_atoms),
            "types": dict(zip(gt.tolist(), n.tolist())), "net_charge": float(s.net_charge()),
            "bonds": int(len(s.topology["bonds"]["atoms"])), "angles": int(len(s.topology["angles"]["atoms"])),
            "dihedrals": int(len(s.topology["dihedrals"]["atoms"])),
            "impropers": int(len(s.topology["impropers"]["atoms"]))}


def amine_census(s: System) -> dict:
    """Nitrogens by number of hydrogens (2 primary, 1 secondary, 0 tertiary amine)."""
    nbrs = adjacency(s)
    el = s.atoms["element"]
    out = {0: 0, 1: 0, 2: 0, 3: 0}
    for i in np.flatnonzero(el == 7):
        out[sum(1 for j in nbrs[int(i)] if el[j] == 1)] += 1
    return {"primary": out[2], "secondary": out[1], "tertiary": out[0]}
