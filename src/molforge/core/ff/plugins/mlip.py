"""ML and many-body potentials as a force-field plugin of family ``mlip`` (ADR-0022 §6, step 5).

A potential (``core/potentials``) has no topology and no charges, except ReaxFF, whose charges are equilibrated every
step. Typing a system means mapping each LAMMPS atom type to an element the potential covers (one type per element).
The mixing guard refuses classical molecules in the same box (no combination is documented), and two potentials in
one box (``combine_forcefields``).

Compatibility (ADR-0017), checked before a run or an export:

- every atom's element is one the potential covers;
- the units of the potential and the run agree;
- the build (this machine's LAMMPS, or a cluster profile's) has the potential's packages and styles; a missing one is
  an error naming the package;
- atom style and charges (``charge`` for ReaxFF);
- a cell narrower than twice the cutoff (the potential then sees a periodic image of an atom's own neighbours: legal
  in LAMMPS and ASE, and noted);
- the GPU memory a local MACE run needs, against this machine's 6 GB card (a warning).
"""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np

from .base import Conventions, ForceFieldError, ForceFieldPlugin

MLIP_SOURCE = ("an ML or many-body potential: no bonded terms, no 1-4 scaling, no mixing; units, atom style and pair "
               "style from the potential (core/potentials/kinds.py)")


def conventions_for(pot) -> Conventions:
    k = pot.kind_obj
    return Conventions(units=pot.units or k.units_default or "metal", atom_style="charge" if k.needs_charge else "atomic",
                       bond_style="none", angle_style="none", dihedral_style="none", improper_style="none",
                       pair_style=k.pair_style, mix="none", special_bonds="none", lj_14=1.0, coul_14=1.0,
                       kspace_style="none", tail="never", source=MLIP_SOURCE)


def potential_of(system):
    from ...potentials import library
    sha = ((system.meta or {}).get("forcefield") or {}).get("potential")
    if not sha:
        raise ForceFieldError(f"{system.name} is not assigned to a potential (plugins.get('potential').assign)")
    return library.get(sha)


class Potential(ForceFieldPlugin):
    id = "potential"
    name = "ML / many-body potential"
    version = "1.0"
    family = "mlip"
    citation = "the potential's own (recorded per potential)"
    licence = "the potential's own (recorded per potential)"

    def conventions(self) -> Conventions:
        return Conventions(units="metal", atom_style="atomic", bond_style="none", angle_style="none",
                           dihedral_style="none", improper_style="none", pair_style="(the potential's)", mix="none",
                           special_bonds="none", lj_14=1.0, coul_14=1.0, kspace_style="none", tail="never",
                           source=MLIP_SOURCE)

    def requires(self) -> dict:
        return {"tools": [], "styles": {}}

    def charge_methods(self) -> dict[str, str]:
        return {"none": "no charges (an ML or many-body potential)", "qeq": "ReaxFF: equilibrated every step"}

    def type(self, system, **options):
        raise ForceFieldError("an ML potential types a system by its elements: plugins.get('potential').assign("
                              "system, potential) with a potential from the library (core/potentials)")

    def assign(self, system, pot) -> list[tuple[str, str]]:
        """Map ``system``'s atoms to ``pot``: one atom type per element (in the order they first appear), masses from
        the elements, no topology types, no charges (zero; ReaxFF equilibrates them). Returns the check's
        ``(severity, message)`` list; errors leave ``system`` unchanged."""
        from ...model.elements import MASS
        from ...model.system import TypeRow, TypeTable
        problems = check_system(system, pot)
        if any(s == "error" for s, _ in problems):
            return problems
        els = list(dict.fromkeys(system.symbols()))
        at = TypeTable()
        for e in els:
            at.get_or_add(TypeRow(e, (), pot.kind, float(MASS[_z(e)])))
        system.types["atom"] = at
        system.set_column("type", np.array([els.index(e) for e in system.symbols()], np.int32))
        system.set_column("gaff_type", np.array(system.symbols(), dtype=object))
        for kind in ("bonds", "angles", "dihedrals", "impropers"):
            t = system.topology[kind]
            t["type"] = np.zeros(len(t["atoms"]), np.int32)
        for tk in ("bond", "angle", "dihedral", "improper"):
            system.types[tk] = TypeTable()
        system.atoms["charge"] = np.zeros(system.n_atoms)
        c = conventions_for(pot)
        system.meta["styles"] = {"units": c.units, "atom_style": c.atom_style}   # the include sets the pair style
        system.meta["styles_source"] = MLIP_SOURCE
        system.meta["forcefield"] = {"name": pot.name, "plugin": self.id, "plugin_version": self.version,
                                     "potential": pot.sha256, "kind": pot.kind, "file": ", ".join(pot.files.values()),
                                     "sha256": pot.sha256, "citation": pot.citation, "licence": pot.licence,
                                     "licence_accepted": pot.licence_accepted}
        system.meta["charges"] = ({"method": "ReaxFF charge equilibration (fix qeq/reaxff), every step"}
                                  if pot.kind_obj.needs_charge else {"method": "none (an ML or many-body potential)"})
        return problems


def _z(sym: str) -> int:
    from ...model.elements import Z_OF
    return Z_OF[sym]


# ------------------------------------------------------------------------------------------------- compatibility
def check_system(system, pot, units: str | None = None) -> list[tuple[str, str]]:
    out = []
    els = sorted(set(system.symbols()))
    missing = [e for e in els if e not in pot.elements]
    if missing:
        out.append(("error", f"{pot.name} has no parameters for {', '.join(missing)} (it covers "
                             f"{', '.join(pot.elements) if len(pot.elements) < 20 else f'{len(pot.elements)} elements'})"))
    if units and pot.units and units != pot.units:
        out.append(("error", f"{pot.name} is in '{pot.units}' units; the run uses '{units}'"))
    if system.cell is not None and pot.cutoff:
        from ...model.system import perpendicular_widths
        w = float(min(perpendicular_widths(system.cell)))
        if w < 2 * pot.cutoff:
            out.append(("info", f"the cell ({w:.2f} Å across) is narrower than twice the cutoff ({pot.cutoff:.2f} Å): "
                                "atoms see periodic images of their neighbours (correct for a crystal)"))
    if pot.kind == "mace":
        for dtype in ("float32", "float64"):
            mib = mace_memory_mib(system, pot, dtype)
            if mib > MACE_GPU_MIB:
                out.append(("warning", f"a local MACE run of {system.n_atoms} atoms in {dtype} needs about "
                                       f"{mib / 1024:.1f} GB of GPU memory; this card keeps {MACE_GPU_MIB / 1024:.1f} GB "
                                       "fast (beyond it a run slows about tenfold): use float32, the CPU or a smaller "
                                       "system"))
                break
    if pot.kind == "rann":
        out.append(("warning", RANN_WARNING))
    if pot.kind == "fairchem":
        # lmp_fc takes each type's element from its mass (within 0.1 u of ASE's): repartitioned masses would be
        # read as other elements, or refused
        from ...model.elements import MASS, Z_OF
        bad = sorted({f"{r.label} ({r.mass:g} u)" for r in system.types["atom"]
                      if r.mass and r.label in Z_OF and abs(r.mass - MASS[Z_OF[r.label]]) > 0.05})
        if bad:
            out.append(("error", f"fairchem-lammps finds elements from atom masses; these types do not carry their "
                                 f"element's mass: {', '.join(bad)} (no hydrogen-mass repartitioning)"))
    if pot.kind == "fairchem" and pot.extra.get("direct_forces"):
        out.append(("warning", f"{pot.name} predicts its forces directly: they are not the gradient of its energy, so "
                               "MD with it does not conserve energy (fairchem's conserving models do)"))
    if pot.restricted:
        out.append(("info", f"{pot.name}: {pot.licence}; accepted {pot.licence_accepted}"))
    return out


# Measured with LAMMPS 29 Aug 2024 (this PC's build; the cluster runs the same version) and Ti.rann on a perfect hcp
# crystal (a = 2.936 A), docs/upstream/lammps-rann: in a 4x4x4 cell 248 atoms sit at -4.93131 eV and 8 at -4.87658 or
# -4.81726; the total moves with the cell size (-4.92867, -4.93014, -4.93063 eV/atom at 4, 6, 8 cells, skin 1 A), the
# skin (-4.930627 at 0.3 or 1 A, -4.930710 at 2 A) and a rigid translation by (0.1, 0.2, 0.3) A (1.95 eV in 256
# atoms). Cause (PairRANN::screening): at the crystal's exact right angles the angle tests and the sign of the ellipse
# denominator Cd are rounded separately, so a neighbour can be dropped as fully screened; ranndip/ML-RANN (8e456cd,
# 2024-11-11) changes those lines. ML-RANN left LAMMPS with PR #5090 (July 2026).
RANN_WARNING = ("LAMMPS's bundled pair rann (every stable release to 22 Jul 2025, including 29 Aug 2024 here and on the "
                "cluster) drops neighbours at the exact right angles of a crystal by floating-point rounding: equivalent "
                "atoms of a perfect hcp Ti crystal differ by up to 0.11 eV, and the energy moves with the cell size "
                "(2e-3 eV/atom), the neighbour skin (1e-4 eV/atom) and even a rigid translation. The RANN developers' "
                "fork (github.com/ranndip/ML-RANN) changes this code; use a LAMMPS built with it for RANN results")


def check_build(pot, build, label: str = "this LAMMPS") -> list[tuple[str, str]]:
    """``build``: a ``remote.profile.LammpsInstall`` (``local_build()`` or a cluster profile's)."""
    out = []
    k = pot.kind_obj
    if pot.kind == "mace" and k.route_of(build) is None:
        out.append(("error", f"{label} has no MACE route: it needs pair_style mace (package ML-MACE, ACEsuit's LAMMPS "
                             "fork) or pair_style mliap unified (ML-IAP with PYTHON and KOKKOS). MACE runs locally "
                             "through ASE (core/potentials/ase_run), or on a cluster environment built with one of "
                             "them (molforge cluster env-build)"))
    for p in k.packages:
        if p not in build.packages:
            out.append(("error", f"{label} lacks the {p} package that {k.title} needs"))
    for cat, names in k.styles(pot).items():
        have = set(build.styles.get(cat, []))
        for n in names:
            if have and n not in have:
                out.append(("error", f"{label} has no {cat} style {n}"))
    return out


_LOCAL_BUILD = {}


def local_build():
    """This machine's LAMMPS as a ``LammpsInstall`` (its ``lmp -h``, parsed as for a cluster)."""
    from ... import tools
    from ...remote.detect import parse_lammps_help
    exe = tools.lammps().require()
    if exe not in _LOCAL_BUILD:
        r = tools.run([exe, "-h"], timeout=60)
        _LOCAL_BUILD[exe] = parse_lammps_help(r.stdout)
    return _LOCAL_BUILD[exe]


# GPU memory of a local MACE run, measured 2026-11-24 on this machine's RTX 4050 (6 GB) with MACE-MP-0b3 medium
# through ASE (MACECalculator, stress on): liquid water, 192 and 768 atoms (90.7 neighbours within r_max = 6 Å):
#   float64 single point: 2571.5 and 10052.9 MiB; float32 MD step: 1297.1 and 5041.8 MiB.
# Memory grows with the number of atom pairs within the cutoff ("edges"): 0.1432 MiB per edge (float64) and 0.0717
# (float32) over 77 and 49 MiB. Beyond the card's dedicated memory Windows spills into shared memory and a run slows
# about tenfold (768 atoms, float32: 6.7 s per MD step against 0.48 s at 192), so the warning sits below 6 GB.
MACE_GPU_MIB = 4500.0
MACE_MIB_PER_EDGE = {"float64": 0.1432, "float32": 0.0717}
MACE_BASE_MIB = {"float64": 77.0, "float32": 49.0}


def edges_within(system, cutoff: float) -> float:
    """The number of ordered atom pairs within ``cutoff``: counted for a molecule, from the number density for a
    periodic cell (the cell may be smaller than the cutoff)."""
    pos = np.asarray(system.positions, float)
    if system.cell is None:
        from scipy.spatial import cKDTree
        return 2.0 * len(cKDTree(pos).query_pairs(cutoff))
    rho = system.n_atoms / system.cell.volume
    return system.n_atoms * rho * 4.0 / 3.0 * np.pi * cutoff ** 3


def mace_memory_mib(system, pot, dtype: str = "float32") -> float:
    """The GPU memory a local MACE run of ``system`` needs (MiB), from the measured per-edge cost."""
    return MACE_BASE_MIB.get(dtype, 77.0) + MACE_MIB_PER_EDGE.get(dtype, 0.1432) * edges_within(system, pot.cutoff or 6.0)


# ------------------------------------------------------------------------------------------------- LAMMPS files
def write_lammps(system, pot, folder, data_name: str = "data.system", include_name: str = "potential.in",
                 build=None, build_label: str = "this LAMMPS", data_path=None, type_labels: bool = True) -> dict:
    """The data file, the potential include (``pair_style``/``pair_coeff``, ReaxFF's ``fix qeq/reaxff``) with a
    provenance header naming every file and its sha256, and the potential's files beside the include (a job folder
    and a cluster bundle are flat). Refuses a build without the kind's packages or styles. ``data_path``: write the
    data file there instead of into ``folder``. Returns the file paths and the header lines for an input script."""
    from ...io.lammps_data import write_data
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    errs = [m for s, m in check_system(system, pot) if s == "error"]
    if build is not None:
        errs += [m for s, m in check_build(pot, build, build_label) if s == "error"]
    if errs:
        raise ForceFieldError("; ".join(errs))
    if pot.kind != "fairchem":            # a fairchem checkpoint (GBs) stays in the library; jobs read one copy per
        for name in pot.files.values():   # cluster (fc_chain.cluster_checkpoint, ADR-0050)
            shutil.copy2(pot.folder / name, folder / name)
    type_elements = [r.label for r in system.types["atom"]]

    def path_of(role):
        return pot.files[role]
    c = conventions_for(pot)
    lines = [f"# Potential: {pot.name} ({pot.kind_obj.title}), sha256 {pot.sha256}",
             f"# Source: {pot.source}", f"# Citation: {pot.citation or 'not stated'}",
             f"# Licence: {pot.licence}" + (f" (accepted {pot.licence_accepted})" if pot.licence_accepted else ""),
             *[f"# File: {n} sha256 {pot.file_sha256.get(r, '?')}" for r, n in pot.files.items()],
             f"# Types: {' '.join(f'{i + 1}={e}' for i, e in enumerate(type_elements))}; written by MolForge",
             *(pot.kind_obj.pair_lines_for(pot, type_elements, path_of, pot.kind_obj.route_of(build) or "mliap")
               if pot.kind == "mace" and build is not None else pot.kind_obj.pair_lines(pot, type_elements, path_of))]
    (folder / include_name).write_text("\n".join(lines) + "\n", encoding="utf-8")
    data = Path(data_path) if data_path else folder / data_name
    write_data(system, data, c.atom_style, type_labels=type_labels)   # KOKKOS refuses type labels (see jobs.stage)
    header = [f"units           {c.units}", f"atom_style      {c.atom_style}", "boundary        p p p",
              f"read_data       {data.name}", f"include         {include_name}",
              "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes"]
    return {"data": data, "include": folder / include_name,
            "files": [folder / n for n in pot.files.values()], "header": header}


def include_files(include) -> list[Path]:
    """The potential files a MolForge potential include names (its ``# File:`` lines), beside it."""
    include = Path(include)
    try:
        lines = include.read_text(encoding="utf-8").splitlines()[:30]
    except OSError:
        return []
    if not lines or not lines[0].startswith("# Potential:"):
        return []
    return [include.parent / ln.split()[2] for ln in lines if ln.startswith("# File: ")]


def with_include_files(files: dict) -> dict:
    """``files`` (name -> path) plus the potential files every MolForge potential include among them names, so a job
    folder or a bundle carries its ffield or model beside the include. A file already given keeps its entry; a missing
    one (a fairchem checkpoint kept in the library) is left out."""
    out = dict(files)
    for p in list(files.values()):
        for f in include_files(p) if str(p).endswith(".potential.in") else []:
            if f.name not in out and f.exists():
                out[f.name] = f
    return out


def is_potential_system(system) -> bool:
    return ((system.meta or {}).get("forcefield") or {}).get("plugin") == "potential"
