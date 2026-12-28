"""AMBER-IFF silica (ADR-0030 ⚑ a, user 2026-11-30): INTERFACE FF's silica in a GAFF2 box.

**Why this form.** A GAFF2 box scales its 1-4 pairs by 0.5 (LJ) and 5/6 (Coulomb), which LAMMPS's ``special_bonds``
applies to every molecule. IFF's CHARMM and CVFF silica include the 1-4 pairs fully. ``bond_style special`` could
restore them, but it refuses any long-range Coulomb solver (LAMMPS manual 5.25.4; our build:
"Bond style special is not compatible with long range Coulombic interactions"), and the silica needs PPPM. So this
plugin is IFF's own AMBER version of silica, which Emami et al. define in their Supporting Information, §S3.3:

    "Full inclusion of attractive nonbond interactions between 1,4 bonded atoms in most force fields (CHARMM, CVFF,
    PCFF, COMPASS) requires a 4% increase in r0,ij. Partial inclusion of attractive nonbond interactions between 1,4
    bonded atoms (50% of Lennard-Jones interactions and 5/6 of Coulomb interactions in AMBER) requires only a 2.5%
    increase, and 12-6 LJ parameters identical to these in CVFF and CHARMM can then be used."

with the Si-O r0 given there as 1.68 Å (CHARMM, CVFF, PCFF, COMPASS) and 1.65 Å (AMBER).

**What is taken from where:**

- **types and charges:** the IFF model file (.car), as its authors assigned them. They equal the CHARMM .psf's for
  the same model (checked 2026-11-30, silica_Q3_4_7OH_0pct_ion).
- **LJ 12-6, bonds, angles:** ``charmm27_interface_v1_5.prm`` (INTERFACE FF 1.5).
  - CHARMM's ε and R_min/2 become ε and σ = 2·(R_min/2)/2^(1/6).
  - CHARMM's combination rule (R_min,ij = R_min/2_i + R_min/2_j, ε_ij = √(ε_i ε_j)) is Lorentz-Berthelot, GAFF2's
    rule.
  - The torsions and impropers of the silica types are all zero in the file, so none are written.
- **The Si-O r0:** 1.65 Å, the AMBER value, in place of the file's 1.68 Å. Every other term is the file's. The main
  article confirms it (§3.2): "Silica parameters for CHARMM and AMBER are identical except for the Si−O equilibrium
  bond length r0,ij (1.68 Å for CHARMM and 1.65 Å for AMBER)". Table 4 gives the same bonded terms as the file
  (Si-O 285, O-H 495 / 0.945 Å; O-Si-O 100 / 109.5°, Si-O-Si 100 / 149.0°, Si-O-H 50 / 115.0°).
- **The LJ σ:** IFF's 12-6 σ is the distance of the minimum (Table 3: Si 4.15, O 3.47, H 1.085 Å, which is twice the
  file's R_min/2 for every type), so LAMMPS's σ is R_min / 2^(1/6).
- **The masses:** the PCFF-IFF file's, as for PCFF-IFF models.

**Scope:** silica's four un-ionised types only: SC4, OC23, OC24, HOY. Other IFF minerals have their own AMBER
conditions in their own papers, which MolForge has not read, so they are refused.

**Acceptance (user, 2026-11-30):** used only if it reproduces an IFF fitting target. The target is the heat of
immersion in water of the Q3 surface with 4.7 SiOH per nm² at 0 % ionisation: 160 ± 5 mJ/m² at 300 K by calorimetry,
which the paper reproduces with TIP3P as 160 ± 2 mJ/m² (main article §4.1; SI §S5, §S9.4). The band is the paper's
±5 % (SI §S3.7). The check is ``scripts/iff_immersion_check.py``; its result is in
ADR-0030.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np

from .base import Combination, ForceFieldError, ForceFieldPlugin, Source
from .pcff import IFF_TERMS

PRM_NAME = "charmm27_interface_v1_5.prm"
PRM_SHA256 = "f327117faad8e14e8958187ae0b5a5acf94e97612fcae83ca0db7a31a4bf674b"
PRM_MEMBER = "INTERFACE_FF_1_5/FORCE_FIELDS/" + PRM_NAME
SILICA_TYPES = ("SC4", "OC23", "OC24", "HOY")
AMBER_R0_SIO = 1.65                    # Å, Emami et al. 2014 SI §S3.3 (AMBER); the CHARMM file gives 1.68

CITATION = ("Emami, Puddu, Berry, Varshney, Patwardhan, Perry, Heinz, Chem. Mater. 2014, 26, 2647-2658, "
            "doi:10.1021/cm500365c (silica force field and surface model database; AMBER: §3.2, Table 4, SI §S3.3)")
STATEMENT = ("Emami et al. 2014, SI §S3.3: with AMBER's 1-4 scaling (50 % LJ, 5/6 Coulomb) the Si-O r0 is 1.65 Å "
             "instead of 1.68 Å, 'and 12-6 LJ parameters identical to these in CVFF and CHARMM can then be used'; "
             "INTERFACE FF 1.5 documentation §2.1: silica 'can also be implemented in other force fields such as "
             "AMBER'")
CROSS = ("arithmetic (Lorentz-Berthelot) mixing of the 12-6 terms, both force fields' rule; AMBER 1-4 scaling in the "
         "whole box, the silica's own pairs included, as the AMBER version of IFF silica is defined")
CONDITIONS = ("silica types only (SC4, OC23, OC24, HOY: un-ionised silica); Si-O r0 1.65 Å; accepted on the heat of "
              "immersion check (ADR-0030)")
# the settings IFF's silica was validated with: "a cutoff for van-der-Waals interactions at 1.2 nm, Ewald or PPPM
# summation of Coulomb interactions with high accuracy of 10-6" (SI §S9.2; §S9.4 the same for the heat of immersion);
# 1e-5 here, checked by the heat of immersion (ADR-0030)
NONBONDED = {"cutoff": 12.0, "kspace": "pppm 1.0e-5",
             "source": "IFF silica's validation used a 12 Å LJ cutoff and PPPM (Emami et al. 2014 SI §S9.2, §S9.4)"}
TIP3P_NOTE = ("TIP3P with the AMBER version of IFF silica: Emami et al. 2014 SI §S9.4 compute the heat of immersion "
              "with TIP3P, flexible SPC and PCFF water, which agree within ±5 mJ/m²")


def _verify_silica(members) -> list[str]:
    out = []
    for pid, m in members:
        if pid != "amber_iff":
            continue
        bad = sorted(set(str(t) for t in m.atoms["gaff_type"]) - set(SILICA_TYPES))
        if bad:
            out.append(f"{m.name}: AMBER-IFF covers silica only ({', '.join(SILICA_TYPES)}), not {', '.join(bad)}")
    return out


def parse_prm(path: Path, types=SILICA_TYPES) -> dict:
    """The silica terms of a CHARMM .prm: {"bonds": {(a, b): (K, r0, line)}, "angles": {(a, b, c): (K, θ0, line)},
    "lj": {t: (ε, R_min/2, line)}, "torsions": [(a, b, c, d, K, line)], "impropers": [...]} (only rows whose named
    types are all in ``types``; ``X`` matches any)."""
    want = set(types)
    out = {"bonds": {}, "angles": {}, "lj": {}, "torsions": [], "impropers": []}
    section = None
    heads = {"BONDS": "bonds", "ANGLES": "angles", "DIHEDRALS": "torsions", "IMPROPER": "impropers",
             "NONBONDED": "lj", "NBFIX": None, "HBOND": None, "END": None, "CMAP": None}
    for n, raw in enumerate(path.read_text(encoding="latin-1").splitlines(), 1):
        line = raw.split("!")[0].strip()
        if not line:
            continue
        w = line.split()
        if w[0] in heads:
            section = heads[w[0]]
            continue
        if section is None or line.startswith(("cutnb", "-")):
            continue
        try:
            if section == "bonds" and len(w) >= 4 and {w[0], w[1]} <= want:
                out["bonds"][tuple(sorted(w[:2]))] = (float(w[2]), float(w[3]), n)
            elif section == "angles" and len(w) >= 5 and {w[0], w[1], w[2]} <= want:
                key = (w[0], w[1], w[2]) if w[0] <= w[2] else (w[2], w[1], w[0])
                out["angles"][key] = (float(w[3]), float(w[4]), n)
            elif section in ("torsions", "impropers") and len(w) >= 5 and set(w[:4]) - {"X"} <= want:
                out[section].append((*w[:4], float(w[4]), n))
            elif section == "lj" and len(w) >= 4 and w[0] in want:
                out["lj"][w[0]] = (-float(w[2]), float(w[3]), n)
        except ValueError:
            continue
    return out


def silanol_density(s) -> dict:
    """Silanol groups (O bonded to H, on silica) per nm² of one face, the in-plane cell area being one face (a slab
    has two)."""
    t = [str(x) for x in s.atoms["gaff_type"]]
    el = np.asarray(s.atoms["element"])
    nb = s.neighbors()
    n = sum(1 for i, x in enumerate(t) if x.upper() == "OC24" and any(el[j] == 1 for j in nb[i]))
    m = np.asarray(s.cell.matrix, float)
    area = float(np.linalg.norm(np.cross(m[0], m[1]))) / 100.0          # nm²
    return {"silanols": n, "faces": 2, "area_nm2": area, "per_nm2": n / (2 * area)}


class AmberIff(ForceFieldPlugin):
    """IFF silica in GAFF2's (AMBER's) form, for boxes with GAFF2 molecules or TIP3P water (module docstring)."""
    id = "amber_iff"
    name = "AMBER-IFF (silica)"
    version = "INTERFACE FF 1.5 (charmm27_interface_v1_5.prm) with the AMBER Si-O r0 of Emami et al. 2014"
    family = "iff"
    citation = CITATION
    combines_with = (Combination("gaff2", "amber_iff", STATEMENT, CROSS, CONDITIONS, main="gaff2",
                                 verify=_verify_silica),
                     Combination("amber_iff", "tip3p", TIP3P_NOTE, CROSS, CONDITIONS, main="amber_iff",
                                 verify=_verify_silica))

    licence = IFF_TERMS
    def conventions(self):
        from .amber_family import AMBER_CONVENTIONS
        return AMBER_CONVENTIONS

    def folder(self) -> Path:
        from .pcff import IFF_DIR, data_dir
        return data_dir() / IFF_DIR

    def prm_file(self) -> Path:
        return self.folder() / PRM_NAME

    def sources(self) -> list[Source]:
        from .pcff import IFF_SHA256, IFF_TERMS, IFF_URL
        return [Source("interface_ff_1_5.zip", url=IFF_URL, sha256=IFF_SHA256, bundled=False, licence=IFF_TERMS)]

    def charge_methods(self) -> dict[str, str]:
        return {"model": "the charges of the IFF model file (.car), as its authors assigned them"}

    def type(self, system, **options):
        raise NotImplementedError("AMBER-IFF builds silica from IFF's model database: use load_model()")

    def install(self, dest=None, accept: bool = False, archive=None) -> Path:
        """Extract ``charmm27_interface_v1_5.prm`` from INTERFACE FF 1.5's archive (``archive``, or the one
        PCFF-IFF's install downloaded into ``tools/_downloads``) after the user has accepted IFF's terms;
        sha256-checked."""
        import io
        import zipfile

        from ... import tools
        from .pcff import IFF_DIR, IFF_SHA256, IFF_TERMS, data_dir
        if not accept:
            raise ForceFieldError(f"INTERFACE FF is used on request: read its terms and accept them first. "
                                  f"Terms: {IFF_TERMS}")
        arc = Path(archive) if archive else tools.tools_dir() / "_downloads" / "iff_1_5" / "interface_ff_1_5.zip"
        if not arc.is_file():
            raise ForceFieldError(f"{arc} not found: install PCFF-IFF first (it downloads INTERFACE FF 1.5), or "
                                  "give the archive")
        raw = arc.read_bytes()
        if hashlib.sha256(raw).hexdigest() != IFF_SHA256:
            raise ForceFieldError(f"{arc.name} is not the pinned INTERFACE FF 1.5 archive")
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            prm = z.read(PRM_MEMBER)
        if hashlib.sha256(prm).hexdigest() != PRM_SHA256:
            raise ForceFieldError(f"{PRM_NAME} in the archive has an unexpected sha256")
        d = (Path(dest) if dest else data_dir()) / IFF_DIR
        d.mkdir(parents=True, exist_ok=True)
        (d / PRM_NAME).write_bytes(prm)
        return d / PRM_NAME

    def parameters(self) -> dict:
        p = self.prm_file()
        if not p.is_file():
            raise ForceFieldError(f"{PRM_NAME} is not installed: plugins.get('amber_iff').install(accept=True)")
        if hashlib.sha256(p.read_bytes()).hexdigest() != PRM_SHA256:
            raise ForceFieldError(f"{p} is not the pinned {PRM_NAME}")
        return parse_prm(p)

    def load_model(self, model: str, reps=(1, 1, 1)):
        """An IFF silica model (``FOLDER/name`` or a .car path) with its authors' types and charges and the AMBER-IFF
        parameters. Returns PCFF-IFF's ``TypingResult`` with its system replaced."""
        from ...model.system import Provenance, TypeRow, TypeTable
        from ..gaff import STYLES
        from . import get
        prm = self.parameters()
        res = get("pcff_iff").load_model(model, reps)               # the .car, its charges, masses and topology
        s = res.system
        t = [str(x).upper() for x in s.atoms["gaff_type"]]
        bad = sorted(set(t) - set(SILICA_TYPES))
        if bad:
            raise ForceFieldError(f"{s.name}: AMBER-IFF covers un-ionised silica only ({', '.join(SILICA_TYPES)}); "
                                  f"this model has {', '.join(bad)}")
        sha = hashlib.sha256(self.prm_file().read_bytes()).hexdigest()

        def prov(line, note=None):
            return Provenance(f"{PRM_NAME} (INTERFACE FF 1.5)", line, sha, CITATION, False, note)
        mass = {r.label.upper(): r.mass for r in s.types["atom"]}
        atom_rows = []
        for x in SILICA_TYPES:
            if x not in t:
                continue
            if x not in prm["lj"]:
                raise ForceFieldError(f"{PRM_NAME} has no LJ term for {x}")
            eps, rmin2, n = prm["lj"][x]
            atom_rows.append(TypeRow(x, (eps, 2 * rmin2 / 2 ** (1 / 6)), "lj", mass[x],
                                     prov(n, f"CHARMM ε {eps}, R_min/2 {rmin2} Å → σ")))
        atoms = TypeTable(atom_rows)
        s.set_column("gaff_type", np.array(t, dtype=object))
        s.set_column("type", np.array([atoms.index(x) for x in t], np.int32))

        bonds = TypeTable()
        bt = []
        for i, j in s.topology["bonds"]["atoms"]:
            key = tuple(sorted((t[i], t[j])))
            if key not in prm["bonds"]:
                raise ForceFieldError(f"{PRM_NAME} has no bond {key[0]}-{key[1]}")
            k, r0, n = prm["bonds"][key]
            note = None
            if "SC4" in key:
                note = f"r0 {AMBER_R0_SIO} Å, the AMBER value of Emami et al. 2014 SI §S3.3 (the file's {r0} Å)"
                r0 = AMBER_R0_SIO
            bt.append(bonds.get_or_add(TypeRow("-".join(key), (k, r0), "harmonic", provenance=prov(n, note))))
        s.topology["bonds"]["type"] = np.array(bt, np.int32)

        s.perceive_topology()                                          # angles; dihedrals dropped below
        angles = TypeTable()
        at = []
        for i, j, k_ in s.topology["angles"]["atoms"]:
            key = (t[i], t[j], t[k_]) if t[i] <= t[k_] else (t[k_], t[j], t[i])
            if key not in prm["angles"]:
                raise ForceFieldError(f"{PRM_NAME} has no angle {'-'.join(key)}")
            kk, th, n = prm["angles"][key]
            at.append(angles.get_or_add(TypeRow("-".join(key), (kk, th), "harmonic", provenance=prov(n))))
        s.topology["angles"]["type"] = np.array(at, np.int32)
        nonzero = [r for r in prm["torsions"] + prm["impropers"] if abs(r[4]) > 0]
        if nonzero:
            raise ForceFieldError(f"{PRM_NAME} has non-zero silica torsions {nonzero[:3]}: not handled")
        s._set_topo("dihedrals", [])
        s.set_impropers([])
        s.types = {"atom": atoms, "bond": bonds, "angle": angles, "dihedral": TypeTable(), "improper": TypeTable()}
        s.meta.update({
            "styles": dict(STYLES),
            "styles_source": "GAFF2's (AMBER's) styles; IFF silica in its AMBER form (ff/plugins/amber_iff.py)",
            "forcefield": {"name": self.name, "plugin": self.id, "file": f"{PRM_NAME} sha256 {sha[:16]}...",
                           "citation": CITATION, "amber_condition": STATEMENT},
            "silanols": silanol_density(s),
            "nonbonded": dict(NONBONDED),
        })
        s.meta.pop("forcefields", None)
        res.system = s
        return res


def describe_silanols(s) -> str:
    d = (s.meta or {}).get("silanols") or silanol_density(s)
    return f"{d['per_nm2']:.2f} SiOH per nm² ({d['silanols']} silanols on {d['faces']} × {d['area_nm2']:.2f} nm²)"


