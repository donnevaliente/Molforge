"""Non-bonded settings: cutoff scheme, mixing rule and long-range dispersion (Phase 1.5 decision).

Policy (user decision, 2026-11-15)
* **Homogeneous bulk** systems get the analytic long-range dispersion (tail) correction to energy
  and pressure by default: ``pair_style lj/cut/coul/long 10.0`` + ``pair_modify mix arithmetic tail yes``.
  This is AMBER's own treatment: a hard LJ cutoff plus a continuum correction for energy and
  pressure (``vdwmeth = 1``, the default in the Amber Reference Manual's ``&ewald`` namelist).
* **Slabs, vacuum gaps, interfaces and non-periodic cells** have no uniform density beyond the
  cutoff, so the tail correction is wrong there. ``auto`` turns it **off with a warning**;
  ``pppm/disp`` (Ewald-summed dispersion, ``lj/long/coul/long``) is offered for such systems.
* The switched ``lj/charmm/coul/long 9 10`` style (moltemplate's GAFF convention, Phase 1 default)
  stays selectable. LAMMPS **cannot** apply a tail correction to it ("None of the lj/charmm ... pair
  styles support the pair_modify tail option", docs.lammps.org/pair_charmm.html; verified: etail = 0).
* GAFF/AMBER use Lorentz-Berthelot combining rules = LAMMPS ``pair_modify mix arithmetic`` in every mode; the mixing
  rule is the force field's (ADR-0022 §2: OPLS-AA geometric), taken from the plugin of the box's molecules.

Liquid-liquid interfaces cannot be detected from geometry (both sides are dense); ``auto`` treats them
as bulk. The user overrides with an explicit mode.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

import numpy as np

AMBER_VDWMETH = ("Amber Reference Manual, &ewald namelist: vdwmeth = 1 (default) applies a continuum model "
                 "correction for energy and pressure beyond the LJ cutoff")
LAMMPS_CHARMM_NOTAIL = "docs.lammps.org/pair_charmm.html: lj/charmm styles do not support pair_modify tail"

CUTOFF = 10.0     # Å; LJ and real-space Coulomb
# pppm/disp's dispersion accuracies (real units: kcal/mol/Å), as docs.lammps.org/Howto_dispersion.html suggests:
# "For real units, 0.0001 and 0.002 seem to provide reasonable accurate and efficient computations for the real-space
# and kspace accuracies." kspace_modify disp/auto yes is "not recommended" there; on the ethanol slab (2026-12-06)
# it chose a 2 x 2 x 2 dispersion grid for a 37 x 37 x 220 A box, the slab lost its long-range cohesion (bulk density
# 0.732 against 0.780 g/cm3) and gamma came out low.
PPPM_DISP_MODIFY = "force/disp/real 0.0001 force/disp/kspace 0.002"

MODES = {
    # key: (label, pair_style, pair_modify, kspace_style, kspace_modify or None)
    "tail": ("Hard cutoff + tail correction (bulk; AMBER vdwmeth=1)",
             f"lj/cut/coul/long {CUTOFF}", "mix arithmetic tail yes", "pppm 1.0e-4", None),
    "cut": ("Hard cutoff, no tail correction",
            f"lj/cut/coul/long {CUTOFF}", "mix arithmetic", "pppm 1.0e-4", None),
    "pppm/disp": ("Ewald-summed dispersion (pppm/disp; slabs, interfaces)",
                  f"lj/long/coul/long long long {CUTOFF}", "mix arithmetic", "pppm/disp 1.0e-4", PPPM_DISP_MODIFY),
    "switched": ("Switched LJ 9-10 Å (moltemplate GAFF convention; tail impossible)",
                 "lj/charmm/coul/long 9.0 10.0", "mix arithmetic", "pppm 1.0e-4", None),
}
MODE_KEYS = ("auto", *MODES)


@dataclass
class Geometry:
    kind: str                       # "bulk" | "slab" | "nonperiodic" | "vacuum"
    reason: str
    gaps: dict = field(default_factory=dict)   # axis -> largest empty width (Å)

    @property
    def homogeneous(self) -> bool:
        return self.kind == "bulk"


def classify_geometry(system, bin_width: float = 1.0, gap_min: float = 4.0) -> Geometry:
    """Decide whether ``system`` is homogeneous bulk.

    Non-bulk when: there is no cell; any direction is non-periodic; or along any cell axis the
    atom-density profile (``bin_width`` Å bins, periodic) has a contiguous empty run of at least
    ``gap_min`` Å (a vacuum gap, i.e. a slab or a droplet). A dense liquid's bins of 1 Å always hold
    atoms, so the test is robust for small molecules and polymers alike.
    """
    cell = getattr(system, "cell", None)
    if cell is None or system.n_atoms == 0:
        return Geometry("vacuum", "no periodic cell")
    if (getattr(system, "meta", None) or {}).get("interface"):
        # a periodic sandwich (build/interface.py) is dense everywhere once equilibrated, so the profile test below
        # would call it bulk; its density is not uniform beyond the cutoff (ADR-0030)
        return Geometry("interface", "a slab with a layer against it (the box's interface record)")
    if not all(cell.pbc):
        axes = "".join("xyz"[i] for i, p in enumerate(cell.pbc) if not p)
        return Geometry("nonperiodic", f"non-periodic along {axes}")
    frac = cell.to_fractional(system.positions) % 1.0
    lengths = np.linalg.norm(cell.matrix, axis=1)
    gaps = {}
    for ax in range(3):
        nb = max(4, int(round(lengths[ax] / bin_width)))
        counts, _ = np.histogram(frac[:, ax], bins=nb, range=(0.0, 1.0))
        gaps["xyz"[ax]] = _longest_empty_run(counts == 0) * lengths[ax] / nb
    worst = max(gaps, key=gaps.get)
    if gaps[worst] >= gap_min:
        return Geometry("slab", f"empty region {gaps[worst]:.1f} Å wide along {worst} (vacuum gap or slab)", gaps)
    return Geometry("bulk", "periodic in x, y, z with no empty region >= "
                            f"{gap_min:g} Å in the density profile", gaps)


def _longest_empty_run(empty: np.ndarray) -> int:
    if empty.all():
        return len(empty)
    e = np.concatenate([empty, empty])        # periodic wrap-around
    best = run = 0
    for v in e:
        run = run + 1 if v else 0
        best = max(best, run)
    return min(best, len(empty))


@dataclass
class NonbondedChoice:
    mode: str                       # resolved mode key in MODES
    requested: str                  # what the user asked for ("auto" or a mode)
    geometry: Geometry
    warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    mix: str = "arithmetic"          # the force field's mixing rule (ADR-0022 §2): GAFF arithmetic, OPLS-AA geometric
    pair: str = "lj/cut/coul/long"   # the force field's LJ form: class II's 9-6 is lj/class2/coul/long
    potential: bool = False          # an ML or many-body potential: its include sets everything (ADR-0022 step 5)
    cutoff: float = CUTOFF           # Å; a force field's validated cutoff when the box records one (``meta["nonbonded"]``)
    kspace: str | None = None        # a recorded k-space accuracy, e.g. "pppm 1.0e-5"
    uncharged: bool = False          # every charge is zero: no Coulomb, so no k-space (LAMMPS's PPPM refuses the box)

    @property
    def lines(self) -> dict[str, str]:
        if self.potential:
            return {}
        _, ps, pm, ks, km = MODES[self.mode]
        pm = pm.replace("mix arithmetic", f"mix {self.mix}")
        ps = ps.replace("lj/cut/coul/long", self.pair)
        if self.cutoff != CUTOFF and self.mode != "switched":       # default boxes keep their text byte for byte
            ps = ps.replace(f"{CUTOFF}", f"{self.cutoff!r}")
        if self.kspace and self.mode != "pppm/disp":
            ks = self.kspace
        if self.uncharged:
            if self.mode == "pppm/disp":           # Ewald dispersion stays; its Coulomb part is switched off
                ps = ps.replace("lj/long/coul/long long long", "lj/long/coul/long long off")
            else:
                ps = (ps.replace("lj/charmm/coul/long", "lj/charmm/coul/charmm")
                      .replace("/coul/long", ""))
                ks, km = "none", None
        d = {"pair_style": ps, "pair_modify": pm, "kspace_style": ks}
        if km:
            d["kspace_modify"] = km
        return d

    def as_dict(self) -> dict:
        return {"mode": self.mode, "requested": self.requested, "geometry": self.geometry.kind,
                "geometry_reason": self.geometry.reason, **self.lines, "warnings": self.warnings}


def narrow_cell(system, cutoff: float = CUTOFF) -> str | None:
    """A warning when a periodic box of bonded molecules is narrower than twice the pair cutoff, else None.

    LAMMPS weights or excludes special pairs (bonded neighbours, 1-3, 1-4) by atom ID, so it applies the same rule to
    the *periodic images* of those neighbours. In a narrow cell those images fall within the cutoff and are real
    intermolecular neighbours, so their interactions are wrongly dropped or scaled. A urea unit cell (c = 4.69 Å,
    12 Å cutoff) loses 5.3 kcal/mol per molecule this way (ADR-0048). The fix is a supercell."""
    cell = getattr(system, "cell", None)
    if cell is None or not len(system.topology["bonds"]["atoms"]):
        return None
    from ..model.system import perpendicular_widths
    w = perpendicular_widths(cell)
    narrow = [k for k in range(3) if w[k] < 2.0 * cutoff - 1e-6]
    if not narrow:
        return None
    reps = [max(1, math.ceil(2.0 * cutoff / w[k] - 1e-9)) if k in narrow else 1 for k in range(3)]
    across = ", ".join(f"{'abc'[k]} {w[k]:.2f} Å" for k in narrow)
    return (f"the box is narrower than twice the {cutoff:g} Å cutoff ({across} across): LAMMPS then treats periodic "
            "images of an atom's bonded neighbours as bonded and drops real intermolecular interactions, so energies, "
            f"pressure and density are wrong. Use a supercell of at least {reps[0]} × {reps[1]} × {reps[2]}")


def choose(system, mode: str = "auto") -> NonbondedChoice:
    if mode not in MODE_KEYS:
        raise ValueError(f"unknown dispersion mode {mode!r}; choose from {MODE_KEYS}")
    from .plugins import conventions_of  # the mixing rule and LJ form are the force field's, not the mode's
    from .plugins.mlip import is_potential_system
    geo = classify_geometry(system)
    if is_potential_system(system):          # no cutoff, mixing, tail or kspace choice: the potential's own
        c = NonbondedChoice("cut", mode, geo, potential=True)
        c.notes.append("an ML or many-body potential: its own pair style and cutoff; no tail correction or kspace")
        return c
    conv = conventions_of(system)
    if conv.pair_style_name() == "lj/class2/coul/long" and mode in ("pppm/disp", "switched"):
        raise ValueError(f"the {MODES[mode][0]} mode has no class II (9-6 LJ) form; use 'tail' or 'cut' with "
                         "lj/class2/coul/long")
    if mode == "auto" and ((getattr(system, "meta", None) or {}).get("dilute_melt")):
        # a melt packed below its density because its chains are long (copolymer builder, ADR-0041): the empty
        # space is compressed away by NPT, so it is bulk
        c = NonbondedChoice("tail", mode, geo)
        c.notes.append("long-range dispersion: tail correction ON (a polymer melt packed dilute because its chains "
                       f"are long; NPT compresses it to bulk). Source: {AMBER_VDWMETH}")
    else:
        c = _choose(system, mode, geo)
    c.mix = conv.mix
    c.pair = conv.pair_style_name()
    rec = (getattr(system, "meta", None) or {}).get("nonbonded") or {}
    if rec.get("cutoff"):
        c.cutoff = float(rec["cutoff"])
        c.kspace = rec.get("kspace")
        c.notes.append(f"cutoff {c.cutoff:g} Å{', ' + c.kspace if c.kspace else ''}: {rec.get('source', '')}")
    q = (getattr(system, "atoms", None) or {}).get("charge")
    if q is not None and len(q) and not np.any(np.abs(np.asarray(q, float)) > 0.0):
        c.uncharged = True
        c.notes.append("every charge is zero: no Coulomb interaction, so no k-space solver "
                       f"(pair style {c.lines['pair_style']})")
    w = narrow_cell(system, c.cutoff)
    if w:
        c.warnings.append(w)
    return c


def _choose(system, mode: str, geo: Geometry) -> NonbondedChoice:
    if mode == "auto":
        if geo.homogeneous:
            c = NonbondedChoice("tail", mode, geo)
            c.notes.append(f"long-range dispersion: tail correction ON (homogeneous bulk: {geo.reason}). "
                           f"Source: {AMBER_VDWMETH}")
        else:
            c = NonbondedChoice("cut", mode, geo)
            c.warnings.append(f"long-range dispersion: tail correction turned OFF automatically because the system "
                              f"is not homogeneous bulk ({geo.reason}). Consider 'pppm/disp' for slabs and interfaces.")
        return c
    c = NonbondedChoice(mode, mode, geo)
    if mode == "tail" and not geo.homogeneous:
        c.warnings.append(f"tail correction requested for a non-bulk system ({geo.reason}); it assumes uniform density "
                          "beyond the cutoff and will bias energy and pressure")
    if mode == "switched":
        c.notes.append(f"switched LJ: no long-range dispersion correction is possible ({LAMMPS_CHARMM_NOTAIL})")
    if mode == "cut" and geo.homogeneous:
        c.notes.append("tail correction off by user choice for a bulk system: expect a lower density (~1-2 %)")
    return c


def apply_to_styles(styles: list[str], choice: NonbondedChoice) -> list[str]:
    """Replace the pair/kspace lines of a ``style_block`` list with the chosen scheme (one line per command)."""
    repl = choice.lines
    out, done = [], set()
    for ln in styles:
        key = ln.split()[0]
        if key in ("pair_style", "pair_modify", "kspace_style", "kspace_modify"):
            if key in repl and key not in done:
                out.append(f"{key:<15} {repl[key]}")
                done.add(key)
            continue
        out.append(ln)
    for key in ("pair_style", "pair_modify", "kspace_style", "kspace_modify"):
        if key in repl and key not in done:
            idx = _insert_at(out, key)
            out.insert(idx, f"{key:<15} {repl[key]}")
            done.add(key)
    return out


_ORDER = ("units", "atom_style", "bond_style", "angle_style", "dihedral_style", "improper_style",
          "pair_style", "pair_modify", "special_bonds", "kspace_style", "kspace_modify")


def _insert_at(lines: list[str], key: str) -> int:
    rank = _ORDER.index(key)
    for i, ln in enumerate(lines):
        k = ln.split()[0]
        if k in _ORDER and _ORDER.index(k) > rank:
            return i
    return len(lines)


# --------------------------------------------------------------------------- run provenance
_PM_KEYS = ("mix", "shift", "tail", "table", "table/disp", "tabinner", "tabinner/disp", "compute")


def parse_script(text: str) -> dict:
    """Non-bonded settings exactly as LAMMPS will read them from an input script (hand edits included).

    Semantics follow LAMMPS: ``pair_style``/``kspace_style``/``special_bonds`` take their last
    occurrence; ``pair_modify`` options **accumulate** (each command sets only the keywords it names)
    and are reset when ``pair_style`` is issued again. Used for per-run provenance and validation.
    """
    found: dict[str, str] = {}
    pm: dict[str, str] = {}
    for raw in text.splitlines():
        s = raw.split("#", 1)[0].strip()
        if not s:
            continue
        w = s.split()
        if w[0] == "pair_style":
            pm = {}
        if w[0] == "pair_modify":
            k = 1
            while k < len(w):
                if w[k] in _PM_KEYS and k + 1 < len(w):
                    pm[w[k]] = w[k + 1]
                    k += 2
                elif w[k] == "pair" and k + 1 < len(w):      # hybrid sub-style selector: not tracked
                    k += 2
                else:
                    k += 1
            found["pair_modify"] = " ".join(f"{a} {b}" for a, b in pm.items())
        elif w[0] in ("pair_style", "kspace_style", "kspace_modify", "special_bonds"):
            found[w[0]] = " ".join(w[1:])
    ps = found.get("pair_style", "")
    nums = [float(x) for x in ps.split()[1:] if re.fullmatch(r"[-+]?\d+(\.\d*)?([eE][-+]?\d+)?", x)]
    style = ps.split()[0] if ps else ""
    tail_on = pm.get("tail") == "yes"
    tail_effective = tail_on and not style.startswith("lj/charmm")
    return {"pair_style": ps, "pair_style_name": style, "cutoff": nums[-1] if nums else None,
            "inner_cutoff": nums[0] if style.startswith("lj/charmm") and len(nums) >= 2 else None,
            "mixing": pm.get("mix", "geometric (LAMMPS default)"),
            "tail": "yes" if tail_effective else ("ignored (lj/charmm)" if tail_on else "no"),
            "shift": pm.get("shift", "no"),
            "pair_modify": found.get("pair_modify", ""),
            "kspace": found.get("kspace_style"), "kspace_modify": found.get("kspace_modify"),
            "special_bonds": found.get("special_bonds")}


def lint_script(text: str, conventions=None, ff_name: str = "") -> list[tuple[str, str]]:
    """Static non-bonded validation rules, as ``(severity, message)``; run before every dry run. With the force
    field's ``conventions`` (ADR-0022 §2), styles that differ from them are also reported, naming the line."""
    d = parse_script(text)
    out: list[tuple[str, str]] = []
    if d["shift"] == "yes" and d["tail"] == "yes":
        out.append(("error", "pair_modify shift yes together with tail yes: the tail correction assumes the "
                             "unshifted LJ potential beyond the cutoff, so energy and pressure would be corrected "
                             "inconsistently. Use one or the other (MolForge bulk default: tail yes, shift no)."))
    if d["tail"] == "ignored (lj/charmm)":
        out.append(("warning", f"pair_modify tail yes has no effect with {d['pair_style_name']} ({LAMMPS_CHARMM_NOTAIL})"))
    if conventions is None:
        if d["pair_style"] and d["mixing"] != "arithmetic" and "lj" in d["pair_style_name"]:
            out.append(("warning", f"mixing rule is {d['mixing']}; GAFF/AMBER use Lorentz-Berthelot (pair_modify mix "
                                   "arithmetic)"))
        return out
    from .plugins import check_styles
    return out + check_styles(text, conventions, ff_name)
