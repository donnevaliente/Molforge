"""The force-field plugin interface (ADR-0022 §1-2): what a force field must provide, and the conventions that come
with it.

A force field is more than its parameters. Its mixing rule, 1-4 scaling, functional forms and charge model belong
to it, and a wrong one runs without an error and gives wrong physics. So each plugin states its ``Conventions``
once, and the box's input header and parameter file take them from the plugin of the molecules in the box; nothing in
the GUI overrides them.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, ClassVar

FAMILIES = ("amber", "opls", "class2", "charmm", "iff", "mlip", "water", "generic")   # generic: UFF, Dreiding
API_VERSION = "1.0"           # ADR-0012: plugins declare the major version they were written for


class ForceFieldError(ValueError):
    pass


class MixingError(ForceFieldError):
    """A box whose molecules come from force fields that no documented combination allows (ADR-0022 §4)."""


@dataclass(frozen=True)
class Conventions:
    """What a force field fixes about a LAMMPS run (ADR-0022 §2). ``special_bonds`` is the LAMMPS keyword or explicit
    weights; ``lj_14``/``coul_14`` state the 1-4 weights it means, for checks and the record. ``tail`` is the policy for
    the long-range dispersion correction, applied per box by ``ff/nonbonded.py``."""
    units: str
    atom_style: str
    bond_style: str
    angle_style: str
    dihedral_style: str
    improper_style: str
    pair_style: str                  # with its cutoff, as the box header writes it before the per-box choice
    mix: str                         # arithmetic | geometric | sixthpower
    special_bonds: str               # e.g. "amber" (lj 0 0 0.5 coul 0 0 0.8333)
    lj_14: float
    coul_14: float
    kspace_style: str
    tail: str = "bulk"               # "bulk": tail correction in homogeneous bulk only; "never"; "always"
    source: str = ""                 # where these conventions are written down

    def styles(self) -> dict[str, str]:
        """The style commands as ``System.meta["styles"]`` holds them (``lammps_params.style_block`` writes them)."""
        return {"units": self.units, "atom_style": self.atom_style, "bond_style": self.bond_style,
                "angle_style": self.angle_style, "dihedral_style": self.dihedral_style,
                "improper_style": self.improper_style, "pair_style": self.pair_style,
                "pair_modify": f"mix {self.mix}", "special_bonds": self.special_bonds,
                "kspace_style": self.kspace_style}

    def pair_style_name(self) -> str:
        """The pair style without its arguments (``lj/cut/coul/long`` of ``lj/cut/coul/long 10.0``)."""
        """The pair style without its arguments (``lj/cut/coul/long`` of ``lj/cut/coul/long 10.0``)."""
        return self.pair_style.split()[0]


@dataclass(frozen=True)
class Source:
    """A data file a plugin uses (ADR-0022 §1, §5): bundled (inside a dependency or MolForge) or downloaded on request,
    with its URL and sha256 when known."""
    name: str
    url: str = ""
    sha256: str = ""
    bundled: bool = True
    licence: str = "not stated"


@dataclass(frozen=True)
class Combination:
    """A documented combination of two force fields in one box (ADR-0022 §4): the citation that defines it and how
    the cross interactions are computed."""
    a: str
    b: str
    citation: str
    cross: str
    conditions: str = ""
    # the plugin whose force-field record the box takes ("" = the box's first non-water molecule's)
    main: str = ""
    # verify(molecules: list[(plugin_id, System)]) -> list of problems: the conditions, checked on the molecules
    verify: Any = field(default=None, compare=False, repr=False)
    # (plugin id, mixing rule): pairs of two different atom types of that plugin's molecules keep its own rule, written
    # as explicit pair_coeff i j lines, while the box's rule (the main force field's) mixes only the cross pairs
    own_mixing: tuple = ()

    def covers(self, x: str, y: str) -> bool:
        """Whether this combination is the pair of plugin ids ``x`` and ``y``, in either order."""
        """Whether this combination is the pair of plugin ids ``x`` and ``y``, in either order."""
        return {x, y} == {self.a, self.b}


class ForceFieldPlugin:
    """A force field (ADR-0022 §1). Subclasses set the class attributes and implement ``type``; the rest has defaults
    a plugin may override."""
    id: ClassVar[str] = ""
    name: ClassVar[str] = ""
    version: ClassVar[str] = ""
    family: ClassVar[str] = ""
    citation: ClassVar[str] = ""
    licence: ClassVar[str] = "not stated"
    molforge_api: ClassVar[str] = API_VERSION
    combines_with: ClassVar[tuple[Combination, ...]] = ()

    def conventions(self) -> Conventions:
        """The run conventions this force field fixes (styles, mixing, 1–4 weights, k-space, tail policy)."""
        """The run conventions this force field fixes (styles, mixing, 1–4 weights, k-space, tail policy)."""
        raise NotImplementedError

    def sources(self) -> list[Source]:
        """The data files the plugin uses, bundled or downloaded on request, each with its URL, sha256 and licence."""
        """The data files the plugin uses, bundled or downloaded on request, each with its URL, sha256 and licence."""
        return []

    def requires(self) -> dict[str, Any]:
        """``{"tools": [...], "styles": {category: [style names]}}``: external programs, and the LAMMPS styles a run
        needs (checked against the local build and a cluster profile before a run, ADR-0018)."""
        c = self.conventions()
        return {"tools": [], "styles": {"bond": [c.bond_style.split()[0]], "angle": [c.angle_style.split()[0]],
                                        "dihedral": [c.dihedral_style.split()[0]],
                                        "improper": [c.improper_style.split()[0]], "pair": [c.pair_style_name()],
                                        "kspace": [c.kspace_style.split()[0]]}}

    def charge_methods(self) -> dict[str, str]:
        """{method key: description} valid for this force field (ADR-0022 §3); the GUI offers only these."""
        return {}

    def default_charge_method(self) -> str | None:
        """The charge method offered first: the first of ``charge_methods()``, or None when the force field brings its
        own charges."""
        """The charge method offered first: the first of ``charge_methods()``, or None when the force field brings its
        own charges."""
        m = self.charge_methods()
        return next(iter(m), None)

    def type(self, system, **options):
        """Assign atom types and every parameter, with provenance and issues on MolForge's tiers (direct, equivalent,
        analog, refit recommended). Returns a typing result (``ff.gaff.TypingResult`` or the plugin's own)."""
        raise NotImplementedError

    def install(self, dest, accept: bool = False):
        """Fetch download-on-request data after the user has seen and accepted its terms (ADR-0022 §5). Plugins whose
        data is bundled have nothing to install."""
        return None

    def record(self) -> dict[str, str]:
        """What a molecule typed by this plugin records about it (``System.meta["forcefield"]``)."""
        return {"plugin": self.id, "plugin_version": self.version}

    def describe(self) -> dict[str, Any]:
        """Everything the plugin declares (id, conventions, charge methods, requirements, sources, combinations), as
        plain data."""
        """Everything the plugin declares (id, conventions, charge methods, requirements, sources, combinations), as
        plain data."""
        c = self.conventions()
        return {"id": self.id, "name": self.name, "version": self.version, "family": self.family,
                "citation": self.citation, "licence": self.licence, "conventions": c.styles(),
                "special_bonds_14": {"lj": c.lj_14, "coul": c.coul_14}, "charge_methods": list(self.charge_methods()),
                "requires": self.requires(), "sources": [s.__dict__ for s in self.sources()],
                "combines_with": [f"{x.a} + {x.b}" for x in self.combines_with]}


@dataclass
class Problem:
    """A plugin that could not be loaded or failed its checks: disabled and reported, never fatal (ADR-0012)."""
    origin: str
    message: str
    details: list[str] = field(default_factory=list)
