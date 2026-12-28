"""Protocol stages: each has a generator and a matcher (ADR-0005).

A stage's numbers are LAMMPS ``variable``s named ``<id>_<param>`` so the script stays idiomatic and
``-var`` overridable. Recognition is *regenerate-and-compare*: parse the parameters, regenerate the
block, and accept it only if the normalised text is identical; otherwise it is kept as a RawBlock,
so hand edits are never overwritten.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import ClassVar

# Parameter schema entries: name -> (default, unit, help). The GUI builds forms from these (ADR-0012).
Schema = dict[str, tuple[object, str, str]]

# Stage parameters are in MolForge's units (fs, atm, kcal/mol/A: LAMMPS ``units real``). A box in other LAMMPS units
# (an ML or many-body potential in ``metal``: ps, bar, eV/A) converts in the LAMMPS line, from ``ctx["units"]``, so
# the variables keep their meaning and the script reads back unchanged (ADR-0022 step 5).
UNIT_FACTORS = {"real": {}, "metal": {"fs": 0.001, "atm": 1.01325, "kcal/mol/A": 0.0433641}}


def lmp(ctx: dict | None, var: str, unit: str) -> str:
    """``${var}``, or ``$(v_var*factor)`` when the box's units differ from the parameter's."""
    units = (ctx or {}).get("units", "real")
    if units not in UNIT_FACTORS:
        raise ValueError(f"protocol stages are written for units {', '.join(UNIT_FACTORS)}, not {units!r}")
    f = UNIT_FACTORS[units].get(unit)
    return f"${{{var}}}" if not f else f"$(v_{var}*{f!r})"


def _norm(lines: list[str]) -> list[str]:
    out = []
    for ln in lines:
        s = ln.split("#", 1)[0].strip() if not ln.strip().startswith("#==") else ln.strip()
        s = re.sub(r"\s+", " ", s)
        if s:
            out.append(s)
    return out


RIGID_GROUP, FREE_GROUP = "molforge_rigid", "molforge_free"     # ff/lammps_params.py defines them
_INT = re.compile(r"^fix\s+(\S+)\s+all\s+(nvt|npt|nve)\b(.*)$")


def with_rigid_bodies(lines: list[str], ctx: dict | None, sid: str) -> list[str]:
    """A stage's lines for a box with rigid bodies (rigid ions, ADR-0051 §2; ``ctx["rigid"]``): each
    ``fix <f> all nvt|npt|nve`` integrates the non-rigid atoms only (``npt ... dilate all``, so the barostat moves
    the bodies too) beside ``fix <f>_rig`` integrating the bodies (``rigid/nvt/small`` at the same temperature, or
    ``rigid/small`` under NVE), the route LAMMPS's fix rigid page gives for rigid bodies with point particles; and a
    minimisation holds the bodies' atoms, since LAMMPS does not apply rigid fixes while minimising. Unchanged
    without rigid bodies."""
    if not (ctx or {}).get("rigid"):
        return lines
    out, done = [], set()
    for ln in lines:
        s = ln.strip()
        m = _INT.match(s)
        if m:
            fid, style, rest = m.groups()
            t = re.search(r"\btemp\s+(\S+)\s+(\S+)\s+(\S+)", rest)
            # LAMMPS: a rigid fix comes before any box-changing fix (the barostat)
            out.append(f"fix             {fid}_rig {RIGID_GROUP} " + (f"rigid/nvt/small molecule temp {t.group(1)} "
                                                                        f"{t.group(2)} {t.group(3)}"
                                                                        if t and style != "nve" else
                                                                        "rigid/small molecule"))
            out.append(f"fix             {fid} {FREE_GROUP} {style}{rest}" + (" dilate all" if style == "npt" else ""))
            done.add(fid)
            continue
        m = re.match(r"^unfix\s+(\S+)$", s)
        if m and m.group(1) in done:
            out += [ln, f"unfix           {m.group(1)}_rig"]
            continue
        if s.startswith("minimize "):
            out += [f"fix             {sid}_hold {RIGID_GROUP} setforce 0.0 0.0 0.0", ln, f"unfix           {sid}_hold"]
            continue
        out.append(ln)
    return out


def _num(v) -> str:
    if isinstance(v, bool):
        return str(int(v))
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return repr(v) if v != int(v) or abs(v) >= 1e15 else f"{v:.1f}"
    return str(v)


@dataclass
class Stage:
    molforge_api: ClassVar[str] = "1.0"     # a plugin declares its own (ADR-0027); MolForge's own stages inherit this
    kind: ClassVar[str] = "stage"
    title: ClassVar[str] = "Stage"
    schema: ClassVar[Schema] = {}
    id: str = "s1"
    name: str = ""
    params: dict = field(default_factory=dict)
    enabled: bool = True

    def __post_init__(self):
        for k, (default, _u, _h) in self.schema.items():
            self.params.setdefault(k, default)
        if not self.name:
            self.name = self.title

    # ---- to implement
    def body(self, ctx: dict) -> list[str]:
        """The stage's LAMMPS lines. ``ctx`` holds what the protocol knows about the box (its units, groups, the
        exchange recipe); start with ``var_lines`` so each setting is a variable ``<id>_<setting>``."""
        raise NotImplementedError

    # ---- shared
    def var_lines(self, names: list[str]) -> list[str]:
        """``variable <id>_<name> equal <value>`` lines for the named settings, each with its unit as a comment."""
        out = []
        for k in names:
            default, unit, _ = self.schema[k]
            v = self.params[k]
            kind = "equal"
            line = f"variable {self.id}_{k:<12} {kind} {_num(v):<12}" + (f"# {unit}" if unit else "")
            out.append(line.rstrip())
        return out

    def header(self, index: int) -> str:
        """The comment line that opens stage ``index`` in the script (read back when the script is edited by hand)."""
        return f'#== stage {index}: {self.kind} "{self.name}" ' + "=" * 20

    def footer(self, index: int) -> str:
        """The comment line that closes stage ``index``."""
        return f"#== end stage {index} " + "=" * 20

    def generate(self, index: int, ctx: dict) -> list[str]:
        """The stage as it appears in the script: header, body (commented out when the stage is disabled), footer."""
        lines = [self.header(index)]
        body = with_rigid_bodies(self.body(ctx), ctx, self.id)
        if not self.enabled:
            body = ["# (disabled) " + ln if ln.strip() else ln for ln in body]
        lines += body
        lines.append(self.footer(index))
        return lines

    @classmethod
    def from_block(cls, index: int, sid: str, name: str, lines: list[str], ctx: dict) -> Stage | None:
        disabled = any(ln.strip().startswith("# (disabled)") for ln in lines)
        clean = [ln.replace("# (disabled) ", "", 1) if ln.lstrip().startswith("# (disabled)") else ln for ln in lines]
        params = {}
        for ln in clean:
            m = re.match(rf"^\s*variable\s+{re.escape(sid)}_(\w+)\s+equal\s+(\S+)", ln)
            if m and m.group(1) in cls.schema:
                default = cls.schema[m.group(1)][0]
                try:
                    params[m.group(1)] = type(default)(float(m.group(2))) if not isinstance(default, str) else m.group(2)
                except ValueError:
                    return None
        st = cls(id=sid, name=name, params=params, enabled=True)
        if _norm(with_rigid_bodies(st.body(ctx), ctx, sid)) != _norm(clean):
            return None
        st.enabled = not disabled
        return st


@dataclass
class RawBlock:
    """Unrecognised script text, kept byte-for-byte (ADR-0005)."""

    text: str
    kind: ClassVar[str] = "raw"

    def generate(self, index: int, ctx: dict) -> list[str]:
        return self.text.split("\n")


# --------------------------------------------------------------------------- concrete stages
@dataclass
class Minimize(Stage):
    kind: ClassVar[str] = "minimize"
    title: ClassVar[str] = "Energy minimisation"
    schema: ClassVar[Schema] = {
        "etol": (1.0e-6, "", "energy tolerance (relative)"),
        "ftol": (1.0e-8, "kcal/mol/A", "force tolerance"),
        "maxiter": (5000, "", "max iterations"),
        "maxeval": (50000, "", "max force evaluations"),
    }

    def body(self, ctx: dict) -> list[str]:
        i = self.id
        return self.var_lines(list(self.schema)) + [
            "thermo          100",
            "min_style       cg",
            f"minimize        ${{{i}_etol}} {lmp(ctx, f'{i}_ftol', 'kcal/mol/A')} ${{{i}_maxiter}} ${{{i}_maxeval}}",
            "reset_timestep  0",
        ]


_MD_SCHEMA: Schema = {
    "timestep": (1.0, "fs", "integration timestep"),
    "steps": (50000, "steps", "run length"),
    "T_start": (300.0, "K", "thermostat start temperature"),
    "T_stop": (300.0, "K", "thermostat end temperature"),
    "Tdamp": (100.0, "fs", "thermostat damping time"),
    "thermo_every": (500, "steps", "thermo output interval"),
    "dump_every": (1000, "steps", "trajectory dump interval (0 = none)"),
    # stage 4.6, opt-in: written only when on, so every script without it is unchanged
    "dump_netcdf": (False, "", "write the trajectory as NetCDF, dump.<stage>.nc (needs LAMMPS's NETCDF package; no "
                               "element column: the Analyze view takes elements from the data file)"),
}


@dataclass
class NVT(Stage):
    kind: ClassVar[str] = "nvt"
    title: ClassVar[str] = "NVT (Nosé–Hoover)"
    schema: ClassVar[Schema] = dict(_MD_SCHEMA)

    def ensemble_fix(self, ctx: dict | None = None) -> str:
        i = self.id
        return f"fix             {i}_int all nvt temp ${{{i}_T_start}} ${{{i}_T_stop}} {lmp(ctx, f'{i}_Tdamp', 'fs')}"

    def netcdf(self) -> bool:
        return bool(self.params.get("dump_netcdf", False))

    def body(self, ctx: dict) -> list[str]:
        i = self.id
        names = [k for k in self.schema if k != "dump_netcdf" or self.netcdf()]
        lines = self.var_lines(names) + [
            f"timestep        {lmp(ctx, f'{i}_timestep', 'fs')}",
            f"thermo          ${{{i}_thermo_every}}",
        ]
        dump = int(self.params["dump_every"]) > 0
        if dump and self.netcdf():          # LAMMPS's dump netcdf sorts by ID itself and takes no string column
            cols = {"atomic": "id type", "charge": "id type q"}.get(ctx.get("atom_style", "full"), "id mol type q")
            lines += [f"dump            {i}_dump all netcdf ${{{i}_dump_every}} dump.{i}.nc {cols} x y z ix iy iz"]
        elif dump:
            elements = ctx.get("type_elements", "")
            cols = {"atomic": "id type element", "charge": "id type element q"}.get(ctx.get("atom_style", "full"),
                                                                                   "id mol type element q")
            lines += [f"dump            {i}_dump all custom ${{{i}_dump_every}} dump.{i}.lammpstrj {cols} x y z ix iy iz",
                      f"dump_modify     {i}_dump sort id" + (f" element {elements}" if elements else "")]
        lines += [self.ensemble_fix(ctx), f"run             ${{{i}_steps}}", f"unfix           {i}_int"]
        if dump:
            lines.append(f"undump          {i}_dump")
        return lines


@dataclass
class NPT(NVT):
    kind: ClassVar[str] = "npt"
    title: ClassVar[str] = "NPT (Nosé–Hoover; isotropic, or along z for an interface)"
    schema: ClassVar[Schema] = {**_MD_SCHEMA,
                                "P_start": (1.0, "atm", "barostat start pressure"),
                                "P_stop": (1.0, "atm", "barostat end pressure"),
                                "Pdamp": (1000.0, "fs", "barostat damping time")}

    def ensemble_fix(self, ctx: dict | None = None) -> str:
        i = self.id
        return (f"fix             {i}_int all npt temp ${{{i}_T_start}} ${{{i}_T_stop}} {lmp(ctx, f'{i}_Tdamp', 'fs')} "
                f"{coupling(ctx)} {lmp(ctx, f'{i}_P_start', 'atm')} {lmp(ctx, f'{i}_P_stop', 'atm')} "
                f"{lmp(ctx, f'{i}_Pdamp', 'fs')}")


@dataclass
class NVE(NVT):
    """Constant energy: no thermostat, so the total energy shows how well the potential and the timestep conserve
    it (a gate for an ML potential, ADR-0050). Put it after an NVT stage that brings the box to temperature."""
    kind: ClassVar[str] = "nve"
    title: ClassVar[str] = "NVE (constant energy)"
    schema: ClassVar[Schema] = {k: v for k, v in _MD_SCHEMA.items() if k not in ("T_start", "T_stop", "Tdamp")}

    def ensemble_fix(self, ctx: dict | None = None) -> str:
        return f"fix             {self.id}_int all nve"


BAROSTATS = ("iso", "z", "aniso", "tri")


def coupling(ctx: dict | None) -> str:
    """The barostat's coupling for the box: ``iso`` for a bulk box; ``z`` for an interface (a crystal slab keeps its
    in-plane cell, and only the height relaxes: ``build/interface.py``); ``aniso`` for an orthogonal crystal and
    ``tri`` for a triclinic one (each cell length, and the tilts, relax on their own: ADR-0035). From
    ``ctx["barostat"]``."""
    b = (ctx or {}).get("barostat", "iso")
    if b not in BAROSTATS:
        raise ValueError(f"barostat coupling {b!r}: one of {BAROSTATS}")
    return b


STAGE_TYPES: dict[str, type[Stage]] = {c.kind: c for c in (Minimize, NVT, NPT, NVE)}
