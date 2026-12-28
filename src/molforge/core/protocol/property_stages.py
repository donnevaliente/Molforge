"""Stage kinds of the property protocols (ADR-0023 §2), with the generator + matcher contract of ADR-0005.

* ``heat_equilibrate``: NPT ramp to T and a hold; optionally the box set to the mean volume of the last part of the
  hold and a short NVT; writes ``eq.data`` (the state later stages restore).
* ``cool_scan``: stepwise NPT cooling with the density averaged into ``tg_density.dat`` (glass transition).
* ``strain_hold``: an optional volume-conserving extension along x as a ramp (``fix deform``), then NVT at fixed box
  shape, the stress diagonal averaged every 1 ps into ``stress_<tag>.dat``, checkpoints every ``ckpt_ns``, and
  optionally the recipe's exchange reactions (``fix bond/react``) with the dynamic bonds dumped. With strain 0 and
  no ramp it is the zero-strain baseline.
* ``restore``: ``clear`` and the system read again from ``eq.data``, so each strain starts from the same state.

A stage named with letters, digits and underscores only uses its name as the tag in its file names (``stress_off20.dat``,
``ckpt_off20_<step>.data``); otherwise its id. Numbers are LAMMPS variables ``<id>_<param>``, as in the other stages.

Context the stages read (``Protocol.ctx``): ``settings`` (the protocol's ``Settings``, for ``restore`` and
continuations) and, for an exchange hold, ``exchange``: ``{"molecules": [lines], "fix": [lines with {prob} and
{seed}], "dyn_atom_types": "3"}`` built from the recipe's exchange templates.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import ClassVar

from ..ff.nonbonded import PPPM_DISP_MODIFY
from .stages import STAGE_TYPES, Schema, Stage, coupling


def _real_units(ctx: dict, stage) -> None:
    """Property stages are written for ``units real`` (their times in fs, pressures in atm)."""
    u = (ctx or {}).get("units", "real")
    if u != "real":
        raise ValueError(f"the {stage.title} stage is written for units real, not {u!r} (an ML or many-body potential "
                         "box): use the minimise / NVT / NPT stages")

EQ_DATA = "eq.data"


class _Seeds(dict):
    """The fields of the exchange's fix lines: ``{prob}``, ``{seed}``, and ``{seed<k>}`` = seed + 7 k for the recipe's
    further reactions, however many (transesterification has 16)."""

    def __missing__(self, key: str):
        if key.startswith("seed") and key[4:].isdigit():
            return int(self["seed"]) + 7 * int(key[4:])
        if key == "prob_retro":               # a dissociative mechanism's retro reactions: the protocol's prob_retro,
            return self["prob"]               # set into the fix lines when the job is made, else the same as prob
        raise KeyError(key)


def _exchange_fields(x: dict, prob: float, seed: int) -> _Seeds:
    """The exchange fix lines' fields; refuses a probability above the re-fire limit of a guarded reaction
    (``x['refire_guard']``, from networks.exchange_context_for; exchange.refire_check)."""
    g = x.get("refire_guard")
    if g:
        from ..react.exchange import refire_check
        refire_check(float(prob), int(g["nevery"]), int(g["stabilize_steps"]), g.get("reactions", ()))
    return _Seeds(prob=repr(float(prob)), seed=int(seed))


def _tag(stage: Stage) -> str:
    return stage.name if re.fullmatch(r"\w+", stage.name or "") else stage.id


EXCHANGE_CKPT_NS = 0.1       # ns: an exchange hold's checkpoint interval at most (user 2026-12-27, crash retry)


def _ckpt_steps(st) -> str:
    """The checkpoint interval in steps: ``ckpt_ns``, but at most ``EXCHANGE_CKPT_NS`` in an exchange hold, so a job
    that stops on a bad swap continues from at most 0.1 ns back (``retry.sh``)."""
    i = st.id
    if st.exchange() and float(st.params["ckpt_ns"]) > EXCHANGE_CKPT_NS:
        return (f"variable        {i}_ckpt_ns_n equal round({EXCHANGE_CKPT_NS:g}*1000000/v_{i}_timestep)"
                f"   # exchange hold: every {EXCHANGE_CKPT_NS:g} ns")
    return _steps(i, "ckpt_ns", "1000000")


def _steps(i: str, name: str, scale: str) -> str:
    """``variable <i>_<name>_n equal round(v_<i>_<name>*<scale>/v_<i>_timestep)``: a length in ps or ns as steps."""
    return f"variable        {i}_{name}_n equal round(v_{i}_{name}*{scale}/v_{i}_timestep)"


@dataclass
class HeatEquilibrate(Stage):
    kind: ClassVar[str] = "heat_equilibrate"
    title: ClassVar[str] = "Heat and equilibrate (NPT; mean-volume box)"
    schema: ClassVar[Schema] = {
        "T_start": (450.0, "K", "temperature at the start of the ramp"),
        "T": (600.0, "K", "target temperature"),
        "P": (1.0, "atm", "pressure"),
        "heat_ps": (150.0, "ps", "NPT ramp from T_start to T"),
        "hold_ps": (350.0, "ps", "NPT hold at T"),
        "avg_ps": (200.0, "ps", "last part of the hold averaged for the box volume (0 = keep the NPT box)"),
        "nvt_ps": (100.0, "ps", "NVT at the mean volume (0 = none)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (5000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, p = self.id, self.params
        npt = f"{coupling(ctx)} ${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}}"
        out = self.var_lines(list(self.schema)) + [
            _steps(i, "heat_ps", "1000"), _steps(i, "hold_ps", "1000"),
            f"timestep        ${{{i}_timestep}}",
            f"thermo          ${{{i}_thermo_every}}",
            f"fix             {i}_int all npt temp ${{{i}_T_start}} ${{{i}_T}} ${{{i}_Tdamp}} {npt}",
            f"run             ${{{i}_heat_ps_n}}",
            f"unfix           {i}_int",
            "reset_timestep  0",
            f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} {npt}"]
        avg = float(p["avg_ps"]) > 0
        if avg:
            out += [_steps(i, "avg_ps", "1000"),
                    f"variable        {i}_vbox equal vol",
                    f"fix             {i}_vave all ave/time 10 $(v_{i}_avg_ps_n/10) ${{{i}_hold_ps_n}} v_{i}_vbox"]
        out += [f"run             ${{{i}_hold_ps_n}}", f"unfix           {i}_int"]
        if avg:
            # (f_vave > 0): a dry run (-skiprun, the local validation) averages nothing; its box keeps its size
            if coupling(ctx) == "z":
                # z coupling (an interface, a weld stack): only the height relaxed, so only z is rescaled and the
                # crystal or the slabs keep their in-plane cell (ADR-0030)
                out += [f"variable        {i}_s equal (f_{i}_vave>0)*(f_{i}_vave/vol)+(f_{i}_vave<=0)",
                        f"print           \"box height scaled to the mean NPT volume: factor ${{{i}_s}}\"",
                        f"change_box      all z scale ${{{i}_s}} remap",
                        f"unfix           {i}_vave"]
            else:
                out += [f"variable        {i}_s equal (f_{i}_vave>0)*(f_{i}_vave/vol)^(1.0/3.0)+(f_{i}_vave<=0)",
                        f"print           \"box scaled to the mean NPT volume: factor ${{{i}_s}}\"",
                        f"change_box      all x scale ${{{i}_s}} y scale ${{{i}_s}} z scale ${{{i}_s}} remap",
                        f"unfix           {i}_vave"]
        if float(p["nvt_ps"]) > 0:
            out += [_steps(i, "nvt_ps", "1000"),
                    f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
                    f"run             ${{{i}_nvt_ps_n}}",
                    f"unfix           {i}_int"]
        out.append(f"write_data      {EQ_DATA} nocoeff nofix")
        return out


@dataclass
class CoolScan(Stage):
    kind: ClassVar[str] = "cool_scan"
    title: ClassVar[str] = "Cooling scan (NPT steps, density averaged: Tg)"
    schema: ClassVar[Schema] = {
        "T_high": (600.0, "K", "first temperature"),
        "T_low": (300.0, "K", "last temperature"),
        "step": (10.0, "K", "temperature step"),
        "ps_per_step": (200.0, "ps", "NPT time at each temperature (cooling rate = step / ps_per_step)"),
        "avg_ps": (10.0, "ps", "density averaging interval written to tg_density.dat"),
        "P": (1.0, "atm", "pressure"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (5000, "steps", "thermo output interval"),
        "dump_ps": (0.0, "ps", "atom snapshots every this many ps into tg.lammpstrj, for free volume against T in "
                               "Analyze (0 = none)"),
    }

    def dumps(self) -> bool:
        return float(self.params.get("dump_ps", 0.0)) > 0

    def temperatures(self) -> list[float]:
        p = self.params
        hi, lo, st = float(p["T_high"]), float(p["T_low"]), float(p["step"])
        n = int(round((hi - lo) / st))
        if n > 10_000:
            raise ValueError(f"a cooling scan from {hi:g} to {lo:g} K in steps of {st:g} K has {n} temperatures; use a "
                             "larger step or a smaller range")
        return [hi - k * st for k in range(n + 1)]

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i = self.id
        names = [k for k in self.schema if k != "dump_ps" or self.dumps()]     # scripts without snapshots unchanged
        out = self.var_lines(names) + [
            _steps(i, "ps_per_step", "1000"), _steps(i, "avg_ps", "1000"),
            f"variable        {i}_rho equal density",
            f"timestep        ${{{i}_timestep}}",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0",
            f"fix             {i}_dens all ave/time 100 $(v_{i}_avg_ps_n/100) ${{{i}_avg_ps_n}} c_thermo_temp v_{i}_rho "
            "file tg_density.dat"]
        if self.dumps():
            elements = ctx.get("type_elements", "")
            out += [_steps(i, "dump_ps", "1000"),
                    f"dump            {i}_traj all custom ${{{i}_dump_ps_n}} tg.lammpstrj id mol type element x y z ix iy iz",
                    f"dump_modify     {i}_traj sort id" + (f" element {elements}" if elements else "")]
        for t in self.temperatures():
            out += [f"# ---- {t:g} K",
                    f"fix             {i}_int all npt temp {t!r} {t!r} ${{{i}_Tdamp}} {coupling(ctx)} ${{{i}_P}} ${{{i}_P}} "
                    f"${{{i}_Pdamp}}",
                    f"run             ${{{i}_ps_per_step_n}}",
                    f"unfix           {i}_int"]
        out += ([f"undump          {i}_traj"] if self.dumps() else []) + [
            f"unfix           {i}_dens", "write_data      tg_end.data nocoeff nofix"]
        return out


@dataclass
class StrainHold(Stage):
    kind: ClassVar[str] = "strain_hold"
    title: ClassVar[str] = "Step strain and hold (NVT, fixed shape; checkpoints; optional exchange)"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "temperature"),
        "strain": (0.30, "", "engineering strain along x, volume conserving (0 = none: a zero-strain baseline)"),
        "ramp_ps": (10.0, "ps", "time over which the strain is applied (fix deform)"),
        "hold_ns": (10.0, "ns", "NVT hold at fixed box shape after the ramp"),
        "ckpt_ns": (1.0, "ns", "checkpoint interval during the hold (0 = none)"),
        "exchange": (0, "", "1 = the recipe's exchange reactions run during the hold"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "seed": (7, "", "exchange random seed"),
        "bond_dump_ps": (10.0, "ps", "interval of the dynamic-bond dump (exchange holds)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def has_ramp(self) -> bool:
        return float(self.params["strain"]) != 0.0 and float(self.params["ramp_ps"]) > 0

    def checkpoints(self) -> bool:
        return float(self.params["ckpt_ns"]) > 0

    def exchange(self) -> bool:
        return int(self.params["exchange"]) == 1

    def end_step(self) -> int:
        dt = float(self.params["timestep"])
        ramp = int(round(float(self.params["ramp_ps"]) * 1000 / dt)) if self.has_ramp() else 0
        return ramp + int(round(float(self.params["hold_ns"]) * 1e6 / dt))

    def steps_per_ns(self) -> int:
        return int(round(1e6 / float(self.params["timestep"])))

    def _derived(self) -> list[str]:
        i = self.id
        out = [_steps(i, "hold_ns", "1000000")]
        if self.has_ramp():
            out += [_steps(i, "ramp_ps", "1000"),
                    f"variable        {i}_lam equal 1+v_{i}_strain",
                    f"variable        {i}_lat equal v_{i}_lam^(-0.5)",
                    f"variable        {i}_end equal v_{i}_ramp_ps_n+v_{i}_hold_ns_n"]
        else:
            out += [f"variable        {i}_end equal v_{i}_hold_ns_n"]
        if self.checkpoints():
            out += [_ckpt_steps(self), f"variable        {i}_stp equal step"]
        if self.exchange():
            out += [_steps(i, "bond_dump_ps", "1000")]
        return out

    def _exchange_start(self, ctx: dict, dump: str) -> list[str]:
        i = self.id
        x = ctx.get("exchange")
        if not x:
            raise KeyError("an exchange hold needs the recipe's exchange templates (ctx['exchange'])")
        fields = _exchange_fields(x, self.params["prob"], self.params["seed"])
        fix = [ln.format_map(fields) for ln in x["fix"]]
        return [*x["molecules"], *fix,
                f"fix             {i}_int statted_REACT nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
                "thermo_style    custom step temp press pe density pxx pyy pzz f_rxn[1]",
                f"group           {i}_dyn type {x['dyn_atom_types']}",
                f"compute         {i}_dynb {i}_dyn property/local batom1 batom2 btype",
                f"dump            {i}_bdump {i}_dyn local ${{{i}_bond_dump_ps_n}} {dump} "
                f"c_{i}_dynb[1] c_{i}_dynb[2] c_{i}_dynb[3]"]

    def _run_and_close(self, tag: str, end: str) -> list[str]:
        i = self.id
        if self.checkpoints():
            run = (f"run             {end} upto every ${{{i}_ckpt_ns_n}} \"write_data ckpt.tmp nocoeff nofix\" "
                   f"\"shell mv ckpt.tmp ckpt_{tag}_${{{i}_stp}}.data\"")
        else:
            run = f"run             {end} upto"
        out = [run]
        if self.exchange():
            out += [f"undump          {i}_bdump",
                    "thermo_style    custom step temp press pe density pxx pyy pzz",   # drop f_rxn before the fix
                    f"uncompute       {i}_dynb", f"group           {i}_dyn delete"]
        out += [f"unfix           {i}_sav", f"unfix           {i}_int"]
        if self.exchange():
            out += ["unfix           rxn"]
        out += [f"write_data      {tag}.data nocoeff nofix"]
        return out

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag = self.id, _tag(self)
        out = self.var_lines(list(self.schema)) + self._derived() + [
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pxx pyy pzz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0",
            f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
            f"fix             {i}_sav all ave/time 10 100 1000 c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] "
            f"file stress_{tag}.dat"]
        if self.has_ramp():
            out += [f"fix             {i}_def all deform 1 x scale ${{{i}_lam}} y scale ${{{i}_lat}} z scale "
                    f"${{{i}_lat}} remap x",
                    f"run             ${{{i}_ramp_ps_n}}",
                    f"unfix           {i}_def"]
        if self.exchange():
            out += [f"unfix           {i}_int", *self._exchange_start(ctx, f"bonds.{tag}.dump")]
        return out + self._run_and_close(tag, f"${{{i}_end}}")

    def continuation(self, ctx: dict) -> list[str]:
        """The rest of this hold from a checkpoint: ``@CKPT@`` (file), ``@STEP@`` and ``@END@`` filled in by
        continue.sh. Output files get ``.c@STEP@`` so nothing already written is overwritten."""
        i, tag = self.id, _tag(self)
        out = restore_lines(ctx, "@CKPT@") + self.var_lines(list(self.schema)) + self._derived() + [
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pxx pyy pzz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  @STEP@",
            f"fix             {i}_sav all ave/time 10 100 1000 c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] "
            f"file stress_{tag}.c@STEP@.dat"]
        if self.exchange():
            out += self._exchange_start(ctx, f"bonds.{tag}.c@STEP@.dump")
        else:
            out += [f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}"]
        return out + self._run_and_close(tag, "@END@")


MPA_TO_ATM = 9.869233                     # 1 MPa in atm (units real); a tensile stress σ is a pressure target −σ
CREEP_FILE = "creep_{tag}.dat"
CREEP_BOX0 = "creep_{tag}.box0"


@dataclass
class CreepHold(StrainHold):
    """A constant-stress hold (ADR-0040): the barostat's x target ramped from ``P − sigma_start`` to ``P − sigma``
    (a tensile stress is a negative pressure) over ``ramp_ps``, then held for ``hold_ns``; the sides (y, z) at P
    throughout, so they contract freely. σ = 0 from 0: the unloaded reference hold (the ageing drift); σ from a
    loaded value to 0: the recovery. Nosé–Hoover NPT on all atoms (``berendsen`` 0), or, for a protocol with exchange,
    NVT on the integration group with ``fix press/berendsen`` in both of its jobs, as in the shape-memory cycle.
    ``creep_<tag>.dat``: the stress diagonal and the box lengths every ``out_ps``; ``creep_<tag>.box0``: the box at
    the start of the stage. Checkpoints and continuations as for the step-strain hold."""
    kind: ClassVar[str] = "creep_hold"
    title: ClassVar[str] = "Constant-stress hold along x (creep; sides at P; checkpoints; optional exchange)"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "P": (1.0, "atm", "pressure on the sides (y, z), and on x before the stress"),
        "sigma_start_MPa": (0.0, "MPa", "tensile stress along x at the start of the ramp"),
        "sigma_MPa": (0.0, "MPa", "tensile stress along x after the ramp, held (0 = unloaded)"),
        "ramp_ps": (10.0, "ps", "time over which the stress goes from sigma_start to sigma"),
        "hold_ns": (5.0, "ns", "hold at sigma after the ramp"),
        "ckpt_ns": (1.0, "ns", "checkpoint interval during the hold (0 = none)"),
        "out_ps": (1.0, "ps", "interval of the strain output"),
        "berendsen": (0, "", "1 = fix press/berendsen with NVT (exchange protocols); 0 = Nosé–Hoover NPT"),
        "bulk_modulus": (30000.0, "atm", "the Berendsen barostat's bulk modulus: it sets only how fast it corrects"),
        "exchange": (0, "", "1 = the recipe's exchange reactions run during the hold"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "seed": (7, "", "exchange random seed"),
        "bond_dump_ps": (10.0, "ps", "interval of the dynamic-bond dump (exchange holds)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def has_ramp(self) -> bool:
        return (float(self.params["sigma_MPa"]) != float(self.params["sigma_start_MPa"])
                and float(self.params["ramp_ps"]) > 0)

    def _derived(self) -> list[str]:
        i = self.id
        out = [_steps(i, "hold_ns", "1000000"), _steps(i, "out_ps", "1000"),
               f"variable        {i}_Ps equal v_{i}_P-v_{i}_sigma_start_MPa*{MPA_TO_ATM}",
               f"variable        {i}_Pe equal v_{i}_P-v_{i}_sigma_MPa*{MPA_TO_ATM}",
               f"variable        {i}_lx equal lx", f"variable        {i}_ly equal ly",
               f"variable        {i}_lz equal lz"]
        if self.has_ramp():
            out += [_steps(i, "ramp_ps", "1000"), f"variable        {i}_end equal v_{i}_ramp_ps_n+v_{i}_hold_ns_n"]
        else:
            out += [f"variable        {i}_end equal v_{i}_hold_ns_n"]
        if self.checkpoints():
            out += [_ckpt_steps(self), f"variable        {i}_stp equal step"]
        if self.exchange():
            out += [_steps(i, "bond_dump_ps", "1000")]
        return out

    def _sides(self) -> str:
        i = self.id
        return f"y ${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}} z ${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}} couple none"

    def _control(self, x_from: str, x_to: str, group: str = "all") -> list[str]:
        """The thermostat (``<id>_int``) and, with Berendsen, the barostat (``<id>_bar``) for x going from one
        target to another."""
        i = self.id
        x = f"x ${{{i}_{x_from}}} ${{{i}_{x_to}}} ${{{i}_Pdamp}}"
        if int(self.params["berendsen"]):
            return [f"fix             {i}_int {group} nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
                    f"fix             {i}_bar all press/berendsen {x} {self._sides()} modulus ${{{i}_bulk_modulus}}"]
        return [f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} {x} {self._sides()}"]

    def _uncontrol(self) -> list[str]:
        i = self.id
        return [f"unfix           {i}_bar"] if int(self.params["berendsen"]) else []

    def _sav(self, name: str) -> str:
        i = self.id
        return (f"fix             {i}_sav all ave/time 10 $(v_{i}_out_ps_n/10) ${{{i}_out_ps_n}} c_thermo_press[1] "
                f"c_thermo_press[2] c_thermo_press[3] v_{i}_lx v_{i}_ly v_{i}_lz file {name}")

    def _hold_control(self, ctx: dict, dump: str) -> list[str]:
        """The hold's controls at the final target: with exchange, the thermostat on bond/react's group."""
        i = self.id
        if self.exchange():
            if not int(self.params["berendsen"]):
                raise ValueError("an exchange creep hold needs berendsen 1: NPT cannot integrate bond/react's group")
            bar = [ln for ln in self._control("Pe", "Pe") if f"{i}_bar " in ln]
            return [*bar, *self._exchange_start(ctx, dump)]
        return self._control("Pe", "Pe")

    def _run_and_close(self, tag: str, end: str) -> list[str]:
        out = super()._run_and_close(tag, end)
        k = next(n for n, ln in enumerate(out) if ln.startswith("write_data"))
        return out[:k] + self._uncontrol() + out[k:]

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag = self.id, _tag(self)
        if float(self.params["sigma_MPa"]) < 0 or float(self.params["sigma_start_MPa"]) < 0:
            raise ValueError("a creep hold takes tensile stresses (0 or more MPa)")
        out = self.var_lines(list(self.schema)) + self._derived() + [
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pxx pyy pzz lx ly lz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0",
            f'print           "$(lx) $(ly) $(lz)" file {CREEP_BOX0.format(tag=tag)} screen no',
            self._sav(CREEP_FILE.format(tag=tag))]
        if self.has_ramp():
            out += [*self._control("Ps", "Pe"), f"run             ${{{i}_ramp_ps_n}}",
                    f"unfix           {i}_int", *self._uncontrol()]
        out += self._hold_control(ctx, f"bonds.{tag}.dump")
        return out + self._run_and_close(tag, f"${{{i}_end}}")

    def continuation(self, ctx: dict) -> list[str]:
        i, tag = self.id, _tag(self)
        return (restore_lines(ctx, "@CKPT@") + self.var_lines(list(self.schema)) + self._derived() + [
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pxx pyy pzz lx ly lz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  @STEP@",
            self._sav(f"creep_{tag}.c@STEP@.dat")] + self._hold_control(ctx, f"bonds.{tag}.c@STEP@.dump")
            + self._run_and_close(tag, "@END@"))


@dataclass
class WeldHold(StrainHold):
    """The weld hold (ADR-0025): a zero-strain NVT hold of a two-slab stack, with the z density profiles of slab A
    (atom ids 1..weld_n_a, from the replica's ``weld.groups``) and slab B (the rest) averaged into
    ``profile_a_<tag>.dat`` and ``profile_b_<tag>.dat`` every ``profile_ps``, checkpoints, and, with exchange, the
    recipe's reactions and the dynamic-bond dump."""
    kind: ClassVar[str] = "weld_hold"
    title: ClassVar[str] = "Weld hold (two slabs in contact; NVT; z profiles; checkpoints; optional exchange)"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "temperature"),
        "hold_ns": (5.0, "ns", "the hold"),
        "profile_ps": (50.0, "ps", "interval of the z density profiles of each slab"),
        "bins": (200, "", "number of bins of the profiles along z"),
        "ckpt_ns": (1.0, "ns", "checkpoint interval during the hold (0 = none)"),
        "exchange": (0, "", "1 = the recipe's exchange reactions run during the hold"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "seed": (7, "", "exchange random seed"),
        "bond_dump_ps": (10.0, "ps", "interval of the dynamic-bond dump (exchange holds)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def has_ramp(self) -> bool:
        return False

    def _profiles(self, suffix: str) -> list[str]:
        from ..react.weld import GROUPS_FILE
        i, tag = self.id, _tag(self)
        return [_steps(i, "profile_ps", "1000"),
                f"include         {GROUPS_FILE}",
                f"group           {i}_a id 1:${{weld_n_a}}",
                f"group           {i}_b subtract all {i}_a",
                f"compute         {i}_ch all chunk/atom bin/1d z lower $(1.0/v_{i}_bins) units reduced",
                f"fix             {i}_pa {i}_a ave/chunk 10 $(v_{i}_profile_ps_n/10) ${{{i}_profile_ps_n}} {i}_ch "
                f"density/number file profile_a_{tag}{suffix}.dat",
                f"fix             {i}_pb {i}_b ave/chunk 10 $(v_{i}_profile_ps_n/10) ${{{i}_profile_ps_n}} {i}_ch "
                f"density/number file profile_b_{tag}{suffix}.dat"]

    def _close_profiles(self, lines: list[str]) -> list[str]:
        i = self.id
        k = max(n for n, ln in enumerate(lines) if ln.startswith("write_data"))
        return lines[:k] + [f"unfix           {i}_pa", f"unfix           {i}_pb", f"uncompute       {i}_ch",
                            f"group           {i}_a delete", f"group           {i}_b delete"] + lines[k:]

    @staticmethod
    def _after_sav(lines: list[str], i: str, extra: list[str]) -> list[str]:
        k = next(n for n, ln in enumerate(lines) if ln.startswith(f"fix             {i}_sav"))
        return lines[:k + 1] + extra + lines[k + 1:]

    def body(self, ctx: dict) -> list[str]:
        return self._close_profiles(self._after_sav(super().body(ctx), self.id, self._profiles("")))

    def continuation(self, ctx: dict) -> list[str]:
        return self._close_profiles(self._after_sav(super().continuation(ctx), self.id, self._profiles(".c@STEP@")))


@dataclass
class Pull(Stage):
    """Tension across the weld (ADR-0025): the box stretched along z at a constant engineering strain rate, x and y
    held at P by the barostat, the strain and the stress pzz averaged every ``out_ps`` into ``<tag>.dat``.
    Restored from the end of the weld hold (``<hold tag>.data``) by the protocol."""
    kind: ClassVar[str] = "pull"
    title: ClassVar[str] = "Pull test along z (constant strain rate; stress-strain)"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "temperature"),
        "P": (1.0, "atm", "lateral pressure (x and y)"),
        "rate": (1.0, "1/ns", "engineering strain rate along z"),
        "strain_max": (1.5, "", "the run ends at this strain"),
        "out_ps": (1.0, "ps", "interval of the stress-strain output"),
        "lateral": (1, "", "1 = x and y held at P by the barostat (a weld); 0 = the in-plane cell fixed (a crystal "
                           "surface, ADR-0030)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag = self.id, _tag(self)
        if float(self.params["rate"]) <= 0 or float(self.params["strain_max"]) <= 0:
            raise ValueError("a pull needs a positive strain rate and maximum strain")
        if int(self.params.get("lateral", 1)):
            ens = (f"npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} x ${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}} "
                   f"y ${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}}")
        else:
            ens = f"nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}"
        return self.var_lines(list(self.schema)) + [
            f"variable        {i}_erate equal v_{i}_rate*1.0e-6",                        # 1/ns -> 1/fs
            f"variable        {i}_n equal round(v_{i}_strain_max/(v_{i}_erate*v_{i}_timestep))",
            _steps(i, "out_ps", "1000"),
            f"variable        {i}_lz0 equal $(lz)",
            f"variable        {i}_strain equal (lz-v_{i}_lz0)/v_{i}_lz0",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pxx pyy pzz lz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0",
            f"fix             {i}_int all {ens}",
            f"fix             {i}_def all deform 1 z erate ${{{i}_erate}} remap x",
            f"fix             {i}_sav all ave/time 10 $(v_{i}_out_ps_n/10) ${{{i}_out_ps_n}} v_{i}_strain "
            f"c_thermo_press[3] file {tag}.dat",
            f"run             ${{{i}_n}}",
            f"unfix           {i}_sav", f"unfix           {i}_def", f"unfix           {i}_int",
            f"write_data      {tag}.data nocoeff nofix"]


def restore_lines(ctx: dict, data: str) -> list[str]:
    """``clear`` and the system read again from ``data`` (no new velocities: the data file carries them)."""
    st = ctx.get("settings")
    if st is None or not hasattr(st, "styles"):
        raise KeyError("restoring needs the protocol's Settings (ctx['settings'])")
    extra = f" {st.read_extra}" if getattr(st, "read_extra", "") else ""
    return ["clear", *st.styles, f"read_data       {data}{extra}", f"include         {st.params_file}",
            "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes"]


@dataclass
class Restore(Stage):
    kind: ClassVar[str] = "restore"
    title: ClassVar[str] = "Restore the equilibrated state (clear, read eq.data)"
    schema: ClassVar[Schema] = {}

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        return restore_lines(ctx, EQ_DATA)


@dataclass
class RestoreFrom(Stage):
    """Restore the state another stage wrote: ``clear`` and ``read_data <from_tag>.data`` (the weld's pull starts
    from the end of its weld hold). The tag is the stage's name: ``restore_from`` named "weld_on" reads
    weld_on.data."""
    kind: ClassVar[str] = "restore_from"
    title: ClassVar[str] = "Restore the state a stage wrote (clear, read <name>.data)"
    schema: ClassVar[Schema] = {}

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        if not re.fullmatch(r"\w+", self.name or ""):
            raise ValueError("restore_from is named after the stage whose data it reads (letters, digits, _)")
        return restore_lines(ctx, f"{self.name}.data")


@dataclass
class SettleProduce(Stage):
    """NPT until the density settles, then production (liquid validation, ADR-0028 §7; the charge benchmark's rule).

    At least ``min_ns`` (every block run in pieces of at most 10 ps, so PPPM is set up again as the box shrinks),
    then ``block_ps``
    blocks until two consecutive block-mean densities differ by less than
    ``tol`` (relative), at most ``max_ns``; then ``prod_ns`` of production, thermo every 1 ps by default. The log
    carries the benchmark's markers (``MOLFORGE_EQUIL_BLOCK``, ``MOLFORGE_EQUILIBRATED``,
    ``MOLFORGE_EQUIL_NOT_CONVERGED``, ``MOLFORGE_PRODUCTION_DONE``), which the liquid-validation module reads; the
    time is counted from the start of this stage. Ends with ``final.data``."""
    kind: ClassVar[str] = "settle_produce"
    title: ClassVar[str] = "NPT until the density settles, then production"
    schema: ClassVar[Schema] = {
        "T": (298.15, "K", "temperature"),
        "P": (1.0, "atm", "pressure"),
        "min_ns": (1.0, "ns", "NPT at least this long before the density is tested"),
        "max_ns": (3.0, "ns", "longest NPT: a box not settled by then is flagged"),
        "block_ps": (250.0, "ps", "length of the blocks whose mean densities are compared"),
        "tol": (1.0e-3, "", "settled when two consecutive block means differ by less than this (relative)"),
        "prod_ns": (2.0, "ns", "production after the density settled"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (1000, "steps", "thermo output interval (the analysis reads density and energy from it)"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i = self.id
        return self.var_lines(list(self.schema)) + [
            _steps(i, "min_ns", "1.0e6"), _steps(i, "block_ps", "1000"), _steps(i, "prod_ns", "1.0e6"),
            f"variable        {i}_extra equal round((v_{i}_max_ns-v_{i}_min_ns)*1000/v_{i}_block_ps)",
            "reset_timestep  0",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step time temp press pe ke etotal density vol",
            f"thermo          ${{{i}_thermo_every}}",
            f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} {coupling(ctx)} ${{{i}_P}} "
            f"${{{i}_P}} ${{{i}_Pdamp}}",
            f"variable        {i}_rho equal density",
            f"fix             {i}_blocks all ave/time 10 $(v_{i}_block_ps_n/10) ${{{i}_block_ps_n}} v_{i}_rho",
            f"variable        {i}_bm equal f_{i}_blocks",
            # every block as runs of at most 10 ps, not one: each run sets PPPM up again for the box as it is.
            # A box that shrinks a lot inside one run (UFF liquids packed at low density: D4 0.74 -> 0.91 g/cm3 in
            # 15 ps) leaves PPPM's grid stencil sized for the old box, and LAMMPS stops with "Out of range atoms".
            # Block-length (250 ps) runs were not short enough (2026-12-14); fix ave/time carries across runs
            f"variable        {i}_nmin equal ceil(v_{i}_min_ns*1000/v_{i}_block_ps)",
            f"variable        {i}_m loop ${{{i}_nmin}}",
            f"label           {i}_min",
            *_pieces(f"{i}_pm", f"v_{i}_block_ps", f"{i}_block_ps_n"),
            f"next            {i}_m",
            f"jump            SELF {i}_min",
            f"variable        {i}_prev equal ${{{i}_bm}}",
            f"variable        {i}_k loop ${{{i}_extra}}",
            f"label           {i}_equil",
            *_pieces(f"{i}_pe", f"v_{i}_block_ps", f"{i}_block_ps_n"),
            f"variable        {i}_cur equal ${{{i}_bm}}",
            f"variable        {i}_drift equal abs(v_{i}_cur-v_{i}_prev)/(v_{i}_prev+1.0e-20)",
            f'print           "MOLFORGE_EQUIL_BLOCK step $(step) density ${{{i}_cur}} previous ${{{i}_prev}} drift '
            f'${{{i}_drift}}"',
            f'if              "${{{i}_drift}} < ${{{i}_tol}}" then "jump SELF {i}_settled"',
            f"variable        {i}_prev equal ${{{i}_cur}}",
            f"next            {i}_k",
            f"jump            SELF {i}_equil",
            'print           "MOLFORGE_EQUIL_NOT_CONVERGED step $(step)"',
            f"label           {i}_settled",
            'print           "MOLFORGE_EQUILIBRATED step $(step) time_ps $(time)"',
            f"unfix           {i}_blocks",
            f"run             ${{{i}_prod_ns_n}}",
            'print           "MOLFORGE_PRODUCTION_DONE step $(step)"',
            f"unfix           {i}_int",
            "write_data      final.data nocoeff"]


def _gg_kspace(ctx: dict) -> str:
    """``kspace yes`` (the long-range part of the surface–matrix energy and force) unless the box has no k-space
    solver (``ctx["kspace"]`` False, workflow.protocol_ctx)."""
    return "kspace yes" if (ctx or {}).get("kspace", True) else "kspace no"


def interface_groups(ctx: dict, i: str) -> list[str]:
    """The surface (the box's first ``slab_atoms`` atoms, build/interface.py) and the rest, as LAMMPS groups."""
    n = int(((ctx or {}).get("interface") or {}).get("slab_atoms", 0))
    if n < 1:
        raise KeyError("an interface protocol runs on an interface box: ctx['interface'] gives the slab's atoms")
    return [f"group           {i}_surf id 1:{n}", f"group           {i}_mat subtract all {i}_surf"]


NOISE_FILE = "noise_pilot.dat"
INTERFACE_NOISE_COLUMNS = ("u_cross", "fx_surf")        # after NOISE_COLUMNS, in an interface box's pilot
NOISE_COLUMNS = ("step", "temp", "press", "pxx", "pyy", "pzz", "pxy", "pxz", "pyz", "density", "pe", "vol", "lx",
                 "ly", "lz")


def _pieces(tag: str, ps_var: str, steps_var: str, piece_ps: float = 10.0) -> list[str]:
    """LAMMPS lines that run ``${steps_var}`` steps as ceil(ps / piece_ps) runs of equal length (the last takes the
    remainder), so PPPM is set up again at the start of each: a box that shrinks a lot inside one run leaves atoms
    outside PPPM's grid stencil."""
    return [f"variable        {tag}_n equal ceil({ps_var}/{piece_ps})",
            f"variable        {tag}_len equal floor(v_{steps_var}/v_{tag}_n)",
            f"variable        {tag}_k loop ${{{tag}_n}}",
            f"label           {tag}_piece",
            f"if              \"${{{tag}_k}} == ${{{tag}_n}}\" then \"variable {tag}_this equal "
            f"v_{steps_var}-v_{tag}_len*(v_{tag}_n-1)\" else \"variable {tag}_this equal v_{tag}_len\"",
            f"run             ${{{tag}_this}}",
            f"next            {tag}_k",
            f"jump            SELF {tag}_piece"]


@dataclass
class NoiseSample(Stage):
    """The noise pilot's sampling run (ADR-0028 §4): ``equil_ps`` to settle at T, then ``run_ps`` with the pressure
    tensor, density and potential energy written every ``sample_steps`` steps, instantaneous, into
    ``noise_pilot.dat`` (columns ``NOISE_COLUMNS``). NVT keeps the box (the stress of a strain hold); NPT lets it
    breathe (the density of a Tg step or a liquid)."""
    kind: ClassVar[str] = "noise_sample"
    title: ClassVar[str] = "Noise pilot: sample the fluctuations at T"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "temperature"),
        "P": (1.0, "atm", "pressure (NPT only)"),
        "npt": (0, "", "1 = NPT (density, energy), 0 = NVT (stress at a fixed box)"),
        "equil_ps": (10.0, "ps", "settling before the sampling"),
        "run_ps": (100.0, "ps", "sampled length"),
        "sample_steps": (10, "steps", "one sample every this many steps"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i = self.id
        if int(self.params["npt"]):
            fix = (f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} {coupling(ctx)} "
                   f"${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}}")
        else:
            fix = f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}"
        cols = " ".join(f"v_{i}_{c}" for c in NOISE_COLUMNS[1:])
        extra = []
        if (ctx or {}).get("interface"):                # ADR-0030: the surface–matrix energy and force at rest
            extra = interface_groups(ctx, i) + [
                f"compute         {i}_gg {i}_surf group/group {i}_mat {_gg_kspace(ctx)}",
                f"variable        {i}_u_cross equal c_{i}_gg", f"variable        {i}_fx_surf equal c_{i}_gg[1]"]
            cols += " " + " ".join(f"v_{i}_{c}" for c in INTERFACE_NOISE_COLUMNS)
        return self.var_lines(list(self.schema)) + [
            _steps(i, "equil_ps", "1000"), _steps(i, "run_ps", "1000"),
            f"timestep        ${{{i}_timestep}}",
            fix,
            # both runs in pieces of at most 10 ps: each run sets PPPM up again, so a freshly packed liquid that
            # shrinks fast (UFF trimethyl borate) doesn't stop with "Out of range atoms" (2026-12-14)
            *_pieces(f"{i}_eq", f"v_{i}_equil_ps", f"{i}_equil_ps_n"),
            "reset_timestep  0",
            *[f"variable        {i}_{c} equal {c}" for c in NOISE_COLUMNS[1:]],
            *extra,
            f"fix             {i}_out all ave/time ${{{i}_sample_steps}} 1 ${{{i}_sample_steps}} {cols} "
            f"file {NOISE_FILE}",
            *_pieces(f"{i}_sa", f"v_{i}_run_ps", f"{i}_run_ps_n"),
            f"unfix           {i}_out",
            f"unfix           {i}_int",
            'print           "MOLFORGE_NOISE_PILOT_DONE"']


# --------------------------------------------------------------------------- network mechanics (ADR-0029)
TENSILE_COLUMNS = ("step", "strain", "pxx", "pyy", "pzz", "lx", "ly", "lz")
ELASTIC_COLUMNS = ("step", "pxx", "pyy", "pzz", "pxy", "pxz", "pyz")
SM_COLUMNS = ("step", "phase", "strain", "temp", "pxx", "pyy", "pzz", "lx", "ly", "lz")
SM_PHASES = {2: "deform", 3: "hold", 4: "cool under load", 5: "unload", 6: "reheat", 7: "recover"}


@dataclass
class Uniaxial(Stage):
    """Tension along x at a constant engineering strain rate, the sides (y, z) held at P by the barostat, so they
    contract freely (Poisson's ratio; user, 2026-11-29). ``tensile_<tag>.dat``: the strain, the stress diagonal and
    the box lengths every ``out_ps``; ``<tag>.data`` at the end."""
    kind: ClassVar[str] = "uniaxial"
    title: ClassVar[str] = "Tensile test along x (constant strain rate; sides at P)"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "P": (1.0, "atm", "pressure on the sides (y and z)"),
        "rate": (0.2, "1/ns", "engineering strain rate along x (0.2 /ns = 2e8 /s)"),
        "strain_max": (0.15, "", "the run ends at this strain"),
        "out_ps": (1.0, "ps", "interval of the stress-strain output"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag = self.id, _tag(self)
        if float(self.params["rate"]) <= 0 or float(self.params["strain_max"]) <= 0:
            raise ValueError("a tensile test needs a positive strain rate and maximum strain")
        return self.var_lines(list(self.schema)) + [
            f"variable        {i}_erate equal v_{i}_rate*1.0e-6",                        # 1/ns -> 1/fs
            f"variable        {i}_n equal round(v_{i}_strain_max/(v_{i}_erate*v_{i}_timestep))",
            _steps(i, "out_ps", "1000"),
            f"variable        {i}_lx0 equal $(lx)",
            f"variable        {i}_strain equal (lx-v_{i}_lx0)/v_{i}_lx0",
            f"variable        {i}_lx equal lx",
            f"variable        {i}_ly equal ly",
            f"variable        {i}_lz equal lz",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pxx pyy pzz lx ly lz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0",
            f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} y ${{{i}_P}} ${{{i}_P}} "
            f"${{{i}_Pdamp}} z ${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}}",
            f"fix             {i}_def all deform 1 x erate ${{{i}_erate}} remap x",
            f"fix             {i}_sav all ave/time 10 $(v_{i}_out_ps_n/10) ${{{i}_out_ps_n}} v_{i}_strain "
            f"c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] v_{i}_lx v_{i}_ly v_{i}_lz file tensile_{tag}.dat",
            f"run             ${{{i}_n}}",
            f"unfix           {i}_sav", f"unfix           {i}_def", f"unfix           {i}_int",
            f"write_data      {tag}.data nocoeff nofix"]


@dataclass
class StrainState(Stage):
    """One strained state of the elastic constants (ADR-0029 §2): the equilibrated box (``eq.data``) made triclinic
    and strained by ``strain`` in Voigt component ``comp`` (1-3 normal: a length scaled by 1 + strain; 4 yz, 5 xz,
    6 xy: a tilt of strain x the box length, the engineering shear strain). At T: NVT for ``eq_ps``, then the
    stress tensor every 0.1 ps for ``avg_ps`` into ``elastic_<tag>.dat``. With ``minimise`` = 1: the strained box
    minimised and its stress written once (the result is then "0 K, minimised"; user, 2026-11-29)."""
    kind: ClassVar[str] = "strain_state"
    title: ClassVar[str] = "Strained state for the elastic constants (stress averaged at T, or minimised)"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "comp": (1, "", "Voigt component: 1 xx, 2 yy, 3 zz, 4 yz, 5 xz, 6 xy"),
        "strain": (0.01, "", "the strain applied (signed)"),
        "eq_ps": (20.0, "ps", "NVT at the strained box before the stress is averaged"),
        "avg_ps": (100.0, "ps", "the stress tensor averaged over this, every 0.1 ps"),
        "minimise": (0, "", "1 = minimise the strained box instead (0 K)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag, p = self.id, _tag(self), self.params
        comp = int(p["comp"])
        if comp not in range(1, 7):
            raise ValueError("comp is a Voigt component, 1 to 6")
        st = ctx.get("settings")
        kspace = [ln for ln in getattr(st, "styles", []) if ln.split()[:1] in (["kspace_style"], ["kspace_modify"])]
        out = restore_lines(ctx, EQ_DATA) + self.var_lines(list(self.schema)) + [
            f"variable        {i}_s equal 1+v_{i}_strain",
            "change_box      all triclinic",
            *kspace]                     # LAMMPS: a long-range solver is defined again after the box turns triclinic
        if comp <= 3:
            out.append(f"change_box      all {'xyz'[comp - 1]} scale ${{{i}_s}} remap units box")
        else:
            tilt, length = {4: ("yz", "lz"), 5: ("xz", "lz"), 6: ("xy", "ly")}[comp]
            out += [f"variable        {i}_d equal v_{i}_strain*{length}",
                    f"change_box      all {tilt} delta $(v_{i}_d) remap units box"]
        out += [f"timestep        ${{{i}_timestep}}", f"thermo          ${{{i}_thermo_every}}",
                "thermo_style    custom step temp press pe pxx pyy pzz pxy pxz pyz"]
        if int(p["minimise"]):
            return out + ["min_style       cg", "minimize        1.0e-10 1.0e-10 20000 200000",
                          f'print           "$(step) $(pxx) $(pyy) $(pzz) $(pxy) $(pxz) $(pyz)" file '
                          f"elastic_{tag}.dat screen no"]
        return out + [
            _steps(i, "eq_ps", "1000"), _steps(i, "avg_ps", "1000"),
            "reset_timestep  0",
            f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_eq_ps_n}}",
            f"fix             {i}_sav all ave/time 10 10 100 c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] "
            f"c_thermo_press[4] c_thermo_press[5] c_thermo_press[6] file elastic_{tag}.dat",
            f"run             ${{{i}_avg_ps_n}}",
            f"unfix           {i}_sav", f"unfix           {i}_int"]


@dataclass
class ShapeMemoryCycle(Stage):
    """The shape-memory cycle after the network is equilibrated at T_high (ADR-0029 §3; user, 2026-11-29):
    deform along x to ``strain`` at ``rate`` (phase 2), hold at that strain (3), cool under load to T_low (4),
    unload: x free at P (5), reheat to T_high (6) and recover there (7). The sides are always at P. Pressure by
    ``fix press/berendsen`` on the free directions, the thermostat on the integration group (``statted_REACT`` when
    the exchange runs: bond/react's stabilisation), the same in both jobs. ``sm_<tag>.dat``: the phase, the strain,
    T, the stress diagonal and the box lengths every ``out_ps``."""
    kind: ClassVar[str] = "sm_cycle"
    title: ClassVar[str] = "Shape-memory cycle (deform hot, cool under load, unload, reheat)"
    schema: ClassVar[Schema] = {
        "T_high": (600.0, "K", "above Tg: the deformation and the recovery"),
        "T_low": (300.0, "K", "below Tg: the shape is fixed here"),
        "P": (1.0, "atm", "pressure on the free directions"),
        "strain": (0.30, "", "the programmed strain ε_m along x"),
        "rate": (1.0, "1/ns", "engineering strain rate of the deformation"),
        "hold_ps": (200.0, "ps", "hold at T_high and fixed strain"),
        "cool_ps": (300.0, "ps", "cooling under load (fixed strain) to T_low"),
        "unload_ps": (200.0, "ps", "x free at P, at T_low"),
        "reheat_ps": (300.0, "ps", "heating, free, to T_high"),
        "recover_ps": (500.0, "ps", "free at T_high"),
        "out_ps": (1.0, "ps", "interval of the output"),
        "exchange": (0, "", "1 = the recipe's exchange reactions run through the cycle"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "seed": (7, "", "exchange random seed"),
        "bond_dump_ps": (10.0, "ps", "interval of the dynamic-bond dump (exchange)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "bulk_modulus": (30000.0, "atm", "the Berendsen barostat's bulk modulus (about 3 GPa, a polymer's order): it "
                                         "sets only how fast the pressure is corrected"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def exchange(self) -> bool:
        return int(self.params["exchange"]) == 1

    def _bar(self, dims: str) -> str:
        i = self.id
        parts = " ".join(f"{d} ${{{i}_P}} ${{{i}_P}} ${{{i}_Pdamp}}" for d in dims)
        return f"fix             {i}_bar all press/berendsen {parts} couple none modulus ${{{i}_bulk_modulus}}"

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag = self.id, _tag(self)
        if float(self.params["rate"]) <= 0 or float(self.params["strain"]) <= 0:
            raise ValueError("a shape-memory cycle needs a positive strain and strain rate")
        grp = "statted_REACT" if self.exchange() else "all"
        cols = " ".join([f"v_{i}_phase", f"v_{i}_eps", "c_thermo_temp", "c_thermo_press[1]", "c_thermo_press[2]",
                         "c_thermo_press[3]", f"v_{i}_lx", f"v_{i}_ly", f"v_{i}_lz"])
        out = self.var_lines(list(self.schema)) + [
            f"variable        {i}_erate equal v_{i}_rate*1.0e-6",
            f"variable        {i}_deform_n equal round(v_{i}_strain/(v_{i}_erate*v_{i}_timestep))",
            *[_steps(i, k, "1000") for k in ("hold_ps", "cool_ps", "unload_ps", "reheat_ps", "recover_ps", "out_ps")],
            f"variable        {i}_lx0 equal $(lx)",
            f"variable        {i}_eps equal (lx-v_{i}_lx0)/v_{i}_lx0",          # not _strain: that is the setting
            f"variable        {i}_lx equal lx", f"variable        {i}_ly equal ly", f"variable        {i}_lz equal lz",
            f"variable        {i}_phase equal 2",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pxx pyy pzz lx ly lz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0"]
        if self.exchange():
            x = ctx.get("exchange")
            if not x:
                raise KeyError("a shape-memory cycle with exchange needs the recipe's exchange templates")
            fields = _exchange_fields(x, self.params["prob"], self.params["seed"])
            out += [*x["molecules"], *[ln.format_map(fields) for ln in x["fix"]],
                    _steps(i, "bond_dump_ps", "1000"),
                    f"group           {i}_dyn type {x['dyn_atom_types']}",
                    f"compute         {i}_dynb {i}_dyn property/local batom1 batom2 btype",
                    f"dump            {i}_bdump {i}_dyn local ${{{i}_bond_dump_ps_n}} bonds.{tag}.dump "
                    f"c_{i}_dynb[1] c_{i}_dynb[2] c_{i}_dynb[3]"]
        nvt = f"fix             {i}_int {grp} nvt temp"
        out += [
            f"fix             {i}_sav all ave/time 10 $(v_{i}_out_ps_n/10) ${{{i}_out_ps_n}} {cols} file sm_{tag}.dat",
            f"{nvt} ${{{i}_T_high}} ${{{i}_T_high}} ${{{i}_Tdamp}}",
            self._bar("yz"),
            f"fix             {i}_def all deform 1 x erate ${{{i}_erate}} remap x",
            f"run             ${{{i}_deform_n}}",
            f"unfix           {i}_def",
            f"variable        {i}_phase equal 3",
            f"run             ${{{i}_hold_ps_n}}",
            f"variable        {i}_phase equal 4",
            f"unfix           {i}_int",
            f"{nvt} ${{{i}_T_high}} ${{{i}_T_low}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_cool_ps_n}}",
            f"variable        {i}_phase equal 5",
            f"unfix           {i}_bar",
            self._bar("xyz"),
            f"unfix           {i}_int",
            f"{nvt} ${{{i}_T_low}} ${{{i}_T_low}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_unload_ps_n}}",
            f"variable        {i}_phase equal 6",
            f"unfix           {i}_int",
            f"{nvt} ${{{i}_T_low}} ${{{i}_T_high}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_reheat_ps_n}}",
            f"variable        {i}_phase equal 7",
            f"unfix           {i}_int",
            f"{nvt} ${{{i}_T_high}} ${{{i}_T_high}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_recover_ps_n}}",
            f"unfix           {i}_sav", f"unfix           {i}_bar", f"unfix           {i}_int"]
        if self.exchange():
            out += [f"undump          {i}_bdump", "thermo_style    custom step temp press pe density pxx pyy pzz",
                    f"uncompute       {i}_dynb", f"group           {i}_dyn delete", "unfix           rxn"]
        return out + [f"write_data      sm_{tag}.data nocoeff nofix"]


# --------------------------------------------------------------------------- interfaces (ADR-0030)
ADHESION_COLUMNS = ("step", "u_cross", "pzz", "area")
SLIDE_COLUMNS = ("step", "disp", "force", "pzz", "pxz", "lz")


@dataclass
class InteractionEnergy(Stage):
    """The surface–matrix interaction energy at T (ADR-0030 §2): NVT for ``avg_ps`` with ``compute group/group``
    (its long-range part included) between the surface (the box's first atoms) and the rest, averaged every
    ``out_ps`` into ``adhesion_<tag>.dat`` with pzz and the in-plane area; ``<tag>.data`` at the end."""
    kind: ClassVar[str] = "interaction"
    title: ClassVar[str] = "Surface–matrix interaction energy (NVT; compute group/group with k-space)"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "avg_ps": (500.0, "ps", "the interaction energy averaged over this"),
        "out_ps": (1.0, "ps", "interval of the output (averages)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag = self.id, _tag(self)
        return self.var_lines(list(self.schema)) + interface_groups(ctx, i) + [
            _steps(i, "avg_ps", "1000"), _steps(i, "out_ps", "1000"),
            f"compute         {i}_gg {i}_surf group/group {i}_mat {_gg_kspace(ctx)}",
            f"variable        {i}_area equal lx*ly",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pzz lz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0",
            f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
            f"fix             {i}_sav all ave/time 10 $(v_{i}_out_ps_n/10) ${{{i}_out_ps_n}} c_{i}_gg "
            f"c_thermo_press[3] v_{i}_area file adhesion_{tag}.dat",
            f"run             ${{{i}_avg_ps_n}}",
            f"unfix           {i}_sav", f"unfix           {i}_int", f"uncompute       {i}_gg",
            f"write_data      {tag}.data nocoeff nofix"]


@dataclass
class InterfaceSlide(Stage):
    """Spring-driven sliding of the matrix over the surface along x (ADR-0030 §3; user 2026-11-30).

    **The spring:** F = k·(v·t − Δx), where Δx is the matrix's centre of mass along x relative to the surface's,
    from the unwrapped coordinates (``xcm``), less its start. F is applied to the matrix along +x and −F to the
    surface, each spread over its atoms by mass (``fix addforce`` with per-atom variables), so momentum is conserved.
    The relative displacement never wraps. ``fix smd couple`` was tried first (2026-11-30): it measures the two
    centres' separation by minimum image, so a slide past half the box length wraps.

    **The conditions:** z is held at the normal pressure ``P_normal`` (controlled and reported), and the in-plane
    cell is the crystal's. The thermostat acts on y and z only (``temp/partial 0 1 1``), so the drive along x is not
    damped.

    **The files:** ``slide_<tag>.dat`` holds Δx, F, pzz, pxz and lz every ``out_ps``. ``slide_<tag>.data`` is the end
    state, and ``<tag>_start.data`` the start, for where it slid."""
    kind: ClassVar[str] = "interface_slide"
    title: ClassVar[str] = "Interfacial sliding (spring-driven, constant velocity; normal stress controlled)"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "P_normal": (1.0, "atm", "normal pressure (z) held during the sliding"),
        "v": (1.0, "m/s", "sliding velocity of the spring's end; in every result"),
        "k": (100.0, "kcal/mol/Å²", "spring stiffness; in every result (user 2026-12-03; was 10)"),
        "slide_A": (20.0, "Å", "the run ends when the spring's end has moved this far"),
        "out_ps": (1.0, "ps", "interval of the output (averages)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (10000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, tag = self.id, _tag(self)
        if float(self.params["v"]) <= 0 or float(self.params["slide_A"]) <= 0 or float(self.params["k"]) <= 0:
            raise ValueError("sliding needs a positive velocity, distance and spring stiffness")
        return self.var_lines(list(self.schema)) + interface_groups(ctx, i) + [
            f"variable        {i}_vel equal v_{i}_v*1.0e-5",                          # m/s -> Å/fs
            f"variable        {i}_n equal round(v_{i}_slide_A/(v_{i}_vel*v_{i}_timestep))",
            _steps(i, "out_ps", "1000"),
            f"write_data      {tag}_start.data nocoeff nofix",
            f"variable        {i}_r0 equal $(xcm({i}_mat,x)-xcm({i}_surf,x))",
            f"variable        {i}_Mm equal $(mass({i}_mat))",
            f"variable        {i}_Ms equal $(mass({i}_surf))",
            f"compute         {i}_tp all temp/partial 0 1 1",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step temp press pe density pzz pxz lz",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0",
            f"variable        {i}_disp equal xcm({i}_mat,x)-xcm({i}_surf,x)-v_{i}_r0",
            f"variable        {i}_force equal v_{i}_k*(v_{i}_vel*step*v_{i}_timestep-v_{i}_disp)",
            f"variable        {i}_fm atom v_{i}_force*mass/v_{i}_Mm",
            f"variable        {i}_fs atom -v_{i}_force*mass/v_{i}_Ms",
            f"variable        {i}_lz equal lz",
            f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} z ${{{i}_P_normal}} "
            f"${{{i}_P_normal}} ${{{i}_Pdamp}}",
            f"fix_modify      {i}_int temp {i}_tp",
            f"fix             {i}_pm {i}_mat addforce v_{i}_fm 0.0 0.0",
            f"fix             {i}_ps {i}_surf addforce v_{i}_fs 0.0 0.0",
            f"fix             {i}_sav all ave/time 10 $(v_{i}_out_ps_n/10) ${{{i}_out_ps_n}} v_{i}_disp v_{i}_force "
            f"c_thermo_press[3] c_thermo_press[5] v_{i}_lz file slide_{tag}.dat",
            f"run             ${{{i}_n}}",
            f"unfix           {i}_sav", f"unfix           {i}_ps", f"unfix           {i}_pm", f"unfix           {i}_int",
            f"uncompute       {i}_tp",
            f"write_data      slide_{tag}.data nocoeff nofix"]


EXPANSION_FILE = "expansion_{k}.dat"      # one per temperature, k from 0 (the lowest)


@dataclass
class ExpansionSteps(Stage):
    """Thermal expansion at equilibrium (ADR-0031 §2; user 2026-12-03): NPT at each of ``n_T`` temperatures from
    ``T_low`` up to ``T_high``, an equilibration then a sampled window at each, the volume and the box lengths written
    to ``expansion_<k>.dat``. Anisotropic NPT by default, so each axis has its own α."""
    kind: ClassVar[str] = "expansion_steps"
    title: ClassVar[str] = "Thermal expansion (NPT at each temperature, heating; volume and box lengths sampled)"
    schema: ClassVar[Schema] = {
        "T_low": (250.0, "K", "first (lowest) temperature"),
        "T_high": (370.0, "K", "last (highest) temperature"),
        "n_T": (5, "", "number of temperatures, evenly spaced"),
        "equil_ps": (200.0, "ps", "NPT at each temperature before its sampled window"),
        "avg_ps": (500.0, "ps", "NPT at each temperature over which the volume and box lengths are sampled"),
        "out_ps": (1.0, "ps", "interval of the averaged samples in expansion_<k>.dat"),
        "aniso": (1, "", "1 = anisotropic NPT (each axis its own pressure control, so α per axis); 0 = the box's own "
                         "coupling"),
        "P": (1.0, "atm", "pressure"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (5000, "steps", "thermo output interval"),
    }

    def temperatures(self) -> list[float]:
        p = self.params
        lo, hi, n = float(p["T_low"]), float(p["T_high"]), int(p["n_T"])
        if n < 2 or hi <= lo:
            raise ValueError("thermal expansion needs at least two temperatures and T_high above T_low")
        return [lo + (hi - lo) * k / (n - 1) for k in range(n)]

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i = self.id
        bar = "aniso" if int(self.params["aniso"]) else coupling(ctx)
        out = self.var_lines(list(self.schema)) + [
            _steps(i, "equil_ps", "1000"), _steps(i, "avg_ps", "1000"), _steps(i, "out_ps", "1000"),
            f"variable        {i}_vol equal vol",
            f"variable        {i}_lx equal lx",
            f"variable        {i}_ly equal ly",
            f"variable        {i}_lz equal lz",
            f"timestep        ${{{i}_timestep}}",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0"]
        for k, t in enumerate(self.temperatures()):
            out += [f"# ---- {t:g} K",
                    f"fix             {i}_int all npt temp {t!r} {t!r} ${{{i}_Tdamp}} {bar} ${{{i}_P}} ${{{i}_P}} "
                    f"${{{i}_Pdamp}}",
                    f"run             ${{{i}_equil_ps_n}}",
                    f"fix             {i}_av all ave/time 10 $(v_{i}_out_ps_n/10) ${{{i}_out_ps_n}} c_thermo_temp "
                    f"v_{i}_vol v_{i}_lx v_{i}_ly v_{i}_lz file {EXPANSION_FILE.format(k=k)}",
                    f"run             ${{{i}_avg_ps_n}}",
                    f"unfix           {i}_av",
                    f"unfix           {i}_int"]
        return out + ["write_data      expansion_end.data nocoeff nofix"]


SHEAR_FILE = "shear.dat"          # the five shear components of the pressure tensor, instantaneous (ADR-0033)
COM_FILE = "com.dat"              # every molecule's centre of mass, unwrapped (ADR-0033)
SHEAR_COLUMNS = ("pxy", "pxz", "pyz", "(pxx-pyy)/2", "(pyy-pzz)/2")
DIPOLE_FILE = "dipole.dat"        # the box's total dipole moment (e·Å), instantaneous (ADR-0034 §2)
HEATFLUX_FILE = "heatflux.dat"    # the heat flux with the centroid stress (energy·velocity), instantaneous (ADR-0034 §1)
NKTV2P_REAL = 68568.415           # LAMMPS's force->nktv2p in real units: atm·Å³ per kcal/mol


@dataclass
class TransportProduce(Stage):
    """Transport at a fixed volume (ADR-0033; user 2026-12-03): NPT for ``vol_ps`` with the volume averaged, the box
    scaled to that mean volume, NVT for ``nvt_ps``, then an NVT production of ``prod_ns`` that writes, as asked:

    * ``shear.dat``: P_xy, P_xz, P_yz, (P_xx − P_yy)/2, (P_yy − P_zz)/2 (atm), instantaneous every ``shear_every``
      steps, for the Green–Kubo integral of the shear viscosity;
    * ``com.dat``: every molecule's centre of mass (unwrapped with the image flags, Å) every ``com_ps``, for the
      molecules' mean-square displacement;
    * ``dipole.dat``: the box's total dipole moment M (e·Å, unwrapped coordinates) every ``dipole_every`` steps, for
      the dielectric constant from its fluctuations (ADR-0034 §2);
    * ``heatflux.dat``: the heat flux J·V ((kcal/mol)·Å/fs) every ``heatflux_every`` steps with the centroid stress
      (correct for angle, dihedral and improper terms; the k-space part from the ordinary per-atom stress, since
      this LAMMPS's pppm has no centroid form), for the Green–Kubo thermal conductivity (ADR-0034 §1). The
      production then runs NVE, as Green–Kubo needs Newtonian dynamics.

    The log carries ``MOLFORGE_TRANSPORT_VOLUME`` (the volume the production runs at) and ``MOLFORGE_TRANSPORT_DONE``.
    Ends with ``transport_end.data``."""
    kind: ClassVar[str] = "transport_produce"
    title: ClassVar[str] = "Transport: the volume averaged under NPT, then an NVT production"
    schema: ClassVar[Schema] = {
        "T": (298.15, "K", "temperature"),
        "P": (1.0, "atm", "pressure of the NPT that sets the volume"),
        "vol_ps": (200.0, "ps", "NPT over which the volume is averaged; the box is then scaled to that mean"),
        "nvt_ps": (50.0, "ps", "NVT at the mean volume before the production"),
        "prod_ns": (2.0, "ns", "NVT production"),
        "shear_every": (2, "steps", "the shear components every this many steps, instantaneous (0 = not written)"),
        "com_ps": (0.0, "ps", "the molecules' centres of mass every this many ps (0 = not written)"),
        "dipole_every": (0, "steps", "the box's total dipole moment every this many steps (0 = not written)"),
        "heatflux_every": (0, "steps", "the heat flux (centroid stress) every this many steps, NVE (0 = not written)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (1000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i = self.id
        shear, com = int(self.params["shear_every"]), float(self.params["com_ps"])
        dip, heat = int(self.params.get("dipole_every", 0)), int(self.params.get("heatflux_every", 0))
        if shear <= 0 and com <= 0 and dip <= 0 and heat <= 0:
            raise ValueError("the transport production writes nothing: set shear_every, com_ps, dipole_every or "
                             "heatflux_every")
        out = self.var_lines(list(self.schema)) + [
            _steps(i, "vol_ps", "1000"), _steps(i, "nvt_ps", "1000"), _steps(i, "prod_ns", "1.0e6"),
            "reset_timestep  0",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step time temp press pe ke etotal density vol",
            f"thermo          ${{{i}_thermo_every}}",
            f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} {coupling(ctx)} ${{{i}_P}} "
            f"${{{i}_P}} ${{{i}_Pdamp}}",
            f"variable        {i}_v equal vol",
            f"fix             {i}_vav all ave/time 10 $(v_{i}_vol_ps_n/10) ${{{i}_vol_ps_n}} v_{i}_v",
            f"run             ${{{i}_vol_ps_n}}",
            f"variable        {i}_vmean equal $(f_{i}_vav)",
            f"unfix           {i}_vav",
            f"unfix           {i}_int",
            f"variable        {i}_f equal $((v_{i}_vmean/vol)^(1.0/3.0))",
            f"change_box      all x scale ${{{i}_f}} y scale ${{{i}_f}} z scale ${{{i}_f}} remap",
            f'print           "MOLFORGE_TRANSPORT_VOLUME $(vol) A3 (the NPT mean ${{{i}_vmean}})"',
            f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_nvt_ps_n}}",
            "reset_timestep  0"]
        if shear > 0:
            out += [f"variable        {i}_s1 equal pxy", f"variable        {i}_s2 equal pxz",
                    f"variable        {i}_s3 equal pyz", f"variable        {i}_s4 equal 0.5*(pxx-pyy)",
                    f"variable        {i}_s5 equal 0.5*(pyy-pzz)",
                    f"fix             {i}_shear all ave/time {shear} 1 {shear} v_{i}_s1 v_{i}_s2 v_{i}_s3 v_{i}_s4 "
                    f"v_{i}_s5 file {SHEAR_FILE} format \" %.8g\""]
        if com > 0:
            out += [_steps(i, "com_ps", "1000"),
                    f"compute         {i}_mol all chunk/atom molecule",
                    f"compute         {i}_com all com/chunk {i}_mol",
                    f"fix             {i}_comf all ave/time ${{{i}_com_ps_n}} 1 ${{{i}_com_ps_n}} c_{i}_com[*] "
                    f"file {COM_FILE} mode vector format \" %.5f\""]
        if dip > 0:                      # unwrapped coordinates: each whole molecule's dipole (a neutral box)
            out += [f"compute         {i}_dip all dipole",
                    f"fix             {i}_dipf all ave/time {dip} 1 {dip} c_{i}_dip[1] c_{i}_dip[2] c_{i}_dip[3] "
                    f"file {DIPOLE_FILE} format \" %.8g\""]
        if heat > 0:                     # Green-Kubo needs Newtonian dynamics: the production runs NVE
            # the centroid stress for the pair and bonded terms; this LAMMPS's pppm has no centroid form, so the
            # k-space part is the ordinary per-atom stress, -sum S_k v / nktv2p (real units), added beside
            out += [f"compute         {i}_ke all ke/atom", f"compute         {i}_pe all pe/atom",
                    f"compute         {i}_st all centroid/stress/atom NULL pair bond angle dihedral improper fix",
                    f"compute         {i}_flux all heat/flux {i}_ke {i}_pe {i}_st",
                    f"compute         {i}_sk all stress/atom NULL kspace",
                    f"variable        {i}_kx atom -(c_{i}_sk[1]*vx+c_{i}_sk[4]*vy+c_{i}_sk[5]*vz)/{NKTV2P_REAL}",
                    f"variable        {i}_ky atom -(c_{i}_sk[4]*vx+c_{i}_sk[2]*vy+c_{i}_sk[6]*vz)/{NKTV2P_REAL}",
                    f"variable        {i}_kz atom -(c_{i}_sk[5]*vx+c_{i}_sk[6]*vy+c_{i}_sk[3]*vz)/{NKTV2P_REAL}",
                    f"compute         {i}_jk all reduce sum v_{i}_kx v_{i}_ky v_{i}_kz",
                    f"variable        {i}_jx equal c_{i}_flux[1]+c_{i}_jk[1]",
                    f"variable        {i}_jy equal c_{i}_flux[2]+c_{i}_jk[2]",
                    f"variable        {i}_jz equal c_{i}_flux[3]+c_{i}_jk[3]",
                    f"fix             {i}_heatf all ave/time {heat} 1 {heat} v_{i}_jx v_{i}_jy v_{i}_jz "
                    f"file {HEATFLUX_FILE} format \" %.8g\"",
                    f"unfix           {i}_int", f"fix             {i}_int all nve"]
        out += [f"run             ${{{i}_prod_ns_n}}",
                'print           "MOLFORGE_TRANSPORT_DONE step $(step) volume $(vol) T $(temp)"']
        if shear > 0:
            out.append(f"unfix           {i}_shear")
        if com > 0:
            out.append(f"unfix           {i}_comf")
        if dip > 0:
            out.append(f"unfix           {i}_dipf")
        if heat > 0:
            out.append(f"unfix           {i}_heatf")
        return out + [f"unfix           {i}_int", "write_data      transport_end.data nocoeff nofix"]


RNEMD_PROFILE = "rnemd_profile.dat"     # the temperature of each slab along z, block-averaged (ADR-0034 §1)
RNEMD_ENERGY = "rnemd_energy.dat"       # the kinetic energy the swaps have moved, cumulative (kcal/mol)
SLAB_PRESSURE = "slab_pressure.dat"     # P_xx, P_yy, P_zz (atm), block-averaged (ADR-0034 §3)
SLAB_DENSITY = "slab_density.dat"       # the mass density along z (g/cm³), block-averaged


def _fixed_volume(i: str, ctx: dict) -> list[str]:
    """NPT for ``vol_ps`` with the volume averaged, then the box scaled to that mean (as ``TransportProduce``)."""
    return [f"fix             {i}_int all npt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}} {coupling(ctx)} ${{{i}_P}} "
            f"${{{i}_P}} ${{{i}_Pdamp}}",
            f"variable        {i}_v equal vol",
            f"fix             {i}_vav all ave/time 10 $(v_{i}_vol_ps_n/10) ${{{i}_vol_ps_n}} v_{i}_v",
            f"run             ${{{i}_vol_ps_n}}",
            f"variable        {i}_vmean equal $(f_{i}_vav)",
            f"unfix           {i}_vav",
            f"unfix           {i}_int",
            f"variable        {i}_f equal $((v_{i}_vmean/vol)^(1.0/3.0))",
            f"change_box      all x scale ${{{i}_f}} y scale ${{{i}_f}} z scale ${{{i}_f}} remap"]


@dataclass
class RnemdProduce(Stage):
    """Thermal conductivity by reverse non-equilibrium MD (ADR-0034 §1; Müller-Plathe, J. Chem. Phys. 1997, 106, 6082):
    the volume averaged under NPT and the box scaled to it, the box repeated ``n_z`` times along z (``replicate``), NVT,
    then NVE with ``fix thermal/conductivity``: every ``swap_every`` steps the hottest atom of the bottom slab trades
    its velocity with the coldest atom of the middle slab, which drives a heat flux both ways along z.

    * ``rnemd_profile.dat``: the temperature of each of ``n_bins`` slabs (the swap's own slabs), every ``block_ps``;
    * ``rnemd_energy.dat``: the kinetic energy moved so far (kcal/mol), every first multiple of ``swap_every`` at or
      past ``block_ps`` (LAMMPS reads the swap fix's energy only on swap steps).

    The first ``steady_ps`` of the swaps reach the steady state; the analysis drops them. The log carries
    ``MOLFORGE_RNEMD_BOX`` (lx, ly, lz) and ``MOLFORGE_RNEMD_DONE``. Ends with ``rnemd_end.data``."""
    kind: ClassVar[str] = "rnemd_produce"
    title: ClassVar[str] = "Thermal conductivity: reverse non-equilibrium MD (swaps along z)"
    schema: ClassVar[Schema] = {
        "T": (298.15, "K", "temperature"),
        "P": (1.0, "atm", "pressure of the NPT that sets the volume"),
        "vol_ps": (200.0, "ps", "NPT over which the volume is averaged; the box is then scaled to that mean"),
        "n_z": (3, "", "copies of the box along z (rNEMD needs a long box)"),
        "nvt_ps": (50.0, "ps", "NVT of the long box before the swaps"),
        "steady_ps": (1000.0, "ps", "swaps until the profile is steady (dropped by the analysis)"),
        "prod_ns": (2.0, "ns", "swaps averaged"),
        "swap_every": (1500, "steps", "one velocity swap every this many steps (sets the flux; ΔT goes as 1/swap_every)"),
        "n_bins": (20, "", "slabs along z (even)"),
        "block_ps": (100.0, "ps", "the profile is written every this many ps (the energy at the next swap step)"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "Pdamp": (1000.0, "fs", "barostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (1000, "steps", "thermo output interval"),
        "bond_periodic": (0, "", "1: replicate by minimum-image bonds (replicate bond/periodic), for a network whose "
                                 "bonds wrap the box: its image flags cannot all be consistent, and plain replicate "
                                 "then splits bonds between copies (epoxy smoke test, 2026-12-07)"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i = self.id
        nb = int(self.params["n_bins"])
        if nb < 6 or nb % 2:
            raise ValueError("rNEMD needs an even number of slabs, at least 6")
        if int(self.params["n_z"]) < 1:
            raise ValueError("n_z: at least 1")
        return self.var_lines(list(self.schema)) + [
            _steps(i, "vol_ps", "1000"), _steps(i, "nvt_ps", "1000"), _steps(i, "steady_ps", "1000"),
            _steps(i, "prod_ns", "1.0e6"), _steps(i, "block_ps", "1000"),
            "reset_timestep  0",
            f"timestep        ${{{i}_timestep}}",
            "thermo_style    custom step time temp press pe ke etotal density vol",
            f"thermo          ${{{i}_thermo_every}}",
            *_fixed_volume(i, ctx),
            f"replicate       1 1 ${{{i}_n_z}}" + (" bond/periodic" if int(self.params["bond_periodic"]) else ""),
            'print           "MOLFORGE_RNEMD_BOX $(lx) $(ly) $(lz)"',
            f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_nvt_ps_n}}",
            f"unfix           {i}_int",
            "reset_timestep  0",
            f"fix             {i}_int all nve",
            f"compute         {i}_bins all chunk/atom bin/1d z lower $(1.0/v_{i}_n_bins) units reduced",
            f"compute         {i}_ke all ke/atom",
            f"variable        {i}_tat atom c_{i}_ke/(1.5*0.0019872041)",
            # the profile before the swaps (fixes act in the order defined): it samples velocities before a swap
            f"fix             {i}_prof all ave/chunk 10 $(v_{i}_block_ps_n/10) ${{{i}_block_ps_n}} {i}_bins v_{i}_tat "
            f"file {RNEMD_PROFILE}",
            f"fix             {i}_swap all thermal/conductivity ${{{i}_swap_every}} z ${{{i}_n_bins}}",
            f"variable        {i}_e equal f_{i}_swap",
            # the swap fix updates its energy only on swap steps: LAMMPS refuses to read it on any other step, so the
            # energy is written every first multiple of swap_every at or past one block (1500 into 100000 does not
            # divide; the cluster runs of 2026-12-06 stopped at the first block)
            f"variable        {i}_e_n equal ceil(v_{i}_block_ps_n/v_{i}_swap_every)*v_{i}_swap_every",
            f"fix             {i}_en all ave/time ${{{i}_e_n}} 1 ${{{i}_e_n}} v_{i}_e file {RNEMD_ENERGY}",
            f"run             $(v_{i}_steady_ps_n+v_{i}_prod_ns_n)",
            'print           "MOLFORGE_RNEMD_DONE step $(step) T $(temp)"',
            f"unfix           {i}_en", f"unfix           {i}_prof", f"unfix           {i}_swap",
            f"unfix           {i}_int", "write_data      rnemd_end.data nocoeff nofix"]


def _slab_styles(ctx: dict, pppm_disp: bool) -> list[str]:
    """The pair and k-space lines of the slab: the system's pair style with Ewald-summed dispersion (``pppm/disp``,
    ``lj/long/coul/long``), or the same cutoff with the tail correction removed (a slab is not homogeneous)."""
    st = ctx.get("settings")
    styles = list(getattr(st, "styles", []) or [])
    pair = next((ln.split(None, 1)[1] for ln in styles if ln.split() and ln.split()[0] == "pair_style"), "")
    mod = next((ln.split(None, 1)[1] for ln in styles if ln.split() and ln.split()[0] == "pair_modify"), "")
    params = getattr(st, "params_file", "")
    toks = pair.split()
    if not toks or toks[0] != "lj/cut/coul/long":
        raise ValueError(f"surface tension needs a lj/cut/coul/long system (the box's pair style is {pair!r})")
    cut = " ".join(toks[1:3]) if len(toks) > 1 else "10.0"           # the LJ cutoff, and the Coulomb one if given
    mix = re.search(r"mix\s+(\w+)", mod)
    mix = f"mix {mix.group(1)}" if mix else "mix geometric"
    if pppm_disp:
        out = [f"pair_style      lj/long/coul/long long long {cut}", f"pair_modify     {mix}"]
        ks = ["kspace_style    pppm/disp 1.0e-4", f"kspace_modify   {PPPM_DISP_MODIFY}"]
    else:
        out = [f"pair_style      lj/cut/coul/long {cut}", f"pair_modify     {mix} tail no"]
        ks = ["kspace_style    pppm 1.0e-4"]
    return out + ([f"include         {params}"] if params else []) + ks


@dataclass
class SlabProduce(Stage):
    """Surface tension of a liquid (ADR-0034 §3; Kirkwood and Buff 1949): the settled liquid box made into a slab with
    two free surfaces, then NVT. The box is repeated along z until it is ``min_thickness`` thick, every molecule is made whole with its centre inside the box, the box is lengthened by
    ``vacuum`` times its height on each side along z (in that order: a molecule just outside the old box would
    otherwise be wrapped across it), the dispersion switched to ``pppm/disp`` (or the cutoff without the tail), NVT
    for ``equil_ps``, then ``prod_ns`` written:

    * ``slab_pressure.dat``: P_xx, P_yy, P_zz (atm), each a mean over ``block_ps``; γ = (L_z/2)⟨P_zz − (P_xx+P_yy)/2⟩;
    * ``slab_density.dat``: the mass density in 1 Å slabs along z, every ``block_ps``.

    The log carries ``MOLFORGE_SLAB_BOX`` (lx, ly, lz) and ``MOLFORGE_SLAB_DONE``. Ends with ``slab_end.data``."""
    kind: ClassVar[str] = "slab_produce"
    title: ClassVar[str] = "Surface tension: a slab with two free surfaces"
    schema: ClassVar[Schema] = {
        "T": (298.15, "K", "temperature"),
        "min_thickness": (45.0, "Å", "the box is repeated along z until the liquid is at least this thick (ADR-0034: "
                                    "a slab of at least 4 nm)"),
        "vacuum": (1.0, "", "vacuum on each side, in heights of the liquid slab (1 = the box three times as tall)"),
        "pppm_disp": (1, "", "1: Ewald-summed dispersion (pppm/disp, recommended); 0: the cutoff without the tail "
                             "correction (labelled)"),
        "equil_ps": (500.0, "ps", "NVT of the slab before the averages"),
        "prod_ns": (2.0, "ns", "NVT averaged"),
        "block_ps": (10.0, "ps", "the pressures and the density profile are written every this many ps"),
        "Tdamp": (100.0, "fs", "thermostat damping time"),
        "timestep": (1.0, "fs", "integration timestep"),
        "thermo_every": (1000, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i = self.id
        styles = _slab_styles(ctx, bool(int(self.params["pppm_disp"])))
        return self.var_lines(list(self.schema)) + [
            _steps(i, "equil_ps", "1000"), _steps(i, "prod_ns", "1.0e6"), _steps(i, "block_ps", "1000"),
            "reset_timestep  0",
            f"timestep        ${{{i}_timestep}}",
            f"thermo          ${{{i}_thermo_every}}",
            # a slab at least min_thickness thick: the settled box repeated along z
            f"variable        {i}_nz equal ceil(v_{i}_min_thickness/lz)",
            f"replicate       1 1 ${{{i}_nz}}",
            # every molecule whole, its centre of mass inside the box along z
            f"compute         {i}_mol all chunk/atom molecule",
            f"compute         {i}_com all com/chunk {i}_mol",
            f"compute         {i}_cz all chunk/spread/atom {i}_mol c_{i}_com[3]",
            f"compute         {i}_zu all property/atom zu",
            f"variable        {i}_zw atom c_{i}_zu-lz*floor((c_{i}_cz-zlo)/lz)",
            f"fix             {i}_keep all store/state 0 v_{i}_zw",
            "run             0",
            f"variable        {i}_z atom f_{i}_keep",
            f"variable        {i}_lo equal $(zlo-v_{i}_vacuum*lz)",
            f"variable        {i}_hi equal $(zhi+v_{i}_vacuum*lz)",
            f"change_box      all z final ${{{i}_lo}} ${{{i}_hi}} units box",
            f"set             group all z v_{i}_z",
            "set             group all image NULL NULL 0",
            f"unfix           {i}_keep",
            *styles,
            "thermo_style    custom step time temp press pe pxx pyy pzz lz",
            'print           "MOLFORGE_SLAB_BOX $(lx) $(ly) $(lz)"',
            f"fix             {i}_int all nvt temp ${{{i}_T}} ${{{i}_T}} ${{{i}_Tdamp}}",
            f"run             ${{{i}_equil_ps_n}}",
            "reset_timestep  0",
            f"variable        {i}_pxx equal pxx", f"variable        {i}_pyy equal pyy",
            f"variable        {i}_pzz equal pzz",
            f"fix             {i}_pr all ave/time 10 $(v_{i}_block_ps_n/10) ${{{i}_block_ps_n}} v_{i}_pxx v_{i}_pyy "
            f"v_{i}_pzz file {SLAB_PRESSURE}",
            f"compute         {i}_zb all chunk/atom bin/1d z lower 1.0 units box",
            f"fix             {i}_dens all ave/chunk 10 $(v_{i}_block_ps_n/10) ${{{i}_block_ps_n}} {i}_zb density/mass "
            f"file {SLAB_DENSITY}",
            f"run             ${{{i}_prod_ns_n}}",
            'print           "MOLFORGE_SLAB_DONE step $(step) T $(temp)"',
            f"unfix           {i}_dens", f"unfix           {i}_pr", f"unfix           {i}_int",
            "write_data      slab_end.data nocoeff nofix"]

SPECIES_FILE, PYRO_TEMP = "species.out", "pyro_temp.dat"


@dataclass
class ReaxPyrolysis(Stage):
    """ReaxFF thermal degradation (ADR-0052 §2): heated from ``T_start`` to ``T_end`` in ``ramp_ps`` (0 = start at
    ``T_end``; with ``velocity_seed`` the velocities are first drawn at ``T_end``, as Li et al. 2021 reset them), then
    held ``hold_ps``. ``fix reaxff/species`` writes the molecules every ``species_every`` steps (bond-order cutoff 0.3,
    LAMMPS's default; bond orders averaged over the last 20 steps, 4 samples 5 steps apart: LAMMPS stops neighbour
    rebuilds over the averaging window and rebuilds every 20 steps without the distance check, so a short window
    keeps that safe at 3,000 K) and the temperature goes to ``pyro_temp.dat`` at the same interval. Thermostat: Nosé–Hoover
    (``thermostat`` 0), or a hold under the quantum thermal bath (1: ``fix qtb`` with ``fix nve``, Dammak et al. 2009,
    as Li et al. 2021: damping 200 fs, cutoff 0.6 fs⁻¹, 100 frequency bins), which has no ramp. Times count from the
    stage's start."""
    kind: ClassVar[str] = "reax_pyrolysis"
    title: ClassVar[str] = "Thermal degradation (ReaxFF: species against T)"
    schema: ClassVar[Schema] = {
        "T_start": (300.0, "K", "temperature at the start of the ramp"),
        "T_end": (3000.0, "K", "temperature at the end of the ramp, then held"),
        "ramp_ps": (270.0, "ps", "NVT ramp from T_start to T_end (0 = none)"),
        "hold_ps": (0.0, "ps", "NVT hold at T_end"),
        "Tdamp": (25.0, "fs", "thermostat damping time (100 steps at 0.25 fs)"),
        "timestep": (0.25, "fs", "integration timestep (ReaxFF: 0.1-0.25 fs)"),
        "species_every": (400, "steps", "species and temperature interval (a multiple of 20)"),
        "thermo_every": (4000, "steps", "thermo output interval"),
        # written only when used, so the scripts without them are unchanged
        "velocity_seed": (0, "", "draw the velocities at T_end first with this seed (0 = keep them)"),
        "thermostat": (0, "", "0 = Nosé–Hoover; 1 = quantum thermal bath (fix qtb; a hold only)"),
        "qtb_damp": (200.0, "fs", "quantum thermal bath: damping time"),
        "qtb_f_max": (0.6, "1/fs", "quantum thermal bath: cutoff frequency"),
        "qtb_N_f": (100, "", "quantum thermal bath: frequency bins"),
    }

    def qtb(self) -> bool:
        return int(self.params.get("thermostat", 0)) == 1

    def body(self, ctx: dict) -> list[str]:
        _real_units(ctx, self)
        i, p = self.id, self.params
        n = int(p["species_every"])
        if n < 100 or n % 20:
            raise ValueError("species_every must be a multiple of 20 and at least 100 steps")
        if self.qtb() and float(p["ramp_ps"]) > 0:
            raise ValueError("the quantum thermal bath holds one temperature: set ramp_ps to 0")
        if self.qtb() and not int(p.get("velocity_seed", 0)):
            raise ValueError("the quantum thermal bath needs a velocity_seed (its random forces are seeded from it)")
        names = [k for k in self.schema if not k.startswith("qtb_") and k not in ("velocity_seed", "thermostat")]
        names += (["velocity_seed"] if int(p.get("velocity_seed", 0)) else []) + (
            ["thermostat", "qtb_damp", "qtb_f_max", "qtb_N_f"] if self.qtb() else [])
        elements = ctx.get("type_elements", "")
        out = self.var_lines(names) + [
            _steps(i, "ramp_ps", "1000"), _steps(i, "hold_ps", "1000"),
            f"timestep        ${{{i}_timestep}}",
            f"thermo          ${{{i}_thermo_every}}",
            "reset_timestep  0"]
        if int(p.get("velocity_seed", 0)):
            out.append(f"velocity        all create ${{{i}_T_end}} ${{{i}_velocity_seed}} mom yes rot yes dist gaussian")
        out += [f"fix             {i}_spec all reaxff/species 5 4 ${{{i}_species_every}} "
                f"{SPECIES_FILE}" + (f" element {elements}" if elements else ""),
                f"fix             {i}_temp all ave/time 10 $(v_{i}_species_every/10) ${{{i}_species_every}} "
                f"c_thermo_temp file {PYRO_TEMP}"]
        if float(p["ramp_ps"]) > 0:
            out += [f"fix             {i}_int all nvt temp ${{{i}_T_start}} ${{{i}_T_end}} ${{{i}_Tdamp}}",
                    f"run             ${{{i}_ramp_ps_n}}",
                    f"unfix           {i}_int"]
        if float(p["hold_ps"]) > 0 and self.qtb():
            out += [f"fix             {i}_int all nve",
                    f"fix             {i}_qtb all qtb temp ${{{i}_T_end}} damp ${{{i}_qtb_damp}} seed "
                    f"$(v_{i}_velocity_seed+7) f_max ${{{i}_qtb_f_max}} N_f ${{{i}_qtb_N_f}}",
                    f"run             ${{{i}_hold_ps_n}}",
                    f"unfix           {i}_qtb",
                    f"unfix           {i}_int"]
        elif float(p["hold_ps"]) > 0:
            out += [f"fix             {i}_int all nvt temp ${{{i}_T_end}} ${{{i}_T_end}} ${{{i}_Tdamp}}",
                    f"run             ${{{i}_hold_ps_n}}",
                    f"unfix           {i}_int"]
        out += [f"unfix           {i}_temp", f"unfix           {i}_spec",
                'print           "MOLFORGE_PYRO_DONE step $(step) T $(temp)"',
                "write_data      pyro_end.data nocoeff nofix"]
        return out


for _c in (HeatEquilibrate, CoolScan, StrainHold, CreepHold, Restore, WeldHold, Pull, RestoreFrom, SettleProduce,
           NoiseSample, Uniaxial, StrainState, ShapeMemoryCycle, InteractionEnergy, InterfaceSlide,
           ExpansionSteps, TransportProduce, RnemdProduce, SlabProduce, ReaxPyrolysis):
    STAGE_TYPES[_c.kind] = _c
