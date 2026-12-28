"""Ready-made pipelines (ADR-0026 §3) and the pipeline MolForge opens for a job folder.

* ``for_job(folder)``: what the Analyze view shows when a job is opened. A trajectory dump gives a dump source with
  the job's input data file (its topology), its bond dumps and its log. A cure without a trajectory gives its bonds
  over time (``TopologySource``). A run with only a log gives the log, and the data file when there is one.
* ``density_and_thermo(folder)``: the Phase 1 view's density plot.
* ``free_volume_against_T(folder)``: for a Tg run, free volume at each temperature step of its cooling scan, from the
  scan's atom snapshots, beside the density against T. A scan written without snapshots is refused, with the setting
  that turns them on.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .frame import Table
from .modifiers import FreeVolume, ThermoSeries
from .pipeline import Modifier, Pipeline, register
from .sources import DumpSource, LogSource, Source, TopologySource

PRESETS = ("Density and thermo", "Free volume against T")


class PresetError(ValueError):
    pass


def _script(folder: Path) -> Path | None:
    for name in ("in.protocol", "in.cure", "in.lammps"):
        if (folder / name).exists():
            return folder / name
    found = sorted(folder.glob("in.*"))
    return found[0] if found else None


def input_data(folder: Path) -> Path | None:
    """The data file the job's input script reads first, else the data file in the folder."""
    sc = _script(folder)
    if sc is not None:
        m = re.search(r"^\s*read_data\s+(\S+)", sc.read_text(encoding="utf-8", errors="replace"), re.M)
        if m and (folder / m.group(1)).exists():
            return folder / m.group(1)
    for name in ("data.in", "eq.data"):
        if (folder / name).exists():
            return folder / name
    found = sorted(p for p in folder.glob("*.data") if not p.name.startswith("ckpt"))
    return found[0] if found else None


def timestep_fs(folder: Path) -> float | None:
    sc = _script(folder)
    if sc is None:
        return None
    text = sc.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"^\s*timestep\s+([0-9.eE+-]+)\s*$", text, re.M)
    if m:
        return float(m.group(1))
    m = re.search(r"^\s*variable\s+\w+_timestep\s+equal\s+([0-9.eE+-]+)", text, re.M)
    return float(m.group(1)) if m else None


def dynamic_types(folder: Path, data: Path | None, bonds: list[Path]) -> list[int] | None:
    """The bond types a job's bond dumps hold when they hold only the dynamic bonds (an exchange or weld hold's
    ``bonds.<tag>.dump``): the types the input declares, else every type in the first dump. None for a cure's full
    bond dump, which holds every bond."""
    part = [b for b in bonds if b.name != "bonds.cure.dump"]
    if not part:
        return None
    from ...protocol.analysis import declared_bond_types
    if data is not None:
        got = declared_bond_types(folder, data.name)
        if got:
            return got
    from .sources import read_local_dump
    fr = read_local_dump(part[0])
    return sorted({int(t) for _, rows in fr for t in rows[:, 2]}) if fr else None


def _rel(p: Path | None, root: Path | None) -> str | None:
    if p is None:
        return None
    if root is not None:
        try:
            return p.resolve().relative_to(Path(root).resolve()).as_posix()
        except ValueError:
            pass
    return str(p)


def source_for(folder: str | Path, root: str | Path | None = None) -> Source | None:
    """The source for a job folder (None: nothing to analyse). Paths are stored relative to ``root`` (the project)
    when the folder is inside it."""
    folder = Path(folder)
    r = Path(root) if root is not None else None
    data = input_data(folder)
    dt = timestep_fs(folder)
    dumps = sorted((p for pat in ("dump.*.lammpstrj", "dump.*.nc") for p in folder.glob(pat)    # .nc: stage 4.6
                    if not re.search(r"\.c\d+\.(lammpstrj|nc)$", p.name)), key=lambda p: p.stat().st_mtime)
    dumps = dumps or sorted(folder.glob("tg.lammpstrj"))
    bonds = sorted(p for p in folder.glob("bonds.*.dump") if not re.search(r"\.c\d+\.dump$", p.name))
    log = folder / "log.lammps"
    events = folder / "reactions.cure.json"
    dyn = dynamic_types(folder, data, bonds)
    if dumps:
        return DumpSource(_rel(dumps[-1], r), data=_rel(data, r), bonds=[_rel(b, r) for b in bonds] or None,
                          dynamic_types=dyn, log=_rel(log, r) if log.exists() else None, timestep_fs=dt, root=r,
                          events=_rel(events, r) if events.exists() else None)
    if data is not None and (bonds or events.exists()):
        return TopologySource(_rel(data, r), bonds=[_rel(b, r) for b in bonds] or None,
                              events=_rel(events, r) if events.exists() else None, dynamic_types=dyn,
                              log=_rel(log, r) if log.exists() else None, timestep_fs=dt, root=r)
    if log.exists():
        return LogSource(_rel(log, r), data=_rel(data, r), root=r)
    return None


def for_job(folder: str | Path, root: str | Path | None = None) -> Pipeline | None:
    """The pipeline the Analyze view opens for a job: its source, and the density time series when it has a log."""
    src = source_for(folder, root)
    if src is None:
        return None
    mods: list[Modifier] = []
    if (Path(folder) / "log.lammps").exists():
        mods.append(ThermoSeries(columns=["Density"], timestep_fs=timestep_fs(Path(folder))))
    return Pipeline(src, mods, name=Path(folder).name)


def density_and_thermo(folder: str | Path, root: str | Path | None = None) -> Pipeline:
    folder = Path(folder)
    log = folder / "log.lammps"
    if not log.exists():
        raise PresetError(f"{folder.name} has no log.lammps")
    r = Path(root) if root is not None else None
    src = LogSource(_rel(log, r), data=_rel(input_data(folder), r), root=r)
    return Pipeline(src, [ThermoSeries(columns=["Density", "Temp", "Press"], timestep_fs=timestep_fs(folder))],
                    name="Density and thermo")


# --------------------------------------------------------------------------------------------------------- Tg
def cool_scan_settings(folder: Path) -> dict:
    """The cooling scan's settings, from the job's input script (its ``<id>_T_high`` … variables)."""
    sc = _script(folder)
    if sc is None:
        raise PresetError(f"{folder.name} is not a Tg run (it has no input script)")
    text = sc.read_text(encoding="utf-8", errors="replace")
    m = re.search(r'#== stage \d+: cool_scan "[^"]*"', text)
    if not m:
        raise PresetError(f"{folder.name} is not a Tg run (its protocol has no cooling scan)")
    block = text[m.end():text.find("#== end stage", m.end())]
    vals = {k: float(v) for k, v in re.findall(r"^\s*variable\s+\w+?_(T_high|T_low|step|ps_per_step|timestep|dump_ps)"
                                               r"\s+equal\s+(\S+)", block, re.M)}
    for k in ("T_high", "T_low", "step", "ps_per_step", "timestep"):
        if k not in vals:
            raise PresetError(f"the cooling scan of {folder.name} does not state {k}")
    hi, lo, st = vals["T_high"], vals["T_low"], vals["step"]
    vals["temperatures"] = [hi - k * st for k in range(int(round((hi - lo) / st)) + 1)]
    vals["steps_per_T"] = int(round(vals["ps_per_step"] * 1000.0 / vals["timestep"]))
    return vals


@register
@dataclass
class CoolingScanDensity(Modifier):
    """Density against temperature of a cooling scan (``tg_density.dat``): the mean over the second half of each
    temperature step, as the Tg analysis takes it (``protocol/analysis.tg_points``)."""
    temperatures: list[float] = field(default_factory=list)
    ps_per_step: float = 0.0
    timestep_fs: float = 1.0

    kind = "trajectory"
    title = "Density against T (cooling scan)"
    group = "Polymer & Network"

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        from ...protocol.analysis import tg_points
        f = pipeline.source.folder() / "tg_density.dat"
        if not f.exists():
            raise FileNotFoundError(f"{f.parent.name} has no tg_density.dat")
        pts = tg_points(f, list(self.temperatures), self.ps_per_step, self.timestep_fs)
        v, se = np.array(pts["v"]), np.array(pts["v_se"])
        if progress:
            progress(1.0)
        return {"density_T": Table("density_T", {"T": np.array(pts["T"]), "T_measured": np.array(pts["T_measured"]),
                                                 "density": 1.0 / v, "density_se": se / v ** 2,
                                                 "specific_volume": v, "specific_volume_se": se},
                                   {"T": "K", "T_measured": "K", "density": "g/cm³", "specific_volume": "cm³/g"},
                                   {"definition": "mean of the second half of each temperature step "
                                                  "(protocol/analysis.tg_points)", "file": f.name})}

    def figures(self, tables, stem):
        from . import export
        return export.plot_table(tables["density_T"], stem.with_name(f"{stem.name}_density_T"), "T", ["density"])


def free_volume_against_T(folder: str | Path, root: str | Path | None = None, spacing: float = 0.5,
                          probe: float = 0.0) -> Pipeline:
    folder = Path(folder)
    st = cool_scan_settings(folder)
    snaps = folder / "tg.lammpstrj"
    if not snaps.exists():
        raise PresetError("this Tg run wrote no atom snapshots, so there is no free volume to compute. Set the "
                          "Cooling scan stage's 'dump_ps' (Protocol), for example 20 ps, and run it again")
    r = Path(root) if root is not None else None
    src = DumpSource(_rel(snaps, r), data=_rel(input_data(folder), r), timestep_fs=st["timestep"], root=r)
    fv = FreeVolume(spacing=spacing, probe=probe, group_steps=st["steps_per_T"], group_values=st["temperatures"],
                    group_name="T")
    dens = CoolingScanDensity(temperatures=st["temperatures"], ps_per_step=st["ps_per_step"],
                              timestep_fs=st["timestep"])
    return Pipeline(src, [fv, dens], name="Free volume against T")


def preset(name: str, folder: str | Path, root: str | Path | None = None) -> Pipeline:
    if name == "Density and thermo":
        return density_and_thermo(folder, root)
    if name == "Free volume against T":
        return free_volume_against_T(folder, root)
    raise PresetError(f"no preset {name!r} (presets: {', '.join(PRESETS)})")
