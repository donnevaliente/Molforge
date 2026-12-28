"""Time series of ``log.lammps`` thermo columns (ADR-0026 §3; the Phase 1 density plot)."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ... import stats
from ...thermo import series
from ..frame import Table
from ..pipeline import Modifier, register

UNITS = {"Density": "g/cm³", "Temp": "K", "Press": "atm", "PotEng": "kcal/mol", "KinEng": "kcal/mol",
         "TotEng": "kcal/mol", "Volume": "Å³", "Lx": "Å", "Ly": "Å", "Lz": "Å", "time_ps": "ps"}


@register
@dataclass
class ThermoSeries(Modifier):
    """Thermo columns of the run's ``log.lammps`` against time. ``log``: a log file other than the source's."""
    columns: list[str] = field(default_factory=lambda: ["Density"])
    log: str | None = None
    timestep_fs: float | None = None

    kind = "trajectory"
    title = "Time series (thermo)"
    group = "General"

    def _logs(self, pipeline):
        from ..sources import _resolve
        src = pipeline.source
        if self.log:
            return [_resolve(self.log, src.root)]
        logs = src.log_files() if hasattr(src, "log_files") else []
        if not logs and src.folder() is not None and (src.folder() / "log.lammps").exists():
            logs = [src.folder() / "log.lammps"]
        return logs

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        from ....io.lammps_log import parse_log
        logs = self._logs(pipeline)
        if not logs:
            raise FileNotFoundError("no log.lammps for this source; name one in the modifier's log setting")
        lp = parse_log(logs[0])
        out: dict[str, np.ndarray] = {}
        meta: dict = {"log": logs[0].name}
        for c in self.columns:
            s = series(lp, c, self.timestep_fs)
            if not len(s.value):
                raise KeyError(f"{logs[0].name} has no thermo column {c!r}")
            if not out:
                out["step"] = s.step.astype(np.int64)
                if s.time_ps is not None:
                    out["time_ps"] = s.time_ps
            out[c] = s.value
            meta[f"{c} final"] = f"{s.value[-1]:.6g}"
            tp, vp = stats.production_series(lp, c)
            if vp is not None and len(vp) >= 4:
                r = stats.replica_stat(vp, tp)
                meta[f"{c} production mean"] = (f"{r.mean:.6g} ± {r.se:.2g} (block SE; first "
                                                f"{int(stats.DROP_FRACTION * 100)} % of the production stage dropped)")
        if progress:
            progress(1.0)
        return {"thermo": Table("thermo", out, {k: UNITS.get(k, "") for k in out if UNITS.get(k)}, meta)}

    def figures(self, tables, stem):
        from .. import export
        t = tables["thermo"]
        x = "time_ps" if "time_ps" in t.columns else "step"
        return [p for c in self.columns
                for p in export.plot_table(t, stem.with_name(f"{stem.name}_{c}"), x, [c], mean_of_last_half=True)]
