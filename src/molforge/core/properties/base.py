"""The property module (ADR-0028 §1): one owner for a property's jobs, the files they must write, its analysis,
analysis settings, labels, references and report.

A module wraps the ``PropertyProtocol`` that makes its jobs (ADR-0023; the inputs do not change) and adds:

* ``needs``: per job, the files the analysis reads, what each holds and the run setting that writes it (§2);
* ``analysis_schema``: settings of the analysis alone, with defaults, units and help (§3);
* ``analyse_run`` / ``summarise``: one job, then a replica group, the checks reported first (§5);
* ``labels``: what defines a result (the rate, T, atoms, replicas, charges, "accelerated", "0 K");
* ``feasibility``: the expected signal and its SE before export (§4; None until a module has one).

Results keep the keys they had before this record, so a stored ``protocol_result`` stays readable. A new result
also carries ``module``, ``module_version`` and the analysis settings it was made with.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..protocol.stages import Schema


def _label(v):
    """A label's value as text, floats to 6 significant figures (T_range_K [236.087, 356.087], not 17 digits)."""
    if isinstance(v, float):
        return f"{v:.6g}"
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(str(_label(x)) for x in v) + "]"
    return v


@dataclass(frozen=True)
class Need:
    """One file a job must leave. ``pattern`` may hold ``{tag}`` and ``{job}``, filled by ``PropertyModule.tags``."""
    pattern: str
    holds: str
    every: str = ""                  # how often it is sampled, as text ("1 ps", "bond_dump_ps")
    setting: str = ""                # the run setting that writes it, when there is one
    optional: bool = False           # read when present (a continuation, a pull that may be switched off)


class NeedsMissing(FileNotFoundError):
    """A run folder lacks a file the module reads; the message names each file and the setting that writes it."""


def mean_se(x) -> tuple[float, float]:
    a = np.asarray(list(x), float)
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a))) if len(a) > 1 else float("nan")


class PropertyModule:
    id: ClassVar[str] = ""
    name: ClassVar[str] = ""
    property: ClassVar[str] = ""
    version: ClassVar[str] = "1"
    protocol: ClassVar[type | None] = None        # the PropertyProtocol whose jobs it analyses
    analysis_schema: ClassVar[Schema] = {}
    cites: ClassVar[tuple[str, ...]] = ()          # ids of core.citations.REFS
    needs_structure: ClassVar[bool] = False        # the feasibility signal comes from the network's strands
    # the module's reference case for the scatter between replicas when the registry has no group yet: quantity ->
    # {"s_rep", "atoms", "unit", "source"} (feasibility.replica_scatter)
    reference_scatter: ClassVar[dict] = {}

    # ------------------------------------------------------------------ settings
    def analysis_values(self, given: dict | None = None) -> dict:
        given = dict(given or {})
        unknown = set(given) - set(self.analysis_schema)
        if unknown:
            raise KeyError(f"{self.id}: unknown analysis setting(s) {sorted(unknown)}")
        return {k: type(d)(given[k]) if k in given and isinstance(d, (int, float)) else given.get(k, d)
                for k, (d, _u, _h) in self.analysis_schema.items()}

    def is_default(self, values: dict) -> bool:
        return all(values.get(k) == d for k, (d, _u, _h) in self.analysis_schema.items())

    def run_values(self, record: dict) -> dict:
        """The run settings of a job: its protocol record's, over the protocol's defaults (a folder from outside a
        protocol gives only what it was run with)."""
        base = self.protocol().values() if self.protocol is not None else {}
        return {**base, **(record.get("settings") or {})}

    # ------------------------------------------------------------------ needs
    def needs(self, run: dict, job: str) -> list[Need]:
        return []

    def missing(self, folder: Path, run: dict, job: str) -> list[Need]:
        folder = Path(folder)
        return [n for n in self.needs(run, job) if not n.optional
                and not any(folder.glob(n.pattern))]

    def check_needs(self, folder: Path, run: dict, job: str) -> None:
        miss = self.missing(folder, run, job)
        if miss:
            raise NeedsMissing(f"{folder}: {self.name} needs " + "; ".join(
                f"{n.pattern} ({n.holds}" + (f", written with {n.setting}" if n.setting else "") + ")" for n in miss))

    # ------------------------------------------------------------------ analysis
    def analyse(self, folder: Path, record: dict, analysis: dict | None = None) -> dict:
        """One job, checked against ``needs`` first, with the module's envelope added."""
        run = self.run_values(record)
        job = record.get("job") or self.default_job()
        self.check_needs(folder, run, job)
        values = self.analysis_values(analysis)
        out = self.analyse_run(Path(folder), run, job, values)
        out["module"], out["module_version"] = self.id, self.version
        out["analysis_settings"], out["analysis_default"] = values, self.is_default(values)
        n = None
        from .runfiles import atoms_in
        try:
            n = atoms_in(folder)
        except OSError:
            pass
        if n is not None:
            out.setdefault("atoms", n)
        if record.get("charges") and not isinstance(out.get("charges"), str):
            out["charges"] = record["charges"]
        return out

    def default_job(self) -> str:
        return ""

    def analyse_run(self, folder: Path, run: dict, job: str, analysis: dict) -> dict:
        raise NotImplementedError

    def summary(self, project, results: list[dict], analysis: dict | None = None) -> dict:
        """The group, with the envelope: ``values`` and ``checks`` in report order, ``labels``."""
        values = self.analysis_values(analysis)
        out = self.summarise(project, results, values)
        out["module"], out["module_version"] = self.id, self.version
        out["analysis_settings"], out["analysis_default"] = values, self.is_default(values)
        out["labels"] = self.labels(results, out)
        out.setdefault("values", self.values(out))
        out.setdefault("checks", self.checks(out))
        return out

    def summarise(self, project, results: list[dict], analysis: dict) -> dict:
        raise NotImplementedError

    def values(self, group: dict) -> list[dict]:
        """The group's main numbers as ``{name, value, se, unit}``, for tables and exports."""
        return []

    def checks(self, group: dict) -> list[dict]:
        """The group's checks as ``{name, outcome, text}``, in the order they are reported."""
        return []

    def labels(self, results: list[dict], group: dict) -> dict:
        """What defines the result. Every module gives the replica count, the atom count and the charges; each adds
        its own (a rate, a temperature, "accelerated")."""
        atoms = sorted({r["atoms"] for r in results if r.get("atoms")})
        # the charge method's name; a module's own per-species numbers (a dict) are not a label
        charges = sorted({r["charges"] for r in results if isinstance(r.get("charges"), str) and r["charges"]})
        reps = {r.get("replica") for r in results}
        return {"replicas": len(reps) if None not in reps else len(results),
                "atoms": atoms[0] if len(atoms) == 1 else atoms or None,
                "charges": charges[0] if len(charges) == 1 else charges or None}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run: dict) -> tuple[float, int] | None:
        """(T, npt) of the noise pilot this module's jobs need: NVT (0) for a stress at a fixed box, NPT (1) for a
        density or an energy. None: no pilot (the module's quantities have no thermal model yet)."""
        return None

    def feasibility(self, project, run: dict, replicas: int, atoms: int, noise: dict, structure: dict | None = None,
                    cost_su: float | None = None) -> list[dict]:
        """Per quantity the module tests, ``feasibility.verdict``: the expected signal against its SE."""
        return []

    def scatter_quantities(self, group: dict) -> dict:
        """The group's per-replica values and thermal SEs of each quantity the registry keeps:
        quantity -> {"values", "thermal_se", "unit"} (``group["scatter"]``, which summarise writes)."""
        return group.get("scatter") or {}

    # ------------------------------------------------------------------ plots (the Property panel, ADR-0028 §6)
    def series(self, result: dict) -> dict:
        """One run's curves for the Property panel: ``{"x": label, "y": label, "curves": [{"name", "x", "y",
        "style": "line" | "points" | "fit"}]}``; empty when the module has none."""
        return {}

    # ------------------------------------------------------------------ report
    def report(self, group: dict) -> list[str]:
        """Lines for the window, the CLI and the export: the checks first, then the values, then the labels."""
        lines = [f"{c['name']}: {c['outcome']}" + (f" ({c['text']})" if c.get("text") else "")
                 for c in group.get("checks", [])]
        for v in group.get("values", []):
            se = v.get("se")
            se_t = f" ± {se:.3g}" if se is not None and isinstance(se, float) and math.isfinite(se) else ""
            lines.append(f"{v['name']}: {v['value']:.4g}{se_t} {v.get('unit', '')}".rstrip())
        lab = group.get("labels") or {}
        if lab:
            lines.append("; ".join(f"{k} {_label(v)}" for k, v in lab.items() if v not in (None, [], "")))
        if group.get("analysis_default") is False:
            lines.append("analysis settings changed from the defaults: " + ", ".join(
                f"{k} {v}" for k, v in group["analysis_settings"].items()
                if v != self.analysis_schema[k][0]))
        return lines
