"""Gas transport in polymers (ADR-0047): the Property panel's module for a returned ``gas-transport`` bundle.

Like sorption, gas transport is no property protocol's job: ``molforge gas-transport`` bundles one MD run with rigid
gas molecules per replica polymer box, followed by Widom insertion into its frames. The module reads the returned
bundle (its ``runs/``) as ``gas-transport-import`` does: per gas S, D (only in the checked diffusive regime) and
P = S·D, mean ± SE over the replicas, and the selectivities. A reference CSV (``reference*.csv`` beside the runs, or
the file the ``reference`` setting names) puts measured values beside them::

    # label: van Amerongen 1946, vulcanised natural rubber, 25 °C
    gas,S,D_cm2_s,P_barrer
    o2,0.098,1.75e-6,23.7

S in cm³(STP) cm⁻³ bar⁻¹, D in cm²/s, P in Barrer; an empty field is a value the source does not give.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

from ..protocol.stages import Schema
from .base import NeedsMissing, PropertyModule

QUANTITIES = {"P": ("P_barrer", "P_se", "P (Barrer)"), "S": ("S", "S_se", "S (cm³(STP) cm⁻³ bar⁻¹)"),
              "D": ("D_cm2_s", "D_se", "D (cm²/s)")}
REF_COLUMNS = {"P": "P_barrer", "S": "S", "D": "D_cm2_s"}


def is_gas_transport_folder(folder: Path) -> bool:
    runs = Path(folder) / "runs"
    if not runs.is_dir():
        return False
    for m in runs.glob("*/meta.json"):
        try:
            if json.loads(m.read_text(encoding="utf-8")).get("kind") == "polymer_gas_md":
                return True
        except (OSError, ValueError):
            continue
    return False


def read_reference(path: Path) -> dict:
    """A reference CSV: ``{"label", "file", "gases": {gas: {"S", "D_cm2_s", "P_barrer"}}}`` (None where empty)."""
    path = Path(path)
    label, rows = path.stem, []
    with path.open(encoding="utf-8") as f:
        for line in f:
            t = line.strip()
            if t.startswith("#"):
                if t[1:].strip().lower().startswith("label:"):
                    label = t.split(":", 1)[1].strip()
                continue
            if t:
                rows.append(t)
    table = list(csv.DictReader(rows))
    if not table or "gas" not in table[0]:
        raise ValueError("needs a header line with a 'gas' column and S, D_cm2_s and/or P_barrer")
    cols = [c for c in REF_COLUMNS.values() if c in table[0]]
    if not cols:
        raise ValueError("no S, D_cm2_s or P_barrer column")
    gases = {}
    for r in table:
        gases[r["gas"].strip().lower()] = {c: (float(r[c]) if (r.get(c) or "").strip() else None) for c in cols}
    return {"label": label, "file": path.name, "gases": gases}


def _pct(v, ref):
    return None if v is None or not ref else 100.0 * (v - ref) / ref


class GasTransportModule(PropertyModule):
    id = "gas_transport"
    name = "Gas transport (S, D, P)"
    property = "gas solubility, diffusivity and permeability"
    version = "1"
    cites = ("lammps",)
    analysis_schema: Schema = {
        "show": ("msd", "", "what the Property tab draws: msd (each gas's MSD, log-log, with the fitted diffusive "
                            "window) or parity (MolForge against the reference, for the chosen quantity)"),
        "quantity": ("P", "", "the parity plot's quantity: P, S or D"),
        "replica": (1, "", "the replica whose MSD is drawn"),
        "reference": ("", "", "a reference CSV (gas, S, D_cm2_s, P_barrer; '# label: ...' names it); empty: every "
                              "reference*.csv in the folder"),
    }
    analysis_choices = {"show": ("msd", "parity"), "quantity": ("P", "S", "D")}

    def missing(self, folder, run, job):
        return []

    def analyse(self, folder: Path, record: dict, analysis: dict | None = None) -> dict:
        values = self.analysis_values(analysis)
        out = self.analyse_run(Path(folder), {}, "", values)
        out["module"], out["module_version"] = self.id, self.version
        out["analysis_settings"], out["analysis_default"] = values, self.is_default(values)
        return out

    def analyse_run(self, folder: Path, run: dict, job: str, analysis: dict) -> dict:
        from ..sorption import polymer_gas as pg
        if not is_gas_transport_folder(folder):
            raise NeedsMissing(f"{folder}: Gas transport needs a returned gas-transport bundle (runs/…/meta.json "
                               "from molforge gas-transport)")
        try:
            # MolForge's own Widom once gas-transport-import has computed it; else the job's LAMMPS samples
            local = any((folder / "runs").glob("*/samples_np_*.txt"))
            res = pg.analyse(folder, widom="local" if local else "cluster", compute=False)
        except pg.PolymerGasError as e:
            raise NeedsMissing(str(e)) from None
        refs, errors = [], []
        paths = [Path(analysis["reference"])] if analysis.get("reference") else sorted(folder.glob("reference*.csv"))
        for p in paths:
            try:
                refs.append(read_reference(p))
            except (OSError, ValueError, KeyError) as e:
                errors.append(f"{p.name}: {e}")
        for ref in refs:
            ref["comparison"] = {g: {q: _pct(row.get(QUANTITIES[q][0]), ref["gases"].get(g, {}).get(c))
                                     for q, c in REF_COLUMNS.items()}
                                 for g, row in res["gases"].items()}
            ref["selectivity"] = {}
            for k in res["selectivity"]:
                a, b = k.split("/")
                pa, pb = (ref["gases"].get(a, {}).get("P_barrer"), ref["gases"].get(b, {}).get("P_barrer"))
                if pa and pb:
                    ref["selectivity"][k] = pa / pb
        return {**res, "kind": "gas_transport", "references": refs, "reference_errors": errors,
                "show": analysis.get("show", "msd"), "quantity": analysis.get("quantity", "P"),
                "replica": int(analysis.get("replica", 1))}

    # ------------------------------------------------------------------ the panel
    def run_report(self, res: dict) -> list[str]:
        def f(v, se, fmt=".3g"):
            return "-" if v is None else format(v, fmt) + ("" if se is None else " ± " + format(se, ".2g"))
        lines = [f"gas transport at {res['T']:g} K: {len(res['runs'])} replica(s); gas–polymer mixing "
                 f"{res['mixing']}; Widom: " + ("MolForge's own, on the returned frames" if res.get("widom") == "local"
                                               else "LAMMPS fix widom in the job")]
        if res["failed"]:
            lines.append("failed runs: warning (" + "; ".join(f"{k} {v}" for k, v in res["failed"].items()) + ")")
        for g, row in res["gases"].items():
            t = (f"{g}: S {f(row['S'], row['S_se'])} cm³(STP)/(cm³·bar), D {f(row['D_cm2_s'], row['D_se'])} cm²/s "
                 f"({row['D_determined']} determined), P {f(row['P_barrer'], row['P_se'])} Barrer")
            for ref in res["references"]:
                c = ref["comparison"].get(g, {})
                parts = [f"{q} {c[q]:+.0f} %" for q in ("S", "D", "P") if c.get(q) is not None]
                if parts:
                    t += f"; vs {ref['label']}: " + ", ".join(parts)
            lines.append(t)
            lines += [f"  D not determined: {w}" for w in row["why_not"]]
        for k, v in res["selectivity"].items():
            t = f"selectivity {k}: {v['value']:.3g} ± {v['se']:.2g}"
            for ref in res["references"]:
                if k in ref["selectivity"]:
                    t += f" ({ref['label']}: {ref['selectivity'][k]:.3g})"
            lines.append(t)
        for ref in res["references"]:
            lines.append(f"reference: {ref['label']} ({ref['file']}, {len(ref['gases'])} gas(es))")
        lines += [f"reference not read: {e}" for e in res["reference_errors"]]
        return lines

    def series(self, res: dict) -> dict:
        if not res.get("runs"):
            return {}
        if res.get("show") == "parity":
            return self._parity(res)
        runs = res["runs"]
        rep = next((r for r in runs if r.get("replica") == res.get("replica")), runs[0])
        curves = []
        for g, d in rep["diffusion"].items():
            c = d.get("curve")
            if not c:
                continue
            curves.append({"name": f"{g} (replica {rep.get('replica')})", "x": c["t_ps"], "y": c["msd_A2"],
                           "style": "line"})
            if d.get("D_cm2_s"):
                t0, t1 = d["fit_ps"]
                k = 6.0 * d["D_cm2_s"] * 1e4                     # cm²/s -> Å²/ps
                xs = [x for x in c["t_ps"] if t0 <= x <= t1] or [t0, t1]
                ys = [k * x for x in xs]
                shift = _offset(c, t0, t1, k)
                curves.append({"name": "", "x": xs, "y": [y + shift for y in ys], "style": "fit"})
        return {"x": "lag time (ps)", "y": "MSD (Å²)", "log_x": True, "log_y": True, "curves": curves}

    def _parity(self, res: dict) -> dict:
        q = res.get("quantity", "P")
        key, se_key, label = QUANTITIES[q]
        col = REF_COLUMNS[q]
        curves, lo, hi = [], math.inf, 0.0
        for ref in res.get("references", []):
            for g, row in res["gases"].items():
                m, v = ref["gases"].get(g, {}).get(col), row.get(key)
                if m and v:
                    curves.append({"name": f"{g} ({ref['label']})", "x": [m], "y": [v],
                                   "err": [row.get(se_key) or 0.0], "style": "points"})
                    lo, hi = min(lo, m, v), max(hi, m, v)
        if not curves:
            return {}
        curves.append({"name": "equal", "x": [lo / 2, hi * 2], "y": [lo / 2, hi * 2], "style": "fit"})
        return {"x": f"measured {label}", "y": f"MolForge {label}", "log_x": True, "log_y": True, "curves": curves}

    def values(self, group: dict) -> list[dict]:
        out = []
        for g, row in group.get("gases", {}).items():
            for q, (key, se_key, label) in QUANTITIES.items():
                if row.get(key) is not None:
                    out.append({"name": f"{q} {g}", "value": row[key], "se": row.get(se_key),
                                "unit": label.split("(", 1)[1].rstrip(")")})
        for k, v in group.get("selectivity", {}).items():
            out.append({"name": f"selectivity {k}", "value": v["value"], "se": v["se"], "unit": ""})
        return out


def _offset(c: dict, t0: float, t1: float, k: float) -> float:
    """The fitted line's intercept: MSD − 6Dt averaged over the fit window (the slope alone sets D)."""
    pts = [(x, y) for x, y in zip(c["t_ps"], c["msd_A2"]) if t0 <= x <= t1]
    return sum(y - k * x for x, y in pts) / len(pts) if pts else 0.0
