"""Sorption (ADR-0039 §7): the Property panel's module for a GCMC isotherm.

A sorption run is not a property protocol's job: ``molforge sorption`` prepares one folder per pressure and replica
(``p00_r1``, ``p00_r2``, …), here or in a cluster bundle. The module reads such a folder: a returned bundle (its
``runs/``) or a local isotherm folder holding the run folders. It analyses every run as ``sorption-import`` does, with
the replicas combined per pressure, and lays reference isotherms (``reference*.csv`` beside the runs, or the file the
``reference`` setting names) over the result.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

from ..protocol.stages import Schema
from .base import NeedsMissing, PropertyModule

RUN = re.compile(r"^p\d\d_r\d+$")
UNITS = ("mol_per_kg", "per_cell", "excess_mol_per_kg", "density_mol_L")


def run_folders(folder: Path) -> list[Path]:
    """The GCMC/Widom run folders of a sorption folder: ``runs/*`` of a bundle, else its ``pNN_rM`` folders."""
    folder = Path(folder)
    base = folder / "runs" if (folder / "runs").is_dir() else folder
    return sorted(d for d in base.iterdir() if d.is_dir() and RUN.match(d.name) and (d / "meta.json").exists()) \
        if base.is_dir() else []


def is_sorption_folder(folder: Path) -> bool:
    return bool(run_folders(folder))


class SorptionModule(PropertyModule):
    id = "sorption"
    name = "Sorption (GCMC)"
    property = "adsorption isotherm"
    version = "1"
    cites = ("lammps",)
    analysis_schema: Schema = {
        "loading": ("auto", "", "what the isotherm shows: mol_per_kg, per_cell, excess_mol_per_kg (needs the helium "
                                "pore volume) or density_mol_L (a gas box); auto: the reference's unit, else mol/kg"),
        "reference": ("", "", "a reference isotherm CSV (P_bar and mol_per_kg, per_cell or density_mol_L; "
                              "'# label: ...' names it); empty: every reference*.csv in the folder"),
        "show": ("isotherm", "", "what the Property tab draws: isotherm, q_st (the isosteric heat per pressure) or "
                                 "site_map (where the molecules sit, at map_pressure, viewed along map_axis)"),
        "map_pressure": ("lowest", "bar", "the site map's pressure: lowest, highest, or a pressure of the runs"),
        "map_axis": ("c", "", "the site map's view: along the unit cell's a, b or c"),
    }

    analysis_choices = {"loading": ("auto", *UNITS), "show": ("isotherm", "q_st", "site_map"),
                        "map_axis": ("a", "b", "c")}

    def missing(self, folder, run, job):
        return []

    def analyse(self, folder: Path, record: dict, analysis: dict | None = None) -> dict:
        values = self.analysis_values(analysis)
        out = self.analyse_run(Path(folder), {}, "", values)
        out["module"], out["module_version"] = self.id, self.version
        out["analysis_settings"], out["analysis_default"] = values, self.is_default(values)
        return out

    def analyse_run(self, folder: Path, run: dict, job: str, analysis: dict) -> dict:
        from ..sorption import bundle as sb
        from ..sorption import workflow as sw
        runs = run_folders(folder)
        if not runs:
            raise NeedsMissing(f"{folder}: Sorption needs the run folders molforge sorption makes (runs/p00_r1/… in a "
                               "returned bundle, or p00_r1/… beside each other), each with its meta.json")
        results, failed, henry = {}, {}, {}
        for d in runs:
            meta = sw.read_meta(d)
            code = (d / ".exit").read_text().strip() if (d / ".exit").exists() else None
            if not (d / "samples.txt").exists():
                failed[d.name] = "not run (no samples.txt)"
                continue
            if code not in (None, "0"):
                failed[d.name] = f"exit {code}"
                continue
            try:
                r = sb.interpret(d, meta)
            except (ValueError, IndexError, KeyError) as e:
                failed[d.name] = f"cannot be analysed: {e}"
                continue
            if code is None:
                r["truncated"] = "no .exit (still running, or stopped by the wall time)"
            (results if "P_bar" in r else henry)[d.name] = r
        if not results and not henry:
            raise NeedsMissing(f"{folder}: no run has samples yet: " + "; ".join(f"{k} {v}" for k, v in failed.items()))
        first = next(d for d in runs if d.name in results or d.name in henry)
        meta = sw.read_meta(first)
        rows = sw.combine(results) if results else []
        bulk = meta.get("framework") == "empty box"
        refs, ref_errors = [], []
        paths = [Path(analysis["reference"])] if analysis.get("reference") else sorted(Path(folder).glob("reference*.csv"))
        for p in paths:
            try:
                refs.append(sw.read_reference(p))
            except (OSError, ValueError) as e:
                ref_errors.append(f"{p.name}: {e}")
        unit = analysis.get("loading", "auto")
        if unit not in UNITS:
            unit = "density_mol_L" if bulk else refs[0]["unit"] if refs else "mol_per_kg"
        for ref in refs:
            ref["comparison"] = _compare(rows, ref)
        site = None
        if analysis.get("show") == "site_map" and rows and not bulk:
            site = _site_map(runs, analysis, [r["P_bar"] for r in rows])
        return {"site_map": site, "kind": "sorption", "title": sw.title_for(meta), "sorbate": meta.get("sorbate"), "T": meta.get("T"),
                "framework": meta.get("framework"), "model": meta.get("framework_source"),
                "model_checked": bool(meta.get("framework_checked")), "bulk": bulk, "unit": unit,
                "rows": rows, "henry": henry, "failed": failed, "references": refs, "reference_errors": ref_errors,
                "runs": len(runs), "points": len(rows),
                "equilibrated": sum(1 for r in rows if r["equilibrated"]), "show": analysis.get("show", "isotherm")}

    # ------------------------------------------------------------------ the panel
    def run_report(self, res: dict) -> list[str]:
        unit, rows = res["unit"], res["rows"]
        u = {"mol_per_kg": "mol/kg", "per_cell": "per cell", "excess_mol_per_kg": "mol/kg excess",
             "density_mol_L": "mol/L"}[unit]
        lines = [res["title"] + f": {res['points']} pressure(s), {res['runs']} run(s)"]
        bad = [r for r in rows if not r["equilibrated"]]
        lines.append(f"equilibrated: {'pass' if not bad else 'warning'} ("
                     + ("every point's replicas agree between halves" if not bad else
                        f"{len(bad)} of {len(rows)} point(s) drift: " + ", ".join(f"{r['P_bar']:g}" for r in bad)
                        + " bar; carry them on with molforge sorption-continue") + ")")
        if res["failed"]:
            lines.append(f"failed runs: warning ({'; '.join(f'{k} {v}' for k, v in res['failed'].items())})")
        if not res["model_checked"] and not res["bulk"]:
            lines.append("framework model: warning (values not yet checked against the source)")
        refs = {r["label"]: r for r in res["references"]}
        for r in rows:
            v, se = r.get(unit), r.get(unit + "_se")
            if v is None:
                continue
            t = f"{r['P_bar']:g} bar: {v:.4g} ± {se:.2g} {u}"
            if unit == "density_mol_L" and r.get("pr_density_mol_L"):
                t += f" (Peng–Robinson {r['pr_density_mol_L']:.4g})"
            elif r.get("q_st_kJ") is not None and not res["bulk"]:
                t += f", q_st {r['q_st_kJ']:.1f} kJ/mol"
            for ref in refs.values():
                d = ref["comparison"].get(r["P_bar"])
                if d is not None:
                    t += f", {d:+.1f} % vs reference"
            lines.append(t + ("" if r["equilibrated"] else " [drifts]"))
        for ref in res["references"]:
            lines.append(f"reference: {ref['label']} ({len(ref['P_bar'])} points, {ref['unit']})")
        lines += [f"reference not read: {e}" for e in res["reference_errors"]]
        for name, h in res["henry"].items():
            if "K_H_mol_kg_bar" in h:
                lines.append(f"{name}: K_H {h['K_H_mol_kg_bar']:.4g} ± {h['K_H_mol_kg_bar_se']:.2g} mol/(kg·bar)")
            elif "void_fraction" in h:
                lines.append(f"{name}: void fraction {h['void_fraction']:.4g}")
        if res.get("site_map"):
            lines += ["site map: " + ln.strip() for ln in res["site_map"]["report"]]
        return lines

    def series(self, res: dict) -> dict:
        rows = res.get("rows") or []
        if not rows:
            return {}
        P = [r["P_bar"] for r in rows]
        logx = len(P) > 1 and min(P) > 0 and max(P) / min(P) >= 100
        sm = res.get("site_map")
        if res.get("show") == "site_map" and sm:
            i, j = sm["plane"]
            return {"x": f"{'abc'[i]} (Å)", "y": f"{'abc'[j]} (Å)", "equal_aspect": True,
                    "image": {"data": sm["image"], "rect": sm["rect"], "label": "molecules per Å²"},
                    "labels": sm["labels"],
                    "curves": [{"name": "framework T atoms", "x": sm["atoms"][0], "y": sm["atoms"][1],
                                "style": "dots"}]}
        if res.get("show") == "q_st" and not res["bulk"]:
            ok = [r for r in rows if r.get("q_st_kJ") is not None]
            return {"x": "pressure (bar)", "y": "isosteric heat q_st (kJ/mol)", "log_x": logx, "curves": [
                {"name": "MolForge GCMC", "x": [r["P_bar"] for r in ok], "y": [r["q_st_kJ"] for r in ok],
                 "err": [r.get("q_st_kJ_se") or 0.0 for r in ok], "style": "points"}]}
        from ..sorption.workflow import LABELS
        unit = res["unit"]
        ok = [r for r in rows if r.get(unit) is not None]
        curves = [{"name": "MolForge GCMC", "x": [r["P_bar"] for r in ok], "y": [r[unit] for r in ok],
                   "err": [r.get(unit + "_se") or 0.0 for r in ok], "style": "points"}]
        if unit == "density_mol_L" and all(r.get("pr_density_mol_L") for r in ok):
            curves.append({"name": "Peng–Robinson", "x": [r["P_bar"] for r in ok],
                           "y": [r["pr_density_mol_L"] for r in ok], "style": "line"})
        for ref in res.get("references", []):
            if ref["unit"] == unit:
                curves.append({"name": ref["label"], "x": list(map(float, ref["P_bar"])),
                               "y": list(map(float, ref["y"])), "style": "open"})
        return {"x": "pressure (bar)", "y": LABELS[unit], "log_x": logx, "curves": curves}

    def values(self, group: dict) -> list[dict]:
        u = group.get("unit", "mol_per_kg")
        return [{"name": f"{u} at {r['P_bar']:g} bar", "value": r[u], "se": r.get(u + "_se"), "unit": u}
                for r in group.get("rows", []) if r.get(u) is not None]


def _site_map(runs: list[Path], analysis: dict, pressures: list[float]) -> dict | None:
    """The site map the panel draws: the column density along ``map_axis`` at ``map_pressure``."""
    from ..sorption import sitemap as smod
    groups = {P: r for P, r in smod.by_pressure(runs).items() if any(smod.has_configurations(d) for d in r)}
    pressures = [P for P in pressures if P in groups]
    if not pressures:
        return {"report": ["warning (no run saved its configurations: sites.lammpstrj, final.data or "
                           "checkpoint.data)"], "image": None}
    want = str(analysis.get("map_pressure", "lowest")).strip().lower()
    if want in ("", "lowest"):
        P = min(pressures)
    elif want == "highest":
        P = max(pressures)
    else:
        try:
            P = min(pressures, key=lambda p: abs(p - float(want)))
        except ValueError:
            P = min(pressures)
    meta_cells = int(__import__("json").loads((groups[P][0] / "meta.json").read_text(encoding="utf-8")).get("cells", 1))
    try:
        sm = smod.site_map(groups[P], meta_cells)
    except smod.SiteMapError as e:
        return {"report": [f"warning ({e})"], "image": None}
    axis = "abc".index(analysis.get("map_axis", "c")) if analysis.get("map_axis", "c") in ("a", "b", "c") else 2
    i, j = [k for k in range(3) if k != axis]
    Li, Lj = (float(np.linalg.norm(sm.cell[k])) for k in (i, j))
    heavy = sm.framework_z == sm.framework_z.max()
    f = sm.framework_frac[heavy]
    labels = []
    for n, s in enumerate(sm.sites[:6]):
        u, v = smod.label_at(s, i, j)
        labels.append({"text": str(n + 1), "x": u * Li, "y": v * Lj})
    return {"P_bar": P, "axis": "abc"[axis], "plane": (i, j), "image": sm.projection(axis).tolist(),
            "rect": [0.0, 0.0, Li, Lj], "atoms": [(f[:, i] * Li).tolist(), (f[:, j] * Lj).tolist()],
            "labels": labels, "sites": sm.sites, "report": smod.report(sm, P)}


def _compare(rows: list[dict], ref: dict) -> dict:
    """Per pressure inside the reference's range: the result's difference from it in %, the reference interpolated
    on log P and log loading (isotherms are near straight there)."""
    P, y = np.asarray(ref["P_bar"], float), np.asarray(ref["y"], float)
    out = {}
    if len(P) < 2 or (P <= 0).any() or (y <= 0).any():
        return out
    order = np.argsort(P)
    P, y = P[order], y[order]
    for r in rows:
        v = r.get(ref["unit"])
        if v is None or not (P[0] <= r["P_bar"] <= P[-1]):
            continue
        at = math.exp(float(np.interp(math.log(r["P_bar"]), np.log(P), np.log(y))))
        out[r["P_bar"]] = 100.0 * (v / at - 1.0)
    return out
