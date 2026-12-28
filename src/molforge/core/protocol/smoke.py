"""Smoke test (ADR-0023 §3, mandatory before every run or export; user decision 2026-11-23).

The exact protocol of a job, with every time length scaled down (default 1/2000), run locally: it catches input errors
that only show up at the end of a long run (on 2026-11-23 a 10 h job would have stopped before writing its final
state). ``scaled`` keeps the structure (every stage, checkpoint and file) and the LAMMPS constraints: step counts are
multiples of 10, averaging windows divide as ``fix ave/time`` requires, and a hold keeps its number of checkpoints.
"""
from __future__ import annotations

import copy
import datetime as _dt
import math
import re
import shutil
import time
from pathlib import Path

from .property_stages import (
    COM_FILE,
    DIPOLE_FILE,
    EXPANSION_FILE,
    HEATFLUX_FILE,
    PYRO_TEMP,
    RNEMD_ENERGY,
    RNEMD_PROFILE,
    SHEAR_FILE,
    SLAB_DENSITY,
    SLAB_PRESSURE,
    SPECIES_FILE,
    _tag,
)
from .script import Protocol

FACTOR = 1.0 / 2000.0


def _ps(x: float, f: float, quantum: float = 0.01) -> float:
    """A length in ps, scaled, as a whole number of ``quantum`` (0.01 ps = 10 steps at 1 fs); 0 stays 0."""
    if x == 0:
        return 0.0
    return max(quantum, round(x * f / quantum) * quantum)


def scaled(p: Protocol, f: float = FACTOR) -> Protocol:
    q = copy.deepcopy(p)
    q.ctx["time_scale"] = f * float(p.ctx.get("time_scale", 1.0))   # continuation templates: 1 ns = f x 1e6 steps
    for st in q.stages():
        prm = st.params
        if st.kind == "heat_equilibrate":
            for k in ("heat_ps", "hold_ps", "avg_ps", "nvt_ps"):
                prm[k] = _ps(float(prm[k]), f)
            prm["avg_ps"] = min(prm["avg_ps"], prm["hold_ps"])
        elif st.kind == "cool_scan":
            prm["avg_ps"] = 0.1                                   # 100 steps: ave/time 100 1 100
            prm["ps_per_step"] = max(0.2, _ps(float(prm["ps_per_step"]), f, 0.1))
        elif st.kind in ("strain_hold", "weld_hold", "creep_hold"):
            if "out_ps" in prm:                                   # 100 steps: ave/time 10 10 100
                prm["out_ps"] = 0.1
            n_ck = round(float(prm["hold_ns"]) / float(prm["ckpt_ns"])) if float(prm["ckpt_ns"]) > 0 else 0
            if "ramp_ps" in prm:
                prm["ramp_ps"] = _ps(float(prm["ramp_ps"]), f)
            if "profile_ps" in prm:                               # 100 steps: ave/chunk 10 10 100
                prm["profile_ps"] = 0.1
            prm["hold_ns"] = max(1e-5 * max(n_ck, 1), round(float(prm["hold_ns"]) * f / 1e-5) * 1e-5)
            if n_ck:
                prm["hold_ns"] = math.ceil(prm["hold_ns"] / (n_ck * 1e-5)) * n_ck * 1e-5
                prm["ckpt_ns"] = prm["hold_ns"] / n_ck
            prm["bond_dump_ps"] = 0.01
        elif st.kind == "settle_produce":                        # 100-step blocks: ave/time 10 10 100
            prm["block_ps"] = 0.1
            for k in ("min_ns", "max_ns", "prod_ns"):
                prm[k] = max(1e-4, round(float(prm[k]) * f / 1e-4) * 1e-4)
            prm["max_ns"] = max(prm["max_ns"], prm["min_ns"] + 2e-4)
        elif st.kind == "uniaxial":                              # the same rate over f of the strain
            prm["strain_max"] = max(1e-5, float(prm["strain_max"]) * f)
            prm["out_ps"] = 0.1
        elif st.kind == "strain_state":                          # 100-step stress blocks: ave/time 10 10 100
            prm["eq_ps"] = _ps(float(prm["eq_ps"]), f)
            prm["avg_ps"] = max(0.1, round(float(prm["avg_ps"]) * f / 0.1) * 0.1)
        elif st.kind == "sm_cycle":
            prm["strain"] = max(1e-5, float(prm["strain"]) * f)
            for k in ("hold_ps", "cool_ps", "unload_ps", "reheat_ps", "recover_ps"):
                prm[k] = max(0.1, _ps(float(prm[k]), f, 0.1))
            prm["out_ps"] = 0.1
            prm["bond_dump_ps"] = 0.01
        elif st.kind == "noise_sample":
            for k in ("equil_ps", "run_ps"):
                prm[k] = _ps(float(prm[k]), f)
            prm["run_ps"] = max(prm["run_ps"], 0.1)
        elif st.kind == "pull":                                  # the same rate over f of the strain
            prm["strain_max"] = max(1e-5, float(prm["strain_max"]) * f)
            prm["out_ps"] = 0.1
        elif st.kind == "interaction":                           # 100-step averages: ave/time 10 10 100
            prm["avg_ps"] = max(0.1, round(float(prm["avg_ps"]) * f / 0.1) * 0.1)
            prm["out_ps"] = 0.1
        elif st.kind == "interface_slide":                       # the same velocity over f of the distance
            prm["slide_A"] = max(1e-4, float(prm["slide_A"]) * f)
            prm["out_ps"] = 0.1
        elif st.kind == "reax_pyrolysis":                        # 100-step species: reaxff/species 5 4 100
            for k in ("ramp_ps", "hold_ps"):                     # (0.025 ps = 100 steps at 0.25 fs)
                prm[k] = _ps(float(prm[k]), f, 0.025)
            prm["species_every"] = 100
        elif st.kind == "expansion_steps":                       # 100-step samples: ave/time 10 10 100
            prm["equil_ps"] = _ps(float(prm["equil_ps"]), f)
            prm["avg_ps"] = max(0.1, round(float(prm["avg_ps"]) * f / 0.1) * 0.1)
            prm["out_ps"] = 0.1
        elif st.kind == "transport_produce":                     # 100-step volume average: ave/time 10 10 100
            prm["vol_ps"] = 0.1
            prm["nvt_ps"] = _ps(float(prm["nvt_ps"]), f)
            prm["prod_ns"] = max(2e-4, round(float(prm["prod_ns"]) * f / 1e-4) * 1e-4)
            if float(prm["com_ps"]) > 0:
                prm["com_ps"] = 0.01
        elif st.kind == "rnemd_produce":                         # 100-step blocks: ave/time and ave/chunk 10 10 100
            prm["vol_ps"] = 0.1
            prm["block_ps"] = 0.1
            prm["nvt_ps"] = _ps(float(prm["nvt_ps"]), f)
            prm["steady_ps"] = max(0.1, round(float(prm["steady_ps"]) * f / 0.1) * 0.1)
            prm["prod_ns"] = max(2e-4, round(float(prm["prod_ns"]) * f / 1e-4) * 1e-4)
            prm["swap_every"] = 10
        elif st.kind == "slab_produce":                          # 100-step blocks: ave/time and ave/chunk 10 10 100
            prm["block_ps"] = 0.1
            prm["equil_ps"] = _ps(float(prm["equil_ps"]), f)
            prm["prod_ns"] = max(2e-4, round(float(prm["prod_ns"]) * f / 1e-4) * 1e-4)
        elif "steps" in prm:
            prm["steps"] = max(10, int(round(int(prm["steps"]) * f / 10)) * 10)
        if "thermo_every" in prm:
            prm["thermo_every"] = 10
        for k, v in list(prm.items()):                          # tidy floats so the script stays readable
            if isinstance(v, float):
                prm[k] = float(f"{v:.10g}")
    return q


# --------------------------------------------------------------------------- running it
class SmokeFailed(RuntimeError):
    """The smoke test of a job did not finish: the error names LAMMPS's own message or the missing output."""


def expected_outputs(p: Protocol) -> list[str]:
    """Files a complete run of ``p`` writes: the equilibrated state, each hold's final state and its checkpoints,
    the scan's density file. A run that stops early misses at least one."""
    out = []
    for st in p.stages():
        if not st.enabled:
            continue
        if st.kind == "heat_equilibrate":
            out.append("eq.data")
        elif st.kind == "cool_scan":
            out += ["tg_density.dat", "tg_end.data"]
        elif st.kind == "pull":
            tag = _tag(st)
            out += [f"{tag}.data", f"{tag}.dat"]
        elif st.kind == "settle_produce":
            out.append("final.data")
        elif st.kind == "noise_sample":
            out.append("noise_pilot.dat")
        elif st.kind == "uniaxial":
            tag = _tag(st)
            out += [f"tensile_{tag}.dat", f"{tag}.data"]
        elif st.kind == "interaction":
            tag = _tag(st)
            out += [f"adhesion_{tag}.dat", f"{tag}.data"]
        elif st.kind == "interface_slide":
            tag = _tag(st)
            out += [f"slide_{tag}.dat", f"slide_{tag}.data", f"{tag}_start.data"]
        elif st.kind == "strain_state":
            out.append(f"elastic_{_tag(st)}.dat")
        elif st.kind == "transport_produce":
            out += ([SHEAR_FILE] if int(st.params["shear_every"]) > 0 else []) + (
                [COM_FILE] if float(st.params["com_ps"]) > 0 else []) + (
                [DIPOLE_FILE] if int(st.params.get("dipole_every", 0)) > 0 else []) + (
                [HEATFLUX_FILE] if int(st.params.get("heatflux_every", 0)) > 0 else []) + ["transport_end.data"]
        elif st.kind == "rnemd_produce":
            out += [RNEMD_PROFILE, RNEMD_ENERGY, "rnemd_end.data"]
        elif st.kind == "slab_produce":
            out += [SLAB_PRESSURE, SLAB_DENSITY, "slab_end.data"]
        elif st.kind == "reax_pyrolysis":
            out += [SPECIES_FILE, PYRO_TEMP, "pyro_end.data"]
        elif st.kind == "expansion_steps":
            out += [EXPANSION_FILE.format(k=k) for k in range(len(st.temperatures()))] + ["expansion_end.data"]
        elif st.kind == "sm_cycle":
            tag = _tag(st)
            out += [f"sm_{tag}.dat", f"sm_{tag}.data"] + ([f"bonds.{tag}.dump"] if st.exchange() else [])
        elif st.kind in ("strain_hold", "weld_hold", "creep_hold"):
            tag = _tag(st)
            out += [f"{tag}.data"] + ([f"creep_{tag}.dat", f"creep_{tag}.box0"] if st.kind == "creep_hold"
                                      else [f"stress_{tag}.dat"])
            if st.kind == "weld_hold":
                out += [f"profile_a_{tag}.dat", f"profile_b_{tag}.dat"]
            if st.checkpoints():
                out.append(f"ckpt_{tag}_{st.end_step()}.data")      # the last checkpoint, at the end of the hold
            if st.exchange():
                out.append(f"bonds.{tag}.dump")
    return out


def lammps_version(log_text: str) -> str | None:
    m = re.search(r"^LAMMPS \(([^)]+)\)", log_text, re.M)
    return m.group(1) if m else None


def run_smoke(name: str, p: Protocol, files: dict[str, Path], workdir: Path, threads: int = 4,
              f: float = FACTOR, accel: str = "omp", log=None) -> dict:
    """Run job ``name`` (protocol ``p`` with its input ``files``) scaled by ``f`` in ``workdir``. Returns the record
    for the run record and the README; raises ``SmokeFailed`` when LAMMPS fails or an expected output is missing."""
    from ..engine import lammps as engine
    say = log or (lambda m: None)
    from ..ff.plugins.mlip import with_include_files
    from ..fsutil import fresh_dir
    workdir = fresh_dir(workdir)              # survives a OneDrive or Explorer lock on the old folder
    files = with_include_files(files)         # the same files the bundle carries
    for n, src in files.items():
        if n != "in.protocol":
            shutil.copy2(src, workdir / n)
    q = scaled(p, f)
    (workdir / "in.protocol").write_text(q.to_script(), encoding="utf-8", newline="\n")
    say(f"smoke test of {name}: every time length x {f:g}, locally in {workdir}")
    t0 = time.time()
    # hermetic: LAMMPS must not find a potential file in its own Potentials folder that the bundle lacks
    r = engine.run(workdir, "in.protocol", accel=accel, threads=threads, hermetic=True)
    text = r.log.read_text(encoding="utf-8", errors="replace") if r.log.exists() else ""
    missing = [o for o in expected_outputs(q) if not (workdir / o).exists()]
    rec = {"job": name, "passed": r.returncode == 0 and not r.errors and not missing, "factor": f,
           "wall_s": round(time.time() - t0, 1), "lammps": lammps_version(text), "threads": threads,
           "date": _dt.datetime.now().isoformat(timespec="seconds")}
    if not rec["passed"]:
        why = (r.errors[0] if r.errors else
               f"LAMMPS exit code {r.returncode}" if r.returncode else
               f"LAMMPS finished without writing {', '.join(missing)}")
        rec["error"] = why
        raise SmokeFailed(f"smoke test of {name} failed: {why} (folder {workdir})")
    say(f"smoke test of {name}: passed in {rec['wall_s']:.0f} s (LAMMPS {rec['lammps']})")
    return rec


def readme_line(records: list[dict] | None, skipped: str | None) -> str:
    if skipped:
        return (f"Smoke test: SKIPPED by the user ({skipped}). This input was not run locally before export; "
                "errors that would show only at the end of a run were not checked.")
    return "Smoke test: " + "; ".join(
        f"{r['job']} passed locally ({r['wall_s']:.0f} s, every time length x {r['factor']:g}, LAMMPS {r['lammps']}, "
        f"{r['date'][:10]})" for r in records or [])
