"""Export a property protocol as cluster job bundles, with every guard of ADR-0023 (user decisions 2026-11-23).

In order, before anything is written:

1. **Charges:** preview (Gasteiger) charges are refused for a property protocol (user, 2026-11-20).
2. **Temperature gate** (step-strain relaxation): the system's Tg must be given with its source. Below Tg + 50 K
   the export stops with a Warning the user must confirm (``confirm_below_tg``).
3. **Smoke test** (mandatory): every job of the first replica runs locally with its time lengths scaled down
   (``smoke.run_smoke``); a failure stops the export with LAMMPS's error. An explicit skip needs a reason, and the
   reason goes into the run record and the README.
4. **Cost** from measured speeds (``remote/speeds.py``). The core count per job follows the user's 20 % rule for the
   job's dominant kind (exchange if it has exchange holds). With no measured speed that fits, ``NeedPilot`` is
   raised and ``export_pilot`` writes the 8/16/32-core pilot bundles instead. Wall time is 1.3 x the projection.
5. **Bundles:** one per job and replica (``bundle.export``), with an explicit account, the projected SUs and the
   allocation's running total, the checkpoint files and ``continue.sh`` with its README section, and the
   protocol, its settings and the smoke record in the job's provenance.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import replace
from pathlib import Path

from ..remote import bundle as rb
from ..remote import speeds as sp
from ..remote.scheduler import Resources
from . import checkpoint as ck
from . import smoke as sm
from .checkpoint import split_ns
from .properties import Job, Pilot, PropertyProtocol
from .property_stages import EXCHANGE_CKPT_NS
from .script import Protocol, Settings

SETUP_MIN = 3.0
WALL_FACTOR = 1.3
TG_MARGIN = 50.0            # K above Tg (user decision 2026-11-23)
PILOT_CORES = (8, 16, 32)


class ExportRefused(RuntimeError):
    """A guard stopped the export; the message says what to do."""


class NeedPilot(ExportRefused):
    def __init__(self, missing: list[str]):
        self.missing = missing
        super().__init__("no measured speed fits this system on this cluster (" + "; ".join(missing) + "). Export "
                         "the pilot first (8, 16 and 32 cores, a few SUs: Export Pilot, or molforge property "
                         "export --speed-pilot); its speeds are recorded when its results come back, and then this "
                         "export goes ahead.")


class BelowTg(ExportRefused):
    """The hold temperature is less than Tg + 50 K: confirm to go ahead."""


class NeedNoisePilot(ExportRefused):
    """The system has no noise pilot and is too large for one here: export it as a small cluster bundle
    (``export_noise_pilot``), or skip it with a reason (ADR-0028 §4)."""


class Unresolvable(ExportRefused):
    """The feasibility check says the signal is not resolvable at this size: confirm to go ahead (ADR-0028 §4)."""

    def __init__(self, feasibility: dict):
        self.feasibility = feasibility
        super().__init__("the feasibility check says the signal is not resolvable at this size: "
                         + feasibility["text"] + " Confirm to export anyway; the confirmation is recorded in the run "
                         "record and the README.")


def feasibility_for(project, proto: PropertyProtocol, values: dict, settings: Settings, first: dict[str, Path],
                    replicas: int, cost_su: float | None = None, skip_noise_pilot: str | None = None,
                    run_pilot: bool = True, threads: int = 4, log=None, ctx: dict | None = None) -> dict | None:
    """The feasibility check of an export (ADR-0028 §4), with the noise pilot it needs: run here before the
    system's first export, or recorded as skipped with the user's reason. A box above
    ``feasibility.LOCAL_PILOT_MAX_ATOMS`` raises ``NeedNoisePilot``. ``run_pilot`` False: report only (the
    preflight). None for a protocol without a module. ``ctx``: the box's protocol context (workflow.protocol_ctx), so
    the pilot is the box's (an interface's silica–matrix columns, the z barostat, an ML potential's units)."""
    from ..properties import PROPERTIES
    from ..properties import feasibility as fz
    cls = PROPERTIES.get(proto.id)
    if cls is None:
        return None
    m = cls()
    nr = m.noise_run(values)
    data = Path(first[settings.data_file])
    stored = fz.stored_pilot(project, data, *nr) if nr is not None else None
    if (stored and (ctx or {}).get("interface") and "noise" in stored
            and "interaction_per_area" not in stored["noise"]):     # recorded before 2026-12-02 without the box's ctx
        (log or (lambda m: None))("noise pilot: the stored one has no silica–matrix columns; it is measured again")
        stored = None
    if nr is not None and stored is None:
        if skip_noise_pilot is not None:
            if not skip_noise_pilot.strip():
                raise ExportRefused("skipping the noise pilot needs a reason; it is recorded in the run record and "
                                    "README")
            fz.record_pilot(project, data, nr[0], nr[1], skipped=skip_noise_pilot)
        elif run_pilot:
            atoms = sp.atoms_in_data(data)
            if atoms > fz.LOCAL_PILOT_MAX_ATOMS:
                raise NeedNoisePilot(f"this system has {atoms} atoms, more than the {fz.LOCAL_PILOT_MAX_ATOMS} the "
                                     "noise pilot runs with here: export it as a small cluster bundle (Export Noise "
                                     "Pilot), or skip it with a reason")
            fz.run_pilot_here(project, settings, first, nr[0], nr[1], threads=threads, log=log, ctx=ctx)
    return fz.check(project, m, values, data, replicas, cost_su=cost_su)


def export_noise_pilot(project, proto: PropertyProtocol, values: dict, settings: Settings, files: dict[str, Path],
                       profile, account: str, partition: str = "single", cores: int = 8, run_ps: float = 100.0,
                       skip_smoke: str | None = None, threads: int = 4, log=None, ctx: dict | None = None,
                       env: str = "") -> dict:
    """The noise pilot of a large system as one small cluster bundle (user, 2026-11-29), with its account and SUs;
    its results, imported like any job's, are recorded for the system."""
    from ..properties import PROPERTIES
    from .properties import NoisePilot
    say = log or (lambda m: None)
    if not account:
        raise ExportRefused("name the allocation to charge: every bundle names its account explicitly")
    nr = PROPERTIES[proto.id]().noise_run(proto.values(**values))
    if nr is None:
        raise ExportRefused(f"{proto.name} has no noise pilot")
    T, npt = nr
    (job,) = NoisePilot().jobs(settings, ctx or {}, T=T, npt=npt, run_ps=run_ps)
    rec = ({"skipped": skip_smoke} if skip_smoke is not None else
           sm.run_smoke("noise", job.protocol, files, project.path(".molforge", "cache", "smoke", "noise_pilot"),
                        threads=threads, log=say))
    atoms = sp.atoms_in_data(files[settings.data_file])
    try:
        c = cost(profile.alias, job, atoms, cores)
        su, est, wall = c["su"], _readme_estimate(c), c["walltime_min"]
    except NeedPilot:
        ns = sum(job.ns.values())
        hours = ns / (20.0 * cores / 8) * 24 + SETUP_MIN / 60
        su, wall = hours * cores, 60
        est = (f"{su:.1f} SUs (about {hours * 60:.0f} min x {cores} cores: {ns:g} ns at an assumed 20 ns/day on 8 "
               f"cores, no measured speed for this size; 1 SU per core-hour)")
    d = project.path(".molforge", "cache", "export", "noise_pilot")
    d.mkdir(parents=True, exist_ok=True)
    (d / "in.protocol").write_bytes(job.script().encode("utf-8"))
    res = Resources(partition=partition, nodes=1, ntasks=cores, cpus_per_task=1, gpus=0, walltime_min=wall,
                    account=account, env=env)
    b = rb.export(project, {**files, "in.protocol": d / "in.protocol"}, profile, res, "noise_pilot", log=say,
                  estimate=est, su=su, notes=sm.readme_line(None if skip_smoke else [rec], skip_smoke),
                  record={"protocol": {"id": "noise_pilot", "for": proto.id, "settings": NoisePilot().values(
                      T=T, npt=npt, run_ps=run_ps), "data_file": settings.data_file}, "smoke": rec})
    say(f"noise pilot bundle {b.job.id}: {su:.1f} SUs on {account}")
    return {"job": b.job.id, "cores": cores, "SU": round(su, 1), "account": account, "folder": str(b.folder)}


def check_charges(params: Path) -> str | None:
    from ..ff.lammps_params import is_preview_charges
    from ..workflow import PREVIEW_CHARGES_WARNING, params_charge_method
    method = params_charge_method(params.read_text(encoding="utf-8", errors="replace"))
    if is_preview_charges(method):
        raise ExportRefused(PREVIEW_CHARGES_WARNING)
    return method


def check_tg(proto: PropertyProtocol, values: dict, tg: tuple[float, str] | None, confirm: bool) -> dict | None:
    """The temperature gate. Returns the record of the check (or None for protocols without a hold temperature)."""
    if proto.property == "shape_memory":
        return _check_tg_cycle(values, tg, confirm)
    if proto.property == "thermal_expansion":
        return _check_tg_expansion(proto, values, tg, confirm)
    if proto.property != "stress_relaxation":
        return None
    if tg is None:
        raise ExportRefused("a relaxation protocol needs the system's Tg: run the Tg scan first, or enter a value "
                            "with its source")
    T, (tg_k, src) = float(values["T"]), tg
    rec = {"T": T, "Tg": tg_k, "Tg_source": src, "margin": TG_MARGIN, "confirmed_below": False}
    if T < tg_k + TG_MARGIN:
        if not confirm:
            raise BelowTg(f"WARNING: the hold temperature {T:g} K is less than Tg + {TG_MARGIN:g} K = "
                          f"{tg_k + TG_MARGIN:g} K (Tg {tg_k:g} K, {src}). Below it the network may still be a glass "
                          "on the simulation's time scale, so the stress measures segmental relaxation, not exchange "
                          "(docs/phase3b.md §6, §9). Confirm to export anyway.")
        rec["confirmed_below"] = True
    return rec


def _check_tg_cycle(values: dict, tg: tuple[float, str] | None, confirm: bool) -> dict:
    """The shape-memory cycle (ADR-0029 §3): T_high at least Tg + 50 K and T_low at most Tg - 50 K."""
    if tg is None:
        raise ExportRefused("a shape-memory cycle needs the system's Tg: run the Tg scan first, or enter a value with "
                            "its source")
    hi, lo, (tg_k, src) = float(values["T_high"]), float(values["T_low"]), tg
    rec = {"T": hi, "T_low": lo, "Tg": tg_k, "Tg_source": src, "margin": TG_MARGIN, "confirmed_below": False}
    bad = []
    if hi < tg_k + TG_MARGIN:
        bad.append(f"T_high {hi:g} K is less than Tg + {TG_MARGIN:g} K = {tg_k + TG_MARGIN:g} K")
    if lo > tg_k - TG_MARGIN:
        bad.append(f"T_low {lo:g} K is more than Tg - {TG_MARGIN:g} K = {tg_k - TG_MARGIN:g} K")
    rec["text"] = ("; ".join(bad) + f" (Tg {tg_k:.0f} K, {src})") if bad else (
        f"T_high {hi:g} K and T_low {lo:g} K are at least {TG_MARGIN:g} K either side of Tg {tg_k:.0f} K ({src})")
    if bad:
        if not confirm:
            raise BelowTg(f"WARNING: {rec['text']}. The cycle may not fix or recover the shape on the simulation's "
                          "time scale. Confirm to export anyway.")
        rec["confirmed_below"] = True
    return rec


def with_tg(proto: PropertyProtocol, values: dict, tg: tuple[float, str] | None) -> dict:
    """``values`` with the system's Tg filled in, for a protocol that has a ``Tg`` setting left at 0 (the thermal
    expansion's temperatures are relative to it)."""
    if "Tg" not in proto.schema or tg is None or float(values.get("Tg") or 0.0) > 0:
        return values
    return {**values, "Tg": float(tg[0])}


def with_yield(proto: PropertyProtocol, values: dict, ys: tuple[float, str] | None) -> dict:
    """``values`` with the yield stress filled in (ADR-0040), for a protocol with a ``yield_MPa`` setting left at 0."""
    if "yield_MPa" not in proto.schema or ys is None or float(values.get("yield_MPa") or 0.0) > 0:
        return values
    return {**values, "yield_MPa": float(ys[0]), "yield_source": ys[1]}


def check_stresses(proto: PropertyProtocol, values: dict) -> dict | None:
    """The creep protocol's stresses (ADR-0040): resolvable (a yield with its source for fractions), positive, and
    a warning for any at or above the yield (it measures yielding, not creep). None for other protocols."""
    if proto.property != "creep":
        return None
    y = float(values.get("yield_MPa") or 0.0)
    src = str(values.get("yield_source") or "").strip()
    if y > 0 and not src:
        raise ExportRefused("the yield stress needs its source (yield_source): a tensile test of this project, a paper "
                            "or a measurement")
    try:
        sig = proto.stresses(values)
    except KeyError as e:
        raise ExportRefused(str(e).strip("'\"")) from None
    fr = [s / y for s in sig] if y > 0 else []
    above = [s for s in sig if y > 0 and s >= y]
    text = (f"σ {', '.join(f'{s:.4g}' for s in sig)} MPa" + (
        f": {', '.join(f'{f:.2f}' for f in fr)} of the yield {y:.4g} MPa ({src})" if y > 0 else
        " (given in MPa; no yield stress to compare with)"))
    if above:
        text += f"; {', '.join(f'{s:.4g}' for s in above)} MPa is at or above the yield: it measures yielding, not creep"
    return {"stresses_MPa": sig, "yield_MPa": y or None, "yield_source": src or None, "fractions": fr,
            "above_yield": bool(above), "text": text}


def _check_tg_expansion(proto, values: dict, tg: tuple[float, str] | None, confirm: bool) -> dict:
    """The thermal expansion (ADR-0031 §2): every temperature at least 30 K below Tg, where the glass's α does not
    include the transition."""
    from .properties import EXPANSION_BELOW_HIGH
    if tg is None:
        raise ExportRefused("the thermal expansion needs the system's Tg: run the Tg scan first, or enter a value with "
                            "its source")
    tg_k, src = tg
    lo, hi = proto.range_of({**values, "Tg": float(values.get("Tg") or 0.0) or tg_k})
    rec = {"T": hi, "T_low": lo, "Tg": tg_k, "Tg_source": src, "margin": EXPANSION_BELOW_HIGH,
           "confirmed_below": False}
    ok = hi <= tg_k - EXPANSION_BELOW_HIGH
    rec["text"] = (f"{lo:g}–{hi:g} K, every temperature at least {EXPANSION_BELOW_HIGH:g} K below Tg {tg_k:.0f} K "
                   f"({src})") if ok else (f"T_high {hi:g} K is above Tg − {EXPANSION_BELOW_HIGH:g} K = "
                                           f"{tg_k - EXPANSION_BELOW_HIGH:g} K (Tg {tg_k:.0f} K, {src})")
    if not ok:
        if not confirm:
            raise BelowTg(f"WARNING: {rec['text']}. Near Tg the volume does not follow one straight line, and the "
                          "glass's α includes the transition. Confirm to export anyway.")
        rec["confirmed_below"] = True
    return rec


def _kind(job: Job) -> str:
    if job.ns.get("reaxff", 0) > 0:
        return "reaxff"
    return "exchange" if job.ns.get("exchange", 0) > 0 else "md"


def box_z(data: Path) -> float | None:
    """The box height (Å) of a LAMMPS data file, from its ``zlo zhi`` line."""
    try:
        with open(data, encoding="utf-8", errors="replace") as f:
            for _ in range(60):
                w = f.readline().split()
                if len(w) >= 4 and w[2:4] == ["zlo", "zhi"]:
                    return float(w[1]) - float(w[0])
    except OSError:
        return None
    return None


def cost(cluster: str, job: Job, atoms: int, cores: int | None = None, box: float | None = None) -> dict:
    """Core count, speeds, hours, SUs and wall time of one job from measured speeds; raises NeedPilot. ``box``: the
    starting box's height, for stages that enlarge the box (``checkpoint.cost_weight``)."""
    kind = _kind(job)
    weighted = ck.cost_ns(job.protocol, box)
    larger = any(abs(weighted[k] - job.ns.get(k, 0.0)) > 1e-12 for k in weighted)
    ns_of = weighted if larger else job.ns
    if cores is None:
        got = sp.choose_cores(cluster, kind, atoms)
        if got is None:
            raise NeedPilot([f"{kind} runs at about {atoms} atoms on {cluster}: not measured at 8, 16 and 32 cores"])
        cores = got[0]
    speeds, missing = {}, []
    for k, ns in ns_of.items():
        if ns <= 0:
            continue
        s = sp.lookup(cluster, cores, k, atoms)
        if s is None:
            missing.append(f"{k} runs at about {atoms} atoms on {cores} cores")
        speeds[k] = s
    if missing:
        raise NeedPilot(missing)
    hours = sum(ns / speeds[k].ns_per_day * 24 for k, ns in ns_of.items() if ns > 0) + SETUP_MIN / 60
    su = hours * cores
    # an exchange hold may continue up to MAX_RETRIES times from a checkpoint up to 0.1 ns back: wall time, not SUs
    retry_h = (ck.MAX_RETRIES * EXCHANGE_CKPT_NS / speeds["exchange"].ns_per_day * 24
               if ns_of.get("exchange", 0) > 0 and "exchange" in speeds else 0.0)
    basis = "; ".join(f"{job.ns[k]:g} ns {k}" + (f" (costing as {ns_of[k]:.4g} ns of the starting box: the long rNEMD "
                                                 "box, or the slab repeated along z with its k-space)"
                                                 if larger and abs(ns_of[k] - job.ns[k]) > 1e-12 else "")
                      + f" at {s.ns_per_day:.1f} ns/day ({s.basis})" for k, s in speeds.items())
    return {"job": job.name, "kind": kind, "cores": cores, "hours": hours, "su": su,
            "walltime_min": int(round(max(60, (hours * WALL_FACTOR + retry_h) * 60))), "basis": basis,
            "min_per_ns": {k: 24 * 60 / s.ns_per_day for k, s in speeds.items()}}


def _readme_estimate(c: dict) -> str:
    return (f"{c['su']:.1f} SUs ({c['hours']:.1f} h x {c['cores']} cores: {c['basis']}, plus start-up; 1 SU per "
            f"core-hour). Wall time requested: {c['walltime_min']} min ({WALL_FACTOR:g} x the projection).")


def script_sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def replica_jobs(proto: PropertyProtocol, settings: Settings, ctx: dict, values: dict, seed: int,
                 edited: dict[str, str] | None = None) -> list[Job]:
    """The jobs of the replica with velocity seed ``seed``. ``edited``: per job, a script the person edited on the
    Protocol page (replica 1's); every replica runs it with its own seeds (velocity ``seed``, exchange ``seed`` + 7)."""
    jobs = proto.jobs(settings, ctx, **{**values, "seed": seed})
    out = []
    for job in jobs:
        text = (edited or {}).get(job.name)
        if not text:
            out.append(job)
            continue
        p = Protocol.from_script(text, ctx)
        p.settings = replace(p.settings, seed=int(seed))
        for st in p.stages():
            if st.kind in ("strain_hold", "creep_hold") and int(st.params.get("exchange", 0)) == 1:
                st.params["seed"] = int(seed) + 7
        out.append(Job(job.name, p, split_ns(p)))
    return out


def _check_replicas(replica_files: list) -> None:
    missing = [k + 1 for k, f in enumerate(replica_files) if not f]
    if missing:
        raise ExportRefused(f"the network of replica {', '.join(map(str, missing))} is not ready: build it here, export "
                            "its cure bundle, or pick a network (Preflight, Replica networks)")


def smoke_jobs(project, proto: PropertyProtocol, jobs: list[Job], files: dict[str, Path], threads: int = 4,
               reuse: list[dict] | None = None, log=None) -> list[dict]:
    """Smoke-test replica 1's jobs; a record of the same script that passed (``reuse``, by its ``sha``) is kept."""
    have = {r.get("sha"): r for r in reuse or [] if r.get("passed")}
    out = []
    for j in jobs:
        sha = script_sha(j.script())
        if sha in have:
            out.append(have[sha])
            continue
        rec = sm.run_smoke(j.name, j.protocol, files, project.path(".molforge", "cache", "smoke", proto.id, j.name),
                           threads=threads, log=log)
        rec["sha"] = sha
        out.append(rec)
    return out


def export_property(project, proto: PropertyProtocol, values: dict, settings: Settings, ctx: dict,
                    replica_files: list[dict[str, Path]], profile, account: str, partition: str = "single",
                    cores: dict[str, int] | int | None = None, tg: tuple[float, str] | None = None,
                    confirm_below_tg: bool = False, skip_smoke: str | None = None, threads: int = 4,
                    edited: dict[str, str] | None = None, smoke_records: list[dict] | None = None, log=None,
                    skip_noise_pilot: str | None = None, confirm_unresolvable: bool = False, env: str = "") -> dict:
    """Every guard, then one bundle per job and replica. ``replica_files``: per replica, the input files by the
    name the protocol reads (data file, parameters, reaction templates); each replica its own network. ``skip_smoke``:
    the user's reason, or None to run the smoke test (the default). ``edited``: scripts edited on the Protocol page,
    per job. ``smoke_records``: smoke tests already passed (Preflight); one whose script is unchanged is not rerun."""
    say = log or (lambda m: None)
    if not account:
        raise ExportRefused("name the allocation to charge: every bundle names its account explicitly")
    for what, reason in (("smoke test", skip_smoke), ("noise pilot", skip_noise_pilot)):
        if reason is not None and not reason.strip():
            raise ExportRefused(f"skipping the {what} needs a reason; it is recorded in the run record and README")
    values = with_tg(proto, proto.values(**values), tg)
    if "yield_MPa" in proto.schema and not float(values.get("yield_MPa") or 0.0) > 0:
        from .preflight import yield_source
        values = with_yield(proto, values, yield_source(project))
    check_stresses(proto, values)
    _check_replicas(replica_files)
    first = replica_files[0]
    method = check_charges(Path(first[settings.params_file]))
    tg_rec = check_tg(proto, values, tg, confirm_below_tg)
    atoms = sp.atoms_in_data(first[settings.data_file])
    seeds = [int(values["seed"]) + k for k in range(len(replica_files))]
    per_rep = [replica_jobs(proto, settings, ctx, values, s, edited) for s in seeds]
    bz = box_z(first[settings.data_file])
    costs = {j.name: cost(profile.alias, j, atoms, cores if isinstance(cores, int) else (cores or {}).get(j.name), bz)
             for j in per_rep[0]}
    feas = feasibility_for(project, proto, values, settings, first, len(replica_files),
                           sum(c["su"] for c in costs.values()) * len(replica_files), skip_noise_pilot,
                           threads=threads, log=say, ctx=ctx)
    if feas is not None:
        say("feasibility: " + feas["text"])
        if feas["level"] == "confirm" and not confirm_unresolvable:
            raise Unresolvable(feas)
    from ..properties import feasibility as fz
    feas_rec = fz.summary_of(feas, confirm_unresolvable) if feas is not None else None
    if skip_smoke is not None:
        if not skip_smoke.strip():
            raise ExportRefused("skipping the smoke test needs a reason; it is recorded in the run record and README")
        smoke_recs = None
        say(f"smoke test SKIPPED by the user: {skip_smoke}")
    else:
        smoke_recs = smoke_jobs(project, proto, per_rep[0], first, threads, smoke_records, say)
    stage = project.path(".molforge", "cache", "export", proto.id)
    gid = project.create_group(proto.property, proto.id, seeds)
    out = []
    for k, (jobs, files) in enumerate(zip(per_rep, replica_files)):
        for job in jobs:
            c = costs[job.name]
            d = stage / f"r{k + 1}_{job.name}"
            d.mkdir(parents=True, exist_ok=True)
            (d / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
            bundle_files = {**{n: Path(f) for n, f in files.items()}, "in.protocol": d / "in.protocol"}
            conts = ck.continuation_templates(job.protocol, {**{"md": 0.0, "exchange": 0.0}, **c["min_per_ns"]},
                                              WALL_FACTOR)
            for tag, text in conts.items():
                (d / f"cont_{tag}.in").write_text(text, encoding="utf-8", newline="\n")
                bundle_files[f"cont_{tag}.in"] = d / f"cont_{tag}.in"
            notes = [sm.readme_line(smoke_recs, skip_smoke)]
            if feas is not None:
                notes.append(fz.record_line(feas, confirm_unresolvable))
            if conts:
                (d / "continue.sh").write_text(ck.CONTINUE_SH, encoding="utf-8", newline="\n")
                bundle_files["continue.sh"] = d / "continue.sh"
                if any(t.split("\n# extendable ")[1].startswith("1") for t in conts.values()):
                    (d / "retry.sh").write_text(ck.RETRY_SH, encoding="utf-8", newline="\n")   # user 2026-12-27
                    bundle_files["retry.sh"] = d / "retry.sh"
                x = c["min_per_ns"].get("exchange")
                su10 = 10.0 * x / 60.0 * c["cores"] if x else None
                notes.append(ck.readme_notes(job.ns.get("exchange", 0) > 0, account, su10))
            res = Resources(partition=partition, nodes=1, ntasks=c["cores"], cpus_per_task=1, gpus=0,
                            walltime_min=c["walltime_min"], account=account, env=env)
            record = {"protocol": {"id": proto.id, "version": proto.version, "property": proto.property,
                                   "job": job.name, "replica": k + 1, "settings": values, "charges": method,
                                   "tg_check": tg_rec,
                                   "edited": bool((edited or {}).get(job.name)), "feasibility": feas_rec},
                      "smoke": ({"skipped": skip_smoke} if skip_smoke is not None else
                                next(r for r in smoke_recs if r["job"] == job.name))}
            b = rb.export(project, bundle_files, profile, res, f"{proto.id}_{job.name}", log=say, group_id=gid,
                          replica=k + 1, seed=seeds[k], estimate=_readme_estimate(c), su=c["su"],
                          notes="\n\n".join(notes), record=record)
            out.append({"job": b.job.id, "replica": k + 1, "name": job.name, "cores": c["cores"],
                        "SU": round(c["su"], 1), "walltime_min": c["walltime_min"], "folder": str(b.folder)})
            say(f"replica {k + 1} {job.name}: bundle {b.job.id}, {c['su']:.1f} SUs on {account}")
    summary = {"group": gid, "protocol": proto.id, "settings": values, "account": account, "atoms": atoms,
               "jobs": out, "SU_total": round(sum(j["SU"] for j in out), 1), "smoke": smoke_recs or
               {"skipped": skip_smoke}, "tg_check": tg_rec, "feasibility": feas_rec}
    project.path("system", proto.id).mkdir(parents=True, exist_ok=True)
    (project.path("system", proto.id) / f"{gid}.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    return summary


def pilot_temperature(proto: PropertyProtocol, values: dict) -> float:
    """The temperature a speed pilot runs at for ``proto``: its ``T``; else the top of its range (``T_high``, or for a
    range set from Tg, Tg − 30 K: ``T_high`` 0 means that, not 0 K); else 600 K. ReaxFF degradation: the hottest
    temperature it holds at (``T_iso``'s highest, or ``T_end`` for a ramp)."""
    if proto.id == "reaxff_pyrolysis":
        if str(values.get("mode", "ramp")) == "isothermal":
            return max(float(t) for t in str(values["T_iso"]).replace(";", ",").split(",") if t.strip())
        return float(values["T_end"])
    if float(values.get("T") or 0.0) > 0:
        return float(values["T"])
    rng = getattr(proto, "range_of", None)
    if rng is not None:
        try:
            return float(rng(values)[1])
        except (KeyError, ValueError):
            pass
    if float(values.get("T_high") or 0.0) > 0:
        return float(values["T_high"])
    return 600.0


def pilot_probability(proto: PropertyProtocol, values: dict, T: float) -> float:
    """The exchange probability per attempt a speed pilot runs at: the production protocol's at the pilot's T (an
    exchange-rate scan scales it with Ea), else its ``prob``, else 1 (2026-12-27: the pilots had run at 1 whatever the
    production setting)."""
    f = getattr(proto, "probability", None)
    if f is not None and "T_low" in values:
        try:
            return float(f(values, T))
        except (KeyError, ValueError):
            pass
    return float(values.get("prob", 1.0))


def export_pilot(project, settings: Settings, ctx: dict, files: dict[str, Path], profile, account: str, T: float,
                 exchange: bool, partition: str = "single", skip_smoke: str | None = None, threads: int = 4,
                 log=None, qtb: bool = False, env: str = "", prob: float = 0.01) -> list[dict]:
    """The 8/16/32-core pilot bundles (smoke-tested like any export). Projection: 60 ps NPT plus 50 ps exchange at a
    conservative 20 ns/day on 8 cores (ReaxFF: 6 ps at 0.5 ns/day), scaled ideally; the pilot measures the real
    speeds. ``env``: the cluster's LAMMPS environment ("" = the profile's default)."""
    say = log or (lambda m: None)
    if not account:
        raise ExportRefused("name the allocation to charge: every bundle names its account explicitly")
    (job,) = Pilot().jobs(settings, ctx, T=T, exchange=int(exchange), qtb=int(qtb), prob=float(prob))
    rate = 0.5 if ctx.get("reaxff") else 20.0
    rec = ({"skipped": skip_smoke} if skip_smoke is not None else
           sm.run_smoke("pilot", job.protocol, files, project.path(".molforge", "cache", "smoke", "pilot"),
                        threads=threads, log=say))
    d = project.path(".molforge", "cache", "export", "pilot")
    d.mkdir(parents=True, exist_ok=True)
    (d / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
    out = []
    for n in PILOT_CORES:
        ns = sum(job.ns.values())
        hours = ns / (rate * n / 8) * 24 + SETUP_MIN / 60
        su = hours * n
        res = Resources(partition=partition, nodes=1, ntasks=n, cpus_per_task=1, gpus=0, walltime_min=60,
                        account=account, env=env)
        est = (f"{su:.1f} SUs (about {hours * 60:.0f} min x {n} cores: {ns:g} ns at an assumed {rate:g} ns/day on 8 "
               f"cores "
               f"scaled ideally; the pilot measures the real speed; 1 SU per core-hour)")
        b = rb.export(project, {**files, "in.protocol": d / "in.protocol"}, profile, res, f"pilot_{n}cores", log=say,
                      estimate=est, su=su, notes=sm.readme_line(None if skip_smoke else [rec], skip_smoke),
                      record={"protocol": {"id": "pilot", "T": T, "exchange": exchange, "prob": float(prob)},
                              "smoke": rec})
        out.append({"job": b.job.id, "cores": n, "SU": round(su, 1)})
    return out


def run_property_local(project, proto: PropertyProtocol, values: dict, settings: Settings, ctx: dict,
                       replica_files: list[dict[str, Path]], tg: tuple[float, str] | None = None,
                       confirm_below_tg: bool = False, skip_smoke: str | None = None, edited: dict[str, str] | None = None,
                       smoke_records: list[dict] | None = None, accel: str = "omp", threads: int = 4, log=None,
                       on_thermo=None, on_line=None, cancel=None) -> dict:
    """Run a property protocol on this PC: the guards and the smoke test as for an export (no cost), then every job of
    every replica in turn as a local job of one group, each analysed as Import Results analyses a cluster job."""
    from .. import workflow as wf
    from . import analysis
    say = log or (lambda m: None)
    values = with_tg(proto, proto.values(**values), tg)
    if "yield_MPa" in proto.schema and not float(values.get("yield_MPa") or 0.0) > 0:
        from .preflight import yield_source
        values = with_yield(proto, values, yield_source(project))
    check_stresses(proto, values)
    _check_replicas(replica_files)
    first = replica_files[0]
    method = check_charges(Path(first[settings.params_file]))
    tg_rec = check_tg(proto, values, tg, confirm_below_tg)
    seeds = [int(values["seed"]) + k for k in range(len(replica_files))]
    per_rep = [replica_jobs(proto, settings, ctx, values, s, edited) for s in seeds]
    if skip_smoke is not None:
        if not skip_smoke.strip():
            raise ExportRefused("skipping the smoke test needs a reason; it is recorded in the run record")
        smoke_recs = None
    else:
        smoke_recs = smoke_jobs(project, proto, per_rep[0], first, threads, smoke_records, say)
    gid = project.create_group(proto.property, proto.id, seeds)
    stage = project.path(".molforge", "cache", "local", proto.id)
    ran = []
    for k, (jobs, files) in enumerate(zip(per_rep, replica_files)):
        for job in jobs:
            if cancel and cancel():
                break
            d = stage / f"r{k + 1}_{job.name}"
            d.mkdir(parents=True, exist_ok=True)
            (d / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
            inputs = {**{n: Path(f) for n, f in files.items()}, "in.protocol": d / "in.protocol"}
            pf = wf.ProjectFiles(Path(files[settings.data_file]), Path(files[settings.params_file]),
                                 d / f"in.{proto.id}_{job.name}", project.path("structures"))
            pf.protocol.write_text(job.script(), encoding="utf-8", newline="\n")
            say(f"replica {k + 1} {job.name}: running here")
            jb, r, _v = wf.run_local(project, pf, accel, threads, say, on_thermo, on_line, cancel, group_id=gid,
                                     replica=k + 1, seed=seeds[k], inputs=inputs)
            record = {"id": proto.id, "version": proto.version, "property": proto.property, "job": job.name,
                      "replica": k + 1, "settings": values, "charges": method, "tg_check": tg_rec,
                      "edited": bool((edited or {}).get(job.name))}
            row = next(j for j in project.jobs() if j["id"] == jb.id)
            prov = {**json.loads(row.get("provenance") or "{}"), "protocol": record,
                    "smoke": ({"skipped": skip_smoke} if smoke_recs is None else
                              next(x for x in smoke_recs if x["job"] == job.name))}
            fields = {"provenance": prov}
            if row["status"] == "completed":
                summ = json.loads(row.get("summary") or "{}")
                try:
                    summ["protocol_result"] = analysis.analyse_job(jb.dir, record)
                except Exception as e:             # reported on the job; the run stands
                    summ["protocol_error"] = f"{type(e).__name__}: {e}"
                fields["summary"] = summ
            jb.update(row["status"], "property protocol record", **fields)
            ran.append({"job": jb.id, "replica": k + 1, "name": job.name, "status": row["status"]})
    summary = analysis.group_summary(project, gid)
    return {"group": gid, "jobs": ran, "summary": summary, "smoke": smoke_recs or {"skipped": skip_smoke}}
