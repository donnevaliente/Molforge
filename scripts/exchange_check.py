"""The software check of a bond-exchange mechanism (Phase 3b.3; user, 2026-11-23: remaining mechanisms get software
checks only: it runs, and it conserves what it should). Used by scripts/thiol_disulfide_check.py and
scripts/transesterification_check.py. All local, no cluster:

1. the recipe typed and charged (Gasteiger by default: a software check, not a property result);
2. pack and cure a small box (fix bond/react);
3. the exchange on the cured network (fix bond/react; an accelerated test above 480 K);
4. conservation: the engine's check (typed network before and after) and the file check of the property protocols
   (``analysis/conservation.compare`` on the data files), which must agree;
5. the exchange-rate protocol's job generated for this network and smoke-tested.
"""
from __future__ import annotations

from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def run(work: Path, recipe, counts: dict[str, int], charge_method: str = "gasteiger", cache: Path | None = None,
        cure_T: float = 450.0, exchange_T: float = 600.0, exchange_steps: int = 20000, cure_steps: int = 60000,
        density: float = 1.0, threads: int = 4, census=None, log=print, prob: float = 0.01,
        prob_retro: float | None = None) -> dict:
    """``census(network) -> dict``: what the mechanism needs left after the cure (free thiols, OH groups, ...).
    ``prob`` and ``prob_retro``: probabilities per attempt (``prob_retro`` for a dissociative mechanism's retro
    reactions; None = prob)."""
    from molforge.core.analysis import conservation as cons
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.protocol import analysis as an
    from molforge.core.protocol import networks as nets
    from molforge.core.protocol import smoke as sm
    from molforge.core.protocol.properties import ExchangeRate
    from molforge.core.protocol.script import Settings
    from molforge.core.react import bondreact as br
    from molforge.core.react import crosslink as cl
    from molforge.core.react import exchange as xc
    from molforge.core.react import network as nw
    from molforge.core.react import recipes as rc

    work.mkdir(parents=True, exist_ok=True)
    prep = rc.prepare(recipe, charge_method, work / "prep", log, cache=cache or work / "models")
    out = {"recipe": recipe.name, "molecules": recipe.molecules, "counts": counts, "charges": charge_method,
           "templates": {"cure": len(prep.templates), "exchange": len(prep.exchange_templates)},
           "refit_terms": list(prep.ff.refit_terms)}

    # ---- cure
    cs = cl.CureSettings(T=cure_T, target=0.95, max_steps=cure_steps, equil_steps=2000, accel="cpu", threads=threads)
    _, res = rc.cure(prep, counts, density, work / "cure", settings=cs, pack_seed=11, log=log)
    net = res.system
    out["cure"] = {"conversion": res.conversion, "reactions": res.reactions, "atoms": int(net.n_atoms),
                   **(census(net) if census else {})}
    log(f"cured: conversion {res.conversion:.0%}, {net.n_atoms} atoms, {out['cure']}")

    # ---- exchange
    xs = xc.ExchangeSettings(T=exchange_T, accelerated_test=exchange_T > xc.PRODUCTION_T[1], steps=exchange_steps,
                             accel="cpu", threads=threads, thermo_every=500, bond_dump_every=500, prob=prob,
                             prob_retro=prob_retro)
    x = xc.run_exchange(net, prep.exchange_templates, rc.exchange_seed_molecules(prep), prep.ff, work / "exchange", xs,
                        log=log)
    c = x.conservation
    d = work / "exchange"
    _, dyn_bonds = xc.dynamic_type_ids(net, prep.exchange_templates)      # the bonds the templates break and form
    diss = xc.dissociative(prep.exchange_templates)
    if diss:
        from molforge.core.react.reaction import event_delta
        bal = {"reactions": {t.rdef.name: event_delta(t) for t in prep.exchange_templates}}
        fc = cons.compare(d / "data.in", d / "out.data", dyn_bonds, bal)
    else:
        fc = cons.compare(d / "data.in", d / "out.data", dyn_bonds)
    out["exchange"] = {"exchanges": x.exchanges, "events": int(sum(x.exchanges.values())), "time_ps": x.time_ps,
                       "engine_conservation": c, "file_conservation": fc, "notes": x.notes,
                       "topology_check_ok": all(v.get("ok", v["identical"]) for v in x.topology_check.values()),
                       "checks_agree": fc["conserved"] == c["conserved"]
                       and fc["dynamic_bonds_before"] == c["dynamic_bonds_before"]
                       and fc["original_dynamic_bonds_kept"] == c["original_dynamic_bonds_kept"]
                       and (not diss or fc["balance"]["measured"] == c["balance"]["measured"]),
                       "partner_changes_per_bond": (x.topology_relaxation or {}).get("partner_changes_per_bond_mean")}
    log(f"exchange: {out['exchange']['events']} events in {x.time_ps:.0f} ps; engine conserved {c['conserved']}, "
        f"file check conserved {fc['conserved']} ({fc['atoms_retyped']} atoms retyped)")

    # ---- the exchange-rate protocol on this network: generate, smoke-test
    job_dir = work / "rate"
    job_dir.mkdir(exist_ok=True)
    after = x.system
    write_data(after, job_dir / "net.data", "full")
    write_params(after, job_dir / "ff.params")
    lines = nw.header(after, "net.data", "ff.params", br.EXTRA)
    k = next(i for i, ln in enumerate(lines) if ln.startswith("read_data"))
    st = Settings(styles=[ln for ln in lines[:k] if ln.strip()], data_file="net.data", read_extra=br.EXTRA,
                  params_file="ff.params")
    ctx, tfiles = nets.exchange_context_for(prep, after, job_dir)
    (job,) = ExchangeRate().jobs(st, {"exchange": ctx}, T_low=exchange_T, T_high=exchange_T, hold_ns=2.0)
    files = {"net.data": job_dir / "net.data", "ff.params": job_dir / "ff.params", **tfiles}
    rec = sm.run_smoke(job.name, job.protocol, files, work / "rate_smoke", threads=threads, log=log)
    sc = an.hold_conservation(work / "rate_smoke", ExchangeRate.tag(exchange_T))
    out["site_check"] = nets.exchange_sites(after, prep.exchange_templates)
    out["rate_protocol"] = {"smoke": rec, "conservation": sc, "reactions_in_fix": len(ctx["fix"]) - 1,
                            "dyn_atom_types": ctx["dyn_atom_types"], "dyn_bond_labels": ctx["dyn_bond_labels"],
                            "declared_types_read": an.declared_bond_types(work / "rate_smoke")}
    out["passed"] = bool(out["exchange"]["events"] > 0 and c["conserved"] and fc["conserved"]
                         and out["exchange"]["checks_agree"] and out["exchange"]["topology_check_ok"]
                         and rec["passed"] and sc and sc["conserved"])
    return out
