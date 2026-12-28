"""Replica networks and the exchange context of property protocols (ADR-0023 §6; user decisions 2026-11-18, 2026-11-23).

On a crosslinked network, each replica of a property protocol runs on its own network. The networks are built
*before* the protocol, not by a cure inside each job, so every job of a replica (a step-strain replica's exchange-off
and exchange-on holds) starts from the same network. A network comes from one of three places:

* ``build_here``: pack and cure it on this PC (the recipe the current network was built with, its own seeds);
* ``export_cure``: a cure bundle the person runs on the cluster; Fetch / Import Results registers the network;
* ``add``: a network the project already has (any cured System with the recipe's type set).

Network 1 is the project's current system. Networks 2, 3, ... are stored in ``system/networks/net<k>/``: the data file
and the parameters under the names the protocol reads, ``network.cjson`` and ``network.json`` (where it came from,
its conversion and seeds). A replica network must have the same parameters as network 1 (the recipe's type set):
the protocol includes one parameter file.
"""
from __future__ import annotations

import copy
import json
from dataclasses import asdict
from pathlib import Path

from ..io.cjson import read_cjson, write_cjson


class NetworkError(ValueError):
    pass


def _dir(project, k: int) -> Path:
    return project.path("system", "networks", f"net{k}")


def _coeffs(text: str) -> list[str]:
    """The parameter lines that must agree (header comments name the system and may differ)."""
    return [ln.split("#", 1)[0].rstrip() for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]


def entry(project, k: int) -> dict | None:
    f = _dir(project, k) / "network.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else None


def pending_cures(project) -> dict[int, str]:
    """Replica networks whose cure bundle was exported and has not come back: {replica: job id}."""
    out = {}
    root = project.path("system", "cure_jobs")
    if not root.is_dir():
        return out
    done = {j["id"]: j["status"] for j in project.jobs()}
    for d in sorted(root.iterdir()):
        m = d / "replica_network.json"
        if m.exists() and done.get(d.name) not in ("completed", "failed", "cancelled", "timeout"):
            k = json.loads(m.read_text(encoding="utf-8"))["k"]
            if entry(project, k) is None:
                out[k] = d.name
    return out


def replicas(project, n: int, data_name: str, params_name: str, current: dict[str, Path]) -> list[dict]:
    """Per replica 1..n: ``{"k", "files"}`` with files {data_name: path, params_name: path} when its network is ready,
    else None, and ``source`` / ``pending`` (the cure job id) for the Preflight panel. ``current``: network 1's files."""
    pend = pending_cures(project)
    out = [{"k": 1, "files": dict(current), "source": "the project's current network"}]
    for k in range(2, n + 1):
        e = entry(project, k)
        if e is None:
            out.append({"k": k, "files": None, "source": None, "pending": pend.get(k)})
            continue
        d = _dir(project, k)
        files = {data_name: d / e["data"], params_name: d / e["params"]}
        from ..react.weld import GROUPS_FILE
        if (d / GROUPS_FILE).exists():                     # a weld stack's slab A count travels with its data
            files[GROUPS_FILE] = d / GROUPS_FILE
        out.append({"k": k, "files": files, "source": e["source"], "conversion": e.get("conversion")})
    return out


def replica_starts(project, n: int, data_name: str, params_name: str, current: dict[str, Path]) -> list[dict]:
    """For a system that is not a crosslinked network: replica k's own starting state where ``adopt-final --replica
    k`` stored one, else the project's box (each replica then differs only in its velocities)."""
    return [r if r["files"] and r["k"] > 1 else {"k": r["k"], "files": dict(current), "source": "the project's box"}
            for r in replicas(project, n, data_name, params_name, current)]


def add(project, k: int, system, ff, data_name: str, params_name: str, source: str, params_ref: str | None = None,
        **extra) -> dict:
    """Store a cured network as replica ``k``'s. ``params_ref``: network 1's parameter text, which this network's must
    match. Returns the entry."""
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    if k < 2:
        raise NetworkError("network 1 is the project's current system; replica networks are 2, 3, ...")
    s = copy.deepcopy(system)
    ff.retype(s)
    d = _dir(project, k)
    d.mkdir(parents=True, exist_ok=True)
    write_params(s, d / params_name)
    if params_ref is not None and _coeffs((d / params_name).read_text(encoding="utf-8")) != _coeffs(params_ref):
        (d / params_name).unlink()
        raise NetworkError(f"network {k} does not have the current network's parameters (another recipe or type set); "
                           "every replica runs the same parameter file")
    write_data(s, d / data_name, "full")
    write_cjson(s, d / "network.cjson")
    conv = (s.meta.get("crosslink") or {}).get("conversion")
    e = {"k": k, "data": data_name, "params": params_name, "source": source, "conversion": conv,
         "atoms": int(s.n_atoms), **extra}
    (d / "network.json").write_text(json.dumps(e, indent=1), encoding="utf-8")
    return e


def add_state(project, k: int, system, data_name: str, params_file: Path, source: str, **extra) -> dict:
    """Store an uncrosslinked system's starting state for replica ``k`` (a melt replica's final configuration, from
    ``adopt-final --replica k``). Its topology and types are the project box's, so the project's parameter file is
    copied as it is."""
    from ..io.lammps_data import write_data
    if k < 2:
        raise NetworkError("replica 1 starts from the project's box; replica states are 2, 3, ...")
    d = _dir(project, k)
    d.mkdir(parents=True, exist_ok=True)
    (d / params_file.name).write_text(params_file.read_text(encoding="utf-8"), encoding="utf-8")
    write_data(system, d / data_name, "full")
    write_cjson(system, d / "network.cjson")
    e = {"k": k, "data": data_name, "params": params_file.name, "source": source, "conversion": None,
         "atoms": int(system.n_atoms), **extra}
    (d / "network.json").write_text(json.dumps(e, indent=1), encoding="utf-8")
    return e


def remove(project, k: int) -> None:
    import shutil
    d = _dir(project, k)
    if d.is_dir():
        shutil.rmtree(d)


def network_system(project, k: int):
    return read_cjson(_dir(project, k) / "network.cjson")


# --------------------------------------------------------------------------- building
def prepare(project, spec: dict, log=None):
    """The recipe the network was built with, prepared as when it was built (cached molecules and charges)."""
    from ..react import recipes
    from ..react.reaction import CHARGE_DEPTH
    return recipes.prepare(recipes.recipe_from_dict(spec["recipe"]), spec["charge_method"],
                           project.path(".molforge", "cache", "react"), log,
                           cache=project.path("structures", "react_models"),
                           charge_depth=int(spec.get("charge_depth", CHARGE_DEPTH)), fits=spec.get("fits"))


def seeds(spec: dict, k: int) -> tuple[int, int]:
    """Packing and cure seeds of replica ``k``'s network: network 1's, plus k - 1."""
    return int(spec["pack_seed"]) + k - 1, int(spec["settings"].get("seed", 1)) + k - 1


def _settings(spec: dict, cure_seed: int):
    from ..react import bondreact as br
    from ..react import crosslink as cl
    return cl.CureSettings(**{**spec["settings"], "seed": cure_seed}), br.BondReactSettings(**spec["bond_react"])


def weld_lateral(spec: dict, prep) -> float:
    """The in-plane edge of a weld's slabs: network 1's, else from the counts and density (the same for both)."""
    from ..build.packmol import PackSpec, slab_dims
    w = spec["weld"]
    if w.get("lateral"):
        return float(w["lateral"])
    specs = [PackSpec(prep.mol[n], int(spec["counts"][n])) for n in prep.recipe.monomers]
    return slab_dims(specs, float(spec["density"]), None, float(w.get("aspect", 1.0)))[0]


def build_here(project, spec: dict, k: int, data_name: str, params_name: str, params_ref: str | None, log=None) -> dict:
    """Pack and cure replica ``k``'s network on this PC (the recipe, counts and density of network 1, its own seeds).
    For a weld (``spec["weld"]``), its two-slab stack (ADR-0025)."""
    from ..react import recipes
    if spec.get("prebuilt"):
        raise NetworkError("this network's box was built outside its recipe (ADR-0053): its replica networks are cure "
                           "bundles (Export Cure Bundles, or molforge dioxaborolane-network --replica k), not Build Here")
    prep = prepare(project, spec, log)
    pack, cure = seeds(spec, k)
    cs, brs = _settings(spec, cure)
    if spec.get("weld"):
        w = spec["weld"]
        st, results = recipes.weld_stack(prep, spec["counts"], float(spec["density"]),
                                         project.path(".molforge", "cache", "networks", f"net{k}"), cs, pack,
                                         float(w.get("aspect", 1.0)), float(w.get("gap", 3.0)), log, brs)
        e = add(project, k, st, prep.ff, data_name, params_name,
                f"weld stack cured here (packing seeds {pack}/{pack + recipes.WELD_SEED_STEP}, cure seeds {cure}/"
                f"{cure + recipes.WELD_SEED_STEP}), slab conversions {results[0].conversion:.0%} and "
                f"{results[1].conversion:.0%}", params_ref, pack_seed=pack, cure_seed=cure)
        write_weld(project, k, st)
        return e
    if spec.get("surface"):                     # cured in place against the same surface (ADR-0030), its own seeds
        _, res = recipes.surface_cure(prep, spec["counts"], float(spec["density"]),
                                      project.path(".molforge", "cache", "networks", f"net{k}"), spec["surface"], cs,
                                      pack, log, brs)
        return add(project, k, res.system, recipes.surface_ff(prep, spec["surface"]), data_name, params_name,
                   f"cured here against {res.system.meta['surface']['name']} (packing seed {pack}, cure seed {cure}), "
                   f"conversion {res.conversion:.0%}", params_ref, pack_seed=pack, cure_seed=cure)
    _, res = recipes.cure(prep, spec["counts"], float(spec["density"]), project.path(".molforge", "cache", "networks",
                          f"net{k}"), settings=cs, pack_seed=pack, log=log, bond_react=brs)
    return add(project, k, res.system, prep.ff, data_name, params_name,
               f"cured here (packing seed {pack}, cure seed {cure}), conversion {res.conversion:.0%}", params_ref,
               pack_seed=pack, cure_seed=cure)


def write_weld(project, k: int, system) -> Path:
    """``weld.json`` beside replica ``k``'s network: slab A's atom count and the stack's geometry."""
    from ..react.weld import write_groups
    f = _dir(project, k) / "weld.json"
    f.write_text(json.dumps(system.meta["weld"], indent=1), encoding="utf-8")
    write_groups(system.meta["weld"], _dir(project, k))
    return f


def current_weld_files(system, data_path) -> dict[str, Path]:
    """Network 1's ``weld.groups`` (beside the current data file) when the current system is a weld stack."""
    from ..react.weld import GROUPS_FILE, write_groups
    w = (getattr(system, "meta", None) or {}).get("weld")
    if not w:
        return {}
    return {GROUPS_FILE: write_groups(w, Path(data_path).parent)}


def weld_meta(project, k: int, current=None) -> dict | None:
    """The weld record of replica ``k``'s stack (network 1: the current system's ``meta["weld"]``)."""
    if k == 1:
        return (current.meta or {}).get("weld") if current is not None else None
    f = _dir(project, k) / "weld.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else None


def export_cure(project, spec: dict, k: int, profile, res, data_name: str, params_name: str, estimate: str | None = None,
                su: float | None = None, log=None):
    """Replica ``k``'s cure as a job bundle the person runs; Fetch / Import Results stores the network. Returns the
    bundle. For a weld, two bundles (slab A and slab B); the stack is made when both are back."""
    from ..react import recipes
    if spec.get("prebuilt"):
        return _export_prebuilt(project, spec, k, profile, res, data_name, params_name, estimate, su, log)
    if spec.get("surface") and spec.get("weld"):
        raise NetworkError("a weld is not cured against a surface")
    prep = prepare(project, spec, log)
    pack, cure = seeds(spec, k)
    cs, brs = _settings(spec, cure)
    if spec.get("weld"):
        from dataclasses import replace
        slab = {"lateral": weld_lateral(spec, prep), "aspect": float(spec["weld"].get("aspect", 1.0))}
        out = []
        for i, part in enumerate("ab"):
            step = i * recipes.WELD_SEED_STEP
            b = recipes.export_cure_bundle(project, prep, spec["counts"], float(spec["density"]), profile, res,
                                           settings=replace(cs, seed=int(cs.seed) + step), pack_seed=pack + step,
                                           charge_method=spec["charge_method"], bond_react=brs, log=log,
                                           estimate=estimate, su=su, slab=slab)
            (project.path("system", "cure_jobs", b.job.id) / "replica_network.json").write_text(json.dumps(
                {"k": k, "data": data_name, "params": params_name, "pack_seed": pack + step,
                 "cure_seed": int(cs.seed) + step, "weld_part": part, "gap": float(spec["weld"].get("gap", 3.0))},
                indent=1), encoding="utf-8")
            out.append(b)
        return out
    # against a surface (2026-12-09): packed against it and cured in place, as Build Here does
    b = recipes.export_cure_bundle(project, prep, spec["counts"], float(spec["density"]), profile, res, settings=cs,
                                   pack_seed=pack, charge_method=spec["charge_method"], bond_react=brs, log=log,
                                   estimate=estimate, su=su, surface=spec.get("surface"))
    (project.path("system", "cure_jobs", b.job.id) / "replica_network.json").write_text(json.dumps(
        {"k": k, "data": data_name, "params": params_name, "pack_seed": pack, "cure_seed": cure}, indent=1),
        encoding="utf-8")
    return b


def _export_prebuilt(project, spec: dict, k: int, profile, res, data_name: str, params_name: str, estimate, su, log):
    """Replica ``k``'s network of a box built outside the recipe: its builder again with seeds + k − 1, then the
    same cure, as a bundle (ADR-0053's dioxaborolane network)."""
    b = spec.get("builder") or {}
    if b.get("name") != "dioxaborolane":
        raise NetworkError("this network was built outside a recipe by a builder MolForge cannot run again; add "
                           "replica networks you built yourself (Replica networks: Add)")
    from ..react import dioxaborolane as dx
    bundle, seeds_used = dx.export_replica(project, spec, k, profile, res, estimate=estimate, su=su, log=log)
    (project.path("system", "cure_jobs", bundle.job.id) / "replica_network.json").write_text(json.dumps(
        {"k": k, "data": data_name, "params": params_name, **seeds_used}, indent=1), encoding="utf-8")
    return bundle


def _import_slab(project, r: dict, res, prep, params_ref, job_id: str, log=None) -> None:
    """One slab of a replica's weld came back: keep it; when the other is back too, stack them as the replica's
    network (slab A below slab B, ADR-0025)."""
    from ..react import weld
    k, part = int(r["k"]), r["weld_part"]
    d = _dir(project, k)
    d.mkdir(parents=True, exist_ok=True)
    write_cjson(res.system, d / f"slab_{part}.cjson")
    (d / f"slab_{part}.json").write_text(json.dumps({"job": job_id, "pack_seed": r["pack_seed"],
                                                      "cure_seed": r["cure_seed"], "conversion": res.conversion},
                                                     indent=1), encoding="utf-8")
    other = "b" if part == "a" else "a"
    if not (d / f"slab_{other}.cjson").exists():
        if log:
            log(f"replica {k}: slab {part.upper()} stored (job {job_id}); waiting for slab {other.upper()}")
        return
    a, b = read_cjson(d / "slab_a.cjson"), read_cjson(d / "slab_b.cjson")
    ia, ib = (json.loads((d / f"slab_{x}.json").read_text(encoding="utf-8")) for x in "ab")
    prep.ff.retype(a)
    prep.ff.retype(b)
    st = weld.stack(a, b, prep.ff, gap=float(r.get("gap", weld.GAP)), name=f"{prep.recipe.name}-weld")
    add(project, k, st, prep.ff, r["data"], r["params"],
        f"weld stack from cure bundles {ia['job']} and {ib['job']}, slab conversions {ia['conversion']:.0%} and "
        f"{ib['conversion']:.0%}", params_ref, job=f"{ia['job']}+{ib['job']}")
    write_weld(project, k, st)
    if log:
        log(f"replica {k}: weld stack stored ({st.n_atoms} atoms)")


def import_cure(project, job_id: str, source=None, params_ref: str | None = None, log=None) -> dict:
    """Import a cure bundle. A replica network's cure (``export_cure``) is stored as that replica's network
    (``replica_network`` = k in the result); any other cure returns ``cure`` = (prepared recipe, result) for the
    caller to adopt as the current network."""
    from ..react import recipes
    prep, res, summary = recipes.import_cure(project, job_id, source, log=log)
    m = project.path("system", "cure_jobs", job_id, "replica_network.json")
    if not m.exists():
        summary["cure"] = (prep, res)
        return summary
    r = json.loads(m.read_text(encoding="utf-8"))
    if summary["status"] == "completed" and r.get("weld_part"):
        _import_slab(project, r, res, prep, params_ref, job_id, log)
    elif summary["status"] == "completed":
        surface = (res.system.meta.get("crosslink") or {}).get("rebuild", {}).get("surface")
        ff = getattr(res, "network_ff", None) or (recipes.surface_ff(prep, surface) if surface else prep.ff)
        add(project, r["k"], res.system, ff, r["data"],
            r["params"],
            f"cure bundle {job_id} (packing seed {r['pack_seed']}, cure seed {r['cure_seed']}), conversion "
            f"{res.conversion:.0%}", params_ref, pack_seed=r["pack_seed"], cure_seed=r["cure_seed"], job=job_id)
        if log:
            log(f"network of replica {r['k']} stored from cure job {job_id} (conversion {res.conversion:.0%})")
    summary["replica_network"] = r["k"]
    return summary


# --------------------------------------------------------------------------- exchange context
def exchange_context(project, spec: dict, system, folder: Path, xs=None, log=None) -> tuple[dict, dict[str, Path]]:
    """``ctx["exchange"]`` of the step-strain exchange hold (``property_stages.StrainHold``) from the recipe the network
    was built with: the molecule lines, the ``fix bond/react`` lines with ``{prob}`` and ``{seed}`` (``{seed1}``, ...
    for further reactions), the atom types of the dynamic bonds; and the template files it reads."""
    prep = prepare(project, spec, log)
    ff = None
    if spec.get("prebuilt"):                 # chains built outside the recipe (ADR-0053): the network's own type set
        from ..react.recipes import network_ff_with
        ff = network_ff_with(prep, [system], project.path(".molforge", "cache", "react", "types_exchange"))
    return exchange_context_for(prep, system, folder, xs, ff=ff)


SITE_PAIRS = 3000              # initiator pairs tried per template by the site check (a sample on large networks)


def exchange_sites(network, templates, max_pairs: int = SITE_PAIRS) -> dict:
    """Which exchange templates have a site in the network now, by topology and types alone (distance ignored, as
    ``fix bond/react`` matches its pre-reaction templates). A template whose site needs a state the exchange itself
    creates (transesterification's diester and diol units) has none in a freshly cured network: that is normal. None
    at all means the templates' model compounds do not look like the network out to their 3-bond neighbourhood, and
    no exchange can happen."""
    from ..react.reaction import Reactor
    r = Reactor(network, templates, "template")
    found = {t.rdef.name: r.first_site(t, strict_types=True, max_pairs=max_pairs) is not None for t in templates}
    return {"templates": len(templates), "with_site": [n for n, ok in found.items() if ok],
            "without_site": [n for n, ok in found.items() if not ok], "max_pairs": max_pairs}


def exchange_context_for(prep, system, folder: Path, xs=None, ff=None) -> tuple[dict, dict[str, Path]]:
    """``exchange_context`` from a prepared recipe (``recipes.prepare``). ``ff``: the network's type set when it is
    not the recipe's (a prebuilt network's, ``recipes.network_ff_with``)."""
    ff = ff or prep.ff
    from ..react import bondreact as br
    from ..react.exchange import ExchangeSettings, dynamic_bond_types, dynamic_type_ids, guarded
    if not prep.exchange_templates:
        raise NetworkError(f"the recipe {prep.recipe.name} has no exchange reaction; the exchange-on job needs one")
    xs = xs or ExchangeSettings()
    from ..react.recipes import exchange_seed_molecules
    sites = br.site_templates(prep.exchange_templates, exchange_seed_molecules(prep), ff)
    notes = br.check_unambiguous(sites)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    br.write_templates(sites, folder, xs.h_max)
    molecules, files = [], {}
    for st in sites:
        molecules += [f"molecule        {st.ident}_pre {st.ident}_pre.mol",
                      f"molecule        {st.ident}_post {st.ident}_post.mol"]
        for n in (f"{st.ident}_pre.mol", f"{st.ident}_post.mol", f"{st.ident}.map"):
            files[n] = folder / n
    fix = [f"fix             rxn all bond/react stabilization yes statted {xs.xmax!r} &"]
    for k, st in enumerate(sites):
        r = st.template.rdef
        seed = "{seed}" if k == 0 else "{seed" + str(k) + "}"
        fix.append(f"                react {st.ident} all {xs.nevery} {r.rmin!r} {r.cutoff!r} {st.ident}_pre "
                   f"{st.ident}_post {st.ident}.map prob {{{'prob_retro' if r.retro else 'prob'}}} {seed} "
                   f"stabilize_steps {xs.stabilize_steps} "
                   f"custom_charges charged rescale_charges yes" + (" &" if k < len(sites) - 1 else ""))
    s = copy.deepcopy(system)
    ff.retype(s)
    site_check = exchange_sites(s, prep.exchange_templates)
    atoms, _ = dynamic_type_ids(s, prep.exchange_templates)
    if not atoms:
        raise NetworkError("no atom type of the exchange's dynamic bonds is in this network's type set")
    ctx = {"molecules": molecules, "fix": fix, "dyn_atom_types": " ".join(map(str, atoms)), "notes": notes,
           "settings": asdict(xs),
           # reactions whose probability per attempt is capped (exchange.refire_check), checked when the job is made
           "refire_guard": ({"reactions": guarded([st.template for st in sites]), "nevery": xs.nevery,
                             "stabilize_steps": xs.stabilize_steps} if guarded([st.template for st in sites]) else None),
           # the bonds the exchange breaks and forms, by type label: the analysis counts these, not every bond between
           # atoms of these types (an unreacted acid's C-OH is not an ester's C-O)
           "dyn_bond_labels": sorted("-".join(p) for p in dynamic_bond_types(prep.exchange_templates)),
           "site_check": site_check}
    from ..react.exchange import dissociative
    if dissociative(prep.exchange_templates):
        # what a dissociative hold may change, per event: the hold's conservation check reads it from the job folder
        import json

        from ..react.reaction import event_delta
        bal = {"reactions": {t.rdef.name: event_delta(t) for t in prep.exchange_templates}}
        (folder / BALANCE_FILE).write_text(json.dumps(bal, indent=1), encoding="utf-8")
        files[BALANCE_FILE] = folder / BALANCE_FILE
        ctx["dissociative"] = True
    return ctx, files


BALANCE_FILE = "exchange_balance.json"     # per-event count changes of a dissociative exchange (Diels-Alder)
