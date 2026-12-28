"""Software check of the weld protocol (ADR-0025 step 7) on the reference vitrimer: DGEBA + 4-aminophenyl disulfide,
with disulfide metathesis as the exchange. All local, no cluster; Gasteiger charges and a small stack, so this checks
the software, not a property:

1. two slabs, each packed and cured between walls (fix bond/react), stacked with two interfaces;
2. the weld protocol's exchange-off and exchange-on jobs, smoke-tested, then run here with short times;
3. the analysis as on import: crossing bonds (none with exchange off, some with exchange on), interdiffusion,
   the pull, where it broke, and conservation of the exchange hold.

    python scripts/weld_check.py OUTDIR [--threads 4] [--hold-ps 100]

Writes OUTDIR/weld_check.json.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--hold-ps", type=float, default=100.0)
    ap.add_argument("--dgeba", type=int, default=8, help="DGEBA per slab (stoichiometric with half as many AFD)")
    a = ap.parse_args()
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.protocol import analysis as an
    from molforge.core.protocol import networks as nets
    from molforge.core.protocol import smoke as sm
    from molforge.core.protocol.properties import Weld
    from molforge.core.protocol.script import Settings
    from molforge.core.react import bondreact as br
    from molforge.core.react import crosslink as cl
    from molforge.core.react import network as nw
    from molforge.core.react import recipes as rc
    from molforge.core.react import weld

    t0 = time.time()
    work = a.outdir
    work.mkdir(parents=True, exist_ok=True)
    recipe = rc.epoxy_disulfide()
    prep = rc.prepare(recipe, "gasteiger", work / "prep", print, cache=work / "models")
    counts = {"epoxy": a.dgeba, "amine": a.dgeba // 2}
    cs = cl.CureSettings(T=450.0, target=0.9, max_steps=60000, equil_steps=2000, accel="cpu", threads=a.threads)
    st, results = rc.weld_stack(prep, counts, 1.1, work / "stack", cs, log=print)
    w = st.meta["weld"]
    out = {"recipe": recipe.name, "counts_per_slab": counts, "charges": "gasteiger", "atoms": st.n_atoms,
           "n_a": w["n_a"], "n_b": w["n_b"], "slab_conversions": [r.conversion for r in results],
           "lateral_A": st.meta["crosslink"]["rebuild"]["weld"]["lateral"]}
    run = work / "run"
    run.mkdir(exist_ok=True)
    write_data(st, run / "data.weld", "full")
    write_params(st, run / "ff.params")
    weld.write_groups(w, run)
    head = nw.header(st, "data.weld", "ff.params", br.EXTRA)
    k = next(i for i, ln in enumerate(head) if ln.startswith("read_data"))
    settings = Settings(styles=[ln for ln in head[:k] if ln.strip()], data_file="data.weld", params_file="ff.params",
                        read_extra=br.EXTRA)
    xctx, xfiles = nets.exchange_context_for(prep, st, run)
    ctx = {"weld": w, "exchange": xctx, "barostat": "z"}
    jobs = Weld().jobs(settings, ctx, heat_ps=20, hold_ps=100, nvt_ps=20, hold_ns=a.hold_ps / 1000.0, profile_ps=5,
                       ckpt_ns=a.hold_ps / 2000.0, bond_dump_ps=2, pull_rate=10.0, pull_strain=1.0)
    files = {"data.weld": run / "data.weld", "ff.params": run / "ff.params", weld.GROUPS_FILE: run / weld.GROUPS_FILE,
             **xfiles}
    out["smoke"] = {}
    res = {}
    from molforge.core.engine import lammps as engine
    for job in jobs:
        rec = sm.run_smoke(job.name, job.protocol, files, work / f"smoke_{job.name}", threads=a.threads, log=print)
        out["smoke"][job.name] = {"passed": rec["passed"], "wall_s": rec.get("wall_s")}
        d = work / f"job_{job.name}"
        d.mkdir(exist_ok=True)
        for n, f in files.items():
            (d / n).write_bytes(Path(f).read_bytes())
        (d / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
        print(f"job {job.name}: running ({job.ns})")
        r = engine.run(d, "in.protocol", accel="cpu", threads=a.threads)
        if r.returncode != 0 or r.errors:
            raise SystemExit(f"job {job.name} failed: {r.errors[:3]}")
        res[job.name] = an.weld_job(d, {"T": 600.0}, job.name)
        res[job.name]["replica"] = 1
        out[f"job_{job.name}"] = {"wall_s": round(r.wall_s, 1), **{k: res[job.name].get(k) for k in (
            "crossing_end", "crossing_per_nm2", "interface_area_nm2", "pull", "break", "conservation")},
            "profiles_last": (res[job.name].get("profiles") or {}).get("last"),
            "crossing_series": (res[job.name].get("crossing_series") or {}).get("crossing")}
    out["group"] = an.weld_group(list(res.values()))
    on, off = res["on"], res["off"]
    cons = on.get("conservation") or {}
    out["passed"] = bool(all(v["passed"] for v in out["smoke"].values()) and off.get("crossing_end") == 0
                         and (on.get("crossing_end") or 0) > 0 and cons.get("conserved", False)
                         and on.get("pull") and off.get("pull"))
    out["wall_s"] = round(time.time() - t0)
    (work / "weld_check.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    print(json.dumps({k: out[k] for k in ("atoms", "slab_conversions", "smoke", "passed", "wall_s")}, default=str))
    print("off crossing", off.get("crossing_end"), "on crossing", on.get("crossing_end"), "conserved",
          cons.get("conserved"))


if __name__ == "__main__":
    main()
