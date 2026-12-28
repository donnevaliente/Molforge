"""Usage: python scripts/ncmc_detailed_balance.py FOLDER [--molecules N] [--attempts N] [--protocol STEPS]
                                                  [--segment N] [--T K] [--pair-window A] [--bond-margin B]
                                                  [--charges resp|gasteiger] [--threads N] [--seed N]
                                                  [--proposal weighted|cutoff] [--proposal-width A]
                                                  [--cluster PROFILE --env NAME --account ALLOC [--chains 4]
                                                   [--cores 8] [--walltime H] [--warmup STEPS]]

The detailed-balance gate of the NCMC exchange engine (ADR-0049): liquid dimethyl disulfide (GAFF2, RESP), whose
disulfide metathesis gives dimethyl disulfide back. As in the Phase 3b.2 test: 1.05 g/mL, NVT, 400 K. Reports the
two identities of ``ncmc.balance_stats`` (Jarzynski and bounded Crooks forms, each within 2 SE), the acceptance,
the work and the end-point energy checks. Writes FOLDER/detailed_balance.json.

With --cluster the box is prepared here and the attempts run as independent chains on the cluster (user
2026-12-17): one bundle per chain in the MolForge project FOLDER/cluster, each with --attempts / --chains attempts
after its own --warmup steps of MD. Pool the returned chains with scripts/ncmc_gate_combine.py.
"""
# molforge-home: yours. its --cluster mode makes real bundles for your account: reads your cluster profile and records them in your allocation ledger. Run it yourself; tests, examples and
# documentation never run it.

import argparse
import json
from pathlib import Path

from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.engine.lammps_worker import Worker
from molforge.core.ff.lammps_params import write_params
from molforge.core.react import ncmc
from molforge.core.react import network as nw
from molforge.core.react import reaction as rx

ap = argparse.ArgumentParser()
ap.add_argument("folder")
ap.add_argument("--molecules", type=int, default=100)
ap.add_argument("--attempts", type=int, default=500)
ap.add_argument("--protocol", type=int, default=20000, help="steps of the switch")
ap.add_argument("--segment", type=int, default=500)
ap.add_argument("--T", type=float, default=400.0)
ap.add_argument("--pair-window", type=float, default=0.5)
ap.add_argument("--bond-margin", type=float, default=0.0)
ap.add_argument("--timestep", type=float, default=1.0)
ap.add_argument("--charges", default="resp")
ap.add_argument("--threads", type=int, default=4)
ap.add_argument("--seed", type=int, default=2027)
ap.add_argument("--density", type=float, default=1.05)
ap.add_argument("--proposal", default="weighted", choices=["weighted", "cutoff"],
                help="site weights: smooth outside the reaction's window (default) or its hard window")
ap.add_argument("--proposal-width", type=float, default=1.0, help="A: the weighted proposal's fall-off")
ap.add_argument("--cluster", default="", help="export the attempts as chains for this cluster profile")
ap.add_argument("--env", default="", help="the cluster's LAMMPS environment with the Python module (python-cpu)")
ap.add_argument("--account", default="")
ap.add_argument("--partition", default="single")
ap.add_argument("--chains", type=int, default=4)
ap.add_argument("--cores", type=int, default=8)
ap.add_argument("--walltime", type=float, default=6.0, help="hours per chain")
ap.add_argument("--warmup", type=int, default=50000, help="MD steps before each chain's first attempt")
ap.add_argument("--ms-step", type=float, default=2.0, help="projected LAMMPS ms/step on --cores cluster cores")
ap.add_argument("--ms-callback", type=float, default=1.2, help="projected ms/step of the worker's switched terms")
a = ap.parse_args()

root = Path(a.folder)
root.mkdir(parents=True, exist_ok=True)
m = from_smiles("CSSC", "dmds")
wf.parametrize(m, a.charges, workdir=root / "ff")
t = rx.build_template(rx.DISULFIDE_METATHESIS, [m, m], [m, m])
ff = nw.build_ff([m], root / "types")
box = nw.mixture([(m, a.molecules)], a.density, ff, seed=11, name="dmds", workdir=root / "pack")
ns = ncmc.NCMCSettings(T=a.T, attempts=a.attempts, segment_steps=a.segment, protocol_steps=a.protocol,
                       timestep=a.timestep, pair_window=a.pair_window,
                       bond_margin=a.bond_margin, seed=a.seed, proposal=a.proposal,
                       proposal_width=a.proposal_width)
# equilibrate first: minimisation, then 20 ps of Langevin MD (not counted)
pre = box.copy()
ff.retype(pre)
(root / "eq").mkdir(exist_ok=True)
write_params(pre, root / "eq" / "ff.params")
with Worker("cpu", a.threads) as lmp:
    pre, _, _ = ncmc._Engine(lmp, root / "eq", ns, ff).segment(pre, 20000, a.seed + 1, minimise=True)
if a.cluster:
    from molforge.core.project import Project
    from molforge.core.react import ncmc_gate as gate
    from molforge.core.remote.profile import ClusterProfile
    if a.attempts % a.chains:
        raise SystemExit(f"--attempts {a.attempts} is not a multiple of --chains {a.chains}")
    prof = ClusterProfile.load(a.cluster)
    cs = gate.with_chain_settings(ns, a.attempts // a.chains, a.warmup)
    h = gate.projected_hours(cs, a.ms_step, a.ms_callback)
    est = (f"projected {h:.1f} h per chain, {prof.su(h, a.cores):.0f} SU ({a.ms_step:g} ms/step for LAMMPS on {a.cores} "
           f"cores and {a.ms_callback:g} ms/step for the worker's switched terms, as given by --ms-step and "
           f"--ms-callback; the first gate's chains ran at about 0.9 ms/step in all on 8 cores); wall time "
           f"{a.walltime:g} h, so at most {prof.su(a.walltime, a.cores):.0f} SU per chain")
    proj_root = root / "cluster"
    proj = Project.open(proj_root) if (proj_root / "molforge.toml").exists() else Project.create(proj_root, git=False)
    ts = ncmc.TypeSet.from_ff(ff, [pre])
    bs = gate.export_chains(proj, pre, [t], ts, cs, prof, a.env, a.account, chains=a.chains, cores=a.cores,
                            walltime_h=a.walltime, partition=a.partition, base_seed=a.seed, estimate=est,
                            record={"charges": m.meta.get("charges", {}).get("method"), "molecules": a.molecules,
                                    "density": a.density}, log=print)
    print(est)
    print("bundles:", " ".join(b.job.id for b in bs))
    raise SystemExit(0)
out = ncmc.run_ncmc(pre, [t], ff, root / "ncmc", ns, log=print, threads=a.threads)
st = out.stats()
summary = {"charges": m.meta.get("charges", {}).get("method"), "molecules": a.molecules, "density": a.density,
           "T": a.T, "protocol_ps": ns.protocol_ps, "settings": out.to_dict()["settings"], "n_sites": out.n_sites,
           "attempts_without_site": out.no_site, "stats": st, "notes": out.notes, "wall_s": out.wall_s}
(root / "detailed_balance.json").write_text(json.dumps(summary, indent=1, default=float), encoding="utf-8")
print(json.dumps({k: v for k, v in summary.items() if k != "settings"}, indent=1, default=float))
