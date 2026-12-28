"""Usage: python scripts/disulfide_network.py FOLDER cure|encounters|fourcentre|onepair [STEPS]

DGEBA + AFD network (Gasteiger, bookkeeping only): cure, then disulfide exchange at 600 K.

Stages (argv[2]): "cure" builds and saves the network; "encounters" runs 200 ps with exchange off (prob 0) and
dumps positions; "fourcentre" and "onepair" run 200 ps with prob 1 under each criterion."""
import dataclasses
import json
import sys
from pathlib import Path

from molforge.core.home import isolate
from molforge.core.io.cjson import read_cjson, write_cjson
from molforge.core.react import crosslink as cl
from molforge.core.react import exchange as xc
from molforge.core.react import recipes as rc

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

root = Path(sys.argv[1])
stage = sys.argv[2]
root.mkdir(parents=True, exist_ok=True)
r = rc.epoxy_disulfide(epoxy_model="C1OC1COc1ccccc1")
p = rc.prepare(r, "gasteiger", root / "prep", cache=root / "models")
if stage == "cure":
    cs = cl.CureSettings(T=500.0, target=0.85, max_steps=300000, equil_steps=5000, accel="gpu", threads=4)
    box, res = rc.cure(p, {"epoxy": 64, "amine": 32}, 1.0, root / "cure", settings=cs, log=print)
    print("cure", res.conversion, res.reactions, res.notes, res.topology_check)
    write_cjson(res.system, root / "network.cjson")
    sys.exit()
net = read_cjson(root / "network.cjson")
p.ff.retype(net)
t = p.exchange_templates[0]
steps = int(sys.argv[3]) if len(sys.argv) > 3 else 200000
if stage == "encounters":
    xs = xc.ExchangeSettings(T=600.0, steps=steps, prob=0.0, dump_every=1000, accel="gpu", threads=4, accelerated_test=True)
elif stage == "fourcentre":
    xs = xc.ExchangeSettings(T=600.0, steps=steps, prob=0.01, accel="gpu", threads=4, accelerated_test=True)
elif stage == "onepair":
    t = dataclasses.replace(t, rdef=dataclasses.replace(t.rdef, constraints=()))
    xs = xc.ExchangeSettings(T=600.0, steps=steps, prob=0.01, accel="gpu", threads=4, accelerated_test=True)
out = xc.run_exchange(net, [t], [p.mol[n] for n in r.exchange_seed], p.ff, root / stage, xs, log=print)
print(json.dumps({k: v for k, v in out.to_dict().items() if k != "history"}, indent=1))
