"""Big CG melts from a fitted model (ADR-0054 §4).

A model fitted on a small atomistic box (``cg-target`` + ``cg-ibi``) is used to make a melt of many long chains:

1. **Chain pattern.** The model's own mapped chains give the repeat: which beads one repeat unit has (one mapping
   rule = one unit) and how consecutive units are bonded. Linear chains only; a network is mapped from its atomistic
   box instead (§5).
2. **Walk.** Each chain is grown bead by bead, every bond length, bond angle and dihedral drawn from the fitted
   model's target distributions (the atomistic melt's), with a hard core against the chain's own earlier beads
   (the distance where the like-pair g(r) first reaches 0.05). In a melt, chains are ideal beyond a few units
   (Flory), so a walk with the right local statistics starts near the right large-scale size: the idea behind
   Auhl et al. 2003 (J. Chem. Phys. 119, 12718). The chains are placed at random in a box at the model's density.
3. **Push-off.** The chains overlap; a soft cosine pair potential (LAMMPS pair_style soft) is ramped up over
   ``push_ps`` with the model's bonded tables on, then the model's pair tables take over (minimise, then NVT with a
   Langevin thermostat; NPT afterwards only for a constant-pressure model).
4. **Checks** (``analyse``): Rg, end-to-end, ⟨R²⟩/M against a measured value (e.g. Fetters et al. 1994), and the
   mean-square internal distances ⟨R²(n)⟩/n at the start and through the run, which show whether the push-off
   changed the chains and whether they have settled (Auhl 2003's test).

Units are LAMMPS ``real``.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import distributions as D
from . import ibi
from .mapping import Beads

AMU_A3_TO_G_CM3 = 1.66053906660


class MeltError(ValueError):
    pass


# --------------------------------------------------------------------------------------------------- pattern
@dataclass
class Pattern:
    """One repeat unit's beads and how unit k bonds to unit k + 1 (local bead indices)."""
    types: list[str]                 # bead types of one unit
    masses: list[float]
    intra: list[tuple[int, int]]     # bonds inside a unit
    inter: list[tuple[int, int]]     # (bead of unit k, bead of unit k + 1)
    mapping: str = ""

    @property
    def unit_mass(self) -> float:
        return float(sum(self.masses))


def pattern(beads: Beads, masses: np.ndarray, mapping) -> Pattern:
    """The repeat of a linear chain from a mapped box (one mapping rule, one match per repeat unit)."""
    if len(mapping.rules) != 1:
        raise MeltError(f"mapping {mapping.name!r} has {len(mapping.rules)} rules: big melts need a linear "
                        "homopolymer mapping (one rule per repeat unit); a network is mapped from its atomistic box")
    per = len(mapping.rules[0].bead_list())
    if beads.n % per:
        raise MeltError(f"{beads.n} beads don't split into units of {per}")
    unit = np.arange(beads.n) // per                         # map_atoms appends one match's beads together
    nb: dict[int, set] = {}
    for i, j in beads.bonds:
        ui, uj = unit[i], unit[j]
        if ui != uj:
            nb.setdefault(int(ui), set()).add(int(uj))
            nb.setdefault(int(uj), set()).add(int(ui))
    if any(len(v) > 2 for v in nb.values()):
        raise MeltError("a unit is bonded to more than two others: the model's system isn't linear chains")
    # walk the first chain from an end unit to find a middle pair of consecutive units
    mol0 = beads.mol[0]
    units0 = sorted({int(unit[b]) for b in np.flatnonzero(beads.mol == mol0)})
    ends = [u for u in units0 if len(nb.get(u, ())) <= 1]
    if len(units0) < 3 or not ends:
        raise MeltError("the model's chains are too short (fewer than three units) to read the repeat from")
    order, prev = [ends[0]], None
    while True:
        nxt = [u for u in nb.get(order[-1], ()) if u != prev]
        if not nxt:
            break
        prev = order[-1]
        order.append(nxt[0])
    k = len(order) // 2
    a, b = order[k], order[k + 1]
    ia, ib = a * per, b * per
    types = [beads.types[ia + q] for q in range(per)]
    if [beads.types[ib + q] for q in range(per)] != types:
        raise MeltError("consecutive units have different bead types: not a homopolymer")
    intra, inter = [], []
    for i, j in beads.bonds.tolist():
        if unit[i] == a and unit[j] == a:
            intra.append((i - ia, j - ia))
        elif {unit[i], unit[j]} == {a, b}:
            p, q = (i, j) if unit[i] == a else (j, i)
            inter.append((p - ia, q - ib))
    if len(inter) != 1:
        raise MeltError(f"consecutive units share {len(inter)} bonds; one is expected for a linear chain")
    um = [float(masses[ia + q]) for q in range(per)]
    return Pattern(types, um, sorted(intra), inter, mapping.name)


def backbone(pat: Pattern) -> list[int]:
    """The unit's beads on the chain's path, in order: from the bead the previous unit bonds to, to the bead that
    bonds to the next (side beads left out)."""
    start, end = pat.inter[0][1], pat.inter[0][0]
    nbr: dict[int, list[int]] = {}
    for i, j in pat.intra:
        nbr.setdefault(i, []).append(j)
        nbr.setdefault(j, []).append(i)
    path, prev = [start], {start: -1}
    queue = [start]
    for v in queue:
        for w in nbr.get(v, []):
            if w not in prev:
                prev[w] = v
                queue.append(w)
    if end not in prev:
        raise MeltError("the unit's entry and exit beads aren't joined inside the unit")
    path, v = [], end
    while v != -1:
        path.append(v)
        v = prev[v]
    return path[::-1]


def chain(pat: Pattern, units: int):
    """Bead types, masses and bonds (local indices) of one chain of ``units`` repeat units."""
    per = len(pat.types)
    types = pat.types * units
    masses = np.tile(pat.masses, units)
    bonds = [(u * per + i, u * per + j) for u in range(units) for i, j in pat.intra]
    bonds += [(u * per + i, (u + 1) * per + j) for u in range(units - 1) for i, j in pat.inter]
    return types, masses, np.array(sorted(tuple(sorted(b)) for b in bonds), np.int64)


# --------------------------------------------------------------------------------------------------- walk
def _sampler(x: np.ndarray, p: np.ndarray):
    p = np.clip(np.asarray(p, float), 0, None)
    if p.sum() <= 0:
        raise MeltError("an empty target distribution")
    c = np.cumsum(p) / p.sum()
    w = float(x[1] - x[0]) if len(x) > 1 else 0.0

    def draw(rng, n=1):
        i = np.searchsorted(c, rng.random(n))
        return x[np.minimum(i, len(x) - 1)] + (rng.random(n) - 0.5) * w
    return draw


def _key(types, idx):
    t = [types[i] for i in idx]
    return "-".join(min(t, t[::-1]))


def _place(a, b, c, r, theta_deg, phi_deg):
    """The point d with |cd| = r, angle bcd = θ, dihedral abcd = φ (NeRF)."""
    th, ph = math.radians(theta_deg), math.radians(phi_deg)
    bc = c - b
    bc /= np.linalg.norm(bc)
    n = np.cross(b - a, bc)
    nn = np.linalg.norm(n)
    if nn < 1e-8:                                    # a, b, c in line: any perpendicular
        n = np.cross(bc, [1.0, 0, 0] if abs(bc[0]) < 0.9 else [0, 1.0, 0])
        nn = np.linalg.norm(n)
    n /= nn
    m = np.cross(n, bc)
    d2 = np.array([-r * math.cos(th), r * math.sin(th) * math.cos(ph), r * math.sin(th) * math.sin(ph)])
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def hard_core(target: D.Dist, level: float = 0.05) -> dict[str, float]:
    """For each pair key, the first r where the target g(r) reaches ``level``."""
    out = {}
    for k, (r, g) in target.rdf.items():
        i = np.flatnonzero(g >= level)
        out[k] = float(r[i[0]]) if len(i) else 3.0
    return out


def walk(types: list[str], bonds: np.ndarray, target: D.Dist, rng, core: dict[str, float],
         tries: int = 60) -> tuple[np.ndarray, int]:
    """Positions of one chain grown in bond order from bead 0. Returns (x, beads placed without meeting the hard
    core after ``tries`` draws: the best draw is kept)."""
    n = len(types)
    nbr: list[list[int]] = [[] for _ in range(n)]
    for i, j in bonds.tolist():
        nbr[i].append(j)
        nbr[j].append(i)
    parent = [-1] * n
    order, seen = [0], {0}
    for v in order:                                   # breadth-first: parents placed before children
        for w in sorted(nbr[v]):
            if w not in seen:
                seen.add(w)
                parent[w] = v
                order.append(w)
    if len(order) != n:
        raise MeltError("the chain's bonds don't join all its beads")
    draws: dict = {}

    def get(kind, key):
        if (kind, key) not in draws:
            src = getattr(target, kind)
            if key not in src:
                raise MeltError(f"the model has no {kind[:-1]} distribution {key}")
            draws[(kind, key)] = _sampler(*src[key])
        return draws[(kind, key)]

    x = np.zeros((n, 3))
    placed = np.zeros(n, bool)
    misses = 0
    for v in order[1:]:
        p = parent[v]
        g = parent[p] if parent[p] >= 0 else next((w for w in nbr[p] if placed[w] and w != v), -1)
        r_draw = get("bonds", _key(types, (p, v)))
        if g < 0:                                     # the second bead: any direction
            d = rng.normal(size=3)
            x[v] = x[p] + r_draw(rng)[0] * d / np.linalg.norm(d)
            placed[v] = True
            continue
        a_draw = get("angles", _key(types, (g, p, v)))
        gg = parent[g] if parent[g] >= 0 else next((w for w in nbr[g] if placed[w] and w != p), -1)
        dkey = _key(types, (gg, g, p, v)) if gg >= 0 else None
        d_draw = get("dihedrals", dkey) if dkey and dkey in target.dihedrals else None
        near = set(nbr[v]) | {w for u in nbr[v] for w in nbr[u]}
        others = np.flatnonzero(placed)
        others = others[~np.isin(others, list(near))]
        lim = np.array([core.get(_key(types, (v, o)), 3.0) for o in others]) if len(others) else None
        best, best_gap = None, -np.inf
        for _ in range(tries):
            r, th = r_draw(rng)[0], a_draw(rng)[0]
            ph = d_draw(rng)[0] if d_draw is not None else rng.uniform(-180, 180)
            if gg >= 0:
                y = _place(x[gg], x[g], x[p], r, th, ph)
            else:                                     # the third bead: angle only, random azimuth
                aux = x[g] + rng.normal(size=3)
                y = _place(aux, x[g], x[p], r, th, ph)
            if lim is None:
                best, best_gap = y, 0.0
                break
            gap = float(np.min(np.linalg.norm(x[others] - y, axis=1) - lim))
            if gap > best_gap:
                best, best_gap = y, gap
            if gap >= 0:
                break
        if best_gap < 0:
            misses += 1
        x[v] = best
        placed[v] = True
    return x, misses


# --------------------------------------------------------------------------------------------------- build
def load_model(model: Path):
    from .mapping import Mapping
    from .workflow import CGError, _load, ensemble_of
    model = Path(model)
    stf = model / "ibi" / "final_state.json"
    if not stf.exists():
        raise MeltError(f"{model}: run cg-ibi first (no ibi/final_state.json)")
    try:
        rec, beads, masses, tgt, _x, _L = _load(model)
    except CGError as e:
        raise MeltError(str(e)) from None
    return {"rec": rec, "beads": beads, "masses": masses, "target": tgt, "state": ibi.load_state(stf),
            "ensemble": ensemble_of(model), "mapping": Mapping.from_json(rec["mapping"]),
            "settings": json.loads((model / "ibi_settings.json").read_text(encoding="utf-8"))
            if (model / "ibi_settings.json").exists() else {}}


def build(model: Path, out: Path, chains: int, units: int, seed: int = 1, density: float | None = None,
          say=print) -> dict:
    """Walk ``chains`` chains of ``units`` repeat units and place them at random in a cube at the model's bead
    density (or ``density`` g/cm³). Writes ``start.npz`` and ``melt.json`` in ``out``."""
    if chains < 1 or units < 3:
        raise MeltError("at least one chain of three units")
    m = load_model(model)
    pat = pattern(m["beads"], m["masses"], m["mapping"])
    tgt: D.Dist = m["target"]
    types1, masses1, bonds1 = chain(pat, units)
    per_chain = len(types1)
    n = chains * per_chain
    mass_total = chains * float(masses1.sum())
    if density is None:
        rho_beads = m["beads"].n / tgt.volume                         # the model's own bead density
        vol = n / rho_beads
    else:
        vol = mass_total * AMU_A3_TO_G_CM3 / density
    L = vol ** (1 / 3)
    rng = np.random.default_rng(seed)
    core = hard_core(tgt)
    xs, misses = [], 0
    for c in range(chains):
        x, miss = walk(types1, bonds1, tgt, rng, core)
        misses += miss
        xs.append(x - x.mean(0) + rng.random(3) * L)                  # centre of mass anywhere in the box
    x = np.concatenate(xs)
    types = types1 * chains
    bonds = np.concatenate([bonds1 + c * per_chain for c in range(chains)])
    mol = np.repeat(np.arange(1, chains + 1), per_chain)
    masses = np.tile(masses1, chains)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / "start.npz", x=x, L=np.full(3, L), bonds=bonds, mol=mol, masses=masses,
             types=np.array(types))
    rho = mass_total / vol * AMU_A3_TO_G_CM3
    last = (units - 1) * len(pat.types)                              # the first bead of the last unit
    ree2 = [float(((xc[last] - xc[0]) ** 2).sum()) for xc in xs]
    rec = {"model": str(model), "ensemble": m["ensemble"], "mapping": pat.mapping, "chains": chains,
           "units": units, "beads_per_unit": len(pat.types), "beads": n, "unit_mass": pat.unit_mass,
           "chain_mass": float(masses1.sum()), "box_A": L, "density_g_cm3": rho, "seed": seed,
           "walk_misses": misses, "T": float(m["rec"].get("T") or m["settings"].get("T") or 0),
           "rc": float(m["rec"]["rc"]), "start_ree2_over_M": float(np.mean(ree2)) / float(masses1.sum()),
           "backbone": backbone(pat)}
    (out / "melt.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    say(f"{chains} chains × {units} units ({n} beads), box {L:.1f} Å, {rho:.4f} g/cm³; walk: ⟨R²⟩/M "
        f"{rec['start_ree2_over_M']:.3f} Å² mol/g at the start"
        + (f"; {misses} bead(s) placed inside the hard core after 60 draws" if misses else ""))
    return rec


def _beads_obj(types, bonds, mol) -> Beads:
    n = len(types)
    return Beads(np.arange(n), list(types), [np.array([i]) for i in range(n)], bonds, mol)


def write_run(out: Path, push_ps: float = 50.0, run_ps: float = 1000.0, dump_ps: float = 10.0,
              soft_max: float = 30.0, npt_atm: float | None = None) -> None:
    """LAMMPS inputs for the push-off and the run, in ``out`` (after ``build``)."""
    out = Path(out)
    rec = json.loads((out / "melt.json").read_text(encoding="utf-8"))
    m = load_model(Path(rec["model"]))
    if npt_atm is not None and m["ensemble"] == "fixed density":
        raise MeltError("a fixed-density model runs at constant volume only (its pressure isn't matched)")
    st = np.load(out / "start.npz")
    types = [str(t) for t in st["types"]]
    beads = _beads_obj(types, st["bonds"], st["mol"])
    s = ibi.Settings(**{k: v for k, v in m["settings"].items() if k in ibi.Settings.__dataclass_fields__})
    s.T = rec["T"] or s.T
    s.rc = rec["rc"]
    topo = D.topology(beads, dihedrals=bool(m["state"].dihedral) and s.dihedrals)
    from .workflow import missing_terms
    gaps = missing_terms(m["state"], beads, topo)
    if gaps:
        raise MeltError("the model has no potential for " + ", ".join(gaps))
    s_run = ibi.Settings(**{**s.__dict__, "run_ps": run_ps, "dump_ps": dump_ps, "equil_ps": 0.0})
    meta = ibi.write_inputs(out, beads, topo, st["x"], st["L"], st["masses"], m["state"], s_run, npt_atm=npt_atm)
    lines = (out / "in.cg").read_text(encoding="ascii").splitlines()
    core = hard_core(m["target"])
    rs = max(core.values()) * 1.0
    tid = {t: i + 1 for i, t in enumerate(meta["types"])}
    steps_push = int(round(push_ps * 1000 / s.dt_fs))
    push = ["# push-off: soft cosine pairs ramped up, bonded tables on (Auhl et al. 2003)",
            f"pair_style soft {rs:.3f}", "pair_coeff * * 0.0",
            f"variable A equal ramp(0.0,{soft_max})", "fix ramp all adapt 1 pair soft a * * v_A",
            f"velocity all create {s.T} {s.seed} mom yes rot yes dist gaussian",
            f"fix t all langevin {s.T} {s.T} {100 * s.dt_fs} {s.seed + 1}",
            "fix lim all nve/limit 0.1", "thermo_style custom step temp press pe ebond eangle edihed evdwl",
            "thermo 1000", f"run {steps_push}", "unfix ramp", "unfix t", "unfix lim",
            "write_dump all custom pushed.dump id xu yu zu modify sort id",
            f"pair_style table linear {s.pair_points}"]
    for k in m["state"].pair:
        a, b = k.split("-")
        i, j = sorted((tid[a], tid[b]))
        push.append(f"pair_coeff {i} {j} pair.table {ibi._kw(k)} {s.rc}")
    # the soft push-off goes after the bonded coefficients and before the run (in place of its velocity line)
    at = next(i for i, ln in enumerate(lines) if ln.startswith("neighbor"))
    tail = [ln for ln in lines[at:] if not ln.startswith("velocity")]
    tail = [ln for ln in tail if not ln.startswith("run 0")]
    new = lines[:at] + [tail[0], tail[1], tail[2]] + push + [ln for ln in tail[3:]]
    # write the end state for the analysis
    new.append("write_data final.data nocoeff")
    (out / "in.cg").write_text("\n".join(new) + "\n", encoding="ascii")
    rec.update(push_ps=push_ps, run_ps=run_ps, dump_ps=dump_ps, soft_max=soft_max, soft_rc=rs,
               npt_atm=npt_atm, dt_fs=s.dt_fs)
    (out / "melt.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")


def run(out: Path, cores: int = 1, timeout: float = 7 * 24 * 3600) -> None:
    out = Path(out)
    rec = json.loads((out / "melt.json").read_text(encoding="utf-8"))
    s = ibi.Settings(cores=cores)
    ibi.run_lammps(out, s, timeout=timeout)
    rec["ran"] = True
    (out / "melt.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")


# --------------------------------------------------------------------------------------------------- analysis
def internal_distances(x: np.ndarray, per_chain: int, step: int, ns: np.ndarray) -> np.ndarray:
    """⟨R²(n)⟩/n over all chains for backbone separations n (in units), using one bead per unit (offset 0)."""
    xc = x.reshape(-1, per_chain, 3)[:, ::step]               # (chains, units, 3)
    out = []
    for n in ns:
        d = xc[:, n:] - xc[:, :-n]
        out.append(float((d ** 2).sum(-1).mean()) / n)
    return np.array(out)


def analyse(out: Path, start_frame: float = 0.5, ref_r2m: float | None = None, say=print) -> dict:
    """Chain sizes and internal distances from the run's dump (frames after ``start_frame`` × the run) and at the
    start (the walked chains). Writes ``analysis.json``."""
    out = Path(out)
    rec = json.loads((out / "melt.json").read_text(encoding="utf-8"))
    st = np.load(out / "start.npz")
    per = rec["beads"] // rec["chains"]
    bpu = rec["beads_per_unit"]
    units = rec["units"]
    ns = np.unique(np.round(np.geomspace(1, units - 1, 14)).astype(int))
    mc = rec["chain_mass"]
    masses = st["masses"][:per]

    def sizes(x):
        xc = x.reshape(-1, per, 3)
        cm = (xc * masses[None, :, None]).sum(1) / masses.sum()
        rg2 = ((((xc - cm[:, None]) ** 2).sum(-1) * masses[None]).sum(1) / masses.sum())
        ree2 = ((xc[:, (units - 1) * bpu] - xc[:, 0]) ** 2).sum(-1)
        return rg2, ree2

    rg2_0, ree2_0 = sizes(st["x"])
    res = {"start": {"rg_A": float(np.sqrt(rg2_0.mean())), "ree2_over_M": float(ree2_0.mean() / mc),
                     "rg2x6_over_M": float(6 * rg2_0.mean() / mc),
                     "internal": internal_distances(st["x"], per, bpu, ns).tolist()}, "n": ns.tolist()}
    pushed = out / "pushed.dump"
    if pushed.exists():
        a = np.loadtxt(pushed, skiprows=9)
        xp = a[np.argsort(a[:, 0]), 1:4]
        rg2p, ree2p = sizes(xp)
        res["pushed"] = {"rg_A": float(np.sqrt(rg2p.mean())), "ree2_over_M": float(ree2p.mean() / mc),
                         "internal": internal_distances(xp, per, bpu, ns).tolist()}
    dump = out / "cg.dump"
    if dump.exists():
        frames = [(ts, x) for ts, x, _ in ibi.read_cg_dump(dump)]
        if frames:
            k0 = int(len(frames) * start_frame)
            use = frames[k0:] or frames[-1:]
            rg2s, ree2s, ints = [], [], []
            for _ts, x in use:
                a_, b_ = sizes(x)
                rg2s.append(a_)
                ree2s.append(b_)
                ints.append(internal_distances(x, per, bpu, ns))
            rg2s, ree2s = np.array(rg2s), np.array(ree2s)
            chain_ree2 = ree2s.mean(0)                            # per chain, over frames
            res["run"] = {"frames": len(use), "t_ps": [float(t * rec.get("dt_fs", 2.0) / 1000) for t, _ in use[:1]
                                                       + use[-1:]],
                          "rg_A": float(np.sqrt(rg2s.mean())), "ree_A": float(np.sqrt(ree2s.mean())),
                          "ree2_over_M": float(ree2s.mean() / mc),
                          "ree2_over_M_se": float(chain_ree2.std(ddof=1) / np.sqrt(len(chain_ree2)) / mc)
                          if len(chain_ree2) > 1 else None,
                          "rg2x6_over_M": float(6 * rg2s.mean() / mc),
                          "ratio_ree2_rg2": float(ree2s.mean() / rg2s.mean()),
                          "internal": np.mean(ints, 0).tolist()}
            # drift: first and last fifth of the whole run
            q = max(1, len(frames) // 5)
            e = [internal_distances(x, per, bpu, ns) for _t, x in frames[:q]]
            f = [internal_distances(x, per, bpu, ns) for _t, x in frames[-q:]]
            res["drift"] = {"internal_first": np.mean(e, 0).tolist(), "internal_last": np.mean(f, 0).tolist()}
    if ref_r2m:
        res["reference_ree2_over_M"] = ref_r2m
    (out / "analysis.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res


# --------------------------------------------------------------------------------------------------- PPA
def ppa_inputs(out: Path, frame: int = -1, sub: int = 2, sigma: float = 3.0, eps: float = 10.0, k_bond: float = 2.0,
               anneal_ps: float = 100.0) -> dict:
    """Primitive path analysis (Everaers et al. 2004, Science 303, 823) of one frame of the melt run.

    The chain ends are held fixed, every bond becomes a spring of zero rest length, pairs within a chain are switched
    off and pairs between chains are a WCA repulsion: the chains contract to their primitive paths, which can't
    cross each other. Each bond is first divided by ``sub`` extra beads so that no gap along a chain is wider than
    the WCA diameter ``sigma`` (the CG bonds, 4–5 Å, are longer than it). The repulsion is ``eps`` kcal/mol, five
    times the spring force at the largest bond, so a chain can't be pulled through another. Writes ``ppa/``."""
    out = Path(out)
    rec = json.loads((out / "melt.json").read_text(encoding="utf-8"))
    frames = list(ibi.read_cg_dump(out / "cg.dump"))
    if not frames:
        raise MeltError("no frames in cg.dump: run the melt first")
    ts, x, _ = frames[frame]
    lohi = ibi._box_lo_hi(out / "cg.dump")
    L = np.array([b - a for a, b in lohi])
    lo = np.array([a for a, _ in lohi])
    x = x - lo
    per = rec["beads"] // rec["chains"]
    bb = rec.get("backbone") or [0]
    bpu = rec["beads_per_unit"]
    # the backbone of each chain in order (side beads are left out: they don't carry the topology)
    path = np.array([u * bpu + q for u in range(rec["units"]) for q in bb])
    pos, mols, new_bonds, ends = [], [], [], []
    for c in range(rec["chains"]):
        xb = x[c * per + path]
        first = len(pos)
        for k in range(len(xb)):
            if k:
                for s_ in range(1, sub + 1):
                    pos.append(xb[k - 1] + s_ / (sub + 1) * (xb[k] - xb[k - 1]))
                    mols.append(c + 1)
                    new_bonds.append((len(pos) - 2, len(pos) - 1))
            pos.append(xb[k])
            mols.append(c + 1)
            if k:
                new_bonds.append((len(pos) - 2, len(pos) - 1))
        ends += [first, len(pos) - 1]
    ends = np.array(ends)
    pos = np.array(pos)
    d = out / "ppa"
    d.mkdir(exist_ok=True)
    xw = np.mod(pos, L)
    img = np.floor_divide(pos, L).astype(int)
    lines = ["MolForge PPA", "", f"{len(pos)} atoms", f"{len(new_bonds)} bonds", "", "2 atom types", "1 bond types", "",
             f"0 {L[0]:.6f} xlo xhi", f"0 {L[1]:.6f} ylo yhi", f"0 {L[2]:.6f} zlo zhi", "", "Masses", "", "1 1.0",
             "2 1.0", "", "Atoms # molecular", ""]
    endset = set(ends.tolist())
    for i in range(len(pos)):
        t = 2 if i in endset else 1
        lines.append(f"{i + 1} {mols[i]} {t} {xw[i, 0]:.5f} {xw[i, 1]:.5f} {xw[i, 2]:.5f} {img[i, 0]} {img[i, 1]} "
                     f"{img[i, 2]}")
    lines += ["", "Bonds", ""]
    lines += [f"{n + 1} 1 {a + 1} {b + 1}" for n, (a, b) in enumerate(new_bonds)]
    (d / "ppa.data").write_text("\n".join(lines) + "\n", encoding="ascii")
    rc = sigma * 2 ** (1 / 6)
    steps = int(anneal_ps * 1000 / 1.0)
    inp = ["# primitive path analysis (Everaers et al. 2004)", "units real", "atom_style molecular",
           "boundary p p p", f"pair_style lj/cut {rc:.4f}", "bond_style harmonic", "special_bonds lj 1 1 1",
           "read_data ppa.data", f"pair_coeff * * {eps} {sigma}", "pair_modify shift yes",
           f"bond_coeff 1 {k_bond} 0.0", "group ends type 2", "group free type 1",
           "neighbor 2.0 bin", "neigh_modify exclude molecule/intra all delay 0 every 1 check yes",
           "comm_modify cutoff 20.0", "fix hold ends setforce 0.0 0.0 0.0",
           "thermo_style custom step temp pe ebond evdwl", "thermo 1000",
           "minimize 0 1e-6 20000 200000", "timestep 1.0", "velocity free create 1.0 7 mom no rot no",
           "fix t free langevin 1.0 0.001 100.0 8", "fix n free nve/limit 0.05", f"run {steps}", "unfix t", "unfix n",
           "minimize 0 1e-8 20000 200000",
           "write_dump all custom ppa.dump id mol type xu yu zu modify sort id"]
    (d / "in.ppa").write_text("\n".join(inp) + "\n", encoding="ascii")
    meta = {"frame_step": int(ts), "sub": sub, "sigma": sigma, "eps": eps, "k_bond": k_bond, "anneal_ps": anneal_ps,
            "beads": int(len(pos))}
    (d / "ppa.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def ppa_run(out: Path, cores: int = 1, timeout: float = 24 * 3600) -> None:
    import os

    from .. import tools
    d = Path(out) / "ppa"
    exe = tools.lammps().require()
    cmd = [str(exe), "-in", "in.ppa", "-log", "log.lammps", "-screen", "none"]
    env = dict(os.environ)
    if cores > 1:
        cmd += ["-sf", "omp", "-pk", "omp", str(cores)]
        env["OMP_NUM_THREADS"] = str(cores)
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    r = tools.run(cmd, cwd=d, env=env, timeout=timeout)
    log = (d / "log.lammps").read_text(errors="replace") if (d / "log.lammps").exists() else ""
    if r.returncode != 0 or "ERROR" in log:
        err = [ln for ln in log.splitlines() if "ERROR" in ln] or [r.stderr[-500:]]
        raise MeltError(f"LAMMPS failed in {d}: {err[0]}")


def ppa_analyse(out: Path, ref_me: float | None = None) -> dict:
    """N_e from the primitive paths: the classical estimator N_e = (N − 1)⟨R²⟩/⟨L_pp⟩² (Everaers 2004) and the
    modified-coil one N_e = (N − 1)/(⟨L_pp²⟩/⟨R²⟩ − 1) (Hoy, Foteinopoulou and Kröger 2009, Phys. Rev. E 80,
    031803), which is less biased for chains only a few N_e long. N counts repeat units."""
    out = Path(out)
    rec = json.loads((out / "melt.json").read_text(encoding="utf-8"))
    d = out / "ppa"
    a = np.loadtxt(d / "ppa.dump", skiprows=9)
    a = a[np.argsort(a[:, 0])]
    mol, typ, x = a[:, 1].astype(int), a[:, 2].astype(int), a[:, 3:6]
    lines = (d / "ppa.data").read_text(encoding="ascii").splitlines()
    k = lines.index("Bonds")
    bonds = np.array([[int(t) - 1 for t in ln.split()[2:4]] for ln in lines[k + 2:] if ln.strip()])
    seg = np.linalg.norm(x[bonds[:, 1]] - x[bonds[:, 0]], axis=1)
    lpp = np.bincount(mol[bonds[:, 0]], weights=seg)[1:]
    r2 = []
    for c in range(1, rec["chains"] + 1):
        e = np.flatnonzero((mol == c) & (typ == 2))
        r2.append(float(((x[e[1]] - x[e[0]]) ** 2).sum()) if len(e) == 2 else np.nan)
    r2 = np.array(r2)
    N = rec["units"]
    ne_cl = (N - 1) * np.nanmean(r2) / np.mean(lpp) ** 2
    ne_mc = (N - 1) / (np.mean(lpp ** 2) / np.nanmean(r2) - 1)
    res = {"chains": rec["chains"], "units": N, "lpp_A": float(np.mean(lpp)), "ree2_A2": float(np.nanmean(r2)),
           "app_A": float(np.nanmean(r2) / np.mean(lpp)), "Ne_classical": float(ne_cl), "Ne_mcoil": float(ne_mc),
           "Me_classical": float(ne_cl * rec["unit_mass"]), "Me_mcoil": float(ne_mc * rec["unit_mass"]),
           "max_segment_A": float(seg.max()), "Z": float(N / ne_mc)}
    if ref_me:
        res["Me_reference"] = ref_me
    (d / "ppa_result.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res
