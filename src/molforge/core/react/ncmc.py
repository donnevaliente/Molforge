"""Bond exchange by nonequilibrium candidate Monte Carlo (NCMC; ADR-0049; local only).

``fix bond/react`` swaps a bond with a probability set by the user and never looks at the energy. The Monte Carlo
of Phase 3b.2 compared relaxed energies and failed the detailed-balance test (ADR-0021 Amendment 1). NCMC
(Nilmeier, Crooks, Minh & Chodera, PNAS 2011, 108, E1009-E1018, doi:10.1073/pnas.1106094108) switches the old
bonded terms off and the new ones on over a short stretch of dynamics, and accepts or rejects the whole move on the
energy it cost. It satisfies detailed balance exactly.

One attempt, from a configuration x of the box with topology T_old:

1. **Proposal.** Every site the reaction's template matches at x is listed with a weight, and one entry is chosen
   with probability weight / total. ``proposal="weighted"`` (the default since 2026-12-20): the reaction's
   distance window (initiators between rmin and the cutoff, the constraints between their bounds) has weight 1,
   and each distance outside it multiplies the weight by exp(-(excess / width)^2), out to ``reach`` beyond the
   window (weight below 1e-10 there; farther sites are not listed). ``proposal="cutoff"``: ``fix bond/react``'s hard
   window, every listed site weight 1. q_fwd is the summed weight of the entries making this swap over the total
   (a symmetric site is listed more than once). The hard window made the reverse swap unproposable in 88 % of the
   gate's attempts (ADR-0049, gate result): the old partners drift out of it while their bond is switched off.
2. **Union topology.** The box is loaded with both topologies' bonded terms: those common to T_old and T_new as
   they are, and those of one side only under switch types of their own. LAMMPS builds its special list from this
   union graph, so a pair whose special weight is not the one T_old or T_new gives it gets an explicit term,
   through ``fix external`` (``engine/lammps_worker.Pairs``). With the weights at the old end, the box's energy
   equals T_old's exactly. Every attempt checks this to 1e-3 kcal/mol; the new end is checked the same way when
   the move is accepted.
3. **Protocol.** Velocities are drawn from the Maxwell-Boltzmann distribution. Then n perturbations with
   s = k/n (k = 1..n) alternate with m velocity-Verlet steps (NVE) between consecutive ones. A perturbation sets:
   - the old side's bonded force constants to h_b(s) and the new side's to h_b(1 - s);
   - the explicit pair terms' weights to h_p(s) (old) and h_p(1 - s) (new), in soft-core form.
   Because the new side runs the old side's schedule in reverse, the reverse move's protocol is exactly this
   one reversed.
4. **Acceptance.** Velocity Verlet is deterministic, time-reversible and volume-preserving, so the move's
   acceptance is min(1, exp(-beta dE) q_rev/q_fwd). Here dE is the change of the total energy (kinetic plus
   potential) over the whole protocol: the work of the perturbations plus the integrator's own energy error.
   q_rev is the probability of proposing the reverse swap from the end state (0 when that swap is not among
   its sites, and the move is then rejected).

Between attempts the box runs Langevin MD with the current topology. The exchange is energy-weighted: it samples
the equilibrium distribution of bond partners. It is not a rate: the number of accepted swaps per ns depends on
how often swaps are attempted.

Scope (ADR-0049): exchange reactions with no change of atom type or charge and no moving hydrogen. Disulfide
metathesis is the first case. Bonded styles: bond harmonic; angle harmonic, fourier, cosine/periodic; dihedral
fourier, harmonic, multi/harmonic, opls; improper cvff, harmonic, fourier. Pair style lj/cut/coul/long or
lj/cut/coul/cut, without shift, in an orthogonal box. Anything else is refused.
"""
from __future__ import annotations

import json
import math
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from ..engine import lammps_worker as lw
from ..engine.lammps_worker import Worker
from ..ff import nonbonded as nb
from ..ff.lammps_params import hybrid_styles, own_mixing_pairs, write_params
from ..io.lammps_data import write_data
from ..model.system import System
from .crosslink import take_state
from .network import NetworkFF, header
from .reaction import Reactor, Template, adjacency, within

BOLTZ = 0.0019872067          # kcal/mol/K: LAMMPS real units' Boltzmann constant (force->boltz)
QQR2E = 332.06371             # kcal/mol A / e^2: LAMMPS real units' Coulomb constant (force->qqr2e)
# Soft-core forms of LAMMPS pair lj/cut/soft and coul/cut/soft (docs.lammps.org/pair_fep_soft.html; Beutler, Mark,
# van Schaik, Gerber & van Gunsteren, Chem. Phys. Lett. 1994, 222, 529-539) with n = 1 and the documentation
# examples' alpha_LJ = 0.5 and alpha_C = 10 A^2.
ALPHA_LJ = 0.5
ALPHA_C = 10.0
SPECIAL = {"amber": ((0.0, 0.0, 0.5), (0.0, 0.0, 5.0 / 6.0)), "charmm": ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
           "dreiding": ((0.0, 0.0, 1.0), (0.0, 0.0, 1.0)), "fene": ((0.0, 1.0, 1.0), (0.0, 1.0, 1.0))}
_TOPO = (("bonds", "bond", "bond_coeff"), ("angles", "angle", "angle_coeff"),
         ("dihedrals", "dihedral", "dihedral_coeff"), ("impropers", "improper", "improper_coeff"))
PAIR_STYLES = ("lj/cut/coul/long", "lj/cut/coul/cut")


class NCMCError(RuntimeError):
    pass


@dataclass
class NCMCSettings:
    T: float = 400.0                  # K
    attempts: int = 500
    segment_steps: int = 500          # Langevin MD steps with the current topology before each attempt
    protocol_steps: int = 20000       # velocity-Verlet steps of the switch (N)
    perturb_every: int = 10           # steps between perturbations (s advances by perturb_every/N)
    timestep: float = 1.0             # fs
    # the schedule and the soft forms: MolForge's choices, measured on liquid dimethyl disulfide (ADR-0049, Built)
    pair_window: float = 0.5          # a: h_p(s) = clip(1 - s/a, 0, 1)
    bond_margin: float = 0.0          # b: bonded terms switch over b <= s <= 1 - b
    damp: float = 100.0               # fs: Langevin damping between attempts
    seed: int = 2027
    check_tol: float = 1e-3           # kcal/mol: the end-point energy checks
    soft_form: str = "huber"          # switched bonds and angles: "huber" or "rational" (engine/lammps_worker.soft)
    c_bond: float = 0.1               # A
    c_angle: float = 0.1              # rad
    warmup_steps: int = 0             # Langevin MD before the first attempt (independent chains from one box)
    proposal: str = "weighted"        # "weighted" (smooth distance weights) or "cutoff" (fix bond/react's window)
    proposal_width: float = 1.0       # A: the Gaussian fall-off of a weighted site outside the window
    proposal_reach: float = 4.5       # A: sites farther than this outside the window are not listed (weight < 1e-8)

    @property
    def protocol_ps(self) -> float:
        return self.protocol_steps * self.timestep / 1000.0

    def check(self) -> None:
        if self.protocol_steps < 1 or self.perturb_every < 1 or self.protocol_steps % self.perturb_every:
            raise NCMCError("protocol_steps must be a positive multiple of perturb_every")
        if not 0.0 < self.pair_window <= 1.0 or not 0.0 <= self.bond_margin < 0.5:
            raise NCMCError("pair_window must be in (0, 1] and bond_margin in [0, 0.5)")
        if self.proposal not in ("weighted", "cutoff"):
            raise NCMCError("proposal must be 'weighted' or 'cutoff'")
        if self.proposal_width <= 0 or self.proposal_reach < 0:
            raise NCMCError("proposal_width must be positive and proposal_reach not negative")


h_pair, h_bond = lw.h_pair, lw.h_bond


@dataclass
class Attempt:
    index: int
    atoms: list[int]                  # the atoms whose bonds change (0-based)
    n_fwd: int                        # sites listed at the start
    c_fwd: int                        # of them, the ones making this swap
    n_rev: int = 0                    # sites listed at the end, with the new topology
    c_rev: int = 0                    # of them, the ones undoing it
    w_protocol: float = 0.0           # kcal/mol: the work of the perturbations
    dE: float = 0.0                   # kcal/mol: total-energy change over the protocol (the acceptance's)
    check_start: float = 0.0          # kcal/mol: union box at the old end minus the old topology's energy
    check_end: float | None = None    # kcal/mol: new topology's energy minus the union box at the new end (accepted)
    q_fwd: float | None = None        # the proposal probability of this swap (None: c_fwd / n_fwd, the cutoff form)
    q_rev: float | None = None        # the probability of proposing its reverse at the end state
    log_acc: float = float("-inf")
    accepted: bool = False

    @property
    def shadow(self) -> float:
        """The integrator's energy error over the protocol (dE minus the perturbations' work)."""
        return self.dE - self.w_protocol


@dataclass
class NCMCResult:
    system: System
    settings: NCMCSettings
    attempts: list[Attempt] = field(default_factory=list)
    no_site: int = 0                  # attempts at a configuration without a site
    time_ps: float = 0.0              # Langevin MD between attempts
    n_sites: int = 0                  # exchangeable bonds
    notes: list[str] = field(default_factory=list)
    wall_s: float = 0.0

    @property
    def accepted(self) -> int:
        return sum(a.accepted for a in self.attempts)

    def stats(self, block: int = 10) -> dict:
        return balance_stats(self.attempts, self.settings.T, block)

    def to_dict(self) -> dict:
        return {"engine": "NCMC (ADR-0049)", "settings": asdict(self.settings), "n_sites": self.n_sites,
                "time_ps": self.time_ps, "attempts_without_site": self.no_site, "stats": self.stats(),
                "notes": self.notes, "wall_s": round(self.wall_s, 1),
                "attempts": [{**asdict(a), "shadow": a.shadow} for a in self.attempts]}


# --------------------------------------------------------------------------- the detailed-balance statistics
def _qf(a: Attempt) -> float:
    return a.q_fwd if a.q_fwd is not None else a.c_fwd / a.n_fwd


def _qr(a: Attempt) -> float:
    if a.q_rev is not None:
        return a.q_rev
    return a.c_rev / a.n_rev if a.c_rev else 0.0


def _block_se(y: np.ndarray, block: int) -> float:
    """Standard error of the mean from block averages (consecutive attempts are correlated through the box)."""
    nb_ = len(y) // block
    if nb_ < 2:
        return float(np.std(y, ddof=1) / math.sqrt(len(y))) if len(y) > 1 else float("nan")
    means = y[: nb_ * block].reshape(nb_, block).mean(axis=1)
    return float(np.std(means, ddof=1) / math.sqrt(nb_))


def balance_stats(attempts: list[Attempt], T: float, block: int = 10) -> dict:
    """The two identities an exact NCMC exchange must satisfy, with their standard errors.

    With W' = dE - kT ln(q_rev/q_fwd), detailed balance gives for every path P(W') = exp(beta W') P_R(-W'), where
    P_R is the distribution of reverse attempts. In a degenerate exchange (the products are the reactants again,
    as dimethyl disulfide's metathesis), the reverse attempts are themselves attempts of the same kind from the
    same equilibrium. So, over the attempts:

    * Jarzynski form: <exp(-beta W') v> = <v>, where v = 1 when the reverse swap is among the end state's sites
      (otherwise q_rev = 0, the attempt contributes 0 to both sides). The test is that the mean of
      y = exp(-beta W') v - v is 0 within 2 SE.
    * Crooks form, bounded: <v [W' < 0]> = <v exp(-beta W') [W' > 0]>. The test is that the mean of their
      difference is 0 within 2 SE. It cannot be dominated by a few large exp(-beta W') values.

    SEs are from block averages of ``block`` consecutive attempts."""
    if not attempts:
        return {"attempts": 0}
    beta = 1.0 / (BOLTZ * T)
    dE = np.array([a.dE for a in attempts])
    valid = np.array([_qr(a) > 0 for a in attempts])
    ratio = np.array([_qr(a) / _qf(a) if _qr(a) > 0 else 1.0 for a in attempts])
    wp = dE - np.log(ratio) / beta
    ex = np.where(valid, np.exp(np.clip(-beta * wp, -700, 700)), 0.0)
    y = ex - valid
    z = np.where(valid & (wp < 0), 1.0, 0.0) - np.where(valid & (wp > 0), ex, 0.0)
    out = {"attempts": len(attempts), "accepted": int(sum(a.accepted for a in attempts)),
           "acceptance": float(np.mean([a.accepted for a in attempts])),
           "reverse_valid": float(valid.mean()),
           "mean_dE": float(dE.mean()), "sd_dE": float(dE.std(ddof=1)) if len(dE) > 1 else 0.0,
           "mean_w_protocol": float(np.mean([a.w_protocol for a in attempts])),
           "mean_shadow": float(np.mean([a.shadow for a in attempts])),
           "sd_shadow": float(np.std([a.shadow for a in attempts], ddof=1)) if len(dE) > 1 else 0.0,
           "max_abs_check_start": float(max(abs(a.check_start) for a in attempts)),
           "max_abs_check_end": max((abs(a.check_end) for a in attempts if a.check_end is not None), default=None),
           "jarzynski_lhs": float(ex.mean()), "jarzynski_rhs": float(valid.mean()),
           "jarzynski_diff": float(y.mean()), "jarzynski_se": _block_se(y, block),
           "crooks_lhs": float(np.mean(np.where(valid & (wp < 0), 1.0, 0.0))),
           "crooks_rhs": float(np.mean(np.where(valid & (wp > 0), ex, 0.0))),
           "crooks_diff": float(z.mean()), "crooks_se": _block_se(z, block), "block": block}
    out["jarzynski_pass"] = bool(abs(out["jarzynski_diff"]) <= 2 * out["jarzynski_se"])
    out["crooks_pass"] = bool(abs(out["crooks_diff"]) <= 2 * out["crooks_se"])
    # ln P(W')/P(-W') against beta W' (slope 1 expected), from bins of width 1 kT with counts on both sides
    bw = beta * wp[valid]
    pts = []
    for k in range(0, 12):
        lo, hi = k + 0.0, k + 1.0
        npos = int(((bw >= lo) & (bw < hi)).sum())
        nneg = int(((bw <= -lo) & (bw > -hi)).sum())
        if npos and nneg and k > 0:
            pts.append((k + 0.5, math.log(npos / nneg), npos, nneg))
    out["crooks_bins"] = pts
    return out


# --------------------------------------------------------------------------- moves
def move_key(t: Template, m: dict[int, int]) -> tuple[frozenset, frozenset]:
    """(bonds broken, bonds formed) of the swap at site ``m``, as sets of atom pairs."""
    at = {mn: m[q] for mn, q in t.maps.items()}
    br, fo = t.rdef.edits()
    return (frozenset(frozenset((at[a], at[b])) for a, b in br), frozenset(frozenset((at[a], at[b])) for a, b in fo))


def moves(s: System, templates: list[Template]) -> list[tuple[tuple, Template, dict[int, int]]]:
    """Every site the templates match at the current coordinates: (swap key, template, mapping), one per
    candidate initiator pair (``Reactor.candidates``, then the template match and constraints)."""
    r = Reactor(s, templates, charge_scheme="keep")
    out = []
    for t in templates:
        for _, i, j in r.candidates(t):
            m = r.match(t, i, j)
            if m is not None and r.satisfies(t, m):
                out.append((move_key(t, m), t, m))
    return out


def window_weight(d: float, lo: float, hi: float, width: float) -> float:
    """1 inside [lo, hi]; exp(-(excess / width)^2) outside it."""
    x = lo - d if d < lo else (d - hi if d > hi else 0.0)
    return math.exp(-(x / width) ** 2)


def weighted_moves(s: System, templates: list[Template], width: float, reach: float
                   ) -> list[tuple[tuple, Template, dict[int, int], float]]:
    """Every site the templates match with initiators within the cutoff + ``reach``: (swap key, template, mapping,
    weight). The weight is ``window_weight`` of the initiator distance on [rmin, cutoff] times that of each
    constraint distance on its bounds; constraint distances more than ``reach`` outside their bounds drop the site."""
    r = Reactor(s, templates, charge_scheme="keep")
    out = []
    for t in templates:
        rc, lo = t.rdef.cutoff, t.rdef.rmin
        for d, i, j in r.candidates(t, cutoff=rc + reach, rmin=max(0.0, lo - reach)):
            m = r.match(t, i, j)
            if m is None:
                continue
            w = window_weight(d, lo, rc, width)
            for a, b, clo, chi in t.rdef.constraints:
                dc = float(np.linalg.norm(r._delta(m[t.maps[a]], m[t.maps[b]])))
                if dc > chi + reach or dc < clo - reach:
                    w = 0.0
                    break
                w *= window_weight(dc, clo, chi, width)
            if w > 0.0 and t.rdef.contact_any and not t.rdef.satisfied(
                    lambda a, b: float(np.linalg.norm(r._delta(m[t.maps[a]], m[t.maps[b]])))):
                w = 0.0           # contact alternatives: in or out (NCMC closed 2026-12-21; kept consistent)
            if w > 0.0:
                out.append((move_key(t, m), t, m, w))
    return out


def proposal(s: System, templates: list[Template], ns: NCMCSettings) -> list[tuple[tuple, Template, dict, float]]:
    """The sites with their proposal weights, by ``ns.proposal``."""
    if ns.proposal == "cutoff":
        return [(*x, 1.0) for x in moves(s, templates)]
    return weighted_moves(s, templates, ns.proposal_width, ns.proposal_reach)


def check_templates(templates: list[Template]) -> None:
    if not templates:
        raise NCMCError("NCMC exchange needs at least one exchange reaction")
    for t in templates:
        if t.rdef.kind != "exchange":
            raise NCMCError(f"{t.rdef.name}: NCMC handles exchange reactions only (kind 'exchange')")
        if t.rdef.h_moves:
            raise NCMCError(f"{t.rdef.name}: a moving hydrogen is not built into the NCMC exchange yet")
        if t.changed:
            raise NCMCError(f"{t.rdef.name}: the reaction changes atom types; the NCMC exchange does not switch "
                            "types or Lennard-Jones parameters yet")
        q0 = np.asarray(t.pre.atoms["charge"], float)[t.charge_region]
        dq = float(np.abs(np.asarray(t.post_q, float)[t.charge_region] - q0).max()) if len(q0) else 0.0
        if dq > 1e-3:
            raise NCMCError(f"{t.rdef.name}: the reaction changes charges (by up to {dq:.4f} e); the NCMC exchange "
                            "does not switch charges yet")


def swapped(s: System, t: Template, m: dict[int, int], ff) -> System:
    """The box after one exchange, retyped with ``ff`` (a ``NetworkFF`` or a ``TypeSet``)."""
    out = s.copy()
    Reactor(out, [t], charge_scheme="keep").react(t, m)
    ff.retype(out)
    return out


# --------------------------------------------------------------------------- retyping without AmberTools
_KINDS = ("atom", "bond", "angle", "dihedral", "improper")


def _lab(key) -> str:
    key = tuple(key)
    return "-".join(min(key, key[::-1]))


def _improper_rows(s: System, gt: list[str], table) -> tuple[list, list]:
    """GAFF's improper rule (``gaff._assign_impropers``) against a closed type table: for each atom with 3
    neighbours, the outer atoms sorted by type, the first permutation whose label the table holds. The table holds
    exactly the labels GAFF chose, so this picks the same rows (a centre GAFF lists no term for, or whose term was
    left out, has no label in the table and gets no improper, as there)."""
    import itertools
    nb_ = s.neighbors()
    rows, types = [], []
    for c in range(s.n_atoms):
        if len(nb_[c]) != 3:
            continue
        outer = sorted(nb_[c], key=lambda a: (gt[a], a))
        for perm in [outer] + [list(p) for p in itertools.permutations(outer) if list(p) != outer]:
            lab = "-".join((gt[perm[0]], gt[perm[1]], gt[c], gt[perm[2]]))
            if lab in table._index:
                rows.append((perm[0], perm[1], c, perm[2]))
                types.append(table.index(lab))
                break
    return rows, types


@dataclass
class TypeSet:
    """A network's closed type set, with no AmberTools needed (the cluster gate, user 2026-12-17): retyping after a
    swap looks every term's label up in the type tables ``NetworkFF`` built. ``zero_dihedrals``: dihedral labels GAFF2
    gives an all-zero barrier, which it leaves out of the topology (``gaff._assign_dihedrals``); any other label the
    tables lack is refused, as ``NetworkFF.retype`` would."""
    types: dict
    zero_dihedrals: frozenset = frozenset()

    @classmethod
    def from_ff(cls, ff: NetworkFF, systems: list[System]) -> TypeSet:
        """The zero-barrier dihedral labels found in ``systems`` (each retyped with ``ff`` here, which needs
        AmberTools): those perceived from the bonds that ``ff.retype`` left out."""
        zero: set[str] = set()
        for s in systems:
            c = s.copy()
            c.perceive_topology()
            gt = [str(x) for x in c.atoms["gaff_type"]]
            seen = {_lab(gt[i] for i in r) for r in c.topology["dihedrals"]["atoms"]}
            ff.retype(c)
            kept = {c.types["dihedral"][int(t)].label for t in c.topology["dihedrals"]["type"]}
            zero |= seen - kept - set(ff.types["dihedral"].labels())
        if ff.surface is not None:
            raise NCMCError("NCMC exchange with a non-reacting surface is not built")
        return cls({k: ff.types[k].copy() for k in _KINDS}, frozenset(zero))

    def retype(self, s: System) -> None:
        T = self.types
        gt = [str(x) for x in s.atoms["gaff_type"]]
        unknown = sorted(set(gt) - set(T["atom"].labels()))
        if unknown:
            raise NCMCError(f"{s.name}: atom types outside the network's type set: {', '.join(unknown)}")
        s.types = {k: T[k].copy() for k in _KINDS}
        s.set_column("type", np.array([T["atom"].index(t) for t in gt], np.int32))
        s.perceive_topology()
        for kind, tk in (("bonds", "bond"), ("angles", "angle")):
            labs = [_lab(gt[i] for i in r) for r in s.topology[kind]["atoms"]]
            missing = sorted({x for x in labs if x not in T[tk]._index})
            if missing:
                raise NCMCError(f"{s.name}: {tk} terms outside the network's type set: {', '.join(missing[:5])}")
            s.topology[kind]["type"] = np.array([T[tk].index(x) for x in labs], np.int32)
        d = s.topology["dihedrals"]
        labs = [_lab(gt[i] for i in r) for r in d["atoms"]]
        missing = sorted({x for x in labs if x not in T["dihedral"]._index and x not in self.zero_dihedrals})
        if missing:
            raise NCMCError(f"{s.name}: dihedral terms outside the network's type set: {', '.join(missing[:5])}")
        keep = [k for k, x in enumerate(labs) if x in T["dihedral"]._index]
        s.topology["dihedrals"] = {"atoms": np.asarray(d["atoms"])[keep].reshape(-1, 4),
                                   "type": np.array([T["dihedral"].index(labs[k]) for k in keep], np.int32)}
        rows, types = _improper_rows(s, gt, T["improper"])
        s.set_impropers(rows)
        s.topology["impropers"]["type"] = np.array(types, np.int32)


# --------------------------------------------------------------------------- the union topology
def _canon(kind: str, a) -> tuple:
    a = tuple(int(x) for x in a)
    if kind in ("bonds", "angles", "dihedrals"):
        return min(a, a[::-1])
    return a


def union(old: System, new: System) -> tuple[System, list[tuple[str, int, str]]]:
    """The box with both topologies' bonded terms. Terms in only one of them get a type of their own
    (``ncmc_old_<label>`` / ``ncmc_new_<label>``, same parameters), so their force constants can be switched.
    Returns the box and the switch types: (kind, type index, 'old' | 'new')."""
    U = old.copy()
    switch: dict[tuple[str, str, str], int] = {}
    for kind, tk, _ in _TOPO:
        o, n = old.topology[kind], new.topology[kind]
        pool: dict[tuple, list[int]] = {}
        for k, (a, t) in enumerate(zip(o["atoms"], o["type"])):
            pool.setdefault((_canon(kind, a), old.types[tk][int(t)].label), []).append(k)
        common, new_only = [], []
        for a, t in zip(n["atoms"], n["type"]):
            key = (_canon(kind, a), new.types[tk][int(t)].label)
            if pool.get(key):
                common.append(pool[key].pop())
            else:
                new_only.append((a, new.types[tk][int(t)]))
        old_only = sorted(k for ks in pool.values() for k in ks)
        rows_atoms, rows_type = [], []
        for k in sorted(common):
            rows_atoms.append(o["atoms"][k])
            rows_type.append(int(o["type"][k]))
        for side, items in (("old", [(o["atoms"][k], old.types[tk][int(o["type"][k])]) for k in old_only]),
                            ("new", new_only)):
            for a, row in items:
                if row.extra:
                    raise NCMCError(f"{tk} type {row.label} has class II cross terms; the NCMC switch does not "
                                    "scale them")
                lab = f"ncmc_{side}_{row.label}"
                if (tk, lab, side) not in switch:
                    import copy
                    r2 = copy.deepcopy(row)
                    r2.label = lab
                    switch[(tk, lab, side)] = U.types[tk].get_or_add(r2)
                rows_atoms.append(a)
                rows_type.append(switch[(tk, lab, side)])
        w = o["atoms"].shape[1] if len(o["atoms"]) else n["atoms"].shape[1] if len(n["atoms"]) else 0
        top = {"atoms": np.asarray(rows_atoms, np.int64).reshape(-1, w if w else {"bonds": 2, "angles": 3}.get(kind, 4)),
               "type": np.asarray(rows_type, np.int32)}
        if kind == "bonds":
            top["order"] = np.ones(len(rows_type), np.float32)
            top["uid"] = np.arange(1, len(rows_type) + 1, dtype=np.int64)
        U.topology[kind] = top
    return U, [(tk, idx, side) for (tk, _, side), idx in switch.items()]


def _style(s: System, tk: str, row) -> str:
    st = (row.style or s.meta.get("styles", {}).get(f"{tk}_style", "")).split()
    return st[0] if st else ""


def scaled(tk: str, style: str, params, w: float) -> list:
    """``params`` with the force constants multiplied by ``w`` (the energy of the term times ``w``)."""
    p = list(params)
    if tk == "bond" and style == "harmonic":
        p[0] = float(p[0]) * w
    elif tk == "angle" and style in ("harmonic", "fourier", "cosine/periodic"):
        p[0] = float(p[0]) * w
    elif tk == "dihedral" and style == "fourier":
        for k in range(int(p[0])):
            p[1 + 3 * k] = float(p[1 + 3 * k]) * w
    elif tk == "dihedral" and style == "harmonic":
        p[0] = float(p[0]) * w
    elif tk == "dihedral" and style in ("multi/harmonic", "opls"):
        p = [float(v) * w for v in p]
    elif tk == "improper" and style in ("cvff", "harmonic", "fourier"):
        p[0] = float(p[0]) * w
    else:
        raise NCMCError(f"{tk} style '{style}' is not supported by the NCMC switch")
    return p


def _fmt(v) -> str:
    if isinstance(v, (int, np.integer)) and not isinstance(v, bool):
        return str(int(v))
    return f"{float(v):.12g}"


def zero_lines(U: System, switch: list[tuple[str, int, str]]) -> list[str]:
    """Coefficient commands holding every switch type at zero force constant: LAMMPS keeps them only for the
    special list; the worker computes them (``engine/lammps_worker.Switch``)."""
    cmd = {tk: c for _, tk, c in _TOPO}
    out = []
    for tk, idx, _ in switch:
        row = U.types[tk][idx]
        st = _style(U, tk, row)
        vals = scaled(tk, st, row.params, 0.0)
        pre = f"{st} " if hybrid_styles(U, tk) else ""
        out.append(f"{cmd[tk]} {idx + 1} {pre}{' '.join(_fmt(v) for v in vals)}")
    return out


SWITCH_STYLES = {"bond": "harmonic", "angle": "harmonic", "dihedral": "fourier", "improper": "cvff"}


def switched_terms(U: System, switch: list[tuple[str, int, str]]) -> dict:
    """The switched bonded terms for the worker: atom IDs (1-based), parameters, side (``new``)."""
    side = {(tk, idx): sd for tk, idx, sd in switch}
    out = {"bonds": {"atoms": [], "k": [], "r0": [], "new": []}, "angles": {"atoms": [], "k": [], "t0": [], "new": []},
           "dihedrals": {"atoms": [], "k": [], "n": [], "d": [], "new": []},
           "impropers": {"atoms": [], "k": [], "d": [], "n": [], "new": []}}
    dih = []
    for kind, tk, _ in _TOPO:
        t = U.topology[kind]
        for a, ty in zip(t["atoms"], t["type"]):
            sd = side.get((tk, int(ty)))
            if sd is None:
                continue
            row = U.types[tk][int(ty)]
            st = _style(U, tk, row)
            if st != SWITCH_STYLES[tk]:
                raise NCMCError(f"{tk} style '{st}': the NCMC switch handles {SWITCH_STYLES[tk]} {tk}s only")
            p = [float(v) for v in row.params]
            o = out[kind]
            o["atoms"].append([int(v) + 1 for v in a])
            o["new"].append(sd == "new")
            if tk == "bond":
                o["k"].append(p[0])
                o["r0"].append(p[1])
            elif tk == "angle":
                o["k"].append(p[0])
                o["t0"].append(math.radians(p[1]))
            elif tk == "dihedral":
                m = int(p[0])
                dih.append([(p[1 + 3 * k], p[2 + 3 * k], math.radians(p[3 + 3 * k])) for k in range(m)])
            else:
                o["k"].append(p[0])
                o["d"].append(p[1])
                o["n"].append(p[2])
    width = max((len(x) for x in dih), default=0)
    for terms in dih:                                  # padded with K = 0 to one width
        terms = terms + [(0.0, 1.0, 0.0)] * (width - len(terms))
        for key, c in (("k", 0), ("n", 1), ("d", 2)):
            out["dihedrals"][key] += [t[c] for t in terms]
    return out


# --------------------------------------------------------------------------- the explicit pair terms
def special_factors(text: str | None) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """(lj 1-2, 1-3, 1-4), (coul 1-2, 1-3, 1-4) of a ``special_bonds`` setting (LAMMPS's default: all 0)."""
    w = (text or "").split()
    if any(k in w for k in ("angle", "dihedral")):
        raise NCMCError("special_bonds with 'angle' or 'dihedral' options is not supported by the NCMC exchange")
    lj, cl = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
    k = 0
    while k < len(w):
        if w[k] in SPECIAL:
            lj, cl = list(SPECIAL[w[k]][0]), list(SPECIAL[w[k]][1])
            k += 1
        elif w[k] in ("lj/coul", "lj", "coul") and k + 3 < len(w) + 1:
            vals = [float(x) for x in w[k + 1:k + 4]]
            if w[k] in ("lj/coul", "lj"):
                lj = list(vals)
            if w[k] in ("lj/coul", "coul"):
                cl = list(vals)
            k += 4
        else:
            raise NCMCError(f"special_bonds option '{w[k]}' is not supported by the NCMC exchange")
    return tuple(lj), tuple(cl)


def _dists(nbr: list[set[int]], i: int, depth: int = 3) -> dict[int, int]:
    return within(nbr, [i], depth)


def nonbonded_settings(U: System) -> dict:
    st = nb.parse_script("\n".join(header(U, "x.data", "x.params")))
    name = st["pair_style_name"]
    if name not in PAIR_STYLES:
        raise NCMCError(f"pair style '{name}' is not supported by the NCMC exchange ({', '.join(PAIR_STYLES)})")
    nums = [float(x) for x in st["pair_style"].split()[1:]]
    if len(set(nums)) > 1:
        raise NCMCError("the NCMC exchange needs one cutoff for Lennard-Jones and Coulomb")
    if st["shift"] == "yes":
        raise NCMCError("pair_modify shift yes is not supported by the NCMC exchange")
    mix = st["mixing"].split()[0]
    lj, cl = special_factors(st["special_bonds"])
    return {"rc": nums[0], "mix": mix, "lj": lj, "coul": cl, "kspace": st["kspace"]}


def pair_rows(old: System, new: System, U: System, centres, nbs: dict) -> dict:
    """The pairs near the swap whose special weight differs between the old, new and union topologies, with their
    Lennard-Jones parameters, charges product and the three weights (``engine/lammps_worker.Pairs``)."""
    graphs = {"o": adjacency(old), "n": adjacency(new), "u": adjacency(U)}
    region = sorted(within(graphs["u"], centres, 3))
    d = {g: {i: _dists(nbr, i) for i in region} for g, nbr in graphs.items()}

    def f(level: int | None, which: str) -> float:
        return nbs[which][level - 1] if level in (1, 2, 3) else 1.0

    tparams = [tuple(float(x) for x in r.params[:2]) for r in U.types["atom"]]
    own = {(i - 1, j - 1): (e, s) for i, j, e, s, _, _ in own_mixing_pairs(U)}
    typ = np.asarray(U.atoms["type"], int)
    q = np.asarray(U.atoms["charge"], float)
    rows = {k: [] for k in ("i", "j", "eps", "sig", "qq", "fo_lj", "fn_lj", "fu_lj", "fo_c", "fn_c", "fu_c",
                            "changed")}
    for a, i in enumerate(region):
        for j in region[a + 1:]:
            lv = {g: (d[g][i].get(j) if j != i else 0) for g in "onu"}
            w = {(g, c): f(lv[g], c) for g in "onu" for c in ("lj", "coul")}
            if all(w[("o", c)] == w[("n", c)] == w[("u", c)] for c in ("lj", "coul")):
                continue
            ti, tj = typ[i], typ[j]
            key = (min(ti, tj), max(ti, tj))
            if key in own:
                eps, sig = own[key]
            else:
                (e1, s1), (e2, s2) = tparams[ti], tparams[tj]
                eps = math.sqrt(e1 * e2)
                sig = 0.5 * (s1 + s2) if nbs["mix"] == "arithmetic" else math.sqrt(s1 * s2)
            rows["i"].append(i + 1)
            rows["j"].append(j + 1)
            rows["eps"].append(eps)
            rows["sig"].append(sig)
            rows["qq"].append(QQR2E * q[i] * q[j])
            for g, nm in (("o", "fo"), ("n", "fn"), ("u", "fu")):
                rows[f"{nm}_lj"].append(w[(g, "lj")])
                rows[f"{nm}_c"].append(w[(g, "coul")])
            rows["changed"].append(w[("o", "lj")] != w[("n", "lj")] or w[("o", "coul")] != w[("n", "coul")])
    return rows


# --------------------------------------------------------------------------- the engine
def _p(path: Path) -> str:
    return str(path).replace("\\", "/")


def _check_box(s: System, rc: float) -> None:
    c = s.cell
    if c is None:
        raise NCMCError("the box has no cell")
    b = c.lammps_bounds()
    if any(abs(float(b.get(k, 0.0))) > 1e-9 for k in ("xy", "xz", "yz")):
        raise NCMCError("the NCMC exchange needs an orthogonal box")
    L = min(b["xhi"] - b["xlo"], b["yhi"] - b["ylo"], b["zhi"] - b["zlo"])
    if L <= 2.0 * rc:
        raise NCMCError(f"the box ({L:.1f} A) must be wider than twice the cutoff ({2 * rc:g} A): LAMMPS would "
                        "exclude periodic images of bonded neighbours")


class _Engine:
    def __init__(self, lmp: Worker, wd: Path, ns: NCMCSettings, ff: NetworkFF):
        self.lmp, self.wd, self.ns, self.ff = lmp, wd, ns, ff
        self.params = wd / "ff.params"

    def segment(self, s: System, steps: int, seed: int, minimise: bool = False) -> tuple[System, float, float]:
        """Langevin MD with the current topology (after a minimisation with ``minimise``). Returns the box, the
        potential energy at its start (before MD) and at its end."""
        ns = self.ns
        f = self.wd / "seg_in.data"
        write_data(s, f, "full")
        self.lmp.call(["clear", *header(s, _p(f), _p(self.params)), "thermo_style custom step pe ke",
                       f"timestep {ns.timestep!r}",
                       f"fix lang all langevin {ns.T!r} {ns.T!r} {ns.damp!r} {seed} zero yes", "fix md all nve"])
        if minimise:
            self.lmp.call(["min_style cg", "minimize 1e-6 1e-8 2000 20000", "reset_timestep 0"])
        pe0 = self.lmp.call(["run 0"], ["pe"])["pe"]
        self.lmp.request({"op": "mb", "T": ns.T, "seed": seed})
        pe1 = self.lmp.call([f"run {steps}"], ["pe"])["pe"] if steps else pe0
        out = s.copy()
        g = self.wd / "seg_out.data"
        self.lmp.call([f"write_data {_p(g)} nocoeff nofix"])
        take_state(out, g)
        return out, pe0, pe1

    def protocol(self, s: System, new: System, centres, nbs: dict, seed: int, pe_old: float
                 ) -> tuple[System, float, float, float]:
        """Runs the switch from ``s`` (old topology) to ``new`` (same coordinates). Returns ``new`` at the end
        coordinates, the perturbations' work, the total-energy change and the start check."""
        ns = self.ns
        U, sw = union(s, new)
        rows = pair_rows(s, new, U, centres, nbs)
        f, pf = self.wd / "u.data", self.wd / "u.params"
        write_data(U, f, "full")
        write_params(U, pf)
        self.lmp.call(["clear", *header(U, _p(f), _p(pf)), "fix ncmc all external pf/callback 1 1",
                       "fix_modify ncmc energy yes", "thermo_style custom step pe ke", f"timestep {ns.timestep!r}",
                       "fix md all nve", *zero_lines(U, sw)])
        self.lmp.request({"op": "switch", "fix": "ncmc", "rc": nbs["rc"], "alpha_lj": ALPHA_LJ, "alpha_c": ALPHA_C,
                          "c_bond": ns.c_bond, "c_angle": ns.c_angle, "soft_form": ns.soft_form, **rows,
                          **switched_terms(U, sw)})
        self.lmp.request({"op": "h", "h": [1.0, 0.0], "hb": [1.0, 0.0]})
        self.lmp.request({"op": "mb", "T": ns.T, "seed": seed})
        th = self.lmp.call(["run 0"], ["pe", "ke"])
        e0 = th["pe"] + th["ke"]
        check = th["pe"] - pe_old
        self.lmp.request({"op": "schedule", "n": ns.protocol_steps, "a": ns.pair_window, "b": ns.bond_margin,
                          "every": ns.perturb_every})
        th = self.lmp.call([f"run {ns.protocol_steps}"], ["pe", "ke"])
        self.lmp.request({"op": "work"})
        work = float(self.lmp.data["work"])
        e1 = th["pe"] + th["ke"]
        g = self.wd / "u_out.data"
        self.lmp.call([f"write_data {_p(g)} nocoeff nofix"])
        out = new.copy()
        take_state(out, g)
        out.meta["ncmc_end_pe"] = th["pe"]
        return out, work, e1 - e0, check


def run_ncmc(box: System, templates: list[Template], ff: NetworkFF | TypeSet, workdir: str | Path,
             settings: NCMCSettings | None = None, log: Callable[[str], None] | None = None,
             accel: str = "cpu", threads: int = 4, cancel: Callable[[], bool] | None = None) -> NCMCResult:
    """NCMC bond exchange (see the module text). ``box`` must be typed with ``ff``'s type set; ``ff`` a ``NetworkFF``
    (AmberTools needed) or its ``TypeSet`` (none needed: the cluster)."""
    ns = settings or NCMCSettings()
    ns.check()
    check_templates(templates)
    say = log or (lambda m: None)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(ns.seed)
    s = box.copy()
    ff.retype(s)
    nbs = nonbonded_settings(s)
    _check_box(s, nbs["rc"])
    write_params(s, wd / "ff.params")
    from . import exchange as xc
    out = NCMCResult(s, ns, n_sites=len(xc.dynamic_bonds(s, templates)))
    beta = 1.0 / (BOLTZ * ns.T)
    t0 = time.time()
    lmp = Worker(accel, threads)
    eng = _Engine(lmp, wd, ns, ff)
    pending: Attempt | None = None
    pending_end_pe = 0.0
    progress = wd / "ncmc_progress.json"
    try:
        if ns.warmup_steps:
            s, _, _ = eng.segment(s, ns.warmup_steps, int(rng.integers(1, 900_000_000)))
            out.time_ps += ns.warmup_steps * ns.timestep / 1000.0
            say(f"NCMC: {ns.warmup_steps * ns.timestep / 1000.0:g} ps of warm-up MD done")
        for k in range(ns.attempts):
            if cancel and cancel():
                break
            s, pe_start, pe_old = eng.segment(s, ns.segment_steps, int(rng.integers(1, 900_000_000)))
            out.time_ps += ns.segment_steps * ns.timestep / 1000.0
            if pending is not None:              # the accepted move's new end against the new topology
                pending.check_end = pe_start - pending_end_pe
                pending = None
            mv = proposal(s, templates, ns)
            if not mv:
                out.no_site += 1
                continue
            wts = np.array([x[3] for x in mv])
            key, t, m, _ = mv[int(rng.choice(len(mv), p=wts / wts.sum()))]
            c_fwd = sum(1 for x in mv if x[0] == key)
            q_fwd = float(sum(x[3] for x in mv if x[0] == key) / wts.sum())
            centres = sorted({a for pair in key[0] | key[1] for a in pair})
            new = swapped(s, t, m, ff)
            end, work, dE, check = eng.protocol(s, new, centres, nbs, int(rng.integers(1, 900_000_000)), pe_old)
            rev = (key[1], key[0])
            mv_end = proposal(end, templates, ns)
            c_rev = sum(1 for x in mv_end if x[0] == rev)
            tot_end = sum(x[3] for x in mv_end)
            q_rev = float(sum(x[3] for x in mv_end if x[0] == rev) / tot_end) if tot_end > 0 else 0.0
            at = Attempt(k, centres, len(mv), c_fwd, len(mv_end), c_rev, work, dE, check, q_fwd=q_fwd, q_rev=q_rev)
            if abs(check) > ns.check_tol:
                raise NCMCError(f"attempt {k}: the union box at the old end differs from the old topology by "
                                f"{check:+.2e} kcal/mol (tolerance {ns.check_tol:g})")
            if q_rev > 0:
                at.log_acc = -beta * dE + math.log(q_rev / q_fwd)
                at.accepted = bool(math.log(rng.random()) < min(0.0, at.log_acc))
            if at.accepted:
                s = end
                pending, pending_end_pe = at, end.meta.pop("ncmc_end_pe")
            out.attempts.append(at)
            if (k + 1) % 10 == 0 or k == ns.attempts - 1:
                st = out.stats()
                say(f"NCMC attempt {k + 1}/{ns.attempts}: {st['accepted']} accepted "
                    f"({100 * st['acceptance']:.1f} %), mean dE {st['mean_dE']:+.2f} kcal/mol, "
                    f"Jarzynski {st['jarzynski_lhs']:.3f} vs {st['jarzynski_rhs']:.3f}")
                out.wall_s = time.time() - t0       # the attempts so far survive a job stopped at its wall time
                progress.write_text(json.dumps(out.to_dict(), indent=1, default=float), encoding="utf-8")
        if pending is not None:
            _, pe_start, _ = eng.segment(s, 0, 1)
            pending.check_end = pe_start - pending_end_pe
    finally:
        lmp.close()
    if any(a.check_end is not None and abs(a.check_end) > ns.check_tol for a in out.attempts):
        bad = max(abs(a.check_end) for a in out.attempts if a.check_end is not None)
        out.notes.append(f"END-POINT CHECK FAILED: the union box at the new end differs from the new topology by up "
                         f"to {bad:.2e} kcal/mol (tolerance {ns.check_tol:g})")
    out.system = s
    out.wall_s = time.time() - t0
    (wd / "ncmc.json").write_text(json.dumps(out.to_dict(), indent=1, default=float), encoding="utf-8")
    return out
