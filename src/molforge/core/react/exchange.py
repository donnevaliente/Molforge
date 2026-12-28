"""Bond exchange in a cured network (Phase 3b; engine decision: ADR-0021).

A vitrimer is a network whose crosslinks can swap partners. Here an exchange is a reaction like the cure
reactions of ``reaction.py`` (an explicit-hydrogen SMARTS, templates from typed and charged model compounds),
with ``ReactionDef.kind == "exchange"``: it rearranges bonds but conserves how many there are of each kind. A
dissociative mechanism (Diels-Alder, Phase 3b.4) runs a forward and a retro reaction (``kind == "dissociative"``):
the number of crosslinks changes, and what is conserved is the atoms, the net charge, and the balance of the counts:
every change of atom-type and bond counts must be a whole number of events (``reaction.balance``).

Engine (user decision 2026-11-19): ``fix bond/react`` by default, one LAMMPS run, so it runs here or as a
cluster job bundle. The templates are the ones the cure uses (``bondreact.site_templates``), so the
exchanged network is checked the same way: LAMMPS's angles and dihedrals against a rebuild from its bonds,
the net charge, and the type set. A Metropolis Monte Carlo engine on relaxed energies was built and dropped
(user decision 2026-11-20): it failed a detailed-balance test (ADR-0021 amendment, docs/phase3b.md section 4;
the code is in commit 5c90d02). Non-equilibrium candidate Monte Carlo is on the roadmap as the correct method.

Rates (user decisions 2026-11-19 and 2026-11-20): an exchange happens when the initiators come within the
cutoff (and satisfy the reaction's constraints), with a probability per attempt that the user sets
(``ExchangeSettings.prob``, at ``T_ref``). With an activation energy from the user (``Ea_kJ_mol``, from
rheology), that probability scales with the run temperature as exp(-Ea/R (1/T - 1/T_ref)) (``probability``).
Every rate is an **accelerated simulation rate**: real exchange takes seconds, MD reaches nanoseconds. Each
result carries the time-scale mapping (``timescale``): what the Arrhenius factor implies, and, when the user
gives a measured relaxation time, how much faster than the material the run was.

Temperatures (user decision 2026-11-20): production exchange runs default to 450 K, inside 400-480 K. Above
480 K a run must be marked ``accelerated_test``; its results say so.

What is measured (``conservation``): the dynamic bonds before and after, the fraction of the original ones
that were exchanged, the total bond count, the count of every atom type, the net charge, the number of
molecules and the largest molecule's share. For an associative exchange all of these but the exchanged
fraction must be unchanged.
"""
from __future__ import annotations

import json
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from ..engine import lammps as engine
from ..ff.lammps_params import write_params
from ..io.lammps_data import write_data
from ..model.system import System
from . import bondreact as br
from .crosslink import CureError
from .network import NetworkFF, header, network_stats
from .reaction import Template


class ExchangeError(RuntimeError):
    pass


R_KCAL = 0.0019872043            # kcal/mol/K (the gas constant, LAMMPS real units' Boltzmann constant)
KJ_PER_KCAL = 4.184
PRODUCTION_T = (400.0, 480.0)      # K: the production range (user, 2026-11-20); above it only as an accelerated test
RATE_LABEL = ("accelerated simulation rate: exchange per site per ns of simulated time, with a probability per "
              "attempt set by the user; not a rate of the real material")


EXCHANGE_KINDS = ("exchange", "dissociative")

# A reaction with ``refire_guard`` (ReactionDef): a site in contact attempts every ``nevery`` steps, so it fires on
# average every nevery / prob steps; that must be at least this many stabilisation windows, so the stretched new bonds
# relax before the same two groups can swap back (MolForge's choice, ADR-0053, user 2026-12-27: with nevery 10 and
# stabilize_steps 100, prob <= 0.01, about one firing per ps for a site in contact)
REFIRE_FACTOR = 10


def refire_limit(nevery: int, stabilize_steps: int) -> float:
    """The largest probability per attempt a re-fire-guarded reaction accepts."""
    return float(nevery) / (REFIRE_FACTOR * float(stabilize_steps))


def refire_check(prob: float, nevery: int, stabilize_steps: int, names: list[str] | tuple = ()) -> None:
    """Refuse a probability per attempt at which a site still in contact can fire again before its new bonds relax."""
    lim = refire_limit(nevery, stabilize_steps)
    if prob > lim * (1.0 + 1e-9):
        raise ExchangeError(
            f"probability per attempt {prob:.4g} is above {lim:.4g} for {', '.join(names) or 'this reaction'}: a site "
            f"still in contact would fire again within {REFIRE_FACTOR} stabilisation windows ({stabilize_steps} steps "
            f"each, attempts every {nevery} steps), before its new bonds relax (the PMMA V1 pilots of 2026-12-27 swapped "
            "back every check and overheated). Lower prob, or with an activation energy raise T_ref")


def guarded(templates_or_rdefs) -> list[str]:
    """Names of the re-fire-guarded reactions among templates (``.rdef``) or reaction definitions: every one-step
    (associative) exchange, kind "exchange", and any with ``refire_guard`` (user 2026-12-27: guard all, test each
    chemistry locally on first use). Dissociative (Diels-Alder) and cure reactions are not guarded."""
    out = []
    for t in templates_or_rdefs:
        r = getattr(t, "rdef", t)
        if (getattr(r, "refire_guard", False) or getattr(r, "kind", "") == "exchange") and r.name not in out:
            out.append(r.name)
    return out


@dataclass
class ExchangeSettings:
    T: float = 450.0                 # K; production runs 400-480 K, above 480 K only with accelerated_test
    timestep: float = 1.0            # fs
    steps: int = 100000              # MD steps with the exchange active
    prob: float = 0.01               # probability per attempt of an eligible site at T_ref (user's setting)
    Ea_kJ_mol: float | None = None   # activation energy from the user (rheology); None = prob at every T
    prob_retro: float | None = None  # a dissociative mechanism's retro reactions (None = prob); with prob, the equilibrium
    Ea_retro_kJ_mol: float | None = None   # their activation energy (None = Ea_kJ_mol)
    T_ref: float | None = None       # K at which ``prob`` applies (default: T)
    Ea_source: str = ""              # where the user's Ea comes from (recorded with every result)
    tau_ref_s: float | None = None   # optional measured relaxation time (s) at tau_T, for the time-scale mapping
    tau_T: float | None = None       # K
    accelerated_test: bool = False   # required above 480 K
    nevery: int = 10                 # attempt every this many steps
    seed: int = 7177
    ensemble: str = "nvt"            # "nvt" or "npt"
    pressure_atm: float = 1.0        # npt only
    stabilize_steps: int = 100       # steps a reacted site spends on the displacement-limited integrator
    h_max: float | None = 3.0        # A: a moving hydrogen must be this close to its new parent (map-file constraint)
    xmax: float = 0.03               # Å per step for that integrator (LAMMPS examples' value)
    thermo_every: int = 500
    dump_every: int = 0              # write positions every this many steps (0 = none): dump.exchange.lammpstrj
    bond_dump_every: int = 10000     # dynamic-bond snapshots for the topological relaxation (0 = none; user, 2026-11-22)
    min_iter: int = 500
    accel: str = "gpu"
    threads: int = 4

    def check(self) -> None:
        if self.T > PRODUCTION_T[1] and not self.accelerated_test:
            raise ExchangeError(f"{self.T:g} K is above the production range ({PRODUCTION_T[0]:g}-{PRODUCTION_T[1]:g} K); "
                                "set accelerated_test=True to run it as an accelerated test")
        if not 0.0 <= self.prob <= 1.0:
            raise ExchangeError("prob is a probability per attempt, between 0 and 1")
        if self.prob_retro is not None and not 0.0 <= self.prob_retro <= 1.0:
            raise ExchangeError("prob_retro is a probability per attempt, between 0 and 1")
        if self.Ea_kJ_mol is not None and self.Ea_kJ_mol < 0:
            raise ExchangeError("the activation energy cannot be negative")
        if (self.tau_ref_s is None) != (self.tau_T is None):
            raise ExchangeError("give the measured relaxation time and its temperature together")

    def arrhenius_factor(self, T: float | None = None, retro: bool = False) -> float:
        """k(T)/k(T_ref) from the user's activation energy (1 without one)."""
        Ea = self.Ea_retro_kJ_mol if retro and self.Ea_retro_kJ_mol is not None else self.Ea_kJ_mol
        if Ea is None:
            return 1.0
        T = self.T if T is None else T
        Tr = self.T_ref or self.T
        return float(np.exp(-Ea / KJ_PER_KCAL / R_KCAL * (1.0 / T - 1.0 / Tr)))

    def probability(self, retro: bool = False) -> float:
        """The probability per attempt used at this run's temperature (capped at 1); ``retro`` for the retro
        reactions of a dissociative mechanism."""
        p = self.prob_retro if retro and self.prob_retro is not None else self.prob
        return min(1.0, p * self.arrhenius_factor(retro=retro))

    def capped(self) -> bool:
        return self.prob * self.arrhenius_factor() > 1.0


def timescale(xs: ExchangeSettings, rate_per_site_per_ns: float) -> dict:
    """What the simulated exchange rate means in time. Always labelled as an accelerated simulation rate."""
    out = {"label": RATE_LABEL, "T": xs.T, "accelerated_test": xs.accelerated_test,
           "probability_per_attempt": xs.probability(), "prob_at_T_ref": xs.prob, "T_ref": xs.T_ref or xs.T,
           "Ea_kJ_mol": xs.Ea_kJ_mol, "Ea_source": xs.Ea_source or None,
           "simulated_exchange_time_per_site_ns": (1.0 / rate_per_site_per_ns) if rate_per_site_per_ns else None}
    if xs.Ea_kJ_mol is not None:
        out["arrhenius_factor_vs_T_ref"] = xs.arrhenius_factor()
        out["probability_capped_at_1"] = xs.capped()
    if xs.tau_ref_s is not None and rate_per_site_per_ns:
        # the measured relaxation time carried to this temperature with the same Ea, compared with the simulated
        # exchange time per site; assumes the relaxation time scales as 1 / (exchange rate), as stated
        f = 1.0 if xs.Ea_kJ_mol is None else float(
            np.exp(xs.Ea_kJ_mol / KJ_PER_KCAL / R_KCAL * (1.0 / xs.T - 1.0 / xs.tau_T)))
        tau_T_s = xs.tau_ref_s * f
        tau_sim_s = 1e-9 / rate_per_site_per_ns
        out.update({"measured_relaxation_time_s": xs.tau_ref_s, "measured_at_K": xs.tau_T,
                    "measured_relaxation_time_at_T_s": tau_T_s, "acceleration_factor": tau_T_s / tau_sim_s,
                    "one_simulated_ns_corresponds_to_s": tau_T_s / tau_sim_s * 1e-9,
                    "mapping_assumption": "the material's relaxation time scales as 1 / (exchange rate per site); "
                                          "without Ea it is carried to T unchanged"})
    else:
        out["mapping"] = ("no measured relaxation time given: the acceleration relative to the material is unknown; "
                          "only ratios between runs with the same settings are meaningful"
                          + (", and the temperature dependence of the probability is the user's Ea" if xs.Ea_kJ_mol
                             is not None else ""))
    return out


@dataclass
class ExchangeResult:
    system: System
    history: list[dict] = field(default_factory=list)        # step, time_ps, exchanges (cumulative, all reactions)
    exchanges: dict = field(default_factory=dict)            # reaction name -> count
    n_sites: int = 0                                         # dynamic bonds at the start
    time_ps: float = 0.0
    conservation: dict = field(default_factory=dict)
    topology_check: dict = field(default_factory=dict)
    charge_check: dict = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    wall_s: float = 0.0
    workdir: Path | None = None
    timescale: dict = field(default_factory=dict)
    topology_relaxation: dict = field(default_factory=dict)  # original partnerships intact vs time, KWW, partner changes

    @property
    def rate_per_site_per_ns(self) -> float:
        n = sum(self.exchanges.values())
        return n / self.n_sites / (self.time_ps / 1000.0) if self.n_sites and self.time_ps else 0.0

    def to_dict(self) -> dict:
        return {"exchanges": self.exchanges, "n_sites": self.n_sites, "time_ps": self.time_ps,
                "rate_per_site_per_ns": self.rate_per_site_per_ns, "rate_kind": RATE_LABEL,
                "timescale": self.timescale, "conservation": self.conservation,
                "topology_check": self.topology_check, "charge_check": self.charge_check, "notes": self.notes,
                "topology_relaxation": self.topology_relaxation,
                "wall_s": round(self.wall_s, 1), "history": self.history}


# --------------------------------------------------------------------------- dynamic bonds and conservation
def dynamic_bond_types(templates: list[Template]) -> set[tuple[str, str]]:
    """GAFF type pairs of the bonds that the exchange reactions break (for disulfide metathesis: ss-ss)."""
    out = set()
    for t in templates:
        breaks, _ = t.rdef.edits()
        for a, b in breaks:
            ta, tb = t.pre_types[t.maps[a]], t.pre_types[t.maps[b]]
            out.add(tuple(sorted((ta, tb))))
    return out


def dynamic_bonds(s: System, templates: list[Template]) -> set[tuple[int, int]]:
    kinds = dynamic_bond_types(templates)
    gt = s.atoms["gaff_type"].astype(str)
    return {(min(int(i), int(j)), max(int(i), int(j))) for i, j in s.topology["bonds"]["atoms"]
            if tuple(sorted((gt[int(i)], gt[int(j)]))) in kinds}


# --------------------------------------------------------------------------- topological relaxation (user, 2026-11-22)
BOND_DUMP_EVERY = 10000              # steps between dynamic-bond snapshots (10 ps at 1 fs)
BOND_DUMP_NAME = "bonds.dynamic.dump"


def dynamic_type_ids(s: System, templates: list[Template]) -> tuple[list[int], list[int]]:
    """LAMMPS atom-type and bond-type numbers of the dynamic bonds (type n is row n of the type set, from 1)."""
    kinds = dynamic_bond_types(templates)
    labels = {t for k in kinds for t in k}
    atoms = [k + 1 for k, row in enumerate(s.types["atom"]) if row.label in labels]
    bonds = [k + 1 for k, row in enumerate(s.types["bond"]) if tuple(sorted(row.label.split("-"))) in kinds]
    return atoms, bonds


def bond_dump_lines(s: System, templates: list[Template], every: int = BOND_DUMP_EVERY,
                    name: str = "bonds.dynamic.dump") -> tuple[list[str], list[str]]:
    """LAMMPS lines that write the dynamic bonds every ``every`` steps, and the lines that stop it. Only bonds whose
    two atoms both have a dynamic-bond atom type are written (compute property/local counts a bond when both atoms
    are in its group), so a frame is a few dozen lines; the reader keeps the dynamic bond types."""
    atoms, _ = dynamic_type_ids(s, templates)
    if not atoms:
        raise ExchangeError("no atom type of the exchange's dynamic bonds is in this system's type set")
    start = [f"group           dynx type {' '.join(map(str, atoms))}",
             "compute         dynb dynx property/local batom1 batom2 btype",
             f"dump            bdump dynx local {every} {name} c_dynb[1] c_dynb[2] c_dynb[3]",
             'dump_modify     bdump format line "%.0f %.0f %.0f"']     # local dumps write doubles: exact IDs
    stop = ["undump          bdump", "uncompute       dynb", "group           dynx delete"]
    return start, stop


def read_bond_dump(path: str | Path, bond_types: list[int] | set[int]) -> list[tuple[int, set[tuple[int, int]]]]:
    """(timestep, {(atom i, atom j), i < j}) for each frame of a ``bond_dump_lines`` dump, dynamic bond types only."""
    frames, keep = [], set(int(b) for b in bond_types)
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("ITEM: TIMESTEP"):
            step = int(lines[i + 1].split()[0])
            n = int(lines[i + 3].split()[0])
            j = i + 4
            while not lines[j].startswith("ITEM: ENTRIES"):
                j += 1
            pairs = set()
            for ln in lines[j + 1:j + 1 + n]:
                a, b, t = (int(float(x)) for x in ln.split()[:3])
                if t in keep:
                    pairs.add((min(a, b), max(a, b)))
            frames.append((step, pairs))
            i = j + 1 + n
        else:
            i += 1
    return frames


def read_bond_dumps(paths: list[str | Path], bond_types: list[int] | set[int]) -> list[tuple[int, set[tuple[int, int]]]]:
    """Frames of a hold and its continuations, in order: a later file (a continuation from a checkpoint) replaces
    every earlier frame from its own first timestep on, because those frames belong to the run that was stopped."""
    merged: dict[int, set[tuple[int, int]]] = {}
    for p in paths:
        frames = read_bond_dump(p, bond_types)
        if not frames:
            continue
        first = frames[0][0]
        merged = {s: b for s, b in merged.items() if s < first}
        merged.update(frames)
    return sorted(merged.items())


def kww_fit(t: np.ndarray, f: np.ndarray) -> dict:
    """f(t) = exp(-(t/tau)^beta) by least squares on the points with 0 < f < 1 (tau in the units of t). Returns
    tau, beta, their standard errors from the fit's covariance, and whether the decay reached 1/e."""
    from scipy.optimize import curve_fit
    t, f = np.asarray(t, float), np.asarray(f, float)
    m = (t > 0) & (f > 0) & (f < 1)
    out = {"reached_1_over_e": bool((f <= np.exp(-1)).any()), "points": int(m.sum())}
    if m.sum() < 3:
        out["note"] = "fewer than three points between 0 and 1: no fit"
        return out
    p, cov = curve_fit(lambda x, tau, beta: np.exp(-(x / tau) ** beta), t[m], f[m],
                       p0=(max(t[m].max(), 1e-9), 0.7), bounds=([1e-12, 0.05], [1e12, 1.0]), maxfev=20000)
    err = np.sqrt(np.diag(cov))
    out.update({"tau": float(p[0]), "tau_se": float(err[0]), "beta": float(p[1]), "beta_se": float(err[1])})
    if not out["reached_1_over_e"]:
        out["note"] = "the decay did not reach 1/e within the run: tau is an extrapolation"
    return out


def topological_relaxation(frames: list[tuple[int, set[tuple[int, int]]]], timestep_fs: float = 1.0) -> dict:
    """Fraction of the original dynamic-bond partnerships intact against time, its KWW fit, and partner changes.

    A **partner change** is counted for an atom of a dynamic bond when its partner differs from the one in the
    previous snapshot and is not the partner it had before that (a swap back, A-B-A, is not counted as two changes:
    the return cancels the change it undoes). Swaps that leave and return between two snapshots are invisible, so
    the counts are per snapshot interval, stated with the result."""
    if not frames:
        raise ExchangeError("no dynamic-bond snapshots")
    step0, orig = frames[0]
    t_ps = np.array([(st - step0) * timestep_fs / 1000.0 for st, _ in frames])
    intact = np.array([len(orig & pairs) / len(orig) if orig else np.nan for _, pairs in frames])

    def partners(pairs):
        d = {}
        for a, b in pairs:
            d[a], d[b] = b, a
        return d

    stacks = {a: [p] for a, p in partners(orig).items()}      # partner history with swaps back removed
    for _, pairs in frames[1:]:
        now = partners(pairs)
        for a, h in stacks.items():
            p = now.get(a)
            if p is None or p == h[-1]:
                continue
            if len(h) >= 2 and p == h[-2]:
                h.pop()                      # back to the partner before: undoes the last change
            else:
                h.append(p)
    per_atom = np.array([len(h) - 1 for h in stacks.values()], float)
    dt = (t_ps[1] - t_ps[0]) if len(t_ps) > 1 else None
    return {"time_ps": t_ps.tolist(), "fraction_intact": intact.tolist(), "n_bonds": len(orig),
            "kww": kww_fit(t_ps, intact), "snapshot_interval_ps": dt,
            "partner_changes_per_bond_mean": float(per_atom.mean()) if len(per_atom) else 0.0,
            "partner_changes_per_bond_min": float(per_atom.min()) if len(per_atom) else 0.0,
            "partner_changes_per_bond_per_ns": (float(per_atom.mean()) / (t_ps[-1] / 1000.0)
                                                if len(per_atom) and t_ps[-1] > 0 else None),
            "counting": "partner changes per dynamic-bond atom between snapshots, swaps back not counted"}


def degenerate(t: Template, tol: float = 1e-6) -> bool:
    """True when the exchange changes no atom type and no charge at its site (the same molecules come out as
    went in): then the network's charges must not change at all."""
    q0 = np.asarray(t.pre.atoms["charge"], float)
    return not t.changed and bool(np.all(np.abs(t.post_q[t.charge_region] - q0[t.charge_region]) <= tol))


def counts(s: System) -> dict:
    """Atom-type and bond-label ("a-b", sorted) counts of a typed system, in ``reaction.event_delta``'s form."""
    from collections import Counter
    gt = [str(x) for x in s.atoms["gaff_type"]]
    return {"types": dict(Counter(gt)),
            "bonds": dict(Counter("-".join(sorted((gt[int(i)], gt[int(j)]))) for i, j in s.topology["bonds"]["atoms"]))}


def count_change(c0: dict, c1: dict) -> dict:
    out = {}
    for kind in ("types", "bonds"):
        keys = set(c0[kind]) | set(c1[kind])
        out[kind] = {k: c1[kind].get(k, 0) - c0[kind].get(k, 0) for k in keys if c1[kind].get(k, 0) != c0[kind].get(k, 0)}
    return out


def dissociative(templates: list[Template]) -> bool:
    return any(t.rdef.kind == "dissociative" for t in templates)


def conservation(before: System, after: System, templates: list[Template], events: dict[str, int] | None = None) -> dict:
    """What an exchange must conserve, and how much it exchanged. Associative: the dynamic bonds, the bond total and
    every type count unchanged. Dissociative (``events``: count per reaction): the change of type and bond counts is
    exactly the events' (``reaction.balance``); the atoms and the net charge unchanged."""
    from .reaction import balance, event_delta
    b0, b1 = dynamic_bonds(before, templates), dynamic_bonds(after, templates)
    s0, s1 = network_stats(before), network_stats(after)
    kept = len(b0 & b1)
    dq = np.abs(np.asarray(after.atoms["charge"], float) - np.asarray(before.atoms["charge"], float))
    out = {"dynamic_bonds_before": len(b0), "dynamic_bonds_after": len(b1),
           "original_dynamic_bonds_kept": kept,
           "exchanged_fraction": round(1.0 - kept / len(b0), 4) if b0 else 0.0,
           "bonds_before": s0["bonds"], "bonds_after": s1["bonds"],
           "types_unchanged": s0["types"] == s1["types"],
           "net_charge_change": float(after.net_charge() - before.net_charge()),
           "max_charge_change": float(dq.max()) if len(dq) else 0.0,
           "molecules_before": s0["molecules"], "molecules_after": s1["molecules"],
           "largest_fraction_before": round(s0["largest_fraction"], 4),
           "largest_fraction_after": round(s1["largest_fraction"], 4)}
    if dissociative(templates):
        bal = balance(count_change(counts(before), counts(after)), {t.rdef.name: event_delta(t) for t in templates},
                      events)
        out["balance"] = bal
        out["dissociative"] = True
        out["conserved"] = bal["balanced"] and before.n_atoms == after.n_atoms and abs(out["net_charge_change"]) < 1e-4
        return out
    out["conserved"] = (out["dynamic_bonds_before"] == out["dynamic_bonds_after"]
                        and out["bonds_before"] == out["bonds_after"] and out["types_unchanged"]
                        and abs(out["net_charge_change"]) < 1e-4)
    return out


def conservation_notes(c: dict, all_degenerate: bool) -> list[str]:
    notes = []
    if not c.get("conserved") and c.get("dissociative"):
        notes.append(f"the dissociative exchange did not balance: changes no whole number of events explains "
                     f"{c['balance']['unexplained']}")
    elif not c.get("conserved"):
        notes.append(f"the exchange did not conserve the network: dynamic bonds {c['dynamic_bonds_before']} -> "
                     f"{c['dynamic_bonds_after']}, bonds {c['bonds_before']} -> {c['bonds_after']}, types unchanged "
                     f"{c['types_unchanged']}, net charge {c['net_charge_change']:+.2e} e")
    if all_degenerate and c.get("max_charge_change", 0.0) > br.CHARGE_TOL:
        notes.append(f"the exchange templates change no charge, but an atom's charge changed by "
                     f"{c['max_charge_change']:.2e} e")
    return notes


# --------------------------------------------------------------------------- step strain and stress relaxation
ATM_TO_MPA = 0.101325


def step_strain(s: System, strain: float, axis: int = 0) -> System:
    """The System stretched by ``strain`` along ``axis`` at constant volume (the other two axes by
    1/sqrt(1 + strain)), affinely about the cell centre. Both engines start a stress-relaxation hold from it."""
    from ..model.system import Cell
    if s.cell is None or not s.cell.is_orthogonal:
        raise ExchangeError("a step strain needs an orthogonal periodic cell")
    lam = 1.0 + strain
    scale = np.full(3, 1.0 / np.sqrt(lam))
    scale[axis] = lam
    out = s.copy()
    m, o = s.cell.matrix, s.cell.origin
    centre = o + m.sum(axis=0) / 2.0
    out.cell = Cell(np.diag(np.diag(m) * scale), centre - (centre - o) * scale)
    out.atoms["position"] = centre + (np.asarray(s.positions) - centre) * scale
    out.meta["step_strain"] = {"strain": strain, "axis": "xyz"[axis], "volume_conserving": True}
    return out


def deviatoric_stress_mpa(rows: list[dict], axis: int = 0) -> np.ndarray:
    """sigma_axis - (sigma_other1 + sigma_other2) / 2 in MPa, from LAMMPS pressure components (sigma = -P)."""
    k = ["pxx", "pyy", "pzz"]
    pa = np.array([r[k[axis]] for r in rows])
    po = np.array([[r[k[j]] for j in range(3) if j != axis] for r in rows]).mean(axis=1)
    return -(pa - po) * ATM_TO_MPA


def relaxation_summary(times_ps: np.ndarray, sigma_mpa: np.ndarray, windows: int = 10) -> dict:
    """Window means of the stress after a step strain, with standard errors from block averages inside each
    window, the first and last windows, and the fraction relaxed, 1 - last / first."""
    from ..analysis import stats
    t, y = np.asarray(times_ps, float), np.asarray(sigma_mpa, float)
    edges = np.linspace(t[0], t[-1], windows + 1)
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (t >= a) & (t <= b)
        if sel.sum() < 4:
            continue
        rs = stats.replica_stat(y[sel], t[sel], drop_fraction=0.0)
        rows.append({"t_from_ps": float(a), "t_to_ps": float(b), "mean_mpa": rs.mean, "se_mpa": rs.se})
    first, last = rows[0], rows[-1]
    rel = 1.0 - last["mean_mpa"] / first["mean_mpa"] if first["mean_mpa"] else None
    return {"windows": rows, "first_mpa": first["mean_mpa"], "first_se": first["se_mpa"],
            "last_mpa": last["mean_mpa"], "last_se": last["se_mpa"], "relaxed_fraction": rel}


# --------------------------------------------------------------------------- fix bond/react input
def exchange_script(s: System, sites: list[br.SiteTemplate], xs: ExchangeSettings, minimise: bool = True) -> str:
    if xs.ensemble not in ("nvt", "npt"):
        raise ExchangeError("ensemble must be 'nvt' or 'npt'")
    lines = header(s, "data.in", "ff.params", br.EXTRA)
    for st in sites:
        lines += [f"molecule        {st.ident}_pre {st.ident}_pre.mol", f"molecule        {st.ident}_post {st.ident}_post.mol"]
    lines += ["thermo_style    custom step temp press pe ke etotal density", "thermo_modify   flush yes",
              f"thermo          {xs.thermo_every}"]
    if minimise:
        lines += ["min_style       cg", f"minimize        1e-6 1e-8 {xs.min_iter} {xs.min_iter * 10}", "reset_timestep  0"]
    lines += [f"velocity        all create {xs.T!r} {xs.seed} mom yes rot yes dist gaussian",
              f"timestep        {xs.timestep!r}",
              f"fix             rxn all bond/react stabilization yes statted {xs.xmax!r} &"]
    if guarded([st.template for st in sites]):
        refire_check(xs.probability(), xs.nevery, xs.stabilize_steps, guarded([st.template for st in sites]))
    for k, st in enumerate(sites):
        r = st.template.rdef
        cont = " &" if k < len(sites) - 1 else ""
        lines.append(f"                react {st.ident} all {xs.nevery} {r.rmin!r} {r.cutoff!r} {st.ident}_pre "
                     f"{st.ident}_post {st.ident}.map prob {xs.probability(r.retro)!r} {xs.seed + 7 * (k + 1)} "
                     f"stabilize_steps {xs.stabilize_steps} custom_charges charged rescale_charges yes{cont}")
    integ = (f"fix             int statted_REACT nvt temp {xs.T!r} {xs.T!r} 100.0" if xs.ensemble == "nvt" else
             f"fix             int statted_REACT npt temp {xs.T!r} {xs.T!r} 100.0 iso {xs.pressure_atm!r} "
             f"{xs.pressure_atm!r} 1000.0 dilate all")
    total = "+".join(f"f_rxn[{k + 1}]" for k in range(len(sites)))
    lines += [integ, f"variable        exchanged equal {total}",
              "thermo_style    custom step temp press pe density pxx pyy pzz "
              + " ".join(f"f_rxn[{k + 1}]" for k in range(len(sites))) + " v_exchanged",
              "thermo_modify   flush yes", f"thermo          {xs.thermo_every}"]
    if xs.dump_every:
        lines += [f"dump            xdump all custom {xs.dump_every} dump.exchange.lammpstrj id mol type q x y z ix iy iz",
                  "dump_modify     xdump sort id"]
    bstart, bstop = (bond_dump_lines(s, [st.template for st in sites], xs.bond_dump_every, BOND_DUMP_NAME)
                     if xs.bond_dump_every else ([], []))
    lines += [*bstart, f"run             {xs.steps}",
              *(["undump          xdump"] if xs.dump_every else []), *bstop,
              # as after a cure: release the reaction fix so no site is left on the limited integrator, minimise,
              # and a short NVT before the structure is written
              "unfix           int", "unfix           rxn",
              "thermo_style    custom step temp press pe ke etotal density", "thermo_modify   flush yes",
              "min_style       cg", f"minimize        1e-6 1e-8 {xs.min_iter} {xs.min_iter * 10}",
              f"fix             int all nvt temp {xs.T!r} {xs.T!r} 100.0",
              f"run             {max(xs.stabilize_steps * 2, 200)}",
              "write_data      out.data nocoeff nofix", ""]
    return "\n".join(lines)


def write_exchange_job(network: System, templates: list[Template], seed_molecules: list[System], ff: NetworkFF,
                       folder: str | Path, settings: ExchangeSettings | None = None,
                       input_name: str = "in.exchange") -> tuple[dict[str, Path], list[br.SiteTemplate], list[str]]:
    """Every input of an exchange run in ``folder`` (data file, parameters, templates, map files, input
    script). Returns ({file name: path}, the site templates, notes). Runs here or as a job bundle."""
    xs = settings or ExchangeSettings()
    xs.check()
    if not templates or any(t.rdef.kind not in EXCHANGE_KINDS for t in templates):
        raise ExchangeError("an exchange run needs exchange reactions (ReactionDef.kind 'exchange' or 'dissociative')")
    if not dynamic_bonds(network, templates):
        raise ExchangeError("the network has no bonds that these exchange reactions act on")
    wd = Path(folder)
    wd.mkdir(parents=True, exist_ok=True)
    sites = br.site_templates(templates, seed_molecules, ff)
    notes = br.check_unambiguous(sites)
    ff.retype(network)
    write_data(network, wd / "data.in", "full")
    write_params(network, wd / "ff.params")
    br.write_templates(sites, wd, xs.h_max)
    (wd / input_name).write_text(exchange_script(network, sites, xs), encoding="utf-8", newline="\n")
    names = ["data.in", "ff.params", input_name]
    for st in sites:
        names += [f"{st.ident}_pre.mol", f"{st.ident}_post.mol", f"{st.ident}.map"]
    return {n: wd / n for n in names}, sites, notes


def read_exchange(network: System, templates: list[Template], ff: NetworkFF, folder: str | Path, parser,
                  settings: ExchangeSettings | None = None, names: list[str] | None = None,
                  notes: list[str] | None = None) -> ExchangeResult:
    """The result of an exchange run from its folder (``out.data``) and parsed log. ``folder`` may be a job's
    results copied back from a cluster."""
    xs = settings or ExchangeSettings()
    wd = Path(folder)
    if not (wd / "out.data").exists():
        raise ExchangeError(f"{wd} has no out.data: the exchange run did not finish")
    names = names or [t.rdef.name for t in templates]
    try:
        s, report = br.read_network(network, wd / "out.data", ff, templates)
    except CureError as e:
        raise ExchangeError(str(e)) from e
    out = ExchangeResult(s, workdir=wd, notes=list(notes or []), topology_check=report,
                         n_sites=len(dynamic_bonds(network, templates)))
    blocks = [b for b in parser.blocks if "v_exchanged" in b.columns]
    if blocks:
        cols = blocks[0].columns
        arr = np.vstack([b.array() for b in blocks])
        step = arr[:, cols.index("Step")]
        counts = np.column_stack([arr[:, cols.index(f"f_rxn[{k + 1}]")] for k in range(len(names))])
        press = {k: arr[:, cols.index(c)] for k, c in (("pxx", "Pxx"), ("pyy", "Pyy"), ("pzz", "Pzz")) if c in cols}
        out.history = [{"step": int(a), "time_ps": float(a) * xs.timestep / 1000.0, "exchanges": int(c.sum()),
                        **{k: float(v[n]) for k, v in press.items()}}
                       for n, (a, c) in enumerate(zip(step, counts))]
        out.exchanges = {n: int(c) for n, c in zip(names, counts[-1])}
        out.time_ps = float(step[-1]) * xs.timestep / 1000.0
    out.conservation = conservation(network, s, templates, out.exchanges if dissociative(templates) else None)
    out.charge_check = {"all_degenerate": all(degenerate(t) for t in templates),
                        "max_charge_change": out.conservation["max_charge_change"],
                        "net_charge_change": out.conservation["net_charge_change"]}
    out.notes += conservation_notes(out.conservation, out.charge_check["all_degenerate"])
    out.timescale = timescale(xs, out.rate_per_site_per_ns)
    if (wd / BOND_DUMP_NAME).exists():
        _, btypes = dynamic_type_ids(network, templates)
        out.topology_relaxation = topological_relaxation(read_bond_dump(wd / BOND_DUMP_NAME, btypes), xs.timestep)
    if blocks and not sum(out.exchanges.values()):
        out.notes.append("no exchange happened in this run. If none of the templates has a site in the network "
                         "(protocol/networks.exchange_sites), their model compounds do not look like the network out "
                         "to 3 bonds and none ever will")
    if xs.accelerated_test:
        out.notes.append(f"accelerated test at {xs.T:g} K (above the {PRODUCTION_T[1]:g} K production limit)")
    if xs.capped():
        out.notes.append("the Arrhenius-scaled probability exceeded 1 at this temperature and was capped at 1")
    bad = [k for k, v in report.items() if not v.get("ok", v["identical"])]
    if bad:
        out.notes.append(f"LAMMPS's {', '.join(bad)} differ from a rebuild from its bonds")
    return out


def run_exchange(network: System, templates: list[Template], seed_molecules: list[System], ff: NetworkFF,
                 workdir: str | Path, settings: ExchangeSettings | None = None,
                 log: Callable[[str], None] | None = None) -> ExchangeResult:
    """Run the exchange here (one LAMMPS run with ``fix bond/react``)."""
    xs = settings or ExchangeSettings()
    wd = Path(workdir)
    say = log or (lambda m: None)
    _, sites, notes = write_exchange_job(network, templates, seed_molecules, ff, wd, xs)
    t0 = time.time()
    r = engine.run(wd, "in.exchange", accel=xs.accel, threads=xs.threads)
    if r.returncode != 0 or r.errors or not (wd / "out.data").exists():
        raise ExchangeError(f"LAMMPS failed in {wd}: {r.errors[:3] or 'exit ' + str(r.returncode)}")
    out = read_exchange(network, templates, ff, wd, r.parser, xs, [st.name for st in sites], notes)
    out.wall_s = time.time() - t0
    say(f"exchange: {out.time_ps:.0f} ps at {xs.T:g} K, {sum(out.exchanges.values())} exchanges on {out.n_sites} sites "
        f"(accelerated simulation rate {out.rate_per_site_per_ns:.3g} per site per ns), exchanged fraction "
        f"{out.conservation['exchanged_fraction']:.3f}")
    (wd / "exchange.json").write_text(json.dumps({"settings": asdict(xs), **out.to_dict()}, indent=1),
                                      encoding="utf-8")
    return out


# --------------------------------------------------------------------------- stress relaxation as one job
def stress_relaxation_job(prep, counts: dict, density: float, folder: str | Path, cure_settings, cure_br,
                          xs: ExchangeSettings, strain: float = 0.10, hold_steps: int = 2_000_000,
                          equil_steps: int = 200_000, pack_seed: int = 1001, log=None) -> dict[str, Path]:
    """Every input of one stress-relaxation replica as one LAMMPS run (``in.protocol``), for a cluster job bundle:

    1. pack the monomers (``pack_seed``) and cure them with fix bond/react (the recipe's cure, ``cure_settings``);
    2. NPT at ``xs.T`` and 1 atm for ``equil_steps`` with no reaction (``equil.data``; log ``equil.lammps``);
    3. **exchange off** (the control): from ``equil.data``, a volume-conserving step strain ``strain`` along x
       (``change_box ... remap``), then NVT for ``hold_steps`` (log ``hold_off.lammps``);
    4. **exchange on**: from the same ``equil.data``, the same strain, then NVT with the recipe's exchange
       reactions through fix bond/react at ``xs.probability()`` (log ``hold_on.lammps``).

    Both holds start from the same strained network, so their stresses are compared pairwise. The stress is
    read from Pxx, Pyy, Pzz (``deviatoric_stress_mpa``)."""
    from . import network as nw
    xs.check()
    wd = Path(folder)
    wd.mkdir(parents=True, exist_ok=True)
    box = nw.mixture([(prep.mol[n], int(counts[n])) for n in prep.recipe.monomers], density, prep.ff, seed=pack_seed,
                     name=prep.recipe.name, workdir=wd / "pack")
    files, sites, notes = br.write_cure_job(box, prep.templates, [prep.mol[n] for n in prep.recipe.seed], prep.ff, wd,
                                            cure_settings, cure_br, input_name="in.cure")
    from .recipes import exchange_seed_molecules
    xsites = br.site_templates(prep.exchange_templates, exchange_seed_molecules(prep), prep.ff)
    notes += br.check_unambiguous(xsites)
    br.write_templates(xsites, wd, xs.h_max)
    lam = 1.0 + strain
    lat = lam ** -0.5
    change = f"change_box      all x scale {lam!r} y scale {lat!r} z scale {lat!r} remap"
    thermo = "thermo_style    custom step temp press pe density pxx pyy pzz"

    def head(data: str) -> list[str]:
        return ["clear", *nw.header(box, data, "ff.params", br.EXTRA)]

    eq = [*head("out.data"), "log             equil.lammps", thermo, "thermo_modify   flush yes",
          f"thermo          {xs.thermo_every}", f"timestep        {xs.timestep!r}",
          f"velocity        all create {xs.T!r} {xs.seed} mom yes rot yes dist gaussian",
          f"fix             int all npt temp {xs.T!r} {xs.T!r} 100.0 iso {xs.pressure_atm!r} {xs.pressure_atm!r} 1000.0",
          f"run             {equil_steps}", "unfix           int", "write_data      equil.data nocoeff nofix"]
    off = [*head("equil.data"), "log             hold_off.lammps", change, thermo, "thermo_modify   flush yes",
           f"thermo          {xs.thermo_every}", f"timestep        {xs.timestep!r}",
           f"fix             int all nvt temp {xs.T!r} {xs.T!r} 100.0", f"run             {hold_steps}",
           "unfix           int", "write_data      hold_off.data nocoeff nofix"]
    on = [*head("equil.data"), "log             hold_on.lammps", change]
    for st in xsites:
        on += [f"molecule        {st.ident}_pre {st.ident}_pre.mol", f"molecule        {st.ident}_post {st.ident}_post.mol"]
    on += [f"timestep        {xs.timestep!r}",
           f"fix             rxn all bond/react stabilization yes statted {xs.xmax!r} &"]
    if guarded([st.template for st in xsites]):
        refire_check(xs.probability(), xs.nevery, xs.stabilize_steps, guarded([st.template for st in xsites]))
    for k, st in enumerate(xsites):
        r = st.template.rdef
        cont = " &" if k < len(xsites) - 1 else ""
        on.append(f"                react {st.ident} all {xs.nevery} {r.rmin!r} {r.cutoff!r} {st.ident}_pre "
                  f"{st.ident}_post {st.ident}.map prob {xs.probability(r.retro)!r} {xs.seed + 7 * (k + 1)} "
                  f"stabilize_steps {xs.stabilize_steps} custom_charges charged rescale_charges yes{cont}")
    bstart, bstop = (bond_dump_lines(box, [st.template for st in xsites], xs.bond_dump_every, "bonds.hold_on.dump")
                     if xs.bond_dump_every else ([], []))
    on += [f"fix             int statted_REACT nvt temp {xs.T!r} {xs.T!r} 100.0",
           thermo + " " + " ".join(f"f_rxn[{k + 1}]" for k in range(len(xsites))), "thermo_modify   flush yes",
           f"thermo          {xs.thermo_every}", *bstart, f"run             {hold_steps}", *bstop, "unfix           int",
           thermo, "unfix           rxn", "write_data      hold_on.data nocoeff nofix", ""]
    nl = "\n"
    text = ("# MolForge stress relaxation (Phase 3b): cure, NPT equilibration, then exchange off and exchange on from the"
            + nl + f"# same strained network. T {xs.T:g} K, strain {strain:g} along x (volume conserving), {hold_steps} "
            f"steps per hold, exchange probability per attempt {xs.probability():g} ({RATE_LABEL})." + nl
            + "".join(f"# note: {n}{nl}" for n in notes)
            + files.pop("in.cure").read_text(encoding="utf-8") + nl + nl.join(eq + off + on))
    (wd / "in.protocol").write_text(text, encoding="utf-8", newline=nl)
    files["in.protocol"] = wd / "in.protocol"
    for st in xsites:
        for n in (f"{st.ident}_pre.mol", f"{st.ident}_post.mol", f"{st.ident}.map"):
            files[n] = wd / n
    return files
