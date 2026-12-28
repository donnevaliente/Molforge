"""Crosslinking by a scripted loop (ADR-0019, engine "loop").

    repeat:  LAMMPS runs a short MD segment  ->  MolForge reads the positions back, finds reactive
             pairs within the cutoff, applies the reaction templates (bonds, hydrogen move, GAFF
             types, charges), rebuilds the topology  ->  LAMMPS minimises and continues

Forming bonds between pairs that come within a cutoff during MD, in repeated cycles, is the
approach of, for example, Varshney, Patnaik, Roy & Farmer, Macromolecules 2008, 41, 6837-6842. The
details here (one minimisation and fresh velocities after each batch, the search interval) are
MolForge's own choices, not taken from that paper. Each segment is a separate
LAMMPS run: the topology changes between segments, so one input script cannot describe the cure.

The MD settings (temperature, segment length) are simulation choices made here to reach a high
conversion in a short run. They are not literature values and not a model of cure kinetics.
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
from ..io.lammps_data import read_data, write_data
from ..model.system import System
from .network import NetworkFF, header, limiting_sites, network_stats
from .reaction import Reactor, Template, charge_report, shift_notes


@dataclass
class CureSettings:
    T: float = 500.0                 # K, cure temperature (a choice, see the module text)
    timestep: float = 1.0            # fs
    cutoff: float | None = None      # Å; None = each reaction's own cutoff
    segment_steps: int = 2000        # loop: MD steps between two reaction searches
    target: float = 0.90             # stop at this conversion of the limiting sites
    max_steps: int = 300000          # stop after this many cure steps (after equil_steps), both engines
    seed: int = 4928459
    equil_steps: int = 20000         # MD steps before the first reaction search (both engines)
    min_iter: int = 500              # loop: minimiser iterations after a batch of reactions
    accel: str = "gpu"
    threads: int = 4
    # a slab for welding (ADR-0025): boundary p p f, repulsive wall/lj93 at both z faces, PPPM with the slab
    # correction. Off by default: every other cure is periodic bulk.
    walls: bool = False
    wall_eps: float = 0.5            # kcal/mol
    wall_sigma: float = 3.0          # Å
    wall_cut: float = 7.5            # Å (2.5 sigma)
    # a cure against a surface (ADR-0030): the equilibration before the first reaction at P, z coupled only
    equil_z_npt: bool = False
    equil_P: float = 1.0             # atm
    # prebuilt chains packed dilute (copolymer.pack) are compressed before the first reaction: NPT at equil_P, all
    # three axes coupled (ADR-0053); the cure then runs at that volume
    equil_npt: bool = False


@dataclass
class CureResult:
    system: System                                   # the cured network (types, charges, topology, positions)
    history: list[dict] = field(default_factory=list)    # per check: step, time_ps, reactions, conversion
    conversion: float = 0.0
    md_steps: int = 0
    wall_s: float = 0.0                              # everything
    lammps_wall_s: float = 0.0                       # inside LAMMPS only
    lammps_runs: int = 0
    reactions: dict = field(default_factory=dict)    # reaction name -> count
    engine: str = "loop"
    workdir: Path | None = None
    notes: list[str] = field(default_factory=list)
    topology_check: dict = field(default_factory=dict)   # bond/react: LAMMPS's topology vs rebuilt from bonds
    charge_check: dict = field(default_factory=dict)     # reaction.charge_report: offsets, confinement

    def to_dict(self) -> dict:
        return {"engine": self.engine, "conversion": self.conversion, "md_steps": self.md_steps,
                "wall_s": round(self.wall_s, 1), "lammps_wall_s": round(self.lammps_wall_s, 1),
                "lammps_runs": self.lammps_runs, "reactions": self.reactions, "notes": self.notes,
                "charge_check": self.charge_check,
                "network": network_stats(self.system), "history": self.history}


class CureError(RuntimeError):
    pass


def take_state(s: System, data_file: Path) -> None:
    """Copy positions, image flags, velocities and the box from a LAMMPS data file into ``s``
    (same atoms, matched by atom ID)."""
    r = read_data(data_file)
    if r.n_atoms != s.n_atoms:
        raise CureError(f"{data_file.name} has {r.n_atoms} atoms, the system has {s.n_atoms}")
    s.atoms["position"] = r.atoms["position"]
    for col in ("image", "velocity"):
        if col in r.atoms:
            s.atoms[col] = r.atoms[col]
    s.cell = r.cell


def segment_script(s: System, cs: CureSettings, steps: int, minimise: bool, new_velocities: bool, seed: int) -> str:
    lines = header(s, "data.in", "ff.params")
    lines += ["thermo_style    custom step temp press pe ke etotal density", "thermo_modify   flush yes",
              "thermo          1000"]
    if minimise:
        lines += ["min_style       cg", f"minimize        1e-6 1e-8 {cs.min_iter} {cs.min_iter * 10}", "reset_timestep  0"]
    if new_velocities:
        lines.append(f"velocity        all create {cs.T!r} {seed} mom yes rot yes dist gaussian")
    lines += [f"timestep        {cs.timestep!r}", f"fix             int all nvt temp {cs.T!r} {cs.T!r} 100.0",
              f"run             {steps}", "write_data      out.data nocoeff", ""]
    return "\n".join(lines)


def react_batch(reactor: Reactor, templates: list[Template], cutoff: float | None, iteration: int) -> list:
    """One reaction search: every candidate pair of every template, nearest first; each initiator atom
    reacts at most once per search. Candidates are found before any reaction of this search, so an amine
    that becomes secondary now can react again only in the next search."""
    cands = []
    for t in templates:
        cands += [(d, i, j, t) for d, i, j in reactor.candidates(t, cutoff)]
    cands.sort(key=lambda c: c[:3])
    used: set[int] = set()
    events = []
    for _, i, j, t in cands:
        if i in used or j in used:
            continue
        m = reactor.match(t, i, j)
        if m is None or not reactor.satisfies(t, m):
            continue
        site = {m[q] for q in t.maps.values()}          # every mapped atom (an exchange maps four S atoms)
        if site & used:
            continue
        events.append(reactor.react(t, m, iteration))
        used.update(site)
    return events


def cure_loop(box: System, templates: list[Template], ff: NetworkFF, workdir: str | Path,
              settings: CureSettings | None = None, log: Callable[[str], None] | None = None,
              charge_scheme: str = "template") -> CureResult:
    cs = settings or CureSettings()
    if cs.walls:
        raise ValueError("a wall-bounded slab cure runs through fix bond/react only (ADR-0025), not the scripted loop")
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    s = box.copy()
    if "unit" not in s.atoms:                         # the precursors, kept when mol becomes the network's pieces
        s.atoms["unit"] = np.asarray(s.atoms["mol"] if "mol" in s.atoms else s.molecule_ids(), np.int64).copy()
    say = log or (lambda m: None)
    sites = limiting_sites(s, templates)
    if not sites:
        raise CureError("the system has no reactive sites for these templates")
    q0 = s.net_charge()
    reactor = Reactor(s, templates, charge_scheme)
    out = CureResult(s, engine="loop", workdir=wd)
    t0 = time.time()
    reacted = 0
    minimise, fresh = True, True                       # the packed box: minimise, draw velocities
    steps = cs.equil_steps
    it = 0
    while True:
        d = wd / f"seg{it:04d}"
        d.mkdir(exist_ok=True)
        write_data(s, d / "data.in", "full")
        write_params(s, d / "ff.params")
        (d / "in.segment").write_text(segment_script(s, cs, steps, minimise, fresh, cs.seed + it), encoding="utf-8",
                                      newline="\n")
        r = engine.run(d, "in.segment", accel=cs.accel, threads=cs.threads)
        out.lammps_wall_s += r.wall_s
        out.lammps_runs += 1
        if r.returncode != 0 or r.errors or not (d / "out.data").exists():
            raise CureError(f"LAMMPS failed in {d}: {r.errors[:3] or 'exit ' + str(r.returncode)}")
        take_state(s, d / "out.data")
        out.md_steps += steps
        events = react_batch(reactor, templates, cs.cutoff, it)
        for ev in events:
            out.reactions[ev.reaction] = out.reactions.get(ev.reaction, 0) + 1
        reacted += len(events)
        if events:
            ff.retype(s)                               # full topology and types from the fixed set
            s.atoms["mol"] = s.molecule_ids()
        conv = reacted / sites
        cure_steps = out.md_steps - cs.equil_steps          # time since the first reaction search
        out.history.append({"step": cure_steps, "time_ps": cure_steps * cs.timestep / 1000.0,
                            "new": len(events), "reactions": reacted, "conversion": round(conv, 4)})
        say(f"loop: {cure_steps * cs.timestep / 1000:.0f} ps, {len(events)} new, conversion {conv:.3f}")
        minimise = fresh = bool(events)
        steps = cs.segment_steps
        it += 1
        if conv >= cs.target or cure_steps >= cs.max_steps:
            break
    if minimise:                                       # leave a relaxed structure, not freshly made bonds
        d = wd / f"seg{it:04d}"
        d.mkdir(exist_ok=True)
        write_data(s, d / "data.in", "full")
        write_params(s, d / "ff.params")
        (d / "in.segment").write_text(segment_script(s, cs, cs.segment_steps, True, True, cs.seed + it),
                                      encoding="utf-8", newline="\n")
        r = engine.run(d, "in.segment", accel=cs.accel, threads=cs.threads)
        out.lammps_wall_s += r.wall_s
        out.lammps_runs += 1
        if r.returncode != 0 or r.errors:
            raise CureError(f"LAMMPS failed in {d}: {r.errors[:3]}")
        take_state(s, d / "out.data")
        out.md_steps += cs.segment_steps
    out.conversion = reacted / sites
    out.wall_s = time.time() - t0
    dq = s.net_charge() - q0
    if abs(dq) > 1e-6:
        out.notes.append(f"net charge changed by {dq:+.2e} e")
    if charge_scheme == "template":
        out.charge_check = charge_report(box, s, reactor.events)
        out.notes += shift_notes(out.charge_check)
    (wd / "cure.json").write_text(json.dumps({"settings": asdict(cs), **out.to_dict()}, indent=1), encoding="utf-8")
    return out
