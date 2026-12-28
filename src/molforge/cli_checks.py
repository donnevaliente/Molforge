"""Numbers on the command line, checked before a command starts.

Until 2026-12-26 ``slice --density nan`` or ``--count 0`` ran minutes of ORCA before anything looked at the value, and
others ended in a Python traceback. The check is one table by option name, used for every command: nan and infinity
never pass, the names below keep to their range, and an option's own default always passes (0 often means "automatic").
"""
from __future__ import annotations

import math

import typer
from typer.core import TyperCommand

_ONE = (1, None)            # at least 1
_ZERO = (0, None)           # at least 0
_MORE = (0, "open")         # more than 0

# LAMMPS stops at a seed of 0, and `fix langevin` at one above 900,000,000; some room for the seeds counted up from it
MAX_SEED = 899_000_000

RANGE: dict[str, tuple] = {
    **dict.fromkeys(("batch", "bins", "cells", "chains", "conformers", "cores", "count", "cpus_per_task", "crosslinkers",
                     "dpi", "dump_every", "epochs", "every", "fps", "frame_every", "insertions",
                     "max_families", "max_frames", "molecules", "mult", "multiplicity", "n", "n_amine", "n_epoxy", "nodes",
                     "nprocs", "ntasks", "parallel", "points", "poses", "replicas", "residues", "resp_stride", "sample",
                     "site", "start", "termination", "threads", "units", "walls", "waters", "lib_frames", "match_no"), _ONE),
    **dict.fromkeys(("equil", "equil_ps", "equilibrate_ps", "anneal_ps", "compress_ps", "gpus", "graft_every", "iterations",
                     "moves", "npt_ps", "nvt_ps", "push_ps", "side_units", "skip", "vacuum", "molecule", "replica",
                     "min_penalty", "ms_per_step", "ms_per_insertion", "graft_offset", "b_iso", "max_qm_minutes", "exchanges",
                     "gap", "hold_ps", "soft_ps", "unit_mass_a", "unit_mass_b"), _ZERO),
    **dict.fromkeys(("atom_size", "avg_ps", "bin_width", "box", "budget", "cure_temperature", "cutoff", "dump_ps",
                     "frame_every_ps", "fugacity_mbar", "fwhm", "hours", "host_ps", "kspacing", "margin", "max_gb", "max_ps",
                     "md_r", "p_scale", "pore_volume", "production_ps", "q_max", "q_step", "radius", "rc", "rel_cutoff",
                     "resp_hf_window", "run_ps", "sigma", "size", "spacing", "sphere", "spread", "steps", "tg", "v_bead",
                     "v_ref", "walk_t", "walltime", "alpha", "ref_me", "ref_r2m", "slope", "tol_p", "tol_rdf", "tol_s0"), _MORE),
    **dict.fromkeys(("density", "melt_density"), (0, "open", 30)),              # g/cm³; osmium has 22.6
    "temperature": (0, "open", 100_000), "at": (0, "open", 100_000), "T": (0, "open", 100_000),
    "conversion": (0, None, 1), "d_fraction": (0, "open", 1), "drop": (0, None, 1), "test": (0, None, 1),
    "valid": (0, None, 1), "eta": (0, None, 1), "max_strain": (0, None, 1), "phi": (0, "open", 1), "pendant_fraction": (0, None, 1), "target": (0, "open", 1),
    "seed": (1, None, MAX_SEED),
    "max_cells": (1, None, 200), "layers": (1, None, 1000), "max_index": (1, None, 20), "port": (1, None, 65535),
}


def problem(name: str, value, default=None) -> str | None:
    """What is wrong with ``value`` for the option ``name``, or None."""
    if isinstance(value, bool) or not isinstance(value, int | float) or value == default:
        return None
    if not math.isfinite(value):
        return f"{value} is not a number to work with"
    rule = RANGE.get(name)
    if rule is None:
        return None
    lo, kind, hi = (*rule, None)[:3]
    if value < lo or (kind == "open" and value == lo):
        return f"must be {'more than' if kind == 'open' else 'at least'} {lo} (got {value:g})"
    if hi is not None and value > hi:
        return f"must be at most {hi} (got {value:g})"
    return None


class CheckedCommand(TyperCommand):
    """A command whose numbers are checked as soon as its options are read."""

    def parse_args(self, ctx, args):
        rest = super().parse_args(ctx, args)
        for p in self.params:
            v = ctx.params.get(p.name)
            for x in v if isinstance(v, list | tuple) else [v]:
                if why := problem(p.name, x, p.default):
                    raise typer.BadParameter(f"{(getattr(p, 'opts', None) or [p.name])[-1]}: {why}", ctx=ctx)
        return rest


def check_numbers(app: typer.Typer) -> None:
    """Give every command of ``app``, and of its groups, the check."""
    for c in app.registered_commands:
        c.cls = CheckedCommand
    for g in app.registered_groups:
        check_numbers(g.typer_instance)
