"""Geometry optimisation through the isolated Open Babel worker (UFF / MMFF94 / GAFF)."""
from __future__ import annotations

import json
import subprocess
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

from .. import tools
from ..model.system import System
from .rdkit_bridge import to_molblock


@dataclass
class OptimizeResult:
    energy: float
    unit: str
    converged: bool
    force_field: str
    energies: list[tuple[int, float]] = field(default_factory=list)


class OptimizeError(RuntimeError):
    pass


def optimize(system: System, ff: str = "uff", steps: int = 500, every: int = 10, algorithm: str = "cg",
             on_frame: Callable[[int, float, np.ndarray], None] | None = None,
             cancel: Callable[[], bool] | None = None) -> OptimizeResult:
    """Minimise ``system`` in place. ``on_frame(step, energy, positions)`` streams intermediate geometries."""
    req = {"op": "optimize", "molblock": to_molblock(system), "ff": ff, "steps": steps, "every": every,
           "algorithm": algorithm}
    import tempfile
    # stderr to a file: Open Babel's warnings, never read while the worker runs, could fill a pipe and stall it
    with tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as errf, \
            subprocess.Popen(tools.ob_worker_cmd(), stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=errf,
                             text=True, encoding="utf-8", errors="replace") as proc:
        tools.end_with_me(proc)
        final, energies = _optimize_stream(proc, req, on_frame, cancel)
        if final is None:
            errf.seek(0)
            raise OptimizeError(f"Open Babel worker ended without a result. {errf.read()[-500:]}")
    system.atoms["position"] = np.asarray(final["positions"], float)
    return OptimizeResult(final["energy"], final["unit"], final["converged"], final["force_field"], energies)


def _optimize_stream(proc, req, on_frame, cancel):
    proc.stdin.write(json.dumps(req))
    proc.stdin.close()
    energies: list[tuple[int, float]] = []
    final = None
    try:
        for line in proc.stdout:
            if cancel and cancel():
                proc.kill()
                raise OptimizeError("cancelled")
            msg = json.loads(line)
            if "error" in msg:
                raise OptimizeError(msg["error"])
            if msg.get("done"):
                final = msg
                break
            energies.append((msg["step"], msg["energy"]))
            if on_frame:
                on_frame(msg["step"], msg["energy"], np.asarray(msg["positions"]))
    except BaseException:
        if proc.poll() is None:
            proc.kill()
        raise
    finally:
        proc.wait(timeout=30)
    return final, energies
