"""Frames for a fine-tune (ADR-0050 step A5): whole frames of a run picked by a rule the person sets, written as
extended XYZ with what a fine-tune needs to know about each frame.

Rules (:class:`FramePick`), on frames ``start:stop`` of the run:

- ``every``: every ``every``-th frame;
- ``count``: ``count`` frames evenly spaced (the first and last of the window included);
- ``random``: ``count`` frames drawn without replacement with ``seed`` (the same seed gives the same frames).

Each frame's info line carries ``charge`` and ``spin``, the keys fairchem reads (``AtomicData.from_ase``,
fairchem-core 2.27.0; ``spin`` is the multiplicity, as MolForge's fairchem runs take it), and where the frame came from:
``molforge_run`` (the job), ``molforge_frame``, ``molforge_step`` (the LAMMPS timestep), ``time_ps`` when known, and
the potential that made it (``molforge_potential``, ``molforge_potential_sha256``, ``molforge_task``). No energies or
forces are written: the frames are to be labelled (Part B), not to train on the model's own predictions.
Charge, spin and task come from the run's fairchem chain (``fc_chain.json``) when there is one, else from the
person (charge 0 and spin 1 by default, labelled as given).
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

MODES = ("every", "count", "random")


@dataclass
class FramePick:
    mode: str = "count"
    every: int = 10
    count: int = 100
    start: int = 0
    stop: int | None = None
    seed: int = 0

    def indices(self, n: int) -> list[int]:
        """The frames picked from ``n``, in order."""
        if self.mode not in MODES:
            raise ValueError(f"frame rule {self.mode!r}: one of {', '.join(MODES)}")
        window = list(range(n))[slice(self.start, self.stop)]
        if not window:
            raise ValueError(f"no frames in {self.start}:{self.stop} of {n}")
        if self.mode == "every":
            if self.every < 1:
                raise ValueError("every: at least 1")
            return window[::self.every]
        if self.count < 1:
            raise ValueError("count: at least 1")
        if self.count >= len(window):
            return window
        if self.mode == "count":
            pos = np.linspace(0, len(window) - 1, self.count)
            return sorted({window[int(round(p))] for p in pos})
        rng = np.random.default_rng(self.seed)
        return sorted(int(window[k]) for k in rng.choice(len(window), self.count, replace=False))


def run_labels(folder: Path | None) -> dict:
    """What the run says about charge, spin, task and potential: its fairchem chain (``fc_chain.json``) if any."""
    f = Path(folder) / "fc_chain.json" if folder else None
    if f is None or not f.is_file():
        return {}
    c = json.loads(f.read_text(encoding="utf-8"))
    o = c.get("options") or {}
    return {"charge": o.get("charge"), "spin": o.get("spin"), "task": o.get("task"), "potential": c.get("potential"),
            "potential_sha256": c.get("checkpoint_sha256"), "from": "fc_chain.json"}


def _atoms(frame, info: dict):
    from ase import Atoms
    el = frame.particles.get("element")
    if el is None:
        raise ValueError("frames for a fine-tune need each atom's element: give the source a data file with masses, "
                         "or a dump with an element column")
    pos = np.asarray(frame.positions, float)
    if frame.cell is not None:
        a = Atoms(symbols=[str(s) for s in el], positions=pos - np.asarray(frame.cell.origin, float),
                  cell=np.asarray(frame.cell.matrix, float), pbc=tuple(bool(p) for p in frame.cell.pbc))
    else:
        a = Atoms(symbols=[str(s) for s in el], positions=pos)
    a.info.update(info)
    return a


def export_frames(pipeline, out: str | Path, rule: FramePick, *, charge: int | None = None, spin: int | None = None,
                  task: str | None = None, run: str | None = None, progress=None, cancel=None) -> dict:
    """Write the frames ``rule`` picks from ``pipeline`` (after its per-frame modifiers) to ``out`` (extended XYZ)
    and a ``<out>.json`` record beside it. ``charge``/``spin``/``task`` override the run's own (its fairchem
    chain); without either, charge 0 and spin 1 are written and labelled as defaults. Returns the record."""
    from ase.io import write
    src = pipeline.source
    folder = src.folder()
    lab = run_labels(folder)
    given = {"charge": charge, "spin": spin, "task": task}
    origin = {}
    for k, v in given.items():
        if v is not None:
            origin[k] = "given"
        elif lab.get(k) is not None:
            given[k], origin[k] = lab[k], "run (fc_chain.json)"
        elif k != "task":
            given[k], origin[k] = (0 if k == "charge" else 1), "default (not stated by the run)"
    n = len(pipeline)
    idx = rule.indices(n)
    steps = src.timesteps() if hasattr(src, "timesteps") else list(range(n))
    run = run or (folder.name if folder else "")
    base = {"charge": int(given["charge"]), "spin": int(given["spin"]), "molforge_run": run}
    if given.get("task"):
        base["molforge_task"] = given["task"]
    if lab.get("potential"):
        base["molforge_potential"] = lab["potential"]
        base["molforge_potential_sha256"] = lab["potential_sha256"]
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    frames, rows = [], []
    for k, i in enumerate(idx):
        if cancel is not None and cancel.is_set():
            from .pipeline import Cancelled
            raise Cancelled()
        fr = pipeline.frame(i)
        info = {**base, "molforge_frame": int(i), "molforge_step": int(steps[i])}
        if fr.attributes.get("time_ps") is not None:
            info["time_ps"] = float(fr.attributes["time_ps"])
        frames.append(_atoms(fr, info))
        rows.append({"frame": int(i), "step": int(steps[i]), "time_ps": info.get("time_ps"), "atoms": fr.n_atoms})
        if progress:
            progress((k + 1) / len(idx))
    write(str(out), frames, format="extxyz")
    record = {"molforge": "ADR-0050 step A5", "file": out.name, "run": run, "source": str(folder or ""),
              "rule": asdict(rule), "frames_in_run": n, "frames": rows, "charge": base["charge"],
              "spin": base["spin"], "task": given.get("task"), "origin": origin,
              "potential": lab.get("potential"), "potential_sha256": lab.get("potential_sha256"),
              "modifiers": [type(m).__name__ for m in pipeline.modifiers if m.enabled and m.kind == "frame"]}
    out.with_suffix(out.suffix + ".json").write_text(json.dumps(record, indent=1), encoding="utf-8")
    return record
