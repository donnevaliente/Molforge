"""Reading a property job's files: continuations merged, the dynamic bonds, conservation, the exchange topology.

Shared by the property modules (ADR-0028). A long hold is written as ``<stem>.<ext>`` and, after each restart from a
checkpoint, ``<stem>.c<step>.<ext>``; every reader here takes them in step order, the later file replacing the
stopped run's frames (ADR-0023 §3).
"""
from __future__ import annotations

import glob
import math
import re
from pathlib import Path

PARTNER_CHANGES_WANTED = 5          # per dynamic bond (user, 2026-11-22)


def files(folder: Path, stem: str, ext: str) -> list[Path]:
    """``<stem>.<ext>`` and its continuations ``<stem>.c<step>.<ext>``, in order."""
    first = [Path(folder) / f"{stem}.{ext}"]
    cont = sorted((Path(x) for x in glob.glob(str(Path(folder) / f"{stem}.c*.{ext}"))),
                  key=lambda x: int(re.search(rf"\.c(\d+)\.{ext}$", x.name).group(1)))
    return [x for x in first + cont if x.exists()]


def merged(folder: Path, stem: str) -> list[Path]:
    """``<stem>.dat`` then its continuations ``<stem>.c<step>.dat`` in step order."""
    return files(folder, stem, "dat")


def bond_files(folder: Path, tag: str) -> list[Path]:
    return files(folder, f"bonds.{tag}", "dump")


def all_bond_types(dump: Path) -> list[int]:
    """Every bond type in the dump (the dump already holds only the dynamic atoms' bonds)."""
    types = set()
    for ln in dump.read_text(encoding="utf-8", errors="replace").splitlines():
        w = ln.split()
        if len(w) == 3 and all(x.lstrip("-").isdigit() for x in w):
            types.add(int(w[2]))
    return sorted(types)


def declared_bond_types(folder: Path, data: str = "eq.data") -> list[int] | None:
    """The LAMMPS bond types (from 1) of the bonds the exchange breaks and forms, from the labels the job's input
    declares (``# molforge-dynamic-bonds: c-os ho-oh``) and the data file's type labels; None for a job without them."""
    from ..io.lammps_data import read_data
    from ..protocol.properties import DYNAMIC_BONDS
    f, d = Path(folder) / "in.protocol", Path(folder) / data
    if not f.exists() or not d.exists():
        return None
    line = next((ln for ln in f.read_text(encoding="utf-8", errors="replace").splitlines()
                 if ln.startswith(DYNAMIC_BONDS)), None)
    if line is None:
        return None
    want = {tuple(sorted(x.split("-"))) for x in line[len(DYNAMIC_BONDS):].split()}
    labels = read_data(d).types["bond"].labels()
    return [k + 1 for k, lab in enumerate(labels) if tuple(sorted(lab.split("-"))) in want] or None


def exchange_topology(folder: Path, tag: str, bond_types: list[int] | None, timestep_fs: float = 1.0,
                      wanted: float = PARTNER_CHANGES_WANTED) -> dict | None:
    """Partner changes per dynamic bond, the fraction of the original partnerships intact (thinned to about 200
    points), its KWW fit, and how many more ns the hold needs to reach ``wanted`` partner changes per bond."""
    from ..react import exchange as xc
    fs = bond_files(folder, tag)
    if not fs:
        return None
    frames = xc.read_bond_dumps(fs, bond_types or declared_bond_types(folder) or all_bond_types(fs[0]))
    top = xc.topological_relaxation(frames, timestep_fs)
    have = top["partner_changes_per_bond_mean"]
    rate = top.get("partner_changes_per_bond_per_ns") or 0.0
    top["wanted_per_bond"] = wanted
    top["reached"] = have >= wanted
    top["more_ns_needed"] = (None if top["reached"] else
                             (wanted - have) / rate if rate > 0 else math.inf)
    return {k: v for k, v in top.items() if k not in ("time_ps", "fraction_intact")} | {
        "time_ps": list(top["time_ps"])[:: max(1, len(top["time_ps"]) // 200)],
        "fraction_intact": list(top["fraction_intact"])[:: max(1, len(top["fraction_intact"]) // 200)]}


def hold_conservation(folder: Path, tag: str, before: str = "eq.data") -> dict | None:
    """The network-conservation check of an exchange hold: ``eq.data`` (the state the hold starts from) against
    ``<tag>.data`` (written at its end). Dynamic bonds: the types the job's input declares, else (jobs from before
    2026-11-24) every bond type in its bond dump. None if a file is missing."""
    from ..analysis import conservation
    folder = Path(folder)
    fs = bond_files(folder, tag)
    # the step-strain bundles of 2026-11-23 (scripts/vitrimer_step_strain_bundle.py) named them eqT.data, hold_on.data
    start = next((folder / n for n in (before, "eqT.data") if (folder / n).exists()), None)
    end = next((folder / n for n in (f"{tag}.data", "hold_on.data") if (folder / n).exists()), None)
    if not fs or start is None or end is None:
        return None
    types = declared_bond_types(folder, start.name) or all_bond_types(fs[0])
    bal = folder / "exchange_balance.json"        # a dissociative mechanism (Diels-Alder): the counts may change
    if bal.exists():
        import json
        return conservation.compare(start, end, types, json.loads(bal.read_text(encoding="utf-8")))
    return conservation.compare(start, end, types)


def retries(folder: Path) -> list[str]:
    """The in-job retries of an exchange hold after a lost-bond stop (``.molforge_retries``, written by retry.sh)."""
    f = Path(folder) / ".molforge_retries"
    return [ln.strip() for ln in f.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()] \
        if f.exists() else []


def mechanisms(folder: Path) -> list[str]:
    """The exchange reactions a job ran: the ``react <name>`` lines of its input."""
    f = Path(folder) / "in.protocol"
    if not f.exists():
        return []
    return sorted(set(re.findall(r"^\s*react\s+(\S+)", f.read_text(encoding="utf-8", errors="replace"), re.M)))


def atoms_in(folder: Path) -> int | None:
    """The atom count of the job's starting state (``eq.data``, else the data file its input reads), from the data
    file's header; None when there is none."""
    folder = Path(folder)
    cands = [folder / "eq.data"]
    f = folder / "in.protocol"
    if f.exists():
        m = re.search(r"^\s*read_data\s+(\S+)", f.read_text(encoding="utf-8", errors="replace"), re.M)
        if m:
            cands.append(folder / m.group(1))
    for p in cands:
        if p.exists():
            with p.open(encoding="utf-8", errors="replace") as fh:
                for _k, ln in zip(range(40), fh):
                    m = re.match(r"\s*(\d+)\s+atoms\s*$", ln)
                    if m:
                        return int(m.group(1))
    return None
