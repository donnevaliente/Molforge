"""Running sorption (ADR-0039 §5): every run is first prepared in its own folder (LAMMPS input, data files and a
``meta.json`` that says how to read it), then either run here or bundled for the cluster
(``sorption.bundle``). Local runs and returned bundles are read by the same ``bundle.interpret``.

``Host`` is a rigid framework with its model. ``gcmc_point`` runs one pressure, ``isotherm`` several, ``henry`` and
``void_fraction`` a Widom insertion into the empty host.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..build.crystal import Crystal
from . import analysis, eos
from .framework import FrameworkModel, System, write_system
from .inputs import MCSettings, gcmc_input, widom_input
from .sorbates import Sorbate


class SorptionRunError(RuntimeError):
    pass


@dataclass
class Host:
    crystal: Crystal                  # the simulation cell (already a supercell if one is needed)
    model: FrameworkModel
    cells: int = 1                    # unit cells in ``crystal``
    pair_overrides: dict | None = None


def system(host: Host, sorbate: Sorbate, folder: Path) -> System:
    return write_system(folder, host.crystal, host.model, sorbate, cells=host.cells,
                        pair_overrides=host.pair_overrides)


def _meta(folder: Path, s: System, host: Host, sorbate: Sorbate, **kw) -> dict:
    meta = {"sorbate": sorbate.key, "sorbate_source": sorbate.source, "sorbate_checked": sorbate.checked,
            "framework": host.model.name, "framework_source": host.model.source,
            "framework_checked": host.model.checked, "crystal": host.crystal.name, "volume_A3": s.volume, "framework_mass": s.framework_mass,
            "framework_density": s.framework_density, "cells": s.cells, "cutoff": s.cutoff, "tail": s.tail,
            "charged": s.charged, **kw}
    (Path(folder) / "meta.json").write_text(json.dumps(meta, indent=1, default=float), encoding="utf-8")
    return meta


def kspace_probe(host: Host, sorbate: Sorbate, folder: Path, cfg: MCSettings) -> tuple[MCSettings, dict]:
    """Fix the k-space parameters for the production run, and measure a charged molecule's own k-space error ε
    (ADR-0039 as built, 2026-12-11 and 2026-12-12).

    LAMMPS sizes the k-space (g_ewald and the PPPM mesh, or Ewald's k_max) for the empty host here, and the production
    input fixes them with ``kspace_modify``. Left to itself LAMMPS sizes it again at every ``run``'s setup from the
    charges present then, so a run in checkpoint chunks switched between two PPPM sizes as molecules came and went;
    with the framework's own pairs excluded from the real-space sum, each size put the framework's energy at a
    different constant (1805.3 kcal/mol apart in the 2026-12-11 CO₂/silicalite runs: the moves were unaffected, the
    q_st fluctuation formula was not).

    Ewald and PPPM treat the excluded pairs inside a molecule only as accurately as the reciprocal sum allows. With the
    parameters fixed, a lone molecule in the same cell with no other charges gives ε (its true energy is zero). For
    TraPPE CO₂ in silicalite with PPPM 1e-5 it is 3e-5 kcal/mol. ε is recorded, and above 0.01 kcal/mol (1.6 % of kT
    at 300 K) a warning says to tighten the k-space accuracy. Returns the fixed settings and the record; a system
    with no charges at all is returned unchanged."""
    import dataclasses
    import re
    import shutil

    from ..engine import lammps
    from .inputs import _setup
    host_charged = any(abs(v[2]) > 0 for v in host.model.sites.values())
    if not (host_charged or sorbate.charged):
        return cfg, {}
    probe = Path(folder) / "kspace_probe"

    one = Crystal(host.crystal.name, np.asarray(host.crystal.z)[:1], np.zeros((1, 3)), host.crystal.cell)

    def run0(sub: str, model: FrameworkModel, pre: list, c: MCSettings, crystal: Crystal = host.crystal
             ) -> tuple[float, str]:
        d = probe / sub
        s_ = write_system(d, crystal, model, sorbate, cells=host.cells, preplaced=pre,
                          pair_overrides=host.pair_overrides)
        lines = _setup(s_, c) + ["thermo_style custom step pe", "thermo_modify format float %.12f", "run 0"]
        (d / "in.probe").write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
        res = lammps.run(d, "in.probe", accel="cpu", threads=1)
        log = (d / "log.lammps").read_text(encoding="utf-8", errors="replace")
        if res.returncode != 0:
            raise SorptionRunError(f"the k-space probe failed in {d}:\n" + "\n".join(log.splitlines()[-12:]))
        return float(log.split("Step")[-1].split("\n")[1].split()[1]), log

    _, log = run0("host", host.model, [], cfg)
    g = re.search(r"G vector \(1/distance\) = ([0-9.eE+-]+)", log)
    grid = re.search(r"grid = (\d+) (\d+) (\d+)", log)
    order = re.search(r"stencil order = (\d+)", log)
    kmax = re.search(r"kxmax kymax kzmax\s*=\s*(\d+) (\d+) (\d+)", log)
    if not g or not (grid or kmax):
        raise SorptionRunError(f"could not read the k-space parameters from {probe / 'host' / 'log.lammps'}")
    spec = (f"gewald {g.group(1)} mesh {' '.join(grid.groups())} order {order.group(1) if order else 5}" if grid
            else f"gewald {g.group(1)} kmax/ewald {' '.join(kmax.groups())}")
    style = cfg.kspace if cfg.kspace != "auto" else ("pppm" if grid else "ewald")
    fixed = dataclasses.replace(cfg, kspace=style, kspace_modify=spec)
    if not (sorbate.is_molecule and sorbate.charged):
        shutil.rmtree(probe, ignore_errors=True)
        return fixed, {"kspace_probe": spec}
    bare = dataclasses.replace(host.model, sites={el: (0.0, 1.0, 0.0) for el in host.model.sites}, cross={})
    xyz = sorbate.coords() - sorbate.coords().mean(axis=0)
    centre = np.diag(np.asarray(host.crystal.cell, float)) / 2 if np.allclose(
        np.asarray(host.crystal.cell) - np.diag(np.diag(host.crystal.cell)), 0) else \
        np.asarray(host.crystal.cell, float).sum(axis=0) / 2
    eps = []
    for k, rot in enumerate((np.eye(3), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]]),
                             np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]]))):
        e, _ = run0(f"lone{k}", bare, [xyz @ rot.T + centre], fixed, one)     # one inert atom, at the origin
        eps.append(e)
    shutil.rmtree(probe, ignore_errors=True)
    if not np.all(np.isfinite(eps)):
        raise SorptionRunError(f"the k-space probe gave {eps} for a lone {sorbate.name}")
    info = {"kspace_probe": spec, "kspace_self_kcal": float(np.mean(eps)),
            "kspace_self_spread_kcal": float(np.ptp(eps))}
    if abs(info["kspace_self_kcal"]) > 0.01:
        info["kspace_warning"] = (f"each {sorbate.name} carries a k-space self-error of "
                                  f"{info['kspace_self_kcal']:+.3f} kcal/mol: tighten the k-space accuracy")
    return fixed, info


def prepare_gcmc(host: Host, sorbate: Sorbate, T: float, P_bar: float, folder: Path, seed: int = 12345,
                 cfg: MCSettings | None = None, phi: float | None = None, pore_volume_A3: float | None = None,
                 gas: str | None = None, replica: int = 1) -> dict:
    """``phi`` defaults to Peng–Robinson for library gases (``gas`` = its key)."""
    folder = Path(folder)
    s = system(host, sorbate, folder)
    gas = gas if gas is not None else (sorbate.key if sorbate.key in eos.CRITICAL else None)
    if phi is None:
        if gas is None:
            raise SorptionRunError(f"no equation of state for {sorbate.key}: give the fugacity coefficient")
        phi = eos.fugacity_coefficient(gas, T, P_bar)
    q1 = sorbate.sites[0].charge if not sorbate.is_molecule else 0.0
    cfg = cfg or MCSettings()
    cfg, ks = kspace_probe(host, sorbate, folder, cfg)
    (folder / "in.gcmc").write_text(gcmc_input(s, T, P_bar, phi, seed, sorbate.n_sites, cfg, q1),
                                    encoding="ascii", newline="\n")
    return _meta(folder, s, host, sorbate, kind="gcmc", T=T, P_bar=P_bar, phi=phi, gas=gas, seed=seed,
                 replica=replica, pore_volume_A3=pore_volume_A3, steps=cfg.steps, exchanges=cfg.exchanges,
                 moves=cfg.moves, sample=cfg.sample, **ks)


def prepare_widom(host: Host, sorbate: Sorbate, T: float, folder: Path, kind: str = "henry", seed: int = 4242,
                  insertions: int = 1000, steps: int = 200, cfg: MCSettings | None = None) -> dict:
    folder = Path(folder)
    s = system(host, sorbate, folder)
    q1 = sorbate.sites[0].charge if not sorbate.is_molecule else 0.0
    cfg = cfg or MCSettings()
    cfg, ks = kspace_probe(host, sorbate, folder, cfg)
    (folder / "in.widom").write_text(widom_input(s, T, seed, insertions, steps, cfg, q1), encoding="ascii",
                                     newline="\n")
    return _meta(folder, s, host, sorbate, kind=kind, T=T, seed=seed, insertions=insertions, steps=steps, **ks)


def execute(folder: Path) -> float:
    """Run a prepared folder here (one core); returns the wall time in seconds."""
    from ..engine import lammps
    folder = Path(folder)
    name = "in.gcmc" if (folder / "in.gcmc").exists() else ("in.fep" if (folder / "in.fep").exists() else "in.widom")
    t0 = time.time()
    res = lammps.run(folder, name, accel="cpu", threads=1)
    if res.returncode != 0 or res.errors:
        tail = (folder / "log.lammps").read_text(encoding="utf-8", errors="replace").splitlines()[-15:] \
            if (folder / "log.lammps").exists() else []
        raise SorptionRunError(f"LAMMPS failed in {folder}: {'; '.join(res.errors) or 'see log.lammps'}\n"
                               + "\n".join(tail))
    (folder / ".exit").write_text("0\n")
    return time.time() - t0


def finish(folder: Path) -> dict:
    from .bundle import interpret
    folder = Path(folder)
    meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
    res = interpret(folder, meta)
    (folder / "result.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return res


def gcmc_point(host: Host, sorbate: Sorbate, T: float, P_bar: float, folder: Path, seed: int = 12345,
               cfg: MCSettings | None = None, phi: float | None = None, pore_volume_A3: float | None = None,
               gas: str | None = None) -> dict:
    prepare_gcmc(host, sorbate, T, P_bar, folder, seed, cfg, phi, pore_volume_A3, gas)
    wall = execute(folder)
    res = finish(folder)
    res["wall_s"] = wall
    return res


def isotherm(host: Host, sorbate: Sorbate, T: float, pressures: list[float], folder: Path, seed: int = 12345,
             cfg: MCSettings | None = None, pore_volume_A3: float | None = None) -> list[dict]:
    return [gcmc_point(host, sorbate, T, p, Path(folder) / f"p{k:02d}_{p:g}bar", seed + k, cfg,
                       pore_volume_A3=pore_volume_A3) for k, p in enumerate(pressures)]


def widom(host: Host, sorbate: Sorbate, T: float, folder: Path, seed: int = 4242, insertions: int = 1000,
          steps: int = 200, cfg: MCSettings | None = None) -> tuple[dict, np.ndarray]:
    meta = prepare_widom(host, sorbate, T, folder, "henry", seed, insertions, steps, cfg)
    execute(folder)
    return meta, analysis.read_table(Path(folder) / "samples.txt")[:, 1]


def henry(host: Host, sorbate: Sorbate, T: float, folder: Path, **kw) -> dict:
    prepare_widom(host, sorbate, T, folder, "henry", **kw)
    execute(folder)
    return finish(folder)


def void_fraction(host: Host, helium: Sorbate, folder: Path, T: float = 298.0, **kw) -> dict:
    """The helium void fraction ⟨exp(−βU_He)⟩ and the pore volume it gives (Myers and Monson 2002)."""
    prepare_widom(host, helium, T, folder, "void_fraction", **kw)
    execute(folder)
    res = finish(folder)
    meta = json.loads((Path(folder) / "meta.json").read_text(encoding="utf-8"))
    res["pore_volume_cm3_g"] = res["pore_volume_A3"] * 1e-24 / (meta["framework_mass"] / analysis.AVOGADRO)
    res["helium_checked"] = bool(host.model.checked)     # helium's framework terms come from the model file
    return res


def continue_run(src: Path, dst: Path, steps: int, seed: int) -> dict:
    """A new run folder that carries on from a finished (or stopped) GCMC run: its final.data (else its last
    checkpoint.data) becomes the starting configuration, the input is the same with a new seed and step count, and
    the earlier samples are kept as samples_before.txt, which the analysis puts in front of the new ones (so the
    equilibration start is found over the whole history)."""
    import re
    import shutil
    src, dst = Path(src), Path(dst)
    start = next((src / f for f in ("final.data", "checkpoint.data") if (src / f).exists()), None)
    if start is None:
        raise SorptionRunError(f"{src} has no final.data or checkpoint.data to continue from (runs made before "
                               "2026-12-12 do not write them): run it again instead")
    meta = json.loads((src / "meta.json").read_text(encoding="utf-8"))
    if meta.get("kind", "gcmc") != "gcmc":
        raise SorptionRunError(f"{src}: only GCMC runs are continued")
    dst.mkdir(parents=True, exist_ok=True)
    shutil.copy(start, dst / "system.data")
    for f in ("sorbate.mol",):
        if (src / f).exists():
            shutil.copy(src / f, dst / f)
    before = []
    for f in ("samples_before.txt", "samples.txt"):
        if (src / f).exists():
            before += [" ".join(f"{v:.10g}" for v in row) for row in analysis.read_samples(src / f)]
    (dst / "samples_before.txt").write_text("# step N U(kcal/mol), earlier runs\n" + "\n".join(before) + "\n",
                                            encoding="utf-8")
    text = (src / "in.gcmc").read_text(encoding="ascii")
    text = re.sub(r"(fix mc gas gcmc 1 \d+ \d+ \d+ )\d+", lambda m: m.group(1) + str(int(seed)), text)
    text = re.sub(r"^run \d+", f"run {int(steps)}", text, flags=re.M)
    (dst / "in.gcmc").write_text(text, encoding="ascii", newline="\n")
    meta.update(steps=int(steps), seed=int(seed), continues=str(src), samples_before=len(before),
                started_from=start.name)
    (dst / "meta.json").write_text(json.dumps(meta, indent=1, default=float), encoding="utf-8")
    return meta
