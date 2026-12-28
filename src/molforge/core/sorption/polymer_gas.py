"""Gas solubility and diffusion in a polymer (ADR-0047, roadmap 7.4 and 7.5).

Two stages per replica polymer box:

1. **MD** (``md_input``): first the polymer alone, NVT at its NPT density as built, writing ``frames.lammpstrj``
   every ``frame_every_ps`` over ``host_ps`` (for S: frames of the polymer with no gas in it; the 2026-12-21 pilot
   took them from the gas run with the gases removed, and 99 % of CH₄'s Boltzmann factor came from the cavities the
   removed gases left). Then the polymer gets a few rigid molecules of each gas
   (TraPPE, ADR-0039 §4) at random places at least ``overlap`` Å from any atom (``maxtry`` tries each; the job stops
   if a gas falls short), the polymer minimised around them with the gases held, then NVT: the polymer by
   Nosé–Hoover, each gas molecule a rigid body (``fix rigid/nvt/small``). ``gas.lammpstrj`` holds the gas atoms'
   unwrapped positions every ``gas_every_ps`` (for D), ``host_com.txt`` the polymer's centre of mass at the same steps
   (the MSD is taken relative to it: the two thermostats need not keep the whole box at rest, and the 2026-12-20
   pilot's gases moved together by ~50 Å in 600 ps). At the low loading (about one gas molecule per 250 polymer atoms in all) the molecules
   hardly meet.
2. **Widom on the frames** (``widom_frames_input``), one run per gas: the polymer of each frame is read back with
   its own pairs excluded and its bonded terms off (both constant in a frame that never moves), and the gas is
   inserted ``insertions`` times and removed again (``fix widom ... full_energy``, the k-space included). Each
   frame is the polymer alone, from the gas-free first part of the MD. A frame's insertion
   average gives exp(−βμ_ex); over the frames, the solubility's Boltzmann factor is

       B = ⟨exp(−βμ_ex)⟩ (NVT: the frames share one volume),

   the gas's density in the polymer over the ideal gas's at the same pressure (Henry's law). As a solubility
   coefficient, cm³(STP) per cm³ of polymer per bar: S = B · (T_STP / T) / P_STP.

Gas–polymer pairs use the polymer's own mixing rule (``pair_modify mix``): Lorentz–Berthelot for GAFF2, as TraPPE's
own convention; a UFF or DREIDING host mixes geometrically, and the result says so.
"""
from __future__ import annotations

import json
import math
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import analysis
from .sorbates import K_TO_KCAL, Sorbate
from .uptake import _counts

T_STP = 273.15
P_STP_BAR = 1.01325
SOLUBILITY_BLOCKS = 10                   # block averages over the Widom frames: S needs twice as many frames
H_MASS = 1.008                           # GAFF/GAFF2 hydrogen: fix shake's 'm' selects bonds to atoms of this mass
STYLE_KEYS = ("bond_style", "angle_style", "dihedral_style", "improper_style", "pair_style", "pair_modify",
              "special_bonds", "kspace_style")
BONDED = ("bond", "angle", "dihedral", "improper")


class PolymerGasError(ValueError):
    pass


@dataclass
class GasMDSettings:
    T: float = 298.0
    timestep: float = 1.0                # fs (the polymer's bonds to H are flexible)
    shake_h: bool = False                # SHAKE on the polymer's bonds to hydrogen (mass 1.008), for 2 fs steps
    host_npt_ps: float = 0.0             # the polymer alone, NPT at 1 atm first, its box then set to the mean
    # volume of the second half: for a T other than the box's own (the Arrhenius runs for D, user 2026-12-22)
    host_settle_ps: float = 50.0         # the polymer alone, NVT, not sampled
    host_ps: float = 1000.0              # the polymer alone, NVT, frames for Widom (no gas cavities in them)
    settle_ps: float = 200.0             # NVT after the insertion, not sampled
    production_ps: float = 20000.0       # NVT sampled (the pilot sets it, ADR-0047 §2)
    gas_every_ps: float = 1.0            # gas positions, for the MSD
    frame_every_ps: float = 50.0         # polymer frames, for Widom (21 over the default host_ps)
    overlap: float = 2.2                 # Å, smallest distance of an inserted gas atom from any atom (at 2.5 Å a
    # natural-rubber melt took 1/10 CO2, 0/10 N2 in 10,000 tries each; at 2.2 Å all 40 molecules in 100,000)
    maxtry: int = 100000                 # random tries per molecule
    molecules: dict = field(default_factory=lambda: {"co2": 10, "ch4": 10, "n2": 10})   # 5 fail the regime
    # check on noise alone in about 1 run of 6 (random-walk test, 2026-12-17); 10 pass with D within ~10 %


@dataclass
class WidomSettings:
    T: float = 298.0
    insertions: int = 1000               # per frame


def host_styles(protocol: Path) -> dict[str, str]:
    """The force-field style lines of the job that made the host (its ``in.protocol`` or any LAMMPS input)."""
    out = {}
    for ln in Path(protocol).read_text(encoding="utf-8", errors="replace").splitlines():
        w = ln.split("#")[0].split(None, 1)
        if len(w) == 2 and w[0] in STYLE_KEYS and w[0] not in out:
            out[w[0]] = w[1].strip()
    missing = [k for k in ("bond_style", "pair_style", "special_bonds") if k not in out]
    if missing:
        raise PolymerGasError(f"{protocol}: no {', '.join(missing)} line")
    if out["bond_style"].split()[0] != "harmonic":
        raise PolymerGasError(f"{protocol}: bond_style {out['bond_style']}; the gas templates' bonds (exclusions "
                              "only) need harmonic")
    return out


def mixing(styles: dict[str, str]) -> str:
    m = re.search(r"\bmix\s+(\w+)", styles.get("pair_modify", ""))
    return m.group(1) if m else "geometric"          # LAMMPS's default for lj/cut


def type_map(c: dict, gases: list[Sorbate]) -> dict[str, dict[str, int]]:
    """The LAMMPS type of every gas site label, after the host's types, gases in the given order."""
    out, t = {}, c["atom"]
    for g in gases:
        out[g.key] = {}
        for lb in dict.fromkeys(s.label for s in g.sites):
            t += 1
            out[g.key][lb] = t
    return out


def gas_template(folder: Path, gas: Sorbate, types: dict[str, int], bond_type: int, suffix: str = "") -> Path:
    """The gas as a LAMMPS molecule file (``gas_<key>.mol``): its types, charges and bonds (which only mark the
    excluded intramolecular pairs: the molecule is rigid)."""
    head = _ascii(f"# {gas.name} ({gas.reference})")
    lines = [head, "", f"{gas.n_sites} atoms"]
    if gas.bonds:
        lines.append(f"{len(gas.bonds)} bonds")
    lines += ["", "Coords", "", *[f"{i + 1} {x:.6f} {y:.6f} {z:.6f}" for i, (x, y, z) in enumerate(gas.coords())],
              "", "Types", "", *[f"{i + 1} {types[s.label]}" for i, s in enumerate(gas.sites)],
              "", "Charges", "", *[f"{i + 1} {s.charge:.6f}" for i, s in enumerate(gas.sites)],
              "", "Masses", "", *[f"{i + 1} {max(s.mass, 0.001):g}" for i, s in enumerate(gas.sites)]]
    if gas.bonds:
        lines += ["", "Bonds", "", *[f"{k + 1} {bond_type} {a + 1} {b + 1}" for k, (a, b) in enumerate(gas.bonds)]]
    p = Path(folder) / f"gas_{gas.key}{suffix}.mol"
    p.write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
    return p


def _ascii(text: str) -> str:
    """A comment for a LAMMPS input, which MolForge writes as ASCII (a source may hold '§' or an en dash)."""
    return (text.replace("\u2013", "-").replace("\u2014", "-").replace("\u00a7", "section ")
            .encode("ascii", "replace").decode())


def _gas_lines(gases: list[Sorbate], tm: dict, bt: int, suffix: str = "") -> list[str]:
    out = []
    for g in gases:
        site = {s.label: s for s in g.sites}
        for lb, t in tm[g.key].items():
            out += [f"mass {t} {max(site[lb].mass, 0.001):g}   # {lb}",
                    f"pair_coeff {t} {t} {site[lb].eps:.8f} {site[lb].sigma:.6f}   # {lb}, {_ascii(g.source)}"]
    if any(g.bonds for g in gases):
        out.append(f"bond_coeff {bt} 0.0 1.0   # the gases' bonds: exclusions only (rigid molecules)")
    out += [f"molecule g_{g.key} gas_{g.key}{suffix}.mol" for g in gases]
    return out


def _read_line(c: dict, n_types: int, bonds: bool) -> str:
    extra = f"extra/atom/types {n_types} extra/special/per/atom 2"
    if bonds:
        extra += " extra/bond/types 1 extra/bond/per/atom 2"
    return f"read_data host.data {extra}"


def _npt_lines(cfg: GasMDSettings) -> list[str]:
    """NPT of the polymer alone at ``cfg.T`` and 1 atm, then every length scaled so the volume is the mean of the
    run's second half (``change_box … remap``): the NVT that follows runs at this temperature's density."""
    n = int(round(cfg.host_npt_ps * 1000.0 / cfg.timestep))
    if n <= 0:
        return []
    every = 100
    rep = max(1, (n // 2) // every)
    return [f"fix hnpt all npt temp {cfg.T:g} {cfg.T:g} 100.0 iso 1.0 1.0 1000.0",
            "variable hvol equal vol",
            f"fix hvavg all ave/time {every} {rep} {n} v_hvol",
            f"run {n}",
            "variable hscale equal (f_hvavg/vol)^(1.0/3.0)",
            'print "MolForge: NPT mean volume $(f_hvavg:%.2f) A^3, box scaled by $(v_hscale:%.6f)"',
            "change_box all x scale ${hscale} y scale ${hscale} z scale ${hscale} remap",
            "unfix hvavg", "unfix hnpt", "reset_timestep 0"]


def md_input(c: dict, gases: list[Sorbate], seed: int, cfg: GasMDSettings, styles: dict[str, str],
             params: str = "host.params") -> str:
    """Stage 1: the polymer alone, NVT, dumping its frames (for Widom); then with ``cfg.molecules`` rigid gas
    molecules of each kind, NVT, dumping the gases' unwrapped positions."""
    tm = type_map(c, gases)
    bt = c["bond"] + 1
    n_types = sum(len(v) for v in tm.values())
    ps = 1000.0 / cfg.timestep
    settle, prod = int(round(cfg.settle_ps * ps)), int(round(cfg.production_ps * ps))
    h_settle, h_prod = int(round(cfg.host_settle_ps * ps)), int(round(cfg.host_ps * ps))
    gev, fev = max(1, int(round(cfg.gas_every_ps * ps))), max(1, int(round(cfg.frame_every_ps * ps)))
    host_types = " ".join(str(t) for t in range(1, c["atom"] + 1))
    lines = [f"# MolForge (ADR-0047): gases in a polymer, NVT at {cfg.T:g} K", "units real", "atom_style full",
             "boundary p p p", *[f"{k} {styles[k]}" for k in STYLE_KEYS if k in styles],
             _read_line(c, n_types, any(g.bonds for g in gases)), f"include {params}",
             *_gas_lines(gases, tm, bt), f"group host type {host_types}",
             # the polymer alone: its frames for Widom hold no cavities left by removed gas molecules
             "neighbor 2.0 bin", "neigh_modify every 1 delay 0 check yes",
             f"velocity all create {cfg.T:g} {seed + 13} dist gaussian mom yes rot yes",
             *([f"fix hshake0 host shake 1.0e-4 20 0 m {H_MASS}"] if cfg.shake_h else []),
             f"timestep {cfg.timestep:g}", "thermo 1000",
             "thermo_style custom step temp press pe vol density", "thermo_modify flush yes",
             *_npt_lines(cfg),
             f"fix hmd all nvt temp {cfg.T:g} {cfg.T:g} 100.0",
             f"run {h_settle}", "reset_timestep 0",
             f"dump df host custom {fev} frames.lammpstrj id x y z", "dump_modify df sort id",
             f"run {h_prod}", "undump df", "unfix hmd", *(["unfix hshake0"] if cfg.shake_h else []),
             "reset_timestep 0"]
    for k, g in enumerate(gases):
        n = int(cfg.molecules.get(g.key, 0))
        if n > 0:
            lines.append(f"create_atoms 0 random {n} {seed + 101 * (k + 1)} NULL mol g_{g.key} {seed + 7 * (k + 1)} "
                         f"overlap {cfg.overlap:g} maxtry {int(cfg.maxtry)}")
    gas_types = " ".join(str(t) for v in tm.values() for t in v.values())
    lines += [f"group gas type {gas_types}",
              *[f"group gas_{g.key} type {' '.join(str(t) for t in tm[g.key].values())}" for g in gases]]
    for g in gases:                      # create_atoms only warns when it falls short: stop the job instead
        want = int(cfg.molecules.get(g.key, 0)) * g.n_sites
        if want > 0:
            lines += [f"variable n_{g.key} equal count(gas_{g.key})",
                      f'if "${{n_{g.key}}} < {want}" then "print \'MolForge: only ${{n_{g.key}}} of {want} '
                      f'{g.key} atoms inserted (overlap {cfg.overlap:g} A, maxtry {int(cfg.maxtry)})\'" "quit 3"']
    lines += ["neighbor 2.0 bin", "neigh_modify every 1 delay 0 check yes exclude molecule/intra gas",
              "fix hold gas setforce 0.0 0.0 0.0",        # the polymer relaxes around the gases; their bonds only
              "minimize 1.0e-4 1.0e-6 1000 10000",         # exclude pairs, so a free gas would come apart
              "unfix hold",
              f"velocity all create {cfg.T:g} {seed} dist gaussian mom yes rot yes",
              *([f"group rigidgas type {' '.join(str(t) for g in gases if g.n_sites > 1 for t in tm[g.key].values())}",
                 "group free subtract all rigidgas"] if any(g.n_sites > 1 for g in gases) else ["group free union all"]),
              *([f"fix hshake host shake 1.0e-4 20 0 m {H_MASS}"] if cfg.shake_h else []),   # before the integrator
              f"fix md free nvt temp {cfg.T:g} {cfg.T:g} 100.0",   # the polymer and any one-site gas
              *([f"fix rg rigidgas rigid/nvt/small molecule temp {cfg.T:g} {cfg.T:g} 100.0"]
                if any(g.n_sites > 1 for g in gases) else []),
              f"timestep {cfg.timestep:g}", "thermo 1000", "thermo_style custom step temp press pe",
              "thermo_modify flush yes",
              f"run {settle}", "reset_timestep 0",
              f"dump dg gas custom {gev} gas.lammpstrj id mol type xu yu zu", "dump_modify dg sort id",
              "compute hcom host com",              # unwrapped: the polymer's drift, taken out of the gases' MSD
              f"fix hcom host ave/time {gev} 1 {gev} c_hcom[1] c_hcom[2] c_hcom[3] file host_com.txt",
              f"run {prod}", "write_data final.data nocoeff"]
    return "\n".join(lines) + "\n"


def frame_steps(path: Path) -> list[int]:
    """The timesteps of a LAMMPS dump's frames."""
    steps, grab = [], False
    with open(path, encoding="ascii", errors="replace") as f:
        for ln in f:
            if grab:
                steps.append(int(ln.split()[0]))
                grab = False
            elif ln.startswith("ITEM: TIMESTEP"):
                grab = True
    return steps


def widom_frames_input(c: dict, gas: Sorbate, steps: list[int], seed: int, cfg: WidomSettings,
                       styles: dict[str, str], pair_lines: list[str], frames: str = "frames.lammpstrj",
                       samples: str = "samples.txt", suffix: str = "") -> str:
    """Stage 2: Widom insertion of ``gas`` into each frame of the polymer, the polymer's own pairs excluded and
    its bonded terms off, ``samples.txt`` one line per frame (step, μ_ex, ⟨ΔU⟩, V)."""
    tm = type_map(c, [gas])
    bt = c["bond"] + 1
    host_types = list(range(1, c["atom"] + 1))
    st = dict(styles)
    lines = [f"# MolForge (ADR-0047): {gas.name} into polymer frames by Widom insertion at {cfg.T:g} K",
             "units real", "atom_style full", "boundary p p p"]
    for k in STYLE_KEYS:
        if k not in st:
            continue
        if k.split("_")[0] in BONDED:
            if k == "bond_style" and gas.bonds:
                lines.append("bond_style harmonic")      # the gas's exclusion bonds; every host bond gets k = 0
            else:
                lines.append(f"{k} zero")
        else:
            lines.append(f"{k} {st[k]}")
    lines.append(_read_line(c, len(tm[gas.key]), bool(gas.bonds)))
    lines += pair_lines
    for kind in BONDED:
        if f"{kind}_style" in st and (c.get(kind) or (kind == "bond" and gas.bonds)):
            lines.append("bond_coeff * 0.0 1.0   # the host's bonds are off in a frame that never moves"
                         if kind == "bond" and gas.bonds else f"{kind}_coeff *")
    lines += _gas_lines([gas], tm, bt, suffix)
    excl = " ".join(f"exclude type {a} {b}" for i, a in enumerate(host_types) for b in host_types[i:])
    lines += ["neighbor 2.0 bin", f"neigh_modify every 1 delay 0 check yes {excl}",
              "thermo_style custom step pe", "thermo 1000000",
              f'print "# step mu_ex(kcal/mol) <exp(-beta dU)> V(A3)" file {samples} screen no']
    # read_dump resets the timestep, which LAMMPS refuses while fix widom exists: one fix per frame, its own seed
    for k, s in enumerate(steps):
        lines += [f"read_dump {frames} {s} x y z box yes",
                  f"fix w all widom 1 {cfg.insertions} 0 {seed + k} {cfg.T:g} mol g_{gas.key} full_energy",
                  "run 1 post no",
                  f'print "{s} $(f_w[1]:%.10g) $(f_w[2]:%.10g) $(vol:%.4f)" append {samples} screen no',
                  "unfix w"]
    return "\n".join(lines) + "\n"


def pair_coeff_lines(params: Path) -> list[str]:
    """The ``pair_coeff`` (and ``mass``) lines of a parameter include: the rest is bonded, off in a frame."""
    return [ln for ln in Path(params).read_text(encoding="utf-8", errors="replace").splitlines()
            if ln.split()[:1] in (["pair_coeff"], ["mass"])]


def prepare_md(folder: Path, data: Path, params: Path, protocol: Path, gases: list[Sorbate], seed: int,
               cfg: GasMDSettings | None = None, host: str = "", replica: int = 1) -> dict:
    """Stage 1's run folder: the host's data and parameters, the gas templates, ``in.gasmd`` and meta.json."""
    cfg = cfg or GasMDSettings()
    bad = [g.name for g in gases if g.needs_cross]
    if bad:
        raise PolymerGasError(f"{', '.join(bad)} has no interactions of its own")
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copy(data, folder / "host.data")
    shutil.copy(params, folder / "host.params")
    styles = host_styles(protocol)
    c = _counts(folder / "host.data")
    if "host_mass" not in c:
        raise PolymerGasError(f"{data}: no atoms read")
    tm = type_map(c, gases)
    for g in gases:
        gas_template(folder, g, tm[g.key], c["bond"] + 1)
    (folder / "in.gasmd").write_text(md_input(c, gases, seed, cfg, styles), encoding="ascii", newline="\n")
    meta = {"kind": "polymer_gas_md", "gases": [g.key for g in gases],
            "gas_sources": {g.key: [g.source, g.reference] for g in gases}, "framework": host or Path(data).stem,
            "T": cfg.T, "seed": seed, "replica": replica, "host_mass": c["host_mass"], "host_atoms": c["host_atoms"],
            "host_source": str(data), "styles": styles, "mixing": mixing(styles), "types": tm,
            "settings": {k: v for k, v in cfg.__dict__.items()}}
    (folder / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def prepare_widom(folder: Path, md: Path, gas: Sorbate, seed: int, cfg: WidomSettings | None = None) -> dict:
    """Stage 2's run folder for ``gas``, from a finished stage-1 folder ``md`` (its frames are read in place by a
    relative path, so both folders travel together)."""
    cfg = cfg or WidomSettings()
    md, folder = Path(md), Path(folder)
    mmeta = json.loads((md / "meta.json").read_text(encoding="utf-8"))
    if not (md / "frames.lammpstrj").exists():
        raise PolymerGasError(f"{md}: no frames.lammpstrj (stage 1 has not run)")
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copy(md / "host.data", folder / "host.data")
    c = _counts(folder / "host.data")
    tm = type_map(c, [gas])
    gas_template(folder, gas, tm[gas.key], c["bond"] + 1)
    steps = frame_steps(md / "frames.lammpstrj")
    rel = Path("..") / md.name / "frames.lammpstrj" if md.parent == folder.parent else (md / "frames.lammpstrj")
    text = widom_frames_input(c, gas, steps, seed, cfg, mmeta["styles"], pair_coeff_lines(md / "host.params"),
                              frames=rel.as_posix())
    (folder / "in.widom").write_text(text, encoding="ascii", newline="\n")
    meta = {"kind": "polymer_widom", "sorbate": gas.key, "sorbate_name": gas.name, "sorbate_source": gas.source,
            "sorbate_reference": gas.reference, "framework": mmeta.get("framework"), "T": cfg.T, "seed": seed,
            "replica": mmeta.get("replica", 1), "md": md.name, "frames": len(steps), "mixing": mmeta.get("mixing"),
            "settings": dict(cfg.__dict__)}
    (folder / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def md_frame_steps(cfg: GasMDSettings) -> list[int]:
    """The steps ``frames.lammpstrj`` will hold: the dump writes at the start of the polymer-alone NVT and every
    interval."""
    ps = 1000.0 / cfg.timestep
    prod, fev = int(round(cfg.host_ps * ps)), max(1, int(round(cfg.frame_every_ps * ps)))
    return list(range(0, prod + 1, fev))


def widom_parts(gas: str, chunks: int) -> list[str]:
    """The suffixes of a gas's Widom runs: ``<gas>`` alone, or ``<gas>_1`` … ``<gas>_<chunks>`` when its frames are
    split over several cores."""
    return [gas] if chunks <= 1 else [f"{gas}_{k + 1}" for k in range(chunks)]


def add_widom(md: Path, gases: list[Sorbate], seed: int, cfg: WidomSettings | None = None,
              chunks: int = 1) -> list[str]:
    """Widom inputs for each gas inside a prepared stage-1 folder (``in.widom_<gas>``, run after the MD in the
    same folder, each writing ``samples_<gas>.txt``): the frame steps come from the MD's own settings. With
    ``chunks`` > 1 each gas's frames are split into that many consecutive parts (``in.widom_<gas>_<k>``,
    ``samples_<gas>_<k>.txt``), one core each, so the job's cores are not idle while Widom runs."""
    cfg = cfg or WidomSettings()
    md = Path(md)
    meta = json.loads((md / "meta.json").read_text(encoding="utf-8"))
    mcfg = GasMDSettings(**{k: v for k, v in meta["settings"].items() if k in GasMDSettings.__dataclass_fields__})
    steps = md_frame_steps(mcfg)
    c = _counts(md / "host.data")
    pairs = pair_coeff_lines(md / "host.params")
    names = []
    for k, g in enumerate(gases):
        gas_template(md, g, type_map(c, [g])[g.key], c["bond"] + 1, suffix="_w")
        parts = widom_parts(g.key, chunks)
        for j, (part, sub) in enumerate(zip(parts, np.array_split(np.asarray(steps), len(parts)))):
            text = widom_frames_input(c, g, [int(x) for x in sub], seed + 1000 * k + 100003 * j, cfg,
                                      meta["styles"], pairs, samples=f"samples_{part}.txt", suffix="_w")
            (md / f"in.widom_{part}").write_text(text, encoding="ascii", newline="\n")
        names.append(g.key)
    meta.update(widom={"gases": names, "insertions": cfg.insertions, "frames": len(steps), "seed": seed,
                       "chunks": max(1, chunks)})
    (md / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return names


def solubility_from(B: float, T: float) -> float:
    """S in cm³(STP) cm⁻³ bar⁻¹ from the Boltzmann factor B (gas density in the polymer over the ideal gas's)."""
    return B * (T_STP / T) / P_STP_BAR


WIDOM_ROUTES = ("local", "cluster")
LOCAL_INSERTIONS = 1_000_000


def _samples(folder: Path, gas: str | None, route: str = "cluster") -> np.ndarray:
    """A Widom run's samples, the parts of a split run joined in frame order; ``route`` "local" reads MolForge's
    own Widom on the returned frames (``samples_np_<gas>.txt``, ``widom_np``)."""
    if not gas:
        return analysis.read_table(folder / "samples.txt")
    if route == "local":
        return analysis.read_table(folder / f"samples_np_{gas}.txt")
    one = folder / f"samples_{gas}.txt"
    if one.exists():
        return analysis.read_table(one)
    parts = sorted(folder.glob(f"samples_{gas}_[0-9]*.txt"))
    if not parts:
        raise PolymerGasError(f"{folder}: no Widom samples for {gas}")
    tabs = [t for t in (analysis.read_table(p) for p in parts) if t.ndim == 2 and len(t)]
    if not tabs:
        return np.empty((0, 4))
    s = np.vstack(tabs)
    return s[np.argsort(s[:, 0], kind="stable")]


def has_samples(folder: Path, gas: str, route: str = "cluster") -> bool:
    if route == "local":
        return (folder / f"samples_np_{gas}.txt").exists()
    return (folder / f"samples_{gas}.txt").exists() or any(folder.glob(f"samples_{gas}_[0-9]*.txt"))


def solubility(folder: Path, blocks: int = SOLUBILITY_BLOCKS, gas: str | None = None, route: str = "cluster") -> dict:
    """One Widom run's solubility: B over the frames with its block SE, S, μ_ex, and whether the first and second
    halves of the frames agree within twice their combined SE."""
    folder = Path(folder)
    meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
    if gas:                                              # a stage-1 folder with in-place Widom runs
        meta = {**meta, "sorbate": gas}
    s = _samples(folder, gas, route)
    if s.ndim != 2 or len(s) < 2 * blocks:
        raise PolymerGasError(f"{folder}: too few Widom frames ({0 if s.ndim != 2 else len(s)}; need {2 * blocks})")
    T = meta["T"]
    kT = K_TO_KCAL * T
    w = analysis.widom_weights(s[:, 1], s[:, 2], T)
    B = float(w.mean())
    nb = max(2, min(blocks, len(w) // 2))
    m = [b.mean() for b in np.array_split(w, nb)]
    B_se = float(np.std(m, ddof=1) / math.sqrt(nb))
    half = len(w) // 2
    a, b = w[:half], w[half:]
    se2 = math.hypot(np.std(a, ddof=1) / math.sqrt(len(a)), np.std(b, ddof=1) / math.sqrt(len(b)))
    return {"run": folder.name, "sorbate": meta["sorbate"], "framework": meta.get("framework"), "T": T,
            "replica": meta.get("replica", 1), "frames": int(len(w)), "B": B, "B_se": B_se,
            "S": solubility_from(B, T), "S_se": solubility_from(B_se, T),
            "mu_ex_kcal": -kT * math.log(B) if B > 0 else float("inf"),
            "mu_ex_se": kT * B_se / B if B > 0 else float("nan"),
            "halves": {"first": float(a.mean()), "second": float(b.mean()),
                       "agree": bool(abs(a.mean() - b.mean()) <= 2 * se2)},
            "mixing": meta.get("mixing"), "volume_A3": float(np.mean(s[:, 3])), "widom": route}


# --- diffusion (ADR-0047 §2) -------------------------------------------------------------------------------------

def read_gas_dump(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``gas.lammpstrj`` (id mol type xu yu zu, sorted by id): the steps, and per atom its molecule and type, and
    the positions (frames, atoms, 3)."""
    steps, frames, mol, typ = [], [], None, None
    with open(path, encoding="ascii", errors="replace") as f:
        lines = iter(f)
        for ln in lines:
            if not ln.startswith("ITEM: TIMESTEP"):
                continue
            steps.append(int(next(lines)))
            next(lines)
            n = int(next(lines))
            for _ in range(5):          # BOX BOUNDS, its three lines, the ATOMS header
                next(lines)
            rows = np.array([next(lines).split() for _ in range(n)], float)
            if mol is None:
                mol, typ = rows[:, 1].astype(int), rows[:, 2].astype(int)
            frames.append(rows[:, 3:6])
    if not frames:
        raise PolymerGasError(f"{path}: no frames")
    return np.array(steps), mol, typ, np.array(frames)


def regime(t: np.ndarray, msd: np.ndarray, tol: float = 0.1, upper_fraction: float = 0.3, min_msd: float = 50.0,
           span: float = 10.0) -> dict:
    """The diffusive regime of a few molecules' MSD (ADR-0047 §2): the earliest window [τ, span·τ] (lags up to
    ``upper_fraction`` of the run, where the MSD still averages over many time origins) whose least-squares log–log
    slope n is within ``tol`` of 1, with the MSD at τ at least ``min_msd`` Å². Returns the window, n and whether
    it was found; otherwise the window ending at the longest usable lag, with its n."""
    hi_max = max(2, int(upper_fraction * (len(t) - 1)))
    def fit(lo: int, hi: int) -> float:
        k = np.unique(np.geomspace(lo, hi, 20).astype(int))
        k = k[msd[k] > 0]
        return float(np.polyfit(np.log(t[k]), np.log(msd[k]), 1)[0]) if len(k) >= 3 else float("nan")
    lo = 1
    while lo * span <= hi_max:
        hi = int(round(lo * span))
        n = fit(lo, hi)
        if msd[lo] >= min_msd and abs(n - 1.0) <= tol:
            return {"lo": lo, "hi": hi, "n": n, "found": True}
        lo += max(1, lo // 20)
    lo = max(1, int(hi_max / span))
    return {"lo": lo, "hi": hi_max, "n": fit(lo, hi_max), "found": False}


def host_com(md: Path, steps: np.ndarray) -> np.ndarray | None:
    """The polymer's centre of mass at the gas dump's steps (``host_com.txt``, unwrapped), or None when the run has
    no such file (runs before 2026-12-21). A step missing from the file is an error, not interpolated."""
    p = Path(md) / "host_com.txt"
    if not p.exists():
        return None
    a = np.loadtxt(p, comments="#", ndmin=2)
    at = {int(r[0]): r[1:4] for r in a}
    missing = [int(s) for s in steps if int(s) not in at]
    if missing:
        raise PolymerGasError(f"{p}: no centre of mass at step(s) {missing[:3]} of the gas dump")
    return np.array([at[int(s)] for s in steps])


def diffusion(md: Path, tol: float = 0.1, upper_fraction: float = 0.3, min_msd: float = 50.0,
              span: float = 10.0) -> dict:
    """Per gas: the molecules' centre-of-mass MSD over every time origin, and D (cm²/s) only in the diffusive
    regime (``regime``): a decade of lag time whose log–log slope is within ``tol`` of 1, above ``min_msd`` Å² (the
    polymer's mesh). Otherwise D is None, with the slope and MSD reached and the reason."""
    from ..properties.transport import msd_fft, slope_D
    from .sorbates import sorbate
    md = Path(md)
    meta = json.loads((md / "meta.json").read_text(encoding="utf-8"))
    steps, mol, typ, x = read_gas_dump(md / "gas.lammpstrj")
    ref = host_com(md, steps)
    if ref is not None:
        x = x - ref[:, None, :]
    dt_ps = (steps[1] - steps[0]) * meta["settings"]["timestep"] / 1000.0
    t = np.arange(len(steps)) * dt_ps
    out = {"md": md.name, "replica": meta.get("replica", 1), "T": meta["T"], "frames": int(len(steps)),
           "time_ps": float(t[-1]), "criteria": {"tol": tol, "upper_fraction": upper_fraction, "min_msd_A2": min_msd,
                                                 "span": span},
           "reference": "the polymer's centre of mass" if ref is not None else
           "the box (no host_com.txt: a drift of the whole polymer is not taken out)", "gases": {}}
    for key, types in meta["types"].items():
        g = sorbate(key)
        mass_of = {types[s.label]: max(s.mass, 0.0) for s in g.sites}
        sel = np.isin(typ, list(types.values()))
        if not sel.any():
            continue
        mids = sorted(set(mol[sel]))
        com = []
        for m in mids:
            idx = np.where(sel & (mol == m))[0]
            w = np.array([mass_of[typ[i]] for i in idx])
            com.append((x[:, idx, :] * w[None, :, None]).sum(axis=1) / w.sum())
        msd = msd_fft(np.stack(com, axis=1))
        r = regime(t, msd, tol, upper_fraction, min_msd, span)
        lo, hi = r["lo"], r["hi"]
        D = slope_D(t, msd, lo, hi) * 1e-5 if r["found"] else None        # 1e-9 m²/s -> cm²/s
        D_se = None
        if r["found"] and len(com) > 1:         # the molecules move independently at this loading: their own D's
            each = [slope_D(t, msd_fft(c[:, None, :]), lo, hi) * 1e-5 for c in com]       # spread gives the SE
            D_se = float(np.std(each, ddof=1) / math.sqrt(len(each)))
        why = None
        if not r["found"]:
            why = (f"MSD below {min_msd:g} A^2 (reached {msd[hi]:.1f} A^2 at {t[hi]:g} ps)" if msd[hi] < min_msd
                   else f"no decade with a log-log slope within {tol:g} of 1 (n = {r['n']:.2f} at the longest lags)")
        top = max(2, int(upper_fraction * (len(t) - 1)))
        pick = np.unique(np.geomspace(1, top, 60).astype(int))        # log-spaced, for the log-log plot
        out["gases"][key] = {"molecules": len(mids), "D_cm2_s": D, "D_se_molecules": D_se,
                             "determined": bool(r["found"]),
                             "fit_ps": [float(t[lo]), float(t[hi])], "n": r["n"], "msd_end_A2": float(msd[hi]),
                             "why_not": why,
                             "curve": {"t_ps": [float(v) for v in t[pick]], "msd_A2": [float(v) for v in msd[pick]]}}
    (md / "diffusion.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def arrhenius(points: list[tuple[float, float, float | None]], T0: float) -> dict:
    """D at ``T0`` extrapolated from D measured at other temperatures (user 2026-12-22: the model rubber is not yet
    diffusive at 298 K within 3 ns): the weighted least-squares line ln D = ln A − E_a/(R T), each point
    (T, D, SE of D) weighted by 1/σ²(ln D) = (D/SE)², and the SE of ln D(T0) from the fit's covariance. With two
    points the line passes through both and the SE is propagated exactly; nothing checks that the dependence
    is Arrhenius, which is stated with the result."""
    pts = [(T, D, se) for T, D, se in points if D and D > 0]
    if len(pts) < 2:
        raise PolymerGasError(f"Arrhenius needs D at two temperatures or more ({len(pts)} given)")
    if len({T for T, _, _ in pts}) < len(pts):
        raise PolymerGasError("one D per temperature")
    x = np.array([1.0 / T for T, _, _ in pts])
    y = np.log([D for _, D, _ in pts])
    if all(se for _, _, se in pts):
        s = np.array([se / D for _, D, se in pts])
    else:
        s = None
    A = np.vstack([np.ones_like(x), x]).T
    W = np.diag(1 / s ** 2) if s is not None else np.eye(len(x))
    cov = np.linalg.inv(A.T @ W @ A)
    a, b = cov @ A.T @ W @ y
    v = np.array([1.0, 1.0 / T0])
    lnD = float(v @ [a, b])
    se_ln = float(math.sqrt(v @ cov @ v)) if s is not None else None
    if s is None and len(pts) > 2:              # unweighted: the residual variance gives the scale
        r = y - A @ [a, b]
        se_ln = float(math.sqrt(v @ (cov * (r @ r) / (len(pts) - 2)) @ v))
    D0 = math.exp(lnD)
    R = 8.314462618e-3                           # kJ/(mol K)
    Ea = -b * R
    Ea_se = math.sqrt(cov[1, 1]) * R if s is not None else None
    return {"T0": T0, "D_cm2_s": D0, "D_se": D0 * se_ln if se_ln is not None else None,
            "Ea_kJ_mol": float(Ea), "Ea_se": Ea_se, "points": [{"T": T, "D_cm2_s": D, "D_se": se} for T, D, se in pts],
            "label": f"extrapolated from {', '.join(f'{T:g}' for T, _, _ in pts)} K by Arrhenius (assumed, not tested"
                     + (")" if len(pts) < 3 else f"; {len(pts)} points)")}


def permeability(S: float, S_se: float, D: float | None, D_se: float | None) -> dict:
    """P = S·D in Barrer (1e-10 cm³(STP) cm cm⁻² s⁻¹ cmHg⁻¹), S in cm³(STP) cm⁻³ bar⁻¹ and D in cm²/s, SEs
    combined; None without a D. 1 bar = 75.006 cmHg."""
    if D is None:
        return {"P_barrer": None, "P_se": None}
    P = S * D / 75.00616827 / 1e-10
    rel = math.hypot(S_se / S if S else 0.0, (D_se or 0.0) / D if D else 0.0)
    return {"P_barrer": P, "P_se": P * rel}


# --- the bundle and its analysis ---------------------------------------------------------------------------------

def run_command(gases: list[str], chunks: int = 1, widom: bool = True):
    """The shell line of one replica's run in a bundle job: the MD on all its cores, then (``widom``) every gas's
    LAMMPS Widom runs (``chunks`` per gas) on one core each, side by side; ``.exit`` gets the MD's status, or 1 if a
    Widom run failed. Without ``widom`` the frames come home and MolForge's own Widom runs at import."""
    parts = [p for g in gases for p in widom_parts(g, chunks)]

    def line(profile, res, name, cores):
        from .bundle import serial_command
        md = f"{serial_command(profile, res, 'in.gasmd', cores)} > lammps.out 2>&1"
        if not widom:
            return f"{md}; echo $? > .exit"
        ws = " ".join(f"({serial_command(profile, res, f'in.widom_{g}', 1, f'log_widom_{g}.lammps')}"
                      f" > widom_{g}.out 2>&1; echo $? > .exit_widom_{g}) &" for g in parts)
        check = " ".join(f"[ \"$(cat .exit_widom_{g})\" = 0 ] &&" for g in parts)
        return f"{md}; s=$?; if [ $s = 0 ]; then {ws} wait; {check} s=0 || s=1; fi; echo $s > .exit"
    return line


def hours_per_run(ms_per_step: float, ms_per_insertion: float, cfg: GasMDSettings, wcfg: WidomSettings,
                  n_gases: int, chunks: int = 1) -> float:
    """Projected wall hours of one replica: its MD (settling and production at ``ms_per_step`` on the run's cores)
    then the Widom runs side by side (each gas's ``frames × insertions`` at ``ms_per_insertion`` on one core,
    split into ``chunks`` parts)."""
    ps = 1000.0 / cfg.timestep
    md = ms_per_step * (cfg.host_npt_ps + cfg.host_settle_ps + cfg.host_ps + cfg.settle_ps + cfg.production_ps) * ps / 3.6e6
    if not ms_per_insertion:
        return md
    widom = ms_per_insertion * math.ceil(len(md_frame_steps(cfg)) / max(1, chunks)) * wcfg.insertions / 3.6e6
    return md + widom


def analyse(src: Path, selectivities: tuple[tuple[str, str], ...] = (("co2", "ch4"), ("co2", "n2"), ("o2", "n2"),
                                                                       ("ch4", "n2")),
            widom: str = "local", insertions: int = LOCAL_INSERTIONS, progress=None, compute: bool = True) -> dict:
    """A returned gas-transport bundle: per replica the gases' S (Widom on its frames) and D (MSD, regime-checked);
    per gas the mean over the replicas with the SE between them, P = S·D when every replica's D is determined, and
    the selectivities P_A/P_B. Written to ``gas_transport_results.json`` in ``src``.

    ``widom`` "local" (the default since 2026-12-22) computes S with MolForge's own Widom (``widom_np``) on the
    returned polymer frames, ``insertions`` per frame, unless a run already has those samples; "cluster" reads
    the LAMMPS ``fix widom`` samples the job wrote. ``compute`` False only reads samples already there (the
    Property panel: a million insertions per frame take minutes, which ``gas-transport-import`` spends once)."""
    if widom not in WIDOM_ROUTES:
        raise PolymerGasError(f"widom must be one of {', '.join(WIDOM_ROUTES)}, not {widom!r}")
    src = Path(src)
    runs, failed = [], {}
    for d in sorted((src / "runs").iterdir()):
        if not (d / "meta.json").exists():
            continue
        try:
            meta = json.loads((d / "meta.json").read_text(encoding="utf-8"))
            dif = diffusion(d)
            sol, s_why = {}, {}
            for g in meta.get("widom", {}).get("gases", []):
                if (compute and widom == "local" and not has_samples(d, g, "local")
                        and (d / "frames.lammpstrj").exists()):
                    from . import widom_np
                    try:
                        widom_np.run_folder(d, g, insertions=insertions, progress=progress)
                    except widom_np.WidomNPError as e:
                        s_why[g] = str(e)
                if has_samples(d, g, widom):
                    try:
                        sol[g] = solubility(d, gas=g, route=widom)
                    except PolymerGasError as e:      # e.g. a pilot's few frames: D still counts
                        s_why[g] = str(e).split(": ", 1)[-1]
            runs.append({"run": d.name, "replica": meta.get("replica"), "T": meta["T"], "diffusion": dif["gases"],
                         "solubility": sol, "solubility_not_determined": s_why, "time_ps": dif["time_ps"], "mixing": meta.get("mixing")})
        except (PolymerGasError, OSError, ValueError, IndexError, KeyError) as e:
            failed[d.name] = str(e)
    if not runs:
        raise PolymerGasError(f"{src}: no run could be read ({len(failed)} failed: "
                              + "; ".join(f"{k}: {v}" for k, v in failed.items()) + ")")

    def mean_se(v):
        v = [x for x in v if x is not None]
        if not v:
            return None, None
        return float(np.mean(v)), float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else None
    gases = sorted({g for r in runs for g in r["diffusion"]} | {g for r in runs for g in r["solubility"]}
                   | {g for r in runs for g in r["solubility_not_determined"]})
    per = {}
    for g in gases:
        S, S_se = mean_se([r["solubility"].get(g, {}).get("S") for r in runs])
        Ds = [r["diffusion"].get(g, {}).get("D_cm2_s") for r in runs]
        all_D = all(x is not None for x in Ds) and len(Ds) == len(runs)
        D, D_se = mean_se(Ds) if all_D else (None, None)
        row = {"replicas": len(runs), "S": S, "S_se": S_se, "D_cm2_s": D, "D_se": D_se,
               "D_determined": f"{sum(x is not None for x in Ds)} of {len(runs)}",
               "n": [r["diffusion"].get(g, {}).get("n") for r in runs],
               "msd_end_A2": [r["diffusion"].get(g, {}).get("msd_end_A2") for r in runs],
               "why_not": sorted({r["diffusion"][g]["why_not"] for r in runs
                                  if g in r["diffusion"] and r["diffusion"][g]["why_not"]}),
               "S_why_not": sorted({r["solubility_not_determined"][g] for r in runs
                                    if g in r["solubility_not_determined"]})}
        row.update(permeability(S, S_se or 0.0, D, D_se) if S is not None else {"P_barrer": None, "P_se": None})
        per[g] = row
    sel = {}
    for a, b in selectivities:
        if a in per and b in per and per[a]["P_barrer"] and per[b]["P_barrer"]:
            pa, pb = per[a], per[b]
            v = pa["P_barrer"] / pb["P_barrer"]
            sel[f"{a}/{b}"] = {"value": v, "se": v * math.hypot(pa["P_se"] / pa["P_barrer"], pb["P_se"] / pb["P_barrer"])}
    out = {"T": runs[0]["T"], "mixing": runs[0]["mixing"], "widom": widom, "runs": runs, "failed": failed, "gases": per,
           "selectivity": sel}
    (src / "gas_transport_results.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out
