"""The Phase 1 vertical slice as reusable steps (used by both the CLI and the GUI).

SMILES → build → UFF optimise → GAFF2 type + charges → Packmol box → protocol → local LAMMPS →
trajectory + density. Every step writes its readable file into the project folder (ADR-0005).
"""
from __future__ import annotations

import json
import re
from collections.abc import Callable
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from . import session
from .analysis import stats
from .build.optimize import optimize
from .build.packmol import PackResult, PackSpec, pack
from .build.rdkit_bridge import from_smiles, to_molblock
from .engine import lammps as engine
from .ff import charges as ch
from .ff import nonbonded as nb
from .ff.gaff import TypingResult
from .ff.lammps_params import style_block, write_params
from .io.lammps_data import write_data
from .model.elements import SYMBOL
from .model.system import System
from .project import Job, Project
from .protocol.script import Protocol, Settings
from .protocol.stages import RawBlock

Log = Callable[[str], None]


def _say(log: Log | None, msg: str) -> None:
    if log:
        log(msg)


def build_molecule(smiles: str, name: str, ff: str = "uff", steps: int = 1000, log: Log | None = None,
                   on_frame=None) -> System:
    s = from_smiles(smiles, name)
    r = optimize(s, ff, steps=steps, every=20, on_frame=on_frame)
    s.meta["optimisation"] = {"force_field": r.force_field.upper(), "energy": r.energy, "unit": r.unit,
                              "converged": r.converged, "engine": "Open Babel (isolated worker)"}
    _say(log, f"built {name} from {smiles!r}: {s.n_atoms} atoms; {r.force_field.upper()} E = {r.energy:.3f} {r.unit}"
              f" ({'converged' if r.converged else 'not converged'})")
    return s


def molecule_from_file(path: Path, name: str | None = None, charge: int | None = None, add_hydrogens: bool = False,
                       index: int | None = None, log: Log | None = None) -> System:
    """A molecule from a structure file (``io.importers``): everything in the file, or molecule ``index``
    (0-based). Bond orders perceived from geometry need the total charge: without ``charge`` that is an
    error here (the GUI asks instead)."""
    from .io import importers as im
    r = im.read_structure(path, charge=charge, add_hydrogens=add_hydrogens, name=name)
    for n in r.notes:
        _say(log, "import: " + n)
    for p in r.problems:
        _say(log, "import problem: " + p)
    if r.needs_charge:
        raise im.StructureImportError(f"{Path(path).name}: bond orders come from the geometry; give the total "
                                      "charge (--charge)")
    s = r.combined if index is None else r.molecules[index]
    if name:
        s.name = name
    _say(log, f"imported {s.name} from {Path(path).name} ({r.reader}): {s.n_atoms} atoms, {s.meta.get('smiles', '')}")
    return s


def molecule_from_spec(spec: str, name: str | None = None, charge: int | None = None, log: Log | None = None,
                       optimise: bool = True) -> System:
    """A SMILES, the path of a structure file (``--species`` and ``--structure``), ``tip3p`` for rigid
    TIP3P water (``ff/water.py``, already typed and charged), or ``FILE.mfparams.toml#NAME`` for a species of the
    user's published parameter set (``ff/paramfile.py``, ADR-0051; typed and charged by the file)."""
    if spec.strip().lower() == "tip3p":
        from .ff.water import tip3p
        return tip3p("water")
    if "#" in spec and spec.split("#", 1)[0].lower().endswith(".mfparams.toml"):
        from .ff import paramfile
        f, _, sp = spec.partition("#")
        return paramfile.species(f, sp)
    p = Path(spec)
    if p.suffix and p.exists():
        return molecule_from_file(p, name or p.stem, charge, log=log)
    return build_molecule(spec, name or re.sub(r"\W+", "_", spec)[:24] or "molecule", log=log) if optimise else \
        from_smiles(spec, name)


def pack_mixture(species: list[tuple[System, int]], density: float, log: Log | None = None,
                 workdir: Path | None = None, seed: int = 1234) -> PackResult:
    """Several parametrised species in one box (Packmol)."""
    name = "_".join(f"{m.name}{n}" for m, n in species)[:60]
    r = pack([PackSpec(m, n) for m, n in species], density_g_cm3=density, name=name, workdir=workdir, seed=seed)
    _say(log, f"packed {' + '.join(f'{n} × {m.name}' for m, n in species)}: box {r.box_length:.3f} Å, "
              f"ρ = {r.density_g_cm3:.4f} g/cm³, min intermolecular distance {r.min_distance:.2f} Å (PBC)")
    return r


def drop_typing(s: System) -> None:
    """Remove a molecule's force field: its types, charges, parameter tables and the record of where they came from.
    The structure, bonds and name stay."""
    for col in ("gaff_type", "type", "charge"):
        s.atoms.pop(col, None)
    for key in ("charges", "forcefield", "styles", "styles_source", "typing_result", "class2_zeroed_cross_terms",
                "class2_cross_terms_zero_by_design"):
        s.meta.pop(key, None)
    from .model.system import TypeTable
    s.types = {k: TypeTable() for k in s.types}
    for topo in s.topology.values():
        topo["type"] = np.zeros(len(topo["atoms"]), np.int32)


def parametrize(s: System, charge_method: str = ch.DEFAULT_METHOD, allow_analogs: bool = False, version: str = "gaff2",
                log: Log | None = None, workdir: Path | None = None, allow_equivalents: bool = True,
                resp_conformers: int | None = None, resp_hf_window: float | None = None, confirm=None,
                qm_results: Path | None = None, charge_groups: list | None = None,
                resp_weighting: str = "boltzmann", charge_equivalent: list | None = None, resp_mirrors: bool = True,
                non_native_charges: bool = False, fits: list | None = None) -> TypingResult:
    """Type ``s`` with the force-field plugin ``version`` (ADR-0022: "gaff2", "gaff", "oplsaa"), then charge it with a
    method that plugin allows. A force field's own charges (OPLS-AA's atom-type charges, "opls") come with the typing.
    A method the force field was not parametrised with (RESP with OPLS-AA, ADR-0022 §3) needs ``non_native_charges``
    and is labelled as such in the parameter file and the run record. ``fits``: the fits to put in place of the
    GAFF2 analog terms they cover (``ff/torsion_fit.fits_for``: MolForge's built-in fits and the project's own)."""
    from .ff import plugins
    ffp = plugins.get(version)
    native = ffp.charge_methods()
    other = getattr(ffp, "non_native_charge_methods", dict)()
    if charge_method not in native and not (non_native_charges and charge_method in other):
        hint = (f"; {', '.join(other)} only as an explicit non-native option (non_native_charges=True)"
                if other and charge_method in other else "")
        raise plugins.ForceFieldError(f"{ffp.name} does not offer the charge method {charge_method!r} (it offers "
                                      f"{', '.join(native)}{hint})")
    if workdir is not None and Path(workdir).exists() and not Path(workdir).is_dir():
        raise plugins.ForceFieldError(f"the work folder {workdir} is a file, not a folder: give a folder (or a path "
                                      "that does not exist yet)")
    before = s.atoms.get("gaff_type")
    kw = {"charge_method": charge_method} if getattr(ffp, "charges_in_typing", False) else {}   # LigParGen's CM1A
    res = ffp.type(s, allow_analogs=allow_analogs, workdir=workdir, allow_equivalents=allow_equivalents, **kw)
    if not res.ok and before is not None and s.atoms.get("gaff_type") is before:
        # 2026-12-02: OPLS-AA failed on a molecule typed before with PCFF-IFF; the PCFF-IFF types, charges and record
        # stayed, were reported as OPLS-AA's, and the view switched back to PCFF-IFF. They belong to another typing.
        drop_typing(s)
    if not res.ok and "gaff_type" not in s.atoms:     # typing failed outright: the issues say why
        _say(log, f"{ffp.name} could not type {s.name}: " + "; ".join(i.message for i in res.issues)[:400])
        return res
    if charge_method not in native:
        # 2026-12-02: OPLS-AA refused DDM and bisphenol A because its atom-type charges do not sum to an integer, and
        # kept refusing with RESP charges chosen in their place. Those charges are replaced, so the sum is not an error.
        from .ff.gaff import Issue
        res.issues = [Issue("info", i.message.split(":")[0] + f": replaced by {charge_method} charges", i.where)
                      if i.severity == "error" and i.fix and "not native" in i.fix.lower() else i for i in res.issues]
    if charge_method in native and getattr(ffp, "family", "") in ("opls", "class2", "iff"):   # charges with the typing
        _say(log, f"typed {s.name} with {ffp.name}: types {sorted(set(s.atoms['gaff_type']))}; "
                  f"{sum(i.severity == 'error' for i in res.issues)} errors; charges: {s.meta['charges']['method']}; "
                  f"net {s.net_charge():+.6f} e")
        return res
    applied = use_fits(s, res, fits, log) if version == "gaff2" else []   # every fit was made against GAFF2
    _say(log, f"typed {s.name} with {version.upper()}: types {sorted(set(s.atoms['gaff_type']))}; "
              f"{sum(i.severity == 'error' for i in res.issues)} errors, {len(res.equivalent_terms)} equivalent-type "
              f"(penalty 0) and {len(res.analog_terms)} analog (penalty > 0) terms"
              + (f", {len(res.refit_terms)} with penalty > 50 (QM torsion refit recommended)" if res.refit_terms else ""))
    cr = ch.compute(s, charge_method, workdir=workdir, log=log, conformers=resp_conformers,
                    hf_window=resp_hf_window, confirm=confirm, qm_results=qm_results, groups=charge_groups,
                    weighting=resp_weighting, equivalent=charge_equivalent, mirrors=resp_mirrors)
    ch.apply(s, cr, charge_method)
    if charge_method not in native:                # ADR-0022 §3: labelled wherever the charges are recorded
        s.meta["charges"]["method"] = f"{s.meta['charges']['method']} [NOT NATIVE to {ffp.name}: explicit option]"
    _say(log, f"charges: {cr.method}; net {s.net_charge():+.6f} e")
    fits_charge_check(s, res, fits, applied)
    return res


def use_fits(s: System, res: TypingResult, fits: list | None, log: Log | None = None) -> list[str]:
    """Put the project's accepted fits in place of the analog terms they cover (``torsion_fit.apply_accepted_fits``)
    and say which. 2026-12-02: the Force Field view and ``molforge`` never read them, so DGEBA stayed refused for the
    eight epoxide terms Phase 3c fitted and the user accepted."""
    if not fits:
        return []
    from .ff import torsion_fit as tf
    applied = tf.apply_accepted_fits(s, res, fits)
    if applied:
        _say(log, f"{s.name}: {len(applied)} term(s) from accepted fits (MolForge's built-in ones and the project's "
                  f"structures/fits/): {', '.join(applied)}")
    return applied


def fits_charge_check(s: System, res: TypingResult, fits: list | None, applied: list[str]) -> None:
    """A warning when a fit put in place was made with another charge set than the molecule's (``charges.
    fit_charge_check``), as the recipes and parameter files give it."""
    if not applied:
        return
    from .ff.charges import charge_set_of, fit_charge_check
    from .ff.gaff import Issue
    mine = charge_set_of(s.meta.get("charges"))
    said: dict[tuple, list[str]] = {}               # one line per finding, naming every term it applies to
    for f in fits or []:
        what = f"{f.kind} {f.label}"
        if what not in applied:
            continue
        chk = fit_charge_check(f.charges, mine, "{terms}")
        if chk:
            said.setdefault((chk[0], chk[1]), []).append(what)
    for (sev, text), terms in said.items():
        res.issues.append(Issue("warning" if sev == "warning" else "info", text.replace("{terms}", ", ".join(terms))))


def pack_box(mol: System, count: int, density: float, log: Log | None = None, workdir: Path | None = None,
             seed: int = 1234) -> PackResult:
    r = pack([PackSpec(mol, count)], density_g_cm3=density, name=f"{mol.name}_x{count}", workdir=workdir, seed=seed)
    _say(log, f"packed {count} × {mol.name}: box {r.box_length:.3f} Å, ρ = {r.density_g_cm3:.4f} g/cm³, "
              f"min intermolecular distance {r.min_distance:.2f} Å (PBC)")
    return r


def project_protocol_ctx(project: Project) -> dict:
    """The project's box's protocol context (its element order, which a stage's dump line names): without it a stage
    with a trajectory is read as a raw block (as the window reads it on reopen, session.load)."""
    bp = project.path("system", "system.cjson")
    if not bp.exists():
        return {}
    from .io.cjson import read_cjson
    box = read_cjson(bp)
    return protocol_ctx(box) if len(box.types["atom"]) else {}


def protocol_ctx(s: System) -> dict:
    """What a protocol's stages need to know about the box: its dump element names, the barostat coupling, and its
    LAMMPS units and atom style (an ML potential runs in ``metal``/``atomic``: stages convert, ``protocol/stages``)."""
    st = (s.meta or {}).get("styles") or {}
    out = {"type_elements": type_elements(s), "barostat": barostat_for(s), "units": st.get("units", "real"),
           "atom_style": st.get("atom_style", "full"), "kspace": bool(st.get("kspace_style"))}
    if (s.meta or {}).get("rigid_bodies"):        # rigid ions: every stage integrates them apart (ADR-0051 §2)
        out["rigid"] = True
    if ((s.meta or {}).get("forcefield") or {}).get("kind") == "reaxff":   # ReaxFF: its own stages and speed
        out["reaxff"] = True                                                # (ADR-0052)
    if (s.meta or {}).get("crosslink"):            # a cured network: no separable molecules (CED, ADR-0031)
        out["network"] = True
    if (s.meta or {}).get("weld"):                 # a two-slab stack: the weld protocol needs its record (ADR-0025)
        out["weld"] = dict(s.meta["weld"])
    if (s.meta or {}).get("interface"):            # a surface box: the interface protocols need the slab (ADR-0030)
        out["interface"] = {**s.meta["interface"], "silanols": s.meta.get("silanols"),
                            "surface": s.meta.get("surface")}
    return out


def barostat_for(s: System) -> str:
    """``z`` for an interface box (its slab keeps the crystal's in-plane cell) and a weld stack (the two slabs keep the
    in-plane cell they were cured with, ADR-0025); ``aniso`` or ``tri`` for a bulk crystal (ADR-0035: its cell lengths
    and angles are its own); ``iso`` otherwise."""
    meta = s.meta or {}
    if meta.get("interface") or meta.get("weld"):
        return "z"
    if meta.get("crystal") and not meta.get("slab") and s.cell is not None:   # a bulk crystal (ADR-0035)
        return "aniso" if s.cell.is_orthogonal else "tri"
    return "iso"


def type_elements(s: System) -> str:
    """Element symbol per atom type, for ``dump_modify element`` (OVITO/VMD readable dumps)."""
    out = []
    for t in range(len(s.types["atom"])):
        idx = np.flatnonzero(s.atoms["type"] == t)
        if len(idx):
            z = s.atoms["element"][idx[0]]
        else:                                   # a type with no atoms yet (reserved for a reaction's products)
            from .model.elements import element_from_mass
            z = element_from_mass(s.types["atom"][t].mass or 0.0)
        out.append(SYMBOL[int(z)])
    return " ".join(out)


def default_protocol(s: System, data_file: str, params_file: str, T: float = 298.15, P: float = 1.0,
                     nvt_steps: int = 20000, npt_steps: int = 100000, dump_every: int = 1000,
                     thermo_every: int = 500, dispersion: str = "auto", log: Log | None = None) -> Protocol:
    """``dispersion``: "auto" (tail correction for homogeneous bulk, off with a warning otherwise),
    "tail", "cut", "pppm/disp" or "switched" (see ``ff/nonbonded.py``)."""
    for what, v in (("NVT steps", nvt_steps), ("NPT steps", npt_steps), ("the dump interval", dump_every),
                    ("the thermo interval", thermo_every)):      # 0 is valid: no stage, no trajectory, thermo at the ends
        if int(v) < 0:
            raise ValueError(f"{what} is {v}: give 0 or more")
    for what, v in (("the temperature", T), ("the pressure", P)):
        if not np.isfinite(v) or (what == "the temperature" and v <= 0):
            raise ValueError(f"{what} is {v}: give a {'positive ' if 'temp' in what else ''}number")
    choice = nb.choose(s, dispersion)
    for w in choice.warnings:
        _say(log, "WARNING: " + w)
    for n in choice.notes:
        _say(log, n)
    p = Protocol(name=f"{s.name}: minimise -> NVT -> NPT density",
                 settings=Settings(styles=nb.apply_to_styles(style_block(s), choice), data_file=data_file,
                                   params_file=params_file, T_init=T),
                 ctx={**protocol_ctx(s), "nonbonded": choice.as_dict()})
    p.add("minimize", "Energy minimisation")
    p.add("nvt", "NVT warm-up", T_start=T, T_stop=T, steps=nvt_steps, dump_every=0, thermo_every=thermo_every)
    p.add("npt", "NPT density equilibration", T_start=T, T_stop=T, P_start=P, P_stop=P, steps=npt_steps,
          dump_every=dump_every, thermo_every=thermo_every)
    p.blocks.append(RawBlock("# Raw LAMMPS block (kept verbatim by MolForge): final state for later stages\n"
                             "write_data      final.data nocoeff"))
    return p


@dataclass
class ProjectFiles:
    data: Path
    params: Path
    protocol: Path
    molecule: Path


def params_name(box: System, name: str) -> str:
    """The parameter file a protocol includes: ``<name>.params``, or ``<name>.potential.in`` for an ML potential."""
    from .ff.plugins.mlip import is_potential_system
    return f"{name}.potential.in" if is_potential_system(box) else f"{name}.params"


def write_project_files(project: Project, mol: System, box: System, protocol: Protocol,
                        typing: TypingResult | None = None, box_info: dict | None = None) -> ProjectFiles:
    """Write every file of the slice, record the derived files' hashes and the session, and commit."""
    name = mol.name
    molfile = project.path("structures", f"{name}.mol")
    molfile.write_text(to_molblock(mol), encoding="utf-8", newline="\n")
    from .ff.plugins.mlip import is_potential_system, potential_of, write_lammps
    if is_potential_system(box):                        # an ML potential: its include and files, no parameter file
        w = write_lammps(box, potential_of(box), project.path("forcefield"), include_name=params_name(box, name),
                         data_path=project.path("system", f"data.{name}"))
        data, params = w["data"], w["include"]
    else:
        data = write_data(box, project.path("system", f"data.{name}"), "full")
        params = write_params(box, project.path("forcefield", f"{name}.params"))
    proto = project.path("protocol", f"in.{name}")
    proto.write_text(protocol.to_script(), encoding="utf-8", newline="\n")
    session.save(project, mol, box, box_info, typing if typing is not None else session.KEEP)
    session.set_protocol(project, proto)
    session.record_generated(project, [data, params, molfile])
    project.commit(f"{name}: structure, data file, GAFF2 parameters and protocol")
    return ProjectFiles(data, params, proto, molfile)


def run_local(project: Project, files: ProjectFiles, accel: str = "gpu", threads: int = 4, log: Log | None = None,
              on_thermo=None, on_line=None, cancel=None, group_id: str | None = None, replica: int | None = None,
              seed: int | None = None, inputs: dict[str, Path] | None = None
              ) -> tuple[Job, engine.RunResult | None, engine.ValidationResult]:
    """``inputs``: the job's files when they are not just ``files`` (a replica that builds its own network);
    the input script is always ``in.protocol``. Raises ``NoLocalRoute`` before staging for MACE on a build without
    a MACE route."""
    check_local_route(files)
    name = files.protocol.name.split(".", 1)[1]
    inputs = inputs or job_inputs(files)
    job = project.stage_job(name, inputs, group_id=group_id, replica=replica,
                            seed=seed if seed is not None else protocol_seed(files.protocol.read_text(encoding="utf-8")))
    _say(log, f"job {job.id}: inputs staged, input hash {job.input_hash[:12]}")
    from .ff.lammps_params import is_preview_charges
    ptext = files.params.read_text(encoding="utf-8") if files.params.exists() else ""
    if (property_of(files.protocol.read_text(encoding="utf-8")) in stats.PROPERTY_PROTOCOLS
            and is_preview_charges(params_charge_method(ptext))):
        _say(log, "HARD WARNING: Gasteiger (preview) charges. This single run is a preview, not a property result; "
                  "property protocols (replica groups) are refused on these charges.")
        job.update("staged", "preview charges (Gasteiger): not a property result")
    nbp = nb.parse_script((job.dir / "in.protocol").read_text(encoding="utf-8"))
    job.update("staged", "non-bonded settings recorded", provenance={"nonbonded": nbp})
    _say(log, f"non-bonded: {nbp['pair_style']}; mixing {nbp['mixing']}; tail {nbp['tail']}; kspace {nbp['kspace']}")
    v = engine.validate(job.dir, "in.protocol", accel="cpu")
    if not v.ok:
        job.update("failed", "validation failed: " + "; ".join(v.errors))
        _say(log, "validation FAILED: " + "; ".join(v.errors))
        return job, None, v
    _say(log, f"dry run (-skiprun) OK; {len(v.warnings)} warnings")
    job.update("running", f"local {accel}", started=_now(), command=f"lmp -in in.protocol ({accel})")
    r = engine.run(job.dir, "in.protocol", accel=accel, threads=threads, on_thermo=on_thermo, on_line=on_line,
                   cancel=cancel)
    from . import citations  # citations.bib again, now with LAMMPS's own list from the log
    citations.write_job(project, job.dir, f"the MolForge job {job.id} ({name})")
    status = "cancelled" if r.cancelled else ("completed" if r.returncode == 0 and not r.errors else "failed")
    _, dens = r.parser.series("Density")
    summary = {"final_density": float(dens[-1]) if len(dens) else None, "wall_s": round(r.wall_s, 1),
               "perf_ns_day": r.parser.last_perf[0] if r.parser.last_perf else None,
               "tail": nbp["tail"], "pair_style": nbp["pair_style"], "mixing": nbp["mixing"]}
    tp, vp = stats.production_series(r.parser, "Density")
    if status == "completed" and vp is not None and len(vp) >= 4:
        summary["density_stat"] = stats.replica_stat(vp, tp).to_dict()
    job.update(status, "; ".join(r.errors), finished=_now(), results_dir=str(job.dir), summary=summary)
    _say(log, f"run {status} in {r.wall_s:.1f} s; final density {summary['final_density']}")
    return job, r, v


def _now() -> str:
    import datetime
    return datetime.datetime.now().isoformat(timespec="seconds")


# --------------------------------------------------------------------------- replicas (decision 2026-11-16)
_SEED_RE = re.compile(r"^(\s*velocity\s+\S+\s+create\s+\S+\s+)(\d+)", re.M)


def protocol_seed(text: str) -> int | None:
    m = _SEED_RE.search(text)
    return int(m.group(2)) if m else None


def with_seed(text: str, seed: int) -> str:
    """The protocol with every ``velocity ... create T <seed>`` seed replaced."""
    if not _SEED_RE.search(text):
        raise ValueError("the protocol has no 'velocity ... create' line, so replicas would start identically")
    return _SEED_RE.sub(lambda m: f"{m.group(1)}{seed}", text)


def property_of(text: str) -> str | None:
    """The property a protocol measures. The default protocol ends in NPT, which measures density;
    Tg and modulus protocols (Phase 3+) declare themselves with a ``# molforge-property: <name>`` line."""
    m = re.search(r"^#\s*molforge-property:\s*(\w+)", text, re.M)
    if m:
        return m.group(1).lower()
    return "density" if re.search(r"^\s*fix\s+\S+\s+\S+\s+npt\b", text, re.M) else None


class NoLocalRoute(RuntimeError):
    """This PC's LAMMPS cannot run the system's potential (MACE on a build without a MACE route)."""


def check_local_route(files: ProjectFiles) -> None:
    """Refuse a local LAMMPS run of a MACE system on a build without a MACE route, before a job is staged.
    2026-11-30 report: a butadiene box on MACE-OFF24 was run here; each replica was staged and then failed at
    validation ("pair_style mliap unified requires ML-IAP with python support"), which read as a force-field error.
    By design MACE runs on this PC through ASE (user, 2026-11-24)."""
    import re
    text = files.params.read_text(encoding="utf-8") if files.params.exists() else ""
    from .potentials.kinds import LMP_FC_MARK
    if LMP_FC_MARK in text:
        raise NoLocalRoute(
            "This system runs on a fairchem model (UMA), whose forces LAMMPS gets only through fairchem-lammps' lmp_fc, "
            "one input per stage: export the protocol to a cluster environment built with the fairchem route. On this "
            "PC it runs through ASE: Force Field › Run with ML Potential Here (ASE)….")
    m = re.search(r"^pair_style\s+(mliap\s+unified|mace)\b", text, re.M)
    if not m:
        return
    from .ff.plugins.mlip import local_build
    from .potentials.kinds import Mace
    build = local_build()
    if Mace.route_of(build) is not None:
        return
    route = "mliap" if m.group(1).startswith("mliap") else "libtorch"
    missing = [k for k in Mace.ROUTES[route]["packages"] if k not in build.packages]
    raise NoLocalRoute(
        f"This PC's LAMMPS cannot run MACE: pair_style {' '.join(m.group(1).split())} needs the "
        f"{', '.join(missing)} package{'s' if len(missing) > 1 else ''}, which it was built without. On this PC MACE "
        "runs through ASE: Force Field › Run with ML Potential Here (ASE)… (single point, relaxation or short MD). "
        "For a LAMMPS run, export the job to a cluster environment built with a MACE route (molforge cluster "
        "env-build).")


class PreviewChargesError(ValueError):
    """A property protocol was asked to run on preview (Gasteiger) charges."""


PREVIEW_CHARGES_WARNING = (
    "HARD WARNING: this system carries Gasteiger charges, which MolForge computes for previews only. A property "
    "protocol (density, Tg, modulus: replicas reported as mean ± SE) is refused on them. Recompute the charges "
    "with RESP (the default) or CHELPG on the Force Field page, rebuild the box or network, and run again.")


def params_charge_method(params_text: str) -> str | None:
    """The charge method recorded in a parameter file's header (``# Charges: ...``, written by write_params)."""
    m = re.search(r"^#\s*Charges:\s*(.+?)\s*$", params_text, re.M)
    return m.group(1) if m else None


def check_property_charges(files: ProjectFiles, project: Project | None = None,
                           allow_preview_charges: bool = False) -> str | None:
    """Refuse a property protocol on preview charges (user decision 2026-11-20). The charge method comes from the
    parameter file's header, or, for files written before it was recorded, from the project's box. Returns the
    method found. ``allow_preview_charges`` exists for tests of the replica machinery only; it is not offered in
    the GUI or the CLI."""
    from .ff.lammps_params import is_preview_charges
    text = files.protocol.read_text(encoding="utf-8")
    if property_of(text) not in stats.PROPERTY_PROTOCOLS:
        return None
    method = params_charge_method(files.params.read_text(encoding="utf-8")) if files.params.exists() else None
    if method is None and project is not None:
        box = session.load(project).box
        method = ((box.meta.get("charges") or {}).get("method") if box is not None else None)
    if is_preview_charges(method) and not allow_preview_charges:
        raise PreviewChargesError(PREVIEW_CHARGES_WARNING)
    return method


def default_replicas(text: str) -> int:
    """Property protocols (density, Tg, modulus) default to 3 replicas; anything else to 1."""
    return stats.DEFAULT_REPLICAS if property_of(text) in stats.PROPERTY_PROTOCOLS else 1


def replica_files(project: Project, files: ProjectFiles, gid: str, k: int, seed: int) -> ProjectFiles:
    """A copy of the protocol with replica ``k``'s velocity seed (data and parameters are shared)."""
    d = project.path(".molforge", "cache", "replicas", gid, f"r{k + 1}")
    d.mkdir(parents=True, exist_ok=True)
    p = d / files.protocol.name
    p.write_text(with_seed(files.protocol.read_text(encoding="utf-8"), seed), encoding="utf-8", newline="\n")
    return replace(files, protocol=p)


def job_inputs(files: ProjectFiles) -> dict[str, Path]:
    from .ff.plugins.mlip import include_files
    out = {files.data.name: files.data, files.params.name: files.params, "in.protocol": files.protocol}
    for f in include_files(files.params):               # an ML potential's own files travel with its jobs
        if f.exists():                                  # (a fairchem checkpoint stays in the library)
            out[f.name] = f
    return out


def network_spec(project: Project) -> dict | None:
    """How the project's current box was built, when it is a crosslinked network that can be rebuilt
    (``react/recipes.rebuild_spec``); None otherwise."""
    st = session.load(project)
    box = st.box
    return (box.meta.get("crosslink") or {}).get("rebuild") if box is not None else None


def replica_inputs(project: Project, files: ProjectFiles, gid: str, k: int, seed: int,
                   network: dict | None = None, log: Log | None = None) -> tuple[ProjectFiles, dict[str, Path]]:
    """The files of replica ``k`` (0-based). With ``network`` (a crosslinked network's rebuild spec), every
    replica after the first builds its own network (packing and cure) before the protocol: for a network,
    the spread between networks is larger than the spread between velocity seeds (docs/phase3a.md §4), so
    this is the default for network property protocols (user decision 2026-11-18). Replica 1 runs on the
    network already built."""
    rf = replica_files(project, files, gid, k, seed)
    if not network or k == 0:
        return rf, job_inputs(rf)
    from .react import recipes
    _say(log, f"replica {k + 1}: packing and writing the cure of its own network")
    got = recipes.replica_network_inputs(project, network, k, seed, rf.protocol.parent / "network",
                                         rf.protocol.read_text(encoding="utf-8"),
                                         files.params.read_text(encoding="utf-8"), log)
    return replace(rf, protocol=got["in.protocol"]), got


def group_summary(project: Project, gid: str) -> dict:
    """Mean ± SE over the group's completed replicas (``analysis.stats`` rules), stored on the group."""
    g = project.group(gid)
    reps, rows = [], []
    for j in g["jobs"]:
        s = json.loads(j["summary"]) if j.get("summary") else {}
        st = s.get("density_stat")
        if j["status"] == "completed" and st:
            reps.append(stats.ReplicaStat(st["mean"], st["se"], st["n_samples"], tuple(st["window"]), st["block_scan"]))
            rows.append({"job": j["id"], "replica": j["replica"], "seed": j["seed"], "mean": st["mean"], "se": st["se"]})
    out = {"property": g["property"], "unit": "g/cm3", "n_planned": g["n"], "n_completed": len(reps),
           "drop_fraction": stats.DROP_FRACTION, "replicas": rows}
    if reps:
        gs = stats.combine(reps)
        out |= {"mean": gs.mean, "se": gs.se, "se_between": gs.se_between, "se_propagated": gs.se_propagated,
                "text": gs.text("g/cm³")}
    project.set_group_summary(gid, out)
    return out


def run_replicas(project: Project, files: ProjectFiles, n: int | None = None, accel: str = "gpu", threads: int = 4,
                 log: Log | None = None, on_thermo=None, on_line=None, cancel=None, on_replica=None,
                 rebuild_network: bool = True, allow_preview_charges: bool = False) -> dict:
    """Run ``n`` replicas (default: 3 for property protocols) one after another, each with its own
    velocity seed, as one group; returns the group summary (mean ± SE). When the project's box is a
    crosslinked network, each replica builds its own network unless ``rebuild_network`` is False.
    Refused on preview (Gasteiger) charges (``check_property_charges``)."""
    check_property_charges(files, project, allow_preview_charges)
    check_local_route(files)
    text = files.protocol.read_text(encoding="utf-8")
    prop = property_of(text) or "run"
    n = n or default_replicas(text)
    base = protocol_seed(text)
    if base is None:
        raise ValueError("the protocol has no 'velocity ... create' line; replicas need a velocity seed")
    seeds = stats.replica_seeds(base, n)
    gid = project.create_group(files.protocol.name.split(".", 1)[1], prop, seeds)
    network = network_spec(project) if rebuild_network and n > 1 else None
    _say(log, f"replica group {gid}: {n} replica(s) of {prop}, velocity seeds {seeds}"
              + ("; each replica builds its own network" if network else ""))
    for k, seed in enumerate(seeds):
        if cancel and cancel():
            break
        if on_replica:
            on_replica(k, n)
        _say(log, f"replica {k + 1}/{n} (seed {seed})")
        rf, inputs = replica_inputs(project, files, gid, k, seed, network, log)
        run_local(project, rf, accel, threads, log, on_thermo, on_line, cancel, group_id=gid, replica=k + 1, seed=seed,
                  inputs=inputs)
        summ = group_summary(project, gid)
        if "text" in summ:
            _say(log, f"{prop} so far: {summ['text']}")
    summ = group_summary(project, gid)
    return {"group_id": gid, **summ}


# --------------------------------------------------------------------------- clone a job's inputs
class AdoptError(ValueError):
    pass


def adopt_final(project: Project, job_id: str, log: Log | None = None, replica: int = 1) -> dict:
    """Make a finished job's final configuration (its ``final.data``) the project's box: positions, cell and image
    flags; types, charges, bonds and parameters stay. For a melt or a glass equilibrated by one run that property
    protocols should start from (a cured network has ``import-cure`` instead). The job's folder here
    (``jobs/<id>/``) is read first, then ``results/<id>/`` (a job copied back from a cluster). Refused unless the
    file holds the same atoms in the same order, with the same bonds. Returns what was adopted.

    ``replica`` k >= 2 leaves the project's box alone and stores the configuration as replica k's starting state
    (``system/networks/net<k>/``, as a crosslinked system's replica networks are), so each replica of a property
    protocol starts from its own equilibrated melt rather than all from one box with new velocities: chain
    conformations do not decorrelate within a property run's short hold (2026-12-12)."""
    from .io.lammps_data import read_data
    if replica < 1:
        raise AdoptError("replicas are numbered from 1")
    st = session.load(project)
    if st.box is None or st.files is None:
        raise AdoptError("this project has no box yet: build and pack one first")
    row = next((j for j in project.jobs() if j["id"] == job_id), None)
    cands = ([project.job_dir(row) / "final.data"] if row else []) + [project.path("results", job_id, "final.data")]
    src = next((c for c in cands if c.exists()), None)
    if src is None:
        raise AdoptError(f"job {job_id}: no final.data in {' or '.join(str(c.parent) for c in cands)} "
                         "(did it finish? a cluster job must be copied back into results/ first)")
    got = read_data(src)
    box = st.box if replica == 1 else st.box.copy()
    if got.n_atoms != box.n_atoms or not np.array_equal(np.asarray(got.elements, int), np.asarray(box.elements, int)):
        raise AdoptError(f"{src} holds {got.n_atoms} atoms that are not the project box's {box.n_atoms} in the same "
                         "order: it is from another system")
    if got.n_bonds != box.n_bonds:
        raise AdoptError(f"{src} has {got.n_bonds} bonds and the project box {box.n_bonds}: the topology changed "
                         "(a reacting run's network is read with import-cure)")
    if got.cell is None:
        raise AdoptError(f"{src} has no box")
    old = box.total_mass_amu() / box.cell.volume * 1.66053906660 if box.cell is not None else None
    box.atoms["position"] = np.asarray(got.positions, float).copy()
    if "image" in got.atoms:
        box.atoms["image"] = np.asarray(got.atoms["image"]).copy()
    box.cell = got.cell
    rho = box.total_mass_amu() / box.cell.volume * 1.66053906660
    if replica > 1:
        from .protocol import networks
        e = networks.add_state(project, replica, box, st.files.data.name, st.files.params,
                               f"final configuration of job {job_id}", job=job_id, density=round(rho, 5))
        project.commit(f"replica {replica}: the final configuration of job {job_id}")
        _say(log, f"replica {replica} starts from job {job_id}'s final configuration: {got.n_atoms} atoms, density "
                  f"{rho:.4f} g/cm³; wrote system/networks/net{replica}/{e['data']}")
        return {"job": job_id, "file": src, "density": rho, "previous_density": old, "replica": replica}
    box.meta["adopted_from"] = {"job": job_id, "file": str(src.relative_to(project.root)), "density": round(rho, 5)}
    data = write_data(box, st.files.data, "full")
    info = dict(st.box_info or {})
    info["density"] = round(rho, 5)
    session.save(project, None, box, info)
    session.record_generated(project, [data])
    project.commit(f"box: the final configuration of job {job_id}")
    _say(log, f"the box is now job {job_id}'s final configuration: {got.n_atoms} atoms, density "
              + (f"{old:.4f} -> " if old else "") + f"{rho:.4f} g/cm³; wrote {data.relative_to(project.root)}")
    return {"job": job_id, "file": src, "density": rho, "previous_density": old, "data": data}


def clone_job(project: Project, job_id: str, name: str | None = None) -> ProjectFiles:
    """Copy a job's hash-locked inputs back into the project as an editable protocol.

    The source is the local snapshot ``jobs/<id>/`` (exactly what ran, or what was uploaded), so
    nothing is read from a cluster. The protocol becomes ``protocol/in.<name>``; the data and
    parameter files are reused when the project's copies are byte-identical, and otherwise written
    under a new name with the protocol's references rewritten to match."""
    import filecmp
    import re
    import shutil
    row = next((j for j in project.jobs() if j["id"] == job_id), None)
    if row is None:
        raise KeyError(f"this project has no job {job_id}")
    jdir = project.job_dir(row)
    src = jdir / "in.protocol"
    if not src.exists():
        raise FileNotFoundError(f"job {job_id} has no in.protocol in {jdir}")
    text = src.read_text(encoding="utf-8")
    taken = {p.name for p in project.path("protocol").glob("in.*")}
    base = re.sub(r"[^A-Za-z0-9_.-]", "_", name or f"{row['name']}-copy")
    new, k = base, 2
    while f"in.{new}" in taken:
        new, k = f"{base}{k}", k + 1

    def place(pattern: str, folder: str) -> Path | None:
        nonlocal text
        m = re.search(pattern, text, re.M)
        f = jdir / m.group(1) if m else None
        if f is None or not f.exists():
            return None
        target = project.path(folder, f.name)
        if target.exists() and not filecmp.cmp(f, target, shallow=False):
            stem, dot, ext = f.name.partition(".")
            target = project.path(folder, f"{f.name}-{new}" if stem == "data" else f"{stem}-{new}{dot}{ext}")
            text = re.sub(rf"(?m)^(\s*(?:read_data|include)\s+){re.escape(f.name)}(?=\s|$)",
                          lambda mm: mm.group(1) + target.name, text)
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, target)
        return target

    data = place(r"^\s*read_data\s+(\S+)", "system")
    params = place(r"^\s*include\s+(\S+)", "forcefield")
    if data is None or params is None:
        raise FileNotFoundError(f"job {job_id}: could not find the data or parameter file its protocol reads")
    proto = project.path("protocol", f"in.{new}")
    proto.write_text(text, encoding="utf-8", newline="\n")
    session.set_protocol(project, proto)
    project.commit(f"Clone job {job_id} as protocol in.{new}")
    return ProjectFiles(data, params, proto, project.path("structures"))
