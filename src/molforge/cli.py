"""MolForge command line: the core is fully usable without the GUI (ADR-0004).

  molforge doctor                         tools + LAMMPS capabilities
  molforge new <dir>                      create a project folder (git initialised)
  molforge slice <dir> --smiles CCO ...   the Phase 1 vertical slice end to end
  molforge run <dir> [--protocol in.x]    re-run the (possibly hand-edited) protocol as a new job
  molforge analyze <job_dir>              density CSV + figure from log.lammps
  molforge jobs <dir>                     job database listing
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import typer

app = typer.Typer(add_completion=False, help="MolForge: build -> simulate -> submit -> visualize", no_args_is_help=True)

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def _log(msg: str) -> None:
    typer.echo(f"  {msg}")


def _file_name(name: str | None) -> str | None:
    """A name given for a structure, as its files can carry it."""
    from molforge.core.model.system import file_safe
    if name is None:
        return None
    out = file_safe(name)
    if out != name:
        typer.echo(f"The files are named {out} ({name!r} does not work in file names and LAMMPS scripts).", err=True)
    return out


def _known_cluster(alias: str | None) -> str | None:
    """``--cluster`` is checked before anything runs: several commands compute for hours, or create a project, before
    they write the bundle that needs the profile (2026-12-26)."""
    if not alias:                                          # an optional --cluster that was not given
        return alias
    from molforge.core.remote.profile import ClusterProfile
    try:
        ClusterProfile.load(alias)
    except (OSError, ValueError, TypeError) as e:          # none of that name, or its file is damaged
        raise typer.BadParameter(str(e)) from None
    return alias


def _os_error_text(e: OSError) -> str:
    """What was wrong with a path, in words: Windows says "Permission denied" for a folder given as a file."""
    f = e.filename
    if f is None or not isinstance(f, str):
        return str(e)
    if isinstance(e, FileNotFoundError):
        return f"{f} does not exist"
    if isinstance(e, IsADirectoryError | PermissionError) and Path(f).is_dir():
        return f"{f} is a folder; this command needs a file there"
    if isinstance(e, FileExistsError | NotADirectoryError) and Path(f).is_file():
        return f"{f} is a file; this command needs a folder there"
    return f"{f}: {e.strerror or e}"


@app.command()
def doctor():
    """Report external tools and the local LAMMPS build's capabilities."""
    from molforge.core import tools
    from molforge.core.engine.lammps import capabilities

    for t in tools.doctor():
        mark = "OK " if t.ok else "-- "
        typer.echo(f"{mark} {t.name:<12} {t.path or ''}  {t.version or ''}")
    if tools.lammps().ok:
        c = capabilities()
        typer.echo(f"LAMMPS {c.version}: exceptions={c.has_exceptions} mpi={c.has_mpi} GPU api={c.gpu_api()}")
        for k, v in c.styles.items():
            typer.echo(f"   {'yes' if v else 'no ':<3}  {k}")


@app.command()
def new(directory: Path):
    """Create an empty project folder."""
    from molforge.core.project import Project

    p = Project.create(directory)
    typer.echo(f"created project {p.root}")


_STRUCTURE_HELP = ("a structure file (PDB, XYZ, MOL/SDF, MOL2, CML, CIF, CJSON, ORCA or Gaussian output, LAMMPS "
                   "data) instead of --smiles")
_SPECIES_HELP = ("a mixture: SMILES-or-file:COUNT, repeated (replaces --smiles, --structure and --count); "
                 "tip3p:COUNT adds rigid TIP3P water; FILE.mfparams.toml#NAME:COUNT adds a species of your published "
                 "parameter set (ions, ADR-0051)")


@app.command(name="slice")
def vertical_slice(
    directory: Path,
    smiles: str = typer.Option("CCO", help="molecule SMILES"),
    name: str = typer.Option("ethanol", callback=_file_name, help="molecule name (file stem)"),
    count: int = typer.Option(200, help="molecules in the box"),
    density: float = typer.Option(0.7, help="initial packing density (g/cm3)"),
    temperature: float = typer.Option(298.15, help="K"),
    pressure: float = typer.Option(1.0, help="atm"),
    nvt_ps: float = typer.Option(10.0, help="NVT warm-up length (ps)"),
    npt_ps: float = typer.Option(50.0, help="NPT length (ps)"),
    charges: str = typer.Option("resp", help="resp (HF/6-31G* RESP, default) | chelpg | gasteiger (preview only) | "
                                             "qeq (UFF and DREIDING only: QEq as published, Rappé–Goddard 1991)"),
    resp_hf_window: float = typer.Option(3.0, help="RESP: HF-optimise the xtb conformers within this many kcal/mol "
                                                    "of xtb's best and fit the lowest HF one (0 = only xtb's best)"),
    max_qm_minutes: float = typer.Option(0.0, help="RESP: stop before any HF calculation if the estimated time "
                                                   "is longer than this many minutes (0 = no limit)"),
    allow_analogs: bool = typer.Option(False, help="opt in to parmchk2 analog parameters, penalty > 0 (labelled)"),
    allow_equivalents: bool = typer.Option(True, "--allow-equivalents/--strict-equivalents",
                                           help="accept equivalent-type substitutions, penalty 0 (default; labelled, info)"),
    dispersion: str = typer.Option("auto", help="auto (tail correction for bulk) | tail | cut | pppm/disp | switched"),
    accel: str = typer.Option("gpu", help="gpu | omp | cpu"),
    threads: int = typer.Option(4),
    run: bool = typer.Option(True, help="run LAMMPS after writing the files"),
    structure: Path = typer.Option(None, help=_STRUCTURE_HELP),  # noqa: B008
    charge: int = typer.Option(None, help="total charge, for files whose bond orders come from the geometry"),
    species: list[str] = typer.Option(None, help=_SPECIES_HELP),  # noqa: B008
    forcefield: str = typer.Option("gaff2", help="the force-field plugin: gaff2 (default) | gaff | uff | dreiding | "
                                                "oplsaa | pcff | ... (molforge plugins)"),
    non_native_charges: bool = typer.Option(False, help="allow a charge method the force field was not "
                                                        "parametrised with (e.g. RESP with OPLS-AA; labelled)"),
    ion_charge_scaling: float = typer.Option(None, help="opt-in: multiply the charges of the parameter file's ions "
                                                        "by this factor (e.g. 0.8; labelled in every result)"),
):
    """SMILES (or a structure file, or several species) -> a force field (GAFF2 by default) + charges -> Packmol ->
    protocol -> LAMMPS."""
    from molforge.core import workflow as wf
    from molforge.core.io.importers import StructureImportError
    from molforge.core.project import Project

    proj = Project.create(directory)
    from molforge.core.ff.resp import ChargeCancelled
    mix = []
    try:
        if species:
            for k, sp in enumerate(species):
                spec, _, n = sp.rpartition(":")
                if not spec or not n.isdigit():
                    typer.echo(f"--species {sp!r}: write it as SMILES-or-file:COUNT, for example CCO:100")
                    raise typer.Exit(2)
                mix.append((wf.molecule_from_spec(spec, f"species{k + 1}" if not Path(spec).exists()
                                                  and spec.lower() != "tip3p" else None,
                                                  charge, log=_log), int(n)))
        elif structure:
            mix = [(wf.molecule_from_file(structure, name, charge, log=_log), count)]
        else:
            mix = [(wf.build_molecule(smiles, name, log=_log), count)]
    except (StructureImportError, ValueError) as e:      # ValueError: ParamFileError, a parameter file's problem
        typer.echo(str(e))
        raise typer.Exit(2) from None
    # the files are named after the first species that is not a water model (water comes typed)
    from molforge.core.build.packmol import pretyped
    mol = next((m for m, _ in mix if not pretyped(m)), mix[0][0])
    if ion_charge_scaling is not None:
        from molforge.core.ff import paramfile
        ions = [m for m, _ in mix if m.meta.get("param_file") and abs(float(m.atoms["charge"].sum())) > 1e-6]
        if not ions:
            typer.echo("--ion-charge-scaling: the mixture has no charged species from a parameter file")
            raise typer.Exit(2)
        try:
            for m in ions:
                paramfile.scale_charges(m, ion_charge_scaling)
        except paramfile.ParamFileError as e:
            typer.echo(str(e))
            raise typer.Exit(2) from None
        _log(f"ion charges × {ion_charge_scaling:g} (opt-in charge scaling): {', '.join(m.name for m in ions)}")
    name = mol.name
    try:
        from molforge.core.ff.torsion_fit import fits_for
        fits = fits_for(proj)
        results = [wf.parametrize(m, charges, allow_analogs=allow_analogs, allow_equivalents=allow_equivalents,
                                  version=forcefield, log=_log, workdir=proj.path(".molforge", "cache", "ff", m.name), fits=fits,
                                  resp_hf_window=resp_hf_window, non_native_charges=non_native_charges,
                                  confirm=(lambda est: est.seconds <= max_qm_minutes * 60) if max_qm_minutes > 0
                                  else None) for m, _ in mix if not pretyped(m)]
    except ChargeCancelled:
        from molforge.core import session
        session.save(proj, mol, None, None, session.KEEP)
        typer.echo(f"Stopped: the estimate is above --max-qm-minutes {max_qm_minutes:g}. Nothing was run. The "
                   f"molecule is saved in {directory}; to run the QM on a cluster, use `molforge qm-bundle`.")
        raise typer.Exit(4) from None
    except ValueError as e:                      # ForceFieldError: an unknown plugin or a charge method it lacks
        from molforge.core.ff.plugins import ForceFieldError
        if not isinstance(e, ForceFieldError):
            raise
        typer.echo(str(e))
        raise typer.Exit(2) from None
    res = results[0] if results else None
    for r_ in results:
        for i in r_.issues:
            _log(str(i))
    if not all(r_.ok for r_ in results):
        typer.echo("Typing has errors (see above). Opt in with --allow-analogs (penalty > 0 estimates; labelled) "
                   "or drop --strict-equivalents (penalty-0 type equivalences).")
        raise typer.Exit(2)
    from molforge.core.build.packmol import PackError
    try:
        if len(mix) > 1:
            box = wf.pack_mixture(mix, density, log=_log, workdir=proj.path(".molforge", "cache", "packmol"))
            count = sum(n for _, n in mix)          # the files are named after the first species
        else:
            box = wf.pack_box(mol, mix[0][1], density, log=_log, workdir=proj.path(".molforge", "cache", "packmol"))
            count = mix[0][1]
    except PackError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    prot = wf.default_protocol(box.system, f"data.{name}", f"{name}.params", T=temperature, P=pressure,
                               nvt_steps=int(nvt_ps * 1000), npt_steps=int(npt_ps * 1000), dispersion=dispersion,
                               log=_log)
    files = wf.write_project_files(proj, mol, box.system, prot, typing=res,
                                   box_info={"count": count, "density": density, "box_length": box.box_length,
                                             "min_d": box.min_distance})
    for f in (files.molecule, files.data, files.params, files.protocol):
        _log(f"wrote {f.relative_to(proj.root)}")
    if run:
        job, r, v = wf.run_local(proj, files, accel=accel, threads=threads, log=_log)
        _run_ended(job, r)


@app.command(name="import")
def import_structure(path: Path, directory: Path = typer.Option(None, help="project to put the molecule in"),  # noqa: B008
                     charge: int = typer.Option(None, help="total charge (for bond orders from the geometry)"),
                     add_h: bool = typer.Option(False, "--add-h", help="add hydrogens (Open Babel)"),
                     molecule: int = typer.Option(0, help="keep molecule N of the file (1-based; 0 = everything)"),
                     name: str = typer.Option(None, callback=_file_name, help="molecule name")):
    """Read a structure file and print the import report; with --directory, make it the project's molecule."""
    from molforge.core.io import importers as im
    try:
        r = im.read_structure(path, charge=charge, add_hydrogens=add_h, name=name)
    except im.StructureImportError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    typer.echo(r.report_text())
    if r.needs_charge and charge is None:
        typer.echo("The bond orders came from the geometry with an assumed total charge of 0. Repeat with --charge "
                   "to confirm it (for example --charge 0).")
        if directory:
            raise typer.Exit(3)
    if directory:
        from molforge.core import session
        from molforge.core.build.rdkit_bridge import to_molblock
        from molforge.core.project import Project
        proj = Project.create(directory) if not (Path(directory) / ".molforge").exists() else Project.open(directory)
        s = r.combined if molecule == 0 else r.molecules[molecule - 1]
        if name:
            s.name = name
        mf = proj.path("structures", f"{s.name}.mol")
        mf.write_text(to_molblock(s), encoding="utf-8", newline="\n")
        session.save(proj, s, None, None, session.KEEP)
        proj.commit(f"{s.name}: imported from {Path(path).name}")
        typer.echo(f"{s.name} is now the molecule of {directory} ({mf.relative_to(proj.root)})")


@app.command(name="uff-scaling-check")
def uff_scaling_check(molecule: Path = typer.Argument(..., help="a UFF-typed, charged molecule: a project's "  # noqa: B008
                                                                "structures/<name>.cjson"),
                      conformers: int = typer.Option(20, help="conformers RDKit embeds (ETKDG) and minimises"),
                      seed: int = typer.Option(61453, help="the embedding seed"),
                      out: Path = typer.Option(None, help="folder for the LAMMPS runs and scaling_check.json "  # noqa: B008
                                                          "(default: beside the molecule)")):
    """What GAFF2's 1-4 scaling, which a mixed UFF + GAFF2 box uses, does to a UFF molecule's conformer energies
    against UFF's own full 1-4 pairs (ADR-0043): LAMMPS single points under both, with the molecule's charges."""
    import json

    from molforge.core.ff import plugins
    from molforge.core.ff.plugins import uff
    from molforge.core.io.cjson import read_cjson
    s = read_cjson(molecule)
    if plugins.plugin_id_of(s) != "uff":
        typer.echo(f"{molecule.name} is typed with {plugins.plugin_id_of(s)}, not UFF")
        raise typer.Exit(2)
    wd = out or molecule.parent / f"{s.name}_scaling_check"
    try:
        r = uff.scaling_check(s, wd, conformers=conformers, seed=seed)
    except plugins.ForceFieldError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    (wd / "scaling_check.json").write_text(json.dumps(r, indent=1), encoding="utf-8")
    typer.echo(f"{'conf':>5} {'dE UFF 1-4':>11} {'dE GAFF2 1-4':>13} {'shift':>8}  (kcal/mol)")
    for row in r["rows"]:
        typer.echo(f"{row['conformer']:>5} {row['dE_uff']:>11.3f} {row['dE_gaff2']:>13.3f} {row['shift']:>+8.3f}")
    typer.echo(r["text"])
    typer.echo(f"wrote {wd / 'scaling_check.json'}")


def _int_list(text: str | None, n: int, what: str) -> list[int] | None:
    if text is None:
        return None
    try:
        vals = [int(x) for x in text.replace("x", ",").replace("×", ",").split(",") if x.strip()]
    except ValueError:
        vals = []
    if len(vals) != n:
        raise typer.BadParameter(f"{what}: {n} integers separated by commas (got {text!r})")
    return vals


def _matrix(text: str | None):
    if text is None:
        return None
    rows = [r for r in text.replace(";", "/").split("/") if r.strip()]
    if len(rows) != 3:
        raise typer.BadParameter("--matrix: three rows separated by '/', e.g. '1,0,0/1,2,0/0,0,1'")
    return [_int_list(r, 3, "--matrix row") for r in rows]


def _crystal_cell(path, keep, block, cell, supercell, matrix, orthogonal, max_strain):
    """Read the crystal and make the cell asked for; print what was done."""
    from molforge.core.build import crystal as cx
    try:
        cr = cx.read_crystal(path, keep=keep, block=block)
        if cell == "conventional":
            cr = cx.conventional(cr)
        elif cell == "primitive":
            cr = cx.primitive(cr)
        elif cell != "as-read":
            raise typer.BadParameter("--cell: as-read, conventional or primitive")
        if orthogonal:
            cands = cx.near_orthogonal(cr, max_strain=max_strain)
            if not cands:
                typer.echo(f"no supercell of up to 8 cells is within {100 * max_strain:.2f} % of orthorhombic; raise "
                           "--max-strain or keep the cell as it is")
                raise typer.Exit(2)
            typer.echo("near-orthogonal supercells (best first):")
            for c in cands:
                typer.echo(f"  {c.text()}")
            cr = cx.orthogonalise(cr, cands[0])
        m = _matrix(matrix)
        if m is not None:
            cr = cx.supercell(cr, m)
        elif supercell:
            cr = cx.supercell(cr, _int_list(supercell, 3, "--supercell"))
    except cx.CrystalError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    return cr


def _type_species(sp, charges: str, allow_analogs: bool, workdir: Path):
    from molforge.core import workflow as wf
    typed = []
    for m in sp.molecules:
        t = m.copy()
        r = wf.parametrize(t, charges, allow_analogs=allow_analogs, workdir=workdir, log=_log)
        if not r.ok:
            for i in r.issues:
                if i.severity == "error":
                    typer.echo(f"  {i.message}")
            typer.echo(f"{t.name} could not be typed (--allow-analogs opts in to labelled analog parameters)")
            raise typer.Exit(2)
        typed.append(t)
    return typed


@app.command()
def crystal(path: Path,
            directory: Path = typer.Option(None, help="project: the crystal becomes its box (molecular crystals: "  # noqa: B008
                                                      "typed per species) or its periodic molecule"),
            keep: str = typer.Option(None, help="the arrangement of partly occupied sites (CIF disorder group)"),
            block: str = typer.Option(None, help="the CIF data block (default: the first with complete atoms)"),
            cell: str = typer.Option("as-read", help="as-read | conventional | primitive"),
            supercell: str = typer.Option(None, help="repeats along a, b, c, e.g. 3,3,4"),
            matrix: str = typer.Option(None, help="a supercell matrix, rows separated by '/': 1,0,0/1,2,0/0,0,1"),
            orthogonal: bool = typer.Option(False, help="use the best near-orthogonal supercell (its strain is "
                                                        "printed; molecules move rigidly)"),
            max_strain: float = typer.Option(0.02, help="--orthogonal: the largest strain accepted (0.02 = 2 %)"),
            charges: str = typer.Option("resp", help="molecular crystals with --directory: resp | gasteiger | ..."),
            allow_analogs: bool = typer.Option(False, help="opt in to parmchk2 analog parameters (labelled)"),
            temperature: float = typer.Option(298.15, help="K, the protocol written with --directory"),
            name: str = typer.Option(None, callback=_file_name, help="name (file stem)")):
    """Read a crystal (CIF, POSCAR/CONTCAR, extended XYZ): its space group, kind and molecules; a supercell, the
    conventional or primitive cell, or a near-orthogonal cell with its strain. With --directory, a molecular crystal's
    distinct molecules are typed once each and put back at their places as the project's box, with an NPT protocol
    whose barostat lets each cell length relax (aniso, or tri for a triclinic cell)."""
    from molforge.core import session
    from molforge.core import workflow as wf
    from molforge.core.build import crystal as cx
    from molforge.core.project import Project
    cr = _crystal_cell(path, keep, block, cell, supercell, matrix, orthogonal, max_strain)
    if name:
        cr.name = name
    typer.echo(cr.report_text())
    if cr.kind in ("molecular", "ionic") and cr.molecules() and any(len(g) > 1 for g in cr.molecules()):
        try:
            sp = cr.species()
        except cx.CrystalError as e:
            typer.echo(str(e))
            raise typer.Exit(2) from None
        typer.echo("species: " + ", ".join(f"{n} × {m.meta.get('smiles', m.name)}" for m, (_, n) in
                                           zip(sp.molecules, sp.counts())))
        for pr in sp.problems:
            typer.echo(f"Problem: {pr}")
        note = cr.narrow_note()
        if note:
            typer.echo(f"WARNING {note} (--supercell)")
    else:
        sp = None
    if not directory:
        return
    proj = Project.create(directory) if not (Path(directory) / ".molforge").exists() else Project.open(directory)
    if sp is None:
        s = cr.system()
        session.save(proj, s, None, None, session.KEEP)
        proj.commit(f"{s.name}: crystal from {Path(path).name}")
        typer.echo(f"{s.name} ({s.n_atoms} atoms, its own cell) is now the molecule of {directory}. A {cr.kind} solid "
                   "is typed by a force field that covers it (INTERFACE FF, an ML potential): Force Field, then Build "
                   "› Use Structure as Box")
        return
    if sp.problems:
        typer.echo("not typed: fix the problems above first")
        raise typer.Exit(2)
    typed = _type_species(sp, charges, allow_analogs, proj.path(".molforge", "cache", "ff"))
    box = cx.assemble(cr, sp, typed, name=cr.name)
    st = f"data.{cr.name}"
    proto = wf.default_protocol(box, st, wf.params_name(box, cr.name), T=temperature, log=_log)
    files = wf.write_project_files(proj, typed[0], box, proto,
                                   box_info={"count": len(cr.molecules()), "species": [[t.name, len(p)] for t, p in
                                                                                     zip(typed, sp.placements)],
                                             "periodic_structure": True, "crystal": cr.report()})
    typer.echo(f"box: {box.n_atoms} atoms, {len(cr.molecules())} molecules, barostat {wf.barostat_for(box)}; "
               f"{files.data.relative_to(proj.root)}, {files.protocol.relative_to(proj.root)}")


@app.command()
def cleave(path: Path,
           hkl: str = typer.Option(..., help="Miller indices: 001, 1-10, '1 1 0' or Miller-Bravais 0001"),
           termination: int = typer.Option(1, help="which termination (1 = the first listed)"),
           layers: int = typer.Option(3, help="slab thickness in interplanar periods d(hkl) of the cell"),
           vacuum: float = typer.Option(30.0, help="Å of empty space above the slab"),
           repeats: str = typer.Option("1,1", help="repeats of the surface cell, e.g. 3,3"),
           asymmetric: bool = typer.Option(False, help="allow a termination whose faces differ (polar; dipole stated)"),
           rectangular: bool = typer.Option(True, help="a rectangular surface supercell when the lattice is oblique"),
           max_strain: float = typer.Option(0.0001, help="--rectangular: the largest strain accepted"),
           list_only: bool = typer.Option(False, "--list", help="only list the terminations"),
           directory: Path = typer.Option(None, help="project: the slab becomes its periodic molecule "  # noqa: B008
                                                     "(molecular crystals: typed per species)"),
           keep: str = typer.Option(None, help="the arrangement of partly occupied sites (CIF disorder group)"),
           block: str = typer.Option(None, help="the CIF data block"),
           cell: str = typer.Option("as-read", help="as-read | conventional | primitive: the cell the indices refer to"),
           charges: str = typer.Option("resp", help="molecular crystals with --directory: resp | gasteiger | ..."),
           allow_analogs: bool = typer.Option(False, help="opt in to parmchk2 analog parameters (labelled)"),
           name: str = typer.Option(None, callback=_file_name, help="name (file stem)")):
    """Cleave a crystal along (h k l): list the distinct terminations (what each cuts, symmetric or polar, the dipole
    along the normal, the atoms on each face), then build the slab of the one chosen, with vacuum above it. Molecular
    crystals are cut between whole molecules; other solids through pymatgen."""
    import math

    from molforge.core import session
    from molforge.core.build import cleave as cl
    from molforge.core.build import crystal as cx
    from molforge.core.project import Project
    cr = _crystal_cell(path, keep, block, cell, None, None, False, 0.0)
    try:
        T = cl.terminations(cr, hkl, layers=layers, vacuum=vacuum)
    except (cl.CleaveError, cx.CrystalError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    typer.echo(T.text())
    if list_only:
        return
    try:
        slab, rep = cl.cleave(cr, hkl, termination - 1, layers=layers, vacuum=vacuum,
                              repeats=_int_list(repeats, 2, "--repeats"), symmetric=not asymmetric,
                              rectangular=rectangular, max_strain=max_strain, name=name, terms=T)
    except (cl.CleaveError, cx.CrystalError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    a, b = float(slab.cell.matrix[0, 0]), float(math.hypot(*slab.cell.matrix[1, :2]))
    typer.echo(f"slab: {slab.n_atoms} atoms, {rep['thickness_A']:.2f} Å thick, surface cell {a:.3f} × {b:.3f} Å "
               f"({rep['area_nm2']:.3f} nm²), {vacuum:g} Å vacuum")
    for n in rep["notes"]:
        typer.echo(f"  {n}")
    from molforge.core.ff.nonbonded import narrow_cell
    warn = narrow_cell(slab)
    if warn:
        typer.echo(f"WARNING {warn} (--repeats for the surface cell)")
    if not directory:
        return
    proj = Project.create(directory) if not (Path(directory) / ".molforge").exists() else Project.open(directory)
    if T.route == "molecular":
        sp = T.info["species"]
        if sp.problems:
            typer.echo("not typed: " + "; ".join(sp.problems))
            raise typer.Exit(2)
        typed = _type_species(sp, charges, allow_analogs, proj.path(".molforge", "cache", "ff"))
        slab = cl.assemble_slab(slab, sp, typed)
    session.save(proj, slab, None, None, session.KEEP)
    proj.commit(f"{slab.name}: ({''.join(str(x) for x in T.hkl)}) slab cleaved from {Path(path).name}")
    typer.echo(f"{slab.name} is now the molecule of {directory}" + (
        " (typed): Build › Build Interface… packs a liquid against it" if T.route == "molecular" else
        ": type it with a force field that covers it (Force Field), then Build › Build Interface…"))


@app.command()
def morphology(path: Path,
               out: Path = typer.Option(None, help="folder for morphology_bfdh.json, .obj and .png "  # noqa: B008
                                                   "(default: beside the CIF)"),
               max_families: int = typer.Option(15, help="at most this many face families (ADR-0048 b)"),
               d_fraction: float = typer.Option(1 / 3, help="only faces with d_eff >= this × the largest"),
               max_index: int = typer.Option(4, help="Miller indices searched up to this"),
               keep: str = typer.Option(None, help="the arrangement of partly occupied sites (CIF disorder group)"),
               block: str = typer.Option(None, help="the CIF data block"),
               cell: str = typer.Option("as-read", help="as-read | conventional | primitive: the cell the indices "
                                                        "refer to"),
               attachment: bool = typer.Option(False, help="also the attachment-energy habit, with the molecules "
                                                           "typed by GAFF2 (molecular crystals)"),
               charges: str = typer.Option("resp", help="--attachment: resp | gasteiger | ..."),
               allow_analogs: bool = typer.Option(False, help="--attachment: opt in to parmchk2 analog parameters "
                                                              "(labelled)"),
               threads: int = typer.Option(4, help="--attachment: LAMMPS threads"),
               lattice: str = typer.Option("relaxed", help="--attachment: relaxed (the force field's own cell, "
                                                           "default) | measured (the CIF's cell held fixed, "
                                                           "positions minimised) | as-given (the CIF's cell and "
                                                           "positions, nothing minimised, as HABIT)"),
               intermolecular: Path = typer.Option(None, help="--attachment: a published intermolecular potential "  # noqa: B008
                                                             "(*.mfinter.toml: A/C or sigma/epsilon and charges per "
                                                             "element or type) in place of the typed LJ and charges")):
    """Predict a crystal's habit (ADR-0048). BFDH: the face families of largest interplanar spacing after the space
    group's reflection conditions, each grown at a rate 1/d_eff. With --attachment, the same faces grown at |E_att| =
    |E_latt − E_slice| from the force field, on the force field's relaxed crystal (strain against the CIF reported).
    Each habit is the Wulff shape of its rates, with each family's share of the surface and the aspect ratio.
    Writes the report (JSON), the shape (OBJ) and a picture (PNG) for each."""
    from molforge.core.build import crystal as cx
    from molforge.core.build import morphology as mo
    cr = _crystal_cell(path, keep, block, cell, None, None, False, 0.0)
    folder = Path(out) if out else Path(path).parent
    folder.mkdir(parents=True, exist_ok=True)
    cites = ["Donnay, J. D. H.; Harker, D. Am. Mineral. 1937, 22, 446-467",
             "Friedel, G. Bull. Soc. Fr. Mineral. 1907, 30, 326-455"]
    try:
        m = mo.bfdh(cr, max_index=max_index, max_families=max_families, d_fraction=d_fraction)
    except (mo.MorphologyError, cx.CrystalError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    typer.echo(m.text())
    _write_morphology(m, folder / f"{cr.name}_morphology_bfdh", path, cites)
    if not attachment:
        return
    if cr.kind != "molecular":
        typer.echo(f"--attachment: {cr.name} is {cr.kind}, not a molecular crystal")
        raise typer.Exit(2)
    try:
        sp = cr.species()
    except cx.CrystalError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    typed = _type_species(sp, charges, allow_analogs, folder / f"{cr.name}_morphology_ff")
    tag = "" if lattice == "relaxed" else "_" + lattice.replace("-", "_")
    inter = None
    if intermolecular:
        from molforge.core.ff import intermolecular as im
        try:
            inter = im.read(intermolecular)
            for t in typed:
                im.apply(t, inter)
        except (im.IntermolecularError, OSError, KeyError) as e:
            typer.echo(f"error: {e}")
            raise typer.Exit(2) from None
        tag += "_" + Path(intermolecular).name.split(".")[0]
        typer.echo(f"intermolecular potential: {inter['name']} ({inter['source']['citation']}), geometric mixing")
    try:
        ma = mo.attachment(cr, typed, folder / f"{cr.name}_morphology_lammps{tag}", max_index=max_index,
                           max_families=max_families, d_fraction=d_fraction, threads=threads, log=_log,
                           lattice=lattice)
    except (mo.MorphologyError, cx.CrystalError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    typer.echo(ma.text())
    ff = typed[0].meta.get("forcefield", {}) if hasattr(typed[0], "meta") else {}
    ma.extra["forcefield"] = {"name": ff.get("name", "GAFF2"), "charges": charges, "allow_analogs": allow_analogs}
    if inter:
        ma.extra["forcefield"] = {"intermolecular": typed[0].meta["intermolecular"],
                                  "bonded": ff.get("name", "GAFF2") + " (cancels at a fixed geometry)"}
    stem = f"{cr.name}_morphology_att{tag}"
    _write_morphology(ma, folder / stem, path, [
        *cites, "Hartman, P.; Bennema, P. J. Cryst. Growth 1980, 49, 145-156",
        "Yeh, I.-C.; Berkowitz, M. L. J. Chem. Phys. 1999, 111, 3155-3162"])


def _write_morphology(m, stem: Path, source, cites) -> None:
    from molforge.core.build import morphology as mo
    rep = m.report()
    rep["source"] = str(Path(source).name)
    rep["citations"] = cites
    stem.with_suffix(".json").write_text(json.dumps(rep, indent=1, default=float), encoding="utf-8")
    mo.write_obj(m, stem.with_suffix(".obj"))
    mo.write_png(m, stem.with_suffix(".png"))
    typer.echo(f"wrote {stem.name}.json, .obj, .png in {stem.parent}")


@app.command()
def stack(slabs: list[Path] = typer.Argument(..., help="slab files (.cjson, e.g. structures/<name>.cjson of a project "  # noqa: B008
                                                         "where molforge cleave put them), bottom first"),
          gap: list[float] = typer.Option([3.0], help="Å between one slab's top atom and the next one's bottom atom "  # noqa: B008
                                                       "(once for all, or once per gap)"),
          vacuum: float = typer.Option(30.0, help="Å of empty space above the top slab"),
          max_strain: float = typer.Option(0.02, help="the largest strain accepted to match a slab's cell (0.02 = 2 %)"),
          max_cells: int = typer.Option(12, help="the largest surface supercell tried for each slab"),
          match_no: int = typer.Option(1, "--match", help="which match (1 = the first listed: smallest area)"),
          list_only: bool = typer.Option(False, "--list", help="only list the matches"),
          directory: Path = typer.Option(None, help="project: the stack becomes its periodic molecule"),  # noqa: B008
          name: str = typer.Option(None, callback=_file_name, help="name (file stem)")):
    """Stack slabs along z: their lateral cells matched by surface supercells within a strain you accept (each
    slab's strain is printed), then placed with the gaps given and vacuum above. The first slab keeps its cell."""
    from molforge.core import session
    from molforge.core.build import layers as ly
    from molforge.core.io.cjson import read_cjson
    from molforge.core.project import Project
    try:
        sl = [read_cjson(f) for f in slabs]
        ms = ly.match(sl, max_strain=max_strain, max_cells=max_cells)
    except (ly.LayerError, OSError, ValueError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    if not ms:
        typer.echo(f"no match within {100 * max_strain:.2f} % strain and {max_cells} cells per slab: raise "
                   "--max-strain or --max-cells")
        raise typer.Exit(2)
    typer.echo("matches (smallest area first):")
    for k, m in enumerate(ms):
        typer.echo(f"  #{k + 1} {m.text()}")
    if list_only:
        return
    if not 1 <= match_no <= len(ms):
        typer.echo(f"--match {match_no}: there are {len(ms)}")
        raise typer.Exit(2)
    try:
        r = ly.stack(sl, ms[match_no - 1], gaps=gap[0] if len(gap) == 1 else gap, vacuum=vacuum, name=name)
    except ly.LayerError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    st = r.system
    typer.echo(f"stack: {st.n_atoms} atoms, {st.meta['slab']['thickness_A']:.2f} Å thick, {vacuum:g} Å vacuum")
    for n in r.notes:
        typer.echo(f"  {n}")
    if directory:
        proj = Project.create(directory) if not (Path(directory) / ".molforge").exists() else Project.open(directory)
        session.save(proj, st, None, None, session.KEEP)
        proj.commit(f"{st.name}: stack of {len(sl)} slabs")
        typer.echo(f"{st.name} is now the molecule of {directory}")


@app.command()
def carbon(kind: str = typer.Argument(..., help="graphene | graphite (bulk) | slab (graphite (001) with vacuum) | "
                                               "nanotube | mwcnt"),
           repeats: str = typer.Option("6,10", help="graphene, graphite, slab: rectangular cells along x, y (4 atoms "
                                                    "each; x is armchair, y zigzag)"),
           layers: int = typer.Option(4, help="graphite (even, for the AB stacking to close) and slab: sheets"),
           vacuum: float = typer.Option(None, help="Å of empty box along z (graphene: 20, slab: 30) or across a "
                                                   "tube (default: its diameter + 20)"),
           chirality: str = typer.Option("10,10", help="nanotube: n,m; mwcnt: the innermost armchair tube n,n"),
           walls: int = typer.Option(3, help="mwcnt: walls, each (n + 5k, n + 5k), about 3.39 Å apart"),
           tubes: str = typer.Option(None, help="mwcnt: the walls given instead, innermost first, e.g. 5,5/10,10"),
           cells: int = typer.Option(4, help="nanotube, mwcnt: axial periods (the tube is periodic along z)"),
           directory: Path = typer.Option(None, help="project: typed (GAFF2 ca, charge 0) and made its periodic "  # noqa: B008
                                                     "molecule"),
           name: str = typer.Option(None, callback=_file_name, help="name (file stem)")):
    """Build graphene, AB-stacked graphite (a bulk box or a (001) slab) or a single- or multi-walled nanotube,
    periodic with no edges (ADR-0037). With --directory it is typed with GAFF2's aromatic carbon at charge 0, with
    parmchk2's ca-ca-ca-ca improper as the one analog accepted (labelled), and becomes the project's molecule."""
    from molforge.core import session
    from molforge.core.build import carbon as cb
    from molforge.core.project import Project
    kind = kind.lower()
    try:
        if kind in ("graphene", "graphite", "slab"):
            nx, ny = _int_list(repeats, 2, "--repeats")
            if kind == "graphite" and vacuum is not None:
                raise cb.CarbonError("bulk graphite has no vacuum: use 'slab' for a (001) slab")
            if kind == "graphene":
                s = cb.graphene(nx, ny, vacuum=20.0 if vacuum is None else vacuum)
            elif kind == "graphite":
                s = cb.graphite(nx, ny, layers)
            else:
                s = cb.graphite(nx, ny, layers, vacuum=30.0 if vacuum is None else vacuum)
        elif kind == "nanotube":
            n, m = _int_list(chirality, 2, "--chirality")
            s = cb.nanotube(n, m, cells, box=vacuum)
        elif kind == "mwcnt":
            if tubes:
                s = cb.multiwall([tuple(_int_list(t, 2, "--tubes")) for t in tubes.split("/")], cells, box=vacuum)
            else:
                n, m = _int_list(chirality, 2, "--chirality")
                if n != m:
                    raise cb.CarbonError("--chirality n,n: the walls grown outward are armchair; give other walls "
                                         "with --tubes")
                s = cb.armchair_mwcnt(n, walls, cells, box=vacuum)
        else:
            raise typer.BadParameter(f"kind: graphene, graphite, slab, nanotube or mwcnt (got {kind!r})")
    except cb.CarbonError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    if name:
        s.name = name
    typer.echo(cb.report_text(s))
    if not directory:
        return
    proj = Project.create(directory) if not (Path(directory) / ".molforge").exists() else Project.open(directory)
    r = cb.type_carbon(s, workdir=proj.path(".molforge", "cache", "ff", "carbon"))
    if not r.ok:
        for i in r.issues:
            typer.echo(f"  {i}")
        typer.echo("not typed")
        raise typer.Exit(2)
    typer.echo(f"  typed: {len(s.types['atom'])} atom type (ca), charge 0; analog used: "
               + ", ".join(r.analog_terms) + " (parmchk2, labelled)")
    session.save(proj, s, None, None, session.KEEP)
    proj.commit(f"{s.name}: {s.meta['carbon']['kind']}, GAFF2 ca")
    typer.echo(f"{s.name} is now the molecule of {directory} (typed)")


@app.command("carbon-qm-bundle")
def carbon_qm_bundle(directory: Path,
                     cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
                     account: str = typer.Option(..., help="the allocation to charge (named in the job script)"),
                     group: list[str] = typer.Option(  # noqa: B008
                         None, help="OH, COOH or epoxide (repeatable; default: all three)"),
                     partition: str = "", cores: int = typer.Option(16, help="cores ORCA uses"),
                     walltime: int = typer.Option(240, help="minutes"),
                     resp_hf_window: float = typer.Option(3.0, help="kcal/mol window of xtb conformers that get an "
                                                                    "HF single point")):
    """Export the RESP QM steps (HF/6-31G*) of oxidised graphite's groups as job bundles you run on a cluster
    yourself: each group on coronene, closed-shell (ADR-0037). MolForge makes no connection. Finish each with
    `molforge carbon-charges`."""
    from molforge.core.build import carbon_ox as ox
    from molforge.core.ff import qmbundle
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    groups = list(group) if group else list(ox.GROUPS)
    bad = [g for g in groups if g not in ox.GROUPS]
    if bad:
        typer.echo(f"not a group: {bad}; choose from {list(ox.GROUPS)}")
        raise typer.Exit(2)
    proj = Project.open(Path(directory))
    prof = ClusterProfile.load(cluster)
    for g in groups:
        mol, _ = ox.model_compound(g)
        finish = (f"molforge carbon-charges {rb._q(proj.root)} --group {g} "
                  f"--qm-results {rb._q(proj.root / 'results' / '{bid}')}")
        try:
            b = qmbundle.export_qm(proj, mol, prof, Resources(partition=partition, ntasks=cores, walltime_min=walltime,
                                                              account=account),
                                   hf_window=resp_hf_window, log=_log, finish=finish,
                                   plan_extra={"carbon_group": g, "model": ox.MODEL_SMILES[g]})
        except ValueError as e:
            typer.echo(str(e))
            raise typer.Exit(2) from e
        typer.echo(f"{g}: {b.id}: {b.folder}")


@app.command("carbon-charges")
def carbon_charges(directory: Path,
                   group: str = typer.Option(..., help="OH, COOH or epoxide"),
                   qm_results: Path = typer.Option(..., help="the QM bundle's folder copied back from the cluster")):  # noqa: B008
    """Fit RESP for one group of oxidised graphite from its QM results (``carbon-qm-bundle``) and keep the charges
    in system/surfaces/graphite_ox_charges.json: the group and its sheet carbon(s) neutral, the rest of the sheet 0."""
    from molforge.core.build import carbon_ox as ox
    from molforge.core.project import Project
    if group not in ox.GROUPS:
        typer.echo(f"not a group: {group}; choose from {list(ox.GROUPS)}")
        raise typer.Exit(2)
    proj = Project.open(Path(directory))
    rec = ox.fit_charges(group, qm_results, workdir=proj.path(".molforge", "cache", "carbon_ox", group), log=_log)
    path = proj.path(*ox.CHARGES_FILE)
    ox.save_charges(path, group, rec)
    typer.echo(f"{group}: " + ", ".join(f"{k} {v:+.4f}" for k, v in rec["charges"].items())
               + f" (sum {rec['sum']:+.4f}, RRMS {rec['rrms']}); kept in {path}")


@app.command("carbon-check")
def carbon_check(folder: Path = typer.Argument(..., help="a new folder for the two runs and carbon_check.json"),  # noqa: B008
                 temperature: float = typer.Option(298.15, help="K"),
                 equil_ps: float = typer.Option(200.0, help="ps of NPT before averaging"),
                 avg_ps: float = typer.Option(1000.0, help="ps averaged"),
                 threads: int = typer.Option(8, help="OpenMP threads of the local LAMMPS"),
                 lj: str = typer.Option("gaff", help="the carbons' Lennard-Jones: gaff (GAFF1's ca, the graphite "
                                                     "surface's) or gaff2")):
    """The carbon model's check here (ADR-0037 §4): bulk AB graphite in NPT with x, y and z free, its interlayer
    spacing and density against the crystal's (Trucano and Chen 1975; within 2 %), its in-plane cell and the sheets'
    flatness reported; then a (10,10) nanotube, its diameter against the ideal and its bonds intact."""
    from molforge.core.build import carbon as cb
    try:
        r = cb.carbon_check(folder, temperature, equil_ps, avg_ps, threads=threads, log=_log, lj=lj)
    except cb.CarbonError as e:
        typer.echo(str(e))
        raise typer.Exit(1) from None
    typer.echo(f"graphite: {r['graphite']['text']}")
    typer.echo(f"tube: {r['tube']['text']}")
    typer.echo(f"{'passed' if r['passed'] else 'failed'}; {Path(folder) / 'carbon_check.json'}")
    if not r["passed"]:
        raise typer.Exit(3)


@app.command()
def polymer(
    directory: Path,
    repeat: str = typer.Option(..., help="repeat unit SMILES with [*:1] (head) and [*:2] (tail), e.g. '[*:1]OCC[*:2]'"),
    units: int = typer.Option(20, help="repeat units per chain"),
    chains: int = typer.Option(10, help="chains in the box"),
    name: str = typer.Option("polymer", callback=_file_name, help="name (file stem)"),
    head_cap: str = typer.Option("[*][H]", help="end cap on the head, a SMILES with one [*]"),
    tail_cap: str = typer.Option("[*][H]", help="end cap on the tail"),
    tacticity: str = typer.Option("none", help="none | isotactic | syndiotactic | atactic"),
    density: float = typer.Option(0.5, help="initial packing density (g/cm3); NPT compresses it"),
    temperature: float = typer.Option(298.15, help="K"),
    pressure: float = typer.Option(1.0, help="atm"),
    nvt_ps: float = typer.Option(10.0),
    npt_ps: float = typer.Option(200.0),
    charges: str = typer.Option("resp", help="resp (on a 3-unit oligomer, unit charges constrained to zero) | gasteiger"
                                             " | qeq (with --forcefield uff or dreiding: QEq on the oligomer, shifted)"),
    charge_scheme: str = typer.Option("unit", help="unit (constrained fit) | shift (unconstrained, blocks shifted to zero)"),
    max_qm_minutes: float = typer.Option(0.0, help="RESP: stop before any HF calculation if the estimate is above this"),
    allow_analogs: bool = typer.Option(False, help="opt in to parmchk2 analog parameters (labelled)"),
    seed: int = typer.Option(61453),
    forcefield: str = typer.Option("gaff2", help="gaff2 | uff | dreiding (Si or B backbones such as PDMS, ADR-0043)"),
    packing: str = typer.Option("auto", help="auto | melt | packmol: long chains that don't fit a Packmol box at "
                                            "--density are placed whole at --melt-density and pushed apart with "
                                            "soft pairs in LAMMPS (melt; auto with LAMMPS installed), or packed "
                                            "dilute by Packmol (packmol)"),
    melt_density: float = typer.Option(0.8, help="g/cm3, the density long chains are placed at (--packing melt)"),
    conformation: str = typer.Option("auto", help="walk (each chain's backbone torsions drawn one by one, each "
                                                  "chain its own shape) | etkdg (one embedding, copies) | auto "
                                                  "(walk above 200 atoms per chain)"),
    walk_t: float = typer.Option(300.0, "--walk-T", help="K, the temperature of the walk's torsion statistics"),
):
    """Repeat unit -> chain -> GAFF2 (or UFF) types and charges from a 3-unit oligomer -> packed box -> protocol.
    Long chains (above 200 atoms, or --conformation walk) get their shapes from a self-avoiding walk over the
    backbone torsions, each chain its own: one embedding of a whole long chain folds it into a globule."""
    from molforge.core import workflow as wf
    from molforge.core.build import polymer as pm
    from molforge.core.ff.resp import ChargeCancelled
    from molforge.core.project import Project

    proj = Project.create(directory)
    spec = pm.PolymerSpec(repeat, units, head_cap, tail_cap, tacticity, seed, name, conformation=conformation,
                          walk_T=walk_t)
    try:
        if forcefield not in ("gaff2", "uff", "dreiding"):
            typer.echo(f"--forcefield {forcefield}: the polymer builder offers gaff2, uff and dreiding")
            raise typer.Exit(2)
        # GAFF2's types can depend on atoms further away, so a 3-mer is checked against a longer chain; UFF's
        # depend on each atom's own element, hybridisation and bonds, and the chain is typed directly
        problems = (pm.check_oligomer(spec, proj.path(".molforge", "cache", "oligomer-check"))
                    if forcefield == "gaff2" else [])
        if problems:
            typer.echo("A 3-unit oligomer does not give the chain's atom types:")
            for x in problems[:10]:
                _log(x)
            raise typer.Exit(2)
        chain, res, _ = pm.parametrize_chain(
            spec, charges, charge_scheme, proj.path(".molforge", "cache", "ff"), _log, allow_analogs,
            confirm=(lambda est: est.seconds <= max_qm_minutes * 60) if max_qm_minutes > 0 else None,
            forcefield=forcefield)
    except pm.PolymerError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    except ChargeCancelled:
        typer.echo(f"Stopped: the estimate is above --max-qm-minutes {max_qm_minutes:g}. Nothing was run.")
        raise typer.Exit(4) from None
    for i in res.issues:
        _log(str(i))
    if not res.ok:
        typer.echo("Typing has errors (see above). Opt in with --allow-analogs (penalty > 0 estimates; labelled).")
        raise typer.Exit(2)
    from molforge.core.build import copolymer as cp
    from molforge.core.build.packmol import PackError
    try:
        if (chain.system.meta.get("polymer") or {}).get("conformation") == "walk":
            _log(f"chain walk: {chains} chain conformations")
            from types import SimpleNamespace
            shapes = pm.conformers(chain, chains, say=_log)
            # unfolded chains are wide: packed less dense when the box isn't 1.25 × the longest span (as copolymers)
            box, density = cp.pack([SimpleNamespace(system=c) for c in shapes], density, log=_log,
                                   workdir=proj.path(".molforge", "cache", "packmol"), packing=packing,
                                   melt_density=melt_density, T=temperature)
        else:
            box = wf.pack_box(chain.system, chains, density, log=_log,
                              workdir=proj.path(".molforge", "cache", "packmol"))
    except (pm.PolymerError, cp.CopolymerError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    except PackError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    prot = wf.default_protocol(box.system, f"data.{name}", f"{name}.params", T=temperature, P=pressure,
                               nvt_steps=int(nvt_ps * 1000), npt_steps=int(npt_ps * 1000), log=_log)
    files = wf.write_project_files(proj, chain.system, box.system, prot, typing=res,
                                   box_info={"count": chains, "density": density, "box_length": box.box_length,
                                             "min_d": box.min_distance})
    for f in (files.molecule, files.data, files.params, files.protocol):
        _log(f"wrote {f.relative_to(proj.root)}")
    typer.echo(f"Run it with: molforge run {directory}")


@app.command()
def copolymer(
    directory: Path,
    monomer: list[str] = typer.Option(..., help="NAME=SMILES, repeatable: a repeat unit with [*:1] (head) and [*:2] "  # noqa: B008
                                                "(tail); a grafting monomer also has [*:3]"),
    units: int = typer.Option(20, help="backbone units per chain (random, terminal, pattern, gradient)"),
    chains: int = typer.Option(10, help="chains in the box, each with its own sequence"),
    random: str = typer.Option("", help="random (Bernoulli) copolymer at this composition, e.g. S=0.25,B=0.75"),
    terminal: str = typer.Option("", help="terminal model: reactivity ratios r_ij as 'i,j=r;j,i=r' (with --feed, "
                                          "--ratios-source)"),
    feed: str = typer.Option("", help="terminal model: the initial feed, e.g. S=0.5,M=0.5"),
    ratios_source: str = typer.Option("", help="terminal model: where the reactivity ratios come from"),
    conversion: float = typer.Option(0.0, help="terminal model: the batch's final conversion (0 = no drift)"),
    pattern: str = typer.Option("", help="a repeating pattern of monomer names, e.g. A,B (alternating)"),
    blocks: str = typer.Option("", help="blocks in order, e.g. A:50,B:50"),
    gradient: str = typer.Option("", help="composition at the head and the tail, e.g. 'S=0.9,B=0.1;S=0.1,B=0.9'"),
    sequence_file: Path = typer.Option(None, help="explicit sequences: one per line, names separated by '-'"),  # noqa: B008
    graft: str = typer.Option("", help="the grafting monomer's name (its SMILES has [*:3])"),
    side: str = typer.Option("", help="graft: side chains of one monomer, NAME:UNITS, e.g. E:10"),
    side_random: str = typer.Option("", help="graft: random side chains at this composition (with --side-units)"),
    side_units: int = typer.Option(10, help="graft: units per side chain (with --side-random)"),
    graft_every: int = typer.Option(0, help="graft: every m-th backbone unit is grafted (0 = as the backbone draws)"),
    graft_offset: int = typer.Option(1, help="graft: the first regular graft point (0-based; never an end)"),
    side_cap: str = typer.Option("[*][H]", help="graft: the cap on each side chain's free end"),
    name: str = typer.Option("copolymer", callback=_file_name, help="name (file stem)"),
    head_cap: str = typer.Option("[*][H]", help="end cap on the backbone's head"),
    tail_cap: str = typer.Option("[*][H]", help="end cap on the backbone's tail"),
    tacticity: str = typer.Option("none", help="none | isotactic | syndiotactic | atactic"),
    density: float = typer.Option(0.5, help="initial packing density (g/cm3); NPT compresses it"),
    temperature: float = typer.Option(298.15, help="K"),
    pressure: float = typer.Option(1.0, help="atm"),
    nvt_ps: float = typer.Option(10.0),
    npt_ps: float = typer.Option(200.0),
    charges: str = typer.Option("resp", help="resp (each monomer's 3-unit homopolymer) | gasteiger (preview)"),
    dispersion: str = typer.Option("auto", help="auto | tail | cut | pppm/disp | switched; auto treats a melt packed "
                                               "dilute because a chain is long as bulk (tail)"),
    check_junctions: bool = typer.Option(False, help="also RESP on each pair's cross-trimers A-B-A and B-A-B, and "
                                                     "report how far the junction moves the charges"),
    max_qm_minutes: float = typer.Option(0.0, help="RESP: stop before any HF calculation if the estimate is above this"),
    packing: str = typer.Option("auto", help="auto | melt | packmol: long chains that don't fit a Packmol box at "
                                            "--density are placed whole at --melt-density and pushed apart with "
                                            "soft pairs in LAMMPS (melt; auto with LAMMPS installed), or packed "
                                            "dilute by Packmol (packmol)"),
    melt_density: float = typer.Option(0.8, help="g/cm3, the density long chains are placed at (--packing melt)"),
    allow_analogs: bool = typer.Option(False, help="opt in to parmchk2 analog parameters (labelled)"),
    charges_from: str = typer.Option("", help="an earlier copolymer project (or its system/copolymer_ff.json): reuse "
                                              "its homopolymers' types and charges when SMILES, caps and charge "
                                              "method match; a mismatch is refused"),
    seed: int = typer.Option(61453),
):
    """Monomers + sequence statistics -> chains, each with its own sequence -> GAFF2 types and charges from each
    monomer's homopolymer, junction types from cross-trimers -> packed box -> protocol (ADR-0041)."""
    import json as _json

    from molforge.core import workflow as wf
    from molforge.core.build import copolymer as cp
    from molforge.core.build import sequence as sq
    from molforge.core.ff.resp import ChargeCancelled, ChargeError
    from molforge.core.project import Project

    mons = {}
    for m in monomer:
        k, _, v = m.partition("=")
        if not k.strip() or not v.strip():
            raise typer.BadParameter("write it as NAME=SMILES", param_hint="--monomer")
        mons[k.strip()] = v.strip()
    try:
        spec = cp.spec_from_options(
            mons, units=units, chains=chains, random=random, terminal=terminal, feed=feed, ratios_source=ratios_source,
            conversion=conversion, pattern=pattern, blocks=blocks, gradient=gradient,
            sequences=Path(sequence_file).read_text(encoding="utf-8") if sequence_file else "", graft=graft,
            side=side, side_random=side_random, side_units=side_units, graft_every=graft_every,
            graft_offset=graft_offset, side_cap=side_cap, name=name, head_cap=head_cap, tail_cap=tail_cap,
            tacticity=tacticity, seed=seed)
    except (sq.SequenceError, cp.CopolymerError, ValueError, OSError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    try:
        reuse = cp.homopolymers_from(charges_from) if charges_from else None
    except (cp.CopolymerError, ValueError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    proj = Project.create(directory)
    try:
        built = cp.build(spec, log=_log)
        rep = cp.parametrize_copolymer(
            spec, built, charges, proj.path(".molforge", "cache", "ff"), _log, allow_analogs,
            confirm=(lambda est: est.seconds <= max_qm_minutes * 60) if max_qm_minutes > 0 else None, reuse=reuse)
        if check_junctions:
            fitted = {m: h for m, h in rep["homopolymers"].items() if h.get("requested") == "resp"}
            pairs = cp.junction_pairs(spec, [c.sequence for c in built])
            try:
                rep["junction_check"] = [r for a, b in pairs
                                         for r in cp.resp_check(spec, a, b, proj.path(".molforge", "cache", "check"),
                                                                _log, homo=fitted, allow_analogs=allow_analogs)]
            except (ChargeError, ChargeCancelled) as e:   # the check is optional: the build itself is kept
                rep["junction_check"] = []
                rep["junction_check_error"] = str(e).splitlines()[0]
                _log(f"junction check not finished: {rep['junction_check_error']} The copolymer is built without it; "
                     "run the command again with --check-junctions to finish it (finished ORCA runs are reused).")
            _junction_log(rep["junction_check"])
    except (sq.SequenceError, cp.CopolymerError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    except ChargeCancelled:
        typer.echo(f"Stopped: the estimate is above --max-qm-minutes {max_qm_minutes:g}. Nothing was run.")
        raise typer.Exit(4) from None
    results = rep.pop("typing_results")
    for r_ in results:
        for i in r_.issues:
            _log(str(i))
    if not all(r_.ok for r_ in results):
        typer.echo("Typing has errors (see above). Opt in with --allow-analogs (penalty > 0 estimates; labelled).")
        raise typer.Exit(2)
    for c in rep["junction_changes"]:
        _log(f"junction type: {c['monomer']} atom {c['atom']} ({c['side']} side, next to {c['neighbour']}): "
             f"{c['homopolymer']} -> {c['junction']} ({c['from']})")
    seqf = cp.write_sequences(proj.path("system", "sequence.json"), spec, built)
    proj.path("system", "copolymer_ff.json").write_text(_json.dumps(rep, indent=1, default=float), encoding="utf-8")
    st = cp.statistics(spec, built)["backbone"]
    _log("composition " + ", ".join(f"{k} {v:.3f}" for k, v in st["composition"].items())
         + (" (predicted " + ", ".join(f"{k} {v:.3f}" for k, v in st["predicted"]["composition"].items())
            + " ± " + ", ".join(f"{v:.3f}" for v in st["composition_scatter"].values()) + ")"
            if st.get("predicted") else ""))
    try:
        box, density = cp.pack(built, density, log=_log, workdir=proj.path(".molforge", "cache", "packmol"),
                               packing=packing, melt_density=melt_density, T=temperature)
    except cp.CopolymerError as e:
        typer.echo(f"{e} The sequences and charges are saved (system/); run the command again with a lower "
                   "--density, and --charges-from this project to reuse the charges.")
        raise typer.Exit(2) from None
    prot = wf.default_protocol(box.system, f"data.{name}", f"{name}.params", T=temperature, P=pressure,
                               nvt_steps=int(nvt_ps * 1000), npt_steps=int(npt_ps * 1000), dispersion=dispersion,
                               log=_log)
    first = built[0].system
    chain_name, first.name = first.name, name            # the project's files are named after the copolymer
    try:
        files = wf.write_project_files(proj, first, box.system, prot, typing=results[0],
                                       box_info={"count": len(built), "density": density,
                                                 "box_length": box.box_length, "min_d": box.min_distance})
    finally:
        first.name = chain_name
    for f in (files.molecule, files.data, files.params, files.protocol, seqf):
        _log(f"wrote {Path(f).relative_to(proj.root)}")
    typer.echo(f"Run it with: molforge run {directory}")


def _junction_log(rows: list[dict]) -> None:
    for r in rows:
        _log(f"junction check {r['trimer']}: {r['unit']}'s charges move by up to {r['max_dq']:.3f} e "
             f"(atom {r['atom']}), mean {r['mean_dq']:.3f} e; the unit's dipole {r['dipole_homo_D']:.2f} D "
             f"-> {r['dipole_junction_D']:.2f} D")


def _copolymer_trimers(spec, sequences) -> list[str]:
    from molforge.core.build import copolymer as cp
    return [f"{o}-{m}-{o}" for a, b in cp.junction_pairs(spec, sequences) for o, m in ((a, b), (b, a))]


@app.command()
def chi(
    a: Path = typer.Option(..., "--a", help="the first pure component's project (a homopolymer melt)"),  # noqa: B008
    b: Path = typer.Option(..., "--b", help="the second pure component's project"),  # noqa: B008
    blend: list[Path] = typer.Option([], help="a blend project of the two (repeatable: one per composition); "  # noqa: B008
                                              "without one, only χ from the solubility parameters"),
    temperature: float = typer.Option(0.0, help="K (default: the runs' last stage temperature)"),
    v_ref: float = typer.Option(0.0, help="reference volume, cm3/mol (default: the geometric mean of the two repeat "
                                          "units' molar volumes from the pure melts)"),
    unit_mass_a: float = typer.Option(0.0, help="A's repeat-unit molar mass, g/mol (default: from its builder)"),
    unit_mass_b: float = typer.Option(0.0, help="B's repeat-unit molar mass, g/mol (default: from its builder)"),
    threads: int = typer.Option(4, help="cores for the reruns here"),
    out: Path = typer.Option(None, help="the JSON to write (default: A/analysis/chi_A_B.json)"),  # noqa: B008
):
    """The Flory-Huggins chi of two polymers from mixing energies (ADR-0042): every returned run's frames are rerun
    here, whole and molecule by molecule, for the intermolecular energy at the bulk conformations; the CEDs of the
    two pure melts and of each blend give the mixing energy, B and chi, with chi from solubility parameters beside
    it. Enthalpic only; the force field's chi. Without --blend, only chi from the solubility parameters of the two
    pure melts (always >= 0, blind to specific interactions): for example the chi a DPD blend needs (cg-dpd)."""
    import json as _json

    from molforge.core.properties import miscibility as mx
    try:
        comps = {}
        for label, root in (("a", a), ("b", b), *((f"blend{k}", x) for k, x in enumerate(blend))):
            gid, folders = mx.project_runs(root)
            _log(f"{Path(root).name}: group {gid}, {len(folders)} replica(s)")
            comps[label] = (Path(root), folders,
                            [mx.inter_energy(f, threads=threads, log=_log) for f in folders])
        T = temperature or mx.run_temperature(comps["a"][1][0])
        ca, cb = (mx.component(comps[k][0].name, comps[k][2]) for k in ("a", "b"))
        um = (unit_mass_a or mx.unit_mass(a), unit_mass_b or mx.unit_mass(b))
        rows = [mx.chi(ca, cb, mx.component(comps[k][0].name, comps[k][2]), T, um, v_ref or None)
                for k in comps if k.startswith("blend")]
        cd = mx.chi_delta(ca, cb, T, um, v_ref or None)
    except mx.ChiError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    if rows:
        typer.echo(mx.report(ca, cb, rows))
    else:
        typer.echo(f"{ca.name}: CED {ca.ced.mean:.1f} ± {ca.ced.se:.1f} J/cm³, δ {cd['delta_a']:.2f} MPa^½; "
                   f"{cb.name}: CED {cb.ced.mean:.1f} ± {cb.ced.se:.1f} J/cm³, δ {cd['delta_b']:.2f} MPa^½")
        typer.echo(f"χ from δ {cd['chi_delta']:.4f} ± {cd['chi_delta_se']:.4f} at V_ref {cd['v_ref_cm3_mol']:.1f} "
                   f"cm³/mol, {T:g} K (no blend: always ≥ 0, enthalpic only)")
    dest = Path(out) if out else Path(a) / "analysis" / f"chi_{Path(a).name}_{Path(b).name}.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(_json.dumps({"a": {"name": ca.name, "ced": ca.ced.to_dict(), "density": ca.density.to_dict(),
                                       "unit_mass": um[0]},
                                 "b": {"name": cb.name, "ced": cb.ced.to_dict(), "density": cb.density.to_dict(),
                                       "unit_mass": um[1]},
                                 "blends": rows, "chi_delta": cd,
                                 "method": "mixing energy (ADR-0042)" if rows else "solubility parameters"},
                                indent=1, default=float),
                    encoding="utf-8")
    _log(f"wrote {dest}")


@app.command("withdraw-bundle")
def withdraw_bundle(
    directory: Path,
    job: list[str] = typer.Argument(..., help="the exported job ids that will not be submitted"),  # noqa: B008
    reason: str = typer.Option("not submitted", help="recorded in the job's history"),
):
    """Exported bundles you decided not to submit: each job is marked cancelled with the reason, and its projected SUs
    leave the allocation ledger. Only jobs still in the exported state; the bundle folders are kept."""
    from molforge.core.project import Job, Project
    from molforge.core.remote import allocations
    proj = Project.open(Path(directory))
    rows = {r["id"]: r for r in proj.jobs()}
    bad = [j for j in job if j not in rows or rows[j]["status"] != "exported"]
    if bad:
        typer.echo("not withdrawn (unknown, or not in the exported state): " + ", ".join(
            f"{j} ({rows[j]['status']})" if j in rows else j for j in bad))
        raise typer.Exit(2)
    for j in job:
        r = rows[j]
        Job(proj, j, proj.job_dir(r), r["input_hash"]).update("cancelled", f"bundle withdrawn: {reason}")
        rec = allocations.withdraw(j)
        typer.echo(f"{j}: cancelled ({reason})" + (f"; {rec['projected']:.1f} SUs off {rec['allocation']}'s ledger"
                                                   if rec else "; it was not on the ledger"))


@app.command("chi-check")
def chi_check(
    a: Path = typer.Option(..., "--a", help="the first pure component's project (a homopolymer melt)"),  # noqa: B008
    b: Path = typer.Option(..., "--b", help="the second pure component's project"),  # noqa: B008
    phi: list[float] = typer.Option([0.5], help="A's volume fraction in the planned blend (repeatable)"),  # noqa: B008
    replicas: int = typer.Option(3, help="replicas planned for each blend"),
    target: float = typer.Option(0.03, help="the χ the blends should resolve (|χ| > 2 SE)"),
    temperature: float = typer.Option(0.0, help="K (default: the runs' last stage temperature)"),
    v_ref: float = typer.Option(0.0, help="reference volume, cm3/mol (default: as `molforge chi`)"),
    unit_mass_a: float = typer.Option(0.0, help="A's repeat-unit molar mass, g/mol (default: from its builder)"),
    unit_mass_b: float = typer.Option(0.0, help="B's repeat-unit molar mass, g/mol (default: from its builder)"),
    threads: int = typer.Option(4, help="cores for the reruns here"),
):
    """Before building or exporting a blend: the SE of chi it would give, from the two pure melts' runs alone (ADR-0042
    §3). The pure melts are rerun here as `molforge chi` does (cached). Exit code 4 when the planned blends do not
    resolve the target chi."""
    from molforge.core.properties import miscibility as mx
    try:
        comps = {}
        for label, root in (("a", a), ("b", b)):
            gid, folders = mx.project_runs(root)
            _log(f"{Path(root).name}: group {gid}, {len(folders)} replica(s)")
            comps[label] = (Path(root), folders, [mx.inter_energy(f, threads=threads, log=_log) for f in folders])
        T = temperature or mx.run_temperature(comps["a"][1][0])
        ca, cb = (mx.component(comps[k][0].name, comps[k][2]) for k in ("a", "b"))
        um = (unit_mass_a or mx.unit_mass(a), unit_mass_b or mx.unit_mass(b))
        preds = [mx.predict(ca, cb, p, T, um, v_ref or None, replicas, target) for p in phi]
    except mx.ChiError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    for p in preds:
        typer.echo(mx.predict_report(ca, cb, p))
    if not all(p["resolves_target"] for p in preds):
        raise typer.Exit(4)


@app.command("copolymer-check-bundle")
def copolymer_check_bundle(
    directory: Path,
    cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
    account: str = typer.Option(..., help="the allocation the jobs are charged to (named in each job script)"),
    trimer: list[str] = typer.Option(  # noqa: B008
        None, help="only this cross-trimer, e.g. S-B-S (repeatable; default: every cross-trimer of the project)"),
    partition: str = "", cores: int = typer.Option(16, help="cores ORCA uses"),
    walltime: int = typer.Option(240, help="minutes per job"),
    resp_hf_window: float = typer.Option(3.0, help="kcal/mol window of xtb conformers that get an HF single point"),
    allow_analogs: bool = typer.Option(False, help="the check's typing takes parmchk2 analogs (labelled), as the "
                                                   "build did; written into the finishing command"),
):
    """The junction check's HF/6-31G* steps (ADR-0041 §2) as QM job bundles you run on a cluster yourself, one per
    cross-trimer of a built copolymer project. MolForge makes no connection. Finish with `molforge copolymer-check`."""
    from molforge.core.build import copolymer as cp
    from molforge.core.ff import qmbundle
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    proj = Project.open(Path(directory))
    try:
        spec, seqs, _ = cp.saved(proj.root)
    except cp.CopolymerError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    every = _copolymer_trimers(spec, seqs)
    want = list(trimer) if trimer else every
    unknown = [t for t in want if t not in every]
    if unknown:
        typer.echo(f"{', '.join(unknown)}: not a cross-trimer of this copolymer ({', '.join(every) or 'none'})")
        raise typer.Exit(2)
    prof = ClusterProfile.load(cluster)
    res = Resources(partition=partition, ntasks=cores, walltime_min=walltime, account=account)
    for t in want:
        outer, mid, _ = t.split("-")
        tri = cp.cross_trimer(spec, outer, mid)
        finish = (f"molforge copolymer-check {rb._q(proj.root)} --qm {t}={rb._q(proj.root / 'results' / '{bid}')}"
                  + (" --allow-analogs" if allow_analogs else ""))
        try:
            b = qmbundle.export_qm(proj, tri.system, prof, res, hf_window=resp_hf_window, log=_log, finish=finish,
                                   plan_extra={"copolymer_check": t})
        except ValueError as e:
            typer.echo(str(e))
            raise typer.Exit(2) from e
        typer.echo(f"{t}: {b.id}: {b.folder}")


@app.command("copolymer-check")
def copolymer_check(
    directory: Path,
    qm: list[str] = typer.Option(  # noqa: B008
        None, help="TRIMER=FOLDER: a cross-trimer's QM bundle copied back, e.g. S-B-S=results/<bundle id> "
                   "(repeatable); cross-trimers without one run their HF steps here"),
    allow_analogs: bool = typer.Option(False, help="opt in to parmchk2 analog parameters (labelled)"),
):
    """The junction check (ADR-0041 §2) on a built copolymer project: RESP on each pair's cross-trimers, each middle
    unit's charges against its homopolymer's. Finished ORCA runs here are reused; the result goes into
    system/copolymer_ff.json. The copolymer's own types and charges are not changed."""
    import json as _json

    from molforge.core.build import copolymer as cp
    from molforge.core.ff.resp import ChargeCancelled, ChargeError
    from molforge.core.project import Project
    proj = Project.open(Path(directory))
    try:
        spec, seqs, rep = cp.saved(proj.root)
    except cp.CopolymerError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    every = _copolymer_trimers(spec, seqs)
    given = {}
    for q in qm or []:
        k, _, v = q.partition("=")
        if k not in every or not v:
            typer.echo(f"--qm {q}: write it as TRIMER=FOLDER with TRIMER one of {', '.join(every) or 'none'}")
            raise typer.Exit(2)
        given[k] = Path(v) if Path(v).is_absolute() else Path.cwd() / v
        if not given[k].is_dir():
            typer.echo(f"{given[k]} not found: copy the bundle's results back first (its README, step 4)")
            raise typer.Exit(2)
    fitted = {m: h for m, h in rep.get("homopolymers", {}).items() if h.get("requested") == "resp" and "q" in h}
    try:
        rows = [r for a, b in cp.junction_pairs(spec, seqs)
                for r in cp.resp_check(spec, a, b, proj.path(".molforge", "cache", "check"), _log, homo=fitted,
                                       qm_results=given, allow_analogs=allow_analogs)]
    except (ChargeError, ChargeCancelled, FileNotFoundError) as e:
        typer.echo(f"junction check not finished: {str(e).splitlines()[0]}")
        raise typer.Exit(2) from None
    rep["junction_check"] = rows
    rep.pop("junction_check_error", None)
    proj.path("system", "copolymer_ff.json").write_text(_json.dumps(rep, indent=1, default=float), encoding="utf-8")
    _junction_log(rows)
    _log("wrote system/copolymer_ff.json (junction_check)")


@app.command()
def crosslink(
    directory: Path,
    amine: str = typer.Option(..., help="amine hardener SMILES"),
    epoxy: str = typer.Option(..., help="epoxy resin SMILES"),
    n_amine: int = typer.Option(..., help="amine molecules in the box"),
    n_epoxy: int = typer.Option(..., help="epoxy molecules in the box"),
    amine_model: str = typer.Option(None, help="smaller model compound for the amine's reactive end (default: the monomer)"),
    epoxy_model: str = typer.Option(None, help="smaller model compound for the epoxy's reactive end"),
    engine: str = typer.Option("bond/react", help="bond/react (one LAMMPS run) | loop (scripted; see ADR-0019)"),
    density: float = typer.Option(1.0, help="packing density (g/cm3); the cure runs at this density"),
    target: float = typer.Option(0.90, help="stop at this conversion of the epoxide groups"),
    cure_temperature: float = typer.Option(500.0, help="K; a simulation setting, not a cure schedule"),
    max_ps: float = typer.Option(200.0, help="stop the cure after this much simulated time"),
    charges: str = typer.Option("resp", help="resp | gasteiger (preview only)"),
    max_qm_minutes: float = typer.Option(0.0, help="RESP: stop before any HF calculation if one molecule's estimate "
                                                   "is above this"),
    temperature: float = typer.Option(298.15, help="K, for the protocol written for the cured network"),
    npt_ps: float = typer.Option(200.0),
    accel: str = typer.Option("gpu", help="gpu | omp | cpu"),
    threads: int = typer.Option(4),
    seed: int = typer.Option(4928459),
    cluster: str = typer.Option(None, callback=_known_cluster, help="do not cure here: export the cure as a job bundle for this cluster profile "
                                           "(bond/react only); read it back with `molforge import-cure`"),
    partition: str = "", ntasks: int = 1, cpus_per_task: int = 1, gpus: int = 0,
    walltime: int = typer.Option(60, help="minutes (with --cluster)"),
    account: str = typer.Option("", help="the allocation the cure bundle is charged to (required with --cluster; "
                                         "named in the job script)"),
):
    """Amine + epoxy -> reaction templates from model compounds -> packed mixture -> cured network -> protocol."""
    from molforge.core.ff.resp import ChargeCancelled
    from molforge.core.ff.torsion_fit import fits_for
    from molforge.core.project import Project
    from molforge.core.react import crosslink as cl
    from molforge.core.react import network as nw
    from molforge.core.react import recipes

    if cluster and not account.strip():                # before any work: every job script names its allocation
        raise typer.BadParameter("name the allocation the cure bundle is charged to", param_hint="--account")
    proj = Project.create(directory)
    try:
        recipe = recipes.epoxy_amine(amine, epoxy, amine_model, epoxy_model)
        for n in recipe.notes:
            _log("note: " + n)
        prep = recipes.prepare(
            recipe, charges, proj.path(".molforge", "cache", "react"), _log,
            confirm=(lambda est: est.seconds <= max_qm_minutes * 60) if max_qm_minutes > 0 else None,
            cache=proj.path("structures", "react_models"), fits=fits_for(proj))
        cs = cl.CureSettings(T=cure_temperature, target=target, max_steps=int(max_ps * 1000), seed=seed, accel=accel,
                             threads=threads)
        names = list(recipe.monomers)
        if cluster:
            from molforge.core.remote.profile import ClusterProfile
            from molforge.core.remote.scheduler import Resources
            if engine != "bond/react":
                typer.echo("Only the bond/react engine can run as one cluster job; the scripted loop needs MolForge "
                           "between its LAMMPS runs.")
                raise typer.Exit(2)
            prof = ClusterProfile.load(cluster)
            rsrc = Resources(partition=partition, nodes=1, ntasks=ntasks, cpus_per_task=cpus_per_task, gpus=gpus,
                             walltime_min=walltime, account=account)
            b = recipes.export_cure_bundle(proj, prep, {names[0]: n_epoxy, names[1]: n_amine}, density, prof, rsrc, cs,
                                           charge_method=charges, log=_log)
            typer.echo(f"Cure bundle: {b.folder}")
            typer.echo(f"Follow {b.folder / 'README.txt'}, then: molforge import-cure {directory} {b.job.id}")
            return
        box, res = recipes.cure(prep, {names[0]: n_epoxy, names[1]: n_amine}, density,
                                proj.path(".molforge", "cache", "cure"), engine, cs, log=_log)
    except (recipes.RecipeError, cl.CureError, nw.NotClosed) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    except ChargeCancelled:
        typer.echo(f"Stopped: a molecule's estimate is above --max-qm-minutes {max_qm_minutes:g}. Molecules already "
                   f"done are kept in {directory}/structures/react_models.")
        raise typer.Exit(4) from None
    _log(f"cured with {engine} in {res.wall_s:.0f} s")
    _write_network(proj, res, temperature, npt_ps, density)
    typer.echo(f"Run it with: molforge run {directory}")



@app.command("dioxaborolane-network")
def dioxaborolane_network(
    directory: Path,
    chains: int = typer.Option(8, help="copolymer chains (PMMA V1: 8)"),
    units: int = typer.Option(153, help="units per chain (PMMA V1, Mn 22 kg/mol: 117 MMA + 36 pendant)"),
    pendant_fraction: float = typer.Option(36 / 153, help="fraction of pendant dioxaborolane units (V1: 3.3/1 MMA)"),
    crosslinkers: int = typer.Option(16, help="bis-dioxaborolane crosslinkers (2.2 wt %% for 8 V1 chains)"),
    density: float = typer.Option(1.0, help="g/cm3 to pack at; lower when the chains need it, NPT compresses it"),
    packing: str = typer.Option("auto", help="auto | melt | packmol: when the chains don't fit a Packmol box at "
                                             "--density, auto (with LAMMPS) places them whole at --melt-density and "
                                             "pushes them apart; packmol packs a dilute box"),
    melt_density: float = typer.Option(0.8, help="g/cm3 for the melt placement"),
    target: float = typer.Option(0.95, help="stop at this fraction of the crosslinker ends reacted"),
    cure_temperature: float = typer.Option(500.0, help="K, for the compression and the cure"),
    compress_ps: float = typer.Option(500.0, help="NPT at 1 atm before the first reaction"),
    max_ps: float = typer.Option(500.0, help="stop the cure after this much simulated time"),
    charges: str = typer.Option("resp", help="resp | gasteiger (preview only)"),
    max_qm_minutes: float = typer.Option(0.0, help="RESP: stop before any HF calculation whose estimate is above this"),
    seed: int = typer.Option(61453, help="the chains' sequences and shapes"),
    cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile: the cure runs there as one job bundle"),
    account: str = typer.Option(..., help="the allocation the cure bundle is charged to"),
    partition: str = "", ntasks: int = 16, gpus: int = 0,
    walltime: int = typer.Option(720, help="minutes"),
    replica: int = typer.Option(0, help="build replica network k (2, 3, ...) of the project's network instead: its "
                                        "builder again with seeds + k - 1, the same cure; import-cure stores it"),
):
    """The dioxaborolane vitrimer of ADR-0053 (Röttger 2017 PMMA V1): copolymer chains with pendant dioxaborolanes and
    bis-dioxaborolane crosslinkers, typed (GAFF2 with the accepted boron set), packed, and exported as a cure bundle
    (compression, then the metathesis cure; the released dioxaborolane removed on import). No connection is made;
    read it back with `molforge import-cure`."""
    from dataclasses import replace

    from molforge.core.ff.boron import BoronError
    from molforge.core.ff.resp import ChargeCancelled
    from molforge.core.project import Project
    from molforge.core.react import crosslink as cl
    from molforge.core.react import dioxaborolane as dx
    from molforge.core.react import network as nw
    from molforge.core.react import recipes
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    if not account.strip():
        raise typer.BadParameter("name the allocation the cure bundle is charged to", param_hint="--account")
    proj = Project.open(directory) if (directory / "molforge.toml").exists() else Project.create(directory)
    if replica:
        _dioxaborolane_replica(proj, replica, cluster, account, partition, ntasks, gpus, walltime)
        return
    try:
        if packing not in ("auto", "melt", "packmol"):
            raise typer.BadParameter("one of auto, melt, packmol", param_hint="--packing")
        b = dx.build(proj, chains, units, pendant_fraction, crosslinkers, charges, density, seed=seed, log=_log,
                     confirm=(lambda est: est.seconds <= max_qm_minutes * 60) if max_qm_minutes > 0 else None,
                     packing=packing, melt_density=melt_density)
        cs = cl.CureSettings(T=cure_temperature, target=target, max_steps=int(max_ps * 1000), seed=seed % 2 ** 31,
                             accel="cpu", threads=1, equil_steps=int(compress_ps * 1000))
        cs = replace(cs, equil_npt=True, equil_P=1.0)
        prof = ClusterProfile.load(cluster)
        rsrc = Resources(partition=partition, nodes=1, ntasks=ntasks, cpus_per_task=1, gpus=gpus,
                         walltime_min=walltime, account=account)
        bundle = recipes.export_cure_bundle(proj, b.prep, {"chains": chains, "crosslinker": crosslinkers},
                                            b.report["pack_density"], prof, rsrc, cs, charge_method=charges, log=_log,
                                            box=b.box, builder=dx.builder_record(
                                                chains, units, pendant_fraction, crosslinkers, charges, density,
                                                seed, 1234, packing, melt_density))
    except (dx.DioxaborolaneError, recipes.RecipeError, cl.CureError, nw.NotClosed, BoronError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    except ChargeCancelled:
        typer.echo(f"Stopped: a molecule's estimate is above --max-qm-minutes {max_qm_minutes:g}.")
        raise typer.Exit(4) from None
    r = b.report
    typer.echo(f"{r['atoms']} atoms: {chains} chains (Mn {r['mn_g_mol'] / 1000:.1f} kg/mol, pendant fraction "
               f"{r['pendant_fraction_drawn']:.3f}), {crosslinkers} crosslinkers ({r['crosslinker_wt_pct']:.2f} wt %)")
    typer.echo(f"Cure bundle: {bundle.folder}")
    typer.echo(f"Follow {bundle.folder / 'README.txt'}, then: molforge import-cure {directory} {bundle.job.id}")


def _dioxaborolane_replica(proj, k: int, cluster: str, account: str, partition: str, ntasks: int, gpus: int,
                           walltime: int) -> None:
    """``dioxaborolane-network --replica k``: replica k's network as a cure bundle, from the project's network's
    builder record (ADR-0053)."""
    from molforge.core import workflow as wf
    from molforge.core.protocol import networks as nets
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    spec = wf.network_spec(proj)
    if k < 2 or not spec or not spec.get("prebuilt"):
        typer.echo("--replica needs k >= 2 and a project whose network came back from a dioxaborolane-network cure "
                   "(import-cure)")
        raise typer.Exit(2)
    data = proj.path("system", "data.network")                      # the names import-cure writes
    params = proj.path("forcefield", "network.params")
    if not data.exists() or not params.exists():
        typer.echo("the project's network files are missing (system/data.network, forcefield/network.params)")
        raise typer.Exit(2)
    rsrc = Resources(partition=partition, nodes=1, ntasks=ntasks, cpus_per_task=1, gpus=gpus, walltime_min=walltime,
                     account=account)
    try:
        b = nets.export_cure(proj, spec, k, ClusterProfile.load(cluster), rsrc, data.name, params.name, log=_log)
    except nets.NetworkError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    typer.echo(f"Replica {k}'s cure bundle: {b.folder}")
    typer.echo(f"Follow {b.folder / 'README.txt'}, then: molforge import-cure {proj.root} {b.job.id}")

def _write_network(proj, res, temperature: float, npt_ps: float, density: float) -> None:
    """Report a cure and write the cured network into the project (data file, parameters, protocol)."""
    from molforge.core import workflow as wf
    from molforge.core.react import network as nw
    net = res.system
    name = "network"
    net.name = name
    _log(f"conversion {res.conversion:.3f} ({res.reactions}), amines {nw.amine_census(net)}, "
         f"net charge {net.net_charge():+.2e} e")
    for kind, c in res.topology_check.items():
        if c.get("same_up_to_outer_order") and not c["identical"]:
            _log(f"note: {kind}: LAMMPS wrote the same terms as a rebuild from the bonds, but in some the two outer "
                 "atoms of the same type are in the other order; the rebuilt (AMBER) order is used")
        elif not c.get("ok", c["identical"]):
            _log(f"WARNING: {kind} written by LAMMPS differ from a rebuild from the bonds "
                 f"({c['lammps']} vs {c['rebuilt']}); the rebuilt topology is used")
    for n in res.notes:
        _log("note: " + n)
    prot = wf.default_protocol(net, f"data.{name}", f"{name}.params", T=temperature, nvt_steps=10000,
                               npt_steps=int(npt_ps * 1000), log=_log)
    files = wf.write_project_files(proj, net, net, prot, box_info={"count": 1, "density": density, "box_length": 0.0,
                                                                  "min_d": 0.0})
    for f in (files.data, files.params, files.protocol):
        _log(f"wrote {f.relative_to(proj.root)}")


@app.command(name="adopt-final")
def adopt_final(directory: Path, job_id: str,
                replica: int = typer.Option(1, help="2, 3, ...: store it as that replica's starting state instead "
                                                    "of making it the project's box")):
    """Make a finished job's final configuration (final.data) the project's box: positions, cell and image flags,
    with types, charges and bonds unchanged. Use it after equilibrating a melt or a glass, so that property
    protocols start from it. A job run on a cluster must be copied back into results/<job id>/ first. With
    --replica k (k >= 2), the configuration becomes replica k's starting state and the project's box is left
    alone: equilibrate one melt per replica and each replica of a property protocol starts from its own."""
    from molforge.core import workflow as wf
    from molforge.core.project import Project
    from molforge.core.protocol.networks import NetworkError
    try:
        wf.adopt_final(Project.open(directory), job_id, log=_log, replica=replica)
    except (wf.AdoptError, NetworkError, KeyError) as e:
        typer.echo(str(e).strip("'\""))
        raise typer.Exit(2) from None


@app.command(name="potential-assign")
def potential_assign(directory: Path, files: list[Path] = typer.Argument(..., help="the potential's files (a "  # noqa: B008
                                                                                     "ReaxFF ffield [+ control], an "
                                                                                     "EAM file, a MACE model, ...)"),
                     kind: str = typer.Option("", help="reaxff, eam/alloy, mace, ... (default: from the files)"),
                     name: str = typer.Option("", help="the potential's name in the library"),
                     source: str = typer.Option("", help="where the files came from"),
                     citation: str = typer.Option("", help="the paper the parameters come from"),
                     temperature: float = typer.Option(298.15, help="K, for the protocol written for the box"),
                     equil_ps: float = typer.Option(10.0, help="ps of NVT and of NPT in that protocol"),
                     trust: bool = typer.Option(False, "--trust", help="import a model file that runs code when "
                                                "loaded (MACE, fairchem) and is not on your trusted list yet")):
    """Give the project's box an ML or many-body potential (the window's Force Field › Potential): the files go into
    the potential library (once), every atom gets its element's type, the box's data file and the potential's
    include are written, with a minimise → NVT → NPT protocol for it (ReaxFF: 0.25 fs, 25 fs thermostat and 250 fs
    barostat damping). Bonds are kept for analysis; the potential ignores them. Property protocols such as
    reaxff_pyrolysis then run on it."""
    from molforge.core import potentials
    from molforge.core import session as sess
    from molforge.core import workflow as wf
    from molforge.core.ff import plugins
    from molforge.core.project import Project
    proj = Project.open(directory)
    st = sess.load(proj)
    box = st.box if st.box is not None else st.molecule
    if box is None:
        typer.echo(f"{directory} has no system to assign a potential to")
        raise typer.Exit(2)
    try:
        pot = potentials.library.add(files, kind or None, name=name, source=source, citation=citation, trust=trust)
    except potentials.library.PotentialError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    except Exception as e:
        from molforge.core import trust as _trust
        if not isinstance(e, _trust.Untrusted):
            raise
        typer.echo(str(e))
        raise typer.Exit(2) from None
    issues = plugins.get("potential").assign(box, pot)
    for sev, msg in issues:
        _log(f"{sev}: {msg}")
    if any(sev == "error" for sev, _ in issues):
        raise typer.Exit(1)
    mol = st.molecule if st.molecule is not None else box
    nm = mol.name
    reax = pot.kind == "reaxff"
    dt = 0.25 if reax else 1.0
    steps = int(round(equil_ps * 1000.0 / dt))
    prot = wf.default_protocol(box, f"data.{nm}", wf.params_name(box, nm), T=temperature, nvt_steps=steps,
                               npt_steps=steps, log=_log)
    for stg in prot.stages():
        if stg.kind in ("nvt", "npt"):
            stg.params["timestep"] = dt
            stg.params["dump_every"] = 0
            if reax:
                stg.params["Tdamp"] = 25.0
                stg.params["thermo_every"] = 4000
                if stg.kind == "npt":
                    stg.params["Pdamp"] = 250.0
    out = wf.write_project_files(proj, mol, box, prot, box_info=st.box_info or None)
    _log(f"{pot.name} ({pot.kind_obj.title}, sha256 {pot.sha256[:12]}) assigned to {box.name} ({box.n_atoms} atoms, "
         f"elements {' '.join(pot.elements)}); citation: {pot.citation or 'not stated'}")
    for f in (out.data, out.params, out.protocol):
        _log(f"wrote {f.relative_to(proj.root)}")


@app.command(name="import-cure")
def import_cure(directory: Path, job_id: str,
                source: Path = typer.Option(None, "--from", help="the folder copied back from the cluster "  # noqa: B008
                                                                 "(default: results/<job id>/ in the project)"),
                temperature: float = typer.Option(298.15, help="K, for the protocol written for the cured network"),
                npt_ps: float = typer.Option(200.0)):
    """Read back a cure that ran on the cluster from a bundle: the cured network becomes the project's system (a
    replica network's cure is stored as that replica's network instead)."""
    from molforge.core.project import Project
    _import_cure_job(Project.open(directory), directory, job_id, source, temperature, npt_ps)


def _import_cure_job(proj, directory: Path, job_id: str, source: Path | None, temperature: float = 298.15,
                     npt_ps: float = 200.0) -> None:
    """A cure bundle copied back, as the Jobs page imports it: a replica network's cure (exported from Replica
    networks) is stored as that replica's network and the project's own network is left alone; any other cure
    becomes the project's system. Until 2026-12-07 import-results read a cure as an ordinary job (no network stored),
    and import-cure made a replica's network the project's."""
    from molforge.core.protocol import networks
    from molforge.core.react import crosslink as cl
    from molforge.core.react import network as nw
    from molforge.core.react import recipes
    from molforge.core.remote import bundle as rb
    try:
        out = networks.import_cure(proj, job_id, source, log=_log)
    except (recipes.RecipeError, cl.CureError, nw.NotClosed, rb.NoResults, KeyError, FileNotFoundError) as e:
        typer.echo(str(e).strip("'\""))
        raise typer.Exit(2) from None
    typer.echo(f"job {job_id}: {out['status']}")
    if out.get("replica_network"):
        e = networks.entry(proj, out["replica_network"])
        typer.echo(f"stored as the network of replica {out['replica_network']}" + (f": {e['source']}" if e else
                   " (not stored: the job did not complete)"))
        if e is None:
            raise typer.Exit(1)
        return
    if out["status"] != "completed":
        typer.echo("the cure did not complete; the project's network is unchanged")
        raise typer.Exit(1)
    _, res = out["cure"]
    _write_network(proj, res, temperature, npt_ps, 0.0)
    typer.echo(f"Run it with: molforge run {directory}")


@app.command()
def run(directory: Path, protocol: str = typer.Option(None, help="protocol file in protocol/ (default: the only one)"),
        accel: str = "gpu", threads: int = 4,
        replicas: int = typer.Option(0, help="replicas with different velocity seeds (0 = default: 3 for property "
                                              "protocols such as density, else 1)"),
        same_network: bool = typer.Option(False, help="for a crosslinked network: run every replica on the same network (default: each replica after the first builds its own network)")):
    """Stage the current (possibly hand-edited) files as a new job and run it locally."""
    from molforge.core import workflow as wf
    from molforge.core.project import Project
    from molforge.core.protocol.script import Protocol, Settings

    proj = Project(Path(directory))
    cands = sorted(proj.path("protocol").glob("in.*"))
    pf = proj.path("protocol", protocol) if protocol else (cands[0] if len(cands) == 1 else None)
    if pf is None:
        typer.echo(f"choose a protocol with --protocol: {[c.name for c in cands]}")
        raise typer.Exit(2)
    p = Protocol.from_script(pf.read_text(encoding="utf-8"), _protocol_ctx(proj))
    if not isinstance(p.settings, Settings):
        typer.echo("the settings block was hand-edited beyond recognition; cannot locate data/params files")
        raise typer.Exit(2)
    _log(f"protocol {pf.name}: {len(p.stages())} recognised stages, "
         f"{sum(1 for b in p.blocks if b.kind == 'raw')} raw blocks, {p.simulated_time_ps():.1f} ps of MD")
    files = wf.ProjectFiles(proj.path("system", p.settings.data_file), proj.path("forcefield", p.settings.params_file),
                            pf, proj.path("structures"))
    n = replicas or wf.default_replicas(pf.read_text(encoding="utf-8"))
    if n > 1:
        try:
            summ = wf.run_replicas(proj, files, n=n, accel=accel, threads=threads, log=_log,
                                   rebuild_network=not same_network)
        except wf.PreviewChargesError as e:
            typer.echo(str(e))
            raise typer.Exit(4) from e
        _log(f"replica group {summ['group_id']}: " + summ.get("text", "no replica completed"))
        if "text" not in summ:
            raise typer.Exit(5)
        return
    job, r, v = wf.run_local(proj, files, accel=accel, threads=threads, log=_log)
    _run_ended(job, r)


def _run_ended(job, r) -> None:
    """After a local run: its density, or exit code 5 when LAMMPS stopped with an error (or the dry run failed)."""
    if r is None or r.returncode != 0 or r.errors:
        why = "; ".join(r.errors) if r is not None and r.errors else "see the log"
        typer.echo(f"job {job.id}: the run failed ({why}); its log is {job.dir / 'log.lammps'}")
        raise typer.Exit(5)
    _analyze(job.dir)


@app.command()
def analyze(job_dir: Path, reference: float = typer.Option(None, help="reference density (g/cm3) to draw")):
    """Density vs time: CSV + PNG next to the job's log.lammps."""
    _analyze(job_dir, reference)


def _analyze(job_dir: Path, reference: float | None = None) -> None:
    """Plain helper (commands must not call each other: Typer defaults are OptionInfo objects)."""
    from molforge.core.analysis.thermo import block_average, export_csv, plot, series

    log = Path(job_dir) / "log.lammps"
    s = series(log, "Density")
    if not len(s.value):
        typer.echo("no Density column in the log")
        raise typer.Exit(1)
    csv_p = export_csv([s], Path(job_dir) / "density.csv")
    png = plot(s, Path(job_dir) / "density.png", "density (g/cm3)", reference)
    mean, sd = block_average(s)
    _log(f"density: final {s.value[-1]:.4f}, mean of last half {mean:.4f} +/- {sd:.4f} g/cm3")
    _log(f"wrote {csv_p} and {png}")


@app.command()
def jobs(directory: Path, refresh: bool = typer.Option(False, help="ask each cluster's scheduler about unfinished jobs"),
         bundles: bool = typer.Option(False, help="also ask about the job bundles not yet fetched, submitted from "
                                                  "MolForge or by hand (signs in with your cluster profile)")):
    """List jobs from the project's SQLite job database. With --bundles, also the multi-job bundles (sorption,
    solvation, water) under the folder's bundles/, which the folder need not be a project to hold."""
    from molforge.core.project import Project
    from molforge.core.remote import multibundle as mb

    if not (Path(directory) / "molforge.toml").is_file():
        if bundles and mb.find(directory):
            _check_multi(Path(directory))
            return
        typer.echo(f"{directory} is not a MolForge project and holds no job bundles")
        raise typer.Exit(2)
    proj = Project.open(Path(directory))
    if refresh:
        from molforge.core.remote import jobs as rj
        for u in rj.refresh_all(proj, _cluster_session, log=_log):
            _log(f"{u.job_id}: {u.previous} -> {u.status}")
    if bundles:
        from molforge.core.remote import bundle as rb
        sessions = {}
        found = rb.check_bundles(proj, lambda a: sessions.setdefault(a, _cluster_session(a)), log=_log)
        if mb.unfetched(proj.root):
            _check_multi(proj.root, sessions)
        elif not found:
            typer.echo("no job bundles waiting to be fetched in this project")
    for j in proj.jobs():
        summ = json.loads(j["summary"]) if j.get("summary") else {}
        where = j.get("profile") or "local"
        prov = json.loads(j["provenance"]) if j.get("provenance") else {}
        if prov.get("dft"):                           # a CP2K job: its energy, not a density (ADR-0045)
            runs = (summ.get("dft") or {}).get("runs") or {}
            es = [r.get("energy_eV") for r in runs.values() if r.get("energy_eV") is not None]
            last = f"CP2K {prov['dft'].get('task')}, " + (f"E {es[-1]:.4f} eV" if es else ("no energy" if j["status"] in ("completed", "failed", "cancelled", "timeout") else "no energy yet"))
        else:
            last = f"density {summ.get('final_density')}"
        typer.echo(f"{j['id']}  {j['status']:<11} {j['name']:<12} {where:<10} input {str(j['input_hash'])[:12]}  "
                   f"{last}")


# --------------------------------------------------------------------------- clusters (ADR-0018)
cluster_app = typer.Typer(help="Cluster profiles: add, detect, record probes, list", no_args_is_help=True)
app.add_typer(cluster_app, name="cluster")


class _TerminalPrompter:
    """Interactive prompts for the CLI. Secrets are read without echo and never printed or logged."""

    def confirm_host_key(self, host, port, key_type, fingerprint):
        typer.echo(f"The authenticity of host '{host}' (port {port}) can't be established.\n"
                   f"{key_type} key fingerprint is {fingerprint}.")
        return typer.confirm("Trust this host and remember its key?", default=False)

    def ask_password(self, user, host, prompt):
        return typer.prompt(prompt, hide_input=True)

    def ask_kbdint(self, host, name, instructions, prompts):
        if name or instructions:
            typer.echo("\n".join(x for x in (name, instructions) if x))
        return [typer.prompt(p.rstrip(": "), hide_input=not echo) for p, echo in prompts]

    def ask_passphrase(self, key_path):
        return typer.prompt(f"Passphrase for {key_path}", hide_input=True)


def _cluster_session(alias: str):
    from molforge.core.remote.connection import session_for
    from molforge.core.remote.profile import ClusterProfile
    return session_for(ClusterProfile.load(alias), _TerminalPrompter())


@cluster_app.command("clean")
def cluster_clean(directory: Path, job_id: str, yes: bool = typer.Option(False, "--yes", help="remove it; without "
                                                                           "this, only list what would be removed")):
    """Remove a finished job's folder from the cluster once its results are here (ADR-0056 E2). Refused unless the
    folder is the job's own (<job area>/<job id>), the job has finished and every file except checkpoints is
    already copied to results/<job id>/. Without --yes it lists what would go, and removes nothing."""
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.profile import ClusterProfile
    proj = Project.open(directory)
    row = next((j for j in proj.jobs() if j["id"] == job_id), None)
    if row is None or not row.get("profile"):
        typer.echo(f"{job_id}: no such cluster job")
        raise typer.Exit(2)
    prof = ClusterProfile.load(row["profile"])
    s = _cluster_session(row["profile"])
    try:
        plan = rb.plan_remote_clean(proj, s, job_id, prof)
        ck = plan["checkpoints"]
        typer.echo(f"{prof.alias}:{plan['remote_dir']}: {plan['files']} file(s), all copied here"
                   + (f"; {len(ck)} checkpoint(s) that exist only there: {', '.join(ck[:5])}" if ck else ""))
        if not yes:
            typer.echo("nothing removed; run again with --yes to remove it")
            return
        rb.clean_remote(proj, s, job_id, prof, log=_log)
    except rb.CleanRefused as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    finally:
        s.close()


@cluster_app.command("upload-checkpoint")
def cluster_upload_checkpoint(alias: str, potential: str = typer.Argument(..., help="the fairchem checkpoint: its "
                                                                                  "name or the start of its sha256")):
    """Put a fairchem model checkpoint (UMA) in the cluster's one copy, <job area>/checkpoints/<sha256>.pt, which
    fairchem bundles read instead of carrying the file. Signs in with your cluster profile; skipped when a file of
    the same size is there. molforge submit-bundle does this for you the first time."""
    from molforge.core.potentials import fc_chain, library
    from molforge.core.remote.profile import ClusterProfile
    pots = [p for p in library.list_all() if p.kind == "fairchem" and (potential == p.name or
                                                                        p.sha256.startswith(potential))]
    if len(pots) != 1:
        typer.echo(f"{len(pots)} fairchem potentials match {potential!r}: "
                   + (", ".join(p.label() for p in pots) or "import one in the Potential Manager"))
        raise typer.Exit(2)
    try:
        dest, sent = fc_chain.upload_checkpoint(_cluster_session(alias), ClusterProfile.load(alias), pots[0], _log)
    except fc_chain.FcChainError as e:
        typer.echo(str(e))
        raise typer.Exit(1) from e
    typer.echo(f"{'uploaded' if sent else 'already there'}: {alias}:{dest}")


@cluster_app.command("add")
def cluster_add(alias: str, host: str = typer.Option(...), user: str = typer.Option(...), port: int = 22,
                jump: list[str] = typer.Option([], help="jump host as user@host[:port]; repeat for a chain"),  # noqa: B008
                generate_key: bool = typer.Option(True, help="create an ed25519 key and install it on the cluster"),
                key: Path = typer.Option(None, help="use this existing private key instead of generating one"),  # noqa: B008
                lammps_module: str = typer.Option(None, help="module to probe for LAMMPS (default: first found)")):
    """Add a cluster: connect (password/MFA), install a key, auto-detect, save the profile."""
    from molforge.core.remote import detect, keys
    from molforge.core.remote.connection import RemoteSession
    from molforge.core.remote.profile import ClusterProfile, Hop

    hops = []
    for j in jump:
        u, _, hp = j.rpartition("@")
        h, _, pt = hp.partition(":")
        hops.append(Hop(h, int(pt or 22), u or user))
    prof = ClusterProfile(alias=alias, host=host, user=user, port=port, jump=hops, auth="password")
    s = RemoteSession(prof, _TerminalPrompter())
    s.connect()
    _log(f"connected to {host}")
    if key or generate_key:
        kp = Path(key) if key else keys.generate(alias, typer.prompt("Passphrase for the new key (empty for none)",
                                                                     default="", hide_input=True) or None)[0]
        pub = keys.public_key_of(kp)
        _log("public key " + ("added to" if keys.install(s, pub) else "already in") + " ~/.ssh/authorized_keys")
        prof.auth, prof.key_path = "key", str(kp)
    detect.detect(s, prof, lammps_module)
    for n in prof.notes:
        _log("note: " + n)
    path = prof.save()
    _log(f"saved {path}")
    if prof.auth == "key":
        ok = keys.verify_key_login(prof, _TerminalPrompter())
        _log("key-only login works" if ok else "key-only login was refused (the cluster may require MFA on every login)")
    s.close()


@cluster_app.command("detect")
def cluster_detect(alias: str, lammps_module: str = typer.Option(None),
                   record: bool = typer.Option(False, help="also save the raw probe outputs (for test fixtures)")):
    """Re-run auto-detection for a saved profile."""
    from molforge.core.remote import detect
    s = _cluster_session(alias)
    prof = detect.detect(s, s.profile, lammps_module)
    for n in prof.notes:
        _log("note: " + n)
    _log(f"saved {prof.save()}")
    if record:
        _record(s, alias)


@cluster_app.command("record")
def cluster_record(alias: str):
    """Run the detection probes and save their raw outputs to ~/.molforge/probes/ (no secrets are sent or kept).
    Share that file to turn your cluster's real outputs into MolForge test fixtures."""
    from molforge.core.remote import detect
    s = _cluster_session(alias)
    detect.detect(s, s.profile)
    _record(s, alias)


def _record(s, alias: str) -> None:
    import datetime

    from molforge.core.remote.profile import molforge_home
    out = molforge_home() / "probes" / f"{alias}-{datetime.datetime.now():%Y%m%d-%H%M%S}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps([{"command": r.command, "exit": r.exit_status, "stdout": r.stdout, "stderr": r.stderr}
                               for r in s.transcript], indent=1), encoding="utf-8")
    _log(f"recorded {len(s.transcript)} probe outputs to {out} (review before sharing: it contains host and module names)")


@cluster_app.command("list")
def cluster_list():
    """List saved cluster profiles."""
    from molforge.core.remote.profile import list_profiles
    for p in list_profiles():
        typer.echo(f"{p.label()}  LAMMPS {p.lammps.version or '?'} {','.join(p.lammps.accelerators)}  workdir {p.workdir}")


# ------------------------------------------------------------------ LAMMPS environments (no connection; 2026-11-25)
@cluster_app.command("env-list")
def cluster_env_list(alias: str):
    """The cluster's LAMMPS environments (module builds, conda environments, custom binaries)."""
    from molforge.core.remote.profile import ClusterProfile
    p = ClusterProfile.load(alias)
    default = p.env().name
    for e in p.envs():
        typer.echo(("* " if e.name == default else "  ") + e.label())
        li = e.lammps
        if li.packages:
            typer.echo(f"      {len(li.packages)} packages; launcher {li.launcher or 'none'} "
                       f"{' '.join(li.launcher_args)}; MACE routes: {', '.join(e.mace_routes) or 'none'}")
        for n in e.notes:
            typer.echo(f"      note: {n}")


@cluster_app.command("env-probe")
def cluster_env_probe(alias: str, name: str,
                      kind: str = typer.Option("conda", help="module | conda | custom"),
                      prefix: str = typer.Option("", help="conda: the environment's path"),
                      exe: str = typer.Option("lmp", help="the LAMMPS binary (name on PATH, or a path)"),
                      setup: list[str] = typer.Option(None, help="a line before activation, e.g. "  # noqa: B008
                                                      "\"module load cuda/12.1.1\" (repeatable)"),
                      account: str = typer.Option("", help="allocation for the GPU-node probe job"),
                      out: Path = typer.Option(None, help="folder (default: the profile's <alias>.envs/<name>/)")):  # noqa: B008
    """Write the probe script for an environment (and a GPU-node job for it). You run it on the cluster."""
    from molforge.core.remote import envprobe
    from molforge.core.remote.profile import ClusterProfile, LammpsEnv, LammpsInstall
    p = ClusterProfile.load(alias)
    try:
        env = p.env(name)
    except KeyError:
        env = LammpsEnv(name, kind, LammpsInstall(exe=exe), conda_prefix=prefix, setup=list(setup or []))
    folder = out or p.env_dir() / name
    folder.mkdir(parents=True, exist_ok=True)
    sh = folder / f"{envprobe.probe_name(env)}.sh"
    sh.write_text(envprobe.probe_script(env), encoding="utf-8", newline="\n")
    typer.echo(f"probe script: {sh}")
    if account:
        job = folder / f"{envprobe.probe_name(env)}.slurm"
        job.write_text(envprobe.probe_job(env, p, account), encoding="utf-8", newline="\n")
        typer.echo(f"GPU-node job: {job} (charged to {account})")
    typer.echo(f"On the cluster: bash {sh.name} > {envprobe.probe_name(env)}.txt 2>&1   (or sbatch the .slurm file); "
               f"then: molforge cluster env-import {alias} <that .txt>")


@cluster_app.command("env-import")
def cluster_env_import(alias: str, probe_output: Path, default: bool = typer.Option(False, help="make it the default"),
                       fixture: Path = typer.Option(None, help="also write an anonymised copy here (test fixture)")):  # noqa: B008
    """Read a probe's output into the cluster profile."""
    from molforge.core.remote import envprobe
    from molforge.core.remote.profile import ClusterProfile
    p = ClusterProfile.load(alias)
    text = probe_output.read_text(encoding="utf-8", errors="replace")
    try:
        env = envprobe.import_probe(p, text, default=default)
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    typer.echo(env.label())
    typer.echo(f"  {len(env.lammps.packages)} packages, git {env.lammps.git or '?'}; MPI {env.mpi.get('impl')} "
               f"({'conda' if env.mpi.get('from_conda') else 'system'}) -> launcher {env.lammps.launcher or 'none'} "
               f"{' '.join(env.lammps.launcher_args)}; CUDA arch {', '.join(env.cuda_arch) or '?'}; "
               f"MACE routes {', '.join(env.mace_routes) or 'none'}; conda export {env.conda_export_sha256[:12] or '-'}")
    for n in env.notes:
        typer.echo(f"  note: {n}")
    if fixture:
        fixture.write_text(envprobe.anonymise(text, p), encoding="utf-8", newline="\n")
        typer.echo(f"anonymised copy: {fixture}")


@cluster_app.command("env-survey")
def cluster_env_survey(alias: str, name: str, folder: str = typer.Argument(..., help="the build's folder on the cluster")):
    """Write a read-only survey of a LAMMPS you already built on the cluster. You run it on a login node."""
    from molforge.core.remote import envsurvey
    from molforge.core.remote.profile import ClusterProfile
    if not folder.startswith("/"):
        # Git Bash rewrites /work/... into C:/Program Files/Git/work/... before MolForge sees it (2026-11-25)
        typer.echo(f"{folder!r} is not a cluster path (it must start with /). From Git Bash, run with "
                   "MSYS_NO_PATHCONV=1 so the path is not turned into a Windows one")
        raise typer.Exit(2)
    p = ClusterProfile.load(alias)
    d = p.env_dir() / name
    d.mkdir(parents=True, exist_ok=True)
    sh = d / f"survey_{name}.sh"
    sh.write_text(envsurvey.survey_script(name, folder), encoding="utf-8", newline="\n")
    typer.echo(f"survey script: {sh}\nOn a login node: bash {sh.name} > survey_{name}.txt 2>&1; then: "
               f"molforge cluster env-from-survey {alias} <that .txt> --account ALLOCATION")


@cluster_app.command("env-from-survey")
def cluster_env_from_survey(alias: str, survey_output: Path,
                            account: str = typer.Option(..., help="allocation for the GPU-node probe job")):
    """Read a survey's output: propose the environment (planned) and write its probe and GPU-node probe job."""
    from molforge.core.remote import envprobe, envsurvey
    from molforge.core.remote.profile import ClusterProfile
    p = ClusterProfile.load(alias)
    conda = next((m for m in p.modules.get("python", []) if m.startswith("conda/")), "")
    try:
        env, info = envsurvey.parse_survey(survey_output.read_text(encoding="utf-8", errors="replace"),
                                           f"module load {conda}" if conda else "")
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    p.set_env(env)
    p.save()
    d = p.env_dir() / env.name
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{envprobe.probe_name(env)}.sh").write_text(envprobe.probe_script(env), encoding="utf-8", newline="\n")
    (d / f"{envprobe.probe_name(env)}.slurm").write_text(envprobe.probe_job(env, p, account), encoding="utf-8",
                                                         newline="\n")
    typer.echo(env.label())
    typer.echo(f"  binary {env.lammps.exe}; setup: {'; '.join(env.setup) or 'none'}; packages "
               f"{' '.join(env.lammps.packages) or '?'}; CUDA arch {', '.join(env.cuda_arch) or '?'}; "
               f"MACE routes {', '.join(env.mace_routes) or '?'}")
    for n in env.notes:
        typer.echo(f"  note: {n}")
    typer.echo(f"probe: {d / (envprobe.probe_name(env) + '.sh')} and .slurm (charged to {account})")


@cluster_app.command("env-default")
def cluster_env_default(alias: str, name: str):
    """Make an environment the profile's default."""
    from molforge.core.remote.profile import ClusterProfile
    p = ClusterProfile.load(alias)
    p.set_env(p.env(name), default=True)
    p.save()
    typer.echo(f"default LAMMPS environment of {alias}: {name}")


@cluster_app.command("env-build")
def cluster_env_build(alias: str, name: str,
                      route: str = typer.Option("mace-libtorch", help="mace-libtorch | mace-mliap | none | python-cpu (the "
                                                                 "NCMC worker) | fairchem (UMA through lmp_fc); "
                                                                 "the last two: accelerator none"),
                      accelerator: str = typer.Option("kokkos-cuda", help="kokkos-cuda | gpu-cuda | none"),
                      cuda_arch: str = typer.Option("sm_80", help="sm_80 for A100"),
                      package: list[str] = typer.Option(None, help="extra package, e.g. ML-PACE (repeatable)"),  # noqa: B008
                      prefix: str = typer.Option("", help="environment path (default: <job area>/envs/<name>)"),
                      toolchain: str = typer.Option("modules", help="modules (the cluster's compiler, MPI, CUDA) | "
                                                                    "conda (all from conda-forge; mace-mliap only)"),
                      compiler_module: str = typer.Option("", help="modules toolchain: the C/C++ compiler module"),
                      mpi_module: str = typer.Option("", help="modules toolchain: the MPI module (default: the "
                                                              "profile's loaded one)"),
                      cuda_module: str = typer.Option("", help="modules toolchain: the CUDA module (default: the "
                                                               "profile's module for the route's CUDA)"),
                      host_arch: str = typer.Option("", help="Kokkos host architecture, e.g. ICELAKE (optional)"),
                      account: str = typer.Option(..., help="allocation for the build and probe jobs")):
    """Write a build kit (conda environment file, build script, probe, LAMMPS licence notice). You run it."""
    from molforge.core.remote import buildenv
    from molforge.core.remote.profile import ClusterProfile
    p = ClusterProfile.load(alias)
    try:
        k = buildenv.write_kit(buildenv.BuildSpec(name, route, accelerator, cuda_arch, list(package or []),
                                                  prefix=prefix, cuda_module=cuda_module, toolchain=toolchain,
                                                  compiler_module=compiler_module, mpi_module=mpi_module,
                                                  host_arch=host_arch), p, account)
    except buildenv.BuildError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    typer.echo(f"kit: {k['folder']} ({', '.join(k['files'])})")
    typer.echo(f"environment {k['spec'].prefix}; projected: build at most {k['build_su']} SU, probe at most "
               f"{k['probe_su']} SU ({account}); README.txt has the commands")


def _protocol_ctx(proj) -> dict:
    from molforge.core.workflow import project_protocol_ctx
    return project_protocol_ctx(proj)


def _protocol_files(proj, protocol: str | None):
    """The project's protocol (the only one, or the named one) with its data and parameter files."""
    from molforge.core import workflow as wf
    from molforge.core.protocol.script import Protocol, Settings
    cands = sorted(proj.path("protocol").glob("in.*"))
    pf = proj.path("protocol", protocol) if protocol else (cands[0] if len(cands) == 1 else None)
    if pf is None:
        typer.echo(f"choose a protocol with --protocol: {[c.name for c in cands]}")
        raise typer.Exit(2)
    p = Protocol.from_script(pf.read_text(encoding="utf-8"), _protocol_ctx(proj))
    if not isinstance(p.settings, Settings):
        typer.echo("the settings block was hand-edited beyond recognition; cannot locate data/params files")
        raise typer.Exit(2)
    return wf.ProjectFiles(proj.path("system", p.settings.data_file),
                           proj.path("forcefield", p.settings.params_file), pf, proj.path("structures")), pf


@app.command()
def bundle(directory: Path, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
           protocol: str = typer.Option(None), partition: str = "", nodes: int = 1, ntasks: int = 1,
           cpus_per_task: int = 1, gpus: int = 0, walltime: int = typer.Option(60, help="minutes"),
           account: str = typer.Option(..., help="the allocation the job is charged to (named in the job script)"),
           env: str = typer.Option("", help="the cluster's LAMMPS environment (default: the profile's; see "
                                            "molforge cluster env-list)"),
           replicas: int = typer.Option(0, help="replica jobs (0 = default: 3 for property protocols, else 1)"),
           same_network: bool = typer.Option(False, help="for a crosslinked network: run every replica on the same network (default: each replica after the first builds its own network)"),
           fc_task: str = typer.Option(None, help="fairchem model (UMA): its task (default: the only one, else omol)"),
           fc_charge: int = typer.Option(0, help="fairchem model, omol task: the system's total charge"),
           fc_spin: int = typer.Option(1, help="fairchem model, omol task: the spin multiplicity 2S+1"),
           fc_precision: str = typer.Option("tf32", help="fairchem model: tf32 (production; its 50 ps NVE check "
                                                         "conserved energy) or fp32 (validation runs)"),
           fc_execution_mode: str = typer.Option(None, help="fairchem model: its backend (default: fairchem's "
                                                            "choice; 'general' works everywhere)"),
           fc_activation_checkpointing: bool = typer.Option(None, "--fc-activation-checkpointing/"
                                                            "--no-fc-activation-checkpointing",
                                                            help="fairchem model: activation checkpointing, much "
                                                            "less GPU memory, about 3.5x slower (default: automatic, "
                                                            "on above 3,072 atoms)")):
    """Export the current protocol as a job bundle (inputs, job script, submit.sh, README.txt) that you
    upload and submit yourself. MolForge makes no connection. A system on a fairchem model (UMA) is written as
    lmp_fc stages run in order in one job (ADR-0050): give it a GPU and the cluster's fairchem environment."""
    from molforge.core import workflow as wf
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote import jobs as rj
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources

    proj = Project.open(Path(directory))
    files, pf = _protocol_files(proj, protocol)
    n = replicas or wf.default_replicas(pf.read_text(encoding="utf-8"))
    res = Resources(partition=partition, nodes=nodes, ntasks=ntasks, cpus_per_task=cpus_per_task, gpus=gpus,
                    walltime_min=walltime, account=account, env=env)
    from molforge.core.potentials import fc_chain
    fc = None
    if fc_chain.potential_of_files(files) is not None:
        try:
            fc = fc_chain.options_for(fc_chain.potential_of_files(files), fc_task, fc_charge, fc_spin, fc_precision,
                                      execution_mode=fc_execution_mode,
                                      activation_checkpointing=fc_activation_checkpointing)
        except fc_chain.PotentialError as e:
            typer.echo(f"not exported: {e}")
            raise typer.Exit(2) from e
    try:
        out = rb.export_files(proj, files, ClusterProfile.load(cluster), res, pf.name.split(".", 1)[-1],
                              replicas=n, log=_log, rebuild_network=not same_network, fairchem=fc)
    except fc_chain.PotentialError as e:
        typer.echo(f"not exported: {e}")
        raise typer.Exit(2) from e
    except rj.CompatibilityError as e:
        typer.echo(f"not exported: {e}")
        raise typer.Exit(3) from e
    except wf.PreviewChargesError as e:
        typer.echo(str(e))
        raise typer.Exit(4) from e
    for b in out:
        typer.echo(f"{b.job.id}: {b.folder}")
    typer.echo("Each folder has a README.txt with the commands to upload, submit, watch and copy back.")


def _typed_molecule(directory: Path | None, smiles: str | None, which: str = "box"):
    """A typed molecule or box: from a SMILES (typed here with GAFF2, analogs allowed), or a project's saved box
    (a cured network keeps its network type set) or molecule."""
    if smiles:
        from molforge.core.build.rdkit_bridge import from_smiles
        from molforge.core.ff.gaff import assign_gaff
        s = from_smiles(smiles, "molecule")
        assign_gaff(s, allow_analogs=True)
        return s
    if directory is None:
        typer.echo("give a project folder, or a molecule with --smiles")
        raise typer.Exit(2)
    from molforge.core import session
    from molforge.core.project import Project
    st = session.load(Project.open(directory))
    s = st.box if which == "box" and st.box is not None else st.molecule
    if s is None:
        typer.echo("the project has no saved box or molecule; give --smiles")
        raise typer.Exit(2)
    return s


@app.command()
def audit(directory: Path = typer.Argument(None, help="a project (its box, e.g. a cured network)"),  # noqa: B008
          smiles: str = typer.Option(None, help="audit this molecule instead (typed here with GAFF2)"),
          min_penalty: float = typer.Option(0.0, help="list analog terms from this penalty")):
    """The penalty audit: every term parmchk2 filled by analogy, how often it acts, and the fit plans."""
    from molforge.core.ff import audit as A
    s = _typed_molecule(directory, smiles)
    rows = A.audit(s, min_penalty)
    typer.echo(f"{'kind':9s}{'type':16s}{'penalty':>9s}{'uses':>6s}  bond     ring  state")
    for r in rows:
        typer.echo(f"{r.kind:9s}{r.label:16s}{(r.penalty if r.penalty is not None else 0):9.1f}{r.count:6d}  "
                   f"{r.bond:8s} {'yes' if r.in_ring else 'no ':4s}  {'fitted' if r.fitted else 'analog'}")
    typer.echo("\nPlans (analog terms above the refit penalty):")
    for p in A.plans(rows):
        typer.echo(f"- {p.id} [{p.kind}]: {', '.join(p.labels)}")
        for n in p.notes:
            typer.echo(f"    {n}")


@app.command("fit-export")
def fit_export(directory: Path, plan: str = typer.Option(..., help='the plan to run, e.g. "dihedral c3-cx"'),
               smiles: str = typer.Option(None, help="the molecule the terms come from (else the project's box)"),
               cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
               account: str = typer.Option(..., help="allocation the QM job is charged to"),
               partition: str = "", cores: int = 16, hours: int = 3,
               level: str = typer.Option(None, help="QM level (default MolForge's torsion_fit.LEVEL)")):
    """A Fit Term QM bundle for one plan (with the ring check of the same model compound). No connection."""
    from molforge.core.ff import audit as A
    from molforge.core.ff import fitbundle as fb
    from molforge.core.ff import torsion_fit as tf
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    proj = Project.open(directory) if (directory / "molforge.toml").exists() else Project.create(directory)
    s = _typed_molecule(directory if smiles is None else None, smiles)
    ps = {p.id: p for p in A.plans(A.audit(s))}
    if plan not in ps:
        typer.echo(f"no plan {plan!r}; the plans are: {', '.join(ps)}")
        raise typer.Exit(2)
    prep = fb.prepare(s, ps[plan], proj.path("fits", "prep", plan.replace(" ", "_")), log=_log)
    have = {row.label for row in prep.model.types["dihedral"]}
    ring = [lb for p in ps.values() if p.kind == "hessian" for lb in p.labels
            if lb in have or "-".join(reversed(lb.split("-"))) in have]
    b = fb.export(proj, prep, ClusterProfile.load(cluster),
                  Resources(partition=partition, ntasks=cores, walltime_min=60 * hours, account=account),
                  log=_log, level=level or tf.LEVEL, ring_labels=ring)
    typer.echo(f"{b['id']}: {b['folder']}\n  projected {b['estimate']}\n  README.txt has the commands")


@app.command("fit-import")
def fit_import(directory: Path, bundle_id: str, source: Path = typer.Option(None, help="the copied-back folder")):  # noqa: B008
    """Fit and check a finished Fit Term bundle (copied back into results/<id>/). Nothing is accepted yet."""
    from molforge.core.ff import fitbundle as fb
    from molforge.core.project import Project
    rep = fb.import_results(Project.open(directory), bundle_id, source, log=_log)
    for p in rep["problems"]:
        typer.echo(f"problem: {p}")
    from molforge.core.ff.charges import charge_set_label
    for f in rep.get("fits", []) + rep.get("checked", []):
        typer.echo(f"  {f['label']:14s} {f['role']:8s} {f['terms']}  [charges {charge_set_label(f.get('charges'))}]")
    ring = " [--ring keep]" if rep.get("checked") else ""
    typer.echo(f"report: results/{bundle_id}/fit_report.json; accept with: molforge fit-accept {directory} {bundle_id}"
               + ring)


@app.command("fit-accept")
def fit_accept(directory: Path, bundle_id: str,
               ring: str = typer.Option(None, help="'keep': also record the ring check's terms, analog values kept "
                                                   "and marked checked")):
    """Accept an imported fit: its terms go into the project's fits (structures/fits/), which recipes use."""
    from molforge.core.ff import fitbundle as fb
    from molforge.core.project import Project
    for p in fb.accept(Project.open(directory), bundle_id, ring=ring):
        typer.echo(f"accepted: {p}")


@app.command("boron-fit-export")
def boron_fit_export(directory: Path, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
                     account: str = typer.Option(..., help="allocation the QM jobs are charged to"),
                     partition: str = "", cores: int = 16, hours: int = 3,
                     level: str = typer.Option(None, help="QM level (default MolForge's torsion_fit.LEVEL)")):
    """The two boron fit bundles (ADR-0053): the dioxaborolane ring model (Hessian + Ph-B scan) and the open boronic
    ester (B-O scan). Each is a Fit Term bundle you submit; no connection is made."""
    from molforge.core.ff import boronfit as bf
    from molforge.core.ff import torsion_fit as tf
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    proj = Project.open(directory) if (directory / "molforge.toml").exists() else Project.create(directory)
    out = bf.export(proj, ClusterProfile.load(cluster),
                    Resources(partition=partition, ntasks=cores, walltime_min=60 * hours, account=account),
                    log=_log, level=level or tf.LEVEL)
    for b in out:
        typer.echo(f"{b['id']}: {b['folder']}\n  projected {b['estimate']}")
    typer.echo("README.txt in each has the commands; when both are back: molforge boron-fit-import "
               f"{directory} {out[0]['id']} {out[1]['id']}")


@app.command("boron-fit-import")
def boron_fit_import(directory: Path, ring_bundle: str, open_bundle: str):
    """Fit the boron terms from both finished bundles (copied back into results/<id>/): Modified Seminario bonds and
    angles matched to QM through the MM Hessian, the improper from the out-of-plane curvature, Ph-B and B-O torsions
    from the scans, then a ring check. Nothing is accepted yet."""
    from molforge.core.ff import boron as bo
    from molforge.core.ff import boronfit as bf
    from molforge.core.project import Project
    rep = bf.import_set(Project.open(directory), ring_bundle, open_bundle, log=_log)
    for p in rep["problems"]:
        typer.echo(f"problem: {p}")
    for t in bo.set_from_dict(rep["set"]).terms:
        typer.echo(f"  {t.kind:9s} {'-'.join(t.types):14s} {t.values}")
    typer.echo(f"{'PASSED' if rep['passed'] else 'FAILED'}; report: results/{ring_bundle}/boron_report.json"
               + (f"; accept with: molforge boron-fit-accept {directory} {ring_bundle}" if rep["passed"] else ""))
    if not rep["passed"]:
        raise typer.Exit(1)


@app.command("boron-fit-accept")
def boron_fit_accept(directory: Path, ring_bundle: str):
    """Put an imported boron set into the project (structures/fits/boron/b3.json), where GAFF2 typing reads it."""
    from molforge.core.ff import boronfit as bf
    from molforge.core.project import Project
    typer.echo(f"accepted: {bf.accept(Project.open(directory), ring_bundle)}")


@app.command("barriers-export")
def barriers_export(directory: Path, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
                    account: str = typer.Option(..., help="allocation the jobs are charged to"),
                    chemistry: list[int] = typer.Option(None, help="1, 2, 3 (repeatable; default: the budget rule)"),  # noqa: B008
                    partition: str = "single", cores: int = 16, poses: int = 6,
                    budget: float = typer.Option(250.0, help="SU budget; chemistries dropped from the bottom")):
    """Si/B stage 0: xtb path searches here (cached), then the DFT / DLPNO-CCSD(T) bundle you run (one job per
    pathway). No connection is made."""
    from molforge.core.project import Project
    from molforge.core.react import barriers as B
    from molforge.core.remote.profile import ClusterProfile
    proj = Project.open(directory) if (directory / "molforge.toml").exists() else Project.create(directory)
    cache = proj.path(".molforge", "cache", "barriers")
    preps = {}
    for pw in B.PATHWAYS:
        f = cache / pw.id / "prepared.json"
        preps[pw.id] = B.load(f) if f.exists() else B.prepare(pw, cache / pw.id, n_poses=poses, log=_log)
        p = preps[pw.id]
        typer.echo(f"  {pw.id}: {len(p.candidates)} TS candidate(s); xtb barrier "
                   + (f"{p.barrier_xtb_kcal():.1f} kcal/mol" if p.candidates else "none")
                   + f"; projected {B.projected_su(p, cores)['su']:.0f} SU")
    plan = B.plan_budget(preps, budget, cores)
    for c, v in sorted(plan["per_chemistry"].items()):
        typer.echo(f"  chemistry {c} ({B.CHEMISTRY[c]}): ~{v['su']:.0f} SU" + (" (kept)" if c in plan["kept"] else ""))
    b = B.export(proj, preps, ClusterProfile.load(cluster), account, partition, cores, list(chemistry) or None,
                 log=_log)
    typer.echo(f"{b['id']}: {b['folder']}  ~{b['su']:.0f} SU on {account}; README.txt has the commands")


@app.command("barriers-import")
def barriers_import(directory: Path, bundle_id: str, source: Path = typer.Option(None, help="the copied-back folder")):  # noqa: B008
    """Read a finished Si/B stage 0 bundle: barriers at 450, 500 and 600 K, events per site per ns, and the route M and
    hybrid assessments (results/<id>/stage0_report.json)."""
    from molforge.core.project import Project
    from molforge.core.react import barriers as B
    rep = B.import_results(Project.open(directory), bundle_id, source, log=_log)
    for pid, r in rep["pathways"].items():
        rows = "; ".join(f"{T:.0f} K {v['dG_kcal']:.1f} kcal/mol, {v['events_per_site_per_ns']:.2g}/site/ns"
                         for T, v in r["T"].items())
        typer.echo(f"{pid} ({r['pathway']['title']}): {rows}")
        typer.echo(f"    route M: {r['assessment']['route_m']}")
        typer.echo(f"    hybrid:  {r['assessment']['hybrid']}")
    for pr in rep["problems"]:
        typer.echo(f"problem: {pr}")


@app.command("barriers-followup")
def barriers_followup(directory: Path, bundle_id: str, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
                      account: str = typer.Option(..., help="allocation the jobs are charged to"),
                      partition: str = "single", cores: int = 16):
    """A stage 0 bundle's minima that stopped at ORCA's cycle limit (no frequencies): the follow-up bundle restarts
    each from its last geometry, then its frequencies and DLPNO-CCSD(T). barriers-import of it merges the results."""
    from molforge.core.project import Project
    from molforge.core.react import barriers as B
    from molforge.core.remote.profile import ClusterProfile
    b = B.export_followup(Project.open(directory), bundle_id, ClusterProfile.load(cluster), account, partition, cores,
                          log=_log)
    for j in b["jobs"]:
        typer.echo(f"  {j['pathway']}: {', '.join(j['items'])}  ~{j['su']:.0f} SU (cap {j['su_cap']:.0f} SU)")
    typer.echo(f"{b['id']}: {b['folder']}  ~{b['su']:.0f} SU on {account}; README.txt has the commands")


ANALYSE_OUT = typer.Option(None, help="folder for the CSV files and figures (default results/analysis/NAME)")


TRUST_OPT = typer.Option(False, "--trust", help="run an edited (raw) analysis script that is not on your trusted "
                                                 "list yet, and add it; it runs as Python on this computer")


@app.command("trusted")
def trusted(remove: str = typer.Option(None, help="take a file off the list: its SHA-256 (or the first 12+ "
                                                  "characters of it)")):
    """The files you allowed to run code (ADR-0056): edited analysis scripts and model files, by SHA-256, with
    where they were and why they are trusted. ``--remove`` takes one off; MolForge asks again next time."""
    from molforge.core import trust as _trust
    rows = _trust.entries()
    if remove:
        hits = [h for h in rows if h.startswith(remove.lower())] if len(remove) >= 12 else []
        if len(hits) != 1:
            typer.echo(f"{remove}: matches {len(hits)} trusted files; give at least 12 characters of one SHA-256")
            raise typer.Exit(2)
        _trust.remove(hits[0])
        typer.echo(f"removed {hits[0][:16]}… ({rows[hits[0]]['path']})")
        return
    if not rows:
        typer.echo(f"no trusted files ({_trust.trusted_file()})")
        return
    for h, r in sorted(rows.items(), key=lambda kv: kv[1].get("added", "")):
        typer.echo(f"{h[:16]}  {_trust.KINDS.get(r['kind'], r['kind']):15s} {r.get('added', ''):19s}  {r['why']}\n"
                   f"                  {r['path']}")


@app.command("analyse")
def analyse(directory: Path, name: str, out: Path = ANALYSE_OUT, trust: bool = TRUST_OPT):
    """Run a saved analysis pipeline (analysis/analysis_NAME.py) headless: every result to CSV (with provenance
    lines) and figures (PNG at 300 dpi and SVG)."""
    from molforge.core import trust as _trust
    from molforge.core.analysis.pipeline import export, script
    try:
        loaded = script.load(directory, name, trust=trust)
    except _trust.Untrusted as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    if not loaded.recognised:
        typer.echo(f"note: {loaded.path.name} is edited beyond what MolForge reads back ({loaded.reason}); "
                   f"it ran as written")
    folder = out or Path(directory) / "results" / "analysis" / name
    for p in export.export_results(loaded.pipeline, folder):
        typer.echo(str(p))


@app.command()
def debye(structure: Path = typer.Argument(..., help="a finite object: XYZ, PDB, MOL2, SDF, LAMMPS data …; or a "  # noqa: B008
                                                       "crystal file (CIF, POSCAR) with --sphere"),
          sphere: float = typer.Option(None, help="cut a sphere of this diameter (nm) from the crystal: a "
                                                  "nanoparticle"),
          radiation: str = typer.Option("xray", help="xray or neutron"),
          deuterate: bool = typer.Option(False, "--deuterate", help="neutron: H as D"),
          wavelength: str = typer.Option("CuKa1", help="for the 2θ curve: CuKa1, CuKa, MoKa, CoKa or Å"),
          two_theta: str = typer.Option("5,80", help="2θ range in degrees, from,to"),
          q_range: str = typer.Option(None, help="instead of 2θ: a q range in Å⁻¹, from,to"),
          points: int = typer.Option(2000, help="points on the curve"),
          b_iso: float = typer.Option(0.0, help="an isotropic Debye–Waller B, Å² (thermal damping)"),
          bin_width: float = typer.Option(0.005, help="pair-distance bin, Å"),
          out: Path = typer.Option(None, help="folder for the CSV and figure (default: beside the file)")):  # noqa: B008
    """The scattering of a finite object by the Debye equation (ADR-0055 C3): a nanoparticle, a cluster, a single
    chain or a nanotube, orientationally averaged, with no periodic cell. X-ray form factors or neutron lengths; the
    curve per atom against q and as a lab 2θ curve. A crystal file with --sphere gives a nanoparticle of that size,
    whose peaks broaden as Scherrer's equation says."""
    import numpy as np

    from molforge.core.analysis import debye as db
    from molforge.core.analysis import scattering as sc
    from molforge.core.analysis.pipeline import export
    from molforge.core.analysis.pipeline.frame import Table
    try:
        lam, lam_text = sc.wavelength_of(wavelength)
        if sphere:
            from molforge.core.build.crystal import read_crystal
            pos, el = db.cluster_from_crystal(read_crystal(structure).pymatgen(), 10 * sphere)
            what = f"a {sphere:g} nm sphere of {Path(structure).name}"
        else:
            from molforge.core.io.importers import read_structure
            sys_ = read_structure(structure).combined
            pos, el = np.asarray(sys_.positions, float), np.array(sys_.symbols())
            what = Path(structure).name
        if q_range:
            q0, q1 = (float(x) for x in q_range.split(","))
            q = np.linspace(q0, q1, points)
            tt = None
        else:
            lo, hi = (float(x) for x in two_theta.split(","))
            tt = np.linspace(lo, hi, points)
            q = sc.q_from_two_theta(tt, lam)
        r = db.intensity(pos, el, q, radiation, deuterate, b_iso, bin_width)
    except (ValueError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    folder = Path(out) if out else Path(structure).parent
    folder.mkdir(parents=True, exist_ok=True)
    stem = folder / f"{Path(structure).stem}_debye"
    meta = {"object": what, "atoms": r.n_atoms, "radiation": radiation, "wavelength": lam_text,
            "B_iso": f"{b_iso:g} Å²", "bin": f"{bin_width:g} Å", "weights": r.meta["weights"],
            "method": "Debye equation, orientationally averaged (ADR-0055 C3)"}
    cols = {"q": q, "intensity_per_atom": r.intensity}
    if tt is not None:
        cols = {"two_theta": tt, **cols, "lab": db.lab_curve(r, tt, lam)}
    t = Table("debye", cols, {"two_theta": "°", "q": "Å⁻¹"}, meta)
    head = [f"{k}: {v}" for k, v in meta.items()]
    written = [export.write_csv(t, stem.with_name(stem.name + ".csv"), head)]
    x = "two_theta" if tt is not None else "q"
    written += export.plot_table(t, stem, x, ["lab" if tt is not None else "intensity_per_atom"],
                                 xlabel="2θ (°)" if tt is not None else "q (Å⁻¹)", ylabel="Intensity per atom")
    comp = ", ".join(f"{k} {v:.3f}" for k, v in sorted(r.composition.items()))
    typer.echo(f"{what}: {r.n_atoms} atoms ({comp}), {radiation}, {lam_text}")
    from scipy.signal import find_peaks
    y = cols["lab"] if tt is not None else r.intensity
    xs = tt if tt is not None else q
    pk, _ = find_peaks(np.nan_to_num(y), prominence=0.05 * np.nanmax(y))
    if len(pk):
        typer.echo("maxima: " + ", ".join(f"{xs[i]:.3f}" + ("°" if tt is not None else " Å⁻¹") for i in pk[:12]))
    for w in written:
        typer.echo(f"wrote {w}")


@app.command()
def fibre(crystal: Path = typer.Argument(..., help="a crystal file (CIF, POSCAR, extended XYZ), or an MD job "  # noqa: B008
                                                    "folder or LAMMPS data file (a drawn or stretched box)"),
          axis: str = typer.Option("0 0 1", help="crystal: the direction [u v w] along the fibre (e.g. the chain "
                                                 "axis); MD box: the lab direction x y z of the fibre (the stretch)"),
          frames: str = typer.Option(":", help="MD box: frames start:stop:every (-20: = the last 20)"),
          q_step: float = typer.Option(0.05, help="MD box: the q bin, Å⁻¹ (finer for a crystal box, coarser for a "
                                                  "small amorphous one)"),
          spread: float = typer.Option(5.0, help="the orientation spread σ, ° (Gaussian tilt of the axis)"),
          wavelength: str = typer.Option("CuKa1", help="CuKa1, CuKa, MoKa, CoKa or Å"),
          two_theta: str = typer.Option("5,45", help="2θ range in degrees, from,to"),
          radiation: str = typer.Option("xray", help="xray or neutron"),
          fwhm: float = typer.Option(0.3, help="instrumental width, ° 2θ"),
          size: float = typer.Option(None, help="crystallite size in nm (Scherrer broadening)"),
          b: str = typer.Option(None, help="Debye–Waller B per element, e.g. C=1.5,O=2 (Å²)"),
          out: Path = typer.Option(None, help="folder for the CSV files and figure (default: beside the "  # noqa: B008
                                              "crystal file)")):
    """Fibre (2D) diffraction (ADR-0055 C4): the flat-detector pattern of a crystal whose [u v w] lies along the
    fibre with an orientation spread, spun at random about it (cellulose fibres, drawn or stretched polymers). The
    Ewald sphere is exact, so reflections near the fibre axis are missing from the meridian of a well-aligned
    fibre. Writes the detector picture, the equator and meridian cuts, and each reflection's angle ψ to the axis;
    reports Herman's orientation factor of the spread."""
    import numpy as np

    from molforge.core.analysis import fibre as fb
    from molforge.core.analysis import powder as pw
    from molforge.core.analysis.pipeline import export
    from molforge.core.analysis.pipeline.frame import Table
    from molforge.core.build import crystal as cr
    target = Path(crystal)
    if target.is_dir() or target.suffix.lower() in (".data", ".lmp", ".lammps"):
        _fibre_box(target, axis, frames, wavelength, two_theta, radiation, out, q_step)
        return
    try:
        lo, hi = (float(x) for x in two_theta.split(","))
        uvw = [float(x) for x in axis.replace(",", " ").split()]
        bd = {k: float(v) for k, v in (x.split("=") for x in b.split(","))} if b else None
        s = pw.PowderSettings(wavelength=wavelength, two_theta=(lo, hi), radiation=radiation, fwhm=fwhm,
                              size_nm=size or 0.0, b_iso=bd, step=0.02)
        fp = fb.pattern(cr.read_crystal(crystal), uvw, spread, s)
    except (ValueError, cr.CrystalError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    folder = Path(out) if out else Path(crystal).parent
    folder.mkdir(parents=True, exist_ok=True)
    stem = folder / f"{Path(crystal).stem}_fibre"
    head = [f"{k}: {v}" for k, v in fp.meta.items()]
    cuts = Table("cuts", {"two_theta": fp.two_theta, "equator": fp.cut(90), "meridian": fp.cut(0),
                          "chi_45": fp.cut(45)}, {"two_theta": "°"}, fp.meta)
    rows = sorted(fp.reflections, key=lambda r: -r["intensity"])
    refl = Table("reflections", {"hkl": np.array(["(" + " ".join(str(v) for v in r["hkl"]) + ")" for r in rows]),
                                 "two_theta": np.array([r["two_theta"] for r in rows]),
                                 "psi": np.array([r["psi"] for r in rows]),
                                 "intensity": np.array([r["intensity"] for r in rows])},
                 {"two_theta": "°", "psi": "°"}, fp.meta)
    written = [export.write_csv(cuts, stem.with_name(stem.name + "_cuts.csv"), head),
               export.write_csv(refl, stem.with_name(stem.name + "_reflections.csv"), head)]
    written += fb.plot(fp, stem)
    typer.echo(f"{Path(crystal).name}: fibre axis {fp.meta['fibre axis']}, {fp.meta['spread']}, Herman f "
               f"{fp.meta['Herman f']}; {fp.meta['wavelength']}")
    typer.echo("the strongest reflections (ψ: angle to the fibre axis; 90° equator, 0° meridian):")
    seen = set()
    for r in rows:
        key = (round(r["two_theta"], 2), round(r["psi"], 1))
        if key in seen:
            continue
        seen.add(key)
        typer.echo(f"  {str(r['hkl']):<14} 2θ {r['two_theta']:7.3f}°  ψ {r['psi']:5.1f}°")
        if len(seen) >= 10:
            break
    for w in written:
        typer.echo(f"wrote {w}")


def _fibre_box(target: Path, axis: str, frames: str, wavelength: str, two_theta: str, radiation: str,
               out: Path | None, q_step: float = 0.05) -> None:
    """molforge fibre on MD frames: the box's own orientation, spun about the given lab axis."""
    import numpy as np

    from molforge.core.analysis import fibre as fb
    from molforge.core.analysis import scattering as sc
    from molforge.core.analysis.pipeline import export, presets
    from molforge.core.analysis.pipeline.frame import Table
    from molforge.core.analysis.pipeline.pipeline import Pipeline
    from molforge.core.analysis.pipeline.sources import DataSource, DumpSource
    if target.is_file():
        units = target.with_name(target.name + ".units")
        pl = Pipeline(DataSource(target, units=units if units.exists() else None), [], name=target.stem)
    else:
        pl = presets.for_job(target, None)
        if pl is None or not isinstance(pl.source, DumpSource):
            typer.echo(f"{target}: this job saved no frames; give a data file instead (e.g. its final.data)")
            raise typer.Exit(2)
    parts = (frames.split(":") + ["", ""])[:3]
    n = len(pl)
    try:
        picked = range(n)[slice(*(int(p) if p else None for p in parts))]   # -20: = the last 20 frames
    except ValueError:
        typer.echo(f"--frames is start:stop:every (e.g. -20: for the last 20), not {frames!r}")
        raise typer.Exit(2)
    if not len(picked):
        typer.echo(f"--frames {frames} picks none of the {n} frames")
        raise typer.Exit(2)
    try:
        lo, hi = (float(x) for x in two_theta.split(","))
        lam, _ = sc.wavelength_of(wavelength)
        q_max = float(sc.q_from_two_theta(hi, lam)) * 1.02
        ax = [float(x) for x in axis.replace(",", " ").split()]
        bf = fb.box_intensity((pl.frame(i) for i in picked), ax, q_max=q_max,
                              q_bins=max(20, int(q_max / q_step)), radiation=radiation)
        fp = fb.box_pattern(bf, wavelength, (lo, hi))
        an = fb.anisotropy(bf)
    except (ValueError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    folder = Path(out) if out else (target.parent if target.is_file() else target / "results" / "analysis" / "fibre")
    folder.mkdir(parents=True, exist_ok=True)
    stem = folder / f"{target.stem if target.is_file() else target.name}_fibre"
    meta = {**fp.meta, "halo q": f"{an['q'][0]:.2f}–{an['q'][1]:.2f} Å⁻¹", "P2 of the intensity": f"{an['P2']:+.3f}",
            "halo peak q, equator / meridian": f"{an['q_peak_equator']:.3f} / {an['q_peak_meridian']:.3f} Å⁻¹"}
    head = [f"{k}: {v}" for k, v in meta.items()]
    cuts = Table("cuts", {"two_theta": fp.two_theta, "equator": fp.cut(90), "meridian": fp.cut(0),
                          "chi_45": fp.cut(45)}, {"two_theta": "°"}, meta)
    grid = Table("intensity", {"q": np.repeat(bf.q, len(bf.cos_alpha)),
                               "cos_alpha": np.tile(bf.cos_alpha, len(bf.q)),
                               "intensity": bf.intensity.ravel(), "k_vectors": bf.counts.ravel()},
                 {"q": "Å⁻¹"}, meta)
    written = [export.write_csv(cuts, stem.with_name(stem.name + "_cuts.csv"), head),
               export.write_csv(grid, stem.with_name(stem.name + "_q_alpha.csv"), head)]
    written += fb.plot(fp, stem)
    typer.echo(f"{target.name}: {bf.frames} frame(s), fibre axis {fp.meta['fibre axis']}, {fp.meta['wavelength']}; "
               f"{bf.meta['q_min']}")
    typer.echo(f"halo at q {an['q'][0]:.2f}–{an['q'][1]:.2f} Å⁻¹: ⟨P2⟩ of the intensity {an['P2']:+.3f} (0 isotropic, "
               f"−0.5 all on the equator), equator/meridian {an['equator_over_meridian']:.2f}")
    typer.echo(f"halo peak: q {an['q_peak_equator']:.3f} Å⁻¹ on the equator, {an['q_peak_meridian']:.3f} on the "
               f"meridian (a stretch along the axis moves the meridian's to lower q)")
    for w in written:
        typer.echo(f"wrote {w}")


@app.command()
def xrd(crystal: Path = typer.Argument(..., help="a crystal file: CIF, POSCAR or extended XYZ"),  # noqa: B008
        wavelength: str = typer.Option("CuKa1", help="CuKa1, CuKa, MoKa1, CoKa1, …, or a wavelength in Å"),
        two_theta: str = typer.Option("5,60", help="2θ range in degrees, from,to"),
        radiation: str = typer.Option("xray", help="xray or neutron"),
        deuterate: bool = typer.Option(False, "--deuterate", help="neutron: H as D"),
        ka2: bool = typer.Option(False, "--ka2", help="add the Kα2 line at half Kα1's intensity (named Kα1 only)"),
        fwhm: float = typer.Option(0.1, help="constant instrumental width, ° 2θ"),
        caglioti: str = typer.Option(None, help="instrumental width from Caglioti U,V,W (°²) instead of --fwhm"),
        eta: float = typer.Option(0.5, help="pseudo-Voigt Lorentzian fraction (0 Gaussian, 1 Lorentzian)"),
        size: float = typer.Option(None, help="crystallite size in nm (Scherrer broadening, added in quadrature)"),
        strain: float = typer.Option(None, help="microstrain ε (4ε tan θ broadening, added in quadrature)"),
        zero_shift: float = typer.Option(0.0, help="° 2θ added to every peak"),
        b: str = typer.Option(None, help="Debye–Waller B per element, e.g. C=1.5,O=2 (Å²)"),
        b_from_cif: bool = typer.Option(False, "--b-from-cif", help="B = 8π²U from the CIF's U_iso (or its B_iso)"),
        preferred: str = typer.Option(None, help="preferred orientation: the hkl normal, e.g. '0 0 1'"),
        md_r: float = typer.Option(1.0, help="March–Dollase r with --preferred (<1 plates, >1 needles)"),
        compare: Path = typer.Option(None, help="a second crystal (e.g. the relaxed cell): its pattern and the "  # noqa: B008
                                                "peak shifts by hkl"),
        measured: Path = typer.Option(None, help="a measured pattern (2θ, intensity) to overlay, scaled, "  # noqa: B008
                                                 "with R_wp"),
        refine: bool = typer.Option(False, "--refine", help="with --measured: fit the cell to the measured peak "
                                                             "positions (not Rietveld)"),
        size_strain: bool = typer.Option(False, "--size-strain", help="with --measured: Williamson–Hall size and "
                                                                       "strain from the measured widths"),
        out: Path = typer.Option(None, help="folder for the CSV files and figure (default: beside the "  # noqa: B008
                                            "crystal file)")):
    """The powder pattern of a crystal (ADR-0038, ADR-0055): MolForge's kinematic sum over every reflection, X-ray or
    neutron, with the Kα2 line, Debye–Waller factors, preferred orientation, Caglioti, size and strain widths and a
    zero shift; the peak list with hkl, multiplicity, d and q; a second crystal's shifts; a measured pattern beside
    it, with cell refinement and Williamson–Hall when asked."""
    import numpy as np

    from molforge.core.analysis import scattering as sc
    from molforge.core.analysis.pipeline import export
    from molforge.core.analysis.pipeline.frame import Table
    from molforge.core.analysis.powder_tool import compute, settings_from
    from molforge.core.analysis.powder_tool import refine as do_refine
    from molforge.core.analysis.powder_tool import size_strain as do_wh
    from molforge.core.build import crystal as cr
    try:
        lo, hi = (float(x) for x in two_theta.split(","))
        v = {"crystal": str(crystal), "compare": str(compare) if compare else "",
             "measured": str(measured) if measured else "", "radiation": radiation, "deuterate": deuterate,
             "wavelength": wavelength, "ka2": ka2, "from": lo, "to": hi, "fwhm": fwhm, "eta": eta,
             "caglioti": [float(x) for x in caglioti.split(",")] if caglioti else None,
             "size_nm": size or 0.0, "strain": strain or 0.0, "zero_shift": zero_shift, "b_iso": b or "",
             "b_from_cif": b_from_cif, "preferred_hkl": preferred or "", "preferred_r": md_r}
        if v["wavelength"] not in sc.WAVELENGTHS and not str(v["wavelength"]).endswith(("Ka1", "Ka2", "Ka")):
            v["custom_wavelength"], v["wavelength"] = float(v["wavelength"]), "custom"
        settings_from(v)
        r = compute(v)
    except (ValueError, cr.CrystalError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    p = r["pattern"]
    folder = Path(out) if out else Path(crystal).parent
    folder.mkdir(parents=True, exist_ok=True)
    stem = folder / f"{Path(crystal).stem}_xrd"
    meta = {k: val for k, val in p.meta.items() if k != "multiplicity"}
    head = [f"{k}: {val}" for k, val in meta.items()]
    peaks = Table("peaks", {"two_theta": p.two_theta, "q": p.q, "d": p.d, "intensity": p.intensity,
                            "relative": 100 * p.intensity / p.intensity.max(), "hkl": np.array(p.hkl),
                            "multiplicity": np.array(p.meta["multiplicity"])},
                  {"two_theta": "°", "q": "Å⁻¹", "d": "Å"}, meta)
    cols = {"two_theta": p.grid, "intensity": p.profile, "relative": 100 * p.profile / p.profile.max()}
    ys = ["relative"]
    if "pattern2" in r:
        q2 = r["pattern2"]
        cols[r["name2"]] = 100 * np.interp(p.grid, q2.grid, q2.profile) / q2.profile.max()
        ys.append(r["name2"])
    prof = Table("pattern", cols, {"two_theta": "°"}, meta)
    written = [export.write_csv(peaks, stem.with_name(stem.name + "_peaks.csv"), head),
               export.write_csv(prof, stem.with_name(stem.name + "_pattern.csv"), head)]
    marks = sc.pattern_marks(p.two_theta, p.intensity, p.hkl, p.grid, 100 * p.profile / p.profile.max())
    marks = [(t, h, txt.split(" ×")[0]) for t, h, txt in marks]
    written += export.plot_table(prof, stem, "two_theta", ys, xlabel="2θ (°)", ylabel="Relative intensity",
                                 marks=marks)
    for note in r.get("notes", []):
        typer.echo(f"note: {note}")
    order = np.argsort(-p.intensity)[:10]
    typer.echo(f"{len(p.two_theta)} peaks, {p.meta['wavelength']}; {p.meta['peak shape']}; Debye–Waller "
               f"{p.meta['Debye–Waller']}; {p.meta['preferred orientation']}. The strongest:")
    for i in sorted(order, key=lambda i: p.two_theta[i]):
        typer.echo(f"  2θ {p.two_theta[i]:8.3f}°  d {p.d[i]:7.4f} Å  {100 * p.intensity[i] / p.intensity.max():6.1f}"
                   f"  {p.hkl[i]}")
    if r.get("shifts"):
        typer.echo(f"shifts of {r['name2']} from {r['name']}:")
        for row in r["shifts"]:
            typer.echo(f"  {row['hkl']:<24} {row['two_theta_a']:8.3f}° → {row['two_theta_b']:8.3f}°  "
                       f"({row['shift']:+.3f}°, d {row['d_a']:.4f} → {row['d_b']:.4f} Å)")
    if measured:
        c = r["compare"]
        typer.echo(f"measured {Path(measured).name}: R_wp {c['R_wp']:.4f} over {c['range'][0]:.4g}–"
                   f"{c['range'][1]:.4g}° ({c['points']} points), {c['note']}")
        mt = Table("measured", {"two_theta": c["x"], "measured": c["measured"],
                                "simulated_scaled": c["simulated_scaled"]}, {"two_theta": "°"},
                   {"R_wp": f"{c['R_wp']:.4f}", "note": c["note"]})
        written.append(export.write_csv(mt, stem.with_name(stem.name + "_measured.csv"), head))
        written += export.plot_table(mt, stem.with_name(stem.name + "_measured"), "two_theta",
                                     ["measured", "simulated_scaled"], xlabel="2θ (°)", ylabel="Intensity")
        try:
            if refine:
                rf = do_refine(v)
                typer.echo(f"refined cell ({rf['crystal_system']}, {len(rf['peaks'])} peaks, RMS "
                           f"{rf['rms_deg']:.4f}°, zero shift {rf['zero_shift']:+.4f}°; {rf['note']}):")
                for k in ("a", "b", "c", "alpha", "beta", "gamma"):
                    typer.echo(f"  {k:<5} {rf['model'][k]:10.4f} → {rf['refined'][k]:10.4f}  "
                               f"({rf['change_pct'][k]:+.3f} %)")
                typer.echo(f"  volume {rf['volume_change_pct']:+.3f} %")
            if size_strain:
                wh = do_wh(v)
                sz = "above what the widths resolve" if not np.isfinite(wh["size_nm"]) else f"{wh['size_nm']:.1f} nm"
                typer.echo(f"Williamson–Hall ({wh['form']}, {wh['n']} peaks, R² {wh['r2']:.3f}): crystallite {sz}, "
                           f"microstrain {wh['strain']:.3e}")
        except (ValueError, sc.ScatteringError) as e:
            typer.echo(f"error: {e}")
            raise typer.Exit(2) from None
    elif refine or size_strain:
        typer.echo("note: --refine and --size-strain need --measured")
    for w in written:
        typer.echo(str(w))


@app.command(name="cg-target")
def cg_target(job: Path = typer.Argument(..., help="an atomistic job folder with a trajectory"),  # noqa: B008
              out: Path = typer.Argument(..., help="the CG folder to create"),  # noqa: B008
              mapping: str = typer.Option(..., help="a built-in mapping (polyisoprene-1, polystyrene-2, "
                                                    "polystyrene-1, egdge-hmda) or a mapping .json file"),
              frames: str = typer.Option(":", help="frames to use, start:stop:every (e.g. 100::4)"),
              rc: float = typer.Option(15.0, help="the CG pair cutoff and RDF range, Å (at most half the box)"),
              temperature: float = typer.Option(None, "--T", help="the run's temperature, K (stored for cg-ibi)"),
              data: Path = typer.Option(None, help="the data file, if the job folder isn't a MolForge job"),  # noqa: B008
              dump: Path = typer.Option(None, help="the dump file, with --data"),  # noqa: B008
              exclude_tangled: bool = typer.Option(False, "--exclude-tangled",
                                                   help="a tangled atomistic run (a ring threaded by a bond): leave "
                                                        "the tangled beads' pairs out of the RDFs instead of "
                                                        "refusing")):
    """Coarse-graining step 1 (ADR-0054): map an atomistic run onto beads and store the target distributions
    (bond, angle and dihedral distributions and the bead RDFs) that IBI matches. A tangled atomistic run is refused
    unless --exclude-tangled is given."""
    from molforge.core.cg import workflow as wf
    try:
        wf.prepare(job, out, mapping, frames, rc, temperature, data, dump, exclude_tangled=exclude_tangled,
                   say=typer.echo)
    except (wf.CGError, ValueError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    typer.echo(f"targets in {out}")


@app.command(name="cg-ibi")
def cg_ibi(folder: Path = typer.Argument(..., help="a CG folder made by cg-target"),  # noqa: B008
           temperature: float = typer.Option(None, "--T", help="K (default: the one cg-target stored)"),
           iterations: int = typer.Option(40, help="the most iterations to run"),
           run_ps: float = typer.Option(150.0, help="CG production per iteration, ps"),
           equil_ps: float = typer.Option(10.0, help="CG equilibration per iteration, ps"),
           alpha: float = typer.Option(0.3, help="the damping of the pair update (1 = Reith's full step)"),
           p_target: float = typer.Option(1.0, help="the pressure the ramp aims at, atm"),
           no_pressure: bool = typer.Option(False, "--no-pressure", help="no pressure correction"),
           no_dihedrals: bool = typer.Option(False, "--no-dihedrals", help="leave dihedrals out of the CG model"),
           cores: int = typer.Option(1, help="OpenMP threads for LAMMPS"),
           tol_rdf: float = typer.Option(0.02, help="converged when every RDF's RMS error is below this"),
           tol_p: float = typer.Option(100.0, help="... and |P - p_target| is below this, atm"),
           p_scale: float = typer.Option(3000.0, help="before the pressure's response is measured, the ramp "
                                                      "reaches full strength (0.1 kT) at this |P - p_target|, atm"),
           restart: bool = typer.Option(False, "--restart", help="start again from iteration 0"),
           start_from: int = typer.Option(None, "--from", help="go back to this iteration: run its potentials "
                                                               "again and drop the later iterations"),
           fixed_density: bool = typer.Option(False, "--fixed-density", help="match the compressibility (S_NN "
                                              "on the lowest k) instead of the pressure: a model for runs at the "
                                              "atomistic density"),
           tol_s0: float = typer.Option(0.15, help="with --fixed-density: converged when S_NN is within this "
                                                   "fraction of the target")):
    """Coarse-graining step 2 (ADR-0054): iterative Boltzmann inversion with LAMMPS tables, run here. Each
    iteration's tables, CG run and distributions are kept in <folder>/ibi/itNNN; the scores in ibi/ibi.json.
    Resumes where it stopped unless --restart or --from (also after convergence, e.g. with a tighter --tol-p).
    Once two iterations show how the pressure answers the ramp, each ramp is sized from that response. The
    model kept (ibi/final_state.json) is the measured iteration nearest the target pressure with every RDF
    within --tol-rdf (or 1.5x its best, for a pair too sparse to reach it).

    Two models per system. IBI with a pressure correction gets structure and pressure right but can leave a model
    several times too compressible (cg-saxs --compare shows it); matched RDFs fix the pair potential (Henderson
    1974), so the long-range tail can serve the pressure or the compressibility, not both. --fixed-density uses it
    for the compressibility: the ramp is sized from S_NN on the box's lowest k against the bead-mapped atomistic
    run (Kirkwood-Buff IBI in spirit). That model is for constant-volume runs at the atomistic density (big
    melts, SAXS, blends); MolForge refuses an NPT run with it. Fit it in its own folder (a copy of the
    cg-target folder), keeping the pressure-corrected model for NPT work."""
    from molforge.core.cg import ibi as ib
    from molforge.core.cg import workflow as wf
    s = ib.Settings(T=temperature or 0.0, iterations=iterations, run_ps=run_ps, equil_ps=equil_ps, alpha=alpha,
                    p_target_atm=p_target, p_correct=not no_pressure, dihedrals=not no_dihedrals, cores=cores,
                    tol_rdf=tol_rdf, tol_p_atm=tol_p, p_scale_atm=p_scale, fixed_density=fixed_density, tol_s0=tol_s0)
    try:
        r = wf.run_ibi(folder, s, resume=not restart, say=typer.echo, start_from=start_from)
    except (wf.CGError, ib.IBIError, ValueError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    last = r["iterations"][-1] if r["iterations"] else None
    if last:
        typer.echo(f"last iteration {last['iteration']}: P {last['pressure_atm']:.0f} atm, RDF RMS "
                   + ", ".join(f"{k} {v:.3f}" for k, v in last["rdf_rms"].items())
                   + (f", S_NN {last['s0']:.4f} (target {s.s0_target:.4f})" if last.get("s0") else ""))


@app.command(name="cg-check")
def cg_check(folder: Path = typer.Argument(..., help="a CG folder whose cg-ibi has converged"),  # noqa: B008
             run_ps: float = typer.Option(1000.0, help="the NVT run at the target volume, ps"),
             npt_ps: float = typer.Option(500.0, help="the NPT run for the density, ps"),
             cores: int = typer.Option(1, help="OpenMP threads for LAMMPS"),
             potentials: Path = typer.Option(None, help="run another CG folder's converged model on this "  # noqa: B008
                                                         "folder's system (a transferability test)")):
    """Coarse-graining step 3 (ADR-0054): run the converged model longer and compare it with the atomistic run:
    the distributions (after a run far longer than an iteration's), chain sizes (Rg, end-to-end), the time-scaling
    factor from the bead MSD, and the density at the target pressure. Results in <folder>/final/checks.json.

    With --potentials, the model fitted in another folder (made with the same mapping) runs on this folder's
    system, which needs only cg-target: e.g. potentials fitted on one epoxy network checked on a second network.
    Results then go to <folder>/transfer/<other folder>/checks.json."""
    from molforge.core.cg import ibi as ib
    from molforge.core.cg import workflow as wf
    st = Path(potentials or folder) / "ibi_settings.json"
    known = json.loads(st.read_text(encoding="utf-8")) if st.exists() else {}
    s = ib.Settings(**{k: v for k, v in known.items() if k in ib.Settings.__dataclass_fields__})
    s.cores = cores
    try:
        out = wf.final(folder, s, run_ps=run_ps, npt_ps=npt_ps, say=typer.echo, potentials=potentials)
    except (wf.CGError, ib.IBIError, ValueError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    sc, ch, ts = out["scores"], out["chains"], out["time_scaling"]
    typer.echo("RDF RMS " + ", ".join(f"{k} {v:.3f}" for k, v in sc["rdf_rms"].items())
               + f"; P at the target volume {out['pressure_atm']:.0f} atm")
    if ch.get("rg_cg"):
        typer.echo(f"Rg {ch['rg_cg']:.2f} Å (atomistic {ch['rg_aa']:.2f}); end-to-end {ch['ree_cg']:.2f} Å "
                   f"(atomistic {ch['ree_aa']:.2f})")
    if ts.get("factor"):
        typer.echo(f"time scaling {ts['factor']:.0f}× (" + ", ".join(
            f"{lv['factor']:.0f} at {lv['msd_A2']:g} Å²" for lv in ts["levels"] if lv.get("factor")) + ")")
    elif ts:
        typer.echo(f"time scaling not measured: the bead MSD reached {ts.get('aa_max_A2', 0):.1f} Å² (atomistic) and "
                   f"{ts.get('cg_max_A2', 0):.1f} Å² (CG), below the lowest level, 5 Å²; use a longer atomistic "
                   "trajectory for cg-target")
    if out.get("density_cg") is not None:
        typer.echo(f"density {out['density_cg']:.4f} g/cm³ (atomistic {out['density_aa']:.4f})")
    else:
        typer.echo(f"a fixed-density model: run it at {out['density_aa']:.4f} g/cm³ (the atomistic density)")
    kp = out.get("kappa")
    if kp:
        typer.echo(f"κ_T {kp['cg_GPa']:.2f} GPa⁻¹ (atomistic, mapped {kp['aa_GPa']:.2f}); S_NN at q "
                   f"{kp['q']:.3f} Å⁻¹ {kp['s0_cg']:.4f} vs {kp['s0_aa']:.4f}")


@app.command(name="cg-saxs")
def cg_saxs(folder: Path = typer.Argument(..., help="a CG folder (cg-target, then cg-check or a big run)"),  # noqa: B008
            dump: Path = typer.Option(None, help="a CG dump of the same beads (default: the cg-check NVT run)"),  # noqa: B008
            radiation: str = typer.Option("xray", help="xray or neutron"),
            deuterate: str = typer.Option("", help="neutrons: bead types whose H are deuterium, comma-separated"),
            q_max: float = typer.Option(0.3, help="the largest q, Å⁻¹ (beads are points up to about 0.3)"),
            bins: int = typer.Option(60, help="q shells"),
            every: int = typer.Option(1, help="use every n-th frame"),
            compare: bool = typer.Option(False, "--compare", help="also the atomistic run's I(q) (a compressibility "
                                                                    "check of the CG model)")):
    """Small-angle scattering from a CG box (ADR-0055 C5): S(q) with the bead types as scatterers, and the
    absolute intensity I(q) in cm⁻¹ (beads weighted by their electrons, or by their neutron scattering lengths with
    optional deuteration for blend contrast). q starts at 2π/L, so big CG boxes reach q of 0.01–0.05 Å⁻¹.

    --compare computes the same absolute intensity from the atomistic run the model was fitted to. At low q it
    doesn't depend on how atoms are grouped, so it checks the CG model's density fluctuations: κ_T from each is
    printed. It also maps the atomistic frames to beads with the same weights: the gap between that and the
    atomistic column is the point-bead approximation; the gap between it and the CG column is the CG model's.
    Results in saxs.json and saxs.csv beside the dump."""
    import numpy as np

    from molforge.core.analysis.scattering import ScatteringError
    from molforge.core.cg import saxs as sx
    from molforge.core.cg import workflow as wf
    folder = Path(folder)
    deut = [t.strip() for t in deuterate.split(",") if t.strip()]
    try:
        out = sx.saxs(folder, dump=dump, radiation=radiation, deuterate=deut, q_max=q_max, bins=bins, every=every,
                      say=typer.echo)
        rec = json.loads((folder / "cg.json").read_text(encoding="utf-8"))
        aa = mp = None
        if compare:
            a, _b, c = (str(rec.get("frames", ":")).split(":") + ["", ""])[:3]
            aa = sx.atomistic(rec["data"], rec["dump"][0], radiation=radiation, q_max=q_max, bins=bins,
                              frames=f"{a}::{c or 1}")
            mp = sx.mapped(folder, radiation=radiation, deuterate=deut, q_max=q_max, bins=bins)
    except (wf.CGError, ScatteringError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    T = float(rec.get("T") or 0)
    typer.echo(f"{out['frames']} frames; q from {out['q_min']:.3f} Å⁻¹ (2π/L); weights "
               + ", ".join(f"{k} {v:.1f}" for k, v in out["weights"].items())
               + (" e" if radiation == "xray" else " fm"))
    typer.echo("   q (Å⁻¹)    S(q)            I (cm⁻¹)" + ("         atomistic        mapped to beads" if aa else ""))
    for i, q in enumerate(out["q"]):
        line = f"   {q:7.3f}    {out['S'][i]:.3f} ± {out['S_se'][i]:.3f}   {out['I_cm'][i]:.4f} ± {out['I_cm_se'][i]:.4f}"
        if aa:
            tol = 0.5 * (out["q"][1] - out["q"][0] if len(out["q"]) > 1 else q)
            for ref in (aa, mp):
                j = int(np.argmin(np.abs(ref["q"] - q)))
                line += (f"   {ref['I_cm'][j]:.4f} ± {ref['I_cm_se'][j]:.4f}" if abs(ref["q"][j] - q) < tol
                         else "   –")
        typer.echo(line)
    if T:
        k_cg = sx.kappa_T(out["I_cm"][0], radiation, out["weight_density_A3"], T)
        typer.echo(f"κ_T at q = {out['q'][0]:.3f} Å⁻¹: CG {k_cg:.2f} GPa⁻¹" + (
            f", atomistic {sx.kappa_T(aa['I_cm'][0], radiation, aa['weight_density_A3'], T):.2f} GPa⁻¹ "
            f"(at q = {aa['q'][0]:.3f})" if aa else ""))
    typer.echo(f"wrote {Path(out['dump']).parent / 'saxs.csv'}")


@app.command(name="cg-melt")
def cg_melt(model: Path = typer.Argument(..., help="a CG folder whose cg-ibi has converged (linear chains)"),  # noqa: B008
            out: Path = typer.Argument(..., help="the new melt folder"),  # noqa: B008
            chains: int = typer.Option(100, help="number of chains"),
            units: int = typer.Option(200, help="repeat units per chain"),
            seed: int = typer.Option(1, help="random seed of the walk"),
            density: float = typer.Option(None, help="g/cm³ (default: the model's own bead density)"),
            push_ps: float = typer.Option(50.0, help="the soft push-off, ps"),
            run_ps: float = typer.Option(1000.0, help="the run with the model, ps"),
            dump_ps: float = typer.Option(10.0, help="frames every, ps"),
            npt_atm: float = typer.Option(None, help="run at constant pressure (constant-pressure models only)"),
            cores: int = typer.Option(1, help="OpenMP threads for LAMMPS"),
            ref_r2m: float = typer.Option(None, help="a measured <R²>0/M, Å² mol/g, to compare with"),
            no_run: bool = typer.Option(False, "--no-run", help="only build and write the inputs")):
    """A big melt from a fitted CG model (ADR-0054 §4): long chains grown bead by bead from the model's bond, angle
    and dihedral distributions, placed at random, pushed apart with a soft potential, then run with the model.
    Reports chain sizes and the internal distances <R²(n)>/n at the start, after the push-off and in the run (if
    they drift, the melt isn't settled yet). Results in <out>/analysis.json; cg-ppa then gives the entanglement
    spacing, and cg-saxs (with --dump) the scattering."""
    from molforge.core.cg import ibi as ib
    from molforge.core.cg import melt
    try:
        melt.build(model, out, chains, units, seed=seed, density=density, say=typer.echo)
        melt.write_run(out, push_ps=push_ps, run_ps=run_ps, dump_ps=dump_ps, npt_atm=npt_atm)
        if no_run:
            typer.echo(f"inputs in {out}")
            return
        typer.echo(f"running {push_ps:g} ps push-off + {run_ps:g} ps …")
        melt.run(out, cores=cores)
        r = melt.analyse(out, ref_r2m=ref_r2m)
    except (melt.MeltError, ib.IBIError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    _melt_report(r, ref_r2m)


def _melt_report(r: dict, ref: float | None) -> None:
    for k in ("start", "pushed", "run"):
        if k in r:
            v = r[k]
            typer.echo(f"{k:7s} Rg {v['rg_A']:.1f} Å, <R²>/M {v['ree2_over_M']:.3f}"
                       + (f" ± {v['ree2_over_M_se']:.3f}" if v.get("ree2_over_M_se") else "") + " Å² mol/g"
                       + (f" (measured {ref:.3f})" if ref and k == "run" else ""))
    if "run" in r:
        typer.echo("  n      <R²(n)>/n start   pushed   run     (Å²)")
        for i, n in enumerate(r["n"]):
            typer.echo(f"  {n:<6d} {r['start']['internal'][i]:8.1f}  "
                       + (f"{r['pushed']['internal'][i]:8.1f}" if "pushed" in r else "      –")
                       + f"  {r['run']['internal'][i]:8.1f}")


@app.command(name="cg-backmap")
def cg_backmap(melt_dir: Path = typer.Argument(..., help="a melt folder (cg-melt) of linear chains"),  # noqa: B008
               out: Path = typer.Argument(..., help="the new atomistic folder"),  # noqa: B008
               frame: int = typer.Option(-1, help="which CG frame (default the last)"),
               lib_frames: int = typer.Option(50, help="atomistic frames the fragments come from"),
               seed: int = typer.Option(1, help="random seed for the fragment choice"),
               T: float | None = typer.Option(None, "--T", help="temperature, K (default the CG melt's)"),
               soft_ps: float = typer.Option(10.0, help="soft-core switch-on under springs, ps"),
               hold_ps: float = typer.Option(5.0, help="full interactions still under springs, ps"),
               nvt_ps: float = typer.Option(10.0, help="NVT after release, ps"),
               npt_ps: float = typer.Option(100.0, help="NPT at 1 atm, ps"),
               cores: int = typer.Option(1, help="OpenMP threads for LAMMPS"),
               no_run: bool = typer.Option(False, "--no-run", help="only build and write the inputs"),
               check_only: bool = typer.Option(False, "--check", help="only check a relaxed folder")):
    """A CG melt rebuilt as atoms (ADR-0054 §4, backmapping), so a big equilibrated CG melt becomes an atomistic
    start. The atomistic chain the model was fitted on is extended to the CG length by repeating an interior unit
    (same types, charges and terms); each unit gets an atomistic fragment from that run, chosen by its beads'
    geometry (backbone neighbours, and side beads such as PS's phenyl); then, held by springs, bonded-only minimisation, soft-core switch-on and a production-force-field
    minimisation; the springs released in steps during NVT; then NVT and NPT. The check
    compares chain size with the CG melt, bonded-term distributions and density with the atomistic run."""
    from molforge.core.cg import backmap as bm
    try:
        if not check_only:
            bm.build(melt_dir, out, frame=frame, lib_frames=lib_frames, seed=seed, say=typer.echo)
            bm.write_relax(out, T=T, soft_ps=soft_ps, hold_ps=hold_ps, nvt_ps=nvt_ps, npt_ps=npt_ps)
            if no_run:
                typer.echo(f"inputs in {out} (in.backmap, data.backmap)")
                return
            typer.echo(f"relaxing: {soft_ps + hold_ps:g} ps under springs, {nvt_ps:g} ps NVT, {npt_ps:g} ps NPT …")
            bm.run(out, cores=cores)
        bm.check(out, say=typer.echo)
    except (bm.BackmapError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None


@app.command(name="cg-ppa")
def cg_ppa(out: Path = typer.Argument(..., help="a melt folder (cg-melt)"),  # noqa: B008
           sigma: float = typer.Option(3.0, help="WCA diameter between chains, Å"),
           anneal_ps: float = typer.Option(50.0, help="the cold Langevin run between the minimisations, ps"),
           frame: int = typer.Option(-1, help="which frame of the run (default the last)"),
           cores: int = typer.Option(1, help="OpenMP threads for LAMMPS"),
           ref_me: float = typer.Option(None, help="a measured entanglement molecular weight, g/mol")):
    """Entanglement spacing by primitive path analysis (Everaers et al. 2004): chain ends fixed, bonds made
    zero-length springs, pairs within a chain off, pairs between chains a WCA repulsion. N_e by the classical and
    the modified-coil estimators (Hoy et al. 2009; the second is less biased for short chains), M_e = N_e × the
    repeat-unit mass. Results in <out>/ppa/ppa_result.json."""
    from molforge.core.cg import melt
    try:
        melt.ppa_inputs(out, frame=frame, sigma=sigma, anneal_ps=anneal_ps)
        melt.ppa_run(out, cores=cores)
        r = melt.ppa_analyse(out, ref_me=ref_me)
    except (melt.MeltError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    typer.echo(f"{r['chains']} chains of {r['units']} units: L_pp {r['lpp_A']:.0f} Å, a_pp {r['app_A']:.1f} Å, "
               f"Z {r['Z']:.1f}")
    typer.echo(f"N_e {r['Ne_mcoil']:.1f} units (modified coil), {r['Ne_classical']:.1f} (classical); M_e "
               f"{r['Me_mcoil']:.0f} g/mol (classical {r['Me_classical']:.0f})"
               + (f"; measured {ref_me:.0f}" if ref_me else ""))


@app.command(name="cg-dpd")
def cg_dpd(out: Path = typer.Argument(..., help="the new DPD folder"),  # noqa: B008
           chi: float = typer.Option(..., help="the blend's Flory–Huggins χ at --v-ref (e.g. from molforge chi)"),
           v_ref: float = typer.Option(..., help="the reference volume χ is quoted at, cm³/mol"),
           v_bead: float = typer.Option(None, help="the volume one bead stands for, cm³/mol (default: --v-ref)"),
           names: str = typer.Option("A,B", help="the two components' names"),
           beads: str = typer.Option("100", help="beads per chain: one number, or two (A,B)"),
           phi: float = typer.Option(0.5, help="volume fraction of the first component"),
           box: float = typer.Option(20.0, help="box edge, r_c"),
           steps: int = typer.Option(200000, help="production steps (dt 0.04 τ)"),
           dump_every: int = typer.Option(5000, help="frames every, steps"),
           equil: int = typer.Option(5000, help="steps before the production run"),
           slope: float = typer.Option(None, help="χ per unit Δa (default: Groot and Warren's 0.286 at ρ = 3)"),
           seed: int = typer.Option(1, help="random seed"),
           cores: int = typer.Option(1, help="OpenMP threads for LAMMPS"),
           no_run: bool = typer.Option(False, "--no-run", help="only build and write the inputs")):
    """A polymer blend by dissipative particle dynamics (Groot and Warren 1997; ADR-0054 §4): two kinds of
    bead-spring chains at ρ = 3, a_ii = 25, a_ij = 25 + χ_bead/slope. χ is rescaled from --v-ref to one bead's
    volume. After the run, the composition structure factor S(q) is compared with ideal mixing and with the RPA at
    the set χ, using the chains' Rg from the run, and refused if the run's temperature is off. Results in
    <out>/result.json."""
    from molforge.core.cg import dpd
    try:
        nm = [x.strip() for x in names.split(",")]
        nb = [int(x) for x in beads.split(",")]
        if len(nm) != 2 or len(nb) not in (1, 2):
            raise dpd.DPDError("give two --names and one or two --beads")
        nb = nb * 2 if len(nb) == 1 else nb
        if not 0 < phi < 1:
            raise dpd.DPDError("--phi must be between 0 and 1")
        vb = v_bead or v_ref
        chi_b = dpd.chi_per_bead(chi, v_ref, vb)
        b = dpd.Blend([dpd.Component(nm[0], nb[0], phi), dpd.Component(nm[1], nb[1], 1 - phi)],
                      chi={f"{nm[0]}-{nm[1]}": chi_b}, box=(box, box, box), seed=seed,
                      slope=slope or dpd.GW_SLOPE)
        rec = dpd.build(out, b)
        dpd.write_input(out, steps=steps, dump_every=dump_every, equil=equil)
        typer.echo(f"{rec['beads']} beads, {rec['chains']} chains; r_c {dpd.length_scale_A(vb):.2f} Å; χ per bead "
                   f"{chi_b:.4g}, Δa {chi_b / b.slope:.4g}; χN {chi_b * (nb[0] * nb[1]) ** 0.5:.3g} "
                   f"(spinodal χN {dpd.spinodal_chi(phi, nb[0], nb[1]) * (nb[0] * nb[1]) ** 0.5:.3g})")
        if no_run:
            typer.echo(f"inputs in {out}")
            return
        typer.echo(f"running {equil + steps} steps …")
        dpd.run(out, cores=cores)
        r = dpd.blend_report(out)
    except (dpd.DPDError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    _dpd_report(r)


@app.command(name="cg-dpd-report")
def cg_dpd_report(out: Path = typer.Argument(..., help="a DPD folder (cg-dpd) whose run has finished, here or on "  # noqa: B008
                                                         "a cluster (the job's dump copied in as dpd.dump)"),
                  start: float = typer.Option(0.5, help="S(q) and Rg from frames after this fraction of the run")):
    """S(q) of a finished DPD blend against ideal mixing and the RPA, as cg-dpd reports it, plus the chains'
    diffusion (D and the chain diffusion time Rg²/D) and S on the lowest wave vectors and the composition spread
    against time, which tell an equilibrated blend from one still de-mixing. Results in <out>/result.json."""
    from molforge.core.cg import dpd
    try:
        r = dpd.blend_report(out, start=start, n_q=8, dynamics=True)
    except (dpd.DPDError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    _dpd_report(r)


def _dpd_report(r: dict) -> None:
    typer.echo(f"T* {r['T']['T_mean']:.3f}; Rg {', '.join(f'{v:.2f}' for v in r['rg_rc'])} r_c; "
               f"{r['frames']} frames")
    typer.echo("  q (1/r_c)  modes  S        ideal    RPA      χ_fit")
    for q, m, s, i, p, c in zip(r["q"], r["modes"], r["S"], r["S_ideal"], r["S_rpa"], r["chi_fit"]):
        rpa = "unstable" if p != p else f"{p:8.2f}"
        typer.echo(f"  {q:8.3f}  {m:5d}  {s:7.2f}  {i:7.2f}  {rpa:>8s}  {c:+.4f}")
    if "diffusion" in r:
        d = r["diffusion"]
        typer.echo(f"chains: D {d['D_rc2_per_tau']:.3g} r_c²/τ, Rg²/D {d['tau_diffusion']:.3g} τ; the run spans "
                   f"{d['run_tau']:.3g} τ = {d['run_in_diffusion_times']:.2f} diffusion times")
    if r.get("growth"):
        g = r["growth"]
        typer.echo("  τ          S(|n|²=1)  S(|n|²=2)  composition s.d.")
        for row in g[:: max(1, len(g) // 10)] + ([g[-1]] if (len(g) - 1) % max(1, len(g) // 10) else []):
            typer.echo(f"  {row['tau']:9.0f}  {row['S_low'][0]:9.1f}  {row['S_low'][1]:9.1f}  {row['cell_sd']:.3f}")


@app.command(name="nve-drift")
def nve_drift(job: Path = typer.Argument(..., help="a job folder with an NVE stage (its results folder)"),  # noqa: B008
              log: Path = typer.Option(None, help="the stage's log (default: the NVE stage of an lmp_fc chain, else "  # noqa: B008
                                                  "log.lammps's last thermo block)"),
              atoms: int = typer.Option(None, help="atom count (default: from the job's data file)"),
              skip: float = typer.Option(0.0, help="ps at the start of the stage left out of the fit")):
    """Energy conservation in an NVE stage: TotEng's drift (slope of a fitted line, meV/atom/ps) and its fluctuation
    about the line (RMS, meV/atom) beside the kinetic energy's (ADR-0050 gates)."""
    from molforge.core.analysis.drift import atoms_in, nve_log
    from molforge.core.analysis.drift import nve_drift as drift
    job = Path(job)
    try:
        lg = log or nve_log(job)
        r = drift(lg, atoms or atoms_in(job), skip)
    except (FileNotFoundError, ValueError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    typer.echo(f"{r['log']}: {r['atoms']} atoms, {r['rows']} rows over {r['span_ps']:.3g} ps"
               + (f", <T> {r['T_mean_K']:.1f} K" if "T_mean_K" in r else ""))
    typer.echo(f"  drift        {r['drift_meV_atom_ps']:+.4f} meV/atom/ps")
    typer.echo(f"  fluctuation  {r['fluct_rms_meV_atom']:.4f} meV/atom RMS about the line "
               f"(kinetic energy {r['ke_rms_meV_atom']:.4f})")
    typer.echo(f"  net change   {r['net_change_meV_atom']:+.4f} meV/atom")


@app.command()
def frames(job: Path = typer.Argument(..., help="a job folder with a trajectory (its results folder)"),  # noqa: B008
           rule: str = typer.Option("count", help="count (N evenly spaced) | every (every Nth) | random (N, seeded)"),
           count: int = typer.Option(100, help="count and random: how many frames"),
           every: int = typer.Option(10, help="every: take every Nth frame"),
           window: str = typer.Option(":", "--frames", help="the frames to pick from, start:stop (e.g. 50: skips the "
                                                            "first 50)"),
           seed: int = typer.Option(0, help="random: the seed (the same seed gives the same frames)"),
           charge: int = typer.Option(None, help="total charge (default: the run's, from its fairchem chain, else 0)"),
           spin: int = typer.Option(None, help="spin multiplicity (default: the run's, else 1)"),
           task: str = typer.Option(None, help="the model task to record (default: the run's)"),
           out: Path = typer.Option(None, help="the extended XYZ file (default: results/frames/<job>_frames.extxyz "  # noqa: B008
                                               "in the job folder)")):
    """Frames of a run for a fine-tune, picked by a rule you set, as extended XYZ: each frame's charge and spin (the
    keys fairchem reads), the run, frame, timestep, time and the potential that made it, and a .json record beside
    it (ADR-0050 step A5). No energies or forces: the frames are for labelling."""
    from molforge.core.analysis.pipeline import presets
    from molforge.core.analysis.pipeline.frames_out import FramePick, export_frames
    from molforge.core.analysis.pipeline.sources import DumpSource
    job = Path(job)
    pl = presets.for_job(job, None)
    if pl is None or not isinstance(pl.source, DumpSource):
        typer.echo(f"{job}: this job saved no frames (no dump file)")
        raise typer.Exit(2)
    pl.modifiers = []
    a, _, b = window.partition(":")
    pick = FramePick(rule, every, count, int(a) if a else 0, int(b) if b else None, seed)
    dest = out or job / "results" / "frames" / f"{job.name}_frames.extxyz"
    try:
        rec = export_frames(pl, dest, pick, charge=charge, spin=spin, task=task, run=job.name)
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    t = [r["time_ps"] for r in rec["frames"] if r["time_ps"] is not None]
    span = f", {t[0]:g}–{t[-1]:g} ps" if t else ""
    typer.echo(f"{len(rec['frames'])} of {rec['frames_in_run']} frames ({rule}{span}) -> {dest}")
    typer.echo(f"charge {rec['charge']} ({rec['origin']['charge']}), spin {rec['spin']} ({rec['origin']['spin']})"
               + (f", task {rec['task']}" if rec.get("task") else "")
               + (f", potential {rec['potential']}" if rec.get("potential") else ""))


@app.command()
def sq(target: Path = typer.Argument(..., help="a job folder with a trajectory, or a LAMMPS data file (one "  # noqa: B008
                                                "frame, e.g. a job's final.data or a stored network)"),
       radiation: str = typer.Option("xray", help="xray or neutron"),
       deuterate: bool = typer.Option(False, "--deuterate", help="neutron: H as D"),
       route: str = typer.Option("direct", help="direct (the box's reciprocal lattice) or rdf (Fourier transform "
                                                "of g(r), Lorch window)"),
       q_max: float = typer.Option(20.0, help="Å⁻¹"),
       frames: str = typer.Option(":", help="frames start:stop:every"),
       measured: Path = typer.Option(None, help="a measured S(q) (q, S) to overlay, scaled, with R_wp"),  # noqa: B008
       out: Path = typer.Option(None, help="folder for the CSV files and figures (default "  # noqa: B008
                                           "results/analysis/scattering in the job folder)")):
    """The total structure factor S(q) (Faber–Ziman, X-ray or neutron weighted), each element pair's share and G(r),
    from a job's frames, as Analyze's Scattering modifier computes them (ADR-0038)."""
    from molforge.core.analysis.pipeline import export, presets
    from molforge.core.analysis.pipeline.modifiers.scattering import Scattering
    from molforge.core.analysis.pipeline.pipeline import Pipeline
    from molforge.core.analysis.pipeline.sources import DataSource, DumpSource
    target = Path(target)
    if target.is_file():
        units = target.with_name(target.name + ".units")
        pl = Pipeline(DataSource(target, units=units if units.exists() else None), [], name=target.stem)
    else:
        pl = presets.for_job(target, None)
        if pl is None or not isinstance(pl.source, DumpSource):
            typer.echo(f"{target}: this job saved no frames (no dump file); give a data file instead, e.g. its "
                       f"final.data, so the structure analysed is the one the run ended with, not its input")
            raise typer.Exit(2)
    parts = (frames.split(":") + ["", ""])[:3]
    start, stop, every = (int(parts[0]) if parts[0] else 0), (int(parts[1]) if parts[1] else None), \
        (int(parts[2]) if parts[2] else 1)
    pl.modifiers.append(Scattering(start=start, stop=stop, every=every, radiation=radiation, deuterate=deuterate,
                                   route=route, q_max=q_max, measured=str(measured) if measured else ""))
    folder = out or (target.parent if target.is_file() else target) / "results" / "analysis" / "scattering"
    try:
        written = export.export_results(pl, folder)
    except ValueError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    for w in written:
        typer.echo(str(w))


RENDER_PIPELINE = typer.Option(None, help="a saved pipeline (analysis/analysis_NAME.py) of the project TARGET; "
                                     "without it TARGET is a job folder, opened as the Analyze view opens it")
RENDER_IMAGE = typer.Option(None, help="write one frame as a PNG")
RENDER_VIDEO = typer.Option(None, help="write a frame range as .mp4 (ffmpeg on PATH), .webp or .gif")


@app.command("render")
def render(target: Path, pipeline: str = RENDER_PIPELINE, image: Path = RENDER_IMAGE, video: Path = RENDER_VIDEO,
           frame: int = typer.Option(None, help="the image's frame, from 1 (default: the last)"),
           view: str = typer.Option("perspective", help="top, bottom, front, back, left, right, perspective, ortho"),
           size: str = typer.Option(None, help="WIDTHxHEIGHT in pixels (default 1920x1080 for an image, 1280x720 "
                                               "for a video)"),
           dpi: float = typer.Option(300, help="print resolution recorded in the PNG"),
           transparent: bool = typer.Option(False, help="a transparent image background"),
           background: str = typer.Option("#FFFFFF", help="background colour"),
           start: int = typer.Option(1, help="the video's first frame, from 1"),
           stop: int = typer.Option(None, help="the video's last frame (default: the last)"),
           every: int = typer.Option(1, help="every n-th frame"),
           fps: float = typer.Option(15, help="frames per second"),
           keep_frames: bool = typer.Option(False, help="keep the PNG frames beside the video (the lossless master)"),
           cell: bool = typer.Option(True, help="draw the cell"), bonds: bool = typer.Option(True, help="draw bonds"),
           atom_size: float = typer.Option(1.0, help="atom size × the default"), trust: bool = TRUST_OPT):
    """Render a pipeline's frames headless: an image of one frame and/or a video of a frame range, through the
    pipeline's per-frame modifiers (colours, selections), with a fixed camera fitted to the first frame."""
    try:
        from molforge.render import Camera, Visuals, movie
        from molforge.render import video as V
    except ImportError as e:
        typer.echo(f"rendering needs VTK (the gui extra): {e}")
        raise typer.Exit(2) from e
    from molforge.core.analysis.pipeline import presets, script
    if image is None and video is None:
        typer.echo("give --image FILE.png and/or --video FILE.mp4")
        raise typer.Exit(2)
    if pipeline:
        from molforge.core import trust as _trust
        try:
            pl = script.load(target, pipeline, trust=trust).pipeline
        except _trust.Untrusted as e:
            typer.echo(str(e))
            raise typer.Exit(2) from None
    else:
        pl = presets.for_job(target, None)
        if pl is None:
            typer.echo(f"{target}: no trajectory or data file to render")
            raise typer.Exit(2)
    n = len(pl)
    if n == 0:
        typer.echo("the source has no frames")
        raise typer.Exit(2)
    try:
        cam = Camera(view)
        vis = Visuals(cell=cell, bonds=bonds, radius_scale=atom_size)
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e

    def wh(default):
        if not size:
            return default
        w, _, h = size.lower().partition("x")
        return int(w), int(h)
    if image is not None:
        k = n if frame is None else frame
        if not 1 <= k <= n:
            typer.echo(f"frame {k}: from 1 to {n}")
            raise typer.Exit(2)
        w, h = wh((1920, 1080))
        p = movie.render_frame(pl, k - 1, image, w, h, cam, vis, background, transparent, dpi)
        typer.echo(f"{p}  frame {k} of {n}, {w}×{h}")
    if video is not None:
        w, h = wh(V.RESOLUTIONS[V.DEFAULT_RESOLUTION])
        try:
            s = movie.VideoSettings(video, None, fps, start - 1, None if stop is None else stop - 1, every, w, h,
                                    background, keep_frames)
            r = movie.render_video(pl, s, cam, vis, progress=lambda f, msg: None)
        except (ValueError, V.EncodeError) as e:
            typer.echo(f"not rendered: {e}")
            raise typer.Exit(3) from e
        extra = f"; frames in {r.frames_folder}" if r.frames_folder else ""
        typer.echo(f"{r.path}  {V.FORMATS[r.format]}, {r.frames} frames, {V.human(r.bytes)}, {r.seconds:.1f} s"
                   f"{extra}" + (f" ({'; '.join(r.notes)})" if r.notes else ""))


@app.command("mace-validate")
def mace_validate(directory: Path, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
                  env: list[str] = typer.Option(..., help="LAMMPS environment with a MACE route (repeatable)"),  # noqa: B008
                  potential: str = typer.Option(..., help="the MACE potential's sha256 (or its first characters)"),
                  account: str = typer.Option(..., help="allocation the validation jobs are charged to"),
                  partition: str = "", device: str = typer.Option("cuda", help="device of the local ASE reference")):
    """MACE on the cluster against this PC: the local ASE single point, and one job bundle per environment that
    converts the model on the node and runs the same single point. Import Results compares them."""
    from molforge.core.potentials import library
    from molforge.core.potentials import mace_validate as mv
    from molforge.core.project import Project
    from molforge.core.remote import jobs as rj
    from molforge.core.remote.profile import ClusterProfile
    proj = Project.open(directory) if (directory / "molforge.toml").exists() else Project.create(directory)
    pots = [p for p in library.list_all() if p.sha256.startswith(potential) and p.kind == "mace"]
    if len(pots) != 1:
        typer.echo(f"{len(pots)} MACE potentials match {potential!r}; give more of the sha256")
        raise typer.Exit(2)
    try:
        out = mv.export(proj, ClusterProfile.load(cluster), list(env), pots[0], account, partition, log=_log,
                        device=device)
    except (ValueError, KeyError, rj.CompatibilityError) as e:
        typer.echo(f"not exported: {e}")
        raise typer.Exit(3) from e
    for b in out["bundles"]:
        typer.echo(f"{b['env']} ({b['route']}): {b['bundle'].job.id}  {b['bundle'].folder}  about {b['su']:.1f} SU")


@app.command("qm-bundle")
def qm_bundle(directory: Path, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
              orca_setup: list[str] = typer.Option(  # noqa: B008
                  None, help="shell line that puts ORCA on PATH in a job, e.g. \"module load orca\" (repeatable; "
                             "remembered in the cluster profile)"),
              partition: str = "", cores: int = typer.Option(16, help="cores ORCA uses"),
              walltime: int = typer.Option(240, help="minutes"),
              account: str = typer.Option(..., help="the allocation the job is charged to (named in the job script)"),
              resp_hf_window: float = typer.Option(3.0, help="kcal/mol window of xtb conformers that get an HF single point")):
    """Export the HF/6-31G* steps of RESP for the project's molecule as a job bundle you run on a cluster
    yourself. MolForge makes no connection. Finish with `molforge import-qm`."""
    from molforge.core import session
    from molforge.core.ff import qmbundle
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    proj = Project.open(Path(directory))
    mol = session.load(proj).molecule
    if mol is None:
        typer.echo("this project has no molecule yet")
        raise typer.Exit(2)
    from molforge.core.build import polymer as pm
    mol = pm.qm_molecule(mol)                   # a polymer chain: its three-unit oligomer
    prof = ClusterProfile.load(cluster)
    if orca_setup:
        prof.qm_setup = list(orca_setup)
        prof.save()
    try:
        b = qmbundle.export_qm(proj, mol, prof, Resources(partition=partition, ntasks=cores, walltime_min=walltime,
                                                          account=account), hf_window=resp_hf_window, log=_log)
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    typer.echo(f"{b.id}: {b.folder}")


@app.command("cellulose-qm-bundle")
def cellulose_qm_bundle(directory: Path, cif: Path,
                        cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
                        account: str = typer.Option(..., help="the allocation to charge (named in the job script)"),
                        keep: str = typer.Option("A", help="the hydroxyl arrangement of the CIF's partly occupied sites"),
                        partition: str = "", cores: int = typer.Option(16, help="cores ORCA uses"),
                        walltime: int = typer.Option(1440, help="minutes"),
                        resp_hf_window: float = typer.Option(3.0, help="kcal/mol window of xtb conformers that get an "
                                                                       "HF single point")):
    """The RESP QM steps of cellulose I-beta's cellotetraose (ADR-0032) as a job bundle you run on a cluster
    yourself. The oligomer is cut from the CIF's crystal; MolForge makes no connection. Finish with
    `molforge cellulose-prepare`."""
    from molforge.core.build.cellulose import cut_oligomer
    from molforge.core.build.chain_crystal import CrystalError, read_crystal
    from molforge.core.ff import qmbundle
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    directory = Path(directory)
    proj = Project.open(directory) if (directory / "molforge.toml").exists() else Project.create(directory)
    try:
        crystal = read_crystal(cif, keep=keep)
    except CrystalError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    for k in ("block_note", "arrangement_note", "deuterium_note"):
        if crystal.meta["crystal"].get(k):
            _log(crystal.meta["crystal"][k])
    olig, groups = cut_oligomer(crystal)
    olig.name = "cellotetraose"
    finish = (f"molforge cellulose-prepare {rb._q(proj.root)} {rb._q(Path(cif).resolve())} --keep {keep} "
              f"--qm-results {rb._q(proj.root / 'results' / '{bid}')}")
    try:
        b = qmbundle.export_qm(proj, olig, ClusterProfile.load(cluster),
                               Resources(partition=partition, ntasks=cores, walltime_min=walltime, account=account),
                               hf_window=resp_hf_window, log=_log, finish=finish,
                               plan_extra={"cellulose": {"cif": str(Path(cif).resolve()), "keep": keep,
                                                         "residue_atoms": [len(g) for g in groups]}})
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    typer.echo(f"{b.id}: {b.folder}")


@app.command("cellulose-prepare")
def cellulose_prepare(directory: Path, cif: Path,
                      keep: str = typer.Option("A", help="the hydroxyl arrangement of the CIF's partly occupied sites"),
                      qm_results: Path = typer.Option(  # noqa: B008
                          None, help="the cellulose QM bundle copied back (results/<bundle id>); without it, RESP's "
                                     "QM runs here"),
                      face: str = typer.Option("110", help="the default face: 110, 1-10 or 100"),
                      out: Path = typer.Option(None, help="default: system/surfaces/cellulose_ib.json")):  # noqa: B008
    """Type and charge cellulose I-beta from its cellotetraose (RESP, three residue groups constrained to zero) and
    save the prepared file the Build Interface dialog lists. The lattice check (ADR-0032 section 3) comes next."""
    from molforge.core.build import cellulose as cel
    from molforge.core.build.chain_crystal import CrystalError
    from molforge.core.ff.charges import ChargeError
    from molforge.core.project import Project
    proj = Project.open(Path(directory))
    dest = Path(out) if out else proj.path("system", "surfaces", "cellulose_ib.json")
    try:
        p = cel.prepare(cif, dest, keep=keep, face=face, workdir=proj.path(".molforge", "cache", "cellulose"),
                        log=_log, qm_results=qm_results)
    except (CrystalError, ChargeError, cel.CelluloseError, FileNotFoundError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    proj.commit(f"cellulose: prepared {p.name} from {Path(cif).name}")
    typer.echo(f"prepared: {p}")


def _cel_prepared(proj, prepared):
    return Path(prepared) if prepared else proj.path("system", "surfaces", "cellulose_ib.json")


def _cel_charges(path: Path | None, rec: dict, n: int, workdir: Path):
    """Charges of the n-residue oligomer: from a LAMMPS data file (or a column of numbers), else RESP here."""
    import numpy as np

    from molforge.core.build import cellulose as cel
    if path is not None:
        if "Atoms" in Path(path).read_text(errors="replace"):
            from molforge.core.io.lammps_data import read_data
            return np.asarray(read_data(path).atoms["charge"], float), f"from {Path(path).name}"
        return np.loadtxt(path, ndmin=1), f"from {Path(path).name}"
    from molforge.core import workflow as wf
    olig, _, _, _ = cel.fit_oligomer(rec, n)
    r = wf.parametrize(olig, "resp", allow_analogs=True, workdir=workdir, log=_log)
    if not r.ok:
        raise typer.Exit(2)
    return np.asarray(olig.atoms["charge"], float), olig.meta.get("charges", {}).get("method", "RESP")


@app.command("cellulose-charge-set")
def cellulose_charge_set(directory: Path = typer.Argument(..., help="the cellulose project"),  # noqa: B008
                         results: Path = typer.Argument(..., help="a finished CP2K charges job on a unit cell of the "  # noqa: B008
                                                                  "prepared crystal: its results/<job> folder"),
                         name: str = typer.Option("periodic_pbe", help="the set's name (letters, digits, - and _)"),
                         label: str = typer.Option(None, help="the label slabs built with the set carry (default: "
                                                              "the job's level of theory and method)"),
                         prepared: Path = typer.Option(None, help="default: system/surfaces/cellulose_ib.json")):  # noqa: B008
    """Add a periodic DFT charge set to a prepared cellulose as a second, labelled set (ADR-0046 d). The job's
    charges are matched to the crystal's atoms, averaged per residue atom name and shifted to a neutral residue.
    The scores from molforge dft-score, if the job has them, are stored with the set. The residue table's charges
    stay the default: a slab takes the set only when Build Interface (or a surface spec's "charge_set") asks for it
    by name."""
    import json

    from ase.io import read

    from molforge.core.build import cellulose as cel
    from molforge.core.project import Project
    proj = Project.open(directory)
    path = _cel_prepared(proj, prepared)
    res = Path(results)
    try:
        plan = json.loads((res / "dft_plan.json").read_text(encoding="utf-8"))
        report = json.loads((res / "dft_report.json").read_text(encoding="utf-8"))
        at = read(str(res / "structure_run.extxyz"))
    except (OSError, ValueError) as e:
        typer.echo(f"{res}: not a finished CP2K job ({e})")
        raise typer.Exit(2) from None
    if plan.get("task") != "charges" or not report.get("charges"):
        typer.echo(f"{res.name}: not a charges job")
        raise typer.Exit(2)
    try:
        rec = cel.load_prepared(path)
        got = cel.residue_charges_from(rec, at.positions, at.get_chemical_symbols(), report["charges"]["charges"],
                                       cell=at.cell.array)
    except cel.CelluloseError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    st = plan.get("settings", {})
    lvl = f"{st.get('functional', '?')}{'-D3(BJ)' if st.get('d3') else ''}/{st.get('basis', '?')}"
    meth = "REPEAT" if (st.get("resp") or {}).get("repeat", True) else "periodic RESP"
    label = label or f"periodic {lvl} {meth} on the crystal (CP2K)"
    scores = None
    if (res / "esp_scores.json").is_file():
        sc = json.loads((res / "esp_scores.json").read_text(encoding="utf-8"))
        scores = {k: {"rms_V": v["rms_V"], "rms_vs_no_charges": v.get("rms_vs_no_charges")}
                  for k, v in sc["sets"].items()}
    note = (f"mean over the cell's residues (largest spread of one atom name {got['largest_spread']:.3f} e), "
            f"shifted by {got['shift_per_atom']:+.5f} e per atom to a neutral residue; fit RRMS "
            f"{report['charges'].get('rrms')}")
    cel.add_charge_set(path, name, got["residue"], label, note,
                       source={"job": res.name, "settings": st, "rrms": report["charges"].get("rrms"),
                               "points": report["charges"].get("points"), "esp_scores": scores,
                               "match_max_A": got["match_max_A"]})
    proj.commit(f"cellulose: charge set {name} from {res.name}")
    typer.echo(f"{path.name}: charge set '{name}' added ({label})")
    typer.echo(f"  {note}")
    typer.echo("  " + ", ".join(f"{k} {v:+.3f}" for k, v in got["residue"].items()))
    if scores:
        typer.echo("  scores on the job's potential (RMS, V): " + "; ".join(f"{k} {v['rms_V']:.3f}"
                                                                          for k, v in scores.items()))
    typer.echo(f"The default stays the residue table's charges; Build Interface offers '{name}' by name.")


@app.command("cellulose-bond-fit")
def cellulose_bond_fit(directory: Path,
                       qm_xyz: Path = typer.Option(..., help="the held QM optimisation (xyz, in the order of the "  # noqa: B008
                                                             "oligomer MolForge cuts from the crystal)"),
                       residues: int = typer.Option(2, help="residues of the oligomer: 2 (cellobiose) or 4"),
                       charges: Path = typer.Option(None, help="the oligomer's charges: a LAMMPS data file of it, "  # noqa: B008
                                                               "or one number per line; without it, RESP runs here"),
                       source: str = typer.Option("", help="where the QM geometry came from (kept with the fit)"),
                       prepared: Path = typer.Option(None, help="default: system/surfaces/cellulose_ib.json"),  # noqa: B008
                       apply: bool = typer.Option(False, help="keep the fit in the prepared file")):
    """Fit cellulose's ring bond rest lengths (c6-c6, c3-c6, c6-os; k kept) to a held QM geometry of an oligomer cut
    from the crystal (ADR-0032). The force field side holds the same dihedrals."""
    import json

    from molforge.core.build import cellulose as cel
    from molforge.core.ff import torsion_fit as tf
    from molforge.core.ff.resp import _read_xyz
    from molforge.core.project import Project
    proj = Project.open(Path(directory))
    pth = _cel_prepared(proj, prepared)
    rec = cel.load_prepared(pth)
    wd = proj.path(".molforge", "cache", "cellulose_bond_fit", f"n{residues}")
    q, qtext = _cel_charges(charges, rec, residues, wd / "resp")
    fit = cel.fit_ring_bonds(rec, residues, _read_xyz(qm_xyz), q, wd, tf.LEVEL, source or f"QM geometry {qm_xyz.name}",
                             qtext, log=_log)
    typer.echo(fit.text())
    out = proj.path("system", "surfaces", f"bond_fit_n{residues}.json")
    out.write_text(json.dumps(fit.to_dict(), indent=1), encoding="utf-8")
    typer.echo(f"fit written to {out}")
    if apply:
        if not fit.converged:
            typer.echo("the fit did not converge: not kept")
            raise typer.Exit(2)
        cel.set_bond_fit(pth, fit)
        proj.commit(f"cellulose: ring bond fit kept in {pth.name}")
        typer.echo(f"kept in {pth}; run the lattice check again")


@app.command("cellulose-ring-bundle")
def cellulose_ring_bundle(directory: Path, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
                          account: str = typer.Option(..., help="the allocation to charge (named in the job script)"),
                          partition: str = "single", cores: int = 16, hours: int = 14,
                          qm_results: Path = typer.Option(  # noqa: B008
                              None, help="the cellulose QM bundle the prepared file was made from (results/<id>); "
                                         "the cellotetraose's RESP is redone from it"),
                          bio_start: Path = typer.Option(None, help="cellobiose start geometry (xyz); default: the "  # noqa: B008
                                                                    "crystal's"),
                          bio_charges: Path = typer.Option(None, help="cellobiose charges (LAMMPS data or a column);"  # noqa: B008
                                                                      " default: RESP here"),
                          prepared: Path = typer.Option(None, help="default: system/surfaces/cellulose_ib.json")):  # noqa: B008
    """The cellulose ring-bond QM job (held cellotetraose for the fit; cellobiose frequencies for the ring check) as
    a bundle you run on a cluster yourself. MolForge makes no connection."""
    from molforge.core.build import cellulose as cel
    from molforge.core.build import cellulose_qm as cq
    from molforge.core.ff.resp import _read_xyz
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    proj = Project.open(Path(directory))
    pth = _cel_prepared(proj, prepared)
    rec = cel.load_prepared(pth)
    wd = proj.path(".molforge", "cache", "cellulose_ringqm")
    tq, ttext = cq.tetra_charges(rec, qm_results, wd / "tetra_resp", log=_log)
    bq, btext = _cel_charges(bio_charges, rec, 2, wd / "bio_resp")
    b = cq.export(proj, pth, ClusterProfile.load(cluster),
                  Resources(partition=partition, ntasks=cores, walltime_min=60 * hours, account=account),
                  bq, btext, tq, ttext, _read_xyz(bio_start) if bio_start else None, log=_log)
    typer.echo(f"{b['id']}: {b['folder']}\n  projected {b['estimate']}\n  README.txt has the commands")


@app.command("cellulose-ring-import")
def cellulose_ring_import(directory: Path, bundle_id: str,
                          source: Path = typer.Option(None, "--from", help="the copied-back folder"),  # noqa: B008
                          apply: bool = typer.Option(False, help="keep the cellotetraose fit in the prepared file")):
    """Fit and check a finished cellulose ring-bond QM bundle (copied back into results/<id>/)."""
    from molforge.core.build import cellulose_qm as cq
    from molforge.core.project import Project
    rep = cq.import_results(Project.open(Path(directory)), bundle_id, source, apply=apply, log=_log)
    for p in rep["problems"]:
        typer.echo(f"problem: {p}")
    typer.echo(f"report: results/{bundle_id}/ringqm_report.json")


@app.command("import-qm")
def import_qm(directory: Path, bundle_id: str,
              source: Path = typer.Option(  # noqa: B008
                  None, "--from", help="the copied-back folder (default: results/BUNDLE_ID/ in the project)"),
              resp_hf_window: float = typer.Option(3.0, help="the window the bundle was exported with")):
    """Finish RESP from a QM bundle you ran on a cluster: checks, ESP and the fit run on this computer."""
    from molforge.core import session
    from molforge.core import workflow as wf
    from molforge.core.ff.charges import ChargeError
    from molforge.core.project import Project
    proj = Project.open(Path(directory))
    st = session.load(proj)
    if st.molecule is None:
        typer.echo("this project has no molecule")
        raise typer.Exit(2)
    folder = Path(source) if source else proj.path("results", bundle_id)
    from molforge.core.build import polymer as pm
    chain = pm.chain_of(st.molecule)
    try:
        if chain is not None and chain.spec.n >= pm.OLIGOMER_UNITS:
            _, res, _ = pm.parametrize_chain(chain.spec, "resp", workdir=proj.path(".molforge", "cache", "ff"),
                                             log=_log, chain=chain, qm_results=folder)
        else:
            from molforge.core.ff.torsion_fit import fits_for
            res = wf.parametrize(st.molecule, "resp", log=_log, workdir=proj.path(".molforge", "cache", "ff"),
                                 resp_hf_window=resp_hf_window, qm_results=folder, fits=fits_for(proj))
    except (FileNotFoundError, ChargeError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    session.save(proj, st.molecule, None, None, res)
    _log(f"charges saved for {st.molecule.name}; continue with Pack Box in MolForge")


@app.command()
def conservation(directory: Path):
    """Network-conservation report: did every analysed exchange hold of the project keep its network (per
    mechanism)? Written to analysis/network_conservation.json."""
    from molforge.core.project import Project
    from molforge.core.protocol import analysis
    typer.echo(analysis.conservation_text(analysis.conservation_report(Project.open(Path(directory)))))


@app.command()
def cite(directory: Path,
         out: Path = typer.Option(None, "--out", "-o", help="the .bib file to write (default: "  # noqa: B008
                                                            "DIRECTORY/citations.bib)"),
         show: bool = typer.Option(False, "--show", help="print the BibTeX instead of writing a file")):
    """A BibTeX file of the papers to cite for what the project used: its force fields and charges, the programs
    that built, packed and cured it, LAMMPS and ORCA (with their own lists from the job folders) and the analysis
    libraries. Each entry says what it was used for."""
    from molforge.core import citations
    from molforge.core.project import Project
    proj = Project.open(Path(directory))
    if show:
        typer.echo(citations.for_project(proj).bibtex(f"the MolForge project {proj.name}"))
        return
    path, c = citations.write_project(proj, out)
    typer.echo(f"{len(c)} references written to {path}")
    for line in c.summary():
        typer.echo(f"  {line}")
    if c.notes:
        typer.echo(f"  and {len(c.notes)} citation(s) recorded as free text only, listed at the top of the file")


@app.command("import-results")
def import_results(directory: Path, job_id: str,
                   source: Path = typer.Option(  # noqa: B008
                       None, "--from", help="folder to copy the results from (default: results/JOB_ID/ in the "
                                            "project)")):
    """Load a job folder you copied back from the cluster: status, density statistics, diagnostics. A cure bundle is
    read as the Jobs page reads it: a replica network's cure is stored as that replica's network."""
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    proj = Project.open(Path(directory))
    if proj.path("system", "cure_jobs", job_id, "recipe.json").exists():      # a cure bundle (as the Jobs page)
        _import_cure_job(proj, Path(directory), job_id, source)
        return
    try:
        r = rb.import_results(proj, job_id, source, log=_log)
    except (KeyError, FileNotFoundError) as e:
        typer.echo(str(e).strip("'\""))
        raise typer.Exit(2) from e
    if (r["dest"] / "log.lammps").exists():
        _analyze(r["dest"])


@app.command()
def clone(directory: Path, job_id: str, name: str = typer.Option(None, help="name of the new protocol")):
    """Copy a job's inputs into the project as a new, editable protocol."""
    from molforge.core import workflow as wf
    from molforge.core.project import Project
    proj = Project.open(Path(directory))
    try:
        f = wf.clone_job(proj, job_id, name)
    except (KeyError, FileNotFoundError) as e:
        typer.echo(str(e).strip("'\""))
        raise typer.Exit(2) from e
    typer.echo(f"new protocol: {f.protocol}")


@app.command()
def submit(directory: Path, cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias"),
           protocol: str = typer.Option(None), partition: str = "", nodes: int = 1, ntasks: int = 1,
           cpus_per_task: int = 1, gpus: int = 0, walltime: int = typer.Option(60, help="minutes"),
           account: str = typer.Option(..., help="the allocation the job is charged to (named in the job script)"),
           env: str = typer.Option("", help="the cluster's LAMMPS environment (default: the profile's; see "
                                            "molforge cluster env-list)"),
           replicas: int = typer.Option(0, help="replica jobs (0 = default: 3 for property protocols, else 1)"),
           same_network: bool = typer.Option(False, help="for a crosslinked network: run every replica on the same network (default: each replica after the first builds its own network)")):
    """Stage the current protocol as a job and submit it to a cluster (SLURM or PBS)."""
    from molforge.core.project import Project
    from molforge.core.remote import jobs as rj
    from molforge.core.remote.scheduler import Resources

    proj = Project.open(Path(directory))
    files, pf = _protocol_files(proj, protocol)
    from molforge.core import workflow as wf
    n = replicas or wf.default_replicas(pf.read_text(encoding="utf-8"))
    res = Resources(partition=partition, nodes=nodes, ntasks=ntasks, cpus_per_task=cpus_per_task, gpus=gpus,
                    walltime_min=walltime, account=account, env=env)
    s = _cluster_session(cluster)
    try:
        jobs_ = rj.submit_files(proj, files, s.profile, s, res, pf.name.split(".", 1)[-1], replicas=n, log=_log,
                                 rebuild_network=not same_network)
    except rj.CompatibilityError as e:
        typer.echo(f"not submitted: {e}")
        raise typer.Exit(3) from e
    except wf.PreviewChargesError as e:
        typer.echo(str(e))
        raise typer.Exit(4) from e
    _log(f"{len(jobs_)} job(s) submitted ({', '.join(j.id for j in jobs_)}); follow them with "
         f"`molforge jobs {directory} --refresh`")


def _multi_session(root: Path, bid: str, sessions: dict):
    from molforge.core.remote import multibundle as mb
    alias = mb.plan(root, bid).get("cluster")
    if not alias:
        typer.echo(f"bundle {bid}: its plan.json names no cluster profile")
        raise typer.Exit(2)
    if alias not in sessions:
        sessions[alias] = _cluster_session(alias)
    return sessions[alias]


def _check_multi(root: Path, sessions: dict | None = None, bids: list[str] | None = None) -> list[dict]:
    """Ask the cluster about the multi-job bundles not yet fetched (or ``bids``)."""
    from molforge.core.remote import multibundle as mb
    from molforge.core.remote.profile import ClusterProfile
    sessions = {} if sessions is None else sessions
    out = []
    for bid in bids or mb.unfetched(root):
        s = _multi_session(root, bid, sessions)
        sched = getattr(getattr(s, "profile", None), "scheduler", None) or ClusterProfile.load(
            mb.plan(root, bid)["cluster"]).scheduler
        try:
            out.append(mb.check(root, s, bid, scheduler=sched, log=_log))
        except Exception as e:
            _log(f"bundle {bid}: error ({type(e).__name__}: {e})")
    return out


def _fetch_multi(root: Path, bids: list[str] | None, checkpoints: bool = False) -> list[dict]:
    """Fetch and import multi-job bundles: the named ones whatever their state (the person asked), else every
    unfetched one that has finished on the cluster. A named bundle still running is copied as a snapshot but not
    imported, so a later fetch (named or not) imports it once its runs end."""
    from molforge.core.remote import multibundle as mb
    sessions: dict = {}
    if bids:
        todo = bids
        for bid in bids:
            mb.clear_imported(root, bid)          # asked for again: whatever an earlier fetch imported is stale
        status = {it["bundle"]: it for it in _check_multi(root, sessions, bids)}
    else:
        todo = [it["bundle"] for it in _check_multi(root, sessions) if it.get("finished")
                and it["outcome"] != "fetched"]
        status = {}
    out = []
    for bid in todo:
        s = _multi_session(root, bid, sessions)
        try:
            r = mb.fetch(root, s, bid, checkpoints=checkpoints, log=_log)
        except mb.MultiBundleError as e:          # e.g. never submitted: say so, without a traceback
            typer.echo(f"bundle {bid}: {e}")
            raise typer.Exit(1)
        it = status.get(bid)
        if it is not None and not it.get("finished"):
            typer.echo(f"bundle {bid}: still {it['outcome']} ({it['ended']} of {it['runs']} run(s) ended); copied "
                       f"what is there so far, not imported. Fetch it again once the runs end.")
            out.append({**r, "imported": False})
            continue
        cmd = mb.importer(root, bid)
        _log(f"bundle {bid}: molforge {cmd} {root} {bid}")
        try:                         # click returns an Exit's code when not standalone
            code = typer.main.get_command(app).main([cmd, str(root), bid], standalone_mode=False)
        except SystemExit as e:
            code = e.code
        if isinstance(code, int) and code:
            typer.echo(f"bundle {bid}: copied back, but molforge {cmd} stopped (exit {code}); "
                       f"run molforge {cmd} \"{root}\" {bid} again once the cause is fixed")
            out.append({**r, "imported": False})
            continue
        mb.mark_imported(root, bid)
        out.append({**r, "imported": True})
    return out


@app.command()
def fetch(directory: Path, job_ids: list[str] = typer.Argument(None, help="the jobs or multi-job bundles "  # noqa: B008
                                                                        "(as many as you like); omit them to fetch "
                                                                        "every finished job bundle of the folder"),
          dumps: bool = True,
          checkpoints: bool = typer.Option(False, help="job bundles: also copy the checkpoints (ckpt_*.data)"),
          max_gb: float = typer.Option(None, help="the most to copy per job, in GB (default 20, or the "
                                                  "MOLFORGE_FETCH_MAX_GB setting)")):
    """Download cluster jobs' results into results/<job id>/. For a job bundle: copy its whole folder (not the
    checkpoints, unless asked) and import it, as Import Results does. Signs in with your cluster profile. Several
    job IDs are fetched one after another, as submit-bundle takes them. A job with more than the size limit to
    copy, or more than the free disk space, is refused before anything is copied."""
    if max_gb is not None:
        import os
        os.environ["MOLFORGE_FETCH_MAX_GB"] = str(max_gb)
    ids = list(job_ids or [])
    if len(ids) <= 1:
        _fetch_one(directory, ids[0] if ids else None, dumps, checkpoints)
        return
    failed = []
    for j in ids:
        try:
            _fetch_one(directory, j, dumps, checkpoints)
        except typer.Exit as e:
            if e.exit_code:
                failed.append(j)
    if failed:
        typer.echo(f"not fetched: {', '.join(failed)}")
        raise typer.Exit(2)


def _fetch_one(directory: Path, job_id: str | None, dumps: bool, checkpoints: bool) -> None:
    """``molforge fetch`` for one job ID, or every finished bundle when ``job_id`` is None."""
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote import jobs as rj
    from molforge.core.remote import multibundle as mb
    root = Path(directory)
    if job_id is not None and mb.is_multi(root, job_id):
        _fetch_multi(root, [job_id], checkpoints)
        return
    if not (root / "molforge.toml").is_file():
        if job_id is None and mb.find(root):
            if not _fetch_multi(root, None, checkpoints):
                typer.echo("no finished job bundles to fetch here")
            return
        typer.echo(f"{directory} is not a MolForge project" + (f" and has no bundle {job_id}" if job_id else ""))
        raise typer.Exit(2)
    proj = Project.open(root)
    if job_id is None:
        sessions = {}

        def session_for(alias):
            return sessions.setdefault(alias, _cluster_session(alias))
        items = rb.fetch_finished(proj, session_for, checkpoints=checkpoints, log=_log)
        multi = _fetch_multi(root, None, checkpoints) if mb.unfetched(root) else []
        if not items and not multi:
            typer.echo("no unfinished job bundles in this project")
        return
    row = next((j for j in proj.jobs() if j["id"] == job_id), None)
    if row is None or not row.get("profile"):
        typer.echo(f"{job_id}: no such cluster job")
        raise typer.Exit(2)
    if rb.is_bundle(row):
        rb.fetch_bundle(proj, _cluster_session(row["profile"]), job_id, checkpoints=checkpoints, log=_log)
        return
    rj.fetch(proj, _cluster_session(row["profile"]), row, dumps=dumps, log=_log)


def _dft_atoms(path: Path, vacuum: float, keep: str | None = None):
    """A structure for CP2K: anything ASE reads (CIF, extended XYZ, POSCAR, ...), else MolForge's own readers. A
    CIF with partly occupied sites (two hydrogen-bond arrangements, say) goes through MolForge's crystal reader,
    which keeps the arrangement ``keep`` names. A structure without a cell is centred in a box with ``vacuum`` Å
    on every side."""
    from ase.io import read

    from molforge.core.dft import common as dc
    if not Path(path).is_file():
        typer.echo(f"error: {path} does not exist")
        raise typer.Exit(2)
    if Path(path).suffix.lower() == ".cif" and keep:
        from molforge.core.build.chain_crystal import read_crystal
        return dc.to_atoms(read_crystal(path, keep=keep))
    try:
        at = read(str(path))
    except Exception as e_ase:
        if Path(path).suffix.lower() == ".cif":
            from molforge.core.build.chain_crystal import CrystalError, read_crystal
            try:
                return dc.to_atoms(read_crystal(path))
            except CrystalError as e:
                typer.echo(f"error: {path.name}: ASE: {e_ase}; MolForge's crystal reader: {e}"[:900]
                           + ("\n  If the CIF has partly occupied sites, choose an arrangement with --keep A"
                              " (or B)." if "valence" in str(e) else ""))
                raise typer.Exit(2) from None
        from molforge.core.io.importers import read_structure
        at = dc.to_atoms(read_structure(path).combined)
    part = sorted({k for k, v in (at.info.get("occupancy") or {}).items() if any(x < 0.999 for x in v.values())},
                  key=lambda k: int(k) if str(k).isdigit() else 0)
    if part:                       # ASE keeps every partly occupied site: two hydrogens where the crystal has one
        typer.echo(f"error: {Path(path).name} has {len(part)} partly occupied sites (two or more arrangements of the "
                   "same atoms). Choose one with --keep A (or B, ...), as the crystal builder does.")
        raise typer.Exit(2)
    if not at.cell.any():
        at.center(vacuum=vacuum)
        at.pbc = False
    return at


@app.command(name="dft-bundle")
def dft_bundle(directory: Path = typer.Argument(..., help="the project the job belongs to"),  # noqa: B008
               structure: Path = typer.Option(None, help="the structure: CIF, extended XYZ, POSCAR or any file "  # noqa: B008
                                                         "MolForge imports; for --task binding, the complex"),
               task: str = typer.Option("energy", help="energy (forces and stress) | relax (positions) | "
                                                       "cell (positions and cell) | binding | frames | charges "
                                                       "(periodic REPEAT charges, ADR-0046)"),
               resp_sampling: str = typer.Option("sphere", help="--task charges: sphere (every grid point outside "
                                                               "the atoms' UFF radii) | slab (points above a surface)"),
               resp_stride: int = typer.Option(2, help="--task charges: every Nth grid point per direction"),
               resp_slab_atoms: str = typer.Option(None, help="--task charges, slab: the surface atoms, 1-based, "
                                                             "e.g. 1-64,130"),
               resp_slab_range: str = typer.Option("3,5", help="--task charges, slab: Å above the surface atoms"),
               resp_equal: list[str] = typer.Option([], help="--task charges: atoms (1-based) held to one charge, "  # noqa: B008
                                                            "e.g. 3,4,5 (repeat for more groups)"),
               resp_sum: list[str] = typer.Option([], help="--task charges: atoms (1-based) whose charges add up to "  # noqa: B008
                                                          "a target, e.g. 3,4,5=0 (repeat for more)"),
               no_repeat: bool = typer.Option(False, "--no-repeat", help="--task charges: plain periodic RESP "
                                              "(heavy atoms restrained to zero) instead of REPEAT"),
               frames: Path = typer.Option(None, help="--task frames: a LAMMPS dump whose frames get single "  # noqa: B008
                                                      "points (needs --data)"),
               data: Path = typer.Option(None, help="--task frames: the run's data file (the elements, by atom id)"),  # noqa: B008
               every: int = typer.Option(10, help="--task frames: every Nth frame"),
               max_frames: int = typer.Option(20, help="--task frames: at most this many frames"),
               slab: Path = typer.Option(None, help="--task binding: the slab alone, in the same cell"),  # noqa: B008
               molecule: Path = typer.Option(None, help="--task binding: the molecule alone, in the same cell"),  # noqa: B008
               cluster: str = typer.Option(..., callback=_known_cluster, help="the cluster profile"),
               account: str = typer.Option(..., help="the allocation the bundle charges"),
               setup: list[str] = typer.Option(..., help="a line that makes CP2K available on the cluster, "  # noqa: B008
                                                         "e.g. \"module load cp2k/2024.1\" (repeat for more)"),
               partition: str = typer.Option("single", help="the partition"),
               cores: int = typer.Option(16, help="MPI tasks on one node (8, 16 or 32)"),
               walltime: int = typer.Option(60, help="minutes asked for; the SUs held are cores x this"),
               no_d3: bool = typer.Option(False, "--no-d3", help="leave out the D3(BJ) dispersion"),
               cutoff: float = typer.Option(400.0, help="plane-wave cut-off of the density grid (Ry)"),
               rel_cutoff: float = typer.Option(50.0, help="REL_CUTOFF (Ry)"),
               basis: str = typer.Option(None, help="the basis set, from CP2K's BASIS_MOLOPT (default "
                                                    "DZVP-MOLOPT-SR-GTH; TZV2P-MOLOPT-GTH for --task charges)"),
               kspacing: float = typer.Option(0.25, help="k-point spacing, Å⁻¹ with 2π (Γ only above 20 Å)"),
               kpoints: str = typer.Option(None, help="an explicit mesh, e.g. 6x6x6 (instead of --kspacing)"),
               charge: int = typer.Option(0, help="total charge"),
               multiplicity: int = typer.Option(1, help="spin multiplicity (UKS above 1)"),
               vacuum: float = typer.Option(8.0, help="Å of vacuum around a structure that has no cell"),
               relax_first: bool = typer.Option(False, "--relax-first", help="--task cell: relax the positions in "
                                                "the given cell first, then the cell, in one job (positions far "
                                                "from a minimum, such as an X-ray file's hydrogens)"),
               keep: str = typer.Option(None, help="a CIF with partly occupied sites: the arrangement to keep "
                                                   "(A, B, ...; as the crystal builder)"),
               title: str = typer.Option(None, help="the job's name (default cp2k_<task>_<structure>)"),
               launcher: str = typer.Option(None, help="how CP2K starts: srun (SLURM's default), mpirun, none (the "
                                                      "command starts its own processes), or a command line"),
               exe: str = typer.Option(None, help="the CP2K command (default: cp2k.psmp, cp2k.popt or cp2k, "
                                                 "whichever the set-up lines put on PATH)")):
    """A CP2K job bundle (ADR-0045) as a project job: PBE-D3(BJ), DZVP-MOLOPT-SR-GTH with GTH-PBE pseudopotentials
    from CP2K's own data folder, k-points from a spacing. The README names the allocation and the SUs held; MolForge
    makes no connection. Then submit-bundle, jobs --bundles and fetch, as for any bundle; Import Results writes
    dft_report.json."""
    import numpy as np

    from molforge.core.dft import bundle as dftb
    from molforge.core.dft import cp2k
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    if cores not in (8, 16, 32):
        typer.echo("--cores: 8, 16 or 32 (the cluster's core blocks)")
        raise typer.Exit(2)
    mesh = None
    if kpoints:
        try:
            mesh = tuple(int(x) for x in kpoints.lower().split("x"))
            assert len(mesh) == 3 and min(mesh) >= 1
        except (ValueError, AssertionError):
            typer.echo(f"--kpoints {kpoints!r}: three positive integers, e.g. 6x6x6")
            raise typer.Exit(2) from None
    resp = {}
    if task == "charges":
        def _ids(text):
            out = []
            for tok in text.replace(" ", "").split(","):
                if not tok:
                    continue
                a, _, b = tok.partition("-")
                out += list(range(int(a), int(b) + 1)) if b else [int(a)]
            return out
        try:
            resp = {"sampling": resp_sampling, "stride": resp_stride, "repeat": not no_repeat,
                    "equal": [_ids(g) for g in resp_equal]}
            sums = []
            for c in resp_sum:
                atoms, eq, target = c.partition("=")
                if not eq:
                    typer.echo(f"--resp-sum {c}: give the atoms and the target, e.g. 3,4,5=0")
                    raise typer.Exit(2)
                sums.append({"atoms": _ids(atoms), "target": float(target)})
            resp["sums"] = sums
            if resp_sampling == "slab":
                if not resp_slab_atoms:
                    typer.echo("--resp-sampling slab needs --resp-slab-atoms (the surface atoms, 1-based)")
                    raise typer.Exit(2)
                resp["slab_atoms"] = _ids(resp_slab_atoms)
                resp["slab_range"] = tuple(float(x) for x in resp_slab_range.split(","))
        except ValueError as e:
            typer.echo(f"--task charges: {e}")
            raise typer.Exit(2) from None
    basis = basis or (cp2k.CHARGES_BASIS if task == "charges" else cp2k.Settings.basis)
    cfg = cp2k.Settings(d3=not no_d3, cutoff_ry=cutoff, rel_cutoff_ry=rel_cutoff, basis=basis, kspacing=kspacing,
                        kpoints=mesh,
                        charge=charge, multiplicity=multiplicity, resp=resp)
    if task == "frames":
        if frames is None or data is None:
            typer.echo("--task frames needs --frames (a LAMMPS dump) and --data (the run's data file)")
            raise typer.Exit(2)
        from molforge.core.dft import common as dc
        got = dc.frames_from_dump(frames, data, every=every, max_frames=max_frames)
        parts = [(f"frame_{k + 1:04d}", a) for k, a in enumerate(got)]
        structure = Path(frames)
    elif structure is None:
        typer.echo("--structure is needed (or --task frames with --frames and --data)")
        raise typer.Exit(2)
    elif task == "binding":
        if slab is None or molecule is None:
            typer.echo("--task binding needs --slab and --molecule, each in the complex's cell")
            raise typer.Exit(2)
        parts = [("complex", _dft_atoms(structure, vacuum, keep)), ("slab", _dft_atoms(slab, vacuum, keep)),
                 ("molecule", _dft_atoms(molecule, vacuum, keep))]
        cells = [np.asarray(a.cell, float) for _, a in parts]
        if any(not np.allclose(c, cells[0], atol=1e-3) for c in cells[1:]):
            typer.echo("the complex, slab and molecule must share one cell (same box, so the basis and grid match)")
            raise typer.Exit(2)
    elif task in cp2k.TASKS:
        parts = [("run", _dft_atoms(structure, vacuum, keep))]
    else:
        typer.echo(f"--task {task!r}: energy, relax, cell, charges, binding or frames")
        raise typer.Exit(2)
    proj = Project.open(Path(directory)) if (Path(directory) / ".molforge").exists() else Project.create(directory)
    res = Resources(partition=partition, ntasks=cores, walltime_min=walltime, account=account)
    try:
        b = dftb.export(proj, parts, task, ClusterProfile.load(cluster), res, list(setup), cfg,
                        title or f"cp2k_{task}_{Path(structure).stem}", log=typer.echo, launcher=launcher, exe=exe,
                        relax_first=relax_first)
    except ValueError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(1) from None
    for r in b["runs"]:
        typer.echo(f"  {r['input']}: {r['formula']}, {r['n_atoms']} atoms, k-points {r['kpoints']}")
    typer.echo(f"{b['folder'] / 'README.txt'}\nThen: molforge submit-bundle {directory} {b['job']}")


@app.command(name="dft-score")
def dft_score(directory: Path = typer.Argument(..., help="the project"),  # noqa: B008
              job: str = typer.Argument(..., help="a finished CP2K charges job (dft-bundle --task charges)"),
              charges: list[str] = typer.Option([], help="NAME=FILE: a charge set to score, one charge per atom in "  # noqa: B008
                                                         "the job's atom order (a JSON list, or one number per "
                                                         "line); repeat for more")):
    """How well charge sets reproduce a periodic DFT potential (ADR-0046): the RRMS of each on the points CP2K's
    RESP fit used, with the best constant offset (REPEAT). CP2K's own fit is always scored first: its RRMS must
    match the one CP2K printed, the check that MolForge picked the same points and built the same potential.
    No charges at all gives the scale (the offset alone). Writes esp_scores.json in the job's results folder."""
    from molforge.core.dft import esp_score as es
    sets = {}
    for spec in charges:
        name, sep, path = spec.partition("=")
        if not sep or not name or not path:
            typer.echo(f"--charges {spec!r}: NAME=FILE")
            raise typer.Exit(2)
        try:
            sets[name] = es.read_charges(Path(path))
        except (OSError, ValueError) as e:
            typer.echo(f"--charges {name}: {e}")
            raise typer.Exit(2) from None
    folder = Path(directory) / "results" / job
    if not folder.is_dir():
        typer.echo(f"no results for job {job} under {directory} (molforge fetch brings them back)")
        raise typer.Exit(2)
    try:
        out = es.score_job(folder, sets)
    except (OSError, ValueError) as e:
        typer.echo(str(e))
        raise typer.Exit(2) from None
    cp = out["cp2k"]
    typer.echo(f"job {job}: {out['points']} fit points (CP2K: {cp['points']}), cube {out['cube']} "
               f"(stride {out['cube_stride']})")
    typer.echo(f"  {'charge set':28s} {'RRMS':>8s} {'RMS (V)':>9s} {'vs none':>8s} {'offset (V)':>10s} "
               f"{'total':>8s}")
    for name, s in out["sets"].items():
        typer.echo(f"  {name:28s} {s['rrms']:8.4f} {s['rms_V']:9.4f} {s['rms_vs_no_charges']:8.3f} "
                   f"{s['offset_V']:10.4f} {s['total_charge']:8.3f}")
    typer.echo("  vs none: the RMS over the RMS with no charges, the share of the charge-dependent potential left "
               "unexplained (RRMS divides by the whole potential, whose mean can be large)")
    fit = out["sets"]["CP2K fit"]["rrms"]
    if cp.get("rrms"):
        rel = abs(fit - cp["rrms"]) / cp["rrms"]
        typer.echo(f"  check: CP2K printed RRMS {cp['rrms']:.4f} for its fit; MolForge gets {fit:.4f} "
                   f"({100 * rel:.1f} % apart){'' if rel < 0.05 else ' - NOT the same: do not use these scores'}")
    typer.echo(f"saved {folder / 'esp_scores.json'}")


@app.command(name="submit-bundle")
def submit_bundle(directory: Path, job_ids: list[str] = typer.Argument(..., help="the bundle jobs (molforge jobs), "  # noqa: B008
                                                                            "or multi-job bundles (bundles/<id>)"),
                  again: bool = typer.Option(False, "--again", help="submit even when another bundle from this "
                                             "folder with the same runs was submitted (spends the SUs again)")):
    """Upload exported job bundles and run their submit.sh on the cluster, as their README.txt says to, signing in
    with your cluster profile. A bundle already submitted is recorded, not submitted again; one that stopped
    part-way submits only its missing jobs; one with the same runs as a bundle submitted before is refused unless
    --again. Then molforge jobs
    --bundles follows them and molforge fetch brings them back. Multi-job bundles (sorption, solvation, water) are
    named by their id under the folder's bundles/; the folder need not be a project."""
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote import multibundle as mb
    root = Path(directory)
    multi = [j for j in job_ids if mb.is_multi(root, j)]
    single = [j for j in job_ids if j not in multi]
    if single:
        if not (root / "molforge.toml").is_file():
            typer.echo(f"not job bundles under {directory}: {', '.join(single)}")
            raise typer.Exit(2)
        proj = Project.open(root)
        rows = {j["id"]: j for j in proj.jobs()}
        bad = [j for j in single if j not in rows or not rb.is_bundle(rows[j])]
        if bad:
            typer.echo(f"not job bundles of this project: {', '.join(bad)}")
            raise typer.Exit(2)
        _submit_bundles(proj, single, again=again)
    sessions: dict = {}
    for i, bid in enumerate(multi):
        try:
            mb.submit(root, _multi_session(root, bid, sessions), bid, log=_log, again=again)
        except Exception as e:
            typer.echo(f"{bid}: not submitted: {e}")
            if multi[i + 1:]:
                typer.echo(f"not tried: {', '.join(multi[i + 1:])}; fix the cause, then molforge submit-bundle again")
            raise typer.Exit(1) from None


def _submit_bundles(proj, job_ids: list[str], again: bool = False) -> None:
    """Submit bundles, one sign-in per cluster; exit 1 at the first that fails."""
    from molforge.core.remote import bundle as rb
    rows = {j["id"]: j for j in proj.jobs()}
    by_alias: dict[str, list[str]] = {}
    for j in job_ids:
        by_alias.setdefault(rows[j]["profile"], []).append(j)
    for alias, ids in by_alias.items():
        items = rb.submit_bundles(proj, _cluster_session(alias), ids, log=_log, again=again)
        for it in items:
            if "error" in it:
                typer.echo(f"{it['job']}: not submitted: {it['error']}")
                left = ids[len(items):]
                if left:
                    typer.echo(f"not tried: {', '.join(left)}; fix the cause, then molforge submit-bundle again")
                raise typer.Exit(1)


@app.command()
def sorption(folder: Path = typer.Argument(..., help="a folder for the runs and results"),  # noqa: B008
             framework: Path = typer.Option(None, help="the host crystal: CIF, POSCAR or extended XYZ"),  # noqa: B008
             model: str = typer.Option(None, help="the framework model: a JSON file of per-element eps_K, sigma, "
                                                  "charge with its source (see core/sorption/framework.py)"),
             box: float = typer.Option(None, help="no framework: bulk gas in a cubic box of this edge (Å), to "
                                                  "check the gas model's density against Peng-Robinson"),
             sorbate: str = typer.Option(..., help="ch4, co2, n2 or he (TraPPE; helium for void fractions)"),
             temperature: float = typer.Option(300.0, "--T", help="K"),
             pressures: str = typer.Option(..., help="bar, comma-separated"),
             replicas: int = typer.Option(1, help="independent seeds per pressure"),
             repeats: str = typer.Option("auto", help="supercell repeats a,b,c (auto: twice the cutoff)"),
             steps: int = typer.Option(20000, help="Monte Carlo steps per run"),
             exchanges: int = typer.Option(10, help="insertion/deletion attempts per step"),
             moves: int = typer.Option(10, help="translation/rotation attempts per step"),
             sample: int = typer.Option(20, help="record N and U every this many steps"),
             pore_volume: float = typer.Option(None, help="helium pore volume in Å³ per simulation cell, for "
                                                          "the excess loading (molforge henry --sorbate he)"),
             bundle: bool = typer.Option(False, "--bundle", help="export a cluster bundle instead of running here"),
             cluster: str = typer.Option(None, callback=_known_cluster, help="the cluster profile (with --bundle)"),
             account: str = typer.Option(None, help="the allocation the bundle charges (required with --bundle)"),
             partition: str = typer.Option("single", help="the partition (charged per core-hour)"),
             reference: list[Path] = typer.Option(None, help="a reference isotherm CSV to plot beside the "  # noqa: B008
                                                             "result (P_bar and mol_per_kg, per_cell or "
                                                             "density_mol_L; '# label: ...' names it); repeatable"),
             timing_from: Path = typer.Option(None, help="a returned sorption bundle of the same host and "  # noqa: B008
                                                         "sorbate: project the run time from its slowest run's "
                                                         "cluster timing (at full loading) instead of a pilot here")):
    """An adsorption isotherm on a rigid host by GCMC (ADR-0039): LAMMPS fix gcmc, pure Monte Carlo, the fugacity
    from Peng-Robinson; each pressure's absolute (and, with --pore-volume, excess) loading with its SE, the isosteric
    heat by the fluctuation formula, the acceptance rates. Runs here, or with --bundle as one-core runs packed into
    32/16/8-core jobs after a pilot here times them."""
    from molforge.core.sorption import bundle as sb
    from molforge.core.sorption import framework as fw
    from molforge.core.sorption import workflow as sw
    from molforge.core.sorption.inputs import MCSettings
    from molforge.core.sorption.sorbates import SorbateError
    from molforge.core.sorption.sorbates import sorbate as get_sorbate
    if (box is None) == (framework is None) or (framework is not None and not model):
        typer.echo("error: give --framework and --model, or --box for bulk gas")
        raise typer.Exit(2)
    try:
        sb_ = get_sorbate(sorbate)
        if box is not None:
            host = sw.empty_box(box)
            mdl = host.model
            fw.check_widths(host.crystal.cell, mdl.cutoff)
        else:
            mdl = sw.model_from(model)
            rep = None if repeats == "auto" else tuple(int(x) for x in repeats.split(","))
            host = sw.host_from(framework, mdl, rep)
        ps = [float(x) for x in pressures.split(",") if x.strip()]
    except (ValueError, fw.FrameworkError, SorbateError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    if bundle and not (cluster and account):
        typer.echo("error: --bundle needs --cluster and --account (every bundle names the allocation it charges)")
        raise typer.Exit(2)
    cfg = MCSettings(steps=steps, exchanges=exchanges, moves=moves, sample=sample)
    label = f"{sb_.key}_{'box' if box is not None else framework.stem}_{temperature:g}K"
    root = Path(folder)
    plan = root / "sorption" / label
    typer.echo(f"host {host.crystal.name}: {host.cells} unit cell(s), {len(host.crystal.z)} atoms; model {mdl.name} "
               f"({mdl.source}){'' if mdl.checked else ' [values not yet checked against the source]'}")
    try:
        runs = sw.plan_isotherm(plan, host, sb_, temperature, ps, replicas, cfg, pore_volume)
    except fw.FrameworkError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    if bundle:
        from molforge.core.remote.profile import ClusterProfile
        if timing_from is not None:
            t = sw.cluster_seconds_per_attempt(timing_from)
            if t is None:
                typer.echo(f"error: {timing_from} has no returned GCMC run with a LAMMPS loop time")
                raise typer.Exit(2)
            hours = t[0] * (exchanges + moves) * steps / 3600.0
            typer.echo(f"timing from {Path(timing_from).name}/{t[1]}: {t[0] * 1000:.1f} ms per attempt on the "
                       f"cluster -> {hours:.2f} h per run")
            margin = 1.3          # measured there, at full loading, like a continuation
            timing = f"the cluster timing of {Path(timing_from).name}/{t[1]}"
        else:
            pil = sw.pilot(plan / "pilot", host, sb_, temperature, max(ps), cfg)
            typer.echo(f"pilot at {max(ps):g} bar: {pil['s_per_step'] * 1000:.1f} ms/step here -> "
                       f"{pil['hours_per_run']:.2f} h per run; insertion acceptance {pil['acceptance']}")
            hours = pil["hours_per_run"]
            # a host's pilot times a nearly empty framework (the loading grows through the run): ask for 2× there
            margin = 1.5 if box is not None else 2.0
            timing = f"a pilot here at {max(ps):g} bar"
        b = sb.export(root, runs, ClusterProfile.load(cluster), account, hours, label, partition, margin=margin,
                      timing=timing)
        typer.echo(f"bundle {b['id']}: {len(runs)} run(s), {len(b['jobs'])} job(s), at most {b['su']:.1f} SU on "
                   f"{account}\n{b['folder'] / 'README.txt'}")
        return
    from molforge.core.sorption import run as sr
    results = {}
    for d in runs:
        sr.execute(d)
        results[d.name] = sr.finish(d)
        r = results[d.name]
        amount = (f"{r['density_mol_L']:.4f} ± {r['density_mol_L_se']:.4f} mol/L (Peng-Robinson "
                  f"{r['pr_density_mol_L']:.4f})" if box is not None else
                  f"N/cell {r['per_cell']:.4f} ± {r['per_cell_se']:.4f}  {r['mol_per_kg']:.4f} mol/kg  "
                  f"q_st {r['q_st_kJ']:.2f} kJ/mol")
        typer.echo(f"  {d.name}: P {r['P_bar']:g} bar (phi {r['phi']:.4f})  {amount}"
                   f"{'' if r['drift']['equilibrated'] else '  NOT EQUILIBRATED'}")
    rows = sw.combine(results)
    meta0 = sw.read_meta(runs[0])
    out = sw.write_csv(rows, plan / "isotherm.csv", sw.head_lines(meta0), bulk=box is not None)
    refs = [sw.read_reference(r) for r in reference or []]
    figs = sw.plot_isotherm(rows, plan / "isotherm", sw.title_for(meta0), refs)
    typer.echo(str(out))
    for f in figs:
        typer.echo(str(f))


@app.command("sorption-import")
def sorption_import(folder: Path = typer.Argument(..., help="the folder the bundle was exported from"),  # noqa: B008
                    bundle_id: str = typer.Argument(..., help="the bundle's id (sorption-YYYYMMDD-HHMMSS)"),
                    reference: list[Path] = typer.Option(None, help="a reference isotherm CSV to plot beside "  # noqa: B008
                                                                    "the result (as for molforge sorption); "
                                                                    "repeatable")):
    """Analyse a sorption bundle the user copied back into <folder>/results/<id>/: every run, the isotherm table
    with replicas combined, failed runs named."""
    from molforge.core.sorption import bundle as sb
    from molforge.core.sorption import workflow as sw
    try:
        out = sb.import_results(folder, bundle_id)
    except sb.SorptionBundleError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    for name, why in out["failed"].items():
        typer.echo(f"  {name}: FAILED ({why})")
    for name, r in out["runs"].items():
        if r.get("truncated"):
            typer.echo(f"  {name}: {r['truncated']}")
    gc = {k: v for k, v in out["runs"].items() if "P_bar" in v}
    for k, v in out["runs"].items():
        if "P_bar" not in v:
            typer.echo(f"  {k}: {json.dumps({x: v[x] for x in v if not isinstance(v[x], dict)}, default=float)}")
    if gc:
        rows = sw.combine(gc)
        src = Path(folder) / "results" / bundle_id
        first = next(p for p in (src / "runs").iterdir() if p.name in gc)
        bulk = sw.read_meta(first).get("framework") == "empty box"
        out_csv = sw.write_csv(rows, src / "isotherm.csv", sw.head_lines(sw.read_meta(first)), bulk=bulk)
        for r in rows:
            if bulk:
                typer.echo(f"  P {r['P_bar']:g} bar: {r['density_mol_L']:.4f} ± {r['density_mol_L_se']:.4f} mol/L, "
                           f"Peng-Robinson {r['pr_density_mol_L']:.4f} ({r['replicas']} replica(s))"
                           f"{'' if r['equilibrated'] else ', NOT EQUILIBRATED'}")
                continue
            typer.echo(f"  P {r['P_bar']:g} bar: {r.get('mol_per_kg', float('nan')):.4f} ± "
                       f"{r.get('mol_per_kg_se', float('nan')):.4f} mol/kg, q_st {r.get('q_st_kJ', float('nan')):.2f} "
                       f"kJ/mol ({r['replicas']} replica(s)){'' if r['equilibrated'] else ', NOT EQUILIBRATED'}"
                       + (f", {r['truncated']} stopped early" if r.get("truncated") else ""))
        refs = [sw.read_reference(r) for r in reference or []]
        figs = sw.plot_isotherm(rows, src / "isotherm", sw.title_for(sw.read_meta(first)), refs)
        typer.echo(str(out_csv))
        for f in figs:
            typer.echo(str(f))


@app.command("water-mu")
def water_mu(folder: Path = typer.Argument(..., help="a folder for the runs and the bundle"),  # noqa: B008
             temperature: float = typer.Option(298.0, "--T", help="temperature (K)"),
             replicas: int = typer.Option(2, help="independent replicas of every window"),
             production_ps: float = typer.Option(500.0, help="production per window (ps)"),
             equilibrate_ps: float = typer.Option(100.0, help="equilibration per window (ps)"),
             ms_per_step: float = typer.Option(0.0, help="skip the local timing: ms per step to size the jobs"),
             cluster: str = typer.Option(..., callback=_known_cluster, help="the cluster profile"),
             account: str = typer.Option(..., help="the allocation the bundle charges"),
             partition: str = typer.Option("single", help="the partition")):
    """TIP3P's own saturated chemical potential (ADR-0039 caution 3), the reference a humidity needs: one molecule
    decoupled from its liquid in 22 windows (charges, then soft-core LJ), BAR between them, each window and replica
    one core, as a cluster bundle. The pair settings are GAFF's (10 Å, tail, PPPM), those of the uptake runs."""
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.sorption import bundle as sb
    from molforge.core.sorption import water as wm
    cfg = wm.FepSettings(production_ps=production_ps, equilibrate_ps=equilibrate_ps)
    root = Path(folder)
    plan = root / f"water_mu_{temperature:g}K"
    runs = wm.plan(plan / "runs", temperature, replicas, cfg)
    if ms_per_step <= 0:
        ms_per_step = wm.pilot_ms_per_step(plan / "pilot", temperature, cfg)
        timing = f"a 1000-step pilot here ({ms_per_step:.1f} ms/step)"
    else:
        timing = f"{ms_per_step:g} ms/step as given"
    hours = wm.hours_per_window(ms_per_step, cfg)
    typer.echo(f"{len(runs)} window run(s): {ms_per_step:.1f} ms/step -> {hours:.2f} h per window")
    b = sb.export(root, runs, ClusterProfile.load(cluster), account, hours,
                  f"TIP3P mu_sat at {temperature:g} K ({len(wm.windows())} windows x {replicas})", partition,
                  margin=1.5, timing=timing, importer="water-mu-import")
    typer.echo(f"bundle {b['id']}: {len(runs)} run(s), {len(b['jobs'])} job(s), at most {b['su']:.1f} SU on "
               f"{account}\n{b['folder'] / 'README.txt'}")


@app.command("water-mu-import")
def water_mu_import(folder: Path = typer.Argument(..., help="the folder the bundle was exported from"),  # noqa: B008
                    bundle_id: str = typer.Argument(..., help="the bundle's id")):
    """BAR over a returned water-mu bundle: TIP3P's μ_ex, its saturation fugacity (the vapour pressure a humidity
    is measured against) and the liquid density, each with its SE; written to water_mu_<T>K.json in the bundle."""
    from molforge.core.sorption import water as wm
    src = Path(folder) / "results" / bundle_id
    if not (src / "runs").is_dir() and (src / bundle_id / "runs").is_dir():
        src = src / bundle_id
    try:
        r = wm.analyse(src)
    except ValueError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    typer.echo(f"TIP3P at {r['T']:g} K ({r['replicas']} replica(s) x {r['windows']} windows):")
    typer.echo(f"  mu_ex {r['mu_ex_kcal']:.3f} +- {r['mu_ex_se']:.3f} kcal/mol (charges {r['charge_part']:.3f}, "
               f"LJ {r['lj_part']:.3f}); per replica " + ", ".join(f"{v:.3f}" for v in r["per_replica"].values()))
    typer.echo(f"  liquid density {r['density_g_cm3']:.4f} g/cm3")
    typer.echo(f"  saturation fugacity {r['f_sat_bar'] * 1000:.2f} +- {r['f_sat_se_bar'] * 1000:.2f} mbar "
               f"(a humidity's relative SE {100 * r['humidity_relative_se']:.0f} %)")
    typer.echo(str(src / f"water_mu_{r['T']:g}K.json"))


@app.command("water-uptake")
def water_uptake(folder: Path = typer.Argument(..., help="a folder for the runs and the bundle"),  # noqa: B008
                 data: list[Path] = typer.Option(..., help="a host's data file (repeat: one per network)"),  # noqa: B008
                 params: list[Path] = typer.Option(..., help="its parameter include, in the same order"),  # noqa: B008
                 name: list[str] = typer.Option(None, help="a name for each host (default network_1, ...)"),  # noqa: B008
                 fugacity_mbar: list[float] = typer.Option(None, help="water fugacities (mbar); default "  # noqa: B008
                                                                      "6, 10, 15, 20, 28, 38, 50, 70"),
                 temperature: float = typer.Option(298.0, "--T", help="temperature (K)"),
                 production_ps: float = typer.Option(2000.0, help="hybrid GCMC/MD production (ps)"),
                 equilibrate_ps: float = typer.Option(200.0, help="dry NPT before any water (ps)"),
                 ms_per_step: float = typer.Option(..., help="one-core MD speed of the host on the cluster (ms/step)"),
                 timing: str = typer.Option("as given", help="where ms-per-step came from (shown in the README)"),
                 cluster: str = typer.Option(..., callback=_known_cluster, help="the cluster profile"),
                 account: str = typer.Option(..., help="the allocation the bundle charges"),
                 partition: str = typer.Option("single", help="the partition")):
    """Water uptake of flexible hosts (ADR-0039 §6, roadmap 7.4): TIP3P inserted and deleted by fix gcmc while NPT
    MD lets the host swell, one run per host and fugacity, each one core, as a cluster bundle. Humidities follow
    on import from TIP3P's own saturation fugacity (water-mu-import)."""
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.sorption import bundle as sb
    from molforge.core.sorption import uptake as up
    if len(data) != len(params):
        typer.echo("error: give one --params for every --data")
        raise typer.Exit(2)
    names = list(name or []) or [f"network_{i + 1}" for i in range(len(data))]
    if len(names) != len(data):
        typer.echo("error: give one --name for every --data, or none")
        raise typer.Exit(2)
    cfg = up.UptakeSettings(T=temperature, production_ps=production_ps, equilibrate_ps=equilibrate_ps)
    root = Path(folder)
    runs = up.plan(root / f"uptake_{temperature:g}K" / "runs", list(zip(names, data, params)),
                   tuple(fugacity_mbar or up.FUGACITIES_MBAR), cfg)
    hours = up.hours_per_run(ms_per_step, cfg)
    typer.echo(f"{len(runs)} run(s): {ms_per_step:g} ms/step -> {hours:.2f} h per run")
    b = sb.export(root, runs, ClusterProfile.load(cluster), account, hours,
                  f"water uptake at {temperature:g} K ({len(data)} host(s) x {len(runs) // len(data)} fugacities)",
                  partition, margin=1.5, timing=f"{ms_per_step:g} ms/step {timing}", importer="water-uptake-import")
    typer.echo(f"bundle {b['id']}: {len(runs)} run(s), {len(b['jobs'])} job(s), at most {b['su']:.1f} SU on "
               f"{account}\n{b['folder'] / 'README.txt'}")


@app.command("water-uptake-import")
def water_uptake_import(folder: Path = typer.Argument(..., help="the folder the bundle was exported from"),  # noqa: B008
                        bundle_id: str = typer.Argument(..., help="the bundle's id"),
                        water_mu: Path = typer.Option(None, help="water_mu_<T>K.json from water-mu-import, for "  # noqa: B008
                                                                 "humidities")):
    """A returned water-uptake bundle: the uptake (molecules, wt %, mmol/g) and swelling of every run, their mean
    over the hosts at each fugacity and, with --water-mu, the humidities and the uptake at 30, 60 and 90 %.
    Writes uptake_results.json and the isotherm figure (PNG, SVG) in the bundle."""
    from molforge.core.sorption import uptake as up
    src = Path(folder) / "results" / bundle_id
    if not (src / "runs").is_dir() and (src / bundle_id / "runs").is_dir():
        src = src / bundle_id
    try:
        r = up.analyse(src, water_mu)
    except (ValueError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    hum = "f_sat_bar" in r
    typer.echo(f"water uptake at {r['T']:g} K ({len(r['points'])} run(s), {len(r['failed'])} failed)")
    for name, why in r["failed"].items():
        typer.echo(f"  failed {name}: {why}")
    typer.echo("  f (mbar)" + ("   RH (%)" if hum else "") + "   N_water        wt %            swelling % (fit)"
               "   vs dry run      hosts")
    for row in r["summary"]:
        sf = (f"{row['swelling_fit_percent']:6.2f} +- {row['swelling_fit_percent_se']:.2f}"
              if "swelling_fit_percent" in row else "      -       ")
        sw = (f"{row['swelling_percent']:6.2f} +- {row['swelling_percent_se']:.2f}"
              if "swelling_percent" in row else "      -       ")
        sw += "*" if row.get("dry_reference_drifting") else " "
        rh = f"   {100 * row['humidity']:5.1f}" if hum else ""
        flag = f"  not equilibrated: {', '.join(row['not_equilibrated'])}" if row["not_equilibrated"] else ""
        flag += "  ABOVE TIP3P SATURATION" if row.get("supersaturated") else ""
        typer.echo(f"  {1000 * row['fugacity_bar']:8.2f}{rh}   {row['N_water']:6.2f} +- {row['N_water_se']:.2f}   "
                   f"{row['wt_percent']:6.3f} +- {row['wt_percent_se']:.3f}   {sf}     {sw}   {row['hosts']}{flag}")
    for h, f in r.get("host_fits", {}).items():
        typer.echo(f"  {h}: V0 {f['V0_A3']:.0f} +- {f['V0_se_A3']:.0f} A3, water adds {f['v_water_A3']:.1f} +- "
                   f"{f['v_water_se_A3']:.1f} A3 per molecule ({f['v_water_cm3_mol']:.1f} +- "
                   f"{f['v_water_se_cm3_mol']:.1f} cm3/mol), fit over {f['runs']} runs")
    if any(row.get("dry_reference_drifting") for row in r["summary"]):
        typer.echo("  * a host's dry NPT volume (the 'vs dry run' reference) was still drifting; use the fit")
    if any(row.get("supersaturated") for row in r["summary"]):
        typer.echo("  fugacities above TIP3P's own saturation are not humidities and are left out of the "
                   "interpolation")
    for h, v in r.get("at_humidity", {}).items():
        typer.echo(f"  at {100 * float(h):.0f} % RH: " + (f"{v['wt_percent']:.3f} +- {v['wt_percent_se']:.3f} wt %"
                                                         if "error" not in v else v["error"]))
    for q in up.plot(r, src / "uptake_isotherm"):
        typer.echo(str(q))
    typer.echo(str(src / "uptake_results.json"))


@app.command("gas-transport")
def gas_transport(folder: Path = typer.Argument(..., help="a folder for the runs and the bundle"),  # noqa: B008
                  data: list[Path] = typer.Option(..., help="an equilibrated polymer box's data file (repeat: one "  # noqa: B008
                                                            "per replica)"),
                  params: list[Path] = typer.Option(..., help="its parameter include, in the same order"),  # noqa: B008
                  protocol: list[Path] = typer.Option(..., help="the LAMMPS input that ran it (its style lines), in "  # noqa: B008
                                                                "the same order"),
                  gases: str = typer.Option("co2,ch4,n2,o2", help="the gases (TraPPE, ADR-0039 library)"),
                  molecules: int = typer.Option(10, help="molecules of each gas in the box (10: the MSD of 5 is too noisy for the regime check)"),
                  temperature: float = typer.Option(298.0, "--T", help="temperature (K)"),
                  production_ps: float = typer.Option(20000.0, help="NVT production (ps), from a pilot"),
                  shake_h: bool = typer.Option(False, "--shake-h", help="SHAKE on the polymer's bonds to hydrogen "
                                                                     "and 2 fs steps (half the MD cost; the speed "
                                                                     "given is per step)"),
                  host_ps: float = typer.Option(1000.0, help="NVT of the polymer alone before the gases go in "
                                                            "(ps): its frames are Widom's"),
                  npt_ps: float = typer.Option(0.0, help="NPT of the polymer alone at --T and 1 atm first, the box "
                                                        "then set to its mean volume (ps); needed when --T is not "
                                                        "the temperature the box was equilibrated at"),
                  frame_every_ps: float = typer.Option(50.0, help="polymer frames for Widom, every (ps)"),
                  widom: str = typer.Option("local", help="where Widom runs: 'local' (MolForge's own, on the "
                                                          "returned frames at import; no cluster time) or "
                                                          "'cluster' (LAMMPS fix widom in the job)"),
                  insertions: int = typer.Option(1000, help="LAMMPS Widom insertions per frame (--widom cluster)"),
                  ms_per_step: float = typer.Option(..., help="the MD's speed on --cores cores of the cluster "
                                                              "(ms/step)"),
                  ms_per_insertion: float = typer.Option(0.0, help="one LAMMPS Widom insertion's cost on one core "
                                                                   "(ms; needed with --widom cluster)"),
                  timing: str = typer.Option("as given", help="where the speeds came from (shown in the README)"),
                  cores: int = typer.Option(8, help="cores per replica (1, 2, 4 or 8)"),
                  cluster: str = typer.Option(..., callback=_known_cluster, help="the cluster profile"),
                  account: str = typer.Option(..., help="the allocation the bundle charges"),
                  partition: str = typer.Option("single", help="the partition")):
    """Gas solubility, diffusion and permeability in a polymer (ADR-0047): per replica box, rigid TraPPE gas
    molecules at low loading run NVT (D from their MSD, only in the checked diffusive regime); each gas is
    inserted by Widom into frames of the polymer alone, saved before the gases go in (S, Henry's law). One job per replica; import with
    gas-transport-import."""
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.sorption import bundle as sb
    from molforge.core.sorption import polymer_gas as pg
    from molforge.core.sorption.sorbates import SorbateError, sorbate
    if not (len(data) == len(params) == len(protocol)):
        typer.echo("error: give one --params and one --protocol for every --data")
        raise typer.Exit(2)
    if widom not in pg.WIDOM_ROUTES:
        typer.echo(f"error: --widom is one of {', '.join(pg.WIDOM_ROUTES)}")
        raise typer.Exit(2)
    if widom == "cluster" and ms_per_insertion <= 0:
        typer.echo("error: --widom cluster needs --ms-per-insertion")
        raise typer.Exit(2)
    on_cluster = widom == "cluster"
    try:
        gs = [sorbate(k.strip()) for k in gases.split(",") if k.strip()]
    except SorbateError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    cfg = pg.GasMDSettings(T=temperature, production_ps=production_ps, frame_every_ps=frame_every_ps, host_ps=host_ps,
                           host_npt_ps=npt_ps,
                           molecules={g.key: molecules for g in gs}, shake_h=shake_h,
                           timestep=2.0 if shake_h else 1.0)
    wcfg = pg.WidomSettings(T=temperature, insertions=insertions)
    root = Path(folder)
    runs = []
    chunks = max(1, cores // len(gs))              # Widom: every core busy once the MD has ended
    try:
        for i, (d, p_, pr) in enumerate(zip(data, params, protocol)):
            run = root / f"gas_{temperature:g}K" / "runs" / f"replica_{i + 1}"
            pg.prepare_md(run, d, p_, pr, gs, 83100 + 100 * i, cfg, host=Path(d).stem, replica=i + 1)
            pg.add_widom(run, gs, 91000 + 100 * i, wcfg, chunks=chunks)
            runs.append(run)
    except (pg.PolymerGasError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    hours = pg.hours_per_run(ms_per_step, ms_per_insertion if on_cluster else 0.0, cfg, wcfg, len(gs), chunks)
    frames = len(pg.md_frame_steps(cfg))
    if frames < 2 * pg.SOLUBILITY_BLOCKS:
        typer.echo(f"error: {frames} polymer frames for Widom; S needs at least {2 * pg.SOLUBILITY_BLOCKS} "
                   f"(--frame-every-ps at most {cfg.host_ps / (2 * pg.SOLUBILITY_BLOCKS - 1):g})")
        raise typer.Exit(2)
    typer.echo(f"{len(runs)} replica(s) x {len(gs)} gas(es): "
               + (f"{cfg.host_npt_ps:g} ps NPT at {temperature:g} K, " if cfg.host_npt_ps else "")
               + f"{cfg.host_ps:g} ps NVT of the polymer alone ({frames} "
               f"frames), {cfg.production_ps:g} ps NVT with the gases; Widom "
               + (f"{frames} frames x {insertions} insertions in the job" if on_cluster
                  else f"on the {frames} frames at import (MolForge's own, {pg.LOCAL_INSERTIONS:,} per frame)")
               + f" -> {hours:.2f} h per replica on {cores} cores")
    try:
        b = sb.export(root, runs, ClusterProfile.load(cluster), account, hours,
                      f"gas transport at {temperature:g} K ({', '.join(g.key for g in gs)}; {len(runs)} replica(s))",
                      partition, margin=1.3, timing=f"{ms_per_step:g} ms/step"
                      + (f", {ms_per_insertion:g} ms/insertion" if on_cluster else "") + f" {timing}",
                      importer="gas-transport-import", kind="gas", cores_per_run=cores,
                      run_command=pg.run_command([g.key for g in gs], chunks, widom=on_cluster))
    except sb.SorptionBundleError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    typer.echo(f"bundle {b['id']}: {len(b['jobs'])} job(s), at most {b['su']:.1f} SU on {account}\n"
               f"{b['folder'] / 'README.txt'}")


@app.command("gas-transport-import")
def gas_transport_import(folder: Path = typer.Argument(..., help="the folder the bundle was exported from"),  # noqa: B008
                         bundle_id: str = typer.Argument(..., help="the bundle's id"),
                         widom: str = typer.Option("local", help="S from MolForge's own Widom on the returned "
                                                                 "frames ('local', computed here if missing) or "
                                                                 "from the job's LAMMPS fix widom ('cluster')"),
                         insertions: int = typer.Option(1_000_000, help="local Widom insertions per frame")):
    """A returned gas-transport bundle (ADR-0047): per gas S (cm³(STP) cm⁻³ bar⁻¹), D (cm²/s, or why it is not
    determined), P (Barrer) and the selectivities, mean ± SE over the replicas. Writes gas_transport_results.json."""
    from molforge.core.sorption import polymer_gas as pg
    src = Path(folder) / "results" / bundle_id
    try:
        r = pg.analyse(src, widom=widom, insertions=insertions,
                       progress=lambda g, s, x: typer.echo(f"  Widom {g} frame {s}: B {x['B']:.4g}"))
    except (ValueError, OSError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None

    def f(v, se, fmt):
        return "-" if v is None else (format(v, fmt) + ("" if se is None else " +- " + format(se, fmt)))
    typer.echo(f"gas transport at {r['T']:g} K ({len(r['runs'])} replica(s), {len(r['failed'])} failed; "
               f"gas-polymer mixing {r['mixing']}; Widom {r['widom']})")
    for name, why in r["failed"].items():
        typer.echo(f"  failed {name}: {why}")
    typer.echo("  gas    S (cm3STP/cm3/bar)   D (cm2/s)                P (Barrer)        D determined")
    for g, row in r["gases"].items():
        typer.echo(f"  {g:5s}  {f(row['S'], row['S_se'], '.3g'):20s} {f(row['D_cm2_s'], row['D_se'], '.3g'):24s} "
                   f"{f(row['P_barrer'], row['P_se'], '.3g'):17s} {row['D_determined']}")
        for why in row["why_not"]:
            typer.echo(f"         D not determined: {why}")
        for why in row.get("S_why_not", []):
            typer.echo(f"         S not determined: {why}")
    for k, v in r["selectivity"].items():
        typer.echo(f"  selectivity {k}: {v['value']:.3g} +- {v['se']:.2g}")
    typer.echo(str(src / "gas_transport_results.json"))


@app.command("gas-transport-arrhenius")
def gas_transport_arrhenius(results: list[Path] = typer.Argument(..., help="imported gas-transport result folders "  # noqa: B008
                                                                    "(<folder>/results/<bundle id>), one per temperature"),
                            at: float = typer.Option(298.0, "--at", help="the temperature to extrapolate D to (K)"),
                            s_from: Path = typer.Option(None, help="an imported result folder at --at whose S gives "  # noqa: B008
                                                                   "P = S x D (its Widom solubility)")):
    """D of each gas at --at from runs at higher temperatures, by an Arrhenius fit of ln D against 1/T (ADR-0047),
    for a polymer that is not diffusive within a run at the target temperature. Each D carries the SE of its
    molecules' own D's; the result is labelled as extrapolated. Writes arrhenius_results.json."""
    from molforge.core.sorption import polymer_gas as pg
    loaded = []
    for r in results:
        f = Path(r) / "gas_transport_results.json"
        if not f.exists():
            typer.echo(f"error: {r}: import it first (molforge gas-transport-import)")
            raise typer.Exit(2)
        loaded.append(json.loads(f.read_text(encoding="utf-8")))
    S = None
    if s_from:
        f = Path(s_from) / "gas_transport_results.json"
        if not f.exists():
            typer.echo(f"error: {s_from}: import it first (molforge gas-transport-import)")
            raise typer.Exit(2)
        S = json.loads(f.read_text(encoding="utf-8"))
        if abs(S["T"] - at) > 0.5:
            typer.echo(f"error: --s-from is at {S['T']:g} K, not {at:g} K")
            raise typer.Exit(2)
    gases = sorted({g for r in loaded for run in r["runs"] for g in run["diffusion"]})
    out = {"T0": at, "sources": [str(r) for r in results], "s_from": str(s_from) if s_from else None, "gases": {}}
    temps = ", ".join(format(r["T"], "g") for r in loaded)
    typer.echo(f"D at {at:g} K by Arrhenius from {temps} K")
    for g in gases:
        pts, why = [], []
        for r in loaded:
            runs = [run["diffusion"].get(g) for run in r["runs"] if g in run["diffusion"]]
            ok = [d for d in runs if d and d.get("D_cm2_s")]
            if len(ok) != len(runs) or not ok:
                why.append(f"{r['T']:g} K: D not determined")
                continue
            if len(ok) == 1:
                pts.append((r["T"], ok[0]["D_cm2_s"], ok[0].get("D_se_molecules")))
            else:
                v = [d["D_cm2_s"] for d in ok]
                import numpy as np
                pts.append((r["T"], float(np.mean(v)), float(np.std(v, ddof=1) / np.sqrt(len(v)))))
        try:
            fit = pg.arrhenius(pts, at)
        except pg.PolymerGasError as e:
            out["gases"][g] = {"error": str(e), "why_not": why}
            typer.echo(f"  {g:5s} not determined: {e}" + (f" ({'; '.join(why)})" if why else ""))
            continue
        row = {**fit, "why_not": why}
        if S and g in S["gases"] and S["gases"][g].get("S") is not None:
            sg = S["gases"][g]
            row.update(S=sg["S"], S_se=sg.get("S_se"),
                       **pg.permeability(sg["S"], sg.get("S_se") or 0.0, fit["D_cm2_s"], fit["D_se"]))
        out["gases"][g] = row
        se = f" +- {fit['D_se']:.2g}" if fit["D_se"] is not None else ""
        P = f", P {row['P_barrer']:.3g} +- {row['P_se']:.2g} Barrer" if row.get("P_barrer") else ""
        typer.echo(f"  {g:5s} D {fit['D_cm2_s']:.3g}{se} cm2/s, Ea {fit['Ea_kJ_mol']:.1f} kJ/mol{P}  [{fit['label']}]")
    dst = Path(s_from or results[0]) / "arrhenius_results.json"
    dst.write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    typer.echo(str(dst))


@app.command("water-uptake-continue")
def water_uptake_continue(folder: Path = typer.Argument(..., help="the folder the bundle was exported from"),  # noqa: B008
                          bundle_id: str = typer.Argument(..., help="the returned, imported bundle to carry on"),
                          runs: str = typer.Option("unequilibrated", help="which runs: 'unequilibrated' (every host "
                                                                         "at a fugacity where one drifts), 'all', "
                                                                         "or names network_1_f70mbar,..."),
                          production_ps: float = typer.Option(4000.0, help="further hybrid GCMC/MD per run (ps)"),
                          cluster: str = typer.Option(..., callback=_known_cluster, help="the cluster profile"),
                          account: str = typer.Option(..., help="the allocation the bundle charges"),
                          partition: str = typer.Option("single", help="the partition")):
    """Carry returned water-uptake runs on (ADR-0039 §6): each starts from its final configuration (waters,
    anchor and velocities), with no second dry NPT and a new seed; its dry volume and earlier samples come along,
    so the swelling keeps its reference and the production start is found over the whole history. The wall time
    comes from the runs' own cluster logs. Import the new bundle with water-uptake-import."""
    import re

    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.sorption import bundle as sb
    from molforge.core.sorption import uptake as up
    from molforge.core.sorption import workflow as sw
    src = Path(folder) / "results" / bundle_id
    res_file = src / "uptake_results.json"
    if not res_file.exists():
        typer.echo(f"error: import the bundle first (molforge water-uptake-import {folder} {bundle_id})")
        raise typer.Exit(2)
    res = json.loads(res_file.read_text(encoding="utf-8"))
    pts = {p["run"]: p for p in res["points"]}
    if runs == "all":
        names = sorted(pts)
    elif runs == "unequilibrated":
        bad = {p["fugacity_bar"] for p in pts.values() if not p["drift"]["equilibrated"]}
        names = sorted(n for n, p in pts.items() if p["fugacity_bar"] in bad)
    else:
        names = [n.strip() for n in runs.split(",") if n.strip()]
    names = [n for n in names if re.fullmatch(r"[\w.-]+", n)]
    if not names:
        typer.echo("nothing to continue: every run passed the drift check")
        raise typer.Exit(0)
    label = f"{bundle_id}-cont"
    dst = Path(folder) / "continued" / label / "runs"
    hours = 0.0
    try:
        for k, n in enumerate(names):
            meta = up.continue_run(src / "runs" / n, dst / n, production_ps, 9100 + k)
            sps = sw.cluster_seconds_per_step(src / "runs" / n)
            if sps:
                hours = max(hours, sps * meta["steps"] / 3600.0)
    except (up.UptakeError, OSError, ValueError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    if not hours:
        typer.echo("error: the returned runs' logs give no timing")
        raise typer.Exit(2)
    b = sb.export(Path(folder), [dst / n for n in names], ClusterProfile.load(cluster), account, hours,
                  f"water uptake continued: {label} ({len(names)} run(s), +{production_ps:g} ps)", partition,
                  margin=1.3, timing="the returned runs' own cluster timing", importer="water-uptake-import")
    typer.echo(f"{len(names)} run(s) continued for {production_ps:g} ps (slowest {hours:.2f} h on the cluster)\n"
               f"bundle {b['id']}: {len(b['jobs'])} job(s), at most {b['su']:.1f} SU on {account}\n"
               f"{b['folder'] / 'README.txt'}")


@app.command("sorption-sitemap")
def sorption_sitemap(folder: Path = typer.Argument(..., help="a sorption folder: a returned bundle or a local "  # noqa: B008
                                                             "isotherm folder"),
                     pressure: list[float] = typer.Option(None, help="the pressure(s) in bar; default every one"),  # noqa: B008
                     spacing: float = typer.Option(0.4, help="grid spacing (Å)"),
                     sigma: float = typer.Option(0.6, help="Gaussian smoothing (Å)"),
                     out: Path = typer.Option(None, help="where the files go (default <folder>/sitemap)")):  # noqa: B008
    """Where the sorbate sits (ADR-0039 §7): the density of the molecules' centres folded into one unit cell and
    copied by the crystal's symmetry, its densest sites, a cube file and projections along a, b and c. Runs save
    200 frames each; runs from older versions give their final and last checkpoint configurations."""
    from molforge.core.sorption import sitemap as smod
    try:
        recs = smod.make_maps(folder, pressure or None, out, spacing=spacing, sigma=sigma)
    except smod.SiteMapError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    for r in recs:
        for line in smod.report(r["map"], r["P_bar"]):
            typer.echo(line)
        for f in r["files"]:
            typer.echo(f"  {f}")


@app.command("sorption-continue")
def sorption_continue(folder: Path = typer.Argument(..., help="the folder the bundle was exported from"),  # noqa: B008
                      bundle_id: str = typer.Argument(..., help="the returned bundle whose runs to carry on"),
                      runs: str = typer.Option("unequilibrated", help="which runs: 'unequilibrated' (the points "
                                                                     "whose replicas drift), 'all', or names "
                                                                     "p02_r1,p03_r2"),
                      steps: int = typer.Option(20000, help="further Monte Carlo steps per run"),
                      cluster: str = typer.Option(..., callback=_known_cluster, help="the cluster profile"),
                      account: str = typer.Option(..., help="the allocation the bundle charges"),
                      partition: str = typer.Option("single", help="the partition")):
    """Carry returned GCMC runs on (ADR-0039): each starts from its final configuration (final.data, else its last
    checkpoint), with a new seed; the earlier samples stay in front of the new ones, so the equilibration start is
    found over the whole history. The wall time comes from the runs' own cluster logs. Runs from older
    versions wrote no final configuration and cannot be continued."""
    import re

    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.sorption import bundle as sb
    from molforge.core.sorption import run as sr
    from molforge.core.sorption import workflow as sw
    src = Path(folder) / "results" / bundle_id
    res_file = src / "sorption_results.json"
    if not res_file.exists():
        typer.echo(f"error: import the bundle first (molforge sorption-import {folder} {bundle_id})")
        raise typer.Exit(2)
    done = json.loads(res_file.read_text(encoding="utf-8"))["runs"]
    if runs == "all":
        names = sorted(done)
    elif runs == "unequilibrated":
        bad = {r["P_bar"] for r in done.values() if "P_bar" in r and not r["drift"]["equilibrated"]}
        names = sorted(n for n, r in done.items() if r.get("P_bar") in bad)
    else:
        names = [n.strip() for n in runs.split(",") if n.strip()]
    names = [n for n in names if re.fullmatch(r"[\w.-]+", n)]
    if not names:
        typer.echo("nothing to continue: every point's replicas passed the drift check")
        raise typer.Exit(0)
    label = f"{bundle_id}-cont"
    try:
        new, hours = sw.plan_continuation([src / "runs" / n for n in names], Path(folder) / "sorption" / label,
                                          steps)
    except sr.SorptionRunError as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    if not hours:
        typer.echo("error: the returned runs' logs give no timing")
        raise typer.Exit(2)
    b = sb.export(Path(folder), new, ClusterProfile.load(cluster), account, hours, label, partition, margin=1.3,
                  timing="the returned runs' own cluster timing")
    typer.echo(f"{len(new)} run(s) continued for {steps} steps (slowest {hours:.2f} h on the cluster)\n"
               f"bundle {b['id']}: {len(b['jobs'])} job(s), at most {b['su']:.1f} SU on {account}\n"
               f"{b['folder'] / 'README.txt'}")


@app.command()
def henry(folder: Path = typer.Argument(..., help="a folder for the run"),  # noqa: B008
          framework: Path = typer.Option(..., help="the host crystal"),  # noqa: B008
          model: str = typer.Option(..., help="the framework model file"),
          sorbate: str = typer.Option(..., help="ch4, co2, n2, or he for the helium void fraction"),
          temperature: float = typer.Option(300.0, "--T", help="K"),
          insertions: int = typer.Option(2000, help="Widom insertions per step"),
          steps: int = typer.Option(200, help="steps (the host never changes; each averages its insertions)"),
          repeats: str = typer.Option("auto", help="supercell repeats a,b,c")):
    """Widom insertion into the empty host (ADR-0039): the Henry constant and ⟨exp(-βΔU)⟩, or, for helium, the void
    fraction and pore volume (Myers and Monson 2002)."""
    from molforge.core.sorption import framework as fw
    from molforge.core.sorption import run as sr
    from molforge.core.sorption import workflow as sw
    from molforge.core.sorption.sorbates import SorbateError
    from molforge.core.sorption.sorbates import sorbate as get_sorbate
    try:
        mdl = sw.model_from(model)
        sb_ = get_sorbate(sorbate)
        host = sw.host_from(framework, mdl, None if repeats == "auto" else tuple(int(x) for x in repeats.split(",")))
    except (ValueError, fw.FrameworkError, SorbateError) as e:
        typer.echo(f"error: {e}")
        raise typer.Exit(2) from None
    d = Path(folder) / "sorption" / f"widom_{sb_.key}_{framework.stem}_{temperature:g}K"
    if sb_.key == "he":
        try:
            r = sr.void_fraction(host, sb_, d, temperature, insertions=insertions, steps=steps)
        except fw.FrameworkError as e:
            typer.echo(f"error: {e}")
            raise typer.Exit(2) from None
        typer.echo(f"void fraction {r['void_fraction']:.4f} ± {r['void_fraction_se']:.4f}; pore volume "
                   f"{r['pore_volume_A3']:.1f} Å³ per cell ({r['pore_volume_cm3_g']:.4f} cm³/g)"
                   f"{'' if r['helium_checked'] else '  [helium model not yet checked against its source]'}")
    else:
        r = sr.henry(host, sb_, temperature, d, insertions=insertions, steps=steps)
        typer.echo(f"K_H {r['K_H_mol_kg_bar']:.4g} ± {r['K_H_mol_kg_bar_se']:.2g} mol/(kg·bar); "
                   f"<exp(-bdU)> {r['boltzmann']:.4g}; mu_ex {r['mu_ex_kcal']:.3f} kcal/mol")
    typer.echo(str(d / "result.json"))



def main():
    from .core import diagnostics
    diagnostics.setup("cli")             # the log and crash files in ~/.molforge/logs (what `molforge report` packs)
    import os

    from .core import tools
    tools.full_speed(os.getpid())        # a command run without a window (a script, a scheduled task) isn't throttled
    try:
        app()
    except FileNotFoundError as e:
        # a program MolForge needs is missing (tools.*_cmd say which, and how to install it), or a file is: the message,
        # not a traceback (2026-11-28: a clean install printed Python's traceback when Open Babel was missing)
        typer.echo(f"Error: {_os_error_text(e)}", err=True)
        raise SystemExit(3) from None
    except OSError as e:                         # a folder where a file belongs, a full disk, a file open elsewhere
        import logging
        logging.getLogger("molforge.cli").error("refused: %s", e, exc_info=True)
        typer.echo(f"Error: {_os_error_text(e)}", err=True)
        raise SystemExit(3) from None
    except Exception as e:
        # MolForge's own errors say what to change (QMJobError "name the allocation…", FineTuneError, ChargeError…):
        # the message and exit code 2, the traceback only in the log. Anything else is a bug: its traceback stays.
        # (2026-11-28: `qm export --cluster` without --account printed a traceback.)
        if not type(e).__module__.startswith("molforge."):
            raise
        import logging
        logging.getLogger("molforge.cli").error("refused: %s", e, exc_info=True)
        typer.echo(f"Error: {e}", err=True)
        raise SystemExit(2) from None



# --------------------------------------------------------------------------- property modules (ADR-0028)
property_app = typer.Typer(help="Property modules: list them, analyse a group or a folder again, the feasibility "
                                "check before an export", no_args_is_help=True)
app.add_typer(property_app, name="property")


def _key_values(items: list[str]) -> dict:
    out = {}
    for it in items:
        if "=" not in it:
            typer.echo(f"--set takes key=value, not {it!r}")
            raise typer.Exit(2)
        k, v = it.split("=", 1)
        try:
            out[k.strip()] = json.loads(v)
        except json.JSONDecodeError:
            out[k.strip()] = v
    return out


@property_app.command("list")
def property_list():
    """Every property module: its protocol, its analysis settings with their defaults, the files each job needs."""
    from molforge.core import properties as props
    for pid, cls in props.PROPERTIES.items():
        m = cls()
        typer.echo(f"{pid}  {m.name}  (v{m.version}; property {m.property})")
        for k, (d, u, h) in m.analysis_schema.items():
            typer.echo(f"    analysis {k} = {d!r}{(' ' + u) if u else ''}: {h}")
        run = m.protocol().values() if m.protocol is not None else {}   # sorption: folders, no protocol
        for job in [m.default_job()]:
            for n in m.needs(run, job):
                typer.echo(f"    needs ({job}) {n.pattern}: {n.holds}" + (" (optional)" if n.optional else "")
                           + (f", written with {n.setting}" if n.setting else ""))


@property_app.command("analyse")
def property_analyse(directory: Path, target: str = typer.Argument(..., help="a replica group of the project, or a "
                                                                             "run folder"),
                     module: str = typer.Option(None, help="for a run folder: the module (molforge property list)"),
                     set_: list[str] = typer.Option([], "--set", help="an analysis setting, key=value (repeat it)"),  # noqa: B008
                     version: int = typer.Option(None, help="show this version of a group's result (0: the "
                                                            "import-time result) instead of re-analysing"),
                     export: Path = typer.Option(None, help="also write the result shown (JSON, CSV, "  # noqa: B008
                                                            "citations.bib) into this folder")):
    """A group again with other analysis settings (a new version beside the import-time result, no simulation), or
    a module on any run folder that has the files it needs. Every report says which version it shows and why."""
    from molforge.core import properties as props
    from molforge.core.project import Project
    from molforge.core.properties import reanalyse as ra
    proj = Project.open(Path(directory))
    given = _key_values(set_)
    if proj.group(target) is not None:
        shown = version or 0
        empty = ra._empty(ra._summary(proj, target))
        why = None
        if version is None and not given and empty:      # its summary failed at import
            have = ra.versions(proj, target)
            if have:                                     # show the newest re-analysis, not the empty result
                shown = max(v["version"] for v in have)
                why = "the import-time result is empty (its summary failed at import); the newest re-analysis"
            else:                                        # make one with the module's defaults
                out = ra.reanalyse(proj, target, {})
                shown = out["version"]
                why = ("the import-time result is empty (its summary failed at import); made with the module's "
                       "defaults")
                typer.echo(f"the group had no result (its summary failed at import); saved re-analysis {shown} "
                           f"with the module's defaults: {out['file'].relative_to(proj.root).as_posix()}")
        elif given and version is None:
            out = ra.reanalyse(proj, target, given)
            shown = out["version"]
            typer.echo(f"saved re-analysis {shown}: {out['file'].relative_to(proj.root).as_posix()}")
        rv = ra.report_versions(proj, target, shown, why=why)
        for ln in rv["lines"] + [""] + rv["report"]:
            typer.echo(ln)
        if export:
            for k, f in ra.export_result(proj, target, export, shown).items():
                typer.echo(f"wrote {k}: {f}")
        return
    folder = Path(target)
    if not folder.is_dir():
        typer.echo(f"{target}: neither a replica group of {directory} nor a folder")
        raise typer.Exit(2)
    if not module:
        typer.echo("a run folder needs --module (molforge property list)")
        raise typer.Exit(2)
    try:
        res = ra.analyse_folder(module, folder, analysis=given or None)
    except props.NeedsMissing as e:
        typer.echo(str(e))
        raise typer.Exit(3) from e
    m = props.module(module)
    if hasattr(m, "run_report"):                      # a module with its own report (sorption: the isotherm table)
        for ln in m.run_report(res):
            typer.echo(ln)
        return
    typer.echo(json.dumps({k: v for k, v in res.items() if not isinstance(v, (list, dict))}, indent=1, default=str))


@property_app.command("check")
def property_check(directory: Path, protocol: str = typer.Argument(..., help="the property protocol (molforge "
                                                                             "property list)"),
                   replicas: int = typer.Option(0, help="replicas of the export (0 = the protocol's default: 3, "
                                                        "viscosity 30)"),
                   set_: list[str] = typer.Option([], "--set", help="a protocol setting, key=value (repeat it)"),  # noqa: B008
                   pilot: bool = typer.Option(False, help="run the noise pilot here first when the system has none"),
                   skip_pilot: str = typer.Option(None, help="record the noise pilot as skipped, with this reason"),
                   density_protocol: str = typer.Option(None, "--protocol", help="the density protocol file whose "
                                                                                 "system is checked (default: the "
                                                                                 "only one)")):
    """The feasibility check alone (ADR-0028 §4): the expected signal against its SE for this box, the protocol's
    run lengths and the replica count. Exit code 4 when it is not resolvable at this size."""
    from molforge.core.project import Project
    from molforge.core.properties import PROPERTIES
    from molforge.core.protocol import export as ex
    from molforge.core.protocol.properties import PROTOCOLS
    from molforge.core.protocol.script import Protocol
    if protocol not in PROPERTIES or protocol not in PROTOCOLS:
        typer.echo(f"no property protocol {protocol!r}: {', '.join(p for p in PROPERTIES if p in PROTOCOLS)}")
        raise typer.Exit(2)
    proj = Project.open(Path(directory))
    files, pf = _protocol_files(proj, density_protocol)
    st = Protocol.from_script(pf.read_text(encoding="utf-8"), _protocol_ctx(proj)).settings
    proto = PROTOCOLS[protocol]()
    replicas = replicas or proto.default_replicas
    values = proto.values(**_key_values(set_))
    first = {st.data_file: files.data, st.params_file: files.params}
    f = ex.feasibility_for(proj, proto, values, st, first, replicas, skip_noise_pilot=skip_pilot, run_pilot=pilot,
                           ctx=_protocol_ctx(proj),
                           log=_log)
    typer.echo(f"{proto.name}: {f['atoms']} atoms, {replicas} replicas; noise pilot {f['pilot']}")
    for q in f["quantities"]:
        typer.echo(f"- {q['text']}")
    typer.echo(f"verdict: {f['level']}" + (" (not resolvable: an export asks you to confirm)"
                                           if f["level"] == "confirm" else ""))
    if f["level"] == "confirm":
        raise typer.Exit(4)


def _property_inputs(directory: Path, protocol: str, replicas: int, set_: list[str], density_protocol: str | None,
                     tg: float | None = None, tg_source: str | None = None):
    """What the Protocol page's property panel holds for ``protocol`` on this project: the protocol and its values, the
    density protocol's settings and context, each replica's input files (its own network for a crosslinked system,
    with the exchange templates when a job runs exchange) and the job scripts edited on the page. The values carry the
    system's Tg (``tg`` with its source, else the project's newest Tg scan or reference) before any script is written,
    as the window fills it in: the thermal expansion's temperatures are relative to it."""
    from molforge.core import workflow as wf
    from molforge.core.io.cjson import read_cjson
    from molforge.core.project import Project
    from molforge.core.properties import PROPERTIES
    from molforge.core.protocol import export as ex
    from molforge.core.protocol import networks as nets
    from molforge.core.protocol.properties import PROTOCOLS
    from molforge.core.protocol.script import Protocol
    if protocol not in PROPERTIES or protocol not in PROTOCOLS:
        typer.echo(f"no property protocol {protocol!r}: {', '.join(p for p in PROPERTIES if p in PROTOCOLS)}")
        raise typer.Exit(2)
    proj = Project.open(Path(directory))
    files, pf = _protocol_files(proj, density_protocol)
    base = Protocol.from_script(pf.read_text(encoding="utf-8"), _protocol_ctx(proj))
    st, ctx = base.settings, {k: v for k, v in base.ctx.items() if k != "exchange"}
    proto = PROTOCOLS[protocol]()
    n = replicas or proto.default_replicas
    values = ex.with_tg(proto, proto.values(**_key_values(set_)), _tg_arg(proj, tg, tg_source))
    from molforge.core.protocol import preflight as _pf
    values = ex.with_yield(proto, values, _pf.yield_source(proj))
    if proto.id == "weld" and "weld" not in ctx:
        typer.echo("the Welding protocol runs on a weld stack: build one first (Build › Crosslinked Network, Form: Weld "
                   "stack, or molforge crosslink --weld)")
        raise typer.Exit(2)
    bp = proj.path("system", "system.cjson")
    box = read_cjson(bp) if bp.exists() else None
    spec = wf.network_spec(proj)
    xfiles: dict[str, Path] = {}
    if proto.uses_exchange(values):
        if spec is None:
            typer.echo("this job runs exchange, but the system is not a network built here from a recipe, so there are "
                       "no exchange reactions" + (": add --set exchange=0 for the exchange-off job only"
                                                  if "exchange" in proto.schema else ""))
            raise typer.Exit(2)
        ctx["exchange"], xfiles = nets.exchange_context(proj, spec, box, proj.path("protocol", "property", proto.id,
                                                                                    "exchange"), log=_log)
    current = {st.data_file: files.data, st.params_file: files.params, **nets.current_weld_files(box, files.data)}
    if spec is None:                 # no network: a replica's own state (adopt-final --replica k) where one is stored
        reps = nets.replica_starts(proj, n, st.data_file, st.params_file, current)
        if any(r["k"] > 1 and r["source"] != "the project's box" for r in reps):
            for r in reps:
                _log(f"replica {r['k']} starts from {r['source']}")
    else:
        reps = nets.replicas(proj, n, st.data_file, st.params_file, current)
    missing = [r["k"] for r in reps if not r["files"]]
    if missing:
        typer.echo(f"replica network(s) {missing} are not built yet: each replica of a crosslinked system needs its own "
                   "network. Build them on the Protocol page (Replica networks: Build Here or Export Cure Bundles), "
                   "or use fewer --replicas")
        raise typer.Exit(2)
    rep_files = [{**r["files"], **xfiles} for r in reps]
    edited = {}
    try:
        gen = {j.name: j.script() for j in ex.replica_jobs(proto, st, ctx, values, int(values["seed"]))}
    except (KeyError, ValueError) as e:
        typer.echo(e.args[0] if e.args else str(e))
        raise typer.Exit(3) from None
    for job, text in gen.items():
        f = proj.path("protocol", "property", proto.id, f"in.{job}")
        if f.exists() and f.read_text(encoding="utf-8") != text:
            edited[job] = f.read_text(encoding="utf-8")
            typer.echo(f"job {job}: the script edited on the Protocol page is used (protocol/property/{proto.id}/"
                       f"in.{job})")
    return proj, proto, values, st, ctx, rep_files, edited


def _tg_arg(proj, tg: float | None, tg_source: str | None):
    from molforge.core.protocol import preflight as pf
    if tg is not None:
        if not (tg_source or "").strip():
            typer.echo("--tg needs --tg-source: where the value comes from (a paper, a DSC measurement, a run)")
            raise typer.Exit(2)
        return float(tg), tg_source.strip()
    return pf.tg_source(proj)


def _refused(e) -> None:
    from molforge.core.protocol import export as ex
    typer.echo(str(e))
    if isinstance(e, ex.BelowTg):
        typer.echo("add --confirm-below-tg to go ahead anyway")
    elif isinstance(e, ex.Unresolvable):
        typer.echo("add --confirm-unresolvable to go ahead anyway")
    raise typer.Exit(4 if isinstance(e, (ex.BelowTg, ex.Unresolvable)) else 3)


_P_REPLICAS = "replicas (0 = the protocol's default: 3, viscosity 30)"
_P_SET = "a protocol setting, key=value (repeat it; molforge property list shows them)"
_P_SKIP = "skip the smoke test, with your reason (recorded in the run record and each README)"
_P_TG = "the system's Tg in K, for the temperature gate (default: the project's newest Tg scan, else its reference)"


@property_app.command("smoke")
def property_smoke(directory: Path, protocol: str = typer.Argument(..., help="the property protocol (molforge "
                                                                             "property list)"),
                   set_: list[str] = typer.Option([], "--set", help=_P_SET),  # noqa: B008
                   tg: float = typer.Option(None, help=_P_TG),
                   tg_source: str = typer.Option(None, help="where --tg comes from"),
                   threads: int = typer.Option(4, help="CPU threads LAMMPS uses"),
                   density_protocol: str = typer.Option(None, "--protocol", help="the density protocol file (default: "
                                                                                 "the only one)")):
    """The smoke test alone: every job of replica 1 with all lengths scaled down about 2000 times, here, in seconds
    to minutes (the window's Run Smoke Test)."""
    from molforge.core.protocol import export as ex
    from molforge.core.protocol.smoke import SmokeFailed
    proj, proto, values, st, ctx, rep_files, edited = _property_inputs(directory, protocol, 1, set_, density_protocol,
                                                                       tg, tg_source)
    jobs = ex.replica_jobs(proto, st, ctx, values, int(values["seed"]), edited)
    try:
        recs = ex.smoke_jobs(proj, proto, jobs, rep_files[0], threads, None, _log)
    except SmokeFailed as e:
        typer.echo(f"smoke test failed: {e}")
        raise typer.Exit(1) from None
    for r in recs:
        typer.echo(f"- {r.get('job')}: " + (f"passed ({r.get('wall_s', 0):.0f} s)" if r.get("passed")
                                             else f"FAILED: {r.get('error', '')}"))
    if not all(r.get("passed") for r in recs):
        raise typer.Exit(1)


@property_app.command("gas")
def property_gas(directory: Path, group: str = typer.Argument(..., help="the liquid validation (or CED) group"),
                 threads: int = typer.Option(1, help="CPU threads LAMMPS uses for each gas run")):
    """The gas phase of every completed replica of a liquid group, here, for ΔHvap: one molecule cut from the
    packed box (its types and charges), no periodic box, at the group's temperature. Each replica's log.gas goes into
    its own job folder, where the analysis looks first, then the group is re-analysed with the module's defaults.
    Finished gas runs are not repeated. The window's Run Gas Phase does the same for a liquid with a name."""
    import shutil

    from molforge.core.io.cjson import read_cjson
    from molforge.core.project import Project
    from molforge.core.properties import liquid
    from molforge.core.properties import reanalyse as ra
    proj = Project.open(directory)
    if proj.group(group) is None:
        typer.echo(f"the project has no replica group {group!r} (molforge jobs lists them)")
        raise typer.Exit(2)
    rows = ra._job_inputs(proj, group)
    if not rows:
        typer.echo(f"group {group} has no completed job")
        raise typer.Exit(2)
    bp = proj.path("system", "system.cjson")
    if not bp.exists():
        typer.echo("the project has no packed box (system/system.cjson): each gas phase is one of its molecules")
        raise typer.Exit(2)
    settings = rows[0][2].get("settings") or {}
    if not {"T", "liquid"} <= set(settings):
        typer.echo(f"group {group} is not a liquid group with a temperature and a liquid setting")
        raise typer.Exit(2)
    key = str(settings.get("liquid") or "").strip() or "liquid"
    try:
        mols = liquid.gas_molecules(read_cjson(bp), {**settings, "liquid": key})
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(2) from e
    root = liquid.gas_root(proj)
    reps = sorted(int(j.get("replica") or k + 1) for k, (j, _f, _r) in enumerate(rows))
    out = liquid.run_gas_here(mols, root, T=float(settings["T"]), replicas=max(reps), threads=threads, log=_log)
    for k, (j, folder, _rec) in enumerate(rows):
        rep = int(j.get("replica") or k + 1)
        src = liquid.gas_dir(root, key, rep) / "log.gas"
        if (key, rep) in out and src.is_file():
            shutil.copy2(src, Path(folder) / "log.gas")
    typer.echo(f"gas phase of {key}: {len(rows)} replica(s) at {float(settings['T']):g} K, in "
               f"{root.relative_to(proj.root).as_posix()}; each log.gas copied into its job's folder")
    res = ra.reanalyse(proj, group, {})
    rv = ra.report_versions(proj, group, res["version"],
                            why="made after the gas phase ran, with the module's defaults")
    typer.echo(f"saved re-analysis {res['version']}: {res['file'].relative_to(proj.root).as_posix()}")
    for ln in rv["lines"] + [""] + rv["report"]:
        typer.echo(ln)


@property_app.command("run")
def property_run(directory: Path, protocol: str = typer.Argument(..., help="the property protocol (molforge "
                                                                           "property list)"),
                 replicas: int = typer.Option(0, help=_P_REPLICAS),
                 set_: list[str] = typer.Option([], "--set", help=_P_SET),  # noqa: B008
                 skip_smoke: str = typer.Option(None, help=_P_SKIP),
                 tg: float = typer.Option(None, help=_P_TG),
                 tg_source: str = typer.Option(None, help="where --tg comes from"),
                 confirm_below_tg: bool = typer.Option(False, help="run a hold below Tg + 50 K anyway"),
                 accel: str = typer.Option("omp", help="gpu | omp | cpu"),
                 threads: int = typer.Option(4, help="CPU threads LAMMPS uses"),
                 density_protocol: str = typer.Option(None, "--protocol", help="the density protocol file (default: "
                                                                               "the only one)")):
    """Every job of every replica here, one after another, as one replica group analysed as Import Results analyses a
    cluster job (the window's Run Locally). The smoke test runs first unless --skip-smoke gives a reason."""
    from molforge.core.protocol import export as ex
    proj, proto, values, st, ctx, rep_files, edited = _property_inputs(directory, protocol, replicas, set_,
                                                                       density_protocol, tg, tg_source)
    try:
        out = ex.run_property_local(proj, proto, values, st, ctx, rep_files, tg=_tg_arg(proj, tg, tg_source),
                                    confirm_below_tg=confirm_below_tg, skip_smoke=skip_smoke, edited=edited,
                                    accel=accel, threads=threads, log=_log)
    except ex.ExportRefused as e:
        _refused(e)
    failed = [j for j in out["jobs"] if j["status"] != "completed"]
    typer.echo(f"ran {len(out['jobs'])} job(s), group {out['group']}" + (f"; {len(failed)} did not complete"
                                                                         if failed else ""))
    if (out.get("summary") or {}).get("text"):
        typer.echo(out["summary"]["text"])
    if failed:
        raise typer.Exit(1)


@property_app.command("export")
def property_export(directory: Path, protocol: str = typer.Argument(..., help="the property protocol (molforge "
                                                                              "property list)"),
                    cluster: str = typer.Option(..., callback=_known_cluster, help="cluster profile alias (molforge cluster list)"),
                    account: str = typer.Option(..., help="the allocation every bundle is charged to"),
                    partition: str = typer.Option("", help="the scheduler's partition; empty: the cluster's default"),
                    env: str = typer.Option("", help="the cluster's LAMMPS environment (molforge cluster env-list); "
                                                     "empty: the profile's default"),
                    replicas: int = typer.Option(0, help=_P_REPLICAS),
                    set_: list[str] = typer.Option([], "--set", help=_P_SET),  # noqa: B008
                    skip_smoke: str = typer.Option(None, help=_P_SKIP),
                    skip_pilot: str = typer.Option(None, help="record the feasibility check's noise pilot as "
                                                              "skipped, with this reason"),
                    tg: float = typer.Option(None, help=_P_TG),
                    tg_source: str = typer.Option(None, help="where --tg comes from"),
                    confirm_below_tg: bool = typer.Option(False, help="export a hold below Tg + 50 K anyway"),
                    confirm_unresolvable: bool = typer.Option(False, help="export although the feasibility check "
                                                                          "finds the signal not resolvable"),
                    threads: int = typer.Option(4, help="CPU threads for the smoke test"),
                    cores: int = typer.Option(0, help="core count of every job (0 = the 20 % rule over speeds "
                                                      "measured at 8, 16 and 32 cores); that count's speeds must be "
                                                      "measured"),
                    speed_pilot: bool = typer.Option(False, "--speed-pilot",
                                                     help="export the 8/16/32-core speed pilot instead (the "
                                                          "window's Export Pilot): needed once for a system size "
                                                          "with no measured speed on this cluster"),
                    density_protocol: str = typer.Option(None, "--protocol", help="the density protocol file "
                                                                                  "(default: the only one)"),
                    submit: bool = typer.Option(False, "--submit", help="then upload and submit every bundle "
                                                                        "(signs in with your cluster profile)")):
    """One job bundle per job and replica, after every guard of the window's Export Bundles: charges, exchange
    templates, the Tg gate, replica networks, feasibility, the smoke test and the cost. Each bundle names its
    allocation and its projected SUs. MolForge makes no connection, unless --submit: then it uploads each bundle
    and runs its submit.sh, as the window's Submit to Cluster does. With --speed-pilot, the three speed-pilot
    bundles instead."""
    from molforge.core.protocol import export as ex
    from molforge.core.protocol.smoke import SmokeFailed
    from molforge.core.react.exchange import ExchangeError
    from molforge.core.remote.profile import ClusterProfile
    try:
        prof = ClusterProfile.load(cluster)
    except FileNotFoundError:
        typer.echo(f"no cluster profile {cluster!r} (molforge cluster list)")
        raise typer.Exit(2) from None
    proj, proto, values, st, ctx, rep_files, edited = _property_inputs(directory, protocol, replicas, set_,
                                                                       density_protocol, tg, tg_source)
    if speed_pilot:
        try:
            T_pil = ex.pilot_temperature(proto, values)
            pil = ex.export_pilot(proj, st, ctx, rep_files[0], prof, account, T_pil,
                                  proto.uses_exchange(values), partition=partition, skip_smoke=skip_smoke,
                                  threads=threads, log=_log, env=env,
                                  qtb=str(values.get("thermostat", "")) == "qtb",
                                  prob=ex.pilot_probability(proto, values, T_pil))
        except ex.ExportRefused as e:
            _refused(e)
        except ExchangeError as e:
            typer.echo(f"no bundles written: {e}")
            raise typer.Exit(2) from None
        except SmokeFailed as e:
            typer.echo(f"no bundles written: {e}")
            raise typer.Exit(1) from None
        for o in pil:
            typer.echo(f"- speed pilot, {o['cores']} cores: bundle {o['job']}, {o['SU']:.1f} SUs")
        typer.echo(f"{len(pil)} pilot bundle(s) in bundles/, {sum(o['SU'] for o in pil):.1f} SUs on {account}. "
                   "When their results are imported, the measured speeds size this export.")
        if submit:
            _submit_bundles(proj, [o["job"] for o in pil])
        return
    try:
        out = ex.export_property(proj, proto, values, st, ctx, rep_files, prof, account, partition=partition,
                                 cores=cores or None,
                                 tg=_tg_arg(proj, tg, tg_source), confirm_below_tg=confirm_below_tg,
                                 skip_smoke=skip_smoke, threads=threads, edited=edited, log=_log,
                                 skip_noise_pilot=skip_pilot, confirm_unresolvable=confirm_unresolvable, env=env)
    except ex.ExportRefused as e:
        _refused(e)
    except ExchangeError as e:
        typer.echo(f"no bundles written: {e}")
        raise typer.Exit(2) from None
    except SmokeFailed as e:
        typer.echo(f"no bundles written: {e}")
        raise typer.Exit(1) from None
    for j in out["jobs"]:
        typer.echo(f"- replica {j['replica']} {j['name']}: bundle {j['job']}, {j['cores']} cores, "
                   f"{j['walltime_min']} min wall time, {j['SU']:.1f} SUs")
    if submit:
        _submit_bundles(proj, [j["job"] for j in out["jobs"]])
        typer.echo(f"{len(out['jobs'])} bundle(s) submitted, {out['SU_total']:.1f} SUs on {account}. molforge jobs "
                   "--bundles follows them; molforge fetch brings them back.")
        return
    typer.echo(f"{len(out['jobs'])} bundle(s) in bundles/, {out['SU_total']:.1f} SUs on {account}. Follow README.txt "
               "in each; molforge fetch or import-results brings them back.")


# --------------------------------------------------------------------------- plugins (ADR-0027)
plugins_app = typer.Typer(help="Plugins: list them, enable or disable one (plugin API v1)",
                          no_args_is_help=True)
app.add_typer(plugins_app, name="plugins")


@plugins_app.command("list")
def plugins_list():
    """Every plugin source found (entry points and drop-in files), its status and what it adds."""
    from .core import plugins as pl
    found = pl.load()
    typer.echo(f"Plugin API {pl.API_LABEL}; drop-in folder {pl.drop_in_folder()}")
    if not found:
        typer.echo("No plugins installed.")
    for s in found:
        typer.echo(f"\n{s.name}  [{s.status}]  {s.kind}" + (f", {s.distribution} {s.version}" if s.distribution else ""))
        typer.echo(f"  {s.path}")
        for r in s.registered:
            typer.echo(f"  adds {pl.KIND_TITLES.get(r.kind, r.kind)}: {r.title} ({r.id})")
        if s.error:
            typer.echo(f"  problem: {s.error}")
        for msg in s.deprecations.values():
            typer.echo(f"  deprecated: {msg}")
        if s.needs_decision:
            typer.echo(f"  {'changed since it was enabled; ' if s.status == 'changed' else ''}"
                       f"enable with: molforge plugins enable {s.name}")


@plugins_app.command("enable")
def plugins_enable(name: str = typer.Argument(..., help="the plugin's name, key or path, as `molforge plugins list` "
                                                         "shows it"),
                   yes: bool = typer.Option(False, "--yes", help="do not ask; the plugin's code runs at once")):
    """Enable a plugin source after showing its name and path. Its code runs from now on."""
    from .core import plugins as pl
    s = pl.find(name)
    typer.echo(f"{s.name}: {s.kind}" + (f" of {s.distribution} {s.version}" if s.distribution else ""))
    typer.echo(f"  {s.path}")
    typer.echo("A plugin is Python code that runs with your permissions.")
    if not yes and not typer.confirm("Enable it?", default=False):
        raise typer.Exit(1)
    s = pl.set_enabled(s.key, True)
    if s.status == "failed" or s.error:
        typer.echo(f"Enabled, but it failed to load: {s.error}")
        raise typer.Exit(1)
    for r in s.registered:
        typer.echo(f"  adds {pl.KIND_TITLES.get(r.kind, r.kind)}: {r.title} ({r.id})")


@plugins_app.command("disable")
def plugins_disable(name: str = typer.Argument(..., help="the plugin's name, key or path")):
    """Disable a plugin source (from the next start of MolForge)."""
    from .core import plugins as pl
    s = pl.set_enabled(pl.find(name).key, False)
    typer.echo(f"{s.name} disabled; it is not loaded from the next start.")


# --------------------------------------------------------------------------- QM hand-off (Phase 5.3)
qm_app = typer.Typer(help="QM hand-off: ORCA jobs here or as bundles, results read back, regions cut from MD "
                          "structures, training sets", no_args_is_help=True)
app.add_typer(qm_app, name="qm")


def _ids(text: str) -> list[int]:
    return [int(v) for v in text.replace(" ", "").split(",") if v]


def _data_system(path: Path):
    """A LAMMPS data file (plain or .gz) as a System."""
    import gzip
    import tempfile

    from .core.io.lammps_data import read_data
    p = Path(path)
    if p.suffix != ".gz":
        return read_data(p)
    with tempfile.TemporaryDirectory() as td:
        q = Path(td) / p.stem
        q.write_bytes(gzip.open(p).read())
        return read_data(q)


@qm_app.command("read")
def qm_read(file: Path, json_out: Path = typer.Option(None, "--json", help="also save the result as JSON")):  # noqa: B008
    """Read an ORCA output, a Gaussian log or a formatted checkpoint, and summarise it."""
    from .core.qm.result import read
    r = read(file)
    typer.echo(r.summary())
    if json_out:
        r.save(json_out)


@qm_app.command("region")
def qm_region(data: Path = typer.Argument(..., help="the structure: a LAMMPS data file (.gz too)"),  # noqa: B008
              centre: str = typer.Option("", help="atom numbers (1-based, as in the data file), e.g. 120,121"),
              before: Path = typer.Option(None, help="the data file the cure started from: centre on its reacted "  # noqa: B008
                                                     "sites (--site)"),
              site: int = typer.Option(1, help="with --before: which reacted bond (1 = the first)"),
              radius: float = typer.Option(5.0, help="Å around the centre atoms"),
              out: Path = typer.Option(None, help="write the capped region as .xyz")):  # noqa: B008
    """Cut a QM region around atoms of an MD structure, with hydrogen link atoms, and give its charge."""
    from .core.qm.region import cut_region, reacted_atoms
    s = _data_system(data)
    if before is not None:
        sites = reacted_atoms(_data_system(before), s)
        if not sites:
            raise typer.BadParameter("no bond was made between the two structures")
        typer.echo(f"{len(sites)} reacted bonds; using number {site}")
        idx = list(sites[site - 1])
    elif centre:
        idx = [i - 1 for i in _ids(centre)]
    else:
        raise typer.BadParameter("give --centre or --before")
    r = cut_region(s, idx, radius=radius)
    typer.echo(r.summary())
    typer.echo(f"SMILES: {r.system.meta.get('smiles', '')}")
    for n in r.notes:
        typer.echo(f"note: {n}")
    if out:
        syms = r.system.symbols()
        body = "".join(f"{a:2s} {x:16.10f} {y:16.10f} {z:16.10f}\n" for a, (x, y, z) in zip(syms, r.system.positions))
        Path(out).write_text(f"{len(syms)}\nregion charge={r.charge} multiplicity={r.multiplicity}\n{body}",
                             encoding="ascii")
        typer.echo(f"written {out}")


@qm_app.command("export")
def qm_export(directory: Path,
              structure: Path = typer.Option(None, help="a structure file or LAMMPS data file (default: the project's "  # noqa: B008
                                                        "current molecule)"),
              centre: str = typer.Option("", help="with a data file: cut a region around these atom numbers"),
              radius: float = typer.Option(5.0, help="the region's radius (Å)"),
              kind: str = typer.Option("sp", help="sp | engrad | opt | freq | optfreq | scan | nebts"),
              level: str = typer.Option("hf", help="hf | b3lyp | wb97x | r2scan | xtb"),
              keywords: str = typer.Option("", help="an ORCA keyword line instead of --level"),
              charge: int = typer.Option(None, help="total charge (default: the molecule's, or the region's)"),
              mult: int = typer.Option(None, help="multiplicity (default: 1 or 2 from the electron count)"),
              here: bool = typer.Option(False, "--here", help="run with this PC's ORCA now"),
              nprocs: int = typer.Option(4, help="cores, here"),
              cluster: str = typer.Option("", callback=_known_cluster, help="write a job bundle for this cluster profile"),
              account: str = typer.Option("", help="the allocation the bundle is charged to (required)"),
              partition: str = typer.Option(""), ntasks: int = typer.Option(16),
              walltime: int = typer.Option(120, help="minutes")):
    """Export a structure (or a region of one) to ORCA: run here (--here) or as a job bundle (--cluster)."""
    from .core.project import Project
    from .core.qm import orca as qo
    from .core.qm.region import cut_region
    proj = Project.open(directory)
    origin: dict = {}
    if structure is not None and (structure.name.startswith("data.") or structure.suffix in (".data", ".gz")):
        s = _data_system(structure)
        if centre:
            reg = cut_region(s, [i - 1 for i in _ids(centre)], radius=radius)
            typer.echo("region: " + reg.summary())
            origin = {"what": f"region of {structure.name} around atoms {centre}, {radius:g} Å", **reg.system.meta["region"]}
            s, q0 = reg.system, reg.charge
        else:
            q0 = 0
    elif structure is not None:
        from .core.io.importers import read_structure
        s = read_structure(structure).combined
        q0 = int(s.atoms["formal_charge"].sum()) if "formal_charge" in s.atoms else 0
    else:
        from .core import session
        st = session.load(proj)
        if st.molecule is None:
            raise typer.BadParameter("the project has no current molecule: give --structure")
        s = st.molecule
        q0 = int(s.atoms["formal_charge"].sum()) if "formal_charge" in s.atoms else 0
    q = q0 if charge is None else charge
    job = qo.QMJob(kind=kind, level=level, keywords=keywords, charge=q,
                   multiplicity=mult or qo.default_multiplicity(s.atoms["element"], q), nprocs=nprocs)
    name = s.name or "structure"
    if here:
        wd = proj.path("qm", "runs", f"{name}-{kind}")
        typer.echo(f"running ORCA here in {wd}: {job.describe()}")
        r = qo.run_here(job, s.symbols(), s.positions, wd, name)
        r.save(qo.results_dir(proj) / f"{name}-{kind}.json")
        typer.echo(r.summary())
        return
    if not cluster:
        raise typer.BadParameter("choose --here or --cluster ALIAS")
    from .core.remote.profile import ClusterProfile
    from .core.remote.scheduler import Resources
    b = qo.export_bundle(proj, job, s.symbols(), s.positions, name, ClusterProfile.load(cluster),
                         Resources(partition=partition, ntasks=ntasks, walltime_min=walltime, account=account),
                         origin=origin, log=typer.echo)
    typer.echo(f"bundle {b['id']}: see {b['folder'] / 'README.txt'}")


@qm_app.command("import")
def qm_import(directory: Path, what: str = typer.Argument(..., help="a bundle id (qmx-…) or a QM output file")):
    """Read a finished QM bundle (copied back into results/) or any QM output into the project."""
    from .core.project import Project
    from .core.qm import orca as qo
    proj = Project.open(directory)
    if (proj.root / "bundles" / what / "plan.json").exists():
        qo.import_bundle(proj, what, log=typer.echo)
    else:
        qo.import_file(proj, Path(what), log=typer.echo)


@qm_app.command("extxyz")
def qm_extxyz(out: Path, inputs: list[Path] = typer.Argument(..., help="QM outputs, or results saved as .json"),  # noqa: B008
              all_frames: bool = typer.Option(False, "--all-frames", help="also frames without forces")):
    """Write QM results as an extended XYZ training set (energies in eV, forces in eV/Å), as MACE reads it."""
    from .core.qm.result import QMResult, read, write_extxyz
    res = [QMResult.load(p) if p.suffix == ".json" else read(p) for p in inputs]
    n = write_extxyz(res, out, only_with_forces=not all_frames)
    typer.echo(f"{n} frames written to {out}")


# --------------------------------------------------------------------------- MACE fine-tuning (Phase 5.4)
ft_app = typer.Typer(help="Fine-tune a MACE foundation model on the project's QM data: labels, training set, bundle, "
                          "import", no_args_is_help=True)
app.add_typer(ft_app, name="finetune")


def _qm_results(paths: list[Path]):
    from .core.qm.result import QMResult, read
    out = []
    for p in paths:
        if p.is_dir():
            out += [QMResult.load(q) for q in sorted(p.rglob("*.json"))]
        elif p.suffix == ".json":
            out.append(QMResult.load(p))
        else:
            out.append(read(p))
    return out


@ft_app.command("labels")
def ft_labels(directory: Path,
              data: Path = typer.Option(..., help="the structure to sample: a LAMMPS data file (.gz too)"),  # noqa: B008
              n: int = typer.Option(20, help="regions to cut and label"),
              radius: float = typer.Option(4.0, help="Å"),
              seed: int = typer.Option(20261128),
              level: str = typer.Option("wb97x", help="hf | b3lyp | wb97x | r2scan | xtb"),
              here: bool = typer.Option(False, "--here", help="label them with this PC's ORCA now"),
              nprocs: int = typer.Option(4),
              cluster: str = typer.Option("", callback=_known_cluster),
              account: str = typer.Option("", help="the allocation the bundle is charged to (required with --cluster)"),
              partition: str = typer.Option(""),
              ntasks: int = typer.Option(16), walltime: int = typer.Option(240, help="minutes")):
    """Cut neutral regions around random atoms of an MD structure and label them with energies and forces."""
    from .core.project import Project
    from .core.qm import labelling
    from .core.qm.orca import QMJob
    if not here and cluster and not account.strip():
        raise typer.BadParameter("name the allocation the bundle is charged to", param_hint="--account")
    proj = Project.open(directory)
    regs = labelling.sample_regions([_data_system(data)], n, radius=radius, seed=seed, log=typer.echo)
    typer.echo(f"{len(regs)} regions: {min(r.n_atoms for r in regs)}-{max(r.n_atoms for r in regs)} atoms")
    job = QMJob(kind="engrad", level=level, nprocs=nprocs, population=False)   # labels need no charge analysis
    if here:
        import time as _t
        tag = f"labels-{_t.strftime('%Y%m%d-%H%M%S')}"
        res = labelling.run_here(regs, job, proj.path("qm", "runs", tag), log=typer.echo)
        for k, r in enumerate(res):
            r.save(proj.path("qm", tag, f"s{k:03d}.json"))
        typer.echo(f"{len(res)} labels in {proj.path('qm', tag)}")
        return
    if not cluster:
        raise typer.BadParameter("choose --here or --cluster ALIAS")
    from .core.remote.profile import ClusterProfile
    from .core.remote.scheduler import Resources
    b = labelling.export_bundle(proj, regs, job, ClusterProfile.load(cluster),
                                Resources(partition=partition, ntasks=ntasks, walltime_min=walltime, account=account),
                                name=Path(data).name.split(".")[0], log=typer.echo)
    typer.echo(f"bundle {b['id']}: see {b['folder'] / 'README.txt'}")


@ft_app.command("labels-import")
def ft_labels_import(directory: Path, bundle: str):
    """Read a labelling bundle copied back into results/."""
    from .core.project import Project
    from .core.qm import labelling
    res = labelling.import_bundle(Project.open(directory), bundle)
    typer.echo(f"{len(res)} labelled structures saved under qm/{bundle}/")


@ft_app.command("build")
def ft_build(out: Path, inputs: list[Path] = typer.Argument(..., help="QM outputs, saved results (.json) or "  # noqa: B008
                                                                       "folders of them"),
             valid: float = typer.Option(0.1), test: float = typer.Option(0.1), seed: int = typer.Option(20261128)):
    """Build train/valid/test sets (MACE's extended XYZ) from QM results, refusing mixed levels and charged frames."""
    from .core.potentials.finetune import build_training_set
    ts = build_training_set(_qm_results(inputs), out, valid=valid, test=test, seed=seed)
    typer.echo(ts.summary())


@ft_app.command("export")
def ft_export(directory: Path, training_set: Path = typer.Argument(..., help="the folder `finetune build` wrote"),  # noqa: B008
              foundation: str = typer.Option(..., help="the foundation model: a Potential Manager name or sha256"),
              name: str = typer.Option("finetune"), seeds: str = typer.Option("1,2,3"),
              epochs: int = typer.Option(200), batch: int = typer.Option(8),
              e0s: str = typer.Option("estimated", help="estimated | average | foundation | a dict"),
              cluster: str = typer.Option(..., callback=_known_cluster), env: str = typer.Option("", help="the profile's MACE environment"),
              account: str = typer.Option(...), partition: str = typer.Option(""), gpus: int = typer.Option(1),
              walltime: int = typer.Option(720, help="minutes per seed")):
    """Write the fine-tune bundle: one GPU job per seed."""
    import json as _json

    from .core.potentials import list_all
    from .core.potentials.finetune import FineTuneSpec, TrainingSet, export_bundle
    from .core.project import Project
    from .core.remote.profile import ClusterProfile
    from .core.remote.scheduler import Resources
    pot = next((p for p in list_all() if foundation in (p.name, p.sha256) or p.sha256.startswith(foundation)), None)
    if pot is None:
        raise typer.BadParameter(f"no potential {foundation!r} in the library")
    m = _json.loads((training_set / "manifest.json").read_text(encoding="utf-8"))
    ts = TrainingSet(training_set, m["counts"], m["elements"], m["level"], m["sources"], m.get("skipped", {}),
                     m.get("sha256", ""))
    spec = FineTuneSpec(foundation=pot.sha256, name=name, seeds=[int(s) for s in seeds.split(",")], max_epochs=epochs,
                        batch_size=batch, e0s=e0s)
    b = export_bundle(Project.open(directory), ts, spec, ClusterProfile.load(cluster),
                      Resources(partition=partition, gpus=gpus, walltime_min=walltime, account=account), env=env,
                      log=typer.echo)
    typer.echo(f"bundle {b['id']}: see {b['folder'] / 'README.txt'}")


@ft_app.command("import")
def ft_import(directory: Path, bundle: str, device: str = typer.Option("cuda", help="cuda | cpu, for the recomputed "
                                                                                   "errors")):
    """Read a finished fine-tune bundle: models into the Potential Manager, logged and recomputed test errors."""
    from .core.potentials.finetune import agree, import_bundle
    from .core.project import Project
    out = import_bundle(Project.open(directory), bundle, device=device)
    for s in out["seeds"]:
        if "problem" in s:
            typer.echo(f"seed {s['seed']}: {s['problem']}")
        if s.get("here"):
            lg, h = s.get("logged") or {}, s["here"]
            row = next(iter(lg.values()), {})
            typer.echo(f"seed {s['seed']}: test RMSE E {h['rmse_e_mev_atom']:.2f} meV/atom, F {h['rmse_f_mev_a']:.2f} "
                       f"meV/Å here; logged {row.get('rmse_e_mev_atom')}, {row.get('rmse_f_mev_a')}: "
                       f"{'agree' if agree(lg, h) else 'DIFFER'}")


# --------------------------------------------------------------------------- external programs (Phase 5.5)
tools_app = typer.Typer(help="The external programs MolForge runs: status, install", no_args_is_help=True)
app.add_typer(tools_app, name="tools")


@app.command()
def report(out: Path = typer.Argument(None, help="the zip to write (default: molforge-report-<date>-<time>.zip "  # noqa: B008
                                                 "on the Desktop)"),
           note: str = typer.Option("", "--note", "-n", help="what you were doing and what went wrong"),
           show: bool = typer.Option(False, "--show", help="print what the report would hold instead of writing it")):
    """Write a problem report to send to MolForge's developers: version, system, tools, plugins, logs and your note.
    Never includes cluster settings, SSH files or allocations; your home folder and user name are replaced."""
    from .core import diagnostics
    if show:
        for name, text in diagnostics.report_entries(note).items():
            typer.echo(f"===== {name} ({len(text)} characters)")
            typer.echo(text if len(text) < 4000 else text[:4000] + "\n[…]")
        return
    p = diagnostics.report(out, note)
    typer.echo(f"report written: {p}")


@tools_app.command("status")
def tools_status():
    """Each program: found or not, where, its licence and how MolForge gets it."""
    from .core import toolsetup
    for r in toolsetup.status_table():
        mark = "ok " if r["ok"] else ("MISSING" if r["essential"] else "-  ")
        typer.echo(f"{mark:8s}{r['title']:28s}{r['how']:9s}{r['licence'][:38]:40s}{r['path'] or r['link']}")


@tools_app.command("install")
def tools_install(what: list[str] = typer.Argument(None, help="program ids (lammps-build compiles LAMMPS with "  # noqa: B008
                                                                "REACTION and FEP on Linux and macOS; on Windows "
                                                                "lammps and orca have their own installers); none: "
                                                                "every missing essential one")):
    """Install programs into MolForge's tools folder: pinned downloads and locked environments, checksum-verified."""
    from .core import toolsetup
    ids = what or [it.id for it in toolsetup.missing_essentials() if it.how not in ("external", "bundled")]
    for i in ids:
        typer.echo(f"{i}: installing…")
        toolsetup.install(i, report=lambda m: typer.echo(f"  {m}"))
        typer.echo(f"{i}: {'ok' if toolsetup.get(i).ok else 'NOT found after installing'}")


@tools_app.command("install-pack")
def tools_install_pack(file: Path):
    """Install a MolForge tool pack from a file (accepted only with the sha256 pinned in this build)."""
    from .core import toolsetup
    dest = toolsetup.install_pack_file(file)
    typer.echo(f"installed into {dest}")

@app.command("solvation")
def solvation(folder: Path = typer.Argument(..., help="a folder for the solute's windows and results"),  # noqa: B008
              smiles: str = typer.Option(..., help="the solute (a SMILES or a structure file); neutral"),
              name: str = typer.Option(None, help="the solute's name (default from the SMILES)"),
              replicas: int = typer.Option(3, help="independent water boxes, each with its own windows"),
              charges: str = typer.Option("resp", help="the charge method (GAFF2's: resp, resp_multi, chelpg)"),
              waters: int = typer.Option(None, help="TIP3P molecules (default: at least 800, and 12 Å from the "
                                                    "solute to the box edge)"),
              temperature: float = typer.Option(298.15, help="K"),
              production_ps: float = typer.Option(1000.0, help="production per water window (ps)"),
              equilibrate_ps: float = typer.Option(200.0, help="NPT equilibration per water window (ps)"),
              run_water: bool = typer.Option(False, "--run-water", help="also run every water window here, one "
                                                                        "after another (the local pilot)"),
              parallel: int = typer.Option(1, help="water windows run side by side here, one core each (as a "
                                                   "bundle runs them); 1 runs them one after another"),
              accel: str = typer.Option("omp", help="omp | cpu with --parallel 1 (the soft-core GPU style stops "
                                                    "when compute fep changes lambda)"),
              threads: int = typer.Option(4, help="OpenMP threads per window with --parallel 1"),
              seed: int = typer.Option(2026, help="Packmol and velocity seeds start here")):
    """Hydration free energy by decoupling (ADR-0044): GAFF2 + RESP solute in TIP3P, charges off in water and in the
    gas phase, then soft-core vdW off in water; BAR between neighbouring windows (pymbar), TI beside it. Prepares
    every replica's 18 water windows and runs the 6 gas-phase windows here; with --run-water runs the water windows
    here too (else export them with `molforge solvation-export`). Windows already finished are kept."""
    from molforge.core import solvation as sv
    root = Path(folder)
    cfg = sv.Settings(T=temperature, waters=waters, production_ps=production_ps, equilibrate_ps=equilibrate_ps)
    if (root / "solvation.json").exists():
        plan = json.loads((root / "solvation.json").read_text(encoding="utf-8"))
        typer.echo(f"{root}: already prepared for {plan['name']} ({len(plan['replicas'])} replica(s), "
                   f"{plan['waters']} TIP3P); finishing its windows")
    else:
        try:
            plan = sv.prepare(root, smiles, name or re.sub(r"\W+", "_", smiles)[:24], cfg, replicas, charges,
                              seed, log=typer.echo)
        except sv.SolvationError as e:
            typer.echo(f"error: {e}")
            raise typer.Exit(2) from None
    for w in sv.windows_of(root, "gas"):
        if (w / ".exit").exists() and (w / ".exit").read_text().strip() == "0":
            continue
        t = sv.run_window(w, accel="cpu", threads=1)
        typer.echo(f"gas window {w.name}: {t:.0f} s")
    if run_water:
        todo = [w for r in sorted(int(k) for k in plan["replicas"]) for w in sv.windows_of(root, "water", r)
                if not ((w / ".exit").exists() and (w / ".exit").read_text().strip() == "0")]
        if parallel > 1:
            sv.run_parallel(todo, parallel, log=typer.echo)
        else:
            for w in todo:
                t = sv.run_window(w, accel=accel, threads=threads)
                typer.echo(f"water window {w.name}: {t / 60:.1f} min, {sv.ms_per_step(w):.2f} ms/step")
    try:
        res = sv.analyse(root)
    except sv.SolvationError as e:
        typer.echo(f"not analysed yet: {e}"[:600])
        return
    typer.echo(sv.report(res))


@app.command("solvation-export")
def solvation_export(folder: Path = typer.Argument(..., help="a folder prepared by `molforge solvation`"),  # noqa: B008
                     cluster: str = typer.Option(..., callback=_known_cluster, help="the cluster profile"),
                     account: str = typer.Option(..., help="the allocation the bundle charges"),
                     partition: str = typer.Option("single", help="the partition (charged per core-hour)"),
                     ms_per_step: float = typer.Option(None, help="one core's milliseconds per step, measured "
                                                                  "elsewhere (default: timed here on one core)"),
                     pilot: Path = typer.Option(None, help="a finished one-replica pilot folder: its BAR SE "  # noqa: B008
                                                           "predicts the SE of this run before export"),
                     margin: float = typer.Option(1.5, help="each job asks for this times the projected time")):
    """Bundle the water windows of `molforge solvation` as one-core runs packed into 32/16/8-core jobs (ADR-0044),
    after timing the slowest kind of window here on one core. The README names the allocation and the projected
    SUs; MolForge makes no connection. Copy the bundle back and run `molforge solvation-analyse`."""
    from molforge.core import solvation as sv
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.sorption import bundle as sb
    root = Path(folder)
    plan = json.loads((root / "solvation.json").read_text(encoding="utf-8"))
    cfg = sv.Settings(**plan["settings"])
    if ms_per_step is None:
        ms_per_step = sv.time_window(root)
        typer.echo(f"timed here on one core: {ms_per_step:.2f} ms/step (the fully decoupled window)")
    hours = ms_per_step * sv.steps_per_window(cfg) / 3.6e6
    runs = [w for r in sorted(int(k) for k in plan["replicas"]) for w in sv.windows_of(root, "water", r)
            if not (w / ".exit").exists()]
    if not runs:
        typer.echo("every water window has already run")
        raise typer.Exit(0)
    if pilot is not None:
        p = sv.analyse(Path(pilot))
        typer.echo(f"pilot {p['name']}: ΔG_hyd {p['dG_hyd']:+.2f}, BAR SE {p['bar_se_mean']:.2f} kcal/mol -> "
                   f"predicted SE with {len(plan['replicas'])} replicas about "
                   f"{sv.predict_se(p, len(plan['replicas'])):.2f} kcal/mol")
    b = sb.export(root, runs, ClusterProfile.load(cluster), account, hours, f"{plan['name']}_{cfg.T:g}K",
                  partition, margin=margin, timing=f"{ms_per_step:.2f} ms/step on one core",
                  importer="solvation-analyse", kind="solvation")
    typer.echo(f"{len(runs)} window(s) at {hours:.2f} h each -> bundle {b['id']}: {len(b['jobs'])} job(s), at most "
               f"{b['su']:.1f} SU on {account}\n{b['folder'] / 'README.txt'}")


@app.command("solvation-analyse")
def solvation_analyse(folder: Path = typer.Argument(..., help="a folder prepared by `molforge solvation`"),  # noqa: B008
                      bundle_id: str = typer.Argument(None, help="a returned bundle (its results/<id> is searched "
                                                                 "with the others)"),
                      drop: float = typer.Option(0.1, help="fraction of each window's samples dropped first")):
    """ΔG_hyd from the gas-phase windows and every replica's water windows (here, or copied back into
    results/<bundle>/): BAR per neighbouring pair with its SE and overlap, TI beside it, the replicas' mean and SE,
    and the checks (ADR-0044). Writes solvation_result.json."""
    from molforge.core import solvation as sv
    root = Path(folder)
    if bundle_id and not (root / "results" / bundle_id).exists():
        typer.echo(f"error: {root / 'results' / bundle_id} not found: copy the bundle back first")
        raise typer.Exit(2)
    try:
        res = sv.analyse(root, drop=drop)
    except sv.SolvationError as e:
        typer.echo(f"error: {e}"[:800])
        raise typer.Exit(2) from None
    typer.echo(sv.report(res))


from .cli_checks import check_numbers  # noqa: E402

check_numbers(app)          # after the last command: every number is checked before its command starts


if __name__ == "__main__":
    main()
