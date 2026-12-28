"""MolForge without the window: a small ethanol box from SMILES to an analysed structure, on ``molforge.core``.

    python examples/scripts/ethanol_headless.py OUT_FOLDER [--count 40] [--run]

It does what ``molforge slice`` and the Analyze page do, step by step, so each call can be changed:

1. a project folder (under git, like one the window makes);
2. ethanol from SMILES, typed with GAFF2 and charged. Gasteiger charges keep the example fast and free of QM: they
   are a preview only. A real run uses RESP (``"resp"``, HF/6-31G* with ORCA), MolForge's default;
3. a box packed by Packmol, a short NVT + NPT protocol and every project file (data, parameters, protocol);
4. with ``--run``, the protocol run here by LAMMPS (a job in the project's database);
5. the O–O radial distribution function of the packed box (of the run's ``final.data`` with ``--run``),
   exported as CSV with its provenance.

Needs AmberTools (GAFF2 typing) and Packmol; ``--run`` needs LAMMPS (Help › Tools Setup installs them). The test
``tests/test_developer_guide.py`` runs it (without ``--run``), so the code in the developer guide's chapter 6 is code
that runs. ``molforge.core`` is not the frozen plugin API: see the chapter for what may change.
"""
from __future__ import annotations

import argparse
from pathlib import Path


def build_project(out: Path, count: int = 40, run: bool = False, log=print) -> dict:
    """Make the project in ``out`` and analyse its box; returns the paths written and the first g(r) peak."""
    from molforge.core import workflow as wf
    from molforge.core.analysis.pipeline import RDF, DataSource, Pipeline
    from molforge.core.analysis.pipeline.export import export_results
    from molforge.core.project import Project

    proj = Project.create(out, "ethanol-headless")
    cache = proj.path(".molforge", "cache")

    mol = wf.build_molecule("CCO", "ethanol", log=log)                               # 3D, UFF-relaxed
    typing = wf.parametrize(mol, "gasteiger", workdir=cache / "ff", log=log)          # preview charges: see above
    if not typing.ok:
        raise RuntimeError("typing failed: " + "; ".join(str(i) for i in typing.issues))

    box = wf.pack_box(mol, count, 0.6, workdir=cache / "packmol", log=log)            # g/cm3, Packmol
    protocol = wf.default_protocol(box.system, "data.ethanol", "ethanol.params",
                                   T=298.15, P=1.0, nvt_steps=2000, npt_steps=5000, log=log)
    files = wf.write_project_files(proj, mol, box.system, protocol, typing=typing,
                                   box_info={"count": count, "density": 0.6, "box_length": box.box_length})
    log(f"wrote {files.data.name}, {files.params.name}, {files.protocol.name} in {proj.root}")

    data, what = files.data, "the packed box, not an equilibrated liquid"
    if run:
        job, result, _ = wf.run_local(proj, files, accel="cpu", threads=2, log=log)
        if result is None or result.returncode != 0 or result.errors:
            raise RuntimeError(f"job {job.id} failed: {'; '.join(result.errors) if result else 'see its log'}")
        data, what = job.dir / "final.data", f"after job {job.id}"

    # the Analyze page's pipeline, without the page: a source and a list of modifiers
    pipeline = Pipeline(DataSource(data), [RDF(cutoff=6.0, bins=60, pairs=["O-O"])], name="oo_rdf")
    tables = pipeline.results(0)
    written = export_results(pipeline, proj.path("results", "analysis", "oo_rdf"))
    rdf = tables["rdf"].columns                      # r, g_total, g_O-O, n_total, n_O-O (numpy arrays)
    peak = float(rdf["r"][rdf["g_O-O"].argmax()])
    log(f"O–O g(r) highest at {peak:.2f} Å ({what})")
    return {"project": proj.root, "files": files, "exported": written, "oo_peak_A": peak}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path, help="the project folder to create (must not exist)")
    ap.add_argument("--count", type=int, default=40, help="ethanol molecules in the box (at least 30: the RDF cutoff of 6 Å must stay below half the box)")
    ap.add_argument("--run", action="store_true", help="run the protocol here with LAMMPS")
    a = ap.parse_args()
    build_project(a.out, a.count, a.run)


if __name__ == "__main__":
    main()
