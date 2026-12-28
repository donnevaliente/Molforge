# 6. The console and scripts

There are three ways to drive MolForge from Python:

| Way | Runs | Works on | Promise |
|---|---|---|---|
| **The console** (Window › Python Console), `mf` | inside the window's process | the live window: its molecule, box, protocol, Analyze pipeline | manual §12.2's functions, through 1.x |
| **Saved scripts**: console sessions, analysis pipelines | the console (`%run -i`), or `python` / `molforge analyse` | the project folder | what the file calls |
| **Headless scripts** on `molforge.core` | `python`, anywhere MolForge is installed | the project folder | none |

Chapter 12 of the user manual covers `mf` function by function, with recipes. This chapter is for developers:
how the console is built, how to add to `mf`, and how to write a script that needs no window.

## What is promised, and what is not

ADR-0036 (accepted 2026-12-07) sets three levels:
- **`molforge.api`:** its promised members keep working from 1.0.0 until 2.0, and are deprecated before they go
  (chapter 2, *Versions*).
- **The console's `mf`:** the functions and names of manual §12.2 (`contract.CONSOLE_PROMISED`) keep working through
  1.x. A change is first deprecated, with a warning printed in the console, for at least one minor release.
  `mf.state` and `mf.analyze` stay, but what they hold is the window's own and is not promised.
- **`molforge.core`: no promise.** A core function may be renamed or change its arguments in any release, and
  nothing checks scripts against it.

So:
- a plugin imports only `molforge.api`;
- a console script keeps to the §12.2 functions where it can;
- a script that uses `molforge.core` states the MolForge version it was written for (every job's run record and every
  exported table carry the version that made them), and is checked again after an upgrade;
- a function a script needs from core, and that should not move, is a candidate for `molforge.api`. Propose it
  (chapter 5) rather than relying on core staying put.

## Inside the console

`molforge/gui/console.py`:
- **`ConsoleSession`** is `mf`. It holds the window and exposes its state (`project`, `molecule`, `box`, `protocol`,
  `undo_stack`, `pipeline`) as properties that read the window each time, so they are never stale.
- **The kernel** is qtconsole's in-process IPython kernel (`_kernel()`): one per process, because IPython's shell
  is a singleton. After every cell, `_after_cell` re-binds the names `project`, `molecule`, `box`, `protocol` and
  `pipeline`. The Analyze page's pipeline changes without a signal, so re-binding after each cell is what keeps
  `pipeline` current.
- **The fallback.** When qtconsole or ipykernel cannot be imported (or `MOLFORGE_CONSOLE=plain`), `PlainConsole`, built
  on Python's `code` module, takes its place with the same `ConsoleSession`.
- **Save Session as Script** (`save_session`) writes the typed inputs to `<project>/scripts/console_<time>.py`,
  with a header saying how to run it again (`%run -i`, which needs the console's names).

Code typed in the console runs on the window's thread. That fixes two rules for anything added to `mf`:
1. **Edits go through the undo stack.** `mf.edit(label)` wraps `state.undo.edit(label)`. When it ends, it clears the
   force-field assignment (the molecule changed) and emits `typing_changed` and `molecule_changed`, as a drawing
   edit on the Build page does.
2. **Long work goes to a background task.** `mf.run(fn, …)` hands `fn` to the window's task manager
   (`window.tasks.start`), so it shows in Window › Activity with Cancel. If `fn` takes a `cancelled` argument, it
   gets a function that says whether Cancel was pressed. `mf.wait(task)` processes the window's events while it
   waits, so the window keeps responding. A function that does its work inline freezes the window for as long as it
   runs.

### Adding a function to `mf`

1. Put the work in `molforge.core` (no Qt there), and make the `ConsoleSession` method a thin call to it, as
   `mf.build` calls `core.build.rdkit_bridge.from_smiles` and then makes the result the current molecule.
2. If it takes more than a moment, return a `ConsoleTask` from `self.run(...)` or from the page's own task (as
   `mf.pack` returns the Pack Box task), not the result.
3. If it changes the window's state, do it through the state's own setters (`state.set_molecule`) or `mf.edit`, so
   the pages hear about it.
4. Give it a docstring: `help(mf)` is the console's own documentation. A function added to manual §12.2 joins
   `contract.CONSOLE_PROMISED` and the recorded surface (`python scripts/api_snapshot.py`). To retire one, keep it
   working and call `core.plugins.deprecated(..., origin="console")` from it for at least one minor release.
5. Test it in `tests/test_gui_console.py`: drive the console through `ConsoleWindow.execute(code)`, then check both
   the window (the page redrew, Undo reverts it) and the console's namespace.
6. Add it to the banner if it is one of the most used calls, and to manual chapter 12.2.

## A script without the window

`molforge.core` does everything the window does; the window and the CLI are thin layers over it (chapter 1). The
example `examples/scripts/ethanol_headless.py` makes a small ethanol project the way `molforge slice` does, then
analyses it the way the Analyze page does:

```text
python examples/scripts/ethanol_headless.py C:\work\ethanol_demo --count 40
python examples/scripts/ethanol_headless.py C:\work\ethanol_demo_run --count 40 --run
```

`tests/test_developer_guide.py` runs it, so the code below (quoted from it) runs. It needs AmberTools and Packmol;
`--run` also needs LAMMPS.

**A project, a molecule, its force field.** `molforge.core.workflow` holds the steps the CLI and the window share.
The cache folder is where the typing and Packmol keep their working files:

```python
    proj = Project.create(out, "ethanol-headless")
    cache = proj.path(".molforge", "cache")

    mol = wf.build_molecule("CCO", "ethanol", log=log)                               # 3D, UFF-relaxed
    typing = wf.parametrize(mol, "gasteiger", workdir=cache / "ff", log=log)          # preview charges: see above
    if not typing.ok:
        raise RuntimeError("typing failed: " + "; ".join(str(i) for i in typing.issues))
```

Gasteiger charges keep the example quick and free of QM; MolForge labels them a preview. A real run uses `"resp"`
(the default: HF/6-31G* RESP with ORCA). `typing.ok` is false when a term has no parameter that the settings allow,
and `typing.issues` says which term and why. MolForge refuses such a system rather than guessing a parameter.

**A box, a protocol, the project files.** `write_project_files` writes the data file, the parameter file and the
protocol, records their hashes and commits the project, exactly as the window does:

```python
    box = wf.pack_box(mol, count, 0.6, workdir=cache / "packmol", log=log)            # g/cm3, Packmol
    protocol = wf.default_protocol(box.system, "data.ethanol", "ethanol.params",
                                   T=298.15, P=1.0, nvt_steps=2000, npt_steps=5000, log=log)
    files = wf.write_project_files(proj, mol, box.system, protocol, typing=typing,
                                   box_info={"count": count, "density": 0.6, "box_length": box.box_length})
```

**A run here.** `run_local` stages a job (its own folder under `jobs/`, inputs hash-locked, a row in the job
database), validates the input with LAMMPS's dry run and runs it:

```python
        job, result, _ = wf.run_local(proj, files, accel="cpu", threads=2, log=log)
        if result is None or result.returncode != 0 or result.errors:
            raise RuntimeError(f"job {job.id} failed: {'; '.join(result.errors) if result else 'see its log'}")
```

For the cluster, `molforge bundle` and `molforge submit` (manual chapter 8) are the supported routes. Every cluster
job names the allocation it is charged to, and staging refuses a job without one.

**Analysis.** The Analyze page's pipeline is a source and a list of modifiers. A whole-trajectory modifier's
`results(j)` returns its tables, and `export_results` writes every table as CSV with provenance lines, plus figures:

```python
    pipeline = Pipeline(DataSource(data), [RDF(cutoff=6.0, bins=60, pairs=["O-O"])], name="oo_rdf")
    tables = pipeline.results(0)
    written = export_results(pipeline, proj.path("results", "analysis", "oo_rdf"))
    rdf = tables["rdf"].columns                      # r, g_total, g_O-O, n_total, n_O-O (numpy arrays)
```

`DataSource` reads one LAMMPS data file, `DumpSource` a trajectory (with the data file for the topology), and
`LogSource` a log's thermo columns. A pipeline saved from the Analyze page (`analysis/analysis_<name>.py`) is a file
of the same shape. MolForge reads it back as long as it stays a source and a list of modifiers with literal
settings.

## A script in the console

A script written for the console uses `mf` and the window's names, and runs with `%run -i script.py` (the `-i`
gives it the console's names). Use the console when the result should land in the window: a molecule to look at,
a box to pack from the Build page's molecule, a pipeline to inspect on the Analyze page. Use a headless script when
nothing needs to be seen, or the work should run where there is no screen.
