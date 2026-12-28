# ADR-0005: Files are the source of truth (project layout, protocol↔script round-trip, git)

**Status:** Accepted 2026-11-15

**Context.** The brief says every GUI action produces readable, editable files, those files are the source of truth, recognised script edits flow back into the GUI, and unrecognised blocks are preserved.

**Decision.**

### Project folder
```
my_project/
  molforge.toml              # project metadata, units, tool overrides (no secrets)
  structures/                # builder molecules: *.sdf / *.mol2 (standard formats)
  system/
    system.cjson             # canonical System (CJSON + documented "molforge" extension block)
    data.<name>              # LAMMPS data file, generated from system.cjson + forcefield
  forcefield/
    <name>.params            # pair/bond/angle/dihedral coeffs (LAMMPS include)
    provenance.csv           # every type/parameter → source file, line, sha256, citation
  protocol/
    in.<name>                # THE protocol. Readable LAMMPS, annotated with stage markers
  jobs/<job-id>/             # snapshot of submitted inputs + job.slurm / job.pbs
  analysis/analysis_<name>.py  # visualizer pipelines as plain Python
  results/<job-id>/          # fetched logs, dumps, restarts
  .molforge/                 # UI-only state (panel layout), jobs.sqlite, caches. Git-ignored except jobs DB export
  .git/
```

### Protocol ↔ script round-trip
- `in.<name>` is canonical. Stages are delimited by **marker comments**, and each stage's numbers are **LAMMPS variables**, so the file stays idiomatic and runnable without MolForge:
  ```
  #== stage 3: npt "Density equilibration" ==========================
  variable s3_T     equal 300.0      # K
  variable s3_P     equal 1.0        # atm
  variable s3_steps equal 500000
  fix      s3_npt all npt temp ${s3_T} ${s3_T} 100.0 iso ${s3_P} ${s3_P} 1000.0
  run      ${s3_steps}
  unfix    s3_npt
  #== end stage 3 ===================================================
  ```
- **Parser:** the stage plugin for each kind (`npt`, `nvt`, `minimize`, `ramp`, `deform`, …) supplies a matcher for its command pattern. Lines matched inside a stage map to GUI fields. Everything else, both inside and outside stages, becomes a **Raw block** that is kept byte-for-byte, in place.
- If the user hand-edits a recognised stage so that it no longer matches its pattern, the stage **degrades to Raw** (with a notice and an undo option) instead of the GUI overwriting the edit.
- Generation is deterministic (stable ordering and formatting), so diffs are minimal. Round-trip property tests check `parse(generate(p)) == p` and `generate(parse(text)) == text` for recognised text.

### Hand-edit policy for every generated file
`system.cjson` and `data.*` are an apparent exception to "the script is canonical", so the rule is spelled out for each file. **MolForge records the SHA-256 of every file it writes** (in `.molforge/generated.json`). On project load, file watch or before overwriting, it compares the hashes:

| File | Canonical? | If you hand-edit it |
|---|---|---|
| `protocol/in.*` | **yes** | Re-parsed. Recognised stages update the GUI. Anything else becomes Raw blocks (see above) |
| `analysis/analysis_*.py` | **yes** | Re-parsed with the same recognised/raw approach. Unrecognised code becomes a "Custom Python" modifier that runs verbatim |
| `system/system.cjson` | **yes**: the structure of record (it carries elements, bond orders and reactive tags that a data file cannot) | Re-loaded |
| `system/data.*` | derived from `system.cjson` + forcefield | MolForge **never silently overwrites it**. It prompts: **(a) Import** your edits back into `system.cjson` (the data reader maps coordinates, charges, types and topology; anything it can't map is listed), **(b) Detach**: keep your file as user-owned, and stop regenerating it while it is pinned (shown with a 📌 file chip), or (c) Regenerate (discard your edits, after confirmation) |
| `forcefield/*.params` | derived from the type tables + provenance | Same three options. On Import, changed parameter lines are tagged `source = user-edit (file:line)` in `provenance.csv`, so the provenance trail stays honest |
| `jobs/<id>/job.slurm` / `job.pbs` | derived from the cluster profile + job fields | Before submit, recognised `#SBATCH`/`#PBS` lines update the job form and unrecognised lines are kept verbatim. After submit the snapshot is immutable (it is hash-locked, ADR-0010) |

The rule is: **canonical files are parsed back; derived files are never clobbered.** A derived file you have edited is either imported into its canonical source or pinned as yours.

### Built-in git
- Uses the system git (2.52 detected) through `subprocess`, with `dulwich` as a pure-Python fallback.
- Every Save and every job submission is an optional auto-commit (on by default), and the job records the commit SHA (ADR-0010).

**Alternatives.**
- A hidden `protocol.json` sidecar from which `in.*` is generated: rejected. The script would become a build artefact, which contradicts "files are the source of truth", and hand edits would get lost.
- Full LAMMPS script semantic parsing: not possible in general (variables, `jump` loops).

**Consequences.** The stage plugins must provide both a generator and a matcher. Raw blocks make arbitrary scripts loadable from day one.

## Implementation note (Phase 1.5, 2026-11-15)
- `system/system.cjson` (the packed box) and `structures/<name>.cjson` (the working molecule) are written by `core/io/cjson.py`. The standard Chemical JSON part opens in Avogadro 2. A documented `molforge` block carries uids, types with full provenance, the cell origin and PBC flags, and metadata, so reopening is lossless (tested: the regenerated `data.*`, `.params` and `in.*` are byte-identical).
- `.molforge/session.json` records which molecule, box and protocol are active, plus the packing inputs.
- `.molforge/generated.json` records the SHA-256 of each derived file MolForge wrote. Edits are **detected** on open (log warning). Regenerating an edited file needs an explicit **Discard my edits** confirmation. The Import and Detach options from the table above are still to come.
- `Project.open()` requires `molforge.toml` and never initialises a folder. The GUI asks before turning a plain folder into a project.
- Jobs still `running` that belong to a MolForge process that no longer exists become `interrupted` (the owner PID and host are recorded). `job_dir` is stored relative to the project root.
