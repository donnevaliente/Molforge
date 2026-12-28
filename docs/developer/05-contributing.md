# 5. Contributing

## The rules that matter most

1. **Never invent a parameter.** Every force-field parameter and every experimental reference value comes with its
   source. When a value cannot be sourced, the code refuses with the reason; it does not fill the gap.
2. **Every number carries its uncertainty and its method.** A property result states its SE, its replicas, its route
   and the checks that ran. A single replica's SE is labelled a lower bound.
3. **Licence: BSD-3-Clause.** No GPL code is linked or bundled. GPL programs (LAMMPS, Open Babel, xtb, AmberTools)
   run as separate processes and are downloaded on first use, pinned and checksummed.
4. **Clusters are generic.** Nothing about one cluster is hard-coded; it lives in the user's cluster profile.
   MolForge never connects to a cluster on its own: it writes bundles the user submits.
5. **Files are the source of truth.** What the window shows can be rebuilt from the project folder; caches can be
   deleted.
6. **Decisions are ADRs.** A design choice that is hard to undo is proposed in `docs/adr/` with its alternatives and
   questions, and built after it is accepted.
7. **Nothing private in tracked files:** no user names, private project names, real allocation names or scheduler
   job numbers. Use the placeholders `hpc_alloc_A`, `hpc_alloc_B` and the profile name `mycluster`.

## The ADR process

- **Number** the next free `NNNN-title.md` and add it to `docs/adr/0000-index.md`.
- **Sections:** Status, Context, Decision (proposed), Alternatives, Consequences, Questions for the user (⚑ a, b, …,
  each with a recommended option), then *Answers* once decided and *As built* once built.
- **Amendments** keep the original text and add an *Amended (date)* paragraph with the reason.
- **A property or protocol** also needs a validation example in manual chapter 13 and an entry in the
  roadmap (`docs/roadmap.md`).

## Setting up

```bash
python -m venv .venv
.venv/Scripts/python -m pip install -e ".[gui,dev]"      # Linux/macOS: .venv/bin/python
python scripts/bootstrap_tools.py                         # LAMMPS, Packmol, xtb, AmberTools, ORCA where allowed
```

## Tests

| Command | What it runs |
|---|---|
| `pytest -m "not slow"` | the fast suite (about 25 minutes); run it before every commit that touches `src/` |
| `pytest -m slow` | tests longer than 10 s: real LAMMPS jobs, QM, rendering |
| `pytest tests/test_x.py -k name` | one area while working |

- Set `MOLFORGE_OFFLINE=1` (no network) and, for GUI tests, `QT_QPA_PLATFORM=offscreen`.
- Markers (`pyproject.toml`): a tool a test runs (`lammps`, `bond_react`, `packmol`, `orca`, `xtb`, `amber`, `mace`,
  …), `gui`, `slow` (over 10 s) and `remote` (the in-process mock cluster). A test that needs a missing tool skips
  with the reason.
- **A bug gets a test that reproduces it** before the fix, named for the behaviour (`test_a_refused_submission_is_
  reported_and_never_recorded_as_a_job`), with a docstring saying when and how it was found.
- **No test touches a real cluster.** Use `tests/mock_cluster.py` and the anonymised recordings in
  `tests/fixtures/remote/`.

## Style

- `ruff check` (line length 130, the rule set in `pyproject.toml`) and `lint-imports` (core, the API and rendering
  import no Qt) run in CI.
- Docstrings say what a function returns and, where it matters, why the code is the way it is, with the date a
  problem was found.
- **A change to what `molforge.api` exposes** (a name, or a member of an exported class) fails
  `tests/test_api_surface.py` until it is recorded: run `python scripts/api_snapshot.py` (`--check` lists the
  differences) and name the change in the CHANGELOG. ADR-0036 says which members are promised to plugins.
- Units are stated in names or docstrings (`walltime_min`, `eta_mPa_s`); lengths are Å, energies kcal/mol, unless
  the box's LAMMPS units say otherwise.
- User-facing text names what the user controls and recognises, says what went wrong and how to fix it, and never
  apologises.

## Commits

- One logical change per commit, with a message that says what changed and why.
- `CHANGELOG.md` gets an entry under *Unreleased* (Added, Changed, Fixed) for every user-visible change.
- The manual is updated in the same commit when behaviour a user sees changes.
