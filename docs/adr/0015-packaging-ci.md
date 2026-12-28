# ADR-0015: Packaging and CI

**Status:** Accepted 2026-11-15 (amended per user decisions, see *Amendment* below)

**Decision.**
- **Packaging:** PyInstaller one-folder builds per OS. They are signed where possible, use an Inno Setup installer on Windows and a `.app`/`.dmg` on macOS. External tools are detected or bootstrapped, never bundled when their licences forbid it (ORCA, CHARMM files).
- **Tests:**
  - `pytest` for the core;
  - `pytest-qt` for the GUI (offscreen Qt platform, VTK offscreen);
  - Hypothesis property tests for writer↔reader and protocol↔script round-trips.
- **CI (GitHub Actions)**, three jobs:
  1. Lint (ruff), type-check (mypy on core) and the import-linter rule (no Qt in core).
  2. Core and GUI tests on `ubuntu`, `windows` and `macos`.
  3. **LAMMPS validation** on Ubuntu with conda-forge `lammps`. Every built-in template and a fixture system are generated and checked with `lmp -skiprun`, plus a 100-step smoke run for the MVP protocol.
- **Local equivalent:** `scripts/validate_templates.py` runs the same checks against the installed Windows LAMMPS.

**Open question:** is there a GitHub repository to push to? Pushing code is outward-facing, so nothing is pushed or created without your OK. The workflow file will exist locally regardless.

## Amendment (2026-11-15, user decisions)
- **There is no remote repository.** Use local git only, with **commits at phase milestones**.
- Write the GitHub Actions workflow files, but run all tests **locally with `pytest`**.
- Never create a repository or push until the user says so.
