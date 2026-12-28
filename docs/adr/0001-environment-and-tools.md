# ADR-0001: Environment, venv and external tools ⚑

**Status:** Accepted 2026-11-15 (amended per user decisions, see *Amendment* below)

**Context.**
- The brief requires everything to be installed locally, Python packages in a virtual env, and compiling on this PC where possible.
- What the probes found (docs/environment.md):
  - Only Python 3.14 is on the system, and there is no conda and no compiler.
  - All required wheels exist for 3.12.
  - The Packmol pip binary crashes (0xC0000374).
  - xtb is available for Windows only from conda-forge; AmberTools has no Windows build.

**Decision.**
1. **Python 3.12 venv at `./.venv`, managed by `uv`** (already created). Dependencies are pinned in `pyproject.toml` + `uv.lock`. Python 3.12 rather than 3.11 because every wheel is available and it has a long support window (to 2028).
2. **Native tools go into `./tools/`** (git-ignored, reproduced by `scripts/bootstrap_tools.py`):
   - **Packmol:** built **from source** (m3g/packmol, MIT) with a **portable WinLibs MinGW-w64 gfortran** unpacked into `tools/winlibs/` (no admin rights, no global PATH changes). *This route is **untested**. It rests on a single observed crash of the wheel binary, and the crash might instead be an input or stdin issue. Phase 1 step 0 first retries the wheel binary with different inputs, then compiles. Fallbacks are a remote run or WSL.*
   - **xtb:** from a **project-local pixi environment** (`tools/pixi.toml`, conda-forge win-64 6.7.1). pixi is a single binary with a lockfile.
   - **ORCA:** detect the existing `C:\ORCA_6.0.1`. ORCA's EULA forbids redistribution, so it is detected, never bundled.
   - **LAMMPS:** the installed 29Aug2024 build is the default, with a "Locate LAMMPS…" setting for others. A CUDA build from source is deferred to ADR-0014.
3. `molforge doctor` (CLI and the first-launch sheet) reports each tool's path, version and capabilities.

**Alternatives.**
- Global miniforge/conda: rejected because it breaks the local-only rule and adds PATH side effects.
- WSL2: would give AmberTools and a Linux Packmol, but it needs admin rights, it is heavy, and GPU passthrough is more complex. Kept as an optional backend later.
- Waiting for an upstream Packmol wheel fix: out of our control.

**Consequences.**
- About 1 GB in `tools/`, with a one-time bootstrap of a few minutes.
- CI (Linux) uses conda-forge packmol, xtb and lammps.

**⚑ Sign-off:** (a) pixi vs micromamba for conda-forge tools, recommended **pixi**. (b) A portable gfortran in `tools/` to compile Packmol, recommended **yes**.

## Amendment (2026-11-15, user decisions)
- **Approved:** a project-local **pixi** environment and a **portable WinLibs gfortran/gcc** in `tools/`. Install every tool locally and self-contained, with no change to the system Python. `tools/README.md` lists each tool's version and licence.
- **AmberTools (antechamber/parmchk2)** must run **locally**. conda-forge has no win-64 AmberTools, so the route is:
  1. **One time-boxed native build** of the typing subset only (`antechamber`, `atomtype`, `bondtype`, `parmchk2` + `dat/antechamber` data), from the AmberTools 26 source tarball (`ambertools26_rc7.tar.bz2`, sha256 `5d46eef3…538c9c`, the URL and hash used by the conda-forge recipe), compiled with WinLibs gcc. **Pass criterion:** `antechamber -at gaff2` gives `n8` for a primary amine, with no `sqm` call.
  2. **Fallback, if the build or runtime fails: WSL2 + pixi (linux-64 AmberTools).** This needs the user to run `wsl --install` in an elevated prompt and reboot. MolForge will ask; it never self-elevates.
- `scripts/bootstrap_tools.py` performs every download with a **checksum check**, unpacks each archive into its own empty directory, and is idempotent.
- Python packages stay in the uv venv. pixi is used **only** for conda-only tools (xtb). MACE/PyTorch install is deferred to Phase 5.
