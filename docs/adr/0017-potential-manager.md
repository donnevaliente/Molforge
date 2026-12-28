# ADR-0017: Potential Manager (user potential files, local ASE or cluster LAMMPS)

**Status:** Accepted 2026-11-15. **Built 2026-11-24** as ADR-0022 step 5 (see its "As built: step 5"): the library, kinds (EAM, SNAP, ACE, Tersoff, MEAM, ReaxFF, MACE), the build check, LAMMPS files and local ASE runs; the cluster copy goes through the existing bundles. This records the design only. The build is in **Phase 5**, with the cluster-copy step reusing Phase 2 infrastructure. It must not grow the Phase 1 slice.

**Context.** The user requires a Potential Manager for uploading their own potential files:
- MACE `.model`;
- ML-IAP (`.mliap` / descriptor + model);
- ReaxFF `ffield.*` (+ `control`);
- EAM (`.eam`, `.eam.alloy`, `.eam.fs`);
- tabulated (`pair_style table`);
- others such as SNAP, POD, Tersoff and MEAM.

For each run the user picks **local (ASE)** or **cluster (LAMMPS)**. MolForge copies the file to the cluster and writes the correct `pair_style`/`pair_coeff`, after checking compatibility.

**Decision.**
- **Library:** `~/.molforge/potentials/<sha256>/` holds the file plus `potential.toml`:
  - kind, declared elements, units, cutoff;
  - the required LAMMPS package and pair style;
  - the ASE calculator route;
  - provenance: source, citation and licence (as entered by the user, or parsed from the file header);
  - the sha256.

  Content addressing means a file is uploaded to each cluster **once**. A project references potentials by hash, and `forcefield/potentials.lock` makes this reproducible.
- **Kind plugins** (`molforge.potentials` entry points). Each kind provides:
  - `inspect(file)`: elements, units and cutoff where the format declares them. Examples: the ReaxFF atom block; the EAM setfl header; the MACE model's `atomic_numbers`, `r_max` and dtype, read in a worker with torch.
  - `lammps(target_build, type_map)`: returns the `pair_style`/`pair_coeff` lines and any `-k`/`-sf` flags.
  - `ase(device)`: returns an ASE calculator factory.
- **Compatibility check (blocks submit or run):**
  - **Element mapping:** every LAMMPS atom type maps to exactly one element the potential supports, shown as a mapping table in the GUI.
  - **Units:** the potential's units match the protocol `units` (for example ReaxFF and MACE in LAMMPS → `real`/`metal` as required).
  - **Build capability:** the target LAMMPS build, local or from the cluster profile (ADR-0018), has the required package and style (for example `ML-IAP` + `KOKKOS` for `mliap unified`, or `pair_style mace`, `REAXFF`, `MANYBODY`). A missing capability is an Error with the exact package named.
  - **Atom style and charges:** for example `qeq/reaxff` requires `atom_style charge`/`full`.
  - **Size sanity:** the cutoff vs. the box (minimum image), and a GPU-memory estimate for local ASE-MACE on the 6 GB card, which produces a warning.
- **Cluster copy:** as part of the job's upload set to `<cluster scratch>/molforge/potentials/<sha256>/`. The file is skipped if the remote sha256 matches.
- **Generated files** show every potential line with a provenance comment, so the user can edit them (ADR-0005).
