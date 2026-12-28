# ADR-0010: Job database and input-set hashing

**Status:** Accepted 2026-11-15

**Decision.**
- **Storage:** SQLite at `<project>/.molforge/jobs.sqlite` (WAL mode), plus a global index at `~/.molforge/jobs_index.sqlite` so the Jobs view can list jobs across projects. Migrations use plain SQL files with a `schema_version` table.
- **`jobs` table:**
  - `id` (ULID), `project`, `name`, `backend` (local/slurm/pbs), `host`, `profile`, `scheduler_id`;
  - `status` (draft → staged → submitted → queued → running → completed/failed/cancelled → fetched);
  - timestamps, `remote_dir`, `results_dir`, `command`;
  - `lammps_version`, the `capabilities` JSON;
  - **`input_hash`**, **`git_commit`**, `notes`.
- **`job_events` table:** an append-only status history with raw scheduler output.
- **`input_hash`** is the **git tree hash** of the job's input snapshot directory (`jobs/<id>/`), computed exactly as `git write-tree` would. Identical inputs therefore give identical hashes, and the inputs can be retrieved from git history. On submit, MolForge commits the snapshot and tags it `job/<id>`.
- **Results** are recorded after fetch: the file list with sizes and sha256, and parsed summary scalars (final density, Tg, modulus), so the Jobs view can sort and filter by them.

## Amendment (2026-11-16): replica groups, schema v3
User decision: property protocols (density, Tg, modulus) default to 3 replicas and report mean ± SE.

- **Schema v3:**
  - `jobs` gains `group_id`, `replica` (1-based) and `seed` (the replica's velocity seed);
  - a new table `job_groups(id, name, property, n, seeds, created, summary)`.
  - The migration is additive: older projects open unchanged, and their jobs simply have no group.
- **One replica = one ordinary job.**
  - Each replica's staged `in.protocol` differs only in its `velocity ... create` seed. It is therefore its own hashed, git-committed snapshot, with no shared mutable state.
  - Replica 1 keeps the protocol's own seed; the others are spread deterministically (`analysis.stats.replica_seeds`).
- **The group summary** is recomputed whenever a replica finishes (locally) or is fetched (from a cluster), with the `analysis.stats` rules:
  - drop the first 25 % of the production stage;
  - per replica, the block-averaged SE (the largest over block lengths that leave at least 5 blocks);
  - the group value is the mean of the replica means. Its SE is the larger of the between-replica SE and the propagated block SEs.
- **Replicas share the box** (data file) and differ in velocities.
  - The Phase 1.5/2 benchmarks also repacked the box per replica (different Packmol seeds). That remains possible by hand, but it is not the default, because the box is a project file the user may have edited.
