# ADR-0056: Security measures

**Status:** Accepted 2026-12-26 (user: A1 trusted scripts, A2 model-file warning, B fetch limits + hash check, C error
boundary, D1 pre-commit scans (CI checks when billing allows), E cluster-side defaults; D3 signed releases added the same day: checksums now, signing
steps wired in the release workflows and switched on once the user has the Apple Developer ID and a Windows
code-signing certificate). D3 changed 2026-12-28 (user): releases go out unsigned with checksums; see
**Release plan (2026-12-28)** below).
Proposed 2026-12-26.

## Context

MolForge runs on a researcher's own PC, opens files other people made (projects, structures, force fields, model
files), drives an HPC account over SSH, and runs external programs. Each of those is a way in. This record lists
what already protects them, what is missing, and a proposed order of work.

## Where it stands (checked in the code, 2026-12-26)

| Area | Protection now | Where |
|---|---|---|
| Cluster host keys | Pinned in MolForge's own `~/.molforge/known_hosts`; a changed key is refused, never auto-accepted | `core/remote/connection.py` |
| Cluster secrets | Passwords and key passphrases in the system keyring; the agent only if the profile says so | `core/remote/connection.py` |
| Downloaded tools | Every package and file pinned by version and sha256; tar archives extracted with `filter="data"` | `core/toolsetup.py` |
| Fetching results | Symbolic links on the cluster are skipped; folder depth limited | `core/remote/bundle.py` `_walk` |
| Plugins | New plugins disabled until approved (API v1, ADR-0036) | plugin loader |
| Formula fields | Analysis expressions parsed by an AST whitelist, not `eval` | `core/analysis/pipeline/expr.py` |
| Agents | No agent access to the cluster or the user's keys (standing rule) | — |

## Gaps

1. **Project analysis scripts run as code.** An analysis script that isn't in MolForge's declarative form is run
   with `exec` when the Analyze page or `molforge analyze` loads it (`core/analysis/pipeline/script.py:166`). A
   project folder from someone else can therefore run code on the PC when it's opened in Analyze.
2. **ML model files run code when loaded.** fairchem (and MACE) checkpoints are read with
   `torch.load(..., weights_only=False)` (`core/potentials/ase_worker.py:51, 74`), which runs code stored in the
   file. The docstring says so; the app doesn't tell the user.
3. **Fetched results have no size limit and aren't checked against what was sent.** A full cluster folder or a
   huge file fills the disk; nothing compares the bundle's input hash on the way back.
4. **A failing part can take down the whole app.** Force-field plugins, file readers and external tools sometimes
   raise errors the GUI doesn't catch (the force-field stress tests, 2026-12).
5. **Repository hygiene is manual.** The privacy scan before each commit is run by hand; there is no secret
   scanning or dependency vulnerability check in CI.
6. **Release packages aren't signed.** Windows and macOS packages carry no code signature or published checksums.
7. **Cluster-side folders:** permissions of job folders follow the cluster's umask; nothing removes a job's folder
   after a fetch; nothing checks that a bundle holds no key or password.

## Proposal

### A. Code that arrives in a file (⚑ a)

1. **Trusted scripts.** MolForge records a sha256 of every analysis script it writes or the user approves
   (`.molforge/trusted_scripts.json` in the project, plus a per-user list in `~/.molforge/` so a copied project
   isn't trusted by its own say-so). A script whose hash isn't on the user's list is shown before it runs: its
   path, its first lines and "This script runs as Python on this PC. Run it?" Declarative scripts keep running
   without a question, since they're parsed, not executed. The command line refuses an untrusted raw script unless
   `--trust` is given.
2. **Model files.** Known models (MACE MP-0b3/MPA-0/OFF24/OMAT-0, UMA-S 1.2.1) are pinned by sha256 and load
   without a question. Any other `.pt`/`.model` file is shown with its hash and "Model files can run code when
   loaded. Import only files from a source you trust." on import, once per file. Where the library allows it,
   MolForge tries `weights_only=True` first and falls back only after that confirmation.
3. **Plugins** keep the approval rule (ADR-0036); an approved plugin's hash is recorded, and a changed plugin file
   asks again.

### B. Results coming back (⚑ b)

1. **Limits on fetch:** a per-file and per-job size limit (default 20 GB per job; the largest fetched job so far
   is a CP2K run of about 10 GB, mostly three 3.6 GB restart files), with a clear message and an option to raise it for that job. Disk space is checked before
   downloading.
2. **Integrity:** the bundle's input hash (already written at export) is compared with the copy in the fetched
   folder; a mismatch is flagged in the import result, not refused (a job may have been edited by hand on
   purpose).
3. **Readers fail safely:** every parser of fetched or user files (LAMMPS logs, data files, dumps, CIF, frc, cube)
   raises a MolForge error with the file's name, never crashes the app (part of C).

### C. Failures stay in their task (⚑ c)

Every GUI task (force-field typing, charges, readers, external tools, plugins) runs behind one error boundary:
the error goes to the task's panel and the log with the file and step that failed, the rest of the app keeps
working, and a crash in a child process (ORCA, LAMMPS, the ASE worker) is reported as that tool's failure. This
extends the force-field stress-test work; tests feed broken inputs to each reader and plugin and check the app
survives.

### D. Repository and releases (⚑ d)

1. **Pre-commit hook:** the privacy scan (cluster names, allocations, paths, job numbers) and a secret scan
   (gitleaks) run on every commit.
2. **CI** (when GitHub billing allows): gitleaks on the history, `pip-audit` on the lock file, CodeQL for Python.
3. **Signed releases:** Windows packages signed (Authenticode), macOS packages signed and notarised, SHA-256
   checksums published with every release. Needs certificates: Apple Developer ID (99 USD/year) and a Windows
   code-signing certificate (or Azure Trusted Signing).

### E. Cluster side (⚑ e)

1. Job folders created `chmod 700` (owner only), bundles uploaded `600`.
2. An option to remove a job's cluster folder after a fetch that imported cleanly (off by default; a confirmation
   lists what is removed).
3. Export refuses a bundle that contains a private key, a keyring entry, or a file matching known secret patterns.

### F. Not proposed

- Sandboxing LAMMPS, ORCA or CP2K: they are the user's own trusted tools, and their inputs are written by MolForge.
- Encrypting project folders: that is the operating system's job (BitLocker, FileVault).
- The in-process console runs code by design; it stays as it is, opened only by the user.

## Order

A first (the only places where opening someone else's file runs code), then C (it ties in with the force-field
robustness work), then B, E, D. D3: SHA-256 checksums and the signing steps are built now; signing runs once the certificates exist.

## Decisions needed (⚑)

- **a.** Trusted-script list and model-file confirmation as above?
- **b.** Fetch limit 20 GB per job by default; hash mismatch flagged, not refused?
- **c.** One error boundary for all GUI tasks, with broken-input tests per reader and plugin?
- **d.** Pre-commit privacy + secret scan now; CI checks when billing allows; buy signing certificates for 1.0?
- **e.** Owner-only job folders; optional clean-up after fetch; secret check at export?

## Built (2026-12-26)

- **A1, A2:** `core/trust.py`: the person's list `~/.molforge/trusted_files.json` (per user only; a project's own
  files can't vouch for it). Raw analysis scripts and MACE/fairchem files (`Kind.runs_code`) need their SHA-256 on
  it, checked before a model is even inspected. Pipelines MolForge saves, pinned catalogue models and models MolForge
  fine-tuned are added as such. Window: a confirmation (Cancel by default) on the Analyze page and in the Potential
  Manager. Command line: `--trust` on `analyse`, `render`, `potential-assign`, and `molforge trusted [--remove]`.
  Plugins keep their own approvals by SHA-256 (A3 existed).
- **B1:** fetch refuses, before copying, more than 20 GB per job (`--max-gb`, `MOLFORGE_FETCH_MAX_GB`), less free
  disk than that + 1 GB, and any name with `..`, a drive or a backslash. Links and depth were already handled.
- **B2:** every bundle carries `.molforge_inputs.json` (SHA-256 of what it sends); import flags changed inputs as a
  warning in the job's checks.
- **C:** GUI tasks catch `BaseException` (a plugin's `sys.exit` ended no task before). Importer errors become
  `StructureImportError` with the file and the cause; non-finite coordinates are refused by name.
  `scripts/broken_input_sweep.py`: 11 formats × 12 kinds of damage + the valid file, each in its own process:
  first run 21 BUG / 0 CRASH / 0 HANG; after the fixes 0 / 0 / 0 (143 cases: 33 read, 110 refused). The force-field
  stress run (193 cases, 2026-12-22) had already shown no native crashes.
- **D1:** `scripts/precommit_scan.py --install`: secrets (keys, tokens, passwords in code, secret file names) and the
  person's private names from `.git/info/privacy-patterns` (never committed); gitleaks when installed.
- **D3:** `scripts/release_sign.py`: `<package>.sha256` always; signtool (Windows, `MOLFORGE_SIGN_PFX`) and codesign
  + notarytool (macOS, `MOLFORGE_SIGN_IDENTITY`, `MOLFORGE_NOTARY_PROFILE`) when configured, called by
  `build_installer.py` and `build_package.py`. No certificates yet: packages are unsigned and say so.
- **E1:** `submit.sh` sets `umask 077` and `chmod -R go-rwx` on the job folder. **E2:** `molforge cluster clean`
  (lists, `--yes` removes over SFTP) only for a finished job's own folder whose files are all copied here.
  **E3:** export refuses a bundle holding a private key, token or secrets file.
- Manual: Chapter 14 (Security); Chapter 11 regenerated.

## Release plan (2026-12-28)

User decision, replacing D3's bought certificates for now:

- **Unsigned packages with SHA-256 checksums.** Windows shows SmartScreen once (More info → Run anyway); macOS 15
  needs System Settings → Privacy & Security → Open Anyway; Linux shows nothing. The install page explains both
  steps and how to check a checksum. `scripts/release_sign.py` keeps writing `<package>.sha256`; the signing steps
  stay wired and off.
- **Where:** GitHub Releases (once the repository is public), each release archived on Zenodo for a DOI, and a pip
  package (a terminal install raises neither warning, which also suits locked-down university computers).
  conda-forge later.
- **Windows signing:** apply to the SignPath Foundation (free for open-source projects: public repository, OSI
  licence, CI builds) once the repository is public. The Windows step then changes from a .pfx file to SignPath's
  CI signing (CA certificates now need a hardware or cloud key, so a .pfx is no longer available anyway).
- **macOS signing:** the Apple Developer Program (99 USD/year) only if macOS users struggle with the warning.
- **When:** the user makes the repository public at about 80 % of the planned build and announces it (LinkedIn,
  conferences). A project website on space from the user's school follows when approved: downloads, documentation
  and features, in the manner of the LAMMPS and CP2K sites.
- **Before the repository goes public:** the history review in the GitHub release notes (one squashed history,
  fixtures generalised, no cluster or unpublished-model names).
