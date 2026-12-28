# ADR-0018: Generic "Add Cluster" onboarding and auto-detected cluster profiles

**Status:** Accepted 2026-11-15. This records the design only. The build is in **Phase 2**.

**Context.** The setup must be generic, not tied to the user's cluster. Nothing is hard-coded, and everything is entered through the GUI.

**Decision. An "Add Cluster" sheet** (design-system §4 *Sheet*) with these steps:

1. **Connection:** host, port (22), username, optional **jump host** (its own host, port and user; it can chain), and the scheduler (**SLURM / PBS**, or *Detect*).
2. **Authentication:**
   - **Generate an ed25519 key** with asyncssh (`asyncssh.generate_private_key('ssh-ed25519')`). The key is saved to `~/.ssh/molforge_<alias>_ed25519` with an optional passphrase; the passphrase is stored in the OS keyring.
   - **or import an existing key**, or use the SSH agent.
   - **Install the key** with an `ssh-copy-id` equivalent: one password and MFA login, then append the public key to `~/.ssh/authorized_keys` idempotently (check for it first; `chmod 700 ~/.ssh`, `600 authorized_keys`), then verify with a key-only login.
3. **MFA/Duo** through **keyboard-interactive** prompts relayed verbatim into a native dialog (for example "Passcode or option (1-3)"). Then **one persistent multiplexed connection** per host per session (ADR-0009): the shell, SFTP, polling and log tails all reuse it. Keep-alives run every 30 s, and the user is prompted again only after a real disconnect.
4. **Credentials** are only ever stored in the OS **keyring** (Windows Credential Manager here). `hosts.toml` holds no secrets.
5. **Auto-detection** runs right after the first connection, as read-only commands. Each one is optional and failures are shown, not fatal.

   | Probe | Command | Saved as |
   |---|---|---|
   | Scheduler and version | `sinfo --version`, `sbatch --version`; else `qstat --version` / `pbsnodes --version` | `scheduler`, `scheduler_version` |
   | Partitions and queues | `sinfo -h -o "%P\|%l\|%D\|%c\|%m\|%G"` / `qstat -Q` | partitions with walltime limit, nodes, CPUs, memory, GRES |
   | GPU nodes | `sinfo -h -N -o "%N\|%G\|%P"` filtered on `gpu` GRES / `pbsnodes -a` resources | GPU partitions, GPU types and counts |
   | Modules | `module -t avail 2>&1` (Lmod and Tcl), filtered for `lammps`, `cuda`, `amber`/`ambertools`, `openmpi`/`intel-mpi`, `python`/`anaconda`/`miniforge` | candidate module lines |
   | LAMMPS capabilities | for a chosen LAMMPS module: `module load …; lmp -h` (parsed exactly like the local binary, ADR-0007) | packages, accelerators, GPU API, `pair_style mace`/`mliap` support |
   | Paths | `echo $HOME $SCRATCH $WORK`, `df -h`, `quota`/`lfs quota` where available | default remote work directory |

6. **Review and save:** the detected values are shown in an editable form, then saved as a **cluster profile** in `~/.molforge/clusters/<alias>.toml`. The profile is human-editable and re-detectable at any time. Job script templates (ADR-0009) are rendered from this profile.

**Consequences.**
- Every cluster-specific value lives in a profile the user owns.
- Tests use a **mock SSH server** (asyncssh server fixtures) with canned SLURM and PBS outputs.

## Implementation note (Phase 2, 2026-11-15)
- **Code:** `core/remote/` (profile, secrets, connection, keys, detect, scheduler, jobs) and `gui/remote_ui.py` (the Add Cluster sheet, the cluster list and the GUI prompter). CLI: `molforge cluster add|detect|record|list`, `submit`, `jobs --refresh` and `fetch`.
- **Host keys:**
  - trust on first use: the fingerprint is shown and confirmed;
  - keys are stored in MolForge's own `~/.molforge/known_hosts` (the user's `~/.ssh/known_hosts` is never modified);
  - a **changed key is refused**, never offered.
- **Key installation uses SFTP** (mkdir `~/.ssh` 0700, idempotent append, `authorized_keys` 0600), not shell commands. Verification is a fresh **publickey-only** sign-in. A stored password can't mask a broken key.
- **Probes** run through `bash -lc` (so that `module` works).
- **`molforge cluster record <alias>`** saves the raw probe outputs so a first real connection can become test fixtures. Until then, the remote path is **mock-verified only**: `tests/mock_cluster.py` is a real asyncssh server with keyboard-interactive MFA, SFTP and fake SLURM/PBS in their documented formats.
- **Tests never touch** the real home, `~/.ssh` or Credential Manager (`MOLFORGE_HOME`, `MOLFORGE_SSH_DIR`, an in-memory keyring).

## Amendment (2026-11-16: job folder; QM set-up)
- **Job folder:** detection orders writable candidates with a work or project area first and scratch last, since scratch is commonly purged. Home is used only when nothing else is writable. A profile that ends up on scratch gets a note. An existing choice in a profile is never overwritten.
- **`qm_setup`:** optional shell lines that put ORCA on PATH inside a job. They are supplied by the user (MolForge does not probe for them) and are used only by QM job bundles.
