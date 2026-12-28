# ADR-0009: Remote access (asyncssh, sessions, credentials, embedded terminal) ⚑

**Status:** Accepted 2026-11-15 (amended per user decisions, see *Amendment* below)

**Context.**
- We need SSH/SFTP, jump hosts, 2FA/Duo, keyring credentials, a tabbed terminal, dual-pane SFTP, and SLURM/PBS support.
- QTermWidget is Unix-only (it needs a PTY and has no Windows support).
- `pywinpty` (ConPTY) installs here.

**Decision.**
- **asyncssh** for everything remote. Reasons:
  - native `ProxyJump` chains (`tunnel=`);
  - keyboard-interactive auth, which is how Duo push and passcode prompts arrive;
  - an OpenSSH config parser;
  - agent and key support;
  - fast pipelined SFTP.
- **One authenticated connection per host is multiplexed** into the shell, SFTP, `squeue`/`qstat` polling and `tail -f`. That means one Duo prompt per session, with keep-alive and auto-reconnect that prompts again only when the connection is actually lost.
- **paramiko** stays as a fallback dependency only.
- **Sessions:**
  - `~/.molforge/hosts.toml` (human-editable, no secrets), plus a one-click import from `~/.ssh/config`;
  - per-cluster **profiles** (partitions, module lines, conda env, LAMMPS binary and its detected packages, scratch path, scheduler type).
- **Credentials:**
  - stored in `keyring` (Windows Credential Manager detected);
  - key passphrases are optionally cached for the session only;
  - 2FA prompts are shown in a native sheet that reuses the server's prompt text.
- **Terminal:** **xterm.js** (MIT, bundled locally, no CDN) in `QWebEngineView` via `QWebChannel`.
  - Remote shells use asyncssh PTY channels. Local shells use `pywinpty` on Windows and `pty` on POSIX.
  - The SFTP panel follows the terminal folder through OSC 7 cwd reports (a small, optional shell hook).
- **Schedulers:** a `SchedulerBackend` interface (`render_script`, `submit`, `status`, `cancel`, `history`) with SLURM and PBS/Torque implementations. Scripts are Jinja2 templates in the project, so they are editable. Local execution is just another backend.
- **Remote editing:** a temp copy is opened in the MolForge editor. On save it is uploaded, after checking that the remote mtime and sha are unchanged and prompting on conflict.

**Alternatives.**
- QTermWidget: not on Windows.
- Spawning system `ssh.exe` for the terminal: a second login per tab, which means extra Duo prompts.

**⚑ Sign-off:** asyncssh + xterm.js-in-QWebEngine.

## Amendment (2026-11-15, user decisions)
- Accepted as written. The generic **Add Cluster** flow (key generation and install, MFA, auto-detection, cluster profiles) is specified in **ADR-0018**.
- No cluster details are hard-coded; everything is entered through that form.

## Implementation note (Phase 2, 2026-11-15)
- **One `RemoteSession` per cluster per MolForge session** (`session_for`):
  - one asyncio loop thread;
  - commands serialised and one SFTP client, so few channels;
  - keep-alive every 30 s; a reconnect prompts again.
- **Prompts:** keyboard-interactive answers are capped at 3 attempts per connection (a wrong passcode makes the server re-issue the challenge). Prompts are marshalled to the UI thread; every remote call runs in a background task.
- **Job scripts** are Jinja2 templates (`core/remote/templates`, overridable per project in `templates/`), rendered LF-only into the staged job folder **before** hashing. The accelerator flags come from the **cluster's** detected LAMMPS. Before upload, every style the input uses is checked against the cluster's `lmp -h`.
- **Status order:** queue (`squeue` / `qstat -f`), then accounting (`sacct` / `qstat -x -f`), then the job's own `.molforge_exit` marker (accounting may be disabled).
- **Cluster jobs are never marked `interrupted` when MolForge closes.** Reopening a project asks each scheduler. The periodic poll (every 30 s) never opens a new connection, so it can't cause surprise MFA prompts.
- **Not built in Phase 2:** the embedded xterm.js terminal and the dual-pane SFTP browser (see `docs/phase2.md`).

## Implementation note (2026-11-16: minimal terminal and per-job file list)
This follows the user's decision of 2026-11-16: build a minimal version before Phase 3, and move the full two-pane SFTP browser with drag-and-drop to Phase 4/5.

- **Terminal:**
  - **Where it runs:** vendored xterm.js 5.5.0 and addon-fit 0.10.0 (MIT, npm integrity verified, SHA-256 pinned in `gui/assets/xterm/VENDORED.md`), in `QWebEngineView` + `QWebChannel`. The page loads nothing from the network.
  - **Connection:** each tab is a PTY channel (`create_process(term_type="xterm-256color", request_pty="force")`) on the **existing** authenticated connection (`RemoteSession.open_shell`). There is no second sign-in. The mock cluster's keyboard-interactive login count stays at 1 (test).
  - **Data:** output is passed as raw bytes (base64 over the channel) and decoded by xterm.js, so a multibyte character split across reads stays intact. Resizes go to the PTY. At most 4 shells per connection.
  - **Sign-in:** if the connection has dropped, the shell is opened from a worker task, and any sign-in goes through the pane's UI-thread `GuiPrompter`.
  - **Not built:** local shells (pywinpty) and the OSC 7 cwd-following SFTP panel; they come with the full browser.
- **Per-job file list** (Jobs view, beside the job history): browse the run folder and its sub-folders, never above them, with one `readdir` with attributes per folder. Actions:
  - **Download** into `results/<id>/`: chunked, with progress and Cancel in Activity, and never a partial file.
  - **Open Log:** a read-only tail viewer showing the last 4 MB.
  - **Open in Editor:** a read-only local copy in `.molforge/cache/remote/<id>/`, at most 20 MB. **Edits are not uploaded**, because the job's inputs are hash-locked (ADR-0010). This replaces the Decision's upload-on-save for now.
  - **Open Terminal Here.**
- **Verified only against the mock cluster.** Real Duo behaviour (one prompt for terminal + jobs + files) is on the real-cluster gate checklist (`docs/phase2_1.md`).

## Amendment (2026-11-16: job bundles; no automated cluster access)
User decision of 2026-11-16: AI agents get no access to the cluster, and the real-cluster test runs through a workflow the user drives.

- **Job bundle** (`core/remote/bundle.py`): a job can be exported instead of submitted. The bundle is the hash-locked snapshot plus `submit.sh` and a `README.txt` of literal commands. The job record has status `exported` and `"bundle": true` in its provenance.
- **Import results** reads a copied-back folder with no connection. Status order for such a job: exit marker, scheduler output (`CANCELLED`, `TIME LIMIT`), then "running".
- **MolForge never contacts a cluster on its own for a bundle job:** not on reopen, not on the poll, not on selection. Only an explicit Refresh in Remote Files does.
- **Offline mode** (`MOLFORGE_OFFLINE=1`): `RemoteSession` refuses non-loopback hosts. Tests and automated runs set it.
- **Diagnostics:** job scripts can write `molforge_env.txt` and `molforge_lmp_help.txt` on the compute node; Import results compares them with the profile. This replaces login-node probing where a build cannot start on the login node.
- The SSH features (submit, fetch, terminal, Remote Files) are unchanged and remain for the user.
