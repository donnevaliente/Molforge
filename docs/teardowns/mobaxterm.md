# Teardown: MobaXterm

**Licence:** proprietary freeware (Home edition) and a paid Professional edition, by Mobatek. MolForge copies **no code, icons or assets**. It re-implements generic interaction ideas (session tree, tabbed terminal, SFTP side panel) that are common to many tools (PuTTY, WinSCP, Termius, VS Code Remote).

**Sources and caveat:** MobaXterm is **not installed** here. Its website (`mobaxterm.mobatek.net`) **failed DNS resolution** twice from this machine during Phase 0. An archive.org fetch was also blocked. A web search **partially verified** the teardown:

- "Follow terminal folder" exists in the Home edition. The vendor labels it *experimental*, and it has known failure modes: it stops following after tab switches (the workaround is `cd .`), and shell multiplexers such as byobu break it. Sources: [Home edition release notes](https://mobaxterm-en.mobatek.net/download-home-edition.html), [portablefreeware forum](https://portablefreeware.com/forums/viewtopic.php?p=64049), and Stack Overflow Q&A mirrored at [kiwix 72193255](https://kiwix.lema.org/stackoverflow.com_en_all_2023-11/questions/72193255/mobaxterm-follow-terminal-folder-doesn-t-work) and [kiwix 41830936](https://kiwix.lema.org/stackoverflow.com_en_all_2023-11/questions/41830936/mobaxterm-follow-terminal-folder-stfp-and-byobu).
- Professional adds the Customizer and support. One secondary source ([G2](https://www.g2.com/products/mobaxterm)) gives a price of about US$69 per user.
- The rest of the teardown comes from widely documented behaviour. **Re-verify it against the vendor pages before Phase 2.**

**Lesson for MolForge:** cwd-following through output scraping is fragile. We use explicit OSC 7 cwd reports from a shell hook and fall back to a manual "sync to terminal folder" button.

## 1. Core features
- **Session manager:** a tree of saved sessions in folders. Session types are SSH, SFTP, RDP, VNC, Telnet, serial, Mosh and others. Per-session settings cover host, port, user, private key, X11 forwarding, compression, start-up macro, terminal font and colours.
- **SSH gateway / jump host** setting per session, and an **SSH tunnel** manager (local/remote/dynamic forwards) as a separate GUI.
- **Tabbed terminals** with split panes (2×2) and **multi-execution** (type into several terminals at once).
- **SFTP side panel (the signature feature):** when an SSH session opens, a file browser docks on the left over the *same* connection. With **"follow terminal folder"** on, it tracks the shell's `cwd`. You can drag-drop files to and from the desktop or Explorer, and download, upload, delete, rename and set permissions.
- **Remote edit:** double-click a remote file to open it in the built-in editor or an external one. On save, the tool **detects the change and uploads it back**.
- A **remote monitoring bar** shows CPU, RAM, disk, network and the user count for the remote host.
- An integrated X11 server, local Cygwin-style Unix tools, macros (recorded keystrokes) and a **password manager** (stores passwords, optionally behind a master password).
- Home vs Professional: Home limits the number of saved sessions and tunnels. Professional removes the limits, adds customisation and is licensed per user.

## 2. Data model
- A **session** is a flat record: type, host, port, user, auth method, key path, gateway, options. It is persisted in a `.ini`-style config file. Passwords are kept separately, in the credential store.
- Each connection holds one SSH transport, multiplexed into **channels**: a shell (PTY), SFTP and port forwards. This is why the SFTP panel needs no second login, which matters with 2FA/Duo.

## 3. Interaction patterns
- Double-click a session to open a tab and connect. Keyboard-interactive auth prompts (Duo push or passcode, OTP) appear inline in the terminal.
- File operations are drag and drop, with transfers queued in a status area.
- Terminal right-click menus: copy/paste, *open SFTP here*, *save output*.
- Everything is reachable from a dense ribbon of buttons. This is powerful, but **visually cluttered**.

## 4. File formats
- `MobaXterm.ini`: sessions encoded as one line per session with `%`-separated fields. It is proprietary and not meant to be read by people.
- Standard OpenSSH keys and PuTTY `.ppk` keys. It can import PuTTY sessions.

## 5. Copy vs improve
| Copy (idea) | Improve in MolForge |
|---|---|
| Session tree + one SSH transport multiplexed into shell + SFTP channels | Same, with **asyncssh**. One login (one Duo push) serves the terminal, SFTP, `squeue` polling and log tailing. ControlMaster-like reuse with keep-alive |
| SFTP panel follows the terminal `cwd` | Same (via OSC 7 or a `PROMPT_COMMAND` hook). We also add a **dual-pane** local↔remote view and **synced folders** (project dir ↔ `$SCRATCH/molforge/<project>`) with checksum-based diff and conflict prompts |
| Remote edit with auto-upload on save | Same, using MolForge's own editor (syntax-highlighted LAMMPS/SLURM). Edits are conflict-checked against the remote mtime and hash |
| Jump host / gateway | Same (`ProxyJump` chains) and it **imports `~/.ssh/config`** so existing setups work at once |
| Password manager | Use the **OS keyring** (Windows Credential Manager / macOS Keychain / Secret Service). Nothing goes in our own files |
| Remote monitoring bar | Swap it for a **cluster-aware** bar: queue position, fair-share, partition load (`sinfo`), quota (`lfs quota` / `quota`) |
| Generic terminal tool | We are **job-aware**: SLURM/PBS script generator, submit → monitor → fetch, and a provenance DB. The terminal is the escape hatch, not the main workflow |
| Weak points to avoid | Ribbon clutter, a proprietary session format, and no notion of "jobs". MolForge uses a calm sidebar, `sessions.toml` (human-editable, no secrets) and a job model |

## 6. REA status
REA was **not applied** to MobaXterm: it isn't installed on this machine, and it is proprietary freeware whose licence the brief tells us to respect. Decompiling it would go beyond "public documentation, open-source code and observed behaviour". This teardown stays documentation-based, as marked at the top. The closest REA-verified evidence for the same feature set is OVITO's libssh usage (`ovito.md` §6): keyboard-interactive and known-hosts handling inside a scientific desktop app.
