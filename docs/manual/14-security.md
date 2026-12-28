# 14. Security

MolForge opens files that other people made, signs in to your cluster account, and runs programs on your PC. This
chapter explains what MolForge does to keep that safe, what it asks you, and what to do when it stops something.

Contents: [14.1 What is protected](#141-what-is-protected) ·
[14.2 Files that run code](#142-files-that-run-code) ·
[14.3 Cluster sign-in](#143-cluster-sign-in) ·
[14.4 Job bundles and results](#144-job-bundles-and-results) ·
[14.5 Cleaning up on the cluster](#145-cleaning-up-on-the-cluster) ·
[14.6 When something fails](#146-when-something-fails) ·
[14.7 Checking a MolForge download](#147-checking-a-molforge-download) ·
[14.8 For developers: the pre-commit scan](#148-for-developers-the-pre-commit-scan)

## 14.1 What is protected

| Risk | What MolForge does | Section |
|---|---|---|
| A project or model file from someone else runs code on your PC | Edited analysis scripts and ML model files run only after you trust them; plugins only after you enable them | §14.2, §12.4 |
| Someone impersonates your cluster | The server's host key is pinned on first connection; a changed key is refused | §14.3 |
| Your password or key passphrase is stored in a file | They are kept in your system's keyring (Windows Credential Manager, macOS Keychain), never in a project | §14.3 |
| A job bundle carries a key or token to the cluster | Export stops if a bundle holds a private key, a token or a secrets file | §14.4 |
| Other users on the cluster read your jobs | Job folders and their outputs are readable by you only | §14.4 |
| A fetch fills your disk, or writes outside the project | A size limit, a free-space check and a check on every file name, before anything is copied | §14.4 |
| A job's inputs were changed on the cluster without your knowing | Inputs are compared with what was sent, and differences are flagged on import | §14.4 |
| A damaged file or a failing tool takes down the window | Each task fails on its own, with a message; the rest of the window keeps working | §14.6 |
| A tampered download of MolForge or of a tool | Every tool MolForge downloads is checked against a pinned SHA-256; MolForge packages come with a checksum | §14.7 |

## 14.2 Files that run code

Two kinds of file run Python code when MolForge opens them:

- **An edited analysis script.** A pipeline saved from the Analyze page (`analysis/analysis_<name>.py`) is a list of
  modifiers with fixed settings. MolForge reads it without running it. Once a script is edited into anything else
  (loops, variables, functions; §9.7), MolForge has to run it as Python to get its pipeline.
- **An ML model file.** MACE models (`.model`) and fairchem checkpoints such as UMA (`.pt`) are PyTorch pickles,
  and loading a pickle can run code stored in it.

MolForge runs such a file only when its SHA-256 is on **your trusted list**, `~\.molforge\trusted_files.json`. The
list belongs to you, not to a project, so a project copied from someone else can't vouch for its own scripts.
These files are trusted without a question:

| File | Why it is trusted |
|---|---|
| A pipeline MolForge saved for you | MolForge wrote it |
| A model from the Potential Manager's catalogue (MACE-MP-0b3, MPA-0, OMAT-0, OFF24) | it matches the hash MolForge pins, or comes from the model's official address |
| A model MolForge fine-tuned for you (§4.13) | MolForge trained it |

Anything else asks first. When you open an edited script on the Analyze page, or import a model file in the
Potential Manager, MolForge shows the file's path, its SHA-256 and what trusting it means. For a script, **Show
Details** shows its first lines.

- **Run Script** or **Load Model** adds the file to your list and goes on.
- **Cancel** (the default) leaves it untouched. The status line says the file was not opened.

Trust only files you wrote yourself or got from someone you trust. If you change a trusted file, its hash changes
and MolForge asks again.

On the command line, an untrusted file stops the command with exit code 2 and the same explanation. Add `--trust`
to run it and put it on your list:

```
molforge analyse . my_loop_pipeline --trust
molforge render . my_loop_pipeline --image frame.png --trust
molforge potential-assign . my_model.model --trust
```

To see or change your list:

```
molforge trusted                       # every trusted file: hash, kind, when, why, path
molforge trusted --remove 3f9a2c41d0b7  # take one off (at least 12 characters of its hash); MolForge asks again
```

Plugins follow the same idea with their own list: each starts disabled, and a changed plugin is disabled again until
you enable it (§12.4).

## 14.3 Cluster sign-in

**Host keys.** The first time MolForge connects to a cluster, it shows the server's host-key fingerprint in **Trust
This Server?**. Compare it with the one your cluster's documentation or administrators publish before you accept.
MolForge then keeps the key in its own file, `~\.molforge\known_hosts`.

If the key ever changes, MolForge refuses to connect and says **The host key ... has CHANGED**. It never accepts a
changed key for you. A changed key can mean the cluster was reinstalled, or that someone is intercepting the
connection. Ask the cluster's administrators. Only once they confirm the change, delete the cluster's old line from
`~\.molforge\known_hosts` and connect again.

**Passwords and passphrases** you choose to remember go to your system's keyring, under the cluster profile's
name. Nothing secret is written to a project, a bundle or a log. Duo and other prompts during sign-in are asked
each time and never stored.

## 14.4 Job bundles and results

**At export.** Before a bundle is finished, MolForge checks every file in it. Export stops if it finds:
- a private key (`id_rsa`, `id_ed25519`, `.pem`, `.ppk` and the like);
- a GitHub or Hugging Face token;
- a secrets file such as `.env` or `credentials.json`.

The message names the file. Remove it from the job's files and export again.

Each bundle also gets `.molforge_inputs.json`, the SHA-256 of every file it sends.

**On the cluster.** `submit.sh` makes the job folder readable by you only before it submits (`chmod go-rwx`, and
`umask 077` so the job's outputs are too). This works however the bundle got there: uploaded by MolForge or copied
by you with `scp`.

**At fetch.** Before copying anything, MolForge checks three things:

| Check | Default | If it fails |
|---|---|---|
| Size of what would be copied | 20 GB per job | Nothing is copied; the message lists the largest files |
| Free space on this PC | what would be copied + 1 GB | Nothing is copied |
| File names | inside `results/<job id>/` | Nothing is copied (a name with `..` or a drive letter is refused) |

Symbolic links on the cluster are never followed, and checkpoints stay there unless you ask for them (§8.8).

To fetch a job above the limit:

```
molforge fetch "C:\...\my_project" 20261226-142124-6503c8 --max-gb 60
```

or set the environment variable `MOLFORGE_FETCH_MAX_GB`. The window uses the same limit.

**At import.** MolForge compares the job's input files with `.molforge_inputs.json`. If any differ, for example
because you edited `in.protocol` on the cluster, the import still goes ahead, but the job's checks show a warning
naming the files. If you didn't make that change, find out who did before you trust the results.

## 14.5 Cleaning up on the cluster

Finished job folders stay on the cluster until you remove them. MolForge removes one only when you ask:

```
molforge cluster clean "C:\...\my_project" 20261226-142124-6503c8          # lists what would be removed
molforge cluster clean "C:\...\my_project" 20261226-142124-6503c8 --yes    # removes it
```

Without `--yes`, nothing is removed. Removal is refused unless all of these hold:
- the folder is the job's own: named after the job, directly inside the profile's job area;
- the job has finished on the cluster (its exit marker exists);
- every file except checkpoints is already copied to `results/<job id>/` here.

The listing names any checkpoints, which exist only on the cluster: once they're removed, the job can't be continued.

## 14.6 When something fails

A force field that refuses a molecule, a damaged structure file or a crashing external program ends **that task
only**. The task's panel and **Activity** show what failed and why, and the rest of the window keeps working.
Damaged structure files get a plain message, for example "`ethanol.sdf`: not a readable SDF file; it may be
damaged, cut short or of another format". A file with impossible coordinates is refused as "coordinates that are
not numbers".

Every error is also written to the log, `~\.molforge\logs\molforge.log`. If MolForge itself dies, a crash record goes
to `~\.molforge\logs\crash.log`. **Help › Report a Problem…** collects both into a report you can read before you
send it.

## 14.7 Checking a MolForge download

Every MolForge package comes with a `.sha256` file beside it. To check a download, put both in one folder:

| System | Command | Correct when |
|---|---|---|
| Windows (PowerShell) | `Get-FileHash MolForge-<version>-setup.exe -Algorithm SHA256` | the hash equals the one in `MolForge-<version>-setup.exe.sha256` |
| macOS | `shasum -a 256 -c MolForge-<version>-macos-arm64.dmg.sha256` | it prints `OK` |
| Linux | `sha256sum -c MolForge-<version>-linux-x86_64.tar.gz.sha256` | it prints `OK` |

Packages are code-signed once MolForge's certificates are in place. Until then, Windows shows "unknown publisher"
and macOS asks you to allow the app in **System Settings › Privacy & Security**. Check the checksum first.

The tools MolForge downloads for you (pixi and the packages in its lock file, Ketcher, MolForge's tool packs) are
checked against pinned SHA-256 hashes. A download that doesn't match is refused.

## 14.8 For developers: the pre-commit scan

If you work on MolForge's source, install the scan that checks every commit:

```
.venv\Scripts\python.exe scripts\precommit_scan.py --install
```

Before each commit it checks the staged lines for secrets:
- private keys;
- GitHub, Hugging Face, AWS and Slack tokens;
- passwords written into code;
- files that are secrets by name.

It also checks for your own private names: cluster host names, allocation accounts, user names, local paths. You
list these as regular expressions, one per line, in `.git\info\privacy-patterns`. That file is inside `.git`, so
the names themselves are never committed. When gitleaks is installed, it runs as a second check.

A finding stops the commit and shows what matched. Reword it, or unstage the file. If you are sure it's a false
positive, commit with `git commit --no-verify`.
