"""Pre-commit scan (ADR-0056 D1): refuse a commit whose added lines hold a secret or a private name.

Checks the staged changes (``git diff --cached``):

* **Secrets:** private-key blocks, GitHub / Hugging Face / AWS / Slack tokens, passwords assigned in code, and
  files that are secrets by name (``.env``, ``id_rsa``, ``*.pem``, ``credentials.json``, keyring dumps).
* **Private names:** one regular expression per line in ``.git/info/privacy-patterns`` (cluster host names,
  allocation accounts, user names, local paths). That file lives inside ``.git`` and is never committed, so the
  patterns themselves stay private; without it only the secret checks run (with a note).
* **gitleaks**, when it is on PATH, as a second opinion (``gitleaks protect --staged``).

Install as the repository's pre-commit hook:  python scripts/precommit_scan.py --install
Run by hand on what is staged:                 python scripts/precommit_scan.py
A finding stops the commit; a false positive is fixed by rewording, or by ``git commit --no-verify`` once you are
sure (the hook prints what it matched).
"""
from __future__ import annotations

import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SECRETS = {
    "private key": re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----"),
    "GitHub token": re.compile(r"\b(ghp|gho|ghu|ghs|ghr)_[A-Za-z0-9]{30,}|\bgithub_pat_[A-Za-z0-9_]{40,}"),
    "Hugging Face token": re.compile(r"\bhf_[A-Za-z0-9]{30,}"),
    "AWS access key": re.compile(r"\b(AKIA|ASIA)[0-9A-Z]{16}\b"),
    "Slack token": re.compile(r"\bxox[abprs]-[A-Za-z0-9-]{10,}"),
    "Anthropic/OpenAI key": re.compile(r"\bsk-(ant-)?[A-Za-z0-9_-]{32,}"),
    "password in code": re.compile(r"(?i)\b(password|passwd|passphrase|secret|token)\s*[:=]\s*['\"][^'\"\s]{8,}['\"]"),
}
SECRET_FILES = re.compile(r"(^|/)(\.env(\..+)?|id_(rsa|dsa|ecdsa|ed25519)|.+\.pem|.+\.p12|.+\.pfx|credentials\.json|"
                          r"\.netrc|keyring.*\.cfg|settings\.local\.json)$", re.I)
ALLOW = re.compile(r"precommit_scan")          # this file names the patterns it looks for


def patterns_file() -> Path:
    return ROOT / ".git" / "info" / "privacy-patterns"


def private_patterns() -> list[re.Pattern]:
    f = patterns_file()
    if not f.is_file():
        return []
    out = []
    for ln in f.read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if ln and not ln.startswith("#"):
            out.append(re.compile(ln, re.I))
    return out


def staged_added() -> list[tuple[str, int, str]]:
    """(file, line number, text) of every added line in the staged diff."""
    diff = subprocess.run(["git", "diff", "--cached", "-U0", "--no-color", "--text"], cwd=ROOT, capture_output=True,
                          text=True, encoding="utf-8", errors="replace").stdout
    out, f, n = [], None, 0
    for ln in diff.splitlines():
        if ln.startswith("+++ "):
            f = ln[6:] if ln.startswith("+++ b/") else None
        elif ln.startswith("@@"):
            m = re.search(r"\+(\d+)", ln)
            n = int(m.group(1)) if m else 0
        elif ln.startswith("+") and f:
            out.append((f, n, ln[1:]))
            n += 1
    return out


def staged_files() -> list[str]:
    r = subprocess.run(["git", "diff", "--cached", "--name-only", "--diff-filter=AR"], cwd=ROOT, capture_output=True,
                       text=True)
    return [x for x in r.stdout.splitlines() if x]


def scan(lines, files, private) -> list[str]:
    found = []
    for f in files:
        if SECRET_FILES.search(f):
            found.append(f"{f}: a secrets file by its name")
    for f, n, text in lines:
        if ALLOW.search(f):
            continue
        for what, rx in SECRETS.items():
            if rx.search(text):
                found.append(f"{f}:{n}: {what}")
        for rx in private:
            if rx.search(text):
                found.append(f"{f}:{n}: private name ({rx.pattern}): {text.strip()[:100]}")
    return found


def gitleaks() -> list[str]:
    exe = shutil.which("gitleaks")
    if not exe:
        return []
    r = subprocess.run([exe, "protect", "--staged", "--no-banner", "--redact"], cwd=ROOT, capture_output=True,
                       text=True)
    return [] if r.returncode == 0 else [f"gitleaks: {ln}" for ln in (r.stdout + r.stderr).splitlines() if ln][:20]


def install() -> Path:
    hook = ROOT / ".git" / "hooks" / "pre-commit"
    py = Path(sys.executable).as_posix()
    hook.write_text(f'#!/bin/sh\nexec "{py}" "{(ROOT / "scripts" / "precommit_scan.py").as_posix()}"\n',
                    encoding="utf-8", newline="\n")
    hook.chmod(0o755)
    return hook


def main(argv: list[str]) -> int:
    if "--install" in argv:
        print(f"installed {install()}")
        if not patterns_file().is_file():
            print(f"add your private patterns, one regular expression per line, to {patterns_file()}")
        return 0
    private = private_patterns()
    found = scan(staged_added(), staged_files(), private) + gitleaks()
    if not private:
        print(f"precommit_scan: no {patterns_file().relative_to(ROOT)}; only secrets were checked", file=sys.stderr)
    if found:
        print("Commit stopped: the staged changes hold what looks like a secret or a private name:", file=sys.stderr)
        for x in found:
            print("  " + x, file=sys.stderr)
        print("Reword or unstage it. If it is a false positive, commit with --no-verify.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
