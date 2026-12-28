"""An OpenSSH client config for the user's own shell on this PC (the "This PC" terminal, 2026-11-20).

The cluster terminal is a shell *on* the cluster, so commands that start on the PC (``scp`` up, ``scp`` back,
``ssh host "squeue"``) cannot run there. The local terminal runs them, and this file lets them use the same
settings as MolForge's own connection: one ``Host <alias>`` block per cluster profile (host name, user, port, key,
jump hosts), so ``scp -r job mycluster:/work/...`` works as typed. The local shell passes it with ``-F``; because
``-F`` replaces ``~/.ssh/config``, that file is included at the end when it exists, so the user's own hosts still
work. MolForge's ``known_hosts`` comes first in ``UserKnownHostsFile``, so a host key already confirmed in MolForge
is not asked again, and ``~/.ssh/known_hosts`` second.

It contains no secret: a key's passphrase stays in the OS keyring and OpenSSH asks for it itself. MolForge only
writes the file; the user's shell is what connects.
"""
from __future__ import annotations

import re
from pathlib import Path

from .profile import ClusterProfile, known_hosts_file, list_profiles, molforge_home, ssh_dir

_SAFE = re.compile(r"^[A-Za-z0-9_.@%+:\[\]-]+$")      # host names, user names: nothing that ends a config line


def _path(p) -> str:
    """A path both Windows OpenSSH and Git Bash's (MSYS) OpenSSH read: forward slashes, always quoted."""
    return '"' + str(p).replace("\\", "/") + '"'


def _safe(v: str) -> bool:
    return bool(v) and bool(_SAFE.match(v))


def host_block(p: ClusterProfile) -> list[str]:
    """The ``Host`` block for one profile, or a comment saying why it was left out."""
    if not (_safe(p.host) and _safe(p.user)):
        return [f"# {p.alias}: left out (host or user name has characters an ssh config line cannot hold)"]
    out = [f"Host {p.alias}", f"    HostName {p.host}", f"    User {p.user}"]
    if p.port and int(p.port) != 22:
        out.append(f"    Port {int(p.port)}")
    if p.auth == "key" and p.key_path:
        out += [f"    IdentityFile {_path(p.key_path)}", "    IdentitiesOnly yes"]
    hops = []
    for h in p.jump:
        if not (_safe(h.host) and (not h.user or _safe(h.user))):
            return [f"# {p.alias}: left out (a jump host name has characters an ssh config line cannot hold)"]
        hops.append((f"{h.user}@" if h.user else "") + h.host + (f":{int(h.port)}" if h.port and h.port != 22 else ""))
    if hops:
        out.append(f"    ProxyJump {','.join(hops)}")
    out.append("    ServerAliveInterval 60")
    return out


def ssh_config_text(profiles: list[ClusterProfile], known_hosts: Path, user_config: Path | None) -> str:
    lines = ["# Written by MolForge for its This PC terminal (core/remote/sshconfig.py). It is rewritten each time",
             "# a terminal opens: edit the cluster in MolForge (Run > Clusters), or put your own hosts in",
             "# ~/.ssh/config, which is included at the end.", ""]
    for p in profiles:
        lines += host_block(p) + [""]
    lines += ["Host *", f"    UserKnownHostsFile {_path(known_hosts)} {_path(ssh_dir() / 'known_hosts')}"]
    if user_config is not None and user_config.exists():
        lines += ["", f"Include {_path(user_config)}"]
    return "\n".join(lines) + "\n"


def config_file() -> Path:
    return molforge_home() / "ssh_config"


def write_ssh_config(profiles: list[ClusterProfile] | None = None) -> Path:
    """(Re)write the config from the saved cluster profiles and return its path."""
    profs = list_profiles() if profiles is None else profiles
    f = config_file()
    f.parent.mkdir(parents=True, exist_ok=True)
    text = ssh_config_text(profs, known_hosts_file(), ssh_dir() / "config")
    f.write_bytes(text.encode("utf-8"))        # LF endings: OpenSSH on both sides reads them
    return f
