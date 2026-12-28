"""Credentials in the OS keyring only (Windows Credential Manager here; ADR-0018 §4).

Nothing secret is ever written to a profile, a log or the job database. Tests install an in-memory
keyring backend (``keyring.set_keyring``) so they never touch the real credential store.
"""
from __future__ import annotations

import keyring
from keyring.errors import PasswordDeleteError

from ..home import check_keyring

SERVICE = "MolForge"


def _key(alias: str, kind: str) -> str:
    return f"{alias}:{kind}"            # kind: "key-passphrase" | "password"


def get(alias: str, kind: str) -> str | None:
    check_keyring(keyring.get_keyring())         # a guarded process may use only an isolated store (core.home)
    return keyring.get_password(SERVICE, _key(alias, kind))


def put(alias: str, kind: str, secret: str) -> None:
    check_keyring(keyring.get_keyring())
    keyring.set_password(SERVICE, _key(alias, kind), secret)


def delete(alias: str, kind: str) -> None:
    check_keyring(keyring.get_keyring())
    try:
        keyring.delete_password(SERVICE, _key(alias, kind))
    except PasswordDeleteError:
        pass


def backend_name() -> str:
    k = keyring.get_keyring()
    return f"{type(k).__module__}.{type(k).__name__}"
