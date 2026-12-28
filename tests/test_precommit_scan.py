"""The pre-commit scan (ADR-0056 D1): secrets and private names in staged lines stop a commit."""
from __future__ import annotations

import importlib.util
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("precommit_scan", ROOT / "scripts" / "precommit_scan.py")
scan_mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(scan_mod)


def test_secrets_and_private_names_are_found_and_ordinary_code_is_not():
    private = [re.compile("examplecluster", re.I)]
    lines = [("a.py", 1, 'key = "' + "hf_" + "A" * 34 + '"'),
             ("a.py", 2, "-----BEGIN OPENSSH " + "PRIVATE KEY-----"),
             ("b.md", 7, "submit on ExampleCluster with your account"),
             ("c.py", 3, "password = get_password(prompt)"),       # a call, not a literal: fine
             ("c.py", 4, "x = 980123 * 2")]
    found = scan_mod.scan(lines, ["src/x.py", "config/.env", "keys/id_ed25519"], private)
    assert any("a.py:1: Hugging Face token" in f for f in found)
    assert any("a.py:2: private key" in f for f in found)
    assert any("b.md:7: private name" in f for f in found)
    assert any("config/.env" in f for f in found) and any("id_ed25519" in f for f in found)
    assert not any(f.startswith("c.py") for f in found)
    assert not any("src/x.py" in f for f in found)
