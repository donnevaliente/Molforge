"""The user manual as web pages (2026-12-03): docs/manual/*.md rendered to HTML for the browser."""
from __future__ import annotations

import json
import re
from urllib.parse import unquote

import pytest

from molforge.core import manual


def _tiny(root):
    (root / "img").mkdir(parents=True)
    (root / "img" / "a.png").write_bytes(b"\x89PNG\r\n\x1a\n")
    (root / "README.md").write_text("# The Manual\n\nSee [one](01-one.md) and [its part](01-one.md#12-a-part).\n",
                                    encoding="utf-8")
    (root / "01-one.md").write_text(
        "# 1. One\n\n## 1.1 First\n\nText with `code` and <script>alert(1)</script>.\n"
        "Packmol\nseed on two lines.\n\n## 1.2 A part\n\n| a | b |\n|---|---|\n| 1 | 2 |\n\n![pic](img/a.png)\n\n"
        "[web](https://example.org) [back](README.md#the-manual) [here](#11-first)\n\n## 1.2 A part\n",
        encoding="utf-8")
    return root


def test_pages_links_anchors_and_search(tmp_path):
    root = _tiny(tmp_path / "md")
    out = manual.build(root, tmp_path / "html")
    assert {p.name for p in out.iterdir()} >= {"index.html", "01-one.html", "style.css", "manual.js",
                                               "search-index.js", "img"}
    one = (out / "01-one.html").read_text(encoding="utf-8")
    idx = (out / "index.html").read_text(encoding="utf-8")
    assert 'href="01-one.html#12-a-part"' in idx                     # chapter links point at the pages
    assert 'id="11-first"' in one and 'id="12-a-part"' in one
    assert 'id="12-a-part-1"' in one                                 # a repeated heading: GitHub's -1
    assert 'href="index.html#the-manual"' in one and 'href="#11-first"' in one
    assert 'href="https://example.org" target="_blank"' in one
    assert "<script>alert" not in one and "&lt;script&gt;" in one     # raw HTML is text, not run
    assert "<table>" in one and 'src="img/a.png"' in one and (out / "img" / "a.png").is_file()
    assert 'aria-current="page"' in one and "1.1 First" in one       # the sidebar marks the chapter, lists its parts
    index = json.loads(re.search(r"= (.*);\s*$", (out / "search-index.js").read_text(encoding="utf-8"), re.S)[1])
    first = next(e for e in index if e["a"] == "11-first")
    assert first["p"] == "01-one.html" and first["c"] == "1. One"
    assert "Packmol seed on two lines" in first["x"]                 # words across a line break stay apart


def test_rebuilt_only_when_the_manual_changes(tmp_path):
    root = _tiny(tmp_path / "md")
    out = manual.build(root, tmp_path / "html")
    (out / "marker").write_text("x")
    manual.build(root, out)
    assert (out / "marker").exists()                                 # unchanged: the pages are reused
    (root / "01-one.md").write_text("# 1. One, changed\n", encoding="utf-8")
    manual.build(root, out)
    assert not (out / "marker").exists() and "changed" in (out / "01-one.html").read_text(encoding="utf-8")


def test_a_heading_opens_through_a_page_that_moves_there(tmp_path):
    root = _tiny(tmp_path / "md")
    out = manual.build(root, tmp_path / "html")
    assert manual.page_url(out, "01-one.md") == out / "01-one.html"
    assert manual.page_url(out, "README.md") == out / "index.html"
    go = manual.page_url(out, "01-one.md", "12-a-part")
    assert go.name == "go.html" and 'location.replace("01-one.html#12-a-part")' in go.read_text(encoding="utf-8")


def test_the_real_manual_builds_and_every_link_reaches_a_page_and_heading(tmp_path):
    root = manual.manual_dir()
    if root is None:
        pytest.skip("no docs/manual in this copy")
    out = manual.build(root, tmp_path / "html")
    pages = {p.name: p.read_text(encoding="utf-8") for p in out.glob("*.html")}
    ids = {n: set(re.findall(r'\sid="([^"]+)"', t)) for n, t in pages.items()}
    bad = []
    for name, t in pages.items():
        body = re.sub(r"<pre>.*?</pre>", "", t, flags=re.S)
        for href in re.findall(r'href="([^"]+)"', body):
            if re.match(r"[a-z]+:", href) or href.endswith(".css"):
                continue
            path, _, frag = href.partition("#")
            frag = unquote(frag)                          # a browser decodes the fragment (13.20's "Iβ" is %CE%B2)
            target = path or name
            if target.endswith(".html"):
                if target not in pages:
                    bad.append(f"{name}: {href} (no page)")
                elif frag and frag not in ids[target]:
                    bad.append(f"{name}: {href} (no heading)")
            elif not (out / target).exists():
                bad.append(f"{name}: {href} (no file)")
        for src in re.findall(r'src="(img/[^"]+)"', body):
            if not (out / src).exists():
                bad.append(f"{name}: {src} (no picture)")
    assert not bad, "\n".join(bad)
