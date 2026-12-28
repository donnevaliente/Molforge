"""The user manual as web pages (2026-12-03): docs/manual/*.md rendered to HTML that opens in the browser.

Help › User Manual used to show the Markdown in a Qt window that closed with MolForge. The pages built here open in
the default browser instead, so the manual stays open on its own, in tabs, beside MolForge or without it. They are
plain files (no server): a sidebar with the chapters and the current chapter's sections, a search box over every
section, and light and dark styles that follow the system.

The pages are built into a cache folder the user can write to and rebuilt only when the Markdown or the pictures
change. Markdown is read with markdown-it-py (MIT). Raw HTML in the Markdown is shown as text, not run.
"""
from __future__ import annotations

import hashlib
import html
import json
import os
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path

RENDERER = "2"                                     # bump when the page template changes: rebuilds every cache


def manual_dir() -> Path | None:
    """docs/manual of this MolForge checkout or of the installed app (which ships it), None when it is not there."""
    from molforge.core import tools
    d = tools.app_dir() / "docs" / "manual"
    return d if (d / "README.md").is_file() else None


def cache_dir() -> Path:
    """Where the built pages go: ``MOLFORGE_MANUAL_HTML``, else the MolForge home's ``cache/manual``
    (``~/.molforge/cache/manual``), beside the analysis cache."""
    if os.environ.get("MOLFORGE_MANUAL_HTML"):
        return Path(os.environ["MOLFORGE_MANUAL_HTML"])
    from molforge.core.home import molforge_home
    return molforge_home() / "cache" / "manual"


def slug(text: str) -> str:
    """The anchor GitHub (and VS Code's preview) give a Markdown heading: lower case, punctuation dropped, spaces to
    hyphens ("4.6 What it costs" -> "46-what-it-costs"). Links between chapters are written with these."""
    return re.sub(r"[^\w\- ]", "", text.strip().lower()).replace(" ", "-")


@dataclass
class Page:
    md: str                                         # 05-boxes.md
    title: str                                      # "5. Boxes"
    sections: list[tuple[int, str, str]] = field(default_factory=list)   # (level, text, anchor)

    @property
    def html(self) -> str:
        return "index.html" if self.md == "README.md" else self.md[:-3] + ".html"


def _md():
    from markdown_it import MarkdownIt
    return MarkdownIt("commonmark", {"html": False, "typographer": False}).enable(["table", "strikethrough"])


def _link(href: str) -> str:
    """A link in the Markdown, for the web pages: chapter.md[#x] -> chapter.html[#x]; the web and anchors as they are."""
    if re.match(r"[a-z][a-z0-9+.-]*:", href, re.I) or href.startswith("#"):
        return href
    path, sep, frag = href.partition("#")
    if path == "README.md":
        path = "index.html"
    elif path.lower().endswith((".md", ".markdown")):
        path = path.rsplit(".", 1)[0] + ".html"
    return path + sep + frag


def _plain(tokens) -> str:
    out = []
    for t in tokens:
        if t.type == "inline":
            out.append("".join(c.content if c.type in ("text", "code_inline") else " "
                               for c in (t.children or []) if c.type in ("text", "code_inline", "softbreak",
                                                                          "hardbreak")))
        elif t.type in ("fence", "code_block"):
            out.append(t.content)
    return " ".join(" ".join(out).split())


def render(md_text: str, page: str) -> tuple[str, Page, list[dict]]:
    """One chapter: its HTML body, its title and sections, and its search entries (one per section)."""
    md = _md()
    tokens = md.parse(md_text)
    info = Page(md=page, title=page)
    seen: dict[str, int] = {}
    entries: list[dict] = []
    cur = {"t": "", "a": "", "s": []}
    for i, t in enumerate(tokens):
        if t.type == "heading_open":
            raw = tokens[i + 1].content
            a = slug(raw)
            if a in seen:                           # GitHub's rule for a repeated heading: -1, -2, ...
                seen[a] += 1
                a = f"{a}-{seen[a]}"
            else:
                seen[a] = 0
            t.attrSet("id", a)
            text = _plain([tokens[i + 1]])
            level = int(t.tag[1])
            if level == 1 and info.title == page:
                info.title = text
            if level in (2, 3):
                info.sections.append((level, text, a))
            entries.append(cur)
            cur = {"t": text, "a": a, "s": []}
        elif t.type == "inline" and t.children:
            for c in t.children:
                if c.type == "link_open":
                    c.attrSet("href", _link(c.attrGet("href") or ""))
                    if re.match(r"https?:", c.attrGet("href") or ""):
                        c.attrSet("target", "_blank")
                        c.attrSet("rel", "noopener")
                elif c.type == "image":
                    c.attrSet("loading", "lazy")
            if tokens[i - 1].type != "heading_open":
                cur["s"].append(t)
        elif t.type in ("fence", "code_block"):
            cur["s"].append(t)
        elif t.type == "table_open":
            t.attrSet("class", "tbl")
    entries.append(cur)
    body = md.renderer.render(tokens, md.options, {})
    body = re.sub(r"<table class=\"tbl\">", '<div class="tbl-wrap"><table>', body).replace("</table>", "</table></div>")
    search = [{"p": info.html, "c": info.title, "t": e["t"] or info.title, "a": e["a"], "x": _plain(e["s"])[:4000]}
              for e in entries if e["t"] or e["s"]]
    return body, info, search


def _order(root: Path) -> list[str]:
    chapters = sorted(p.name for p in root.glob("*.md") if p.name != "README.md")
    return ["README.md"] + chapters


def source_hash(root: Path) -> str:
    h = hashlib.sha256(RENDERER.encode())
    for p in sorted(list(root.glob("*.md")) + list((root / "img").glob("*"))):
        if p.is_file():
            h.update(p.name.encode())
            h.update(p.read_bytes())
    return h.hexdigest()[:16]


def build(root: Path | None = None, out: Path | None = None, force: bool = False) -> Path:
    """Render the manual into ``out`` (default :func:`cache_dir`) and return the folder. Nothing is rebuilt when the
    folder already holds this manual (same Markdown, pictures and template)."""
    root = root or manual_dir()
    if root is None:
        raise FileNotFoundError("This copy of MolForge has no docs/manual folder.")
    out = out or cache_dir()
    stamp = out / ".source-hash"
    key = source_hash(root)
    if not force and stamp.is_file() and stamp.read_text().strip() == key and (out / "index.html").is_file():
        return out
    tmp = out.with_name(out.name + ".building")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    pages, bodies, index = [], {}, []
    for name in _order(root):
        body, info, search = render((root / name).read_text(encoding="utf-8"), name)
        if name == "README.md":
            info.title = "Contents"
        pages.append(info)
        bodies[name] = body
        index += search
    for i, p in enumerate(pages):
        (tmp / p.html).write_text(_page(p, bodies[p.md], pages, i), encoding="utf-8", newline="\n")
    if (root / "img").is_dir():
        shutil.copytree(root / "img", tmp / "img")
    (tmp / "style.css").write_text(CSS, encoding="utf-8", newline="\n")
    (tmp / "manual.js").write_text(JS, encoding="utf-8", newline="\n")
    (tmp / "search-index.js").write_text("window.MF_INDEX = " + json.dumps(index, ensure_ascii=False) + ";\n",
                                         encoding="utf-8", newline="\n")
    (tmp / ".source-hash").write_text(key)
    if out.exists():
        shutil.rmtree(out)
    tmp.replace(out)
    return out


def page_url(out: Path, page: str = "README.md", fragment: str = "") -> Path:
    """The file to open for a chapter (``05-boxes.md``) and heading. Browsers started from Windows drop the
    ``#heading`` of a file link, so a link with one goes through a small page that moves there."""
    target = _link(page)
    if not fragment:
        return out / target
    go = out / "go.html"
    dest = html.escape(f"{target}#{fragment}", quote=True)
    go.write_text(f'<!DOCTYPE html><meta charset="utf-8"><meta http-equiv="refresh" content="0; url={dest}">'
                  f'<script>location.replace({json.dumps(target + "#" + fragment)});</script>'
                  f'<a href="{dest}">Open the manual</a>\n', encoding="utf-8")
    return go


def _page(p: Page, body: str, pages: list[Page], i: int) -> str:
    e = html.escape
    nav = []
    for q in pages:
        cur = ' aria-current="page"' if q is p else ""
        nav.append(f'<li><a href="{q.html}"{cur}>{e(q.title)}</a>')
        if q is p and q.sections:
            nav.append('<ul class="toc">' + "".join(
                f'<li class="l{lv}"><a href="#{a}">{e(t)}</a></li>' for lv, t, a in q.sections) + "</ul>")
        nav.append("</li>")
    prev = pages[i - 1] if i > 0 else None
    nxt = pages[i + 1] if i + 1 < len(pages) else None
    pager = '<nav class="pager" aria-label="Chapters">'
    pager += f'<a class="prev" href="{prev.html}"><span>Previous</span>{e(prev.title)}</a>' if prev else "<span></span>"
    pager += f'<a class="next" href="{nxt.html}"><span>Next</span>{e(nxt.title)}</a>' if nxt else "<span></span>"
    pager += "</nav>"
    title = "MolForge User Manual" if p.md == "README.md" else f"{p.title} · MolForge User Manual"
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light dark">
<title>{e(title)}</title>
<link rel="stylesheet" href="style.css">
</head>
<body>
<a class="skip" href="#content">Skip to the text</a>
<aside class="side" aria-label="Manual">
  <a class="brand" href="index.html">MolForge <span>User Manual</span></a>
  <div class="search">
    <label for="q" class="vh">Search the manual</label>
    <input id="q" type="search" placeholder="Search the manual" autocomplete="off" spellcheck="false">
    <kbd title="Press / to search">/</kbd>
  </div>
  <nav class="chapters" aria-label="Chapters"><ul>{"".join(nav)}</ul></nav>
</aside>
<main id="content">
  <div id="results" hidden aria-live="polite"></div>
  <article id="page">
{body}
{pager}
  </article>
</main>
<script src="search-index.js"></script>
<script src="manual.js"></script>
</body>
</html>
"""


CSS = """\
:root {
  --bg: #ffffff; --side: #f5f6f8; --ink: #1d1f23; --ink2: #555b66; --rule: #e1e4e8; --code: #f3f4f6;
  --accent: #1f5fbf; --accent-bg: #e8f0fc; --mark: #fff1a8;
  --side-w: 18.5rem;
}
@media (prefers-color-scheme: dark) {
  :root { --bg: #17191c; --side: #1f2226; --ink: #e6e8eb; --ink2: #a4abb6; --rule: #33373d; --code: #24272c;
          --accent: #7fb0ff; --accent-bg: #23324a; --mark: #5c4d00; }
}
* { box-sizing: border-box; }
html { scroll-padding-top: 1rem; }
body { margin: 0; background: var(--bg); color: var(--ink); line-height: 1.6;
       font: 16px/1.6 -apple-system, BlinkMacSystemFont, "Segoe UI", system-ui, sans-serif; }
a { color: var(--accent); }
.vh { position: absolute; width: 1px; height: 1px; overflow: hidden; clip: rect(0 0 0 0); }
.skip { position: absolute; left: -999px; }
.skip:focus { left: 1rem; top: 1rem; z-index: 9; background: var(--bg); padding: .4rem .8rem; }

.side { position: fixed; inset: 0 auto 0 0; width: var(--side-w); overflow-y: auto; background: var(--side);
        border-right: 1px solid var(--rule); padding: 1.1rem 1rem 2rem; font-size: .92rem; }
.brand { display: block; font-weight: 650; font-size: 1.15rem; color: var(--ink); text-decoration: none;
         margin: 0 .3rem .9rem; }
.brand span { font-weight: 400; color: var(--ink2); }
.search { position: relative; margin-bottom: 1rem; }
.search input { width: 100%; padding: .5rem 2rem .5rem .7rem; font: inherit; color: var(--ink);
                background: var(--bg); border: 1px solid var(--rule); border-radius: 6px; }
.search input:focus { outline: 2px solid var(--accent); outline-offset: -1px; }
.search kbd { position: absolute; right: .55rem; top: .45rem; font-size: .8rem; color: var(--ink2);
              border: 1px solid var(--rule); border-radius: 4px; padding: 0 .35rem; }
.chapters ul { list-style: none; margin: 0; padding: 0; }
.chapters > ul > li > a { display: block; padding: .3rem .5rem; border-radius: 5px; color: var(--ink);
                          text-decoration: none; }
.chapters a:hover { background: var(--accent-bg); }
.chapters a[aria-current] { background: var(--accent-bg); color: var(--accent); font-weight: 600; }
.toc { margin: .15rem 0 .5rem .6rem !important; border-left: 1px solid var(--rule); }
.toc a { display: block; padding: .15rem .6rem; color: var(--ink2); text-decoration: none; font-size: .86rem; }
.toc .l3 a { padding-left: 1.4rem; font-size: .82rem; }
.toc a.here { color: var(--accent); border-left: 2px solid var(--accent); margin-left: -1px; }

main { margin-left: var(--side-w); padding: 2rem 3rem 4rem; }
article, #results { max-width: 54rem; }
h1 { font-size: 2rem; line-height: 1.2; margin: .2rem 0 1.2rem; }
h2 { font-size: 1.45rem; margin: 2.4rem 0 .8rem; padding-bottom: .3rem; border-bottom: 1px solid var(--rule); }
h3 { font-size: 1.15rem; margin: 1.8rem 0 .6rem; }
h4 { font-size: 1rem; margin: 1.4rem 0 .5rem; }
h1, h2, h3, h4 { position: relative; }
.hl { position: absolute; left: -1.2rem; opacity: 0; text-decoration: none; color: var(--ink2); }
h2:hover .hl, h3:hover .hl, h4:hover .hl, .hl:focus { opacity: 1; }
img { max-width: 100%; height: auto; border: 1px solid var(--rule); border-radius: 6px; }
code { font: .88em/1.5 ui-monospace, "Cascadia Mono", Consolas, monospace; background: var(--code);
       padding: .1em .3em; border-radius: 4px; }
pre { background: var(--code); padding: .8rem 1rem; border-radius: 6px; overflow-x: auto; }
pre code { padding: 0; background: none; font-size: .84rem; }
.tbl-wrap { overflow-x: auto; margin: 1rem 0; }
table { border-collapse: collapse; font-size: .92rem; }
th, td { border: 1px solid var(--rule); padding: .4rem .65rem; text-align: left; vertical-align: top; }
th { background: var(--side); }
blockquote { margin: 1rem 0; padding: .2rem 1rem; border-left: 3px solid var(--accent); color: var(--ink2); }
.pager { display: flex; justify-content: space-between; gap: 1rem; margin-top: 3.5rem; padding-top: 1.2rem;
         border-top: 1px solid var(--rule); }
.pager a { text-decoration: none; display: flex; flex-direction: column; max-width: 48%; }
.pager .next { text-align: right; margin-left: auto; }
.pager span { font-size: .8rem; color: var(--ink2); }

#results h2 { border: 0; margin-top: 0; }
#results ol { list-style: none; padding: 0; }
#results li { padding: .7rem 0; border-bottom: 1px solid var(--rule); }
#results li a { font-weight: 600; text-decoration: none; }
#results .ch { color: var(--ink2); font-size: .85rem; }
#results p { margin: .25rem 0 0; color: var(--ink2); font-size: .92rem; }
mark { background: var(--mark); color: inherit; border-radius: 2px; }

@media (max-width: 860px) {
  .side { position: static; width: auto; border-right: 0; border-bottom: 1px solid var(--rule); }
  .toc { display: none; }
  main { margin-left: 0; padding: 1.2rem; }
}
@media print {
  .side, .pager, .skip { display: none; }
  main { margin: 0; padding: 0; }
  a { color: inherit; }
}
"""

JS = r"""
(function () {
  "use strict";
  var q = document.getElementById("q"), results = document.getElementById("results"),
      page = document.getElementById("page"), index = window.MF_INDEX || [];

  // a link icon on each heading, to copy a link to that section
  document.querySelectorAll("article h2[id], article h3[id], article h4[id]").forEach(function (h) {
    var a = document.createElement("a");
    a.className = "hl"; a.href = "#" + h.id; a.textContent = "#";
    a.setAttribute("aria-label", "Link to this section");
    h.insertBefore(a, h.firstChild);
  });

  // the sidebar marks the section being read
  var toc = Array.prototype.slice.call(document.querySelectorAll(".toc a"));
  if (toc.length && "IntersectionObserver" in window) {
    var byId = {};
    toc.forEach(function (a) { byId[a.getAttribute("href").slice(1)] = a; });
    var heads = Object.keys(byId).map(function (id) { return document.getElementById(id); }).filter(Boolean);
    var mark = function () {
      var cur = null;
      heads.forEach(function (h) { if (h.getBoundingClientRect().top < 120) cur = h; });
      toc.forEach(function (a) { a.classList.remove("here"); });
      if (cur && byId[cur.id]) byId[cur.id].classList.add("here");
    };
    window.addEventListener("scroll", mark, { passive: true });
    mark();
  }

  function esc(s) {
    return s.replace(/[&<>"]/g, function (c) { return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]; });
  }
  function highlight(s, terms) {
    var out = esc(s);
    terms.forEach(function (t) {
      out = out.replace(new RegExp("(" + t.replace(/[.*+?^${}()|[\]\\]/g, "\\$&") + ")", "gi"), "<mark>$1</mark>");
    });
    return out;
  }
  function snippet(text, terms) {
    var low = text.toLowerCase(), at = -1;
    terms.forEach(function (t) { var i = low.indexOf(t); if (i >= 0 && (at < 0 || i < at)) at = i; });
    if (at < 0) return text.slice(0, 180);
    var s = Math.max(0, at - 70);
    return (s > 0 ? "… " : "") + text.slice(s, s + 220) + (s + 220 < text.length ? " …" : "");
  }
  function search(raw) {
    var terms = raw.toLowerCase().split(/\s+/).filter(function (t) { return t.length > 1; });
    if (!terms.length) { results.hidden = true; page.hidden = false; return; }
    var hits = [];
    index.forEach(function (e) {
      var t = e.t.toLowerCase(), x = e.x.toLowerCase(), score = 0;
      for (var i = 0; i < terms.length; i++) {
        var inT = t.indexOf(terms[i]) >= 0, inX = x.indexOf(terms[i]) >= 0;
        if (!inT && !inX) return;
        score += (inT ? 10 : 0) + (inX ? 1 : 0);
      }
      hits.push([score, e]);
    });
    hits.sort(function (a, b) { return b[0] - a[0]; });
    var html = "<h2>" + hits.length + (hits.length === 1 ? " section" : " sections") + " for “" + esc(raw.trim()) +
               "”</h2><ol>";
    hits.slice(0, 60).forEach(function (h) {
      var e = h[1], href = e.p + (e.a ? "#" + e.a : "");
      html += '<li><a href="' + href + '">' + highlight(e.t, terms) + '</a> <span class="ch">' + esc(e.c) +
              "</span><p>" + highlight(snippet(e.x, terms), terms) + "</p></li>";
    });
    results.innerHTML = html + "</ol>" + (hits.length ? "" : "<p>Nothing matches. Try fewer or shorter words.</p>");
    results.hidden = false; page.hidden = true;
  }
  var timer;
  q.addEventListener("input", function () { clearTimeout(timer); timer = setTimeout(function () { search(q.value); }, 120); });
  q.addEventListener("keydown", function (ev) {
    if (ev.key === "Escape") { q.value = ""; search(""); }
    if (ev.key === "Enter") { var a = results.querySelector("li a"); if (a) location.href = a.href; }
  });
  results.addEventListener("click", function (ev) {
    if (ev.target.closest("a")) { q.value = ""; results.hidden = true; page.hidden = false; }
  });
  document.addEventListener("keydown", function (ev) {
    if (ev.key === "/" && document.activeElement !== q) { ev.preventDefault(); q.focus(); q.select(); }
  });
  var m = /[?&]q=([^&#]*)/.exec(location.search);       // index.html?q=words opens with that search
  if (m) { q.value = decodeURIComponent(m[1].replace(/\+/g, " ")); search(q.value); }
})();
"""
