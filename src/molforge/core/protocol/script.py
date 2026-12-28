"""Protocol ↔ LAMMPS input script, both directions (ADR-0005).

``Protocol.to_script()`` writes a readable ``in.*`` with marker comments; ``Protocol.from_script()``
recognises MolForge stages and settings and keeps everything else as RawBlocks, in place.
Round-trip properties (tested): parse(generate(p)) == p and generate(parse(text)) == text for
recognised text; unrecognised text survives byte-for-byte.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from . import property_stages  # noqa: F401  (registers the property-protocol stage kinds, ADR-0023)
from .stages import STAGE_TYPES, RawBlock, Stage, _norm

_START = re.compile(r'^#== stage (\d+): (\w+) "(.*)" =*\s*$')
_END = re.compile(r"^#== end stage (\d+) =*\s*$")
_SET_START = "#== settings " + "=" * 20
_SET_END = "#== end settings " + "=" * 20


@dataclass
class Settings:
    """System definition block: styles, data file, parameter include, neighbour lists, thermo, velocities."""

    styles: list[str] = field(default_factory=list)       # e.g. ["units real", "atom_style full", ...]
    data_file: str = "data.system"
    params_file: str = "system.params"
    T_init: float = 300.0
    seed: int = 4928459
    thermo_keywords: str = "step time temp press pe ke etotal density vol lx"
    read_extra: str = ""                                   # e.g. bond/react's extra/bond/per/atom ...

    def lines(self) -> list[str]:
        out = [_SET_START]
        out += self.styles
        out += [
            f"read_data       {self.data_file}" + (f" {self.read_extra}" if self.read_extra else ""),
            f"include         {self.params_file}",
            "neighbor        2.0 bin",
            "neigh_modify    delay 0 every 1 check yes",
            f"thermo_style    custom {self.thermo_keywords}",
            "thermo_modify   flush yes",
            f"variable T_init equal {self.T_init!r}       # K",
            f"velocity        all create ${{T_init}} {self.seed} mom yes rot yes dist gaussian",
            _SET_END,
        ]
        return out

    @classmethod
    def from_lines(cls, lines: list[str]) -> Settings | None:
        styles, data, params, T, seed, thermo, extra = [], None, None, None, None, None, ""
        style_keys = ("units", "atom_style", "bond_style", "angle_style", "dihedral_style", "improper_style",
                      "pair_style", "pair_modify", "special_bonds", "kspace_style", "kspace_modify", "dimension",
                      "boundary")
        for ln in lines:
            s = ln.split("#", 1)[0].strip()
            if not s:
                continue
            w = s.split()
            if w[0] in style_keys:
                styles.append(f"{w[0]:<15} {' '.join(w[1:])}")
            elif w[0] == "read_data":
                data, extra = w[1], " ".join(w[2:])
            elif w[0] == "include":
                params = w[1]
            elif w[0] == "thermo_style" and len(w) > 2 and w[1] == "custom":
                thermo = " ".join(w[2:])
            elif w[0] == "variable" and w[1] == "T_init":
                T = float(w[3])
            elif w[0] == "velocity":
                seed = int(w[4])
        if None in (data, params, T, seed, thermo):
            return None
        st = cls(styles, data, params, T, seed, thermo, extra)
        return st if _norm(st.lines()[1:-1]) == _norm(lines) else None


@dataclass
class Protocol:
    name: str = "protocol"
    settings: Settings | RawBlock = field(default_factory=Settings)
    blocks: list[Stage | RawBlock] = field(default_factory=list)
    preamble: str = ""
    ctx: dict = field(default_factory=dict)  # e.g. {"type_elements": "C C O H H H"}

    # ---- editing helpers
    def stages(self) -> list[Stage]:
        return [b for b in self.blocks if isinstance(b, Stage)]

    def add(self, kind: str, name: str = "", **params) -> Stage:
        if kind not in STAGE_TYPES:
            from ..plugins import load
            load()
        ids = {b.id for b in self.stages()}
        k = 1
        while f"s{k}" in ids:
            k += 1
        st = STAGE_TYPES[kind](id=f"s{k}", name=name, params=params)
        self.blocks.append(st)
        return st

    def total_md_steps(self) -> int:
        return sum(int(s.params.get("steps", 0)) for s in self.stages() if s.enabled and "steps" in s.params)

    def simulated_time_ps(self) -> float:
        from .checkpoint import stage_ns  # property stages give their lengths in ps and ns
        return sum(stage_ns(s) * 1000.0 for s in self.stages() if s.enabled)

    # ---- generate
    def to_script(self) -> str:
        if isinstance(self.settings, Settings):
            self.ctx["settings"] = self.settings          # restore stages and continuations re-read the system
        out = [self.preamble.rstrip("\n"), ""] if self.preamble else [f"# MolForge protocol: {self.name}",
                                                                   "# Edit freely: recognised stages update the GUI; "
                                                                   "anything else is kept as a raw block.", ""]
        out += self.settings.generate(0, self.ctx) if isinstance(self.settings, RawBlock) else self.settings.lines()
        out.append("")
        for idx, b in enumerate(self.blocks, start=1):
            out += b.generate(idx, self.ctx)
            out.append("")
        return "\n".join(out).rstrip("\n") + "\n"

    # ---- parse
    @classmethod
    def from_script(cls, text: str, ctx: dict | None = None) -> Protocol:
        from ..plugins import load
        load()                                 # stage plugins the user enabled are recognised too
        ctx = ctx or {}
        lines = text.split("\n")
        p = cls(ctx=dict(ctx))
        i = 0
        pre: list[str] = []
        raw: list[str] = []

        def flush_raw():
            nonlocal raw
            t = "\n".join(raw).strip("\n")
            if t.strip():
                p.blocks.append(RawBlock(t))
            raw = []

        seen_settings = False
        while i < len(lines):
            ln = lines[i]
            if ln.strip() == _SET_START.strip() and not seen_settings:
                j = i + 1
                while j < len(lines) and lines[j].strip() != _SET_END.strip():
                    j += 1
                block = lines[i + 1:j]
                st = Settings.from_lines(block)
                p.settings = st if st else RawBlock("\n".join(lines[i:j + 1]))
                if st:
                    p.ctx["settings"] = st              # restore stages re-read the system with these settings
                if not pre and raw:
                    pre, raw = raw, []
                seen_settings = True
                i = j + 1
                continue
            m = _START.match(ln.strip())
            if m:
                j = i + 1
                while j < len(lines) and not _END.match(lines[j].strip()):
                    j += 1
                idx, kind, name = int(m.group(1)), m.group(2), m.group(3)
                body = lines[i + 1:j]
                stage = None
                if kind in STAGE_TYPES:
                    sid = _guess_id(body) or f"s{idx}"
                    stage = STAGE_TYPES[kind].from_block(idx, sid, name, body, p.ctx)
                flush_raw()
                p.blocks.append(stage if stage else RawBlock("\n".join(lines[i:j + 1])))
                i = j + 1
                continue
            if not seen_settings:
                pre.append(ln)
            else:
                raw.append(ln)
            i += 1
        flush_raw()
        p.preamble = "\n".join(pre).strip("\n")
        if p.preamble:
            m = re.search(r"# MolForge protocol: (.+)", p.preamble)
            if m:
                p.name = m.group(1).strip()
        return p


def _guess_id(body: list[str]) -> str | None:
    for ln in body:
        m = re.match(r"^\s*(?:#\s*\(disabled\)\s*)?variable\s+(s\d+)_\w+", ln)
        if m:
            return m.group(1)
    return None
