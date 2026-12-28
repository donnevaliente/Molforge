"""What a LAMMPS input does, as a comparable list (ADR-0023 §7: reference cases).

Two inputs can do the same thing with different text: fix IDs, variable names, file names, comments, a thermostat
re-created between two runs instead of kept. ``signature`` reduces an input to the events that change the
simulation:

* ``("velocity", T, seed)``
* ``("read", "initial" | "restore")``
* ``("box", args)`` for ``change_box``
* ``("run", steps, fixes)``: the run length (``upto`` resolved against the tracked timestep) and the set of fixes
  active during it, each as (style, normalised arguments)
* ``("dump", style, every)``

Normalisation: equal-style variables with constant formulas are evaluated (``v_x``, ``${x}``, ``$(expr)``; ``^``,
``round``); anything that depends on the running simulation (``vol``, ``f_ID``, ``step``) becomes ``<rt>``;
``v_``/``f_``/``c_`` references inside fix arguments keep only their kind; ``file NAME`` pairs are dropped; numbers
are rounded to 10 significant digits. Writes, logs, thermo settings, groups, computes and molecule templates are
ignored. Commands inside quoted ``run ... every`` strings are not executed here.
"""
from __future__ import annotations

import math
import re

_NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")
_RUNTIME = re.compile(r"\b(vol|step|f_\w+|c_\w+|lx|ly|lz|density|temp|press|pe)\b")


def _round(x: float) -> str:
    if x == 0:
        return "0"
    return repr(float(f"{x:.10g}"))


def _lines(text: str) -> list[str]:
    out, buf = [], ""
    for raw in text.split("\n"):
        ln = raw.split("#", 1)[0] if '"' not in raw else _strip_comment_outside_quotes(raw)
        ln = ln.rstrip()
        if ln.endswith("&"):
            buf += ln[:-1] + " "
            continue
        ln = (buf + ln).strip()
        buf = ""
        if ln:
            out.append(ln)
    return out


def _strip_comment_outside_quotes(s: str) -> str:
    q = False
    for i, ch in enumerate(s):
        if ch == '"':
            q = not q
        elif ch == "#" and not q:
            return s[:i]
    return s


def _split(ln: str) -> list[str]:
    return re.findall(r'"[^"]*"|\S+', ln)


class _Vars:
    def __init__(self):
        self.v: dict[str, float | None] = {}

    def evaluate(self, expr: str) -> float | None:
        if _RUNTIME.search(expr):
            return None
        e = re.sub(r"v_(\w+)", lambda m: repr(self.v[m.group(1)]) if self.v.get(m.group(1)) is not None else "None",
                   expr)
        if "None" in e:
            return None
        e = e.replace("^", "**")
        if re.search(r"[^0-9.eE+\-*/() ]", e.replace("round", "")):
            return None
        # whole numbers as floats, as LAMMPS has them: 9^9^9 then overflows at once instead of filling the memory
        e = re.sub(r"(?<![\w.])(?<![eE][+-])(\d+)(?![\w.])", r"\1.0", e)
        try:
            return float(eval(e, {"__builtins__": {}}, {"round": lambda x: float(math.floor(x + 0.5))}))
        except Exception:
            return None

    def substitute(self, ln: str) -> str:
        """``${x}`` and ``$(expr)`` outside quotes, as LAMMPS does when it reads the line."""
        parts = re.split(r'("[^"]*")', ln)
        for k in range(0, len(parts), 2):
            p = parts[k]
            p = re.sub(r"\$\{(\w+)\}", lambda m: self._fmt(self.v.get(m.group(1))), p)
            parts[k] = self._immediate(p)
        return "".join(parts)

    def _immediate(self, p: str) -> str:
        """``$(expr)`` with nested parentheses."""
        while "$(" in p:
            i = p.index("$(")
            depth, j = 0, i + 1
            while j < len(p):
                depth += {"(": 1, ")": -1}.get(p[j], 0)
                if depth == 0:
                    break
                j += 1
            p = p[:i] + self._fmt(self.evaluate(p[i + 2:j])) + p[j + 1:]
        return p

    @staticmethod
    def _fmt(x: float | None) -> str:
        if x is None:
            return "<rt>"
        return str(int(x)) if float(x).is_integer() and abs(x) < 1e15 else _round(x)


def _norm_args(args: list[str]) -> tuple[str, ...]:
    out, skip = [], False
    for k, a in enumerate(args):
        if skip:
            skip = False
            continue
        if a == "file":
            skip = True
            continue
        if re.match(r"^[vfc]_", a):
            out.append(a[:2] + ("[" + a.split("[", 1)[1] if "[" in a and a.startswith("c_thermo") else ""))
            continue
        out.append(_round(float(a)) if _NUM.match(a) else a)
    return tuple(out)


def signature(text: str) -> list[tuple]:
    v = _Vars()
    fixes: dict[str, tuple[str, tuple[str, ...]]] = {}
    step, reads, out = 0, 0, []
    for ln in _lines(text):
        w0 = ln.split()[0]
        if w0 == "variable":
            w = ln.split(None, 3)
            if len(w) == 4 and w[2] == "equal":
                v.v[w[1]] = v.evaluate(v.substitute(w[3]).strip())
            continue
        ln = v.substitute(ln)
        w = _split(ln)
        if w0 == "clear":
            fixes.clear()
            v.v = {}
        elif w0 == "read_data":
            out.append(("read", "initial" if reads == 0 else "restore"))
            reads += 1
        elif w0 == "velocity" and len(w) > 4 and w[2] == "create":
            out.append(("velocity", _round(float(w[3])) if _NUM.match(w[3]) else w[3], w[4]))
        elif w0 == "fix" and len(w) >= 4:
            fixes[w[1]] = (w[3], _norm_args(w[4:]) if w[3] != "bond/react" else _norm_args(w[4:]))
        elif w0 == "unfix":
            fixes.pop(w[1], None)
        elif w0 == "change_box":
            out.append(("box", _norm_args(w[2:])))
        elif w0 == "reset_timestep":
            step = int(float(w[1])) if _NUM.match(w[1]) else step
        elif w0 == "dump" and len(w) >= 5:
            out.append(("dump", w[3], int(float(w[4]))))
        elif w0 == "run":
            n = int(float(w[1]))
            upto = len(w) > 2 and w[2] == "upto"
            steps = n - step if upto else n
            step += steps
            out.append(("run", steps, tuple(sorted((s, a) for s, a in fixes.values()))))
    return out


def differences(a: list[tuple], b: list[tuple], limit: int = 5) -> list[str]:
    """The first ``limit`` places where two signatures differ, readable."""
    out = []
    for k in range(max(len(a), len(b))):
        x = a[k] if k < len(a) else None
        y = b[k] if k < len(b) else None
        if x != y:
            out.append(f"event {k}: {x!r} != {y!r}")
            if len(out) >= limit:
                break
    return out
