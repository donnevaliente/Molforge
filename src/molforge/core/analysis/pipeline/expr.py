"""Expressions for Select, Compute property and Time series (ADR-0026 §3), evaluated with NumPy, never ``eval``.

An expression is parsed with :mod:`ast` and only these forms are allowed:

* numbers, strings, and lists or tuples of them;
* names: per-atom columns (``type``, ``mol``, ``id``, ``mass``, ``charge``, ``element``, ``type_label``, any column a
  modifier added) and ``x``, ``y``, ``z`` (positions), ``xu``, ``yu``, ``zu`` (unwrapped positions); and globals:
  ``timestep``, ``time_ps``, ``n_atoms``, ``volume``, ``lx``, ``ly``, ``lz`` and the frame's numeric attributes;
* arithmetic ``+ - * / // % **``, comparisons (chained too), ``in`` / ``not in`` a list, ``and``, ``or``, ``not``;
* the functions in :data:`FUNCTIONS`, and in global expressions also the reductions in :data:`REDUCTIONS`
  (``mean(coordination)``, ``count(selection)``, ``max(cluster)``…).

Examples: ``element == "O" and z > 20``, ``type in [1, 3]``, ``sqrt(x**2 + y**2)``, ``mean(coordination)``.
"""
from __future__ import annotations

import ast
import operator

import numpy as np

from .frame import Frame


class ExpressionError(ValueError):
    pass


FUNCTIONS = {
    "abs": np.abs, "sqrt": np.sqrt, "exp": np.exp, "log": np.log, "log10": np.log10, "sin": np.sin, "cos": np.cos,
    "tan": np.tan, "arcsin": np.arcsin, "arccos": np.arccos, "arctan": np.arctan, "arctan2": np.arctan2,
    "floor": np.floor, "ceil": np.ceil, "round": np.round, "minimum": np.minimum, "maximum": np.maximum,
    "where": np.where, "clip": np.clip,
}


def _count(a):
    a = np.asarray(a)
    return int(np.count_nonzero(a)) if a.dtype == bool else int(a.size)


REDUCTIONS = {"mean": np.mean, "sum": np.sum, "min": np.min, "max": np.max, "std": np.std, "median": np.median,
              "count": _count}

_BIN = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv,
        ast.FloorDiv: operator.floordiv, ast.Mod: operator.mod, ast.Pow: operator.pow}
_CMP = {ast.Eq: operator.eq, ast.NotEq: operator.ne, ast.Lt: operator.lt, ast.LtE: operator.le, ast.Gt: operator.gt,
        ast.GtE: operator.ge}


def names(frame: Frame) -> dict:
    """What an expression can refer to in ``frame``."""
    ns: dict = {}
    for k, v in frame.particles.items():
        v = np.asarray(v)
        if v.ndim == 1 and k.isidentifier():
            ns[k] = v.astype(str) if v.dtype == object else v
    if "position" in frame.particles:
        p = frame.positions
        ns.update(x=p[:, 0], y=p[:, 1], z=p[:, 2])
        u = frame.unwrapped()
        ns.update(xu=u[:, 0], yu=u[:, 1], zu=u[:, 2])
    for k, v in frame.attributes.items():
        if isinstance(v, int | float | np.integer | np.floating) and not isinstance(v, bool) and k.isidentifier():
            ns.setdefault(k, v)
    ns["n_atoms"] = frame.n_atoms
    if frame.cell is not None:
        ns["volume"] = frame.cell.volume
        ns["lx"], ns["ly"], ns["lz"] = (float(x) for x in frame.cell.lengths)
    return ns


def parse(text: str, reductions: bool = False) -> ast.Expression:
    """Parse and check an expression; :class:`ExpressionError` names the first thing not allowed."""
    if not text or not text.strip():
        raise ExpressionError("empty expression")
    try:
        tree = ast.parse(text.strip(), mode="eval")
    except SyntaxError as e:
        raise ExpressionError(f"{text!r}: {e.msg}") from e
    allowed_calls = set(FUNCTIONS) | (set(REDUCTIONS) if reductions else set())
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            if not (isinstance(node.func, ast.Name) and node.func.id in allowed_calls) or node.keywords:
                what = ast.unparse(node.func)
                hint = " (reductions such as mean() are for time series)" if what in REDUCTIONS else ""
                raise ExpressionError(f"{text!r}: function {what!r} not allowed{hint}")
        elif isinstance(node, ast.Attribute | ast.Subscript | ast.Lambda | ast.Dict | ast.Set | ast.ListComp
                        | ast.GeneratorExp | ast.DictComp | ast.SetComp | ast.NamedExpr | ast.Starred | ast.IfExp
                        | ast.JoinedStr | ast.Await):
            raise ExpressionError(f"{text!r}: {type(node).__name__.lower()} not allowed")
    return tree


def evaluate(text: str, frame: Frame, reductions: bool = False, extra: dict | None = None):
    """The value of ``text`` on ``frame``: a per-atom array, or a number (a global or a reduction)."""
    tree = parse(text, reductions)
    ns = names(frame)
    if extra:
        ns.update(extra)
    return _eval(tree.body, ns, text)


def _eval(node, ns, text):
    if isinstance(node, ast.Constant):
        if isinstance(node.value, bool | int | float | str):
            return node.value
        raise ExpressionError(f"{text!r}: constant {node.value!r}")
    if isinstance(node, ast.List | ast.Tuple):
        return [_eval(e, ns, text) for e in node.elts]
    if isinstance(node, ast.Name):
        if node.id in ns:
            return ns[node.id]
        known = ", ".join(sorted(k for k in ns if not k.startswith("_")))
        raise ExpressionError(f"{text!r}: no property {node.id!r} (known: {known})")
    if isinstance(node, ast.BinOp) and type(node.op) in _BIN:
        return _BIN[type(node.op)](_num(_eval(node.left, ns, text), text), _num(_eval(node.right, ns, text), text))
    if isinstance(node, ast.UnaryOp):
        v = _eval(node.operand, ns, text)
        if isinstance(node.op, ast.Not):
            return np.logical_not(v)
        if isinstance(node.op, ast.USub):
            return -_num(v, text)
        if isinstance(node.op, ast.UAdd):
            return _num(v, text)
    if isinstance(node, ast.BoolOp):
        vals = [_eval(v, ns, text) for v in node.values]
        f = np.logical_and if isinstance(node.op, ast.And) else np.logical_or
        out = vals[0]
        for v in vals[1:]:
            out = f(out, v)
        return out
    if isinstance(node, ast.Compare):
        left = _eval(node.left, ns, text)
        out = True
        for op, right_node in zip(node.ops, node.comparators, strict=True):
            right = _eval(right_node, ns, text)
            if isinstance(op, ast.In | ast.NotIn):
                if not isinstance(right, list):
                    raise ExpressionError(f"{text!r}: 'in' needs a list, e.g. type in [1, 2]")
                r = np.isin(np.asarray(left), np.asarray(right))
                r = np.logical_not(r) if isinstance(op, ast.NotIn) else r
            elif type(op) in _CMP:
                r = _CMP[type(op)](left, right)
            else:
                raise ExpressionError(f"{text!r}: comparison {type(op).__name__}")
            out = np.logical_and(out, r)
            left = right
        return out
    if isinstance(node, ast.Call):
        args = [_eval(a, ns, text) for a in node.args]
        name = node.func.id
        if name in REDUCTIONS:
            if len(args) != 1:
                raise ExpressionError(f"{text!r}: {name}() takes one argument")
            a = np.asarray(args[0])
            if a.size == 0:
                return 0 if name in ("count", "sum") else float("nan")
            v = REDUCTIONS[name](a)
            return v.item() if isinstance(v, np.generic) else v
        return FUNCTIONS[name](*[_num(a, text) for a in args])
    raise ExpressionError(f"{text!r}: {ast.unparse(node)} not allowed")


def _num(v, text):
    a = np.asarray(v)
    if a.dtype.kind in "USO":
        raise ExpressionError(f"{text!r}: arithmetic on text")
    return v
