"""Qt-free undo/redo command stack (ADR-0004).

Edits are recorded as snapshot commands: the System state before and after the edit. Consecutive
edits with the same ``merge_key`` (e.g. one interactive drag) coalesce into a single undo step, the
same idea as Avogadro's ``beginMergeMode``/``UndoMergeTracker`` (REA evidence ev_90c9731f…).
Snapshots are fine at builder scale; large-system edits can later switch to column-level diffs
without changing this API.
"""
from __future__ import annotations

import copy
from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import dataclass

from .system import System


@dataclass
class _Snapshot:
    label: str
    before: dict
    after: dict
    merge_key: str | None


def _state(s: System) -> dict:
    return copy.deepcopy({k: v for k, v in s.__dict__.items()})


def _restore(s: System, state: dict) -> None:
    s.__dict__.clear()
    s.__dict__.update(copy.deepcopy(state))


class CommandStack:
    def __init__(self, system: System, limit: int = 200):
        self.system = system
        self.limit = limit
        self._undo: list[_Snapshot] = []
        self._redo: list[_Snapshot] = []
        self.listeners: list[Callable[[str], None]] = []

    @contextmanager
    def edit(self, label: str, merge_key: str | None = None):
        before = _state(self.system)
        try:
            yield self.system
        except Exception:
            _restore(self.system, before)  # an edit that raises leaves no trace
            raise
        after = _state(self.system)
        top = self._undo[-1] if self._undo else None
        if merge_key is not None and top is not None and top.merge_key == merge_key:
            top.after = after
        else:
            self._undo.append(_Snapshot(label, before, after, merge_key))
            del self._undo[: max(0, len(self._undo) - self.limit)]
        self._redo.clear()
        self._notify(label)

    def fold_last(self) -> None:
        """Make the last two steps one (for example a drawn bond and the hydrogens adjusted after it)."""
        if len(self._undo) >= 2:
            top = self._undo.pop()
            self._undo[-1].after = top.after

    def end_merge(self) -> None:
        """Close the current merge run (e.g. on mouse release)."""
        if self._undo:
            self._undo[-1].merge_key = None

    def can_undo(self) -> bool:
        return bool(self._undo)

    def can_redo(self) -> bool:
        return bool(self._redo)

    def undo(self) -> str | None:
        if not self._undo:
            return None
        c = self._undo.pop()
        _restore(self.system, c.before)
        self._redo.append(c)
        self._notify("undo " + c.label)
        return c.label

    def redo(self) -> str | None:
        if not self._redo:
            return None
        c = self._redo.pop()
        _restore(self.system, c.after)
        self._undo.append(c)
        self._notify("redo " + c.label)
        return c.label

    def undo_text(self) -> str | None:
        return self._undo[-1].label if self._undo else None

    def _notify(self, what: str) -> None:
        for f in self.listeners:
            f(what)
