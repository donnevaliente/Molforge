"""The pipeline: a source and a stack of modifiers, evaluated top-down (ADR-0011, ADR-0026 §4).

* **Per-frame modifiers** (``kind = "frame"``) turn one frame into the next: ``evaluate(frame, ctx) -> Frame``.
* **Whole-trajectory modifiers** (``kind = "trajectory"``) read frames, one at a time, through the modifiers above
  them: ``compute(pipeline, index, progress, cancel) -> {name: Table}``. They give partial results through
  ``progress`` and stop when ``cancel`` is set.

**Cache:** each frame is cached after each modifier, keyed by ``(source key, the modifiers above and including it,
frame)``. A changed modifier changes the key of its own level and every level below, so a recompute starts from the
deepest level still cached: editing modifier *i* recomputes from *i* onwards only. The cache has a memory budget and
counts each array once (a modifier's output shares most of its input's columns).

**Disk cache** (stage 4.6): whole-trajectory results are also saved as ``<key>.npz`` in the project's
``.molforge/cache/analysis/`` (MolForge's home folder for a job outside a project; never a job folder), so reopening
a job shows them without computing again. The key covers the source files (paths, sizes, modification times), every
modifier's settings up to that one, a cache format version and MolForge's version. Files hold arrays and a JSON
header, no pickles. The folder keeps to a budget (2 GB), least recently used first.
"""
from __future__ import annotations

import dataclasses
import hashlib
import json
import os
import threading
import time
from collections import OrderedDict
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .frame import Frame, Table
from .sources import Source

DEFAULT_CACHE_BYTES = 1 << 30           # 1 GB (ADR-0026 §4; a setting)
DISK_CACHE_BYTES = 2 << 30              # 2 GB of saved whole-trajectory results
DISK_CACHE_VERSION = 1                  # bump when a saved table's layout changes

MODIFIERS: dict[str, type] = {}


def register(cls):
    """Make a modifier class known to saved pipelines and the Add Modifier menu."""
    MODIFIERS[cls.__name__] = cls
    return cls


class Cancelled(Exception):
    """A whole-trajectory computation stopped by its cancel token."""


class ModifierError(RuntimeError):
    """Modifier ``index`` failed; the message is its own."""

    def __init__(self, index: int, error: Exception):
        super().__init__(f"{type(error).__name__}: {error}")
        self.index = index
        self.error = error


@dataclass
class Modifier:
    """Base of every modifier. Subclasses are dataclasses whose fields (all with defaults) are their settings:
    the settings define the cache key and what a saved pipeline writes."""
    enabled: bool = True

    molforge_api = "1.0"    # a plugin declares its own (ADR-0027); MolForge's own modifiers inherit this
    kind = "frame"
    title = "Modifier"
    group = "General"
    cites = ()      # ids of core.citations.REFS for the libraries it runs: molforge cite lists them for saved
                    # pipelines that use it

    def settings(self) -> dict:
        """The modifier's settings, {field: value}, without ``enabled``: what a saved pipeline stores."""
        """The modifier's settings, {field: value}, without ``enabled``: what a saved pipeline stores."""
        return {f.name: getattr(self, f.name) for f in dataclasses.fields(self) if f.name != "enabled"}

    def key(self) -> str:
        """A hash of the class name and the settings: the cache key of this modifier's results."""
        blob = json.dumps({"modifier": type(self).__name__, "settings": self.settings()}, sort_keys=True, default=str)
        return hashlib.sha1(blob.encode()).hexdigest()

    def evaluate(self, frame: Frame, ctx: Context) -> Frame:      # per-frame modifiers
        """A per-frame modifier's work (``kind = "frame"``): read and change ``frame`` (its ``particles``, its
        ``attributes``) and return it. Raise an exception with a sentence the user can act on to report a problem."""
        return frame

    def compute(self, pipeline: Pipeline, index: int, progress: Callable | None = None,
                cancel: threading.Event | None = None) -> dict[str, Table]:    # whole-trajectory modifiers
        """A whole-trajectory modifier's work (``kind = "trajectory"``): read frames through ``pipeline`` up to this
        modifier (``index``), call ``progress(fraction)``, return early when ``cancel`` is set, and return the result
        tables by name."""
        return {}

    def figures(self, tables: dict[str, Table], stem) -> list:
        """Write this modifier's figures for its tables (PNG at 300 dpi and SVG); returns the paths."""
        from . import export
        return [p for t in tables.values() for p in export.plot_table(t, stem.with_name(f"{stem.name}_{t.name}"))]


@dataclass
class Context:
    pipeline: Pipeline
    frame_index: int
    modifier_index: int


class LRU:
    """A cache with a memory budget in bytes; least recently used entries go first. Thread-safe."""

    def __init__(self, budget: int = DEFAULT_CACHE_BYTES):
        self.budget = int(budget)
        self.used = 0
        self._d: OrderedDict = OrderedDict()
        self._lock = threading.Lock()
        self.hits = self.misses = 0

    def get(self, key):
        with self._lock:
            if key in self._d:
                self._d.move_to_end(key)
                self.hits += 1
                return self._d[key][0]
            self.misses += 1
            return None

    def put(self, key, value, nbytes: int) -> None:
        with self._lock:
            if key in self._d:
                self.used -= self._d.pop(key)[1]
            if nbytes > self.budget:
                return
            self._d[key] = (value, int(nbytes))
            self.used += int(nbytes)
            while self.used > self.budget and self._d:
                _, (_, n) = self._d.popitem(last=False)
                self.used -= n

    def clear(self) -> None:
        with self._lock:
            self._d.clear()
            self.used = 0

    def __len__(self) -> int:
        return len(self._d)


def _jsonable(v):
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, Path):
        return str(v)
    raise TypeError(type(v).__name__)


class DiskCache:
    """Whole-trajectory results on disk: one ``.npz`` per key (see the module's docstring)."""

    def __init__(self, folder: str | Path, budget: int = DISK_CACHE_BYTES):
        self.folder = Path(folder)
        self.budget = int(budget)
        self._lock = threading.Lock()

    def path(self, key: str) -> Path:
        from molforge import __version__
        h = hashlib.sha1(f"{key}|{DISK_CACHE_VERSION}|{__version__}".encode()).hexdigest()
        return self.folder / f"{h}.npz"

    def _head(self, z) -> dict:
        return json.loads(str(z["__meta__"]))

    def get(self, key: str) -> tuple[dict[str, Table], float | None] | None:
        """``(tables, seconds the computation took)``, or None."""
        p = self.path(key)
        if not p.exists():
            return None
        try:
            with np.load(p, allow_pickle=False) as z:
                head = self._head(z)
                out = {}
                for ti, td in enumerate(head["tables"]):
                    cols = {}
                    for ci, (cname, kind) in enumerate(td["columns"]):
                        a = z[f"t{ti}c{ci}"]
                        cols[cname] = a.astype(object) if kind == "O" else a
                    out[td["key"]] = Table(td["name"], cols, td["units"], td["meta"])
            os.utime(p)                                         # recently used
            return out, head.get("seconds")
        except (OSError, ValueError, KeyError):                 # a damaged or foreign file: compute again
            return None

    def put(self, key: str, tables: dict[str, Table], seconds: float | None = None) -> bool:
        """Save ``tables``; False (nothing written) when a column is not plain numbers or strings."""
        arrays, head = {}, {"version": DISK_CACHE_VERSION, "seconds": seconds, "tables": []}
        for ti, (k, tab) in enumerate(tables.items()):
            td = {"key": k, "name": tab.name, "units": dict(tab.units), "meta": tab.meta, "columns": []}
            for ci, (cname, a) in enumerate(tab.columns.items()):
                a = np.asarray(a)
                kind = "O" if a.dtype == object else a.dtype.kind
                if kind == "O":
                    if not all(isinstance(x, str) for x in a.ravel()):
                        return False
                    a = a.astype(str)
                elif kind not in "biufcU?":
                    return False
                arrays[f"t{ti}c{ci}"] = a
                td["columns"].append([cname, kind])
            head["tables"].append(td)
        try:
            arrays["__meta__"] = np.array(json.dumps(head, default=_jsonable))
        except TypeError:
            return False
        p = self.path(key)
        with self._lock:
            try:
                self.folder.mkdir(parents=True, exist_ok=True)
                tmp = p.with_suffix(f".{os.getpid()}.{threading.get_ident()}.tmp")
                with open(tmp, "wb") as f:
                    np.savez_compressed(f, **arrays)
                os.replace(tmp, p)
            except OSError:
                return False
            self._prune()
        return True

    def _prune(self) -> None:
        files = sorted(self.folder.glob("*.npz"), key=lambda q: q.stat().st_mtime)
        total = sum(q.stat().st_size for q in files)
        while files and total > self.budget:
            q = files.pop(0)
            total -= q.stat().st_size
            q.unlink(missing_ok=True)

    def clear(self) -> None:
        for q in self.folder.glob("*.npz"):
            q.unlink(missing_ok=True)


def default_cache_dir(source: Source) -> Path:
    """``<project>/.molforge/cache/analysis`` for a source inside a project, else MolForge's home folder's."""
    if getattr(source, "root", None) is not None:
        return Path(source.root) / ".molforge" / "cache" / "analysis"
    from ...home import molforge_home
    return molforge_home() / "cache" / "analysis"


class Pipeline:
    """A source and its modifiers, evaluated frame by frame with an in-memory cache (and a disk cache for files):
    the Analyze page's pipeline, and the console's ``mf.pipeline``."""
    def __init__(self, source: Source, modifiers: list[Modifier] | None = None, name: str = "",
                 cache_bytes: int = DEFAULT_CACHE_BYTES, disk_cache: DiskCache | str | Path | bool | None = True):
        """``disk_cache``: True for the default folder (``default_cache_dir``), a folder, a ``DiskCache``, or
        False/None for none."""
        self.source = source
        self.modifiers: list[Modifier] = list(modifiers or [])
        self.name = name
        self.cache = LRU(cache_bytes)
        if disk_cache is True:
            # a source held in memory has nothing on disk a later session could match: no disk cache for it
            in_memory = getattr(source, "in_memory", None)
            disk_cache = None if callable(in_memory) and in_memory() else DiskCache(default_cache_dir(source))
        elif isinstance(disk_cache, str | Path):
            disk_cache = DiskCache(disk_cache)
        self.disk: DiskCache | None = disk_cache or None
        self._results: dict[str, dict[str, Table]] = {}
        self.evaluations = 0             # per-frame modifier evaluations (a test counts recomputes)
        # per modifier: the last evaluation's {"state": cached | computed | error, "time": s, "error": text}
        self.status: dict[int, dict] = {}

    # ------------------------------------------------------------------ keys
    def level_keys(self) -> list[str]:
        """``keys[0]``: the source; ``keys[j + 1]``: the source and modifiers 0..j (a disabled modifier passes its
        input through, so it adds nothing to the key)."""
        keys = [self.source.key()]
        for m in self.modifiers:
            keys.append(keys[-1] if not m.enabled else hashlib.sha1((keys[-1] + m.key()).encode()).hexdigest())
        return keys

    def key(self) -> str:
        """The cache key of the whole pipeline (the source and every modifier's settings)."""
        return self.level_keys()[-1]

    def __len__(self) -> int:
        return len(self.source)

    # ------------------------------------------------------------------ frames
    def frame(self, i: int, upto: int | None = None) -> Frame:
        """Frame ``i`` after the per-frame modifiers above ``upto`` (all of them when ``None``)."""
        n = len(self.source)
        if i < 0:
            i += n
        if not 0 <= i < n:
            raise IndexError(f"frame {i} of {n}")
        mods = self.modifiers if upto is None else self.modifiers[:upto]
        keys = self.level_keys()[: len(mods) + 1]
        level, fr = 0, None
        for j in range(len(mods), -1, -1):      # the deepest level still cached
            fr = self.cache.get((keys[j], i))
            if fr is not None:
                level = j
                break
        if fr is None:
            fr = self.source.frame(i)
            self.cache.put((keys[0], i), fr, fr.nbytes())
            level = 0
        for j in range(level):
            if mods[j].enabled and mods[j].kind == "frame":
                self.status[j] = {"state": "cached", "time": self.status.get(j, {}).get("time"), "frame": i}
        for j in range(level, len(mods)):
            m = mods[j]
            if not m.enabled or m.kind != "frame":
                continue
            prev = fr
            t0 = time.perf_counter()
            try:
                fr = m.evaluate(prev.copy(), Context(self, i, j))
            except Exception as e:
                self.status[j] = {"state": "error", "error": f"{type(e).__name__}: {e}", "frame": i}
                for k in range(j + 1, len(mods)):
                    self.status.pop(k, None)
                raise ModifierError(j, e) from e
            self.status[j] = {"state": "computed", "time": time.perf_counter() - t0, "frame": i}
            self.evaluations += 1
            self.cache.put((keys[j + 1], i), fr, fr.nbytes(exclude=prev))
        return fr

    def frames(self, upto: int | None = None, cancel: threading.Event | None = None, every: int = 1):
        """Frames one at a time (a whole-trajectory modifier reads them this way: never all in memory)."""
        for i in range(0, len(self.source), max(1, every)):
            if cancel is not None and cancel.is_set():
                raise Cancelled()
            yield i, self.frame(i, upto)

    # ------------------------------------------------------------------ whole-trajectory results
    def results(self, j: int, progress: Callable | None = None, cancel: threading.Event | None = None) -> dict:
        """The tables of modifier ``j`` (a whole-trajectory one), computed once per key."""
        m = self.modifiers[j]
        if not m.enabled:
            return {}
        k = self.level_keys()[j + 1]
        if k not in self._results and self._from_disk(j, k) is None:
            t0 = time.perf_counter()
            try:
                self._results[k] = m.compute(self, j, progress, cancel)
            except Cancelled:
                self.status[j] = {"state": "cancelled"}
                raise
            except Exception as e:
                self.status[j] = {"state": "error", "error": f"{type(e).__name__}: {e}"}
                raise
            dt = time.perf_counter() - t0
            self.status[j] = {"state": "computed", "time": dt}
            if self.disk is not None:
                self.disk.put(k, self._results[k], dt)
        return self._results[k]

    def _from_disk(self, j: int, k: str) -> dict | None:
        if self.disk is None:
            return None
        got = self.disk.get(k)
        if got is None:
            return None
        self._results[k], seconds = got
        self.status[j] = {"state": "computed", "time": seconds, "disk": True}
        return self._results[k]

    def cached_results(self, j: int) -> dict | None:
        """Modifier ``j``'s tables if they are already computed for the current settings (in memory or on disk),
        else None."""
        if not self.modifiers[j].enabled:
            return None
        k = self.level_keys()[j + 1]
        return self._results[k] if k in self._results else self._from_disk(j, k)

    def all_results(self, progress: Callable | None = None, cancel: threading.Event | None = None) -> dict:
        """``{modifier index: {table name: Table}}`` for every enabled whole-trajectory modifier."""
        return {j: self.results(j, progress, cancel) for j, m in enumerate(self.modifiers)
                if m.enabled and m.kind == "trajectory"}
