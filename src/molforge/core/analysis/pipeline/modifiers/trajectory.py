"""General whole-trajectory modifiers (ADR-0026 §3): RDF, MSD, density and composition profiles, time series.

Each reads frames one at a time through the modifiers above it (never the whole trajectory in memory), over the
frame range ``start:stop:every``, reports progress and stops when cancelled.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .. import expr
from ..frame import Frame, Table
from ..neighbors import Periodic, group_labels, parse_pair
from ..pipeline import Cancelled, Modifier, register

AMU_PER_A3_TO_G_PER_CM3 = 1.66053906660      # 1 g/mol per Å³ = 1.6605 g/cm³
A2_PER_PS_TO_M2_PER_S = 1e-8                 # 1 Å²/ps = 1e-8 m²/s


@dataclass
class _Ranged(Modifier):
    """Whole-trajectory modifiers analyse frames ``start:stop:every`` (``stop`` None: to the end)."""
    start: int = 0
    stop: int | None = None
    every: int = 1

    kind = "trajectory"

    def indices(self, pipeline) -> range:
        n = len(pipeline)
        r = range(n)[slice(self.start, self.stop, max(1, int(self.every)))]
        if not len(r):
            raise ValueError(f"no frames in {self.start}:{self.stop}:{self.every} of {n}")
        return r

    def frames(self, pipeline, index, progress=None, cancel=None):
        idx = self.indices(pipeline)
        for k, i in enumerate(idx):
            if cancel is not None and cancel.is_set():
                raise Cancelled()
            yield k, pipeline.frame(i, upto=index)
            if progress:
                progress((k + 1) / len(idx))

    def range_text(self, pipeline) -> str:
        idx = self.indices(pipeline)
        return f"{len(idx)} frames ({idx.start}:{idx.stop}:{idx.step} of {len(pipeline)})"


def _time(fr: Frame) -> tuple[float, str]:
    t = fr.attributes.get("time_ps")
    if t is not None:
        return float(t), "ps"
    return float(fr.attributes.get("timestep") or 0), "step"


# --------------------------------------------------------------------------------------------------------- RDF
@register
@dataclass
class RDF(_Ranged):
    """The radial distribution function g(r) to ``cutoff`` Å in ``bins`` bins, total and for each pair in ``pairs``
    (``["O-O", "O-H"]``, names from the ``by`` column), with the running coordination number n(r).

    Definition (stated in every export): g(r) = (pairs at distance r in the shell) / [(N_A N_B − N_AB) / V × shell
    volume], where N_AB counts atoms in both groups (no atom is its own neighbour), distances are minimum-image, and
    r is the bin centre. n(r) is the mean number of B atoms within r of an A atom. The result is the mean of the
    per-frame g(r) and n(r).

    Speed (stage 4.6, the ADR-0026 performance target): pairs are counted by freud's C++ histogram, which bins
    float32 distances, so a pair within about 1e-5 Å of a bin edge can fall into the neighbouring bin (4,000 atoms to
    10 Å: 37 ms a frame against 465 ms). ``exact``: every distance in float64 instead, pair for pair as the 4.2
    cross-checks were made. Groups that only partly overlap always take the exact path."""
    cites = ('freud',)   # the libraries it runs, for core.citations
    cutoff: float = 10.0
    bins: int = 200
    by: str = "element"
    pairs: list[str] = field(default_factory=list)
    only_selected: bool = False
    exact: bool = False

    title = "Radial distribution function"

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        edges = np.linspace(0.0, self.cutoff, int(self.bins) + 1)
        shell = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
        specs = [("total", "*", "*")] + [(p, *parse_pair(p)) for p in self.pairs]
        g_sum = {name: np.zeros(self.bins) for name, *_ in specs}
        n_sum = {name: np.zeros(self.bins) for name, *_ in specs}
        nf = 0
        made: dict = {}                    # freud's RDF object, made once (its constructor took 22 ms a frame)
        for _k, fr in self.frames(pipeline, index, progress, cancel):
            per = Periodic(fr.cell, fr.positions, self.cutoff)
            member = fr.selection() if self.only_selected else np.ones(fr.n_atoms, bool)
            lab = group_labels(fr, self.by) if len(specs) > 1 else None
            masks = {}
            for name, a, b in specs:
                ma = member & (True if a == "*" else lab == a)
                mb = member & (True if b == "*" else lab == b)
                masks[name] = (np.asarray(ma, bool), np.asarray(mb, bool))
            hist = {name: np.zeros(self.bins) for name, *_ in specs}
            slow = []
            for name, *_ in specs:
                ma, mb = masks[name]
                same, apart = bool(np.array_equal(ma, mb)), not (ma & mb).any()
                if self.exact or not (same or apart):
                    slow.append(name)
                else:
                    hist[name] = _freud_counts(per, np.flatnonzero(ma), np.flatnonzero(mb), same, self.bins,
                                               self.cutoff, made)
            sel = np.flatnonzero(member)
            if slow:
                for i, j, r in per.pairs(self.cutoff, query=sel, points=sel):
                    b = np.minimum((r / self.cutoff * self.bins).astype(np.int64), self.bins - 1)
                    for name in slow:
                        ma, mb = masks[name]
                        ok = ma[i] & mb[j]
                        hist[name] += np.bincount(b[ok], minlength=self.bins)
            for name, *_ in specs:
                ma, mb = masks[name]
                na, nb, nab = int(ma.sum()), int(mb.sum()), int((ma & mb).sum())
                npairs = na * nb - nab
                if npairs <= 0:
                    raise ValueError(f"RDF {name}: no atom pairs (group sizes {na} and {nb})")
                g_sum[name] += hist[name] / (npairs / per.volume * shell)
                n_sum[name] += np.cumsum(hist[name]) / na
            nf += 1
        cols = {"r": 0.5 * (edges[1:] + edges[:-1])}
        for name, *_ in specs:
            cols[f"g_{name}"] = g_sum[name] / nf
        for name, *_ in specs:
            cols[f"n_{name}"] = n_sum[name] / nf
        units = {"r": "Å"}
        meta = {"definition": "g(r) = pairs in shell / ((N_A N_B - N_AB)/V x shell volume); minimum image; no self "
                              "pairs; r = bin centre; n(r) = mean number of B within r of an A; mean over frames",
                "bins": f"{self.bins} of {self.cutoff / self.bins:.6g} Å to {self.cutoff} Å",
                "frames": self.range_text(pipeline), "groups by": self.by,
                "distances": ("float64, every pair" if self.exact else
                              "binned by freud in float32 (a pair within ~1e-5 Å of a bin edge may fall next door)")}
        if self.only_selected:
            meta["atoms"] = "selected only"
        return {"rdf": Table("rdf", cols, units, meta)}

    def figures(self, tables, stem):
        from .. import export
        t = tables["rdf"]
        g = [c for c in t.columns if c.startswith("g_")]
        return export.plot_table(t, stem.with_name(f"{stem.name}_rdf"), "r", g)


def _freud_counts(per, ia: np.ndarray, ib: np.ndarray, same: bool, bins: int, r_max: float,
                  made: dict | None = None) -> np.ndarray:
    """Ordered pair counts per bin from freud's RDF (A from ``ia`` to B from ``ib``; ``same``: one group, without an
    atom's pair with itself). ``made`` keeps the freud object between frames."""
    import freud
    if not len(ia) or not len(ib):
        return np.zeros(bins)
    made = {} if made is None else made
    rdf = made.get("rdf")
    if rdf is None:
        rdf = made["rdf"] = freud.density.RDF(bins=int(bins), r_max=float(r_max))
    if same:
        rdf.compute((per.box, per.points[ia]), reset=True)
    else:
        rdf.compute((per.box, per.points[ib]), query_points=per.points[ia], reset=True)
    return np.array(rdf.bin_counts, dtype=float)          # a copy: the object is computed again next


# --------------------------------------------------------------------------------------------------------- MSD
@register
@dataclass
class MSD(_Ranged):
    """Mean squared displacement against lag time, for all atoms and for each group of the ``by`` column (``groups``;
    empty: every group), with the diffusion coefficient D = slope / 6 fitted between ``fit_from`` and ``fit_to`` of
    the longest lag.

    Windowed: MSD(τ) is averaged over time origins every ``origin_every`` analysed frames (0: chosen so at most about
    20 origins are held) and lags up to ``max_lag`` frames (0: half the analysed frames). Memory is one copy of the
    positions per held origin, never the whole trajectory. Positions are unwrapped with the image flags; without
    them, by adding minimum-image steps between consecutive analysed frames (stated in the export).
    ``remove_drift``: subtract the centre-of-mass displacement of the analysed atoms."""
    cites = ('freud',)   # the libraries it runs, for core.citations
    by: str = "element"
    groups: list[str] = field(default_factory=list)
    only_selected: bool = False
    max_lag: int = 0
    origin_every: int = 0
    remove_drift: bool = False
    fit_from: float = 0.2
    fit_to: float = 0.8

    title = "Mean squared displacement"

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        idx = self.indices(pipeline)
        K = len(idx)
        if K < 2:
            raise ValueError("MSD needs at least two frames")
        max_lag = int(self.max_lag) if self.max_lag > 0 else max(1, K // 2)
        max_lag = min(max_lag, K - 1)
        every = int(self.origin_every) if self.origin_every > 0 else max(1, int(np.ceil(max_lag / 20)))
        acc = cnt = None
        names: list[str] = []
        masks: list[np.ndarray] = []
        origins: list[tuple[int, np.ndarray]] = []
        times: list[float] = []
        unit = "ps"
        how = ""
        prev_wrapped = prev_u = ids0 = None
        weights = None
        held = 0
        for k, fr in self.frames(pipeline, index, progress, cancel):
            t, unit = _time(fr)
            times.append(t)
            if k == 0:
                member = fr.selection() if self.only_selected else np.ones(fr.n_atoms, bool)
                sel = np.flatnonzero(member)
                ids0 = fr.particles.get("id")
                lab = group_labels(fr, self.by)[sel] if (self.groups or self.by in fr.particles) else None
                names = ["all"]
                masks = [np.ones(len(sel), bool)]
                for g in (self.groups or (sorted(set(lab)) if lab is not None else [])):
                    m = lab == str(g)
                    if m.any():
                        names.append(str(g))
                        masks.append(m)
                acc = np.zeros((max_lag + 1, len(names)))
                cnt = np.zeros(max_lag + 1, np.int64)
                mass = fr.particles.get("mass")
                weights = (np.asarray(mass, float)[sel] if mass is not None else np.ones(len(sel)))
                weights = weights / weights.sum()
            else:
                if fr.n_atoms != len(member) or (ids0 is not None and "id" in fr.particles
                                                 and not np.array_equal(fr.particles["id"], ids0)):
                    raise ValueError(f"frame {idx[k]}: the atoms differ from frame {idx[0]} (MSD needs the same atoms)")
            if fr.attributes.get("unwrapped") or "image" in fr.particles:
                u = fr.unwrapped()[sel]
                how = "image flags" if "image" in fr.particles else "unwrapped coordinates (xu yu zu)"
            else:                                       # no image flags: follow each atom step by step
                w = fr.positions[sel]
                if prev_u is None:
                    u = np.array(w, float)
                else:
                    per = Periodic(fr.cell, w, 0.0)
                    d = (w - prev_wrapped) @ per.inv
                    d[:, per.pbc] -= np.round(d[:, per.pbc])
                    u = prev_u + d @ per.matrix
                prev_wrapped, prev_u = w, u
                how = "minimum-image steps between consecutive analysed frames (no image flags in the dump)"
            if self.remove_drift:
                u = u - weights @ u
            if k % every == 0:
                origins.append((k, np.array(u, float)))
            origins = [(k0, u0) for k0, u0 in origins if k - k0 <= max_lag]
            held = max(held, len(origins))
            for k0, u0 in origins:
                sq = ((u - u0) ** 2).sum(axis=1)
                lag = k - k0
                acc[lag] += [sq[m].mean() for m in masks]
                cnt[lag] += 1
        ok = cnt > 0
        msd = acc[ok] / cnt[ok][:, None]
        lags = np.flatnonzero(ok)
        times = np.asarray(times)
        dt = np.diff(times)
        meta = {"definition": "MSD(t) = mean over time origins and atoms of |r(t0 + t) - r(t0)|^2; unwrapped "
                              f"positions from {how}", "frames": self.range_text(pipeline),
                "origins": f"every {every} analysed frame(s), lags up to {max_lag}",
                "positions held": f"at most {held} copies of the analysed atoms' positions"}
        if len(dt) and not np.allclose(dt, dt[0], rtol=1e-6):
            meta["warning"] = "frames are not evenly spaced in time; lag time uses the mean spacing"
        tau = lags * (float(dt.mean()) if len(dt) else 0.0)
        cols = {"lag": lags, f"time_{unit}" if unit == "ps" else "steps": tau}
        units = {"time_ps": "ps"} if unit == "ps" else {}
        lo, hi = max(1, int(round(self.fit_from * max_lag))), int(round(self.fit_to * max_lag))
        fit = (lags >= lo) & (lags <= hi)
        for c, name in enumerate(names):
            col = f"msd_{name}"
            cols[col] = msd[:, c]
            units[col] = "Å²"
            if fit.sum() >= 2 and np.ptp(tau[fit]) > 0:
                slope = np.polyfit(tau[fit], msd[fit, c], 1)[0]
                d = slope / 6.0
                if unit == "ps":
                    meta[f"D {name}"] = f"{d:.6g} Å²/ps = {d * A2_PER_PS_TO_M2_PER_S:.4g} m²/s"
                else:
                    meta[f"D {name}"] = f"{d:.6g} Å²/step (give the source timestep_fs for ps)"
        meta["fit"] = f"lags {lo}–{hi} frames (fit_from {self.fit_from}, fit_to {self.fit_to} of {max_lag})"
        cols["n_origins"] = cnt[ok]
        return {"msd": Table("msd", cols, units, meta)}

    def figures(self, tables, stem):
        from .. import export
        t = tables["msd"]
        x = "time_ps" if "time_ps" in t.columns else "steps"
        return export.plot_table(t, stem.with_name(f"{stem.name}_msd"), x, [c for c in t.columns if c.startswith("msd_")])


# --------------------------------------------------------------------------------------------------------- profiles
@register
@dataclass
class Profile(_Ranged):
    """Density and composition profiles along ``axis`` (x, y or z) in ``bins`` slabs of the cell: the mass density
    (g/cm³, when masses are known), the number density of each group of the ``by`` column (nm⁻³) and its number
    fraction. Slabs are fractions of the cell, so a box that changes size (NPT, a pull) is binned consistently;
    ``position`` is the slab centre's mean distance from the cell's lower face. Densities are means over frames;
    fractions are the ratio of mean counts. Generalises the weld density profiles."""
    axis: str = "z"
    bins: int = 100
    by: str = "element"
    groups: list[str] = field(default_factory=list)
    only_selected: bool = False

    title = "Density and composition profile"

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        ax = "xyz".index(self.axis.lower())
        nb = int(self.bins)
        mass_sum = np.zeros(nb)
        has_mass = True
        names: list[str] = []
        cnt_sum: dict[str, np.ndarray] = {}
        dens_sum: dict[str, np.ndarray] = {}
        total = np.zeros(nb)
        height = 0.0
        nf = 0
        for k, fr in self.frames(pipeline, index, progress, cancel):
            if fr.cell is None:
                raise ValueError("this frame has no cell")
            m = np.asarray(fr.cell.matrix, float)
            frac = (fr.positions - fr.cell.origin) @ np.linalg.inv(m)
            s = frac[:, ax] - np.floor(frac[:, ax])
            b = np.minimum((s * nb).astype(np.int64), nb - 1)
            member = fr.selection() if self.only_selected else np.ones(fr.n_atoms, bool)
            vol = abs(np.linalg.det(m))
            others = [m[c] for c in range(3) if c != ax]
            h = vol / np.linalg.norm(np.cross(*others))
            vbin = vol / nb
            lab = group_labels(fr, self.by) if (self.groups or self.by in fr.particles) else None
            if k == 0:                  # no group column and no groups asked for: the density only
                names = [str(g) for g in self.groups] or (sorted(set(lab[member])) if lab is not None else [])
                cnt_sum = {g: np.zeros(nb) for g in names}
                dens_sum = {g: np.zeros(nb) for g in names}
            if "mass" in fr.particles and has_mass:
                mass_sum += np.bincount(b[member], weights=np.asarray(fr.particles["mass"], float)[member],
                                        minlength=nb) / vbin * AMU_PER_A3_TO_G_PER_CM3
            else:
                has_mass = False
            total += np.bincount(b[member], minlength=nb)
            for g in names:
                c = np.bincount(b[member & (lab == g)], minlength=nb).astype(float)
                cnt_sum[g] += c
                dens_sum[g] += c / vbin * 1000.0               # Å⁻³ -> nm⁻³
            height += h
            nf += 1
        cols = {"position": (np.arange(nb) + 0.5) / nb * height / nf, "s": (np.arange(nb) + 0.5) / nb}
        units = {"position": "Å"}
        if has_mass:
            cols["density"] = mass_sum / nf
            units["density"] = "g/cm³"
        for g in names:
            cols[f"n_{g}"] = dens_sum[g] / nf
            units[f"n_{g}"] = "nm⁻³"
        with np.errstate(invalid="ignore", divide="ignore"):
            for g in names:
                cols[f"x_{g}"] = np.where(total > 0, cnt_sum[g] / total, np.nan)
        meta = {"definition": f"{nb} slabs of the cell along {self.axis}; density = mass in slab / slab volume; "
                              "n = number density; x = number fraction (ratio of mean counts); mean over frames",
                "frames": self.range_text(pipeline), "groups by": self.by}
        return {"profile": Table("profile", cols, units, meta)}

    def figures(self, tables, stem):
        from .. import export
        t = tables["profile"]
        out = []
        if "density" in t.columns:
            out += export.plot_table(t, stem.with_name(f"{stem.name}_density"), "position", ["density"])
        out += export.plot_table(t, stem.with_name(f"{stem.name}_composition"), "position",
                                 [c for c in t.columns if c.startswith("x_")])
        return out


# --------------------------------------------------------------------------------------------------------- time series
@register
@dataclass
class TimeSeries(_Ranged):
    """Quantities of each frame against time: globals (``n_selected``, ``largest_cluster``, ``volume``) and
    reductions of per-atom columns (``mean(coordination)``, ``count(cluster == 1)``, ``max(z)``)."""
    quantities: list[str] = field(default_factory=lambda: ["n_atoms"])

    title = "Time series"

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        for q in self.quantities:
            expr.parse(q, reductions=True)
        steps, times, vals = [], [], {q: [] for q in self.quantities}
        unit = "ps"
        for _k, fr in self.frames(pipeline, index, progress, cancel):
            steps.append(int(fr.attributes.get("timestep") or 0))
            t, unit = _time(fr)
            times.append(t)
            for q in self.quantities:
                v = np.asarray(expr.evaluate(q, fr, reductions=True))
                if v.ndim:
                    raise ValueError(f"{q!r} is per atom; reduce it to one number (mean(...), sum(...), count(...))")
                vals[q].append(v.item())
        cols = {"step": np.asarray(steps, np.int64)}
        if unit == "ps":
            cols["time_ps"] = np.asarray(times)
        cols.update({q: np.asarray(v) for q, v in vals.items()})
        return {"series": Table("series", cols, {"time_ps": "ps"} if unit == "ps" else {},
                                {"frames": self.range_text(pipeline)})}
