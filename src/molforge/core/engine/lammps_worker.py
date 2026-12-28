"""A LAMMPS instance in its own process, driven over a pipe (the NCMC exchange engine, ADR-0049).

LAMMPS's Python module cannot be loaded into a process that has already loaded RDKit and SciPy on Windows
(a DLL of the same name, another version: "The specified procedure could not be found"). Like ``caps_worker``, it
therefore lives in a separate process that imports only the standard library, plus NumPy, which the LAMMPS module
needs for its arrays. Keeping it separate also keeps LAMMPS (GPL) out of MolForge's own process: they talk over a
pipe.

Usage: python -m molforge.core.engine.lammps_worker <lmp.exe path> [LAMMPS command-line arguments ...]

Protocol: one JSON object per line on stdin; one reply line on stdout, prefixed ``@@MF ``:
``{"ok": true, "thermo": {...}, "data": {...}}`` or ``{"ok": false, "error": "..."}``. Requests (``op``, default
``cmds``):

* ``{"op": "cmds", "cmds": [...], "thermo": [...]}``: LAMMPS commands, then the thermo keywords asked for.
* ``{"op": "mb", "T": K, "seed": n}``: every atom's velocity drawn from the Maxwell-Boltzmann distribution at T
  (each component Gaussian with variance kT/m; no rescaling and no momentum removal, so the draw is exact).
* ``{"op": "switch", "fix": id, ...}``: the NCMC switched terms (``Switch``) through ``fix external``;
  ``{"op": "h", "h": [...], "hb": [...]}`` fixes their weights; ``{"op": "schedule", "n": N, "a": a, "b": b}``
  makes them follow the protocol over the next N steps (a perturbation every ``every`` steps); ``{"op": "work"}`` returns
  the perturbations' work since the schedule was set.
* ``{"quit": true}``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

PREFIX = "@@MF "


# --------------------------------------------------------------------------- the switched terms (plain functions)
def soft(d, k, h, c, form="huber"):
    """Soft harmonic energy h K d^2 and its derivative dE/dd, softened away from the minimum while h < 1.

    ``huber`` (pseudo-Huber): E = 2 h K d^2 / (1 + q), q = sqrt(1 + (1 - h) d^2 / c^2); harmonic for d << c,
    a constant pull 2 h K c / sqrt(1 - h) far from it. ``rational``: E = h K d^2 / (1 + (1 - h) d^2 / c^2), which
    flattens out far from the minimum. Both are exactly h K d^2 at h = 1 and 0 at h = 0."""
    import numpy as np
    if form == "huber":
        q = np.sqrt(1.0 + (1.0 - h) * d * d / (c * c))
        return 2.0 * h * k * d * d / (1.0 + q), 2.0 * h * k * d / q
    den = 1.0 + (1.0 - h) * d * d / (c * c)
    return h * k * d * d / den, 2.0 * h * k * d / (den * den)


def angle_geom(a, b):
    """Angle between bond vectors a = x_i - x_j and b = x_k - x_j (rad) and its gradients with respect to x_i, x_k
    (x_j's is minus their sum)."""
    import numpy as np
    ra, rb = np.sqrt((a * a).sum(axis=1)), np.sqrt((b * b).sum(axis=1))
    c = np.clip((a * b).sum(axis=1) / (ra * rb), -1.0, 1.0)
    s = np.maximum(np.sqrt(1.0 - c * c), 1e-8)
    ga = -(b / (ra * rb)[:, None] - (c / ra ** 2)[:, None] * a) / s[:, None]
    gb = -(a / (ra * rb)[:, None] - (c / rb ** 2)[:, None] * b) / s[:, None]
    return np.arccos(c), ga, gb


def dihedral_geom(b1, b2, b3):
    """Dihedral angle i-j-k-l (rad, IUPAC sign, trans = pi) from b1 = x_j - x_i, b2 = x_k - x_j, b3 = x_l - x_k,
    and its gradients with respect to x_i, x_j, x_k, x_l (Blondel & Karplus, J. Comput. Chem. 1996, 17,
    1132-1141)."""
    import numpy as np
    m, n = np.cross(b1, b2), np.cross(b2, b3)
    r2 = np.sqrt((b2 * b2).sum(axis=1))
    phi = np.arctan2(r2 * (b1 * n).sum(axis=1), (m * n).sum(axis=1))
    mm, nn = (m * m).sum(axis=1), (n * n).sum(axis=1)
    gi = -(r2 / mm)[:, None] * m
    gl = (r2 / nn)[:, None] * n
    p = -((b1 * b2).sum(axis=1) / r2 ** 2)[:, None]      # with r_ij = -b1, r_kl = -b3 as in the reference
    q = -((b3 * b2).sum(axis=1) / r2 ** 2)[:, None]
    gj = (p - 1.0) * gi - q * gl
    gk = (q - 1.0) * gl - p * gi
    return phi, gi, gj, gk, gl


def pair_terms(r2, eps, sig, qq, w, h_o, h_n, a_lj, a_c):
    """Energy of the explicit pair terms and their force factors (force on i = factor * (x_i - x_j)); ``w`` holds
    the weights (fo_lj, fn_lj, fu_lj, fo_c, fn_c, fu_c). See ``Switch``."""
    import numpy as np

    def sc(h):
        u = a_lj * (1.0 - h) ** 2 + (r2 / sig ** 2) ** 3
        e_lj = h * 4.0 * eps * (1.0 / u ** 2 - 1.0 / u)
        f_lj = -h * 4.0 * eps * (-2.0 / u ** 3 + 1.0 / u ** 2) * 6.0 * r2 ** 2 / sig ** 6
        v = a_c * (1.0 - h) ** 2 + r2
        return e_lj, f_lj, h * qq / np.sqrt(v), h * qq / v ** 1.5

    fo_lj, fn_lj, fu_lj, fo_c, fn_c, fu_c = w
    eo_lj, ffo_lj, eo_c, ffo_c = sc(h_o)
    en_lj, ffn_lj, en_c, ffn_c = sc(h_n)
    sr6 = (sig ** 2 / r2) ** 3
    r = np.sqrt(r2)
    e = (fo_lj * eo_lj + fn_lj * en_lj - fu_lj * 4.0 * eps * (sr6 * sr6 - sr6)
         + fo_c * eo_c + fn_c * en_c - fu_c * qq / r)
    f = (fo_lj * ffo_lj + fn_lj * ffn_lj - fu_lj * 24.0 * eps * (2.0 * sr6 * sr6 - sr6) / r2
         + fo_c * ffo_c + fn_c * ffn_c - fu_c * qq / (r2 * r))
    return e, f


def h_pair(s, a):
    return min(1.0, max(0.0, 1.0 - s / a))


def h_bond(s, b):
    return min(1.0, max(0.0, (1.0 - b - s) / (1.0 - 2.0 * b)))


class Switch:
    """The terms an NCMC swap switches (``react/ncmc.py``), added through ``fix external``.

    **Pairs.** LAMMPS computes every pair with the special weight of the *union* topology (old and new bonds both
    present), f_u. For a pair whose weight differs between the topologies, the term added here is

        E_ij = [fo_lj SC_lj(r; h_o) + fn_lj SC_lj(r; h_n) - fu_lj LJ(r)]
             + [fo_c  SC_c(r; h_o)  + fn_c  SC_c(r; h_n)  - fu_c qq/r]        for r < rc, 0 beyond,

    with the soft-core forms of LAMMPS's ``lj/cut/soft`` and ``coul/cut/soft`` (n = 1):

        SC_lj(r; h) = h 4 eps [1/(a_lj (1-h)^2 + (r/sig)^6)^2 - 1/(a_lj (1-h)^2 + (r/sig)^6)]
        SC_c(r; h)  = h qq / sqrt(a_c (1-h)^2 + r^2)

    so SC(r; 1) is the plain term and SC(r; 0) = 0. Beyond rc, LAMMPS gives a special pair its full Coulomb
    energy through k-space whatever its weight (the special correction is applied inside the cutoff only), in
    every topology, so the term is zero there. Pairs whose weight does not change (fo = fn) keep h at (1, 0).

    **Bonded terms.** The switched bonds, angles, dihedrals and impropers are held at zero force constant in
    LAMMPS (they are in its topology only for the special list) and computed here with weight h_b of their side:
    harmonic bonds and angles in the soft form of ``soft``; Fourier dihedrals and cvff impropers scaled by h_b
    (they are bounded).

    With (h_o, h_n) = (1, 0) the box has the old topology's energy exactly, and with (0, 1) the new one's. Under a
    schedule, step k of N sets s = k/N (rounded down to a multiple of ``every``/N), h = (h_pair(s, a), h_pair(1 - s, a)) and h_b = (h_bond(s, b),
    h_bond(1 - s, b)) before the step's forces, at the step's positions, and adds the energy change to the work;
    s moves in steps of ``every``/N (N a multiple of ``every``)."""

    def __init__(self, lmp, req: dict):
        import numpy as np
        self.np, self.lmp, self.fix = np, lmp, req["fix"]
        self.pi = np.asarray(req["i"], np.int64)
        self.pj = np.asarray(req["j"], np.int64)
        self.eps, self.sig, self.qq = (np.asarray(req[k], float) for k in ("eps", "sig", "qq"))
        self.w = tuple(np.asarray(req[k], float) for k in ("fo_lj", "fn_lj", "fu_lj", "fo_c", "fn_c", "fu_c"))
        self.chg = np.asarray(req["changed"], bool)
        self.rc2 = float(req["rc"]) ** 2
        self.a_lj, self.a_c = float(req["alpha_lj"]), float(req["alpha_c"])
        self.c_b, self.c_a = float(req.get("c_bond", 0.1)), float(req.get("c_angle", 0.1))
        self.form = req.get("soft_form", "huber")

        def rows(key, width, cols):
            r = req.get(key) or {}
            ids = np.asarray(r.get("atoms", []), np.int64).reshape(-1, width)
            return ids, {c: np.asarray(r.get(c, []), float) for c in cols}, np.asarray(r.get("new", []), bool)

        self.b_ids, self.b, self.b_new = rows("bonds", 2, ("k", "r0"))
        self.a_ids, self.a, self.a_new = rows("angles", 3, ("k", "t0"))
        d = req.get("dihedrals") or {}
        self.d_ids = np.asarray(d.get("atoms", []), np.int64).reshape(-1, 4)
        self.d_k = np.asarray(d.get("k", []), float).reshape(len(self.d_ids), -1)    # padded with K = 0
        self.d_n = np.asarray(d.get("n", []), float).reshape(len(self.d_ids), -1)
        self.d_d = np.asarray(d.get("d", []), float).reshape(len(self.d_ids), -1)    # rad
        self.d_new = np.asarray(d.get("new", []), bool)
        self.i_ids, self.im, self.i_new = rows("impropers", 4, ("k", "d", "n"))
        lo, hi, xy, yz, xz, per, _ = lmp.extract_box()
        if any(abs(v) > 0 for v in (xy, yz, xz)):
            raise RuntimeError("NCMC switched terms need an orthogonal box")
        self.L = np.array(hi) - np.array(lo)
        self.h, self.hb = (1.0, 0.0), (1.0, 0.0)
        self.sched = None
        self.work = 0.0
        self.last = None
        lmp.set_fix_external_callback(self.fix, self.callback, None)

    def _mi(self, d):
        return d - self.L * self.np.round(d / self.L)

    def evaluate(self, x, idx, h, hb, f=None) -> float:
        """Energy of every switched term at weights (h, hb); forces added to ``f`` when given (gathered, then
        scattered once with ``bincount``: ``np.add.at`` on many small arrays costs more than the terms)."""
        np = self.np
        e_tot = 0.0
        rows, vecs = [], []

        def add(ids, parts):
            for col, g in zip(ids.T, parts):
                rows.append(idx[col])
                vecs.append(g)

        if len(self.pi):
            i, j = idx[self.pi], idx[self.pj]
            d = self._mi(x[i] - x[j])
            r2 = (d * d).sum(axis=1)
            ho = np.where(self.chg, h[0], 1.0)
            hn = np.where(self.chg, h[1], 0.0)
            e, fac = pair_terms(r2, self.eps, self.sig, self.qq, self.w, ho, hn, self.a_lj, self.a_c)
            inside = r2 < self.rc2
            e_tot += float(np.where(inside, e, 0.0).sum())
            if f is not None:
                fv = np.where(inside, fac, 0.0)[:, None] * d
                rows.extend((i, j))
                vecs.extend((fv, -fv))
        if len(self.b_ids):
            d = self._mi(x[idx[self.b_ids[:, 0]]] - x[idx[self.b_ids[:, 1]]])
            r = np.sqrt((d * d).sum(axis=1))
            e, de = soft(r - self.b["r0"], self.b["k"], np.where(self.b_new, hb[1], hb[0]), self.c_b, self.form)
            e_tot += float(e.sum())
            if f is not None:
                fv = (-de / r)[:, None] * d
                add(self.b_ids, (fv, -fv))
        if len(self.a_ids):
            xi, xj, xk = (x[idx[self.a_ids[:, c]]] for c in range(3))
            th, ga, gb = angle_geom(self._mi(xi - xj), self._mi(xk - xj))
            e, de = soft(th - self.a["t0"], self.a["k"], np.where(self.a_new, hb[1], hb[0]), self.c_a, self.form)
            e_tot += float(e.sum())
            if f is not None:
                fi, fk = -de[:, None] * ga, -de[:, None] * gb
                add(self.a_ids, (fi, -(fi + fk), fk))
        for ids, new, kind in ((self.d_ids, self.d_new, "d"), (self.i_ids, self.i_new, "i")):
            if not len(ids):
                continue
            xi, xj, xk, xl = (x[idx[ids[:, c]]] for c in range(4))
            phi, gi, gj, gk, gl = dihedral_geom(self._mi(xj - xi), self._mi(xk - xj), self._mi(xl - xk))
            w = np.where(new, hb[1], hb[0])
            if kind == "d":         # Fourier: sum K (1 + cos(n phi - d))
                arg = self.d_n * phi[:, None] - self.d_d
                e = w * (self.d_k * (1.0 + np.cos(arg))).sum(axis=1)
                de = -w * (self.d_k * self.d_n * np.sin(arg)).sum(axis=1)
            else:                   # cvff: K (1 + d cos(n phi))
                e = w * self.im["k"] * (1.0 + self.im["d"] * np.cos(self.im["n"] * phi))
                de = -w * self.im["k"] * self.im["d"] * self.im["n"] * np.sin(self.im["n"] * phi)
            e_tot += float(e.sum())
            if f is not None:
                add(ids, tuple(-de[:, None] * g for g in (gi, gj, gk, gl)))
        if f is not None and rows:
            r, v = np.concatenate(rows), np.concatenate(vecs)
            n = len(f)
            for c in range(3):
                f[:, c] += np.bincount(r, v[:, c], minlength=n)[:n]
        return e_tot

    def weights(self, step: int):
        if self.sched is None:
            return self.h, self.hb
        n, a, b, step0, every = self.sched
        k = min(max(step - step0, 0), n)
        s = (k // every) * every / n
        return (h_pair(s, a), h_pair(1.0 - s, a)), (h_bond(s, b), h_bond(1.0 - s, b))

    def callback(self, caller, step, nlocal, tag, x, f):
        np = self.np
        idx = np.empty(int(tag.max()) + 1, np.int64)
        idx[np.asarray(tag, np.int64)] = np.arange(nlocal)
        h, hb = self.weights(step)
        f[:] = 0.0
        e = self.evaluate(x, idx, h, hb, f)
        if self.sched is not None and self.last is not None and self.last[0] < step and self.last[1:] != (h, hb):
            # the perturbation from the previous step's weights, at this step's positions
            self.work += e - self.evaluate(x, idx, *self.last[1:])
        self.last = (step, h, hb)
        self.lmp.fix_external_set_energy_global(self.fix, e)


def _mb(lmp, T: float, seed: int) -> None:
    import numpy as np
    rng = np.random.default_rng(seed)
    v = lmp.numpy.extract_atom("v")
    typ = lmp.numpy.extract_atom("type")
    mass = lmp.numpy.extract_atom("mass")
    n = lmp.extract_setting("nlocal")
    kT = lmp.extract_global("boltz") * T
    m = mass[typ[:n]]
    v[:n] = rng.standard_normal((n, 3)) * np.sqrt(kT / (m * lmp.extract_global("mvv2e")))[:, None]


def main() -> None:
    lmp_exe = Path(sys.argv[1])
    args = sys.argv[2:]
    bindir = lmp_exe.parent
    pydir = bindir.parent / "Python"
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(bindir))
    os.environ["PATH"] = str(bindir) + os.pathsep + os.environ.get("PATH", "")
    if pydir.exists():
        sys.path.insert(0, str(pydir))
    import lammps

    lmp = lammps.lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite", *args])
    out = sys.stdout
    out.write(PREFIX + json.dumps({"ok": True, "version": lmp.version()}) + "\n")
    out.flush()
    sw = None
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        if req.get("quit"):
            break
        try:
            op = req.get("op", "cmds")
            data = {}
            if op == "cmds":
                for c in req.get("cmds", []):
                    lmp.command(c)
            elif op == "mb":
                _mb(lmp, float(req["T"]), int(req["seed"]))
            elif op == "switch":
                sw = Switch(lmp, req)
            elif op in ("h", "schedule", "work"):
                if sw is None:
                    raise RuntimeError("no NCMC switched terms set up")
                if op == "h":
                    sw.sched = None
                    sw.h = (float(req["h"][0]), float(req["h"][1]))
                    sw.hb = (float(req["hb"][0]), float(req["hb"][1]))
                elif op == "schedule":
                    sw.sched = (int(req["n"]), float(req["a"]), float(req["b"]),
                                int(lmp.extract_global("ntimestep")), int(req.get("every", 1)))
                    sw.work, sw.last = 0.0, None
                else:
                    data = {"work": sw.work}
            else:
                raise RuntimeError(f"unknown request {op!r}")
            th = {k: float(lmp.get_thermo(k)) for k in req.get("thermo", [])}
            rep = {"ok": True, "thermo": th, "data": data}
        except Exception as e:                         # a LAMMPS error: report it, keep the instance
            rep = {"ok": False, "error": str(e)}
        out.write(PREFIX + json.dumps(rep) + "\n")
        out.flush()
    lmp.close()


# --------------------------------------------------------------------------- the client (MolForge's side)
class WorkerError(RuntimeError):
    pass


def has_python_module() -> bool:
    """A ``lammps`` package importable from this Python (a Linux conda build installs it into site-packages, the
    NCMC cluster gate's environment; the Windows installer puts it in ``<install>/Python`` instead)."""
    import importlib.util
    return importlib.util.find_spec("lammps") is not None


class Worker:
    """One LAMMPS instance (the Python module of the local install) in a worker process, reused with ``clear``."""

    def __init__(self, accel: str = "cpu", threads: int = 4):
        from .. import tools
        from .lammps import accel_args
        if tools.lammps_python_dir() is None and not has_python_module():
            raise WorkerError("the LAMMPS Python module was not found next to the local LAMMPS install or in this "
                              "Python environment")
        if not tools.lammps().ok:
            t = tools.lammps()
            raise WorkerError(f"LAMMPS: {t.notes}" if t.notes.startswith("MOLFORGE_") else
                              "no LAMMPS program found: install LAMMPS or set MOLFORGE_LAMMPS")
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        self.p = subprocess.Popen([*tools.module_cmd("molforge.core.engine.lammps_worker"), str(tools.lammps().path),
                                   *accel_args(accel, threads)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE, encoding="utf-8", errors="replace", env=env, bufsize=1)
        tools.full_speed(self.p.pid)
        self.version = self._reply().get("version")
        self.data: dict = {}

    def _reply(self) -> dict:
        while True:
            line = self.p.stdout.readline()
            if not line:
                err = self.p.stderr.read()[-2000:] if self.p.stderr else ""
                raise WorkerError(f"the LAMMPS worker stopped: {err.strip() or 'no output'}")
            if line.startswith(PREFIX):
                rep = json.loads(line[len(PREFIX):])
                if not rep.get("ok"):
                    raise WorkerError(f"LAMMPS: {rep.get('error')}")
                return rep

    def request(self, req: dict, thermo: list[str] | None = None) -> dict:
        """Sends one request; returns its thermo values (the reply's other data in ``self.data``)."""
        self.p.stdin.write(json.dumps({**req, "thermo": thermo or []}) + "\n")
        self.p.stdin.flush()
        rep = self._reply()
        self.data = rep.get("data") or {}
        return rep.get("thermo", {})

    def call(self, lines: list[str], thermo: list[str] | None = None) -> dict:
        cmds = [ln for ln in lines if ln.strip() and not ln.lstrip().startswith("#")]
        return self.request({"op": "cmds", "cmds": cmds}, thermo)

    def close(self) -> None:
        try:
            self.p.stdin.write(json.dumps({"quit": True}) + "\n")
            self.p.stdin.flush()
            self.p.wait(timeout=30)
        except Exception:
            self.p.kill()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


if __name__ == "__main__":
    main()
