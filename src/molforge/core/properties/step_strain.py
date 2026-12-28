"""Stress relaxation by step strain, exchange off and on (ADR-0023 §5, ADR-0028).

Per job: per hold, the deviatoric stress σ(t) (continuations merged), its plateau over the last ``plateau_window_ns``
(or the last half of a shorter hold), block means for plots, and the zero-strain baseline. Where the baseline is
paired (as long as the hold, from the same state: the default from 2026-11-24), the plateau of the strained minus the
unstrained stress over the same window (``paired``), which the group uses. For an exchange hold, the topological
relaxation from the dynamic-bond dumps and the network-conservation check of the hold.

Per group, the checks in order: the two-strain check (pass / fail / inconclusive, ``analysis/step_strain.py``), the
plateau against an independent modulus where the project has one, exchange on against off at the same strain
(paired by replica network, the same 2 SE rule), the topological relaxation (the primary exchange observable,
docs/phase3b.md §19), and the Arrhenius time mapping where the project has τ_ref, T_ref and Ea, with its caveats.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import step_strain as ss
from ..protocol import references as refs
from ..protocol.properties import StepStrain
from ..protocol.stages import Schema
from . import feasibility as fz
from . import runfiles as rf
from .base import Need, PropertyModule, mean_se

R_J = 8.314462618


def hold_stress(folder: Path, tag: str, ramp_ps: float, timestep_fs: float = 1.0, block_ns: float = 0.1,
                window_ns: float = 5.0) -> dict:
    fs = rf.merged(folder, f"stress_{tag}")
    if not fs:
        raise FileNotFoundError(f"{folder}: no stress_{tag}.dat")
    steps, sig = ss.read_stress(fs)
    t = steps * timestep_fs / 1e6 - ramp_ps / 1000.0          # ns from the end of the ramp
    hold = t >= 0
    th, sh = t[hold], sig[hold]
    length = float(th.max()) if len(th) else 0.0
    w = min(window_ns, length / 2) if length > 0 else 0.0
    pl = ss.plateau(th, sh, w, min(0.5, w / 10)) if w > 0 and len(th) > 20 else None
    edges = np.arange(0.0, length + 1e-12, block_ns)
    blocks = [(float(a + block_ns / 2), float(sh[(th >= a) & (th < a + block_ns)].mean()))
              for a in edges if ((th >= a) & (th < a + block_ns)).sum() >= 2]
    return {"tag": tag, "files": [p.name for p in fs], "hold_ns": length, "plateau": pl,
            "sigma0_MPa": float(sig[(t >= 0.001) & (t <= 0.003)].mean()) if ((t >= 0.001) & (t <= 0.003)).any()
            else None, "blocks": blocks}


def paired_stress(folder: Path, tag: str, ramp_ps: float, base: str = "base", timestep_fs: float = 1.0,
                  window_ns: float = 5.0) -> dict | None:
    """Plateau of the hold's stress minus the zero-strain hold's, timestep by timestep, over the hold's plateau window
    (the same window as ``hold_stress``). None when the baseline does not cover that window (a short reference hold)."""
    fa, fb = rf.merged(folder, f"stress_{tag}"), rf.merged(folder, f"stress_{base}")
    if not fa or not fb:
        return None
    sa, ya = ss.read_stress(fa)
    sb, yb = ss.read_stress(fb)
    t = sa * timestep_fs / 1e6 - ramp_ps / 1000.0
    hold = t >= 0
    if not hold.any():
        return None
    length = float(t[hold].max())
    w = min(window_ns, length / 2)
    if w <= 0:
        return None
    pl = ss.paired_plateau(sa[hold], ya[hold], sb, yb, t[hold], w, min(0.5, w / 10))
    return pl | {"baseline": base} if pl else None


def strain_job(folder: Path, settings: dict, job: str, analysis: dict | None = None) -> dict:
    a = StepStrainModule().analysis_values(analysis)
    ramp = float(settings["ramp_ps"])
    w, blk = a["plateau_window_ns"], a["plot_block_ns"]
    out = {"kind": "step_strain", "job": job, "T": float(settings["T"]),
           "baseline": hold_stress(folder, "base", 0.0, block_ns=blk, window_ns=w), "holds": {}}
    if job == "off":
        for s in (settings["strain_low"], settings["strain_high"]):
            tag = StepStrain.tag("off", float(s))
            out["holds"][tag] = {**hold_stress(folder, tag, ramp, block_ns=blk, window_ns=w), "strain": float(s),
                                 "exchange": False, "paired": paired_stress(folder, tag, ramp, window_ns=w)}
    else:
        tag = StepStrain.tag("on", float(settings["strain_on"]))
        out["holds"][tag] = {**hold_stress(folder, tag, ramp, block_ns=blk, window_ns=w),
                             "strain": float(settings["strain_on"]), "exchange": True,
                             "paired": paired_stress(folder, tag, ramp, window_ns=w),
                             "topology": rf.exchange_topology(folder, tag, None, wanted=a["wanted_per_bond"]),
                             "conservation": rf.hold_conservation(folder, tag)}
    return out


def arrhenius_mapping(T: float, tau_sim_ns: float | None, ref: dict) -> dict:
    """τ_real(T) = τ_ref exp(Ea/R (1/T - 1/T_ref)), against the simulated time at the same T."""
    tau_real = float(ref["tau_ref_s"]) * math.exp(float(ref["Ea_kJ_mol"]) * 1000 / R_J
                                                  * (1 / T - 1 / float(ref["T_ref_K"])))
    out = {"T": T, "tau_real_s": tau_real, "source": ref.get("source"), "measured_range_K": ref.get("range_K"),
           "caveats": ["the reference's exchange mechanism and catalysis differ from the model's "
                       "(catalysis folded into the rate, docs/phase3b.md §0)",
                       "the reference τ is of the whole material; the simulated one is of S-S partnerships",
                       "outside the measured temperature range this is an extrapolation"]}
    if tau_sim_ns:
        out |= {"tau_sim_ns": tau_sim_ns, "acceleration": tau_real / (tau_sim_ns * 1e-9)}
    rng = ref.get("range_K")
    out["extrapolated"] = bool(rng and not (rng[0] <= T <= rng[1]))
    return out


def _stress_plateau(hold: dict, use_paired: bool) -> dict | None:
    return hold.get("paired") if use_paired else hold.get("plateau")


def strain_group(project, results: list[dict]) -> dict:
    """The group's checks, in order: the two-strain check, the plateau against an independent modulus, exchange on
    against off (paired by replica network), the topological relaxation and the Arrhenius mapping. Stresses are the
    paired strained - unstrained plateaus when every job of the comparison has a paired baseline; else the raw
    plateaus (``stress_basis`` says which)."""
    offs = sorted((r for r in results if r["job"] == "off"), key=lambda r: r.get("replica") or 0)
    ons = sorted((r for r in results if r["job"] == "on"), key=lambda r: r.get("replica") or 0)
    out = {"property": "stress_relaxation", "n_off": len(offs), "n_on": len(ons)}
    paired = all(h.get("paired") for r in results for h in r["holds"].values())
    out["stress_basis"] = ("paired: strained - unstrained stress over the same window (paired zero-strain baseline)"
                           if paired else "raw plateau (the zero-strain baseline is not paired: a short reference "
                                          "hold, or a hold the baseline does not cover)")
    if offs:
        tags = sorted(offs[0]["holds"], key=lambda t: offs[0]["holds"][t]["strain"])
        strains = tuple(offs[0]["holds"][t]["strain"] for t in tags[:2])
        pls = [(_stress_plateau(r["holds"][tags[0]], paired), _stress_plateau(r["holds"][tags[1]], paired))
               for r in offs]
        pls = [x for x in pls if x[0] and x[1]]
        if pls:
            chk = ss.two_strain_check(strains, pls)
            out["two_strain_check"] = chk
            out["scatter"] = {"two_strain_difference": {      # for the noise registry (ADR-0028 §4)
                "values": [b["mean"] - a["mean"] for a, b in pls],
                "thermal_se": [math.hypot(a["se"], b["se"]) for a, b in pls], "unit": "MPa",
                "window_ps": 1000.0 * float(np.mean([a.get("window_ns", 0.0) for a, _ in pls]))}}
            if paired:
                raw = [(r["holds"][tags[0]]["plateau"], r["holds"][tags[1]]["plateau"]) for r in offs
                       if r["holds"][tags[0]]["plateau"] and r["holds"][tags[1]]["plateau"]]
                out["two_strain_check_raw"] = ss.two_strain_check(strains, raw)["outcome"] if raw else None
            T = offs[0]["T"]
            ref = refs.get(project, "rubbery_modulus")
            if ref:
                G_ref = float(ref["E_prime_MPa"]) / 3.0 * T / float(ref["T_K"])
                out["independent_modulus"] = {
                    "G_ref_MPa": G_ref, "G_model_MPa": chk["G_MPa"]["high"], "ratio": chk["G_MPa"]["high"][0] / G_ref,
                    "source": ref.get("source"),
                    "basis": f"G = E'/3 (incompressible rubber) at {float(ref['T_K']):g} K, scaled to {T:g} K "
                             "with G proportional to T"}
    if ons:
        tag = next(iter(ons[0]["holds"]))
        off_tag = tag.replace("on", "off")
        s_on = [r["holds"][tag]["plateau"]["mean"] for r in ons if r["holds"][tag]["plateau"]]
        off_same = [r["holds"][off_tag]["plateau"]["mean"] for r in offs
                    if off_tag in r["holds"] and r["holds"][off_tag]["plateau"]]
        out["exchange"] = {"tag": tag, "sigma_on_MPa": mean_se(s_on) if s_on else None,
                           "sigma_off_same_strain_MPa": mean_se(off_same) if off_same else None}
        by_rep = {r.get("replica"): r for r in offs}
        pairs = []
        for k, r in enumerate(ons):
            o = by_rep.get(r.get("replica")) if r.get("replica") is not None else (offs[k] if k < len(offs) else None)
            if o is None or off_tag not in o["holds"]:
                continue
            a, b = _stress_plateau(o["holds"][off_tag], paired), _stress_plateau(r["holds"][tag], paired)
            if a and b:
                pairs.append((a, b))
        if pairs:
            out["exchange"]["on_vs_off"] = ss.exchange_contrast([a for a, _ in pairs], [b for _, b in pairs],
                                                                float(ons[0]["holds"][tag]["strain"]))
            out.setdefault("scatter", {})["on_minus_off"] = {
                "values": [b["mean"] - a["mean"] for a, b in pairs],
                "thermal_se": [math.hypot(a["se"], b["se"]) for a, b in pairs], "unit": "MPa",
                "window_ps": 1000.0 * float(np.mean([b.get("window_ns", 0.0) for _, b in pairs]))}
        tops = [r["holds"][tag]["topology"] for r in ons if r["holds"][tag].get("topology")]
        if tops:
            out["exchange"]["partner_changes_per_bond"] = mean_se([t["partner_changes_per_bond_mean"] for t in tops])
            out["exchange"]["reached_wanted"] = all(t["reached"] for t in tops)
            more = [t["more_ns_needed"] for t in tops if t["more_ns_needed"] is not None]
            out["exchange"]["extend_ns"] = math.ceil(max(more)) if more and all(math.isfinite(m) for m in more) else (
                None if not more else math.inf)
            ar = refs.get(project, "arrhenius")
            taus = [t["kww"]["tau"] / 1000.0 for t in tops if t.get("kww") and t["kww"].get("tau")]   # ps -> ns
            out["exchange"]["tau_partnerships_ns"] = mean_se(taus) if taus else None
            out["exchange"]["tau_extrapolated"] = any(not t["kww"].get("reached_1_over_e", False) for t in tops
                                                      if t.get("kww"))
            left = [t["fraction_intact"][-1] for t in tops if t.get("fraction_intact")]
            out["exchange"]["fraction_original_left"] = mean_se(left) if left else None
            out["exchange"]["primary_observable"] = (
                "the topological relaxation (fraction of the original partnerships intact, KWW τ*) is the primary "
                "exchange observable; stress relaxation is not resolvable at this size (docs/phase3b.md §19)")
            if ar:
                out["exchange"]["arrhenius"] = arrhenius_mapping(ons[0]["T"], mean_se(taus)[0] if taus else None, ar)
    first = out.get("two_strain_check", {}).get("outcome")
    out["report_first"] = (f"two-strain check: {first}" if first else "two-strain check: not available yet")
    out["interpret_exchange"] = first == "pass"
    return out


class StepStrainModule(PropertyModule):
    id = "step_strain"
    name = "Stress relaxation (step strain, exchange off and on)"
    property = "stress_relaxation"
    version = "2"
    protocol = StepStrain
    analysis_schema: ClassVar[Schema] = {
        "plateau_window_ns": (5.0, "ns", "the plateau is the mean of the hold's last part (at most half the hold)"),
        "plot_block_ns": (0.1, "ns", "block means of σ(t) for the plots"),
        "wanted_per_bond": (float(rf.PARTNER_CHANGES_WANTED), "", "partner changes per dynamic bond an exchange hold "
                                                                    "should reach (user, 2026-11-22)"),
    }

    def default_job(self) -> str:
        return "off"

    def needs(self, run: dict, job: str) -> list[Need]:
        out = [Need("stress_base.dat", "the zero-strain stress diagonal", "1 ps")]
        if job == "off":
            tags = [StepStrain.tag("off", float(run["strain_low"])), StepStrain.tag("off", float(run["strain_high"]))]
        else:
            tags = [StepStrain.tag("on", float(run["strain_on"]))]
        out += [Need(f"stress_{t}.dat", f"the stress diagonal of hold {t}", "1 ps") for t in tags]
        if job == "on":
            t = tags[0]
            out += [Need(f"bonds.{t}.dump", "the dynamic bonds", "bond_dump_ps", "bond_dump_ps"),
                    Need("eq*.data", "the state the holds start from (eq.data; eqT.data in the jobs of 2026-11-23)"),
                    Need(f"{t}.data", "the state at the hold's end", optional=True)]
        return out

    def analyse_run(self, folder, run, job, analysis):
        return strain_job(folder, run, job, analysis)

    def summarise(self, project, results, analysis):
        return strain_group(project, results)

    def values(self, g):
        out = []
        chk = g.get("two_strain_check") or {}
        for k in ("low", "high"):
            G = (chk.get("G_MPa") or {}).get(k)
            if G:
                out.append({"name": f"G ({k} strain)", "value": G[0], "se": G[1], "unit": "MPa"})
        x = g.get("exchange") or {}
        if x.get("tau_partnerships_ns"):
            out.append({"name": "τ* of the partnerships (KWW)", "value": x["tau_partnerships_ns"][0],
                        "se": x["tau_partnerships_ns"][1], "unit": "ns"})
        if x.get("partner_changes_per_bond"):
            out.append({"name": "partner changes per bond", "value": x["partner_changes_per_bond"][0],
                        "se": x["partner_changes_per_bond"][1], "unit": ""})
        return out

    def checks(self, g):
        out = []
        chk = g.get("two_strain_check")
        if chk:
            out.append({"name": "two-strain check", "outcome": chk["outcome"],
                        "text": f"{chk.get('text', '')}; stress basis: {g['stress_basis']}"})
        ov = (g.get("exchange") or {}).get("on_vs_off")
        if ov:
            out.append({"name": "exchange on against off", "outcome": ov.get("outcome", ""),
                        "text": ov.get("text", "") if g.get("interpret_exchange") else
                        f"{ov.get('text', '')}; not interpreted: the two-strain check did not pass"})
        return out

    def labels(self, results, group):
        T = sorted({r["T"] for r in results})
        return {**super().labels(results, group), "T_K": T[0] if len(T) == 1 else T}

    def series(self, r):
        curves = []
        for tag, h in [("base", r.get("baseline") or {}), *r.get("holds", {}).items()]:
            b = h.get("blocks") or []
            if b:
                curves.append({"name": f"σ(t) {tag}" + (" (exchange)" if h.get("exchange") else ""),
                               "x": [x for x, _ in b], "y": [y for _, y in b], "style": "line"})
            pl = h.get("plateau")
            if pl and b:
                t1 = b[-1][0]
                curves.append({"name": f"plateau {tag}: {pl['mean']:.2f} ± {pl['se']:.2f} MPa",
                               "x": [t1 - pl["window_ns"], t1], "y": [pl["mean"], pl["mean"]], "style": "fit"})
        return {"x": "time from the end of the ramp (ns)", "y": "deviatoric stress (MPa)", "curves": curves}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    needs_structure = True
    # docs/phase3b.md §19: the 2026-11-24 acceptance test, three networks of 4,032 atoms, 10 ns holds at 600 K.
    # s_rep = √(s_obs² − ⟨SE_th²⟩) of the per-network values (tests/test_feasibility recomputes them from the jobs).
    reference_scatter = {
        "two_strain_difference": {"s_rep": 6.85, "thermal_se_per_replica": 3.17, "window_ps": 5000.0,
                                  "atoms": 4032, "unit": "MPa", "source":
                                  "docs/phase3b.md §19, the 2026-11-24 step-strain acceptance test (3 networks)"},
        "on_minus_off": {"s_rep": 13.42, "thermal_se_per_replica": 3.10, "window_ps": 5000.0,
                         "atoms": 4032, "unit": "MPa", "source":
                         "docs/phase3b.md §19, the 2026-11-24 step-strain acceptance test (3 networks)"},
    }

    def noise_run(self, run):
        return float(run["T"]), 0                      # the stress at a fixed box: NVT

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        a = self.analysis_values()
        T = float(run["T"])
        ns = noise.get("deviatoric_stress")

        def window_ps(hold_ns: float) -> float:
            return min(a["plateau_window_ns"], float(hold_ns) / 2.0) * 1000.0

        def f(e: float) -> float:                      # σ / G of a neo-Hookean rubber at engineering strain e
            lam = 1.0 + e
            return lam ** 2 - 1.0 / lam

        G = fz.rubber_modulus(structure, T) if structure else None
        lo, hi = float(run["strain_low"]), float(run["strain_high"])
        sig = G["phantom_MPa"] * (f(hi) - f(lo)) if G else None
        basis = (f"neo-Hookean σ = G(λ² − 1/λ) at strains {lo:g} and {hi:g}, {G['basis']}" if G else "")
        w1 = window_ps(run["hold_off_ns"])
        sc1 = fz.replica_scatter(self.id, "two_strain_difference", atoms,
                                 self.reference_scatter.get("two_strain_difference"))
        th, tb = fz.thermal_part(math.sqrt(2.0) * ns.se(w1, atoms) if ns else None, sc1, atoms, w1)
        out = [fz.verdict(f"two-strain difference σ({hi:g}) − σ({lo:g})", "MPa", sig, basis, th, sc1, replicas, atoms,
                          cost_su, tb)]
        if int(run.get("exchange", 1)):
            e = float(run["strain_on"])
            sig2 = -G["phantom_MPa"] * f(e) if G else None
            basis2 = (f"at most: the whole phantom rubber stress at strain {e:g} relaxed by the exchange, "
                      f"{G['basis']}" if G else "")
            w2 = window_ps(min(float(run["hold_on_ns"]), float(run["hold_off_ns"])))
            sc2 = fz.replica_scatter(self.id, "on_minus_off", atoms, self.reference_scatter.get("on_minus_off"))
            th2, tb2 = fz.thermal_part(math.sqrt(2.0) * ns.se(w2, atoms) if ns else None, sc2, atoms, w2)
            out.append(fz.verdict(f"exchange on − off at strain {e:g}", "MPa", sig2, basis2, th2, sc2, replicas, atoms,
                                  cost_su, tb2))
        return out
