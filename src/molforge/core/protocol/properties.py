"""Property protocols that run on any system (ADR-0023): the glass-transition scan, step-strain relaxation and the
exchange rate against temperature.

A ``PropertyProtocol`` turns a system's ``Settings`` (styles, data file, parameters), a context (for exchange: the
recipe's reaction templates) and the user's settings (``schema``) into the job(s) of one replica, each a ``Protocol``
of stages that converts to and from its LAMMPS script like any other (ADR-0005). The preflight checks, the smoke test,
the cost and the analysis use these jobs (ADR-0023 §3-5).

Reference case: the DGEBA + 4-AFD vitrimer. These protocols generate inputs that do what the cluster inputs of
docs/phase3b.md §9 did (``signature.signature`` equal; tests/test_property_protocols.py).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import ClassVar

from .checkpoint import split_ns
from .script import Protocol, Settings
from .stages import Schema

DYNAMIC_BONDS = "# molforge-dynamic-bonds:"


@dataclass
class Job:
    """One job of a replica: its protocol and simulated ns per kind (``md``, ``exchange``) for the cost."""
    name: str
    protocol: Protocol
    ns: dict[str, float] = field(default_factory=dict)

    def script(self) -> str:
        return self.protocol.to_script()


class PropertyProtocol:
    id: ClassVar[str] = ""
    name: ClassVar[str] = ""
    property: ClassVar[str] = ""
    version: ClassVar[str] = "1"
    schema: ClassVar[Schema] = {}
    default_replicas: ClassVar[int] = 3           # property results: 3 replicas (2026-11-16); viscosity 30 (ADR-0033)

    def values(self, **given) -> dict:
        unknown = set(given) - set(self.schema)
        if unknown:
            raise KeyError(f"{self.id}: unknown setting(s) {sorted(unknown)}")
        return {k: given.get(k, d) for k, (d, _u, _h) in self.schema.items()}

    def _protocol(self, settings: Settings, ctx: dict, title: str, seed: int, T_init: float) -> Protocol:
        st = replace(settings, seed=int(seed), T_init=float(T_init))
        pre = f"# MolForge protocol: {title}\n# molforge-property: {self.property}\n# protocol: {self.id} v{self.version}"
        labels = (ctx.get("exchange") or {}).get("dyn_bond_labels")
        if labels:                  # read back by the analysis (protocol/analysis.declared_bond_types)
            pre += f"\n{DYNAMIC_BONDS} {' '.join(labels)}"
        return Protocol(name=title, settings=st, ctx=dict(ctx), preamble=pre)

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        raise NotImplementedError

    def uses_exchange(self, values: dict) -> bool:
        """True when a job runs the recipe's exchange reactions (it needs ``ctx["exchange"]``)."""
        return False


class TgScan(PropertyProtocol):
    id = "tg_scan"
    name = "Glass transition (cooling scan)"
    property = "tg"
    schema: ClassVar[Schema] = {
        "T_start": (450.0, "K", "temperature the system starts from (velocities are drawn at it)"),
        "T_high": (600.0, "K", "melt temperature: the scan starts here"),
        "T_low": (300.0, "K", "the scan ends here"),
        "step": (10.0, "K", "temperature step"),
        "ps_per_step": (200.0, "ps", "time per step; the cooling rate is step / ps_per_step"),
        "heat_ps": (150.0, "ps", "ramp from T_start to T_high"),
        "hold_ps": (350.0, "ps", "hold at T_high before cooling"),
        "P": (1.0, "atm", "pressure"),
        "seed": (9101, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        rate = v["step"] / v["ps_per_step"] * 1000.0
        p = self._protocol(settings, ctx or {}, f"glass transition scan, {v['T_high']:g} -> {v['T_low']:g} K at "
                           f"{rate:g} K/ns", v["seed"], v["T_start"])
        p.add("heat_equilibrate", "melt", T_start=v["T_start"], T=v["T_high"], P=v["P"], heat_ps=v["heat_ps"],
              hold_ps=v["hold_ps"], avg_ps=0.0, nvt_ps=0.0)
        p.add("cool_scan", "scan", T_high=v["T_high"], T_low=v["T_low"], step=v["step"], ps_per_step=v["ps_per_step"],
              P=v["P"])
        return [Job("scan", p, split_ns(p))]


def with_retro_probability(ctx: dict, v: dict) -> dict:
    """``ctx`` with a dissociative mechanism's retro probability written into its fix lines (``{prob_retro}``), when
    the protocol's ``prob_retro`` is set (>= 0); otherwise the lines keep the placeholder, which falls back to prob."""
    x = ctx.get("exchange")
    p = float(v.get("prob_retro", -1.0))
    if not x or p < 0:
        return ctx
    if p > 1:
        raise ValueError("prob_retro is a probability per attempt, between 0 and 1")
    return {**ctx, "exchange": {**x, "fix": [ln.replace("{prob_retro}", repr(p)) for ln in x["fix"]]}}


class StepStrain(PropertyProtocol):
    id = "step_strain"
    name = "Stress relaxation (step strain, exchange off and on)"
    property = "stress_relaxation"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "temperature of the holds (above Tg + 50 K: preflight, ADR-0023)"),
        "T_start": (450.0, "K", "temperature the system starts from"),
        "strain_low": (0.20, "", "first exchange-off strain (two-strain rubber-elasticity check)"),
        "strain_high": (0.30, "", "second exchange-off strain"),
        "strain_on": (0.30, "", "strain of the exchange-on hold"),
        "ramp_ps": (10.0, "ps", "time over which each strain is applied"),
        "hold_off_ns": (10.0, "ns", "each exchange-off hold"),
        "hold_on_ns": (10.0, "ns", "the exchange-on hold (first stage; extendable from its checkpoints)"),
        "paired_baseline": (1, "", "1 = a paired zero-strain hold in each job: the same starting state and time window "
                                   "as the strained holds, and the strained - unstrained stress is reported (user, "
                                   "2026-11-24); 0 = a short reference hold of baseline_ps"),
        "baseline_ps": (200.0, "ps", "the zero-strain reference hold when paired_baseline is 0"),
        "ckpt_ns": (1.0, "ns", "checkpoint interval in every hold"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "prob_retro": (-1.0, "", "a dissociative mechanism's retro reactions (Diels-Alder): probability per attempt; "
                                 "-1 = the same as prob"),
        "heat_ps": (150.0, "ps", "ramp from T_start to T"),
        "hold_ps": (350.0, "ps", "NPT hold at T"),
        "avg_ps": (200.0, "ps", "last part of the NPT hold averaged for the box volume"),
        "nvt_ps": (100.0, "ps", "NVT at the mean volume before the baseline"),
        "seed": (9201, "", "velocity seed (each replica gets its own); the exchange seed is seed + 7"),
        "exchange": (1, "", "1 = also the exchange-on job (needs the recipe's exchange templates)"),
    }

    @staticmethod
    def tag(prefix: str, strain: float) -> str:
        return f"{prefix}{round(strain * 100):d}"

    def uses_exchange(self, values: dict) -> bool:
        return int(values.get("exchange", 0)) == 1

    def _equilibrate(self, p: Protocol, v: dict, hold_ns: float, **exchange) -> None:
        """Equilibrate, then the zero-strain hold. Paired (the default): restored from eq.data like every strained
        hold, as long as a strained hold's ramp and hold together (so the timesteps line up), checkpointed, and with
        the exchange reactions when the job's strained hold has them."""
        p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T"], heat_ps=v["heat_ps"],
              hold_ps=v["hold_ps"], avg_ps=v["avg_ps"], nvt_ps=v["nvt_ps"])
        if int(v["paired_baseline"]):
            p.add("restore", "restore")
            p.add("strain_hold", "base", T=v["T"], strain=0.0, ramp_ps=0.0,
                  hold_ns=float(hold_ns) + float(v["ramp_ps"]) / 1000.0, ckpt_ns=v["ckpt_ns"], **exchange)
        else:
            p.add("strain_hold", "base", T=v["T"], strain=0.0, ramp_ps=0.0, hold_ns=v["baseline_ps"] / 1000.0,
                  ckpt_ns=0.0)

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        ctx = with_retro_probability(ctx or {}, v)
        off = self._protocol(settings, ctx, f"step strain at {v['T']:g} K, exchange off", v["seed"], v["T_start"])
        self._equilibrate(off, v, v["hold_off_ns"])
        for s in (v["strain_low"], v["strain_high"]):
            off.add("restore", "restore")
            off.add("strain_hold", self.tag("off", s), T=v["T"], strain=s, ramp_ps=v["ramp_ps"],
                    hold_ns=v["hold_off_ns"], ckpt_ns=v["ckpt_ns"])
        out = [Job("off", off, split_ns(off))]
        if int(v["exchange"]):
            if "exchange" not in ctx:
                raise KeyError("the exchange-on job needs the recipe's exchange templates (ctx['exchange'])")
            on = self._protocol(settings, ctx, f"step strain at {v['T']:g} K, exchange on", v["seed"], v["T_start"])
            xs = {"exchange": 1, "prob": v["prob"], "seed": int(v["seed"]) + 7}
            self._equilibrate(on, v, v["hold_on_ns"], **xs)
            on.add("restore", "restore")
            on.add("strain_hold", self.tag("on", v["strain_on"]), T=v["T"], strain=v["strain_on"],
                   ramp_ps=v["ramp_ps"], hold_ns=v["hold_on_ns"], ckpt_ns=v["ckpt_ns"], **xs)
            out.append(Job("on", on, split_ns(on)))
        return out


class ExchangeRate(PropertyProtocol):
    """Exchange rate against temperature (ADR-0023 §5): per temperature one job, the network equilibrated at T, then a
    zero-strain NVT hold with the recipe's exchange reactions and the dynamic bonds dumped. The analysis counts partner
    changes per bond per ns at each T, fits an Arrhenius law to the simulated rate, and checks that every run conserved
    the network. By default the probability per attempt is the same at every T, so the fitted activation energy is that
    of the encounters at this probability, not of the chemistry; with ``Ea_kJ_mol`` (a measured activation energy) the
    probability scales with T as exp(-Ea/R (1/T - 1/T_ref)), so the fit includes it. The rate is an accelerated
    simulation rate either way."""
    id = "exchange_rate"
    name = "Exchange rate against temperature"
    property = "exchange_rate"
    schema: ClassVar[Schema] = {
        "T_low": (500.0, "K", "lowest temperature"),
        "T_high": (650.0, "K", "highest temperature"),
        "T_step": (50.0, "K", "temperature step (one job per temperature)"),
        "T_start": (450.0, "K", "temperature the system starts from"),
        "hold_ns": (2.0, "ns", "exchange hold at each temperature"),
        "prob": (0.01, "", "exchange probability per attempt (at T_ref when Ea_kJ_mol is set, else at every T)"),
        "Ea_kJ_mol": (-1.0, "kJ/mol", "activation energy that scales the probability with temperature, "
                                      "prob x exp(-Ea/R (1/T - 1/T_ref)), from a measurement with its source "
                                      "(dioxaborolane: 15.9, ADR-0053); -1 = the same probability at every T"),
        "T_ref": (-1.0, "K", "temperature at which prob applies when Ea_kJ_mol is set; -1 = T_high (so no "
                             "probability exceeds prob)"),
        "prob_retro": (-1.0, "", "a dissociative mechanism's retro reactions (Diels-Alder): probability per attempt; "
                                 "-1 = the same as prob"),
        "bond_dump_ps": (10.0, "ps", "interval of the dynamic-bond dump (partner changes are counted between dumps)"),
        "ckpt_ns": (1.0, "ns", "checkpoint interval in each hold"),
        "heat_ps": (150.0, "ps", "ramp from T_start to T"),
        "hold_ps": (350.0, "ps", "NPT hold at T"),
        "avg_ps": (200.0, "ps", "last part of the NPT hold averaged for the box volume"),
        "nvt_ps": (100.0, "ps", "NVT at the mean volume before the exchange hold"),
        "seed": (9301, "", "velocity seed (each replica gets its own); the exchange seed is seed + 7"),
    }

    def temperatures(self, v: dict) -> list[float]:
        lo, hi, step = float(v["T_low"]), float(v["T_high"]), float(v["T_step"])
        if step <= 0 or hi < lo:
            raise ValueError("the temperatures need T_low <= T_high and a positive T_step")
        n = int(round((hi - lo) / step))
        return [round(lo + k * step, 6) for k in range(n + 1)]

    @staticmethod
    def tag(T: float) -> str:
        return f"x{T:.0f}"

    def probability(self, v: dict, T: float) -> float:
        """The probability per attempt at T: prob, or with an activation energy prob x exp(-Ea/R (1/T - 1/T_ref))."""
        prob, Ea = float(v["prob"]), float(v.get("Ea_kJ_mol", -1.0))
        if Ea < 0:
            return prob
        T_ref = float(v.get("T_ref", -1.0))
        T_ref = float(v["T_high"]) if T_ref <= 0 else T_ref
        p = prob * math.exp(-Ea * 1000.0 / 8.314462618 * (1.0 / T - 1.0 / T_ref))
        if p > 1.0:
            raise ValueError(f"the probability at {T:g} K would be {p:.3g} (> 1): lower prob or raise T_ref")
        return p

    def uses_exchange(self, values: dict) -> bool:
        return True

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        ctx = with_retro_probability(ctx or {}, v)
        if "exchange" not in ctx:
            raise KeyError("the exchange rate needs the recipe's exchange templates (ctx['exchange'])")
        out = []
        for T in self.temperatures(v):
            p = self._protocol(settings, ctx, f"exchange rate at {T:g} K", v["seed"], v["T_start"])
            p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=T, heat_ps=v["heat_ps"],
                  hold_ps=v["hold_ps"], avg_ps=v["avg_ps"], nvt_ps=v["nvt_ps"])
            p.add("strain_hold", self.tag(T), T=T, strain=0.0, ramp_ps=0.0, hold_ns=v["hold_ns"], ckpt_ns=v["ckpt_ns"],
                  exchange=1, prob=self.probability(v, T), seed=int(v["seed"]) + 7, bond_dump_ps=v["bond_dump_ps"])
            out.append(Job(f"T{T:.0f}", p, split_ns(p)))
        return out


class Weld(PropertyProtocol):
    """Welding of two slabs (ADR-0025; user decisions 2026-11-25). The system is a stack of two separately cured slabs
    (``react/weld.stack``), periodic along z, so it has two interfaces. Per replica two jobs from the same stack:
    exchange off (the paired baseline) and exchange on. Each equilibrates (NPT along z, the in-plane cell kept: the gaps
    close),
    holds at T with the z density profiles of both slabs recorded (and, when on, the recipe's exchange reactions and
    the dynamic-bond dump), then pulls the stack apart along z. ``ctx["weld"]``: the stack's record (the system is a
    stack); each replica's ``weld.groups`` gives its own slab A atom count."""
    id = "weld"
    name = "Welding of two slabs (exchange off and on; pull test)"
    property = "weld"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "temperature of the weld hold and the pull (above Tg + 50 K: preflight, ADR-0023)"),
        "T_start": (450.0, "K", "temperature the stack starts from"),
        "P": (1.0, "atm", "pressure of the equilibration and the pull's lateral pressure"),
        "hold_ns": (5.0, "ns", "the weld hold (extendable from its checkpoints)"),
        "profile_ps": (50.0, "ps", "interval of the z density profiles of each slab"),
        "bins": (200, "", "bins of the profiles along z"),
        "ckpt_ns": (1.0, "ns", "checkpoint interval in the weld hold"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "prob_retro": (-1.0, "", "a dissociative mechanism's retro reactions (Diels-Alder): probability per attempt; "
                                 "-1 = the same as prob"),
        "bond_dump_ps": (10.0, "ps", "interval of the dynamic-bond dump (bonds across the interfaces)"),
        "pull": (1, "", "1 = a pull test along z after the hold"),
        "pull_rate": (1.0, "1/ns", "engineering strain rate of the pull"),
        "pull_strain": (1.5, "", "the pull ends at this strain"),
        "heat_ps": (150.0, "ps", "ramp from T_start to T"),
        "hold_ps": (350.0, "ps", "NPT hold at T (the gaps between the slabs close here)"),
        "nvt_ps": (100.0, "ps", "NVT at the equilibrated box before the weld hold"),
        "seed": (9401, "", "velocity seed (each replica gets its own); the exchange seed is seed + 7"),
        "exchange": (1, "", "1 = also the exchange-on job (needs the recipe's exchange templates)"),
    }

    def uses_exchange(self, values: dict) -> bool:
        return int(values.get("exchange", 0)) == 1

    @staticmethod
    def n_a(ctx: dict) -> int:
        w = (ctx or {}).get("weld") or {}
        if int(w.get("n_a", 0)) < 1:
            raise KeyError("the weld protocol runs on a two-slab stack: ctx['weld'] (weld.json) gives slab A's atoms")
        return int(w["n_a"])

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        # z only: the in-plane cell is the slabs' (packed and cured with it); a weakly cured, liquid-like stack under an
        # anisotropic barostat drifts in shape at constant volume (x 19.8 -> 14.6 Å, z 49 -> 72 Å in 20 ps, trial
        # 2026-11-25), and the interface area with it
        ctx = {**with_retro_probability(ctx or {}, v), "barostat": "z"}
        self.n_a(ctx)                                         # refuses a system that is not a weld stack
        modes = ["off"] + (["on"] if int(v["exchange"]) else [])
        if "on" in modes and "exchange" not in ctx:
            raise KeyError("the exchange-on job needs the recipe's exchange templates (ctx['exchange'])")
        out = []
        for mode in modes:
            p = self._protocol(settings, ctx, f"weld at {v['T']:g} K, exchange {mode}", v["seed"], v["T_start"])
            p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T"], P=v["P"], heat_ps=v["heat_ps"],
                  hold_ps=v["hold_ps"], avg_ps=0.0, nvt_ps=v["nvt_ps"])
            xs = {"exchange": 1, "prob": v["prob"], "seed": int(v["seed"]) + 7} if mode == "on" else {}
            p.add("weld_hold", f"weld_{mode}", T=v["T"], hold_ns=v["hold_ns"], profile_ps=v["profile_ps"],
                  bins=int(v["bins"]), ckpt_ns=v["ckpt_ns"], bond_dump_ps=v["bond_dump_ps"], **xs)
            if int(v["pull"]):
                p.add("restore_from", f"weld_{mode}")
                p.add("pull", f"pull_{mode}", T=v["T"], P=v["P"], rate=v["pull_rate"], strain_max=v["pull_strain"])
            out.append(Job(mode, p, split_ns(p)))
        return out


class LiquidValidation(PropertyProtocol):
    """Density and heat of vaporisation of a liquid against measured values (ADR-0028 §7; the charge benchmark's
    protocol, docs/benchmark.md): minimise, NVT, NPT until the density settles, production. The gas phase (one
    molecule, no periodic box) runs on this computer (``properties.liquid.run_gas_here``; user decision
    2026-11-18), so it is not a job of the bundle."""
    id = "liquid_validation"
    name = "Liquid validation (density and heat of vaporisation)"
    property = "liquid"
    schema: ClassVar[Schema] = {
        "T": (298.15, "K", "temperature (the measurements' temperature)"),
        "P": (1.0, "atm", "pressure"),
        "nvt_ps": (20.0, "ps", "NVT after the minimisation"),
        "min_ns": (1.0, "ns", "NPT at least this long before the density is tested"),
        "max_ns": (3.0, "ns", "longest NPT (user decision 2026-11-18); a box not settled by then is flagged"),
        "block_ps": (250.0, "ps", "blocks whose mean densities are compared"),
        "tol": (1.0e-3, "", "settled when two consecutive block means differ by less than this (relative)"),
        "prod_ns": (2.0, "ns", "production"),
        "gas_ns": (5.0, "ns", "gas-phase run of one molecule, here (after 100 ps of equilibration)"),
        "n_molecules": (0, "", "molecules in the box (0 = counted from the data file)"),
        "liquid": ("", "", "the reference's key: one of the benchmark's liquids, or empty for the project's own "
                           "(system/references.json, key liquid)"),
        "seed": (4928459, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        T = float(v["T"])
        p = self._protocol(settings, ctx or {}, f"liquid validation at {T:g} K: density and the liquid's energy",
                           v["seed"], T)
        p.add("minimize", "minimise")
        p.add("nvt", "nvt", T_start=T, T_stop=T, steps=int(round(float(v["nvt_ps"]) * 1000)), thermo_every=1000,
              dump_every=0)
        p.add("settle_produce", "liquid", T=T, P=v["P"], min_ns=v["min_ns"], max_ns=v["max_ns"],
              block_ps=v["block_ps"], tol=v["tol"], prod_ns=v["prod_ns"])
        return [Job("liquid", p, split_ns(p))]


class CohesiveEnergy(LiquidValidation):
    """Cohesive energy density and the Hildebrand solubility parameter of a liquid or an uncured mixture (ADR-0031 §1;
    user 2026-12-03): liquid validation's runs, with one gas-phase molecule of each species run here. A crosslinked
    network is refused: it has no separable molecules, so CED is not defined for it."""
    id = "cohesive_energy"
    name = "Cohesive energy density (liquids and uncured mixtures)"
    property = "cohesive_energy"
    schema: ClassVar[Schema] = {
        **LiquidValidation.schema,
        "liquid": ("", "", "a pure liquid's name (its gas phase is <name>_r<k>); empty for a mixture"),
        "species": ("", "", "a mixture's species and counts in the box, as name:count,name:count (each name's gas "
                            "phase is run here); empty for a pure liquid"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        if (ctx or {}).get("network"):
            raise KeyError("cohesive energy density needs separable molecules: a crosslinked network is one molecule, "
                           "so CED is not defined for it (ADR-0031). Its uncured resin's CED is: run this on the "
                           "monomer mixture")
        v = {k: x for k, x in self.values(**given).items() if k in LiquidValidation.schema}
        jobs = LiquidValidation.jobs(self, settings, ctx, **v)
        for j in jobs:
            j.protocol.name = j.protocol.name.replace("liquid validation", "cohesive energy density")
            j.protocol.preamble = j.protocol.preamble.replace("liquid validation", "cohesive energy density")
        return jobs


# --------------------------------------------------------------------------- transport in liquids (ADR-0033)
class SelfDiffusion(PropertyProtocol):
    """Self-diffusion of a liquid's molecules (ADR-0033 §1; user 2026-12-03): liquid validation's minimisation, NVT
    and NPT until the density settles; then the volume averaged under NPT, the box scaled to it, and an NVT production
    that writes every molecule's centre of mass. D comes from the mean-square displacement, with the Yeh–Hummer
    box-size correction beside it when a viscosity is known."""
    id = "self_diffusion"
    name = "Self-diffusion (liquids)"
    property = "self_diffusion"
    schema: ClassVar[Schema] = {
        "T": (298.15, "K", "temperature (the measurements' temperature)"),
        "P": (1.0, "atm", "pressure of the NPT that sets the volume"),
        "nvt_ps": (20.0, "ps", "NVT after the minimisation"),
        "min_ns": (1.0, "ns", "NPT at least this long before the density is tested"),
        "max_ns": (3.0, "ns", "longest NPT; a box not settled by then is flagged"),
        "block_ps": (250.0, "ps", "blocks whose mean densities are compared"),
        "tol": (1.0e-3, "", "settled when two consecutive block means differ by less than this (relative)"),
        "vol_ps": (200.0, "ps", "NPT after settling over which the volume is averaged"),
        "prod_ns": (2.0, "ns", "NVT production at the mean volume"),
        "com_ps": (1.0, "ps", "interval of the molecules' centres of mass"),
        "liquid": ("", "", "the reference's key: one of the benchmark's liquids, or empty for the project's own"),
        "seed": (6620011, "", "velocity seed (each replica gets its own)"),
    }
    shear_every: ClassVar[int] = 0

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        if (ctx or {}).get("network"):
            raise KeyError(f"{self.name.split(' (')[0].lower()} is a property of a liquid: a crosslinked network has no "
                           "molecules that flow (ADR-0033)")
        v = self.values(**given)
        T = float(v["T"])
        p = self._protocol(settings, ctx or {}, f"{self.name.split(' (')[0].lower()} at {T:g} K", v["seed"], T)
        p.add("minimize", "minimise")
        p.add("nvt", "nvt", T_start=T, T_stop=T, steps=int(round(float(v["nvt_ps"]) * 1000)), thermo_every=1000,
              dump_every=0)
        p.add("settle_produce", "settle", T=T, P=v["P"], min_ns=v["min_ns"], max_ns=v["max_ns"],
              block_ps=v["block_ps"], tol=v["tol"], prod_ns=0.0)
        p.add("transport_produce", "transport", T=T, P=v["P"], vol_ps=v["vol_ps"], prod_ns=v["prod_ns"],
              shear_every=self.shear_every_of(v), com_ps=self.com_ps_of(v))
        return [Job("transport", p, split_ns(p))]

    def shear_every_of(self, v: dict) -> int:
        return 0

    def com_ps_of(self, v: dict) -> float:
        return float(v["com_ps"])


class Viscosity(SelfDiffusion):
    """Shear viscosity of a liquid by the time-decomposition method (ADR-0033 §2; Zhang, Otani and Maginn, J. Chem.
    Theory Comput. 2015, 11, 3537): the self-diffusion protocol's settling and fixed-volume NVT, writing the five shear
    components of the pressure tensor; many independent replicas (30 by default), whose running Green–Kubo
    integrals are averaged and fitted with their scatter as the weight."""
    id = "viscosity"
    name = "Shear viscosity (liquids, time-decomposition method)"
    property = "viscosity"
    default_replicas = 30
    schema: ClassVar[Schema] = {
        **{k: v for k, v in SelfDiffusion.schema.items() if k not in ("com_ps", "seed", "min_ns", "max_ns")},
        # each of the 30 replicas settles its own start (independent runs): shorter than liquid validation's
        "min_ns": (0.5, "ns", "NPT at least this long before the density is tested"),
        "max_ns": (2.0, "ns", "longest NPT; a box not settled by then is flagged"),
        "shear_every": (2, "steps", "the shear components every this many steps (instantaneous)"),
        "seed": (7730023, "", "velocity seed (each replica gets its own)"),
    }

    def shear_every_of(self, v: dict) -> int:
        return int(v["shear_every"])

    def com_ps_of(self, v: dict) -> float:
        return 0.0


# --------------------------------------------------------------------------- network mechanics (ADR-0029)
class Tensile(PropertyProtocol):
    """Young's modulus, Poisson's ratio and yield (ADR-0029 §1): NPT at T, then tension along x at a constant
    engineering strain rate with the sides at P (user, 2026-11-29). One axis per replica; replicas are separate
    networks. The strain rate is in every result."""
    id = "tensile"
    name = "Tensile test (Young's modulus, Poisson's ratio, yield)"
    property = "tensile"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature of the test"),
        "T_start": (300.0, "K", "temperature the system starts from"),
        "P": (1.0, "atm", "pressure (equilibration, and the sides during the test)"),
        "rate": (0.2, "1/ns", "engineering strain rate (0.2 /ns = 2e8 /s); stated in every result"),
        "strain_max": (0.15, "", "the test ends at this strain"),
        "out_ps": (1.0, "ps", "interval of the stress-strain output"),
        "heat_ps": (50.0, "ps", "ramp from T_start to T"),
        "hold_ps": (300.0, "ps", "NPT hold at T before the test"),
        "seed": (9501, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        p = self._protocol(settings, ctx or {}, f"tensile test at {v['T']:g} K, {v['rate']:g} /ns along x",
                           v["seed"], v["T_start"])
        p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T"], P=v["P"], heat_ps=v["heat_ps"],
              hold_ps=v["hold_ps"], avg_ps=0.0, nvt_ps=0.0)
        p.add("uniaxial", "x", T=v["T"], P=v["P"], rate=v["rate"], strain_max=v["strain_max"], out_ps=v["out_ps"])
        return [Job("tensile", p, split_ns(p))]


ELASTIC_STATES = [(c, s) for c in range(1, 7) for s in (1, -1)]


def elastic_tag(comp: int, sign: int) -> str:
    return f"e{comp}{'p' if sign > 0 else 'm'}"


class ElasticConstants(PropertyProtocol):
    """The stiffness matrix by finite ± strains (ADR-0029 §2; user, 2026-11-29): from the equilibrated box, 12
    strained states, each with its stress tensor time-averaged at T, or minimised (then labelled "0 K,
    minimised"). No Born / fluctuation route."""
    id = "elastic_constants"
    name = "Elastic constants (finite ± strains)"
    property = "elastic_constants"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "T_start": (300.0, "K", "temperature the system starts from"),
        "P": (1.0, "atm", "pressure of the equilibration"),
        "strain": (0.01, "", "the ± strain of each component"),
        "eq_ps": (20.0, "ps", "NVT at each strained box before its stress is averaged"),
        "avg_ps": (100.0, "ps", "the stress averaged over this at each strained box"),
        "minimise": (0, "", "1 = minimise each strained box instead (0 K, labelled so)"),
        "heat_ps": (50.0, "ps", "ramp from T_start to T"),
        "hold_ps": (300.0, "ps", "NPT hold at T"),
        "box_avg_ps": (200.0, "ps", "last part of the hold averaged for the box volume"),
        "seed": (9601, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        how = "0 K, minimised" if int(v["minimise"]) else f"stress averaged at {v['T']:g} K"
        p = self._protocol(settings, ctx or {}, f"elastic constants, ± {v['strain']:g} strains, {how}", v["seed"],
                           v["T_start"])
        p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T"], P=v["P"], heat_ps=v["heat_ps"],
              hold_ps=v["hold_ps"], avg_ps=v["box_avg_ps"], nvt_ps=0.0)
        for comp, sign in ELASTIC_STATES:
            p.add("strain_state", elastic_tag(comp, sign), T=v["T"], comp=comp, strain=sign * float(v["strain"]),
                  eq_ps=v["eq_ps"], avg_ps=v["avg_ps"], minimise=int(v["minimise"]))
        return [Job("elastic", p, split_ns(p))]


class ShapeMemory(PropertyProtocol):
    """Shape fixity and recovery, exchange off and on (ADR-0029 §3; user, 2026-11-29): heat above Tg, deform, cool
    under load, unload, reheat. Two jobs per replica from the same network: *off*, and *on* with the recipe's
    exchange reactions through the cycle."""
    id = "shape_memory"
    name = "Shape-memory cycle (fixity and recovery, exchange off and on)"
    property = "shape_memory"
    schema: ClassVar[Schema] = {
        "T_high": (600.0, "K", "above Tg (preflight: at least Tg + 50 K)"),
        "T_low": (300.0, "K", "below Tg (preflight: at most Tg - 50 K)"),
        "T_start": (450.0, "K", "temperature the system starts from"),
        "P": (1.0, "atm", "pressure"),
        "strain": (0.30, "", "the programmed strain along x"),
        "rate": (1.0, "1/ns", "engineering strain rate of the deformation"),
        "hold_ps": (200.0, "ps", "hold at T_high and fixed strain"),
        "cool_ps": (300.0, "ps", "cooling under load to T_low"),
        "unload_ps": (200.0, "ps", "unloaded at T_low"),
        "reheat_ps": (300.0, "ps", "reheating to T_high"),
        "recover_ps": (500.0, "ps", "free at T_high"),
        "heat_ps": (150.0, "ps", "ramp from T_start to T_high"),
        "eq_hold_ps": (350.0, "ps", "NPT hold at T_high before the cycle"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "prob_retro": (-1.0, "", "a dissociative mechanism's retro reactions (Diels-Alder): probability per attempt; "
                                 "-1 = the same as prob"),
        "bond_dump_ps": (10.0, "ps", "interval of the dynamic-bond dump of the exchange job"),
        "seed": (9701, "", "velocity seed (each replica gets its own); the exchange seed is seed + 7"),
        "exchange": (1, "", "1 = also the exchange-on job (needs the recipe's exchange templates)"),
    }

    def uses_exchange(self, values: dict) -> bool:
        return int(values.get("exchange", 1)) == 1

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        ctx = with_retro_probability(ctx or {}, v) if self.uses_exchange(v) else (ctx or {})
        out = []
        for name, ex in (("off", 0), ("on", 1)):
            if ex and not self.uses_exchange(v):
                continue
            p = self._protocol(settings, ctx, f"shape-memory cycle {v['T_high']:g}/{v['T_low']:g} K, strain "
                               f"{v['strain']:g}, exchange {name}", v["seed"], v["T_start"])
            p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T_high"], P=v["P"],
                  heat_ps=v["heat_ps"], hold_ps=v["eq_hold_ps"], avg_ps=0.0, nvt_ps=0.0)
            p.add("sm_cycle", name, T_high=v["T_high"], T_low=v["T_low"], P=v["P"], strain=v["strain"],
                  rate=v["rate"], hold_ps=v["hold_ps"], cool_ps=v["cool_ps"], unload_ps=v["unload_ps"],
                  reheat_ps=v["reheat_ps"], recover_ps=v["recover_ps"], exchange=ex, prob=v["prob"],
                  seed=int(v["seed"]) + 7, bond_dump_ps=v["bond_dump_ps"])
            out.append(Job(name, p, split_ns(p)))
        return out


class NoisePilot(PropertyProtocol):
    """The noise pilot (ADR-0028 §4): a short run at the protocol's temperature on replica 1's system that measures
    the standard deviation and correlation time of every quantity the module needs. It runs here before a system's
    first export (user, 2026-11-29), or as a small cluster bundle for a large box. Not a property of its own."""
    id = "noise_pilot"
    name = "Noise pilot"
    property = "noise_pilot"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "the protocol's temperature"),
        "P": (1.0, "atm", "pressure (NPT)"),
        "npt": (0, "", "1 = NPT (density, energy), 0 = NVT (stress at a fixed box)"),
        "equil_ps": (10.0, "ps", "settling before the sampling"),
        "run_ps": (100.0, "ps", "sampled length (100 ps: about 6 minutes for 1,600 atoms on 4 threads here)"),
        "sample_steps": (10, "steps", "one sample every this many steps"),
        "seed": (27182, "", "velocity seed"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        p = self._protocol(settings, ctx or {}, f"noise pilot at {float(v['T']):g} K ({'NPT' if int(v['npt']) else 'NVT'})",
                           v["seed"], v["T"])
        p.add("noise_sample", "noise", T=v["T"], P=v["P"], npt=v["npt"], equil_ps=v["equil_ps"], run_ps=v["run_ps"],
              sample_steps=v["sample_steps"])
        return [Job("noise", p, split_ns(p))]


class Pilot(PropertyProtocol):
    """Speed pilot (ADR-0023 §4): 60 ps NPT at T (the last 50 ps measured) and, for systems with exchange, 50 ps NVT
    with the exchange reactions. On a ReaxFF box (ADR-0052) instead a 6 ps hold at T as the degradation protocol runs
    it (0.25 fs, Nosé–Hoover or, with ``qtb`` = 1, the quantum thermal bath). Exported at 8, 16 and 32 cores; the
    speed registry reads its logs."""
    id = "pilot"
    name = "Speed pilot"
    property = "pilot"
    schema: ClassVar[Schema] = {
        "T": (600.0, "K", "temperature of the production runs to be costed"),
        "exchange": (0, "", "1 = also measure a run with the exchange reactions"),
        "prob": (0.01, "", "exchange probability per attempt of that run: the production runs' at T (export_pilot "
                          "passes it; a re-fire-guarded reaction refuses more than its limit)"),
        "seed": (31415, "", "velocity seed"),
        "qtb": (0, "", "ReaxFF only: 1 = hold with the quantum thermal bath, as the production runs"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        p = self._protocol(settings, ctx or {}, f"speed pilot at {v['T']:g} K", v["seed"], v["T"])
        if (ctx or {}).get("reaxff"):
            p.add("minimize", "relax with ReaxFF")
            p.add("reax_pyrolysis", "hold", T_start=v["T"], T_end=v["T"], ramp_ps=0.0, hold_ps=6.0, timestep=0.25,
                  velocity_seed=int(v["seed"]), thermostat=int(v["qtb"]))
            return [Job("pilot", p, split_ns(p))]
        p.add("heat_equilibrate", "npt", T_start=v["T"], T=v["T"], heat_ps=10.0, hold_ps=50.0, avg_ps=0.0, nvt_ps=0.0)
        if int(v["exchange"]):
            p.add("restore", "restore")
            p.add("strain_hold", "exchange", T=v["T"], strain=0.0, ramp_ps=0.0, hold_ns=0.05, ckpt_ns=0.0, exchange=1,
                  prob=float(v["prob"]), seed=int(v["seed"]) + 7)
        return [Job("pilot", p, split_ns(p))]


def interface_of(ctx: dict | None, who: str) -> dict:
    """The box's interface record (``ctx["interface"]``, workflow.protocol_ctx); refuses a box without a surface."""
    rec = (ctx or {}).get("interface") or {}
    if int(rec.get("slab_atoms", 0)) < 1:
        raise KeyError(f"{who} runs on a box with a surface (Build › Build Interface, or a network cured against a "
                       "surface): ctx['interface'] gives the slab's atoms")
    return rec


class Adhesion(PropertyProtocol):
    """Work of adhesion as the surface–matrix interaction energy per area (ADR-0030 §2; user 2026-11-30): NPT at T
    (z only: the crystal keeps its in-plane cell), the box set to its mean height, then NVT with the interaction
    energy recorded. Labelled "potential-energy interaction, not the thermodynamic work of adhesion". The pull's work
    of separation is opt-in (``pull`` = 1; rate-dependent, the rate in its result)."""
    id = "adhesion"
    name = "Work of adhesion (surface–matrix interaction energy)"
    property = "adhesion"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "T_start": (300.0, "K", "temperature the system starts from"),
        "P": (1.0, "atm", "pressure of the equilibration (z only)"),
        "heat_ps": (50.0, "ps", "ramp from T_start to T"),
        "hold_ps": (300.0, "ps", "NPT hold at T"),
        "box_avg_ps": (200.0, "ps", "last part of the hold averaged for the box height"),
        "avg_ps": (500.0, "ps", "NVT over which the interaction energy is averaged"),
        "out_ps": (1.0, "ps", "interval of the interaction-energy output"),
        "pull": (0, "", "1 = then pull along z for the work of separation (opt-in; rate-dependent)"),
        "pull_rate": (1.0, "1/ns", "engineering strain rate of the pull; in its result"),
        "pull_strain": (1.0, "", "the pull ends at this strain of the box height"),
        "seed": (9701, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        interface_of(ctx, "the work of adhesion")
        ctx = {**(ctx or {}), "barostat": "z"}
        p = self._protocol(settings, ctx, f"surface–matrix interaction energy at {v['T']:g} K"
                           + (f", then a pull at {v['pull_rate']:g} /ns" if int(v["pull"]) else ""), v["seed"],
                           v["T_start"])
        p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T"], P=v["P"], heat_ps=v["heat_ps"],
              hold_ps=v["hold_ps"], avg_ps=v["box_avg_ps"], nvt_ps=0.0)
        p.add("interaction", "interaction", T=v["T"], avg_ps=v["avg_ps"], out_ps=v["out_ps"])
        if int(v["pull"]):
            p.add("pull", "pull", T=v["T"], P=v["P"], rate=v["pull_rate"], strain_max=v["pull_strain"], lateral=0)
        return [Job("adhesion", p, split_ns(p))]


class InterfacialShear(PropertyProtocol):
    """Interfacial shear strength by spring-driven sliding (ADR-0030 §3; user 2026-11-30): NPT at T (z only), the
    box set to its mean height, then the matrix pulled along x over the surface through a spring at velocity ``v``,
    the normal pressure held. The velocity and the spring are in every result; pull-out is deferred."""
    id = "interfacial_shear"
    name = "Interfacial shear strength (spring-driven sliding)"
    property = "interfacial_shear"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature"),
        "T_start": (300.0, "K", "temperature the system starts from"),
        "P": (1.0, "atm", "pressure of the equilibration (z only)"),
        "P_normal": (1.0, "atm", "normal pressure held during the sliding"),
        "v": (1.0, "m/s", "sliding velocity (1 m/s = 0.01 Å/ps); in every result"),
        # user 2026-12-03 (was 10): at 10 the spring stored the slide instead of passing it on (manual §13.16)
        "k": (100.0, "kcal/mol/Å²", "spring stiffness; in every result"),
        "slide_A": (20.0, "Å", "sliding distance"),
        "out_ps": (1.0, "ps", "interval of the force output"),
        "heat_ps": (50.0, "ps", "ramp from T_start to T"),
        "hold_ps": (300.0, "ps", "NPT hold at T"),
        "box_avg_ps": (200.0, "ps", "last part of the hold averaged for the box height"),
        "seed": (9801, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        interface_of(ctx, "interfacial shear")
        ctx = {**(ctx or {}), "barostat": "z"}
        p = self._protocol(settings, ctx, f"interfacial sliding at {v['v']:g} m/s, spring {v['k']:g} kcal/mol/Å², "
                           f"{v['T']:g} K", v["seed"], v["T_start"])
        p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T"], P=v["P"], heat_ps=v["heat_ps"],
              hold_ps=v["hold_ps"], avg_ps=v["box_avg_ps"], nvt_ps=0.0)
        p.add("interface_slide", "x", T=v["T"], P_normal=v["P_normal"], v=v["v"], k=v["k"],
              slide_A=v["slide_A"], out_ps=v["out_ps"])
        return [Job("shear", p, split_ns(p))]


EXPANSION_BELOW_LOW, EXPANSION_BELOW_HIGH = 150.0, 30.0      # the glass's range by default: Tg − 150 to Tg − 30 K


class ThermalExpansion(PropertyProtocol):
    """Thermal expansion at equilibrium (ADR-0031 §2; user 2026-12-03): NPT at each of ``n_T`` temperatures in the
    glass, heating from the lowest, the volume and the box lengths sampled at each. Anisotropic NPT by default, so α
    comes per axis with an isotropy check. It needs the system's Tg (``Tg``, filled in from the project's Tg scan or
    its reference value), as the shape-memory cycle does; ``T_low`` / ``T_high`` of 0 mean Tg − 150 K and Tg − 30 K."""
    id = "thermal_expansion"
    name = "Thermal expansion (equilibrium NPT at each temperature)"
    property = "thermal_expansion"
    schema: ClassVar[Schema] = {
        "Tg": (0.0, "K", "the system's Tg: from the project's Tg scan or its reference value (0 = not known yet)"),
        "T_low": (0.0, "K", f"lowest temperature; 0 = Tg − {EXPANSION_BELOW_LOW:g} K"),
        "T_high": (0.0, "K", f"highest temperature; 0 = Tg − {EXPANSION_BELOW_HIGH:g} K (the glass only, by default)"),
        "n_T": (5, "", "number of temperatures, evenly spaced"),
        "equil_ps": (200.0, "ps", "NPT at each temperature before its sampled window"),
        "avg_ps": (500.0, "ps", "NPT at each temperature over which the volume and box lengths are sampled"),
        "aniso": (1, "", "1 = anisotropic NPT: α per axis and an isotropy check; 0 = isotropic NPT"),
        "P": (1.0, "atm", "pressure"),
        "seed": (9901, "", "velocity seed (each replica gets its own)"),
    }

    @staticmethod
    def range_of(v: dict) -> tuple[float, float]:
        """(T_low, T_high) of ``v``: as set, or from its Tg. Refuses when neither is known."""
        tg = float(v.get("Tg") or 0.0)
        lo = float(v.get("T_low") or 0.0) or (tg - EXPANSION_BELOW_LOW if tg > 0 else 0.0)
        hi = float(v.get("T_high") or 0.0) or (tg - EXPANSION_BELOW_HIGH if tg > 0 else 0.0)
        if lo <= 0 or hi <= 0:
            raise KeyError("the thermal expansion needs the system's Tg (run the Tg scan first, or enter a value with "
                           "its source), or both T_low and T_high")
        if hi <= lo:
            raise ValueError(f"T_high {hi:g} K must be above T_low {lo:g} K")
        return lo, hi

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        if (ctx or {}).get("barostat", "iso") != "iso":
            raise KeyError("thermal expansion runs on a bulk box: a box with a surface or a weld stack keeps its in-plane "
                           "cell, and its expansion is not the material's")
        lo, hi = self.range_of(v)
        p = self._protocol(settings, ctx or {}, f"thermal expansion, {lo:g} -> {hi:g} K in {int(v['n_T'])} "
                           f"temperatures ({'anisotropic' if int(v['aniso']) else 'isotropic'} NPT)", v["seed"], lo)
        p.add("expansion_steps", "expansion", T_low=lo, T_high=hi, n_T=int(v["n_T"]), equil_ps=v["equil_ps"],
              avg_ps=v["avg_ps"], aniso=int(v["aniso"]), P=v["P"])
        return [Job("expansion", p, split_ns(p))]


PROTOCOLS: dict[str, type[PropertyProtocol]] = {c.id: c for c in (TgScan, StepStrain, ExchangeRate, Weld,
                                                                   LiquidValidation, Tensile, ElasticConstants,
                                                                   ShapeMemory, Adhesion, InterfacialShear,
                                                                   ThermalExpansion, CohesiveEnergy,
                                                                   SelfDiffusion, Viscosity)}


# --------------------------------------------------------------------------- heat, dielectric, surfaces (ADR-0034)
_SETTLE: Schema = {
    "T": (298.15, "K", "temperature (the measurements' temperature)"),
    "P": (1.0, "atm", "pressure"),
    "nvt_ps": (20.0, "ps", "NVT after the minimisation"),
    "min_ns": (1.0, "ns", "NPT at least this long before the density is tested"),
    "max_ns": (3.0, "ns", "longest NPT; a box not settled by then is flagged"),
    "block_ps": (250.0, "ps", "blocks whose mean densities are compared"),
    "tol": (1.0e-3, "", "settled when two consecutive block means differ by less than this (relative)"),
}


def _settled(proto: PropertyProtocol, settings: Settings, ctx: dict, v: dict, title: str) -> Protocol:
    """Liquid validation's start (minimise, NVT, NPT until the density settles), with no production."""
    T = float(v["T"])
    p = proto._protocol(settings, ctx, title, v["seed"], T)
    p.add("minimize", "minimise")
    p.add("nvt", "nvt", T_start=T, T_stop=T, steps=int(round(float(v["nvt_ps"]) * 1000)), thermo_every=1000,
          dump_every=0)
    p.add("settle_produce", "settle", T=T, P=v["P"], min_ns=v["min_ns"], max_ns=v["max_ns"], block_ps=v["block_ps"],
          tol=v["tol"], prod_ns=0.0)
    return p


class ThermalConductivity(PropertyProtocol):
    """Thermal conductivity (ADR-0034 §1; user 2026-12-05). The box settled under NPT, then:

    * **rNEMD** (default, any system): the volume averaged and the box scaled to it, repeated ``n_z`` times along z,
      and Müller-Plathe's velocity swaps (``rnemd_produce``); κ from the swapped energy and the steady temperature
      gradient.
    * **Green–Kubo** (``route`` = green_kubo; liquids only): the transport stage writing the heat flux with the
      centroid stress, NVE; κ from the running integral of its autocorrelation.

    A classical result: every vibrational mode carries its full k_B T, so κ is labelled classical."""
    id = "thermal_conductivity"
    name = "Thermal conductivity (rNEMD; Green–Kubo for liquids)"
    property = "thermal_conductivity"
    schema: ClassVar[Schema] = {
        **_SETTLE,
        "route": ("rnemd", "", "rnemd (any system, recommended) or green_kubo (liquids only)"),
        "vol_ps": (200.0, "ps", "NPT after settling over which the volume is averaged"),
        "n_z": (3, "", "rNEMD: copies of the box along z"),
        "nvt_long_ps": (50.0, "ps", "rNEMD: NVT of the long box before the swaps"),
        "steady_ps": (1000.0, "ps", "rNEMD: swaps until the profile is steady (not averaged)"),
        "prod_ns": (2.0, "ns", "rNEMD: swaps averaged; Green–Kubo: the NVE production"),
        "swap_every": (1500, "steps", "rNEMD: one velocity swap every this many steps (ΔT checked within 5–20 K; "
                       "ΔT goes as 1/swap_every: 200 gave 101–103 K on the 4500-atom ethanol box, 110 Å long)"),
        "n_bins": (20, "", "rNEMD: slabs along z (even)"),
        "profile_ps": (100.0, "ps", "rNEMD: the profile is averaged over blocks this long"),
        "heatflux_every": (2, "steps", "Green–Kubo: the heat flux every this many steps"),
        "liquid": ("", "", "the reference's key, or empty for the project's own"),
        "seed": (8812041, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        ctx = ctx or {}
        route = str(v["route"]).strip().lower()
        if route not in ("rnemd", "green_kubo"):
            raise ValueError(f"route: rnemd or green_kubo, not {v['route']!r}")
        if route == "green_kubo" and ctx.get("network"):
            raise KeyError("Green–Kubo thermal conductivity is offered for liquids (ADR-0034 ⚑ a): a network's heat "
                           "flux autocorrelation converges too slowly; use the rNEMD route")
        T = float(v["T"])
        how = "rNEMD" if route == "rnemd" else "Green–Kubo"
        p = _settled(self, settings, ctx, v, f"thermal conductivity at {T:g} K ({how})")
        if route == "rnemd":
            p.add("rnemd_produce", "rnemd", T=T, P=v["P"], vol_ps=v["vol_ps"], n_z=int(v["n_z"]),
                  nvt_ps=v["nvt_long_ps"], steady_ps=v["steady_ps"], prod_ns=v["prod_ns"],
                  swap_every=int(v["swap_every"]), n_bins=int(v["n_bins"]), block_ps=v["profile_ps"],
                  bond_periodic=1 if ctx.get("network") else 0)
            return [Job("rnemd", p, split_ns(p))]
        p.add("transport_produce", "transport", T=T, P=v["P"], vol_ps=v["vol_ps"], prod_ns=v["prod_ns"],
              shear_every=0, com_ps=0.0, heatflux_every=int(v["heatflux_every"]))
        return [Job("transport", p, split_ns(p))]


class DielectricConstant(PropertyProtocol):
    """Static dielectric constant of the model from the box's dipole fluctuations (ADR-0034 §2; user 2026-12-05): the
    box settled, the volume averaged and fixed, NVT writing the total dipole moment every ``dipole_fs``. A fixed-charge
    model has no electronic polarisation; the analysis adds ε∞ − 1 only from a refractive index the user gives with its
    source. A crosslinked network below its Tg is refused (its dipoles barely reorient within a run) unless
    ``allow_glass`` asks for the labelled value."""
    id = "dielectric_constant"
    name = "Dielectric constant (dipole fluctuations; liquids and uncured mixtures)"
    property = "dielectric_constant"
    schema: ClassVar[Schema] = {
        **_SETTLE,
        "vol_ps": (200.0, "ps", "NPT after settling over which the volume is averaged"),
        "prod_ns": (5.0, "ns", "NVT production (ε converges over nanoseconds in polar liquids)"),
        "dipole_fs": (10.0, "fs", "the total dipole moment every this many fs"),
        "Tg": (0.0, "K", "a network's Tg (0 = not known): a network runs only above it, or with allow_glass"),
        "allow_glass": (0, "", "1 = run a network below its Tg anyway; the result is labelled not converged"),
        "liquid": ("", "", "the reference's key, or empty for the project's own"),
        "seed": (5530177, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        ctx = ctx or {}
        T, tg = float(v["T"]), float(v["Tg"] or 0.0)
        if ctx.get("network") and not int(v["allow_glass"]) and not (tg > 0 and T > tg):
            raise KeyError("the dielectric constant from dipole fluctuations needs dipoles that reorient within the run: "
                           "in a network below its Tg they barely do, so ε does not converge (ADR-0034). Run it above "
                           "the network's Tg (enter Tg), or set allow_glass for a value labelled not converged")
        dt = float(getattr(settings, "timestep", 1.0) or 1.0)
        every = max(1, int(round(float(v["dipole_fs"]) / dt)))
        p = _settled(self, settings, ctx, v, f"dielectric constant at {T:g} K")
        p.add("transport_produce", "transport", T=T, P=v["P"], vol_ps=v["vol_ps"], prod_ns=v["prod_ns"],
              shear_every=0, com_ps=0.0, dipole_every=every)
        return [Job("transport", p, split_ns(p))]


class SurfaceTension(PropertyProtocol):
    """Surface tension of a liquid (ADR-0034 §3; user 2026-12-05): the box settled under NPT, then made a slab with two
    free surfaces (vacuum of ``vacuum`` box heights on each side) and run NVT with Ewald-summed dispersion
    (``pppm/disp``) by default; γ from the pressure tensor's anisotropy, with the density profile checked. The liquid
    box should be at least 4 nm tall along z (checked from the profile). A crosslinked network is refused."""
    id = "surface_tension"
    name = "Surface tension (liquid slab, Kirkwood–Buff)"
    property = "surface_tension"
    schema: ClassVar[Schema] = {
        **_SETTLE,
        "min_thickness": (45.0, "Å", "the settled box is repeated along z until the slab is at least this thick"),
        "vacuum": (1.0, "", "vacuum on each side in liquid-box heights (1: vacuum twice the slab in all)"),
        "pppm_disp": (1, "", "1: pppm/disp (recommended); 0: the plain cutoff without the tail correction (labelled)"),
        "equil_ps": (500.0, "ps", "NVT of the slab before the averages"),
        "prod_ns": (2.0, "ns", "NVT averaged"),
        "sample_ps": (10.0, "ps", "the pressures and the density profile are averaged over blocks this long"),
        "liquid": ("", "", "the reference's key, or empty for the project's own"),
        "seed": (3390451, "", "velocity seed (each replica gets its own)"),
    }

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        ctx = ctx or {}
        if ctx.get("network"):
            raise KeyError("surface tension is a liquid's property: a crosslinked network's surface does not relax to "
                           "equilibrium, so the pressure route does not give its surface energy (ADR-0034)")
        if (ctx.get("barostat") or "iso") != "iso":
            raise KeyError("surface tension starts from a bulk liquid box: this box already has a surface")
        T = float(v["T"])
        disp = "pppm/disp" if int(v["pppm_disp"]) else "cutoff, no tail correction"
        p = _settled(self, settings, ctx, v, f"surface tension at {T:g} K ({disp})")
        p.add("slab_produce", "slab", T=T, min_thickness=v["min_thickness"], vacuum=v["vacuum"], pppm_disp=int(v["pppm_disp"]), equil_ps=v["equil_ps"],
              prod_ns=v["prod_ns"], block_ps=v["sample_ps"])
        return [Job("slab", p, split_ns(p))]


PROTOCOLS.update({c.id: c for c in (ThermalConductivity, DielectricConstant, SurfaceTension)})


def _numbers(text) -> list[float]:
    """A list of numbers from ``"0.3,0.6"``, ``0.5`` or ``[0.3, 0.6]``; empty for ``""``."""
    if isinstance(text, (int, float)):
        return [float(text)]
    if isinstance(text, (list, tuple)):
        return [float(x) for x in text]
    return [float(x) for x in str(text).replace(";", ",").split(",") if x.strip()]


class Creep(PropertyProtocol):
    """Creep under a constant tensile stress (ADR-0040; user 2026-12-10). Per replica network, from one equilibrated
    state (NPT at T): an unloaded reference hold as long as a loaded hold and its recovery (the ageing drift), then
    for each stress a hold under load and a recovery after unloading, each restored from the same state. Stresses are
    fractions of the network's yield stress (from the project's tensile test or a sourced value, ``yield_MPa``, filled
    in by the export), or given in MPa (``stresses_MPa``). With ``exchange`` 1, a second job with the recipe's
    exchange reactions in every hold; then both jobs use the Berendsen barostat, so off and on compare like with like."""
    id = "creep"
    name = "Creep (constant tensile stress, recovery)"
    property = "creep"
    schema: ClassVar[Schema] = {
        "T": (300.0, "K", "temperature of the holds"),
        "T_start": (300.0, "K", "temperature the system starts from"),
        "P": (1.0, "atm", "pressure on the sides, and on x when unloaded"),
        "stress_fractions": ("0.3,0.6", "", "the stresses as fractions of the yield stress, comma separated"),
        "stresses_MPa": ("", "MPa", "the stresses in MPa instead (comma separated; empty = from the fractions)"),
        "yield_MPa": (0.0, "MPa", "the yield stress (0 = the project's tensile test, else its sourced reference)"),
        "yield_source": ("", "", "where the yield stress comes from (filled in by the export)"),
        "ramp_ps": (10.0, "ps", "time over which a stress is applied, and removed"),
        "hold_ns": (5.0, "ns", "each hold under load"),
        "recover_ns": (2.5, "ns", "each recovery after unloading"),
        "ckpt_ns": (1.0, "ns", "checkpoint interval in every hold"),
        "out_ps": (1.0, "ps", "interval of the strain output"),
        "heat_ps": (50.0, "ps", "ramp from T_start to T"),
        "eq_hold_ps": (300.0, "ps", "NPT hold at T before the holds"),
        "prob": (0.01, "", "exchange probability per attempt"),
        "prob_retro": (-1.0, "", "a dissociative mechanism's retro reactions: probability per attempt; -1 = as prob"),
        "seed": (9801, "", "velocity seed (each replica gets its own); the exchange seed is seed + 7"),
        "exchange": (0, "", "1 = also the exchange-on job (needs the recipe's exchange templates)"),
    }

    def uses_exchange(self, values: dict) -> bool:
        return int(values.get("exchange", 0)) == 1

    @staticmethod
    def stresses(v: dict) -> list[float]:
        """The stresses in MPa: ``stresses_MPa`` if given, else the fractions times ``yield_MPa``."""
        given = _numbers(v.get("stresses_MPa", ""))
        if given:
            out = given
        else:
            y = float(v.get("yield_MPa") or 0.0)
            if y <= 0:
                raise KeyError("creep needs the yield stress for its stress fractions: run the tensile test first, "
                               "enter a yield stress with its source (Reference values), or give stresses_MPa")
            out = [f * y for f in _numbers(v.get("stress_fractions", ""))]
        if not out or any(s <= 0 for s in out):
            raise KeyError("creep needs at least one positive stress")
        return out

    def ref_ns(self, v: dict) -> float:
        """The reference hold: as long as a loaded hold, its recovery and both ramps, so the times line up."""
        return float(v["hold_ns"]) + float(v["recover_ns"]) + 2 * float(v["ramp_ps"]) / 1000.0

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        sig = self.stresses(v)
        ex = self.uses_exchange(v)
        ctx = with_retro_probability(ctx or {}, v) if ex else (ctx or {})
        out = []
        for name, on in (("off", 0), ("on", 1)):
            if on and not ex:
                continue
            if on and "exchange" not in ctx:
                raise KeyError("the exchange-on job needs the recipe's exchange templates (ctx['exchange'])")
            xs = {"exchange": 1, "prob": v["prob"], "seed": int(v["seed"]) + 7} if on else {}
            common = {"T": v["T"], "P": v["P"], "out_ps": v["out_ps"], "ckpt_ns": v["ckpt_ns"],
                      "berendsen": 1 if ex else 0, **xs}
            p = self._protocol(settings, ctx, f"creep at {v['T']:g} K, {', '.join(f'{s:.4g}' for s in sig)} MPa"
                               + (f", exchange {name}" if ex else ""), v["seed"], v["T_start"])
            p.add("heat_equilibrate", "equilibrate", T_start=v["T_start"], T=v["T"], P=v["P"], heat_ps=v["heat_ps"],
                  hold_ps=v["eq_hold_ps"], avg_ps=0.0, nvt_ps=0.0)
            p.add("restore", "restore")
            p.add("creep_hold", "ref", sigma_start_MPa=0.0, sigma_MPa=0.0, ramp_ps=0.0, hold_ns=self.ref_ns(v),
                  **common)
            for k, s in enumerate(sig, start=1):
                p.add("restore", "restore")
                p.add("creep_hold", f"load{k}", sigma_start_MPa=0.0, sigma_MPa=s, ramp_ps=v["ramp_ps"],
                      hold_ns=v["hold_ns"], **common)
                p.add("creep_hold", f"rec{k}", sigma_start_MPa=s, sigma_MPa=0.0, ramp_ps=v["ramp_ps"],
                      hold_ns=v["recover_ns"], **common)
            out.append(Job(name, p, split_ns(p)))
        return out


PROTOCOLS[Creep.id] = Creep


class IonicConductivity(SelfDiffusion):
    """Ionic conductivity of an electrolyte (ADR-0033 §3, ADR-0051 §4): the self-diffusion protocol (settling, the
    volume averaged under NPT, an NVT production writing every molecule's centre of mass), with a longer production,
    since the collective charge displacement converges far more slowly than the molecules' own. σ comes from the
    Einstein–Helfand slope, σ_NE from the ions' D beside it."""
    id = "ionic_conductivity"
    name = "Ionic conductivity (electrolytes)"
    property = "ionic_conductivity"
    schema: ClassVar[Schema] = {**SelfDiffusion.schema,
                                "prod_ns": (20.0, "ns", "NVT production at the mean volume (the collective term "
                                                        "needs tens of ns)"),
                                "seed": (8840027, "", "velocity seed (each replica gets its own)")}


PROTOCOLS[IonicConductivity.id] = IonicConductivity


class ReaxffPyrolysis(PropertyProtocol):
    """Thermal degradation with ReaxFF (ADR-0052 §1): a ReaxFF minimisation, NPT at ``T_start`` and ``equil_P`` (NVT at
    the box's density with ``equil_P`` < 0), then the species against temperature. ``ramp``: one job heated at
    ``rate`` K/ps to ``T_end`` (onset temperatures, products against T). ``isothermal``: one job per temperature of
    ``T_iso``, the velocities drawn at it (or heated in ``heat_ps``) and held ``iso_ps`` (first-order rate constants,
    Arrhenius). The isothermal defaults are Li et al. 2021's (Comput. Theor. Chem. 1200, 113240): NPT 110 ps at 300 K
    and 0 Pa, velocities reset at 1,400-2,100 K, 500 ps holds, 0.25 fs; ``thermostat qtb`` is their quantum thermal
    bath."""
    id = "reaxff_pyrolysis"
    name = "Thermal degradation (ReaxFF)"
    property = "reaxff_pyrolysis"
    schema: ClassVar[Schema] = {
        "mode": ("ramp", "", "ramp (heated at a constant rate: onset and products against T) or isothermal (one job "
                             "per temperature: rate constants and Arrhenius)"),
        "T_start": (300.0, "K", "temperature the box is equilibrated at and a ramp starts from"),
        "T_end": (3000.0, "K", "ramp: the last temperature"),
        "rate": (10.0, "K/ps", "ramp: heating rate"),
        "end_hold_ps": (0.0, "ps", "ramp: hold at T_end"),
        "T_iso": ("1400,1500,1600,1700,1800,1900,2000,2100", "K",
                  "isothermal: the temperatures, comma separated (one job each)"),
        "heat_ps": (0.0, "ps", "isothermal: heating from T_start to each temperature (0 = velocities drawn at it)"),
        "iso_ps": (500.0, "ps", "isothermal: hold at each temperature"),
        "thermostat": ("nh", "", "nh (Nosé–Hoover) or qtb (quantum thermal bath, Dammak et al. 2009; isothermal "
                                 "holds only)"),
        "equil_ps": (110.0, "ps", "equilibration at T_start with ReaxFF before heating"),
        "equil_P": (0.0, "atm", "equilibration pressure (NPT); below 0 = NVT at the box's density"),
        "timestep": (0.25, "fs", "integration timestep (ReaxFF: 0.1-0.25 fs)"),
        "Tdamp": (25.0, "fs", "thermostat damping time (Nosé–Hoover)"),
        "Pdamp": (250.0, "fs", "barostat damping time"),
        "species_ps": (0.1, "ps", "species and temperature interval"),
        "seed": (5205201, "", "velocity seed (each replica gets its own)"),
    }

    @staticmethod
    def iso_temperatures(v: dict) -> list[float]:
        ts = [float(t) for t in _numbers(v["T_iso"])]
        if not ts or any(t <= 0 for t in ts):
            raise ValueError("T_iso: give one or more positive temperatures, comma separated")
        return ts

    @staticmethod
    def tag(T: float) -> str:
        return f"T{T:.0f}"

    def jobs(self, settings: Settings, ctx: dict | None = None, **given) -> list[Job]:
        v = self.values(**given)
        ctx = ctx or {}
        if not ctx.get("reaxff"):
            raise ValueError("thermal degradation runs on a box assigned to a ReaxFF potential (Force Field > "
                             "Potential; the Potential Manager imports the ffield)")
        dt = float(v["timestep"])
        every = max(100, int(math.ceil(float(v["species_ps"]) * 1000.0 / dt / 20.0)) * 20)
        common = dict(Tdamp=v["Tdamp"], timestep=dt, species_every=every, thermo_every=max(every, int(1000 / dt)))
        mode = str(v["mode"]).strip().lower()
        thermo = str(v["thermostat"]).strip().lower()
        if thermo not in ("nh", "qtb"):
            raise ValueError(f"thermostat is nh or qtb, not {v['thermostat']!r}")
        if mode == "ramp":
            if thermo == "qtb":
                raise ValueError("the quantum thermal bath holds one temperature: use it with mode isothermal")
            if float(v["rate"]) <= 0 or float(v["T_end"]) <= float(v["T_start"]):
                raise ValueError("a ramp needs T_end above T_start and a positive rate")
            runs = [("ramp", float(v["T_end"]), (float(v["T_end"]) - float(v["T_start"])) / float(v["rate"]),
                     float(v["end_hold_ps"]), 0, f"thermal degradation, {v['T_start']:g} -> {v['T_end']:g} K at "
                                                 f"{v['rate']:g} K/ps")]
        elif mode == "isothermal":
            if thermo == "qtb" and float(v["heat_ps"]) > 0:
                raise ValueError("the quantum thermal bath holds one temperature: set heat_ps to 0")
            runs = [(self.tag(T), T, float(v["heat_ps"]), float(v["iso_ps"]),
                     0 if float(v["heat_ps"]) > 0 else int(v["seed"]) + 101 * (k + 1),
                     f"thermal degradation at {T:g} K" + (" (quantum thermal bath)" if thermo == "qtb" else ""))
                    for k, T in enumerate(self.iso_temperatures(v))]
        else:
            raise ValueError(f"mode is ramp or isothermal, not {v['mode']!r}")
        out = []
        for name, T, ramp_ps, hold_ps, vseed, title in runs:
            p = self._protocol(settings, ctx, title, v["seed"], v["T_start"])
            p.add("minimize", "relax with ReaxFF")
            n_eq = int(round(float(v["equil_ps"]) * 1000.0 / dt))
            if float(v["equil_P"]) >= 0:
                p.add("npt", "equilibrate", timestep=dt, steps=n_eq, T_start=v["T_start"], T_stop=v["T_start"],
                      Tdamp=v["Tdamp"], P_start=v["equil_P"], P_stop=v["equil_P"], Pdamp=v["Pdamp"],
                      thermo_every=common["thermo_every"], dump_every=0)
            else:
                p.add("nvt", "equilibrate", timestep=dt, steps=n_eq, T_start=v["T_start"], T_stop=v["T_start"],
                      Tdamp=v["Tdamp"], thermo_every=common["thermo_every"], dump_every=0)
            extra = {"velocity_seed": vseed} if vseed else {}
            if thermo == "qtb":
                extra["thermostat"] = 1
            p.add("reax_pyrolysis", "pyrolysis", T_start=v["T_start"], T_end=T, ramp_ps=ramp_ps, hold_ps=hold_ps,
                  **common, **extra)
            out.append(Job(name, p, split_ns(p)))
        return out


PROTOCOLS[ReaxffPyrolysis.id] = ReaxffPyrolysis
