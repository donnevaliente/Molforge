"""Property protocols (ADR-0023): the reference case is the DGEBA + 4-AFD vitrimer. The generic protocols must do
what the system-specific inputs that ran on the cluster did (tests/fixtures/protocols, docs/phase3b.md §9), and every
new stage must survive the script round trip (ADR-0005)."""
from pathlib import Path

import pytest

from molforge.core.protocol import checkpoint as ck
from molforge.core.protocol.properties import PROTOCOLS, StepStrain, TgScan
from molforge.core.protocol.script import Protocol, Settings
from molforge.core.protocol.signature import differences, signature
from molforge.core.protocol.stages import RawBlock

FIX = Path(__file__).parent / "fixtures" / "protocols"


def _settings(text: str) -> Settings:
    lines = text.split("\n")
    a = next(i for i, ln in enumerate(lines) if ln.startswith("units"))
    b = next(i for i, ln in enumerate(lines) if ln.startswith("read_data"))
    w = lines[b].split()
    inc = next(ln for ln in lines if ln.startswith("include")).split()[1]
    return Settings(styles=[ln for ln in lines[a:b] if ln.strip()], data_file=w[1], read_extra=" ".join(w[2:]),
                    params_file=inc)


def _exchange_ctx(text: str) -> dict:
    lines = text.split("\n")
    mol = [ln for ln in lines if ln.startswith("molecule")]
    k = next(i for i, ln in enumerate(lines) if ln.strip().startswith("react disulfide_metathesis"))
    react = lines[k]
    head, tail = react.split(" prob ", 1)
    rest = tail.split(None, 2)[2]
    return {"molecules": mol, "fix": [lines[k - 1], f"{head} prob {{prob}} {{seed}} {rest}"], "dyn_atom_types": "3"}


def _same(generated: str, ran: str):
    a, b = signature(generated), signature(ran)
    assert a == b, "\n".join(differences(a, b))


def test_tg_scan_does_what_the_cluster_input_did():
    ran = (FIX / "vitrimer_tg_ran.in").read_text(encoding="utf-8")
    (job,) = TgScan().jobs(_settings(ran), seed=9101)
    _same(job.script(), ran)
    assert job.ns["md"] == pytest.approx(0.5 + 31 * 0.2) and job.ns["exchange"] == 0


def test_step_strain_does_what_the_exported_inputs_do():
    off_ran = (FIX / "vitrimer_step_off_exported.in").read_text(encoding="utf-8")
    on_ran = (FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")
    # the 2026-11-23 jobs ran with the 200 ps reference baseline (before the paired default of 2026-11-24)
    # ... and at probability 1 per attempt (before the 2026-12-27 limit; this ctx carries no re-fire guard)
    off, on = StepStrain().jobs(_settings(off_ran), {"exchange": _exchange_ctx(on_ran)}, seed=9201, paired_baseline=0,
                                prob=1.0)
    _same(off.script(), off_ran)
    _same(on.script(), on_ran)
    assert off.ns == pytest.approx({"md": 20.82, "exchange": 0.0})
    assert on.ns == pytest.approx({"md": 0.81, "exchange": 10.0})


def test_the_default_baseline_is_paired_with_each_hold():
    """User decision 2026-11-24: the zero-strain hold starts from the same state (eq.data restored) and runs as long as
    a strained hold's ramp and hold, checkpointed; in the exchange-on job it has the exchange reactions too."""
    ran = (FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")
    off, on = StepStrain().jobs(_settings(ran), {"exchange": _exchange_ctx(ran)}, seed=9201)
    kinds = [(s.kind, s.name) for s in off.protocol.stages()]
    assert kinds[:3] == [("heat_equilibrate", "equilibrate"), ("restore", "restore"), ("strain_hold", "base")]
    base = off.protocol.stages()[2]
    assert base.params["hold_ns"] == pytest.approx(10.01) and base.params["strain"] == 0.0 and base.checkpoints()
    assert not base.exchange() and base.end_step() == off.protocol.stages()[4].end_step()       # timesteps line up
    on_base = on.protocol.stages()[2]
    assert on_base.exchange() and on_base.params["seed"] == 9208 and on_base.end_step() == 10010000
    assert off.ns == pytest.approx({"md": 0.6 + 10.01 + 20.02, "exchange": 0.0})
    assert on.ns == pytest.approx({"md": 0.61, "exchange": 20.01})
    s = off.script()
    assert s.index("read_data       eq.data") < s.index("stress_base.dat") and "ckpt_base_" in s


def test_continuation_template_matches_the_exported_one():
    off_ran = (FIX / "vitrimer_step_off_exported.in").read_text(encoding="utf-8")
    (off,) = StepStrain().jobs(_settings(off_ran), seed=9201, exchange=0, paired_baseline=0)
    t = ck.continuation_templates(off.protocol, {"md": 29.655, "exchange": 64.2}, 1.3)
    assert set(t) == {"off20", "off30"}
    exported = (FIX / "vitrimer_cont_off20_exported.in").read_text(encoding="utf-8")

    def fill(s):
        return s.replace("@CKPT@", "ckpt_off20_3010000.data").replace("@STEP@", "3010000").replace("@END@", "10010000")
    _same(fill(t["off20"]), fill(exported))
    head = {ln.split()[1]: ln.split()[2] for ln in t["off20"].split("\n")[:8] if ln.startswith("# ") and
            len(ln.split()) == 3}
    assert head["end_step"] == "10010000" and head["last"] == "0" and head["extendable"] == "0"
    assert "# last 1" in t["off30"]


def test_every_new_stage_round_trips_and_is_recognised():
    ran = (FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")
    ctx = {"exchange": _exchange_ctx(ran)}
    for job in [*StepStrain().jobs(_settings(ran), ctx), *TgScan().jobs(_settings(ran))]:
        text = job.script()
        back = Protocol.from_script(text, ctx)
        assert not any(isinstance(b, RawBlock) for b in back.blocks), job.name
        assert [b.kind for b in back.blocks] == [b.kind for b in job.protocol.blocks]
        assert back.to_script() == text


def test_script_edits_update_the_stage_or_are_kept_verbatim():
    ran = (FIX / "vitrimer_tg_ran.in").read_text(encoding="utf-8")
    (job,) = TgScan().jobs(_settings(ran))
    text = job.script()
    edited = text.replace("variable s2_Pdamp        equal 1000.0", "variable s2_Pdamp        equal 2000.0")
    scan = Protocol.from_script(edited).blocks[1]
    assert scan.kind == "cool_scan" and scan.params["Pdamp"] == 2000.0
    # the temperature step sets the unrolled temperature lines: changing only the variable no longer matches them,
    # so the block is kept verbatim as a raw block (ADR-0005), never rewritten behind the user's back
    edited = text.replace("variable s2_step         equal 10.0", "variable s2_step         equal 20.0")
    back = Protocol.from_script(edited)
    assert isinstance(back.blocks[1], RawBlock) and back.to_script() == edited


def test_protocol_registry_and_unknown_settings():
    assert set(PROTOCOLS) == {"tg_scan", "step_strain", "exchange_rate", "weld", "liquid_validation", "tensile",
                              "elastic_constants", "shape_memory", "adhesion", "interfacial_shear", "thermal_expansion",
                              "cohesive_energy", "self_diffusion", "viscosity", "thermal_conductivity",
                              "dielectric_constant", "surface_tension", "creep", "ionic_conductivity",
                              "reaxff_pyrolysis"}
    with pytest.raises(KeyError):
        TgScan().values(cooling=5)


def test_smoke_scaling_keeps_structure_and_lammps_constraints():
    from molforge.core.protocol.smoke import scaled
    ran = (FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")
    jobs = [*StepStrain().jobs(_settings(ran), {"exchange": _exchange_ctx(ran)}), *TgScan().jobs(_settings(ran))]
    for job in jobs:
        q = scaled(job.protocol)
        assert [b.kind for b in q.blocks] == [b.kind for b in job.protocol.blocks]
        assert q.to_script().count("ckpt.tmp") == job.script().count("ckpt.tmp")
        for st in q.stages():
            p = st.params
            if st.kind == "strain_hold" and p["ckpt_ns"]:
                n = p["hold_ns"] / p["ckpt_ns"]
                assert n == pytest.approx(10) and (p["hold_ns"] * 1e6) % 10 == pytest.approx(0, abs=1e-6)
            if st.kind == "heat_equilibrate":
                for k in ("heat_ps", "hold_ps", "avg_ps"):
                    assert (p[k] * 1000) % 10 == pytest.approx(0, abs=1e-6) and p["avg_ps"] <= p["hold_ps"]
        assert sum(signature_runs(q.to_script())) < sum(signature_runs(job.script())) / 500
    t = ck.continuation_templates(scaled(jobs[1].protocol), {"md": 30.0, "exchange": 64.0}, 1.3)["on30"]
    assert "# steps_per_ns 500" in t and "# extendable 1" in t


def test_the_smoke_scaling_shortens_every_stage_kind():
    """A stage kind ``scaled`` does not know runs at full length in the smoke test (2026-12-03: the thermal expansion
    smoke test ran its 5 × 300 ps here). Every registered kind with a length must come out at least 500× shorter."""
    from molforge.core.protocol.checkpoint import stage_ns
    from molforge.core.protocol.script import Protocol
    from molforge.core.protocol.smoke import expected_outputs, scaled
    from molforge.core.protocol.stages import STAGE_TYPES
    slow = []
    for kind in sorted(STAGE_TYPES):
        p = Protocol()
        p.add(kind)
        full, short = stage_ns(p.stages()[0]), stage_ns(scaled(p).stages()[0])
        if full > 0 and short > full / 500:
            slow.append(f"{kind}: {full:g} ns -> {short:g} ns")
    assert not slow, "\n".join(slow)
    p = Protocol()
    p.add("expansion_steps", n_T=3)
    assert expected_outputs(p) == ["expansion_0.dat", "expansion_1.dat", "expansion_2.dat", "expansion_end.data"]


def signature_runs(text: str) -> list[int]:
    return [e[1] for e in signature(text) if e[0] == "run"]
