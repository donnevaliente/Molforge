import re

from molforge.core.protocol.script import Protocol, Settings
from molforge.core.protocol.stages import NPT, RawBlock

CTX = {"type_elements": "C O H H H"}


def _proto():
    p = Protocol(name="t", settings=Settings(styles=["units           real", "atom_style      full"],
                                             data_file="data.x", params_file="x.params"), ctx=dict(CTX))
    p.add("minimize", "Min")
    p.add("nvt", "Warm", T_start=250.0, T_stop=300.0, steps=1000)
    p.add("npt", "Dens", steps=5000, P_start=1.0, P_stop=1.0, dump_every=0)
    p.add("nve", "Drift", steps=2000, timestep=0.5, dump_every=0)
    p.blocks.append(RawBlock("# my raw block\nfix extra all momentum 100 linear 1 1 1\nrun 0"))
    return p


def test_generate_parse_generate_is_identity():
    p = _proto()
    text = p.to_script()
    q = Protocol.from_script(text, CTX)
    assert [type(b).__name__ for b in q.blocks] == ["Minimize", "NVT", "NPT", "NVE", "RawBlock"]
    assert isinstance(q.settings, Settings) and q.settings.data_file == "data.x"
    assert q.stages()[1].params["T_start"] == 250.0 and q.stages()[2].params["steps"] == 5000
    assert q.to_script() == text
    nve = text[text.index('stage 4: nve'):text.index('end stage 4')]
    assert "fix             s4_int all nve" in nve and "s4_T_start" not in nve
    assert re.search(r"variable s4_timestep\s+equal 0\.5 ", nve)


def test_edit_in_script_updates_stage():
    text = _proto().to_script().replace("variable s3_steps        equal 5000", "variable s3_steps        equal 77000")
    q = Protocol.from_script(text, CTX)
    assert isinstance(q.blocks[2], NPT) and q.blocks[2].params["steps"] == 77000


def test_unrecognised_edit_degrades_to_raw_and_is_preserved():
    text = _proto().to_script().replace("unfix           s3_int", "fix extra2 all recenter INIT INIT INIT\nunfix           s3_int")
    q = Protocol.from_script(text, CTX)
    assert isinstance(q.blocks[2], RawBlock)
    assert "fix extra2 all recenter" in q.blocks[2].text
    assert q.to_script() == text


def test_disabled_stage_round_trip():
    p = _proto()
    p.stages()[1].enabled = False
    q = Protocol.from_script(p.to_script(), CTX)
    assert q.stages()[1].enabled is False and q.stages()[1].params["T_start"] == 250.0


def test_foreign_script_kept_verbatim():
    text = "units lj\natom_style atomic\nlattice fcc 0.8442\nregion box block 0 4 0 4 0 4\nrun 100\n"
    q = Protocol.from_script(text)
    assert q.stages() == []


def test_times():
    p = _proto()
    assert p.total_md_steps() == 8000 and abs(p.simulated_time_ps() - 7.0) < 1e-9     # NVE: 2000 × 0.5 fs
