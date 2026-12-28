"""The Powder Pattern window (ADR-0055 A): compute() without widgets, then the window offscreen."""
from __future__ import annotations

import numpy as np
import pytest
from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter


def _si(tmp_path, a=5.431, name="si.cif"):
    st = Structure.from_spacegroup("Fd-3m", Lattice.cubic(a), ["Si"], [[0, 0, 0]])
    p = tmp_path / name
    CifWriter(st).write_file(p)
    return p


def test_compute_gives_pattern_table_shifts_and_measured(tmp_path):
    from molforge.core.analysis import powder as pw
    from molforge.gui.views.powder import compute, refine, write_curves, write_peaks
    a, b = _si(tmp_path), _si(tmp_path, 5.47, "si_relaxed.cif")
    meas = pw.pattern(Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.45), ["Si"], [[0, 0, 0]]),
                      pw.PowderSettings(two_theta=(20, 90)))
    mf = tmp_path / "si.xy"
    np.savetxt(mf, np.c_[meas.grid, meas.profile + 1.0])
    v = {"crystal": str(a), "compare": str(b), "measured": str(mf), "from": 20, "to": 90, "wavelength": "CuKa1",
         "b_iso": "Si=0.5"}
    r = compute(v)
    assert r["peaks"][0]["hkl"].startswith("(1 1 1)")
    assert r["shifts"] and all(s["shift"] < 0 for s in r["shifts"])
    # the measured cell is 0.35 % larger than the model, so the peaks miss and R_wp is high until refined
    assert r["compare"]["R_wp"] > 0.5
    same = compute({**v, "crystal": str(_si(tmp_path, 5.45, "si_545.cif")), "compare": ""})
    assert same["compare"]["R_wp"] < r["compare"]["R_wp"]
    ref = refine(v)
    assert ref["refined"]["a"] == pytest.approx(5.45, abs=2e-3)
    write_curves(tmp_path / "c.csv", r)
    write_peaks(tmp_path / "p.csv", r["peaks"])
    assert (tmp_path / "c.csv").read_text().splitlines()[0].startswith("two_theta,")
    assert len((tmp_path / "p.csv").read_text().splitlines()) == len(r["peaks"]) + 1


def test_bad_inputs_are_messages_not_crashes(tmp_path):
    from molforge.core.analysis.powder_tool import compute, settings_from
    with pytest.raises(ValueError, match="open a crystal"):
        compute({})
    with pytest.raises(ValueError, match="element=value"):
        settings_from({"b_iso": "Si 0.5"})
    with pytest.raises(ValueError, match="three integers"):
        settings_from({"preferred_hkl": "1 1"})


@pytest.mark.gui
def test_window_calculates_and_fills_the_table(tmp_path, qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.theme import ThemeManager
    from molforge.gui.views.powder import PowderDialog
    d = PowderDialog(ThemeManager(QApplication.instance()), None, str(_si(tmp_path)))
    qtbot.addWidget(d)
    d.tt_from.setValue(20)
    d.tt_to.setValue(90)
    d.calculate()
    assert d.table.rowCount() == len(d.result["peaks"]) > 3
    assert "peaks" in d.status.text()
    assert not d.refine_btn.isEnabled()
    d.crystal.setText(str(tmp_path / "missing.cif"))
    d.calculate()
    assert "Couldn't calculate" in d.status.text()
