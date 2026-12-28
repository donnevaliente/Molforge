"""Non-bonded scheme: tail correction for bulk, off for slabs/vacuum, provenance parsed from the script."""
from __future__ import annotations

import re

import numpy as np
import pytest

from molforge.core import tools
from molforge.core.ff import nonbonded as nb
from molforge.core.model.system import Cell, System


def _liquid(n=1500, L=25.0, slab=False, seed=0):
    rng = np.random.default_rng(seed)
    pos = rng.uniform(0, L, (n, 3))
    if slab:
        pos[:, 2] = rng.uniform(0, L / 2, n)        # atoms only in the lower half: a vacuum gap along z
    s = System("x")
    s.add_atoms(["C"] * n, pos)
    s.cell = Cell.orthorhombic(L, L, L)
    return s


def test_bulk_gets_tail_slab_and_vacuum_do_not():
    bulk = nb.choose(_liquid(), "auto")
    assert bulk.mode == "tail" and "tail yes" in bulk.lines["pair_modify"] and not bulk.warnings
    slab = nb.choose(_liquid(slab=True), "auto")
    assert slab.mode == "cut" and "tail" not in slab.lines["pair_modify"]
    assert slab.warnings and "pppm/disp" in slab.warnings[0] and slab.geometry.kind == "slab"
    s = _liquid()
    s.cell.pbc = (True, True, False)
    assert nb.choose(s, "auto").geometry.kind == "nonperiodic" and nb.choose(s, "auto").mode == "cut"
    s.cell = None
    assert nb.choose(s, "auto").geometry.kind == "vacuum"


def test_every_mode_uses_lorentz_berthelot_mixing():
    for mode in nb.MODES:
        assert nb.choose(_liquid(), mode).lines["pair_modify"].startswith("mix arithmetic")


def test_forcing_tail_on_a_slab_warns():
    assert nb.choose(_liquid(slab=True), "tail").warnings


def test_styles_replace_in_place_and_round_trip_settings():
    from molforge.core.protocol.script import Protocol, Settings
    base = ["units           real", "atom_style      full", "pair_style      lj/cut/coul/long 10.0",
            "pair_modify     mix arithmetic", "special_bonds   amber", "kspace_style    pppm 1.0e-4"]
    for mode in nb.MODES:
        styles = nb.apply_to_styles(base, nb.choose(_liquid(), mode))
        assert sum(ln.startswith("pair_style") for ln in styles) == 1
        p = Protocol(settings=Settings(styles=styles))
        q = Protocol.from_script(p.to_script())
        assert isinstance(q.settings, Settings) and q.settings.styles == styles, mode


def test_parse_script_records_hand_edits_and_charmm_tail_is_ignored():
    d = nb.parse_script("pair_style lj/cut/coul/long 10.0\npair_modify mix arithmetic tail yes\nkspace_style pppm 1e-4\n"
                        "pair_modify mix arithmetic   # LAMMPS: options accumulate, tail stays on\n")
    assert d["tail"] == "yes" and d["cutoff"] == 10.0 and d["mixing"] == "arithmetic"
    d = nb.parse_script("pair_style lj/cut/coul/long 10.0\npair_modify mix arithmetic tail yes\npair_modify tail no\n")
    assert d["tail"] == "no"
    d = nb.parse_script("pair_modify tail yes\npair_style lj/cut/coul/long 10.0\n")   # pair_style resets modify
    assert d["tail"] == "no" and d["mixing"].startswith("geometric")
    d = nb.parse_script("pair_style lj/charmm/coul/long 9.0 10.0\npair_modify mix arithmetic tail yes\n")
    assert d["tail"] == "ignored (lj/charmm)" and d["inner_cutoff"] == 9.0 and d["cutoff"] == 10.0


def test_shift_with_tail_is_an_error():
    errs = [m for sev, m in nb.lint_script("pair_style lj/cut/coul/long 10.0\npair_modify mix arithmetic tail yes\n"
                                           "pair_modify shift yes\n") if sev == "error"]
    assert errs and "shift yes together with tail yes" in errs[0]
    assert not [s for s, _ in nb.lint_script("pair_style lj/cut/coul/long 10.0\npair_modify mix arithmetic shift yes\n")
                if s == "error"]
    assert not nb.lint_script("pair_style lj/cut/coul/long 10.0\npair_modify mix arithmetic tail yes\n")


@pytest.mark.lammps
def test_dry_run_reports_the_shift_tail_rule(tmp_path):
    from molforge.core.engine import lammps as engine
    (tmp_path / "in.x").write_text("units real\natom_style full\nregion b block 0 20 0 20 0 20\ncreate_box 1 b\n"
                                   "mass 1 12.0\npair_style lj/cut 10.0\npair_modify mix arithmetic tail yes shift yes\n"
                                   "pair_coeff * * 0.1 3.4\nrun 0\n")
    v = engine.validate(tmp_path, "in.x")
    assert not v.ok and any("shift yes together with tail yes" in e for e in v.errors)


@pytest.mark.lammps
def test_the_dry_run_leaves_no_final_data_behind(tmp_path):
    """-skiprun still writes write_data's file at step 0; left there, it passed for the end of a run that then failed."""
    from molforge.core.engine import lammps as engine
    (tmp_path / "keep.txt").write_text("mine")
    (tmp_path / "in.x").write_text("units real\natom_style full\nregion b block 0 20 0 20 0 20\ncreate_box 1 b\n"
                                   "mass 1 12.0\npair_style lj/cut 10.0\npair_coeff * * 0.1 3.4\nrun 1000\n"
                                   "write_data final.data\n")
    v = engine.validate(tmp_path, "in.x")
    assert v.ok, v.errors
    assert not (tmp_path / "final.data").exists()
    assert (tmp_path / "keep.txt").read_text() == "mine" and v.log.exists()


@pytest.mark.lammps
def test_lammps_applies_tail_only_for_lj_cut(tmp_path):
    """Physical check of the policy: etail != 0 for lj/cut + tail yes; lj/charmm silently gives 0."""
    from molforge.core.io.lammps_data import write_data
    from molforge.core.model.system import TypeRow
    s = _liquid(n=300, L=20.0)
    s.types["atom"].get_or_add(TypeRow("C", (0.1094, 3.39967), "lj", 12.011))
    s.set_column("type", np.zeros(s.n_atoms, np.int32))
    s.set_column("charge", np.where(np.arange(s.n_atoms) % 2, 0.1, -0.1))   # neutral, but PPPM needs charges
    write_data(s, tmp_path / "data.x", "full")
    out = {}
    for ps in ("lj/cut/coul/long 10.0", "lj/charmm/coul/long 9.0 10.0"):
        (tmp_path / "in.x").write_text(
            f"units real\natom_style full\npair_style {ps}\npair_modify mix arithmetic tail yes\nkspace_style pppm 1e-4\n"
            "read_data data.x\npair_coeff * * 0.1094 3.39967\nthermo_style custom step etail\nrun 0\n")
        r = tools.run([tools.lammps().require(), "-in", "in.x", "-log", "none", "-nocite"], cwd=tmp_path, timeout=120)
        rows = [ln.split() for ln in r.stdout.splitlines() if re.match(r"^\s*0\s+[-\d.]", ln)]
        assert rows, r.stdout[-800:]
        out[ps] = float(rows[-1][1])
    assert out["lj/cut/coul/long 10.0"] < -1.0 and out["lj/charmm/coul/long 9.0 10.0"] == 0.0
