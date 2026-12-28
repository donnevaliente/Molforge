"""The dioxaborolane exchange's contact condition and re-fire guard (ADR-0053, user 2026-12-27)."""
import pytest

from molforge.core.react import bondreact as br
from molforge.core.react import exchange as ex
from molforge.core.react.reaction import DIOXABOROLANE_CURE, DIOXABOROLANE_METATHESIS, ReactionDef
from molforge.core.react.recipes import rdef_from_dict, rdef_to_dict


def test_constraint_lines_plain_and_with_alternatives():
    assert br.constraint_lines([["distance 1 2 0.0 3.0"], ["distance 3 4 0.0 3.0"]]) == \
        ["distance 1 2 0.0 3.0", "distance 3 4 0.0 3.0"]
    assert br.constraint_lines([["a"], ["b", "c"], ["d", "e"]]) == \
        ["a &&", "(b ||", "c) &&", "(d ||", "e)"]


def test_contact_any_needs_one_oxygen_of_the_other_ring_per_boron():
    r = DIOXABOROLANE_METATHESIS
    near = {(1, 7): 3.0, (1, 10): 4.4, (6, 2): 4.6, (6, 5): 3.5}
    assert r.satisfied(lambda a, b: near[(a, b)])
    far = {**near, (6, 5): 3.9}
    assert not r.satisfied(lambda a, b: far[(a, b)])


def test_the_cure_keeps_its_settings_as_run():
    assert DIOXABOROLANE_CURE.contact_any == () and not DIOXABOROLANE_CURE.refire_guard
    assert DIOXABOROLANE_METATHESIS.refire_guard


def test_refire_guard_limit_and_refusal():
    assert ex.refire_limit(10, 100) == pytest.approx(0.01)
    ex.refire_check(0.01, 10, 100)
    with pytest.raises(ex.ExchangeError, match="stabilisation windows"):
        ex.refire_check(1.0, 10, 100, ["dioxaborolane-metathesis"])
    assert ex.guarded([DIOXABOROLANE_METATHESIS, DIOXABOROLANE_CURE]) == ["dioxaborolane-metathesis"]
    from molforge.core.react.reaction import DIELS_ALDER, DISULFIDE_METATHESIS
    assert ex.guarded([DISULFIDE_METATHESIS, DIELS_ALDER]) == [DISULFIDE_METATHESIS.name]


def test_saved_recipes_round_trip_and_old_ones_take_the_built_in_contact():
    r = DIOXABOROLANE_METATHESIS
    assert rdef_from_dict(rdef_to_dict(r)) == r
    old = rdef_to_dict(r)
    del old["contact_any"], old["refire_guard"]
    back = rdef_from_dict(old)
    assert back.contact_any == r.contact_any and back.refire_guard
    other = ReactionDef("x", r.smarts.replace("[B;X3:1]", "[B;X3;R:1]"), (1, 6), 4.3, "c")
    assert rdef_from_dict(rdef_to_dict(other)).contact_any == ()
