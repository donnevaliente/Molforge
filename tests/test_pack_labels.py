"""A box merges its species' type tables by label, so one label must mean one set of parameters (docs/manual §5.4)."""
import numpy as np
import pytest

from molforge.core.build.packmol import PackError, check_type_labels
from molforge.core.model.system import System, TypeRow, TypeTable


def _mol(name: str, dihedral: tuple) -> System:
    s = System(name)
    s.add_atoms(["C", "C", "O", "H"], np.array([[0, 0, 0], [1.5, 0, 0], [2.0, 1.4, 0], [2.9, 1.5, 0.3]], float))
    s.types["atom"] = TypeTable([TypeRow("c3", (0.1078, 3.398), "lj", 12.01)])
    s.types["dihedral"] = TypeTable([TypeRow("c3-c3-oh-ho", dihedral, "fourier")])
    return s


def test_the_same_parameters_under_one_label_pack_together():
    check_type_labels([_mol("ethanol", (1, 0.16, 3, 0.0)), _mol("propanol", (1, 0.16, 3, 0.0))])


def test_a_label_with_two_parameter_sets_is_refused():
    with pytest.raises(PackError, match=r"dihedral type c3-c3-oh-ho .* ethanol .* fitted"):
        check_type_labels([_mol("ethanol", (1, 0.16, 3, 0.0)), _mol("fitted", (1, 0.42, 3, 0.0))])


def test_every_merge_refuses_a_label_with_two_parameter_sets():
    """replicate_molecule is where boxes, interfaces, welded stacks and multi-molecule imports merge type tables: the
    check holds for all of them. Crosslinking's concat is the exception: its callers re-type the merged molecules from
    one parametrisation of all of them (separate parmchk2 runs can give one improper label 1.1 and 10.5), so its
    tables are provisional and not checked."""
    from molforge.core.model.system import TypeConflict
    from molforge.core.react.reaction import concat
    a, b = _mol("ethanol", (1, 0.16, 3, 0.0)), _mol("fitted", (1, 0.42, 3, 0.0))
    box = System("box")
    box.replicate_molecule(a, [a.positions])
    box.replicate_molecule(_mol("propanol", (1, 0.16, 3, 0.0)), [a.positions + 5])     # the same set: merged
    assert len(box.types["dihedral"]) == 1
    with pytest.raises(TypeConflict, match="c3-c3-oh-ho"):
        box.replicate_molecule(b, [b.positions + 10])
    merged = concat([a, b])                                    # provisional: re-typed by its callers
    assert merged.n_atoms == 8
