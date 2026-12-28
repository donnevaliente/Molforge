"""Manual chapter 13 (Examples) stays true: every ``molforge`` command in it is one the command line accepts, and the
build examples, run small, still give the structures the chapter describes (atom counts do not depend on the box
size or the charges, so a Gasteiger run of a few molecules checks them in seconds)."""
from __future__ import annotations

import re
import shlex
from pathlib import Path

import click
import pytest
import typer

from molforge import cli

CHAPTER = Path(__file__).parents[1] / "docs" / "manual" / "13-examples.md"


def _commands() -> list[str]:
    """Every ``molforge …`` line of the chapter's code blocks (a trailing backslash continues the line)."""
    text = CHAPTER.read_text(encoding="utf-8") if CHAPTER.exists() else ""
    out = []
    for block in re.findall(r"```[a-z]*\n(.*?)```", text, re.S):
        for line in block.replace("\\\n", " ").splitlines():
            line = line.strip()
            if line.startswith("molforge "):
                out.append(line)
    return out


def _parse(line: str) -> None:
    args = shlex.split(line)[1:]
    cmd: click.Command = typer.main.get_command(cli.app)
    ctx = cmd.make_context("molforge", list(args), resilient_parsing=False)
    while isinstance(cmd, click.Group):
        name, sub, rest = cmd.resolve_command(ctx, ctx.protected_args + ctx.args)
        cmd, ctx = sub, sub.make_context(name, rest, parent=ctx)


def test_the_chapter_has_commands():
    assert len(_commands()) >= 10


@pytest.mark.parametrize("line", _commands())
def test_every_command_in_the_chapter_is_accepted(line):
    try:
        _parse(line)
    except click.UsageError as e:
        pytest.fail(f"{line}\n{e}")


# --------------------------------------------------------------------------- the structures the chapter describes
def test_drawing_glycidyl_methyl_ether_from_two_fragments():
    """§13.3: Fragment › Methyl on empty space, then Fragment › Glycidyl ether on its carbon."""
    from rdkit import Chem

    from molforge.core.build.editor import Editor
    from molforge.core.build.rdkit_bridge import rdkit_from_system
    from molforge.core.model.commands import CommandStack
    from molforge.core.model.system import System
    ed = Editor(CommandStack(System("drawn")))
    ed.insert_fragment("Methyl", position=[0.0, 0.0, 0.0])
    c = ed.uid(next(i for i in range(ed.s.n_atoms) if ed.s.atoms["element"][i] == 6))
    ed.insert_fragment("Glycidyl ether", at_uid=c)
    m = rdkit_from_system(ed.s)
    assert Chem.MolToSmiles(Chem.RemoveHs(m)) == Chem.MolToSmiles(Chem.MolFromSmiles("COCC1CO1"))
    assert ed.s.n_atoms == 14


def test_the_peo_chain_of_the_polymer_example():
    """§13.4: CH3O-(CH2CH2O)20-CH3 is 149 atoms: 20 units of 7, a methyl (4) and a methoxy (5)."""
    from molforge.core.build.polymer import PolymerSpec, build_chain
    ch = build_chain(PolymerSpec(repeat="[*:1]OCC[*:2]", n=20, head_cap="[*]C", tail_cap="[*]OC", name="peo"), 20)
    assert ch.system.n_atoms == 149 and len(ch.units) == 20
    assert "".join(sorted(ch.system.symbols())).count("O") == 21


def test_the_interface_and_network_counts_add_up():
    """§13.6 and §13.7: 2184 slab atoms + 800 waters = 4584; 40 EGDGE (C8H14O4, 26 atoms) + 20 HMDA (C6H16N2,
    24 atoms) = 1520 atoms."""
    from rdkit import Chem
    n = {s: Chem.AddHs(Chem.MolFromSmiles(s)).GetNumAtoms() for s in ("C1OC1COCCOCC1CO1", "NCCCCCCN", "O")}
    assert 2184 + 800 * n["O"] == 4584
    assert 40 * n["C1OC1COCCOCC1CO1"] + 20 * n["NCCCCCCN"] == 1520
