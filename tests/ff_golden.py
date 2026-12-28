"""The parameter files ADR-0022 step 1 must leave byte-identical (acceptance test of the GAFF/GAFF2 plugin refactor):
the six benchmark liquids (typed with GAFF2, Gasteiger charges: the typing and every parameter line, deterministic;
charges do not enter a parameter file) and the vitrimer network's closed type set (the RESP-charged model compounds of
2026-11-21 and the fitted terms of 2026-11-22, from ``tests/fixtures/ff_golden``).

``python -m tests.ff_golden`` writes the golden files. They were written once, with the code before the refactor
(2026-11-24); the test (tests/test_ff_plugins.py) regenerates them and compares byte for byte."""
from __future__ import annotations

import json
import sys
from pathlib import Path

GOLDEN = Path(__file__).parent / "fixtures" / "ff_golden"


def liquids() -> dict[str, str]:
    from molforge.core.benchmark import EXPERIMENT
    return {k: v.smiles for k, v in EXPERIMENT.items()}


def liquid_params(key: str, smiles: str, out: Path) -> Path:
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.lammps_params import write_params
    s = from_smiles(smiles, key)
    wf.parametrize(s, "gasteiger", allow_analogs=True)
    return write_params(s, out / f"{key}.params")


def vitrimer_params(out: Path) -> Path:
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.react import recipes as rc
    from molforge.core.react.reaction import concat
    r = rc.epoxy_disulfide(amine_model="CSSc1ccc(N)cc1", epoxy_model="C1OC1COc1ccccc1")
    fits = [json.loads(f.read_text(encoding="utf-8")) for f in sorted((GOLDEN / "vitrimer_fits").glob("*.json"))]
    prep = rc.prepare(r, "resp", cache=GOLDEN / "vitrimer_models", fits=fits)
    box = concat([prep.mol[n].copy() for n in sorted(prep.mol)], "epoxy+amine")
    prep.ff.retype(box)
    return write_params(box, out / "vitrimer_network.params")


def style_header(out: Path) -> Path:
    """The style lines a box's input header gets (``style_block`` with the per-box non-bonded choice), for a typed
    liquid molecule: where the conventions come from moves in the refactor, the lines must not."""
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import nonbonded as nb
    from molforge.core.ff.lammps_params import style_block
    s = from_smiles("CCO", "ethanol")
    wf.parametrize(s, "gasteiger", allow_analogs=True)
    lines = style_block(s) + ["# applied:"] + nb.apply_to_styles(style_block(s), nb.NonbondedChoice(
        "tail", "tail", nb.classify_geometry(s)))
    f = out / "styles.txt"
    f.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return f


def write_all(out: Path) -> list[Path]:
    out.mkdir(parents=True, exist_ok=True)
    files = [liquid_params(k, smi, out) for k, smi in liquids().items()]
    files.append(vitrimer_params(out))
    files.append(style_header(out))
    return files


if __name__ == "__main__":
    dest = Path(sys.argv[1]) if len(sys.argv) > 1 else GOLDEN / "params"
    for f in write_all(dest):
        print(f)
