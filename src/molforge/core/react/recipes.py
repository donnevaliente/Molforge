"""Crosslinking recipes: from two monomers to a cured network.

A recipe names the reactions, the monomers, and the model compounds whose GAFF2 types and charges
the reaction templates are made from. ``prepare`` types and charges every molecule (like any other
molecule in MolForge), builds the templates and the closed type set; ``cure`` packs the mixture and
runs one of the two engines (ADR-0019).

Model compounds: by default the monomers themselves. The adducts (the products of each reaction on
the models) are generated from the reaction definition, so their structure is not typed in by
hand. Smaller models (the reactive end of a monomer, capped) make the RESP calculations much
cheaper; they must contain the monomer's reactive site with the same neighbourhood out to the
template depth, which ``build_template`` and the engines check by matching.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ..build.rdkit_bridge import from_smiles
from ..io.cjson import read_cjson, write_cjson
from ..model.system import System
from . import bondreact as br
from . import crosslink as cl
from . import network as nw
from .reaction import (
    CHARGE_DEPTH,
    EPOXY_AMINE_PRIMARY,
    EPOXY_AMINE_SECONDARY,
    REACTIONS,
    ReactionDef,
    Template,
    template_variants,
)

ENGINES = ("loop", "bond/react")


class RecipeError(ValueError):
    pass


@dataclass
class Recipe:
    name: str
    monomers: dict[str, str]                           # name -> SMILES, in packing order
    molecules: dict[str, str]                          # every molecule to type and charge: name -> SMILES
    steps: list[tuple[ReactionDef, list[str], str]]    # (reaction, reactant model names, product model name)
    seed: list[str]                                    # monomer names that give every reaction a site once, in order
    notes: list[str] = field(default_factory=list)
    # Phase 3b: bond-exchange reactions of the cured network, (reaction, reactant model names, product model names)
    # and the molecules that give each exchange a site once (for the fix bond/react templates): one list for all
    # exchanges, or one list per exchange (``exchange_seed_molecules``)
    exchanges: list[tuple[ReactionDef, list[str], list[str]]] = field(default_factory=list)
    exchange_seed: list = field(default_factory=list)
    # SMILES of small molecules a cure step releases and the cure removes afterwards (an imine condensation's water)
    byproducts: list[str] = field(default_factory=list)


@dataclass
class Prepared:
    recipe: Recipe
    mol: dict[str, System]
    templates: list[Template]
    ff: nw.NetworkFF
    typing: dict = field(default_factory=dict)         # name -> {"analog_terms": [...], "refit_terms": [...]}
    charge_method: str = "resp"
    charge_depth: int = CHARGE_DEPTH
    exchange_templates: list[Template] = field(default_factory=list)
    fits: list = field(default_factory=list)            # ff/torsion_fit.FitResult applied to molecules and type set
    exchange_of: list[int] = field(default_factory=list)  # per exchange template: its entry in recipe.exchanges


def adduct_smiles(rdef: ReactionDef, reactants: list[str]) -> str:
    """SMILES of the product of ``rdef`` on the reactants (the first product if a reactant has several
    equivalent sites). Stereochemistry is not specified: the new stereocentre is left open."""
    rxn = AllChem.ReactionFromSmarts(rdef.smarts)
    mols = []
    for smi in reactants:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            raise RecipeError(f"RDKit could not parse {smi!r}")
        mols.append(Chem.AddHs(m))
    found = set()
    for prods in rxn.RunReactants(tuple(mols)):
        for p in prods:
            try:
                Chem.SanitizeMol(p)
            except Exception:                         # an impossible product of an odd match: skip it
                continue
            found.add(Chem.MolToSmiles(Chem.RemoveHs(p), isomericSmiles=False))
    if not found:
        raise RecipeError(f"{rdef.name} does not apply to {' + '.join(reactants)}")
    return sorted(found)[0]


def _has(smiles: str, smarts: str) -> bool:
    m = Chem.MolFromSmiles(smiles)
    return m is not None and m.HasSubstructMatch(Chem.MolFromSmarts(smarts))


def epoxy_amine(amine: str, epoxy: str, amine_model: str | None = None, epoxy_model: str | None = None,
                names: tuple[str, str] = ("amine", "epoxy")) -> Recipe:
    """Amine hardener + epoxy resin. A primary amine reacts twice (two reactions, two adducts)."""
    if not _has(epoxy, "[CH2;r3]1[O;r3][C;r3]1"):
        raise RecipeError("the epoxy monomer has no terminal epoxide group (a three-membered C-O-C ring with a CH2)")
    primary, secondary = _has(amine, "[NX3;H2][#6]"), _has(amine, "[NX3;H1]([#6])[#6]")
    if not primary and not secondary:
        raise RecipeError("the amine monomer has no primary or secondary amine group")
    am, ep = amine_model or amine, epoxy_model or epoxy
    for model, mono, what in ((am, amine, "amine"), (ep, epoxy, "epoxy")):
        if model != mono and Chem.MolFromSmiles(model) is None:
            raise RecipeError(f"RDKit could not parse the {what} model {model!r}")
    an, en = names
    molecules = {an: amine, en: epoxy}
    amn, epn = an, en
    if am != amine:
        amn = f"{an}_model"
        molecules[amn] = am
    if ep != epoxy:
        epn = f"{en}_model"
        molecules[epn] = ep
    steps = []
    notes = []
    if primary and _has(am, "[NX3;H2][#6]"):
        a1 = adduct_smiles(EPOXY_AMINE_PRIMARY, [am, ep])
        molecules["adduct1"] = a1
        steps.append((EPOXY_AMINE_PRIMARY, [amn, epn], "adduct1"))
        a2 = adduct_smiles(EPOXY_AMINE_SECONDARY, [a1, ep])
        molecules["adduct2"] = a2
        steps.append((EPOXY_AMINE_SECONDARY, ["adduct1", epn], "adduct2"))
        seed = [an, en, en]
    elif primary:
        raise RecipeError("the amine monomer has a primary amine but the amine model does not")
    else:
        a2 = adduct_smiles(EPOXY_AMINE_SECONDARY, [am, ep])
        molecules["adduct2"] = a2
        steps.append((EPOXY_AMINE_SECONDARY, [amn, epn], "adduct2"))
        seed = [an, en]
    if primary and secondary:
        notes.append("the amine has both primary and secondary amine groups; the templates are built from its primary "
                     "groups, and a native secondary group reacts only if its neighbourhood matches them")
    return Recipe(f"{en}+{an}", {en: epoxy, an: amine}, molecules, steps, seed, notes)


AFD = "Nc1ccc(SSc2ccc(N)cc2)cc1"          # 4-aminophenyl disulfide (bis(4-aminophenyl) disulfide)
DGEBA = "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1"


def epoxy_disulfide(epoxy: str = DGEBA, amine: str = AFD, amine_model: str | None = None,
                    epoxy_model: str | None = None, names: tuple[str, str] = ("amine", "epoxy")) -> Recipe:
    """A disulfide vitrimer (Phase 3b): an epoxy cured by a diamine that carries an S-S bond (by default
    DGEBA + 4-aminophenyl disulfide, the system of Singh & Sundararaghavan, Chem. Phys. Lett. 760 (2020)
    137966), then disulfide metathesis in the cured network.

    The exchange's model compounds are the amine monomer itself, twice: the exchange of two disulfides of the
    same monomer gives the same two molecules back, so the templates change no type and no charge (the
    epoxy-amine reaction's charge region, 2 bonds from N, never reaches the S atoms of an aminophenyl
    disulfide, which are 5 bonds away)."""
    from .reaction import DISULFIDE_METATHESIS
    if not _has(amine, "[S;X2]-[S;X2]"):
        raise RecipeError("the amine monomer has no disulfide (S-S) bond")
    r = epoxy_amine(amine, epoxy, amine_model, epoxy_model, names)
    an = names[0]
    r.exchanges = [(DISULFIDE_METATHESIS, [an, an], [an, an])]
    r.exchange_seed = [an, an]
    r.notes.append("disulfide metathesis between the S-S bonds of the cured network (Phase 3b)")
    return r


def _all_products(rdef: ReactionDef, reactants: list[str]) -> list[list[str]]:
    """Every product set of ``rdef`` on the reactants (SMILES, no hydrogens), one per match."""
    rxn = AllChem.ReactionFromSmarts(rdef.smarts)
    out = []
    for prods in rxn.RunReactants(tuple(Chem.AddHs(Chem.MolFromSmiles(s)) for s in reactants)):
        try:
            for p in prods:
                Chem.SanitizeMol(p)
        except Exception:                             # an impossible product of an odd match: skip it
            continue
        out.append(sorted(Chem.MolToSmiles(Chem.RemoveHs(p), isomericSmiles=False) for p in prods))
    return out


def exchange_products(rdef: ReactionDef, reactants: list[str]) -> list[str]:
    """SMILES of the two products of an exchange on two reactants (the first match, as ``adduct_smiles``). For a
    degenerate exchange (disulfide metathesis of two equal molecules) they are the reactants themselves."""
    rxn = AllChem.ReactionFromSmarts(rdef.smarts)
    mols = [Chem.AddHs(Chem.MolFromSmiles(s)) for s in reactants]
    found = []
    for prods in rxn.RunReactants(tuple(mols)):
        try:
            for p in prods:
                Chem.SanitizeMol(p)
        except Exception:                             # an impossible product of an odd match: skip it
            continue
        found.append(sorted(Chem.MolToSmiles(Chem.RemoveHs(p), isomericSmiles=False) for p in prods))
    if not found:
        raise RecipeError(f"{rdef.name} does not apply to {' + '.join(reactants)}")
    return sorted(found)[0]


# HS-(CH2)6-S-S-(CH2)6-SH, a dithiol carrying an S-S bond (model). The hexyl spacers keep each thiol end 7 bonds from
# the S-S, beyond the 3-bond neighbourhood a template matches (reaction.REGION_DEPTH): with an ethyl spacer the
# disulfide's sites would look different once an end has reacted with an epoxide, and templates cut from the monomer
# would stop matching them.
DITHIOL_SS = "SCCCCCCSSCCCCCCS"
BDDGE = "C1OC1COCCCCOCC1CO1"                     # 1,4-butanediol diglycidyl ether


def epoxy_thiol_disulfide(epoxy: str = BDDGE, thiol: str = DITHIOL_SS, thiol_model: str | None = None,
                          epoxy_model: str | None = None, names: tuple[str, str] = ("thiol", "epoxy")) -> Recipe:
    """A thiol-disulfide vitrimer (Phase 3b.3): an epoxy cured by a thiol that carries an S-S bond (thiol-epoxy,
    ``THIOL_EPOXY``); with thiol in excess, free thiols remain and exchange with the disulfides (``THIOL_DISULFIDE``,
    the hydrogen moves S -> S, so the two S atoms swap types: sh <-> ss).

    The defaults are a small model formulation for the software check (user, 2026-11-23: remaining mechanisms get
    software checks only), not a published one. The base or catalyst of both reactions is not modelled: its effect
    is folded into the probability per encounter (and Ea of the Arrhenius rate option).

    The exchange's model compounds are the thiol monomer twice; its products are generated from the reaction (a
    thiol attacking the S-S of another thiol monomer gives two different molecules, so the templates change types
    and charges, unlike disulfide metathesis)."""
    from .reaction import THIOL_DISULFIDE, THIOL_EPOXY
    if not _has(epoxy, "[CH2;r3]1[O;r3][C;r3]1"):
        raise RecipeError("the epoxy monomer has no terminal epoxide group (a three-membered C-O-C ring with a CH2)")
    if not _has(thiol, "[SX2;H1]"):
        raise RecipeError("the thiol monomer has no thiol (S-H) group")
    if not _has(thiol, "[S;X2]-[S;X2]"):
        raise RecipeError("the thiol monomer has no disulfide (S-S) bond: nothing for the free thiols to exchange with")
    th, ep = thiol_model or thiol, epoxy_model or epoxy
    tn, en = names
    molecules = {tn: thiol, en: epoxy}
    thn, epn = tn, en
    if th != thiol:
        thn = f"{tn}_model"
        molecules[thn] = th
    if ep != epoxy:
        epn = f"{en}_model"
        molecules[epn] = ep
    molecules["adduct1"] = adduct_smiles(THIOL_EPOXY, [th, ep])
    p1, p2 = exchange_products(THIOL_DISULFIDE, [th, th])
    molecules["exchange_p1"], molecules["exchange_p2"] = p1, p2
    r = Recipe(f"{en}+{tn}", {en: epoxy, tn: thiol}, molecules, [(THIOL_EPOXY, [thn, epn], "adduct1")], [tn, en],
               ["thiol-epoxy cure, then thiol-disulfide exchange between the free thiols and the S-S bonds (Phase 3b.3); "
                "the base or catalyst is not modelled, its effect is folded into the probability per encounter",
                "leave thiol in excess (more S-H than epoxide groups): without free thiols there is no exchange"])
    r.exchanges = [(THIOL_DISULFIDE, [thn, thn], ["exchange_p1", "exchange_p2"])]
    r.exchange_seed = [tn, tn]
    return r


# The four states of a glycerol-type unit of a beta-hydroxy-ester network (docs/phase3b.md section 5; the RESP models of
# scripts/transesterification_resp.py with an acetyl acyl, "C"): {a} is the acyl chain before the carbonyl carbon.
TRANSESTER_UNITS = {
    "hydroxy_ester": "{a}C(=O)OCC(O)COc1ccccc1",           # primary ester, secondary OH (the cure's product)
    "hydroxy_ester_2": "{a}C(=O)OC(CO)COc1ccccc1",         # secondary ester, primary OH
    "diester": "{a}C(=O)OCC(OC({a})=O)COc1ccccc1",
    "diol": "OCC(O)COc1ccccc1",
}
_UNIT_CODE = {"hydroxy_ester": "he", "hydroxy_ester_2": "he2", "diester": "de", "diol": "dl"}
# (unit, position) of the attacking OH, and of the ester's alkoxy O: 4 x 4 = 16 templates
TRANSESTER_OH = [("hydroxy_ester", "s"), ("hydroxy_ester_2", "p"), ("diol", "p"), ("diol", "s")]
TRANSESTER_ESTER = [("hydroxy_ester", "p"), ("hydroxy_ester_2", "s"), ("diester", "p"), ("diester", "s")]
ADIPIC = "OC(=O)CCCCC(=O)O"


def epoxy_acid_transester(epoxy: str = DGEBA, acid: str = ADIPIC, acyl: str = "CCC",
                          names: tuple[str, str] = ("acid", "epoxy")) -> Recipe:
    """A transesterification vitrimer (Phase 3b.3): an epoxy cured by a carboxylic acid (``EPOXY_ACID``) to a
    beta-hydroxy-ester network, whose OH groups exchange with its esters (16 templates, one per neighbour state).

    The templates' model compounds are the four unit states (``TRANSESTER_UNITS``), each with the acyl chain ``acyl``
    before the carbonyl and a phenoxy end. They must look like the network out to the template's 3-bond neighbourhood
    (``reaction.REGION_DEPTH``): the phenoxy end does for an aryl glycidyl ether (DGEBA); ``acyl`` must for the acid.
    The default, a butanoyl ("CCC"), matches any linear aliphatic diacid with at least three CH2 groups (adipic acid by
    default). The acetyl ("C") of the RESP models of 2026-11-22 matches only a monoacid's acetyl ester.

    The defaults are a model formulation for the software check (user, 2026-11-23), not a published one; the catalyst of
    both reactions (Zn(OAc)2, TBD, ...) is not modelled, its effect is folded into the probability per encounter."""
    from .reaction import EPOXY_ACID, transesterification_at
    if not _has(epoxy, "[CH2;r3]1[O;r3][C;r3]1"):
        raise RecipeError("the epoxy monomer has no terminal epoxide group (a three-membered C-O-C ring with a CH2)")
    if not _has(acid, "[CX3](=O)[OX2H1]"):
        raise RecipeError("the acid monomer has no carboxylic acid group")
    if Chem.MolFromSmiles(f"{acyl}C(=O)O") is None:
        raise RecipeError(f"the acyl chain {acyl!r} is not valid SMILES")
    an, en = names
    units = {n: s.format(a=acyl) for n, s in TRANSESTER_UNITS.items()}
    molecules = {an: acid, en: epoxy, "adduct1": adduct_smiles(EPOXY_ACID, [acid, epoxy]), **units}
    canon = {Chem.CanonSmiles(s): n for n, s in units.items()}
    exchanges, seeds = [], []
    for ou, op in TRANSESTER_OH:
        for eu, ep in TRANSESTER_ESTER:
            rdef = transesterification_at(op, ep, f"tx-{_UNIT_CODE[ou]}{op}-{_UNIT_CODE[eu]}{ep}")
            prods = []
            for smi in exchange_products(rdef, [units[ou], units[eu]]):
                name = canon.get(Chem.CanonSmiles(smi))
                if name is None:                          # the set of four states is closed: this would be a bug
                    raise RecipeError(f"{rdef.name} gives {smi}, which is not one of the four unit states")
                prods.append(name)
            exchanges.append((rdef, [ou, eu], prods))
            seeds.append([ou, eu])
    r = Recipe(f"{en}+{an}", {en: epoxy, an: acid}, molecules, [(EPOXY_ACID, [an, en], "adduct1")], [an, en],
               ["epoxy-acid cure (primary ester), then transesterification between the network's OH and ester groups, "
                "16 templates (attacking OH primary/secondary x its unit's state, the same for the ester; Phase 3b.3); "
                "the catalyst is not modelled, its effect is folded into the probability per encounter",
                f"unit-state models with the acyl chain {acyl!r} before the carbonyl: it must match the acid's out to "
                "3 bonds"])
    r.exchanges = exchanges
    r.exchange_seed = seeds
    return r


def _graph_key(m: Chem.Mol) -> str:
    """A molecule's bond graph as a canonical SMILES: elements and connectivity, every bond single, hydrogens explicit.
    A network LAMMPS wrote back has no bond orders (an aromatic ring reads as single bonds), so orders are not
    compared."""
    rw = Chem.RWMol(m)
    for b in rw.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in rw.GetAtoms():
        a.SetIsAromatic(False)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
        a.SetFormalCharge(0)
    out = rw.GetMol()
    out.UpdatePropertyCache(strict=False)
    return Chem.MolToSmiles(out, canonical=True)


def remove_byproducts(s: System, smiles: list[str]) -> dict[str, int]:
    """Delete the free molecules that are one of ``smiles`` (a condensation's water, a released dioxaborolane) from a
    cured network, in place. Returns {SMILES: molecules removed}. A molecule is compared by its bond graph (elements and
    connectivity; bond orders are not compared, since LAMMPS does not keep them)."""
    if not smiles:
        return {}
    from .reaction import graph_mol
    want = {_graph_key(Chem.AddHs(Chem.MolFromSmiles(x))): x for x in smiles}
    sizes = {Chem.AddHs(Chem.MolFromSmiles(x)).GetNumAtoms() for x in smiles}
    mol = s.molecule_ids()
    out: dict[str, int] = {}
    drop: list[int] = []
    for m in np.unique(mol):
        idx = np.flatnonzero(mol == m)
        if len(idx) not in sizes:
            continue
        g, _ = graph_mol(s, idx)
        key = _graph_key(g)
        if key in want:
            out[want[key]] = out.get(want[key], 0) + 1
            drop += idx.tolist()
    if drop:
        # bond/react rescales each reaction's charge region as a whole, so a released molecule can leave with a small
        # net charge; removing it would leave the network charged. Its charge goes back, spread evenly over the rest
        has_q = "charge" in s.atoms
        q = float(np.asarray(s.atoms["charge"], float)[drop].sum()) if has_q else 0.0
        s.delete_atoms(sorted(drop))
        if has_q and abs(q) > 1e-6 and len(s.atoms["charge"]):
            s.atoms["charge"] = np.asarray(s.atoms["charge"], float) + q / len(s.atoms["charge"])
            s.meta["byproduct_charge"] = {"removed_e": round(q, 6), "per_atom_e": q / len(s.atoms["charge"]),
                                          "atoms": int(len(s.atoms["charge"]))}
    return out



def _drop_byproducts(res, smiles: list[str]) -> dict[str, int]:
    """``remove_byproducts`` on a cure's network, with a note when the removed molecules' charge was spread back."""
    removed = remove_byproducts(res.system, smiles)
    q = res.system.meta.pop("byproduct_charge", None)
    if q:
        res.notes.append(f"the removed by-products carried {q['removed_e']:+.4f} e (bond/react rescales each "
                         f"reaction's charge region as a whole); spread back over the network's {q['atoms']} atoms "
                         f"({q['per_atom_e']:+.1e} e each), so its net charge is unchanged")
    return removed

# Dioxaborolane vitrimer (ADR-0053; Rottger et al., Science 356, 62 (2017)). Model compounds: the pendant unit of
# monomer 3b (a 2-phenyl-1,3,2-dioxaborolane on (CH2)4-O-C(=O), the methacrylate's ester cut to an acetate) and the
# crosslinker 4 itself; the pendant's ring carbon is four CH2 from the ester, so its sites look alike to their matching
# neighbourhood on a chain or in the model.
BORONIC_PENDANT = "CC(=O)OCCCCC1COB(c2ccccc2)O1"
BIS_DIOXABOROLANE = "CC1COB(c2ccc(B3OCC(C)O3)cc2)O1"     # 2,2'-(1,4-phenylene)bis(4-methyl-1,3,2-dioxaborolane)


def dioxaborolane_metathesis(pendant: str = BORONIC_PENDANT, crosslinker: str = BIS_DIOXABOROLANE,
                             names: tuple[str, str] = ("pendant", "crosslinker")) -> Recipe:
    """A dioxaborolane vitrimer (ADR-0053): pendant dioxaborolanes crosslinked by metathesis with a bis-dioxaborolane
    (``DIOXABOROLANE_CURE``: a pendant group with a crosslinker end, one template per state of the crosslinker's other
    end); the small dioxaborolane each crosslink releases is removed after the cure, as the paper distils it out. The
    network then exchanges by the same metathesis (``DIOXABOROLANE_METATHESIS``): a crosslink with a pendant group (the
    crosslink moves), two crosslinks, and two pendant groups (no change of topology, counted).

    Needs GAFF2 with an accepted boron set (``molforge boron-fit-accept``). Any catalyst, water and the free diols the
    paper leaves open are not modelled; their effect is in the probability per encounter (and Ea)."""
    from .reaction import DIOXABOROLANE_CURE as C
    from .reaction import DIOXABOROLANE_CURE_2 as C2
    from .reaction import DIOXABOROLANE_METATHESIS as M
    ring = "[BX3]1OCCO1"
    if not _has(pendant, ring) or not _has(crosslinker, ring):
        raise RecipeError("the pendant and the crosslinker each need a 1,3,2-dioxaborolane ring (B in a 5-ring with two "
                          "O)")
    if len(Chem.MolFromSmiles(crosslinker).GetSubstructMatches(Chem.MolFromSmarts(ring))) < 2:
        raise RecipeError("the crosslinker needs two dioxaborolane rings")
    pn, cn = names
    adduct, released = sorted(exchange_products(M, [pendant, crosslinker]),
                              key=lambda x: Chem.MolFromSmiles(x).GetNumAtoms(), reverse=True)
    # the crosslinker's second end, once the first has reacted, has its own template (the matching region reaches the
    # other end's boron)
    crosslink = next(x for ps in _all_products(M, [pendant, adduct]) if released in ps for x in ps if x != released)
    if sorted(exchange_products(M, [adduct, pendant])) != sorted([adduct, pendant]):
        raise RecipeError("the crosslink-pendant exchange should give the same two molecules back")
    molecules = {pn: pendant, cn: crosslinker, "adduct1": adduct, "crosslink": crosslink, "released": released}
    r = Recipe(f"{cn}+{pn}", {pn: pendant, cn: crosslinker}, molecules,
               [(C, [pn, cn], ["adduct1", "released"]), (C2, [pn, "adduct1"], ["crosslink", "released"])],
               [pn, cn, pn],
               ["dioxaborolane metathesis cure (the released small dioxaborolane removed afterwards, as the paper distils "
                "it out), then metathesis exchange in the network (ADR-0053)",
                "two four-centre steps through a B2O2 intermediate (stage 0) are done as one net diol swap"],
               byproducts=[released])
    r.exchanges = [(M, ["adduct1", pn], ["adduct1", pn]),
                   (M, ["adduct1", "adduct1"], ["adduct1", "adduct1"]),
                   (M, [pn, pn], [pn, pn])]
    r.exchange_seed = [["adduct1", pn], ["adduct1", "adduct1"], [pn, pn]]
    return r


TPA = "O=Cc1ccc(C=O)cc1"                          # terephthalaldehyde
TREN = "NCCN(CCN)CCN"                             # tris(2-aminoethyl)amine


def aldehyde_amine_imine(aldehyde: str = TPA, amine: str = TREN, metathesis: bool = False,
                         names: tuple[str, str] = ("amine", "aldehyde")) -> Recipe:
    """A polyimine vitrimer (Phase 3b.3): an aldehyde condenses with a primary amine to an imine and water
    (``IMINE_CONDENSATION``); the water is removed after the cure. With amine in excess, free amines remain and exchange
    with the imines by transimination (``TRANSIMINATION``, both amine H move N -> N, so the two N swap types n2 <-> n8);
    ``metathesis`` adds imine metathesis between imines (``IMINE_METATHESIS``).

    The defaults are a model formulation for the software check (terephthalaldehyde + tris(2-aminoethyl)amine; user,
    2026-11-23), not a published one. Model compounds: the monomers, the imine adduct (one amine arm condensed with one
    aldehyde) and water. Transimination's reactants are the adduct and the amine monomer, which gives the same two
    molecules back; any acid catalysis and the hemiaminal intermediate are not modelled."""
    from .reaction import IMINE_CONDENSATION, IMINE_METATHESIS, TRANSIMINATION
    if not _has(aldehyde, "[CX3H1](=O)[#6]"):
        raise RecipeError("the aldehyde monomer has no aldehyde (C(=O)H) group")
    if not _has(amine, "[NX3;H2;!$(N-C=O)][#6]"):
        raise RecipeError("the amine monomer has no primary amine group")
    an, dn = names
    imine, water = sorted(exchange_products(IMINE_CONDENSATION, [aldehyde, amine]), key=lambda x: x == "O")
    if water != "O":
        raise RecipeError(f"the condensation of {aldehyde} and {amine} does not give water")
    molecules = {an: amine, dn: aldehyde, "adduct1": imine, "water": "O"}
    r = Recipe(f"{dn}+{an}", {dn: aldehyde, an: amine}, molecules,
               [(IMINE_CONDENSATION, [dn, an], ["adduct1", "water"])], [dn, an],
               ["imine condensation (water removed after the cure), then transimination between free amines and imines "
                "(Phase 3b.3); acid catalysis and the hemiaminal intermediate are not modelled, their effect is folded "
                "into the probability per encounter",
                "leave amine in excess (more N-H2 than aldehyde groups): without free amines there is no transimination"],
               byproducts=["O"])
    r.exchanges = [(TRANSIMINATION, ["adduct1", an], ["adduct1", an])]
    r.exchange_seed = [["adduct1", an]]
    if metathesis:
        r.exchanges.append((IMINE_METATHESIS, ["adduct1", "adduct1"], ["adduct1", "adduct1"]))
        r.exchange_seed.append(["adduct1", "adduct1"])
    return r


# Model formulation for the thioester software check (Phase 3b.3; user, 2026-11-24: Gasteiger software checks for the
# remaining chemistries). Not a published one: every S has three CH2 before anything else, so the one exchange template
# matches every thiol and thioester of the network to its 3-bond neighbourhood (reaction.REGION_DEPTH), reacted ends or
# not.
THIOESTER_DIENE = "C=CCCCCC(=O)SCCCCC=C"     # S-(hex-5-enyl) hept-6-enethioate: a thioester between two vinyl ends
TRITHIOL = "SCCCCC(CCCCS)CCCCS"              # 5-(4-mercaptobutyl)nonane-1,9-dithiol


def thiol_ene_thioester(ene: str = THIOESTER_DIENE, thiol: str = TRITHIOL,
                        names: tuple[str, str] = ("thiol", "ene")) -> Recipe:
    """A thioester vitrimer (Phase 3b.3): a thiol-ene network (``THIOL_ENE``) whose ene monomer carries a thioester;
    with thiol in excess, free thiols remain and exchange with the thioesters (``THIOL_THIOESTER``, the hydrogen moves
    S -> S, so the two S swap types: sh <-> ss).

    The defaults are a model formulation for the software check, not the published monomers (Wang et al., Mater. Horiz.
    2018, used a thioester diallyl ether). The radical initiator of the cure and the base or nucleophilic catalyst of the
    exchange are not modelled: their effect is folded into the probability per encounter (and Ea of the Arrhenius rate
    option).

    The exchange's model compounds are the thiol and ene monomers; its products are generated from the reaction (the
    thiol monomer with one arm acylated, and the ene's S side released as a thiol)."""
    from .reaction import THIOL_ENE, THIOL_THIOESTER
    if not _has(ene, "[CX3;H2]=[CX3;H1]"):
        raise RecipeError("the ene monomer has no terminal vinyl group (CH2=CH-)")
    if not _has(ene, "[CX3](=[OX1])[SX2;H0]"):
        raise RecipeError("the ene monomer has no thioester (C(=O)S) group: nothing for the free thiols to exchange with")
    if not _has(thiol, "[SX2;H1]"):
        raise RecipeError("the thiol monomer has no thiol (S-H) group")
    tn, en = names
    p1, p2 = exchange_products(THIOL_THIOESTER, [thiol, ene])
    molecules = {tn: thiol, en: ene, "adduct1": adduct_smiles(THIOL_ENE, [thiol, ene]),
                 "exchange_p1": p1, "exchange_p2": p2}
    r = Recipe(f"{en}+{tn}", {en: ene, tn: thiol}, molecules, [(THIOL_ENE, [tn, en], "adduct1")], [tn, en],
               ["thiol-ene cure, then thiol-thioester exchange between the free thiols and the thioesters (Phase 3b.3); "
                "the radical initiator and the exchange catalyst are not modelled, their effect is folded into the "
                "probability per encounter",
                "leave thiol in excess (more S-H than C=C groups): without free thiols there is no exchange"])
    r.exchanges = [(THIOL_THIOESTER, [tn, en], ["exchange_p1", "exchange_p2"])]
    r.exchange_seed = [tn, en]
    return r


# Polyurethane for the transcarbamoylation software check (Phase 3b.3; user, 2026-11-24). Hexamethylene diisocyanate is
# a common monomer; the triol is a model, with four CH2 before every OH, so the one exchange template matches every OH
# and every urethane of the network to its 3-bond neighbourhood, reacted arms or not.
HDI = "O=C=NCCCCCCN=C=O"                      # hexamethylene diisocyanate
TRIOL = "OCCCCC(CCCCO)CCCCO"                  # 5-(4-hydroxybutyl)nonane-1,9-diol


def isocyanate_alcohol_urethane(isocyanate: str = HDI, alcohol: str = TRIOL,
                                names: tuple[str, str] = ("alcohol", "isocyanate")) -> Recipe:
    """A polyurethane vitrimer (Phase 3b.3): an isocyanate cured by an alcohol to a urethane network
    (``ISOCYANATE_ALCOHOL``); with alcohol in excess, free OH groups remain and exchange with the urethanes by
    transcarbamoylation (``TRANSCARBAMOYLATION``, the hydrogen moves O -> O).

    The defaults are a model formulation for the software check (HDI with a model triol), not a published one. The
    catalyst, the dissociative route (urethane -> isocyanate + alcohol), allophanates and moisture are not modelled:
    their effect is folded into the probability per encounter (and Ea of the Arrhenius rate option).

    The exchange's model compounds are the alcohol monomer and the urethane adduct (one isocyanate on one OH arm); its
    products are generated from the reaction."""
    from .reaction import ISOCYANATE_ALCOHOL, TRANSCARBAMOYLATION
    if not _has(isocyanate, "[NX2]=[CX2]=[OX1]"):
        raise RecipeError("the isocyanate monomer has no isocyanate (N=C=O) group")
    if not _has(alcohol, "[OX2;H1;!$(O-C=O)][#6]"):
        raise RecipeError("the alcohol monomer has no hydroxyl (O-H) group")
    an, iname = names
    adduct = adduct_smiles(ISOCYANATE_ALCOHOL, [alcohol, isocyanate])
    p1, p2 = exchange_products(TRANSCARBAMOYLATION, [alcohol, adduct])
    molecules = {an: alcohol, iname: isocyanate, "adduct1": adduct, "exchange_p1": p1, "exchange_p2": p2}
    r = Recipe(f"{iname}+{an}", {iname: isocyanate, an: alcohol}, molecules,
               [(ISOCYANATE_ALCOHOL, [an, iname], "adduct1")], [an, iname],
               ["isocyanate-alcohol cure, then transcarbamoylation between the free OH groups and the urethanes "
                "(Phase 3b.3, associative only); the catalyst and the dissociative route are not modelled, their effect "
                "is folded into the probability per encounter",
                "leave alcohol in excess (more O-H than N=C=O groups): without free OH there is no exchange"])
    r.exchanges = [(TRANSCARBAMOYLATION, [an, "adduct1"], ["exchange_p1", "exchange_p2"])]
    r.exchange_seed = [an, "adduct1"]
    return r


# Vinylogous urethane network for the software check (Phase 3b.3; user, 2026-11-24). 1,6-Hexanediol bis(acetoacetate)
# is a real monomer; the triamine is a model, with four CH2 before every N, so the one exchange template matches every
# amine and vinylogous urethane of the network to its 3-bond neighbourhood, reacted arms or not.
HD_BISACETOACETATE = "CC(=O)CC(=O)OCCCCCCOC(=O)CC(C)=O"
TRIAMINE = "NCCCCC(CCCCN)CCCCN"               # 5-(4-aminobutyl)nonane-1,9-diamine


def acetoacetate_amine_vu(acetoacetate: str = HD_BISACETOACETATE, amine: str = TRIAMINE,
                          names: tuple[str, str] = ("amine", "acetoacetate")) -> Recipe:
    """A vinylogous urethane vitrimer (Phase 3b.3): an acetoacetate condenses with a primary amine to a vinylogous
    urethane and water (``ACETOACETATE_AMINE``); the water is removed after the cure. With amine in excess, free amines
    remain and exchange with the vinylogous urethanes by transamination (``VU_TRANSAMINATION``, one H moves N -> N).

    The defaults are a model formulation for the software check (hexanediol bis(acetoacetate) + a model triamine), not
    a published one. The exchange's model compounds are the amine monomer and the vinylogous urethane adduct (one
    amine arm on one acetoacetate), which gives the same two molecules back; the addition-elimination intermediate and
    any additive are not modelled, their effect is folded into the probability per encounter (and Ea)."""
    from .reaction import ACETOACETATE_AMINE, VU_TRANSAMINATION
    if not _has(acetoacetate, "[CX3](=O)([CH3])[CH2]C(=O)O"):
        raise RecipeError("the acetoacetate monomer has no acetoacetate (CH3-C(=O)-CH2-C(=O)O-) group")
    if not _has(amine, "[NX3;H2;!$(N-C=O)][#6]"):
        raise RecipeError("the amine monomer has no primary amine group")
    an, aa = names
    vu, water = sorted(exchange_products(ACETOACETATE_AMINE, [amine, acetoacetate]), key=lambda x: x == "O")
    if water != "O":
        raise RecipeError(f"the condensation of {acetoacetate} and {amine} does not give water")
    molecules = {an: amine, aa: acetoacetate, "adduct1": vu, "water": "O"}
    r = Recipe(f"{aa}+{an}", {aa: acetoacetate, an: amine}, molecules,
               [(ACETOACETATE_AMINE, [an, aa], ["adduct1", "water"])], [an, aa],
               ["acetoacetate-amine condensation (water removed after the cure), then transamination between free "
                "amines and vinylogous urethanes (Phase 3b.3); the intermediate and any additive are not modelled, "
                "their effect is folded into the probability per encounter",
                "leave amine in excess (more N-H2 than acetoacetate groups): without free amines there is no exchange"],
               byproducts=["O"])
    r.exchanges = [(VU_TRANSAMINATION, [an, "adduct1"], [an, "adduct1"])]
    r.exchange_seed = [an, "adduct1"]
    return r


# Diels-Alder network for the software check (Phase 3b.4; user, 2026-11-24). 1,6-Bismaleimidohexane is a real
# crosslinker; the trifuran is a model (three 2-alkylfurans on butyl arms), so one forward and one retro template match
# every furan, maleimide and adduct of the network to its 3-bond neighbourhood, reacted arms or not.
BISMALEIMIDE = "O=C1C=CC(=O)N1CCCCCCN1C(=O)C=CC1=O"       # 1,6-bismaleimidohexane
TRIFURAN = "c1coc(CCCCC(CCCCc2ccco2)CCCCc2ccco2)c1"


def furan_maleimide_da(furan: str = TRIFURAN, maleimide: str = BISMALEIMIDE,
                       names: tuple[str, str] = ("furan", "maleimide")) -> Recipe:
    """A Diels-Alder network (Phase 3b.4, dissociative): furans and maleimides add to oxanorbornene adducts in the
    cure (``DIELS_ALDER``); in a hold the adducts open (``RETRO_DIELS_ALDER``) and form again (``DA_FORWARD``), with a
    probability per attempt for each direction (``ExchangeSettings.prob`` and ``prob_retro``): their ratio sets the
    equilibrium, a model setting reported as one (ADR-0021).

    The defaults are a model formulation for the software check (a model trifuran + 1,6-bismaleimidohexane), not a
    published one. The forward templates' model compounds are the two monomers, the retro's the adduct (one furan arm on
    one maleimide); endo and exo are not distinguished."""
    from .reaction import DA_FORWARD, DIELS_ALDER, RETRO_DIELS_ALDER
    if not _has(furan, "c1ccoc1"):
        raise RecipeError("the furan monomer has no furan ring")
    if not _has(maleimide, "[CH1]1=[CH1]C(=O)NC1=O"):
        raise RecipeError("the maleimide monomer has no maleimide (C=C in a five-membered imide ring)")
    fn, mn = names
    molecules = {fn: furan, mn: maleimide, "adduct1": adduct_smiles(DIELS_ALDER, [furan, maleimide])}
    r = Recipe(f"{fn}+{mn}", {fn: furan, mn: maleimide}, molecules, [(DIELS_ALDER, [fn, mn], "adduct1")], [fn, mn],
               ["Diels-Alder cure, then a dissociative hold: the adducts open (retro-Diels-Alder) and form again, with "
                "a probability per attempt for each direction (Phase 3b.4); their ratio sets the equilibrium, a model "
                "setting",
                "a free furan or maleimide is what an opened adduct can re-form with; a small excess of either keeps "
                "partners available"])
    r.exchanges = [(DA_FORWARD, [fn, mn], ["adduct1"]), (RETRO_DIELS_ALDER, ["adduct1"], [fn, mn])]
    r.exchange_seed = [[fn, mn], ["adduct1"]]
    return r


def _unique_names(templates: list) -> list:
    """Templates of one reaction from several exchanges (other molecules) renamed as further variants
    ("dioxaborolane-metathesis~3"), so each has its own LAMMPS molecule IDs; base_name still gives the reaction."""
    from dataclasses import replace as _replace

    from .reaction import VARIANT_SEP, base_name
    seen: set[str] = set()
    out = []
    for t in templates:
        name = t.rdef.name
        if name in seen:
            k = 2
            while f"{base_name(name)}{VARIANT_SEP}{k}" in seen or any(
                    x.rdef.name == f"{base_name(name)}{VARIANT_SEP}{k}" for x in templates):
                k += 1
            name = f"{base_name(name)}{VARIANT_SEP}{k}"
            t = _replace(t, rdef=_replace(t.rdef, name=name))
        seen.add(name)
        out.append(t)
    return out


def exchange_seed_molecules(prep: Prepared) -> list:
    """The exchange's seed molecules for ``bondreact.site_templates``: a list, or one list per exchange template."""
    seeds = prep.recipe.exchange_seed
    if seeds and isinstance(seeds[0], (list, tuple)):
        if len(prep.exchange_of) == len(prep.exchange_templates):
            # by the exchange each template came from: one reaction can be several exchanges with other molecules
            # (ADR-0053's crosslink-pendant, crosslink-crosslink and pendant-pendant metathesis)
            return [[prep.mol[n] for n in seeds[i]] for i in prep.exchange_of]
        from .reaction import base_name
        by = {rdef.name: names for (rdef, _, _), names in zip(prep.recipe.exchanges, seeds)}
        return [[prep.mol[n] for n in by[base_name(t.rdef.name)]] for t in prep.exchange_templates]
    return [prep.mol[n] for n in seeds]


def prepare(recipe: Recipe, charge_method: str = "resp", workdir: str | Path | None = None, log=None,
            confirm=None, allow_analogs: bool = True, cache: str | Path | None = None,
            charge_depth: int = CHARGE_DEPTH, fits: list | None = None) -> Prepared:
    """Type and charge every molecule of the recipe, build the templates and the closed type set.

    ``cache``: a folder of ``<name>.cjson`` files (typed, charged molecules); a molecule found there with
    the same SMILES and charge method is not recomputed.
    ``allow_analogs`` defaults to True here: GAFF2 has no direct torsion parameters for the epoxide ring
    types, so an epoxy cannot be built without analog terms. They are listed in the result and in the
    parameter file, as always."""
    from .. import workflow as wf
    wd = Path(workdir) if workdir else None
    cdir = Path(cache) if cache else None
    say = log or (lambda m: None)
    mol: dict[str, System] = {}
    typing = {}
    for name, smi in recipe.molecules.items():
        f = cdir / f"{name}.cjson" if cdir else None
        if f and f.exists():
            s = read_cjson(f)
            meta = s.meta.get("recipe", {})
            if meta.get("smiles") == smi and meta.get("charge_method") == charge_method:
                mol[name] = s
                typing[name] = meta.get("typing", {})
                say(f"{name}: from {f}")
                continue
        s = from_smiles(smi, name)
        res = wf.parametrize(s, charge_method, allow_analogs=allow_analogs, log=log,
                             workdir=(wd / name) if wd else None, confirm=confirm)
        errors = [i.message for i in res.issues if i.severity == "error"]
        if errors:
            raise RecipeError(f"{name} ({smi}) cannot be parametrised: " + "; ".join(errors[:4]))
        typing[name] = {"analog_terms": list(res.analog_terms), "refit_terms": list(res.refit_terms),
                        "equivalent_terms": list(res.equivalent_terms)}
        s.meta["recipe"] = {"smiles": smi, "charge_method": charge_method, "typing": typing[name]}
        if f:
            cdir.mkdir(parents=True, exist_ok=True)
            write_cjson(s, f)
        mol[name] = s
    from ..ff import torsion_fit as tf
    fits = [tf.fit_from_dict(f) if isinstance(f, dict) else f for f in (fits or [])]
    from ..ff.charges import charge_set_of, fit_charge_check
    for f in fits:                                    # terms fitted to QM scans replace GAFF2's in every molecule
        for name, s in mol.items():
            if f.kind == "dihedral" and f.role != "checked":
                tf.ensure_instances(s, f.label)
            if tf.instances(s, f.label, f.kind):
                tf.apply_fit(s, f)
                say(f"{name}: {f.kind} {f.label} " + ("checked against QM, analog value kept" if f.role == "checked"
                                                     else f"{f.role} with a QM scan (RMSE {f.rmse:.2f} kcal/mol)"))
                chk = fit_charge_check(f.charges, charge_set_of(s.meta.get("charges")), f"{f.kind} {f.label}")
                if chk:
                    say(f"{name}: {chk[0].upper()}: {chk[1]}")
    # one template per reaction, and one more per other type labelling of its site (reaction.template_variants)
    templates = [t for rdef, reactants, product in recipe.steps
                 for t in template_variants(rdef, [mol[n] for n in reactants],
                                            [mol[n] for n in product] if isinstance(product, list) else mol[product],
                                            charge_depth=charge_depth)]
    exchange, exchange_of = [], []
    for i, (rdef, reactants, products) in enumerate(recipe.exchanges):
        vs = template_variants(rdef, [mol[n] for n in reactants], [mol[n] for n in products], charge_depth=charge_depth)
        exchange += vs
        exchange_of += [i] * len(vs)
    exchange = _unique_names(exchange)
    for t in templates + exchange:
        say(t.summary())
    ff = nw.build_ff(list(mol.values()), (wd / "types") if wd else None, fits)
    say(f"type set: {ff.counts()}"
        + (f"; {len(ff.refit_terms)} analog terms with penalty > 50: {', '.join(ff.refit_terms)}" if ff.refit_terms else ""))
    return Prepared(recipe, mol, templates, ff, typing, charge_method, charge_depth, exchange, fits, exchange_of)


def cure(p: Prepared, counts: dict[str, int], density: float, workdir: str | Path, engine: str = "bond/react",
         settings: cl.CureSettings | None = None, pack_seed: int = 1234, log=None,
         bond_react: br.BondReactSettings | None = None) -> tuple[System, cl.CureResult]:
    """Pack the monomers and cure them. Returns (the uncured box, the cure result)."""
    if engine not in ENGINES:
        raise RecipeError(f"engine must be one of {ENGINES}")
    wd = Path(workdir)
    missing = [n for n in p.recipe.monomers if n not in counts]
    if missing:
        raise RecipeError(f"no molecule count for {missing}")
    box = nw.mixture([(p.mol[n], int(counts[n])) for n in p.recipe.monomers], density, p.ff, seed=pack_seed,
                     name=p.recipe.name, workdir=wd / "pack")
    res = cure_box(p, box, wd, engine, settings, log, bond_react)
    res.system.meta["crosslink"]["counts"] = counts
    res.system.meta["crosslink"]["rebuild"] = rebuild_spec(p, counts, density, pack_seed, settings, bond_react)
    return box, res


def network_ff_with(p: Prepared, chains: list[System], workdir: str | Path | None = None) -> nw.NetworkFF:
    """The network's type set with prebuilt, typed chains in it too (a copolymer carrying the reactive groups, ADR-0053):
    the recipe's molecules and the chains parametrised together, so every term of the box is in one set. Also sets it
    as ``p.ff``."""
    p.ff = nw.build_ff([*p.mol.values(), *chains], workdir, p.fits)
    return p.ff


def cure_box(p: Prepared, box: System, workdir: str | Path, engine: str = "bond/react",
             settings: cl.CureSettings | None = None, log=None,
             bond_react: br.BondReactSettings | None = None) -> cl.CureResult:
    """Cure a box already built and typed with ``p.ff`` (packed here, or chains packed and compressed elsewhere)."""
    if engine not in ENGINES:
        raise RecipeError(f"engine must be one of {ENGINES}")
    wd = Path(workdir)
    if engine == "loop":
        res = cl.cure_loop(box, p.templates, p.ff, wd / "cure", settings, log=log)
    else:
        res = br.cure_bond_react(box, p.templates, [p.mol[n] for n in p.recipe.seed], p.ff, wd / "cure", settings,
                                 bond_react, log=log)
    res.system.name = f"{p.recipe.name}-cured"
    removed = _drop_byproducts(res, p.recipe.byproducts)
    res.system.meta["crosslink"] = {"recipe": p.recipe.name, "engine": engine, "conversion": res.conversion,
                                    "reactions": res.reactions, "counts": box.meta.get("mixture", {}).get("counts"),
                                    "citations": sorted({t.rdef.citation for t in p.templates}),
                                    "charge_scheme": f"template (product-model charges on the heavy atoms within "
                                                     f"{p.charge_depth} bonds of the reacting atoms and their "
                                                     "hydrogens, one uniform offset on those atoms)",
                                    "charge_check": res.charge_check, "rebuild": None}
    if removed:
        res.system.meta["crosslink"]["byproducts_removed"] = removed
    return res


SURFACE_EQUIL_STEPS = 100000     # 100 ps of the uncured resin against the surface at P (z only) before the cure


def surface_box(p: Prepared, counts: dict[str, int], density: float, surface: dict, pack_seed: int = 1234,
                workdir: str | Path | None = None, name: str | None = None) -> tuple[System, nw.NetworkFF]:
    """The uncured monomers packed against a non-reacting surface (ADR-0030 ⚑ b): the interface builder's periodic
    sandwich, so the resin touches the slab's top face and its image's bottom face. ``surface``: {"forcefield":
    plugin id (AMBER-IFF), "model": IFF model, "reps": [na, nb, 1], "gap": Å}. Returns the box with the network's
    type set extended by the surface's, and that type set."""
    from ..build.interface import build_interface
    from ..build.packmol import PackSpec
    missing = [n for n in p.recipe.monomers if n not in counts]
    if missing:
        raise RecipeError(f"no molecule count for {missing}")
    slab = _surface_slab(surface)
    r = build_interface(slab, [PackSpec(p.mol[n], int(counts[n])) for n in p.recipe.monomers],
                        density_g_cm3=density, gap=float(surface.get("gap", 2.5)), seed=pack_seed,
                        name=name or f"{p.recipe.name}-on-{slab.name}", workdir=workdir)
    box = r.system
    ff = p.ff.with_surface(slab)
    ff.retype(box)
    box.meta["mixture"] = {"counts": dict(counts), "density_g_cm3": density, "seed": pack_seed}
    box.meta["surface"] = {**ff.surface.record, "spec": dict(surface)}
    return box, ff


def _surface_slab(surface: dict) -> System:
    from ..ff import plugins
    extra = {"oxidation": surface["oxidation"]} if surface.get("oxidation") else {}
    if surface.get("charge_set"):                       # a labelled cellulose charge set (ADR-0046 d)
        extra["charge_set"] = surface["charge_set"]
    return plugins.get(surface.get("forcefield", "amber_iff")).load_model(
        surface["model"], tuple(surface.get("reps", (1, 1, 1))), **extra).system


def surface_ff(p: Prepared, surface: dict) -> nw.NetworkFF:
    """The type set of a network cured against ``surface``: the recipe's, extended by the surface's (as
    ``surface_box`` makes it)."""
    return p.ff.with_surface(_surface_slab(surface))


def surface_cure(p: Prepared, counts: dict[str, int], density: float, workdir: str | Path, surface: dict,
                 settings: cl.CureSettings | None = None, pack_seed: int = 1234, log=None,
                 bond_react: br.BondReactSettings | None = None) -> tuple[System, cl.CureResult]:
    """A network cured in place against a non-reacting surface (ADR-0030 ⚑ b, user 2026-11-30): the uncured resin is
    first equilibrated against the surface at P with z coupled only (``equil_z_npt``), then cured with fix
    bond/react at that volume. Returns (the uncured box, the cure result)."""
    from dataclasses import replace
    wd = Path(workdir)
    box, ff = surface_box(p, counts, density, surface, pack_seed, wd / "pack")
    cs = settings or cl.CureSettings(equil_steps=SURFACE_EQUIL_STEPS)
    cs = replace(cs, equil_z_npt=True)
    res = br.cure_bond_react(box, p.templates, [p.mol[n] for n in p.recipe.seed], ff, wd / "cure", cs, bond_react,
                             log=log)
    res.system.name = f"{p.recipe.name}-on-{box.meta['surface']['name']}"
    removed = _drop_byproducts(res, p.recipe.byproducts)
    spec = rebuild_spec(p, counts, density, pack_seed, cs, bond_react)
    spec["surface"] = dict(surface)
    res.system.meta["surface"] = box.meta["surface"]
    res.system.meta["crosslink"] = {"recipe": p.recipe.name, "engine": "bond/react", "conversion": res.conversion,
                                    "reactions": res.reactions, "counts": counts, "against_surface": True,
                                    "citations": sorted({t.rdef.citation for t in p.templates}),
                                    "charge_check": res.charge_check, "rebuild": spec,
                                    **({"byproducts_removed": removed} if removed else {})}
    return box, res


WELD_SEED_STEP = 1000      # slab B's packing and cure seeds: slab A's + this (two independent cures, ADR-0025)


def slab_cure(p: Prepared, counts: dict[str, int], density: float, workdir: str | Path,
              settings: cl.CureSettings | None = None, pack_seed: int = 1234, lateral: float | None = None,
              aspect: float = 1.0, log=None, bond_react: br.BondReactSettings | None = None,
              name: str = "slab") -> tuple[System, cl.CureResult]:
    """One slab of a weld (ADR-0025): the monomers packed into a slab (periodic in x and y, closed along z) and cured
    with fix bond/react between repulsive z walls, so it has two free surfaces and no cut bond."""
    from dataclasses import replace
    missing = [n for n in p.recipe.monomers if n not in counts]
    if missing:
        raise RecipeError(f"no molecule count for {missing}")
    wd = Path(workdir)
    cs = replace(settings or cl.CureSettings(), walls=True)
    box = nw.slab([(p.mol[n], int(counts[n])) for n in p.recipe.monomers], density, p.ff, seed=pack_seed,
                  lateral=lateral, aspect=aspect, name=name, workdir=wd / "pack")
    res = br.cure_bond_react(box, p.templates, [p.mol[n] for n in p.recipe.seed], p.ff, wd / "cure", cs, bond_react,
                             log=log)
    res.system.name = f"{p.recipe.name}-{name}"
    removed = _drop_byproducts(res, p.recipe.byproducts)
    res.system.meta["mixture"] = box.meta.get("mixture", {})
    res.system.meta["crosslink"] = {"recipe": p.recipe.name, "engine": "bond/react", "conversion": res.conversion,
                                    "reactions": res.reactions, "counts": counts, "walls": True,
                                    "citations": sorted({t.rdef.citation for t in p.templates}),
                                    "charge_check": res.charge_check, **({"byproducts_removed": removed} if removed else {})}
    return box, res


def weld_stack(p: Prepared, counts: dict[str, int], density: float, workdir: str | Path,
               settings: cl.CureSettings | None = None, pack_seed: int = 1234, aspect: float = 1.0,
               gap: float | None = None, log=None, bond_react: br.BondReactSettings | None = None
               ) -> tuple[System, list[cl.CureResult]]:
    """A weld's two-slab stack, built here (ADR-0025): slab A and slab B, each with ``counts`` of the recipe's
    monomers, packed and cured on their own with independent seeds (B's are A's + ``WELD_SEED_STEP``), the same
    in-plane cell, then stacked. The stack's ``meta["crosslink"]["rebuild"]`` rebuilds it for another replica."""
    from dataclasses import replace

    from . import weld
    say = log or (lambda m: None)
    cs = settings or cl.CureSettings()
    wd = Path(workdir)
    slabs, results, lateral = [], [], None
    for k, part in enumerate("ab"):
        say(f"slab {part.upper()}: packing and curing between walls")
        cs_k = replace(cs, seed=int(cs.seed) + k * WELD_SEED_STEP)
        _box, res = slab_cure(p, counts, density, wd / f"slab_{part}", cs_k, pack_seed + k * WELD_SEED_STEP, lateral,
                              aspect, log, bond_react, name=f"slab_{part}")
        lateral = lateral or res.system.meta["mixture"]["slab"]["lateral"]
        slabs.append(res.system)
        results.append(res)
    st = weld.stack(slabs[0], slabs[1], p.ff, gap=gap if gap is not None else weld.GAP, name=f"{p.recipe.name}-weld")
    spec = rebuild_spec(p, counts, density, pack_seed, cs, bond_react)
    spec["weld"] = {"aspect": aspect, "gap": st.meta["weld"]["gap"], "lateral": lateral}
    st.meta["crosslink"] = {"recipe": p.recipe.name, "engine": "bond/react", "walls": True,
                            "conversion": [r.conversion for r in results], "counts": counts,
                            "citations": sorted({t.rdef.citation for t in p.templates}), "rebuild": spec}
    st.meta["weld"]["slabs"][0]["conversion"], st.meta["weld"]["slabs"][1]["conversion"] = (
        results[0].conversion, results[1].conversion)
    say(f"weld stack: {st.n_atoms} atoms, slab conversions {results[0].conversion:.0%} and {results[1].conversion:.0%}")
    return st, results


def rebuild_spec(p: Prepared, counts: dict, density: float, pack_seed: int, settings: cl.CureSettings | None,
                 bond_react: br.BondReactSettings | None) -> dict:
    """Everything needed to build another network like this one (a replica's own network): stored on the
    cured network's metadata, so it travels with the project."""
    return {"recipe": recipe_to_dict(p.recipe), "charge_method": p.charge_method, "charge_depth": p.charge_depth,
            "fits": [asdict(f) for f in p.fits],
            "counts": dict(counts), "density": density, "pack_seed": pack_seed,
            "settings": asdict(settings or cl.CureSettings()), "bond_react": asdict(bond_react or br.BondReactSettings())}


def prebuilt_spec(p: Prepared, meta: dict) -> dict:
    """The rebuild spec of a network cured from a box built outside the recipe (``export_cure_bundle(box=...)``):
    the recipe and charges for its exchange reactions, the cure settings, and the builder that makes another box
    (``builder["name"]``: ``dioxaborolane``), with ``prebuilt`` set."""
    return {"prebuilt": True, "recipe": recipe_to_dict(p.recipe), "charge_method": p.charge_method,
            "charge_depth": p.charge_depth, "fits": [asdict(f) for f in p.fits], "counts": dict(meta.get("counts", {})),
            "density": meta.get("density"), "settings": meta.get("settings", {}), "builder": meta.get("builder")}


def replica_network_inputs(project, spec: dict, k: int, seed: int, folder: Path, protocol_text: str,
                           params_text: str, log=None) -> dict[str, Path]:
    """The inputs of property replica ``k`` (1-based count of extra replicas) that builds its own network:
    its own packing (``pack_seed + k``) and its own ``fix bond/react`` cure (velocity seed ``seed``), then
    the property protocol on that network, all in one LAMMPS input (``in.protocol``), so it runs here or
    as one cluster job. ``params_text``: the protocol's parameter file, which must be the recipe's type set."""
    import re as _re
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    prep = prepare(recipe_from_dict(spec["recipe"]), spec["charge_method"], project.path(".molforge", "cache", "react"),
                   log, cache=project.path("structures", "react_models"),
                   charge_depth=int(spec.get("charge_depth", CHARGE_DEPTH)), fits=spec.get("fits"))
    cs = cl.CureSettings(**{**spec["settings"], "seed": int(seed)})
    brs = br.BondReactSettings(**spec["bond_react"])
    if spec.get("surface"):                            # a network cured against a surface (ADR-0030)
        box, ff = surface_box(prep, spec["counts"], float(spec["density"]), spec["surface"],
                              int(spec["pack_seed"]) + k, folder / "pack")
    else:
        box = nw.mixture([(prep.mol[n], int(spec["counts"][n])) for n in prep.recipe.monomers],
                         float(spec["density"]), prep.ff, seed=int(spec["pack_seed"]) + k, name=prep.recipe.name,
                         workdir=folder / "pack")
        ff = prep.ff
    files, _, notes = br.write_cure_job(box, prep.templates, [prep.mol[n] for n in prep.recipe.seed], ff,
                                        folder / "job", cs, brs, input_name="in.cure")
    def coeffs(text: str) -> list[str]:                 # the header comments name the system; the terms must agree
        return [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]

    if coeffs(files["ff.params"].read_text(encoding="utf-8")) != coeffs(params_text):
        raise RecipeError("the protocol's parameter file is not the recipe's type set (was it edited?); a replica "
                          "cannot build its own network for it. Run the replicas on the same network instead.")
    write_cjson(box, folder / "job" / "box.cjson")
    m = _re.search(r"^(\s*read_data\s+)(\S+)", protocol_text, _re.M)
    inc = _re.search(r"^(\s*include\s+)(\S+)", protocol_text, _re.M)
    if not m or not inc:
        raise RecipeError("the protocol has no read_data or include line to point at the replica's network")
    proto = protocol_text[:m.start(2)] + "out.data" + protocol_text[m.end(2):]
    inc = _re.search(r"^(\s*include\s+)(\S+)", proto, _re.M)
    proto = proto[:inc.start(2)] + "ff.params" + proto[inc.end(2):]
    cure = files.pop("in.cure").read_text(encoding="utf-8")
    text = (f"# MolForge property replica {k + 1}: this replica builds its own network (packing seed "
            f"{int(spec['pack_seed']) + k}, cure seed {seed}) with fix bond/react, then runs the protocol on it.\n"
            + "".join(f"# note: {n}\n" for n in notes) + cure
            + "\n# ---- the property protocol on this network\nclear\n" + proto)
    p = folder / "job" / "in.protocol"
    p.write_text(text, encoding="utf-8", newline="\n")
    files["in.protocol"] = p
    files["box.cjson"] = folder / "job" / "box.cjson"
    return files


# --------------------------------------------------------------------------- the cure as a cluster job
def rdef_to_dict(r: ReactionDef) -> dict:
    return {"name": r.name, "smarts": r.smarts, "initiators": list(r.initiators), "cutoff": r.cutoff,
            "citation": r.citation, "h_moves": [list(m) for m in r.h_moves], "description": r.description,
            "kind": r.kind, "rmin": r.rmin, "constraints": [list(c) for c in r.constraints], "retro": r.retro,
            "region_depth": r.region_depth, "region_extend": [list(e) for e in r.region_extend],
            "contact_any": [[list(c) for c in g] for g in r.contact_any], "refire_guard": r.refire_guard}


def rdef_from_dict(d: dict | str) -> ReactionDef:
    if isinstance(d, str):                            # recipes saved before 3a.1 name a built-in reaction
        return REACTIONS[d]
    depth, extend = int(d.get("region_depth", 0)), tuple(tuple(e) for e in d.get("region_extend", []))
    built_in = REACTIONS.get(d["name"])
    if "region_depth" not in d and built_in is not None and built_in.smarts == d["smarts"]:
        # recipes saved before 2026-12-26 did not store the matching region: the built-in reaction's
        depth, extend = built_in.region_depth, built_in.region_extend
    contact = tuple(tuple(tuple(c) for c in g) for g in d.get("contact_any", []))
    guard = bool(d.get("refire_guard", False))
    if "refire_guard" not in d and built_in is not None and built_in.smarts == d["smarts"]:
        # recipes saved before 2026-12-27 take the built-in reaction's contact conditions and re-fire guard
        contact, guard = built_in.contact_any, built_in.refire_guard
    return ReactionDef(d["name"], d["smarts"], tuple(d["initiators"]), float(d["cutoff"]), d["citation"],
                       tuple(tuple(m) for m in d.get("h_moves", [])), d.get("description", ""),
                       d.get("kind", "cure"), float(d.get("rmin", 0.0)),
                       tuple(tuple(c) for c in d.get("constraints", [])), bool(d.get("retro", False)),
                       depth, extend, contact, guard)


def recipe_to_dict(r: Recipe) -> dict:
    return {"name": r.name, "monomers": r.monomers, "molecules": r.molecules, "seed": r.seed, "notes": r.notes,
            "steps": [[rdef_to_dict(rdef), reactants, product] for rdef, reactants, product in r.steps],
            "exchanges": [[rdef_to_dict(rdef), reactants, products] for rdef, reactants, products in r.exchanges],
            "exchange_seed": r.exchange_seed, "byproducts": r.byproducts}


def recipe_from_dict(d: dict) -> Recipe:
    return Recipe(d["name"], dict(d["monomers"]), dict(d["molecules"]),
                  [(rdef_from_dict(rd), list(reactants), product) for rd, reactants, product in d["steps"]],
                  list(d["seed"]), list(d.get("notes", [])),
                  [(rdef_from_dict(rd), list(reactants), list(products)) for rd, reactants, products in d.get("exchanges", [])],
                  list(d.get("exchange_seed", [])), list(d.get("byproducts", [])))


def from_reactions(defs: list[ReactionDef], a: str, b: str, names: tuple[str, str] = ("a", "b")) -> Recipe:
    """Monomer A + monomer B with reactions written from picked atoms (``custom.reaction_from_picks``):
    the first reaction joins A and B; a second one (if given) is the next reaction at the same atom of A,
    on the first adduct. The monomers are their own model compounds."""
    an, bn = names
    for smi in (a, b):
        if Chem.MolFromSmiles(smi) is None:
            raise RecipeError(f"RDKit could not parse {smi!r}")
    molecules = {an: a, bn: b}
    a1 = adduct_smiles(defs[0], [a, b])
    molecules["adduct1"] = a1
    steps = [(defs[0], [an, bn], "adduct1")]
    seed = [an, bn]
    if len(defs) > 1:
        try:
            a2 = adduct_smiles(defs[1], [a1, b])
        except RecipeError:
            a2 = None
        if a2:
            molecules["adduct2"] = a2
            steps.append((defs[1], ["adduct1", bn], "adduct2"))
            seed = [an, bn, bn]
    return Recipe(f"{bn}+{an}", {bn: b, an: a}, molecules, steps, seed,
                  [f"reactions defined by picked atoms: {', '.join(d.smarts for d in defs)}"])


def topology_notes(box, cs: cl.CureSettings, brs: br.BondReactSettings) -> str:
    """The README section on what the cure writes about its topology over time, with the projected storage
    (ADR-0026 §1)."""
    st = br.bond_dump_storage(box, cs, brs)
    lines = ["Topology over time (for the analysis pipeline's gel point and network modifiers):"]
    if st is None:
        lines.append("- Bond dumps are off for this cure.")
    else:
        lines.append(f"- {br.BOND_DUMP_NAME}: every bond with its vector, every {st['every_ps']:g} ps "
                     f"({st['every_steps']} steps). About {st['mb_per_frame']:.2f} MB per frame for "
                     f"{st['bonds']} bonds; at most {st['frames_max']} frames, {st['mb_max']:.0f} MB, if the cure "
                     "runs to its step limit (less when it reaches the target conversion first).")
    if brs.event_log:
        lines.append(f"- {br.EVENT_LOG_NAME}: bond/react's log of every reaction (LAMMPS 10Dec2025 or later), a few "
                     "kB per hundred reactions. MolForge rebuilds the bonds at every step from it.")
    else:
        lines.append("- No reaction event log: this LAMMPS predates bond/react's file keyword (10Dec2025).")
    lines.append("Copy these files back with the rest of the results.")
    return "\n".join(lines)


def export_cure_bundle(project, p: Prepared, counts: dict[str, int], density: float, profile, res,
                       settings: cl.CureSettings | None = None, pack_seed: int = 1234, charge_method: str = "resp",
                       bond_react: br.BondReactSettings | None = None, log=None, estimate: str | None = None,
                       su: float | None = None, slab: dict | None = None, surface: dict | None = None,
                       box: System | None = None, builder: dict | None = None):
    """Pack the mixture here and export the bond/react cure as a job bundle for the user to run on the
    cluster (``remote/bundle.py``). No connection is made. Returns the ``Bundle``.

    What is needed to read the result back (the uncured box, the recipe, the settings) is saved in the
    project under ``system/cure_jobs/<job id>/``. ``slab`` ({"lateral", "aspect"}): one slab of a weld, packed as a
    slab and cured between walls (ADR-0025). ``surface`` (as ``surface_box`` takes it): packed against the surface and
    cured in place, as ``surface_cure`` does here (ADR-0030; bundles since 2026-12-09). ``box``: a box already built and
    typed with ``p.ff`` (prebuilt chains with their crosslinkers, ADR-0053), cured as it is."""
    from dataclasses import replace

    from ..remote import bundle as rb
    cs = settings or cl.CureSettings()
    stage = project.path(".molforge", "cache", "cure_job")
    ff = p.ff
    if slab is not None and surface is not None:
        raise RecipeError("a weld slab is not cured against a surface")
    given = box is not None
    if given:
        if slab is not None or surface is not None:
            raise RecipeError("a prebuilt box is cured as it is: no slab or surface")
        # the type set from the recipe's molecules and this box, as import_cure rebuilds it: the same numbering
        ff = network_ff_with(p, [box], stage / "types")
        ff.retype(box)
    elif surface is not None:
        cs = replace(cs, equil_z_npt=True)
        box, ff = surface_box(p, counts, density, surface, pack_seed, stage / "pack")
    elif slab is not None:
        cs = replace(cs, walls=True)
        box = nw.slab([(p.mol[n], int(counts[n])) for n in p.recipe.monomers], density, p.ff, seed=pack_seed,
                      lateral=slab.get("lateral"), aspect=float(slab.get("aspect", 1.0)), name=p.recipe.name,
                      workdir=stage / "pack")
    else:
        box = nw.mixture([(p.mol[n], int(counts[n])) for n in p.recipe.monomers], density, p.ff, seed=pack_seed,
                         name=p.recipe.name, workdir=stage / "pack")
    from ..remote.scheduler import env_for
    bond_react = br.with_event_log(bond_react or br.BondReactSettings(), env_for(profile, res).lammps.version)
    files, sites, notes = br.write_cure_job(box, p.templates, [p.mol[n] for n in p.recipe.seed], ff, stage / "job",
                                            cs, bond_react, input_name="in.protocol")
    b = rb.export(project, files, profile, res, "cure", log=log, estimate=estimate, su=su,
                  notes=topology_notes(box, cs, bond_react))
    keep = project.path("system", "cure_jobs", b.job.id)
    keep.mkdir(parents=True, exist_ok=True)
    write_cjson(box, keep / "box.cjson")
    rebuild = None if given else rebuild_spec(p, counts, density, pack_seed, cs, bond_react)   # a prebuilt box: no recipe
    if surface is not None:
        rebuild["surface"] = dict(surface)
    (keep / "recipe.json").write_text(json.dumps({
        "recipe": recipe_to_dict(p.recipe), "counts": counts, "density": density, "charge_method": charge_method,
        "settings": asdict(cs), "notes": notes, "reactions": [st.name for st in sites], "rebuild": rebuild,
        **({"slab": slab, "mixture": box.meta.get("mixture", {})} if slab is not None else {}),
        **({"surface": dict(surface)} if surface is not None else {}),
        **({"prebuilt": True, "builder": builder} if given else {})}, indent=1, default=str),
        encoding="utf-8")
    return b


def import_cure(project, job_id: str, source: str | Path | None = None, log=None) -> tuple[Prepared, cl.CureResult, dict]:
    """Read a cure that ran on a cluster from ``results/<job id>/`` (or copy ``source`` there first).
    Returns (the prepared recipe, the cure result, the bundle import summary). No connection is made."""
    from ..io.lammps_log import parse_log
    from ..remote import bundle as rb
    keep = project.path("system", "cure_jobs", job_id)
    if not (keep / "recipe.json").exists():
        raise RecipeError(f"job {job_id} is not a cure bundle exported from this project")
    meta = json.loads((keep / "recipe.json").read_text(encoding="utf-8"))
    summary = rb.import_results(project, job_id, source, log)
    folder = project.path("results", job_id)
    # the fits the export was prepared with (its rebuild spec); a bundle from before fits were recorded used none
    prep = prepare(recipe_from_dict(meta["recipe"]), meta["charge_method"], project.path(".molforge", "cache", "react"),
                   log, cache=project.path("structures", "react_models"),
                   fits=(meta.get("rebuild") or {}).get("fits") or [])
    box = read_cjson(keep / "box.cjson")
    surface = meta.get("surface")
    if meta.get("prebuilt"):                          # chains built elsewhere (ADR-0053): the set the export made
        ff = network_ff_with(prep, [box], project.path(".molforge", "cache", "react", "types_" + job_id))
    else:
        ff = surface_ff(prep, surface) if surface else prep.ff
    ff.retype(box)                                    # the same type numbers as the data file that ran
    logf = folder / "log.lammps"
    if not logf.exists():
        raise RecipeError(f"{folder} has no log.lammps")
    cs = cl.CureSettings(**meta["settings"])
    res = br.read_cure(box, prep.templates, ff, folder, parse_log(logf), cs, meta.get("reactions"),
                       meta.get("notes"))
    res.system.name = (f"{prep.recipe.name}-on-{box.meta['surface']['name']}" if surface
                       else f"{prep.recipe.name}-cured")
    removed = _drop_byproducts(res, prep.recipe.byproducts)
    res.system.meta["crosslink"] = {"recipe": prep.recipe.name, "engine": "bond/react", "conversion": res.conversion,
                                    "reactions": res.reactions, "counts": meta["counts"], "job": job_id,
                                    "citations": sorted({t.rdef.citation for t in prep.templates}),
                                    "charge_check": res.charge_check}
    if meta.get("prebuilt"):
        # what the exchange and the replica networks need: the recipe (its exchange reactions) and the builder that
        # made the box (ADR-0053: dioxaborolane.build), not packing counts the recipe could rebuild from
        res.system.meta["crosslink"]["rebuild"] = prebuilt_spec(prep, meta)
    elif "rebuild" in meta:
        res.system.meta["crosslink"]["rebuild"] = meta["rebuild"]
    res.network_ff = ff                                # the type set the network was written with (not in the JSON)
    if surface:                                        # cured in place against a surface (ADR-0030)
        res.system.meta["surface"] = box.meta["surface"]
        res.system.meta["crosslink"]["against_surface"] = True
    if "slab" in meta:                                 # one slab of a weld (ADR-0025)
        res.system.meta["crosslink"]["walls"] = True
        res.system.meta["mixture"] = meta.get("mixture", {})
    if removed:
        res.system.meta["crosslink"]["byproducts_removed"] = removed
    return prep, res, summary
