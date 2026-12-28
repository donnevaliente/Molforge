"""Reaction definitions, reaction templates, and applying a reaction to a System.

One definition feeds both crosslinking engines (ADR-0019): the scripted loop (``crosslink.py``)
applies it to the ``System`` with ``Reactor``; ``bondreact.py`` turns the same template into
``fix bond/react`` molecule and map files.

Pieces:

* ``ReactionDef``: an explicit-hydrogen reaction SMARTS with atom maps, the pair of map numbers
  that must come within ``cutoff``, hydrogens to relocate, and the citation for the chemistry.
* ``Template``: the reaction applied to **model compounds** (the reactive ends of the monomers).
  Reactant models and the product model are typed with GAFF2 (antechamber) and charged with RESP
  like any molecule, so every type and charge that a reaction writes into a network was computed
  for a real, closed-shell molecule. Nothing is invented.
* ``Reactor``: finds candidate pairs, matches the template's neighbourhood at a pair, and applies
  the reaction: bonds, the hydrogen move, atom types, charges.

Charges (``charge_scheme="template"``): the heavy atoms within ``charge_depth`` bonds of the mapped
atoms, **with all their hydrogens**, get the product model's RESP charges; then one uniform offset on
those same atoms restores the site's total charge, so the system's net charge is conserved exactly. This is what
``fix bond/react ... custom_charges <fragment> rescale_charges yes`` does, so both engines write
identical charges (the manual, fix bond/react: "If only a subset of atomic charges are updated via
the custom_charges keyword, this rescaling is applied to the subset"). Atoms outside that region
never change charge. The offset of every reaction is recorded (``Event.offset``) and reported by
``charge_report``; one larger than ``SHIFT_WARN`` per atom is flagged (accepted by the user on
2026-11-18 with that condition).

``replay`` re-applies the reactions found in a cured network (its new bonds) to the uncured box
with this ``Reactor``. For a ``fix bond/react`` network that gives the offsets LAMMPS applied and
checks its charges atom by atom; with templates of another ``charge_depth`` it re-charges the same
network, which is how the 2-bond region was compared with a 3-bond one (docs/phase3a.md).
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree

from ..model.system import System

REGION_DEPTH = 3      # bonds from the mapped atoms: the neighbourhood that must match, and whose types may change
CHARGE_DEPTH = 2      # bonds from the mapped atoms: atoms that take the product model's charges
# The charge region includes the hydrogens of its heavy atoms, so no CH, CH2, NH or OH group is split between
# the product model's RESP fit and the monomer's (user decision 2026-11-18, docs/phase3a.md section 8).
CHARGE_HYDROGENS = True
SHIFT_WARN = 0.02     # e: a per-atom charge offset larger than this at a reacted site is flagged
OH_BOND = 0.9725      # Å: GAFF2 ho-oh equilibrium bond length (gaff2.dat, 'ho-oh  535.51   0.9725')


@dataclass(frozen=True)
class ReactionDef:
    name: str
    smarts: str                              # explicit-H reaction SMARTS; every changing atom carries a map number
    initiators: tuple[int, int]              # map numbers of the two atoms that must come within the cutoff
    cutoff: float                            # Å
    citation: str
    h_moves: tuple = ()                      # (map number of H, map number of its new parent, bond length Å)
    description: str = ""
    # Phase 3b (bond exchange). ``kind``: "cure" (forms the network) or "exchange" (rearranges it; the number
    # of bonds of each kind is conserved). ``rmin``: the initiators must be farther apart than this (Å), which
    # keeps an exchange from pairing an atom with its own bonded partner. ``constraints``: extra conditions
    # on the site, (map a, map b, rmin Å, rmax Å) distances between mapped atoms; both engines apply them.
    kind: str = "cure"
    rmin: float = 0.0
    constraints: tuple = ()
    # Phase 3b.4 (dissociative exchange): ``kind`` "dissociative" for the reactions of a hold that change how many
    # bonds there are (a Diels-Alder adduct opening and forming); ``retro`` marks the bond-breaking direction, which
    # has its own probability per attempt (ExchangeSettings.prob_retro): forward and retro set the equilibrium.
    retro: bool = False
    # bonds from the mapped atoms that a site must match (0: REGION_DEPTH). Wider for a reaction whose reactants differ
    # only farther out: the dioxaborolane cure's crosslinker carries a second boron five bonds out, which the
    # dioxaborolane each crosslink releases does not
    region_depth: int = 0
    # deeper matching from single mapped atoms: ((map number, bonds), ...). For a reactant whose states differ only far
    # out on one side: the dioxaborolane cure must see whether the crosslinker's other end has reacted (its ring's CH3
    # or the chain's CH2, nine bonds from the reacting boron), which a uniform depth of nine would also impose on the
    # pendant side, out to atoms the model compound does not share with the polymer
    region_extend: tuple = ()
    # contact conditions with alternatives (ADR-0053, 2026-12-27): ((a, b, lo, hi), (c, d, lo, hi), ...) per group; a
    # group holds when any of its distances is within bounds, and every group must hold (with ``constraints``). For a
    # site whose new bonds may form to either of two equivalent-looking atoms (a dioxaborolane ring's two O).
    contact_any: tuple = ()
    # an identity exchange whose new bonds start stretched and whose site can fire again at once (the same two groups,
    # still in contact): the probability per attempt is capped so that a site in contact fires at most once per
    # REFIRE_FACTOR stabilisation windows (exchange.refire_check; ADR-0053, user 2026-12-27)
    refire_guard: bool = False

    def satisfied(self, dist) -> bool:
        """Whether ``constraints`` and ``contact_any`` hold at a site; ``dist(a, b)`` gives the distance (Å) between
        the atoms with map numbers a and b."""
        for a, b, lo, hi in self.constraints:
            if not lo <= dist(a, b) <= hi:
                return False
        return all(any(lo <= dist(a, b) <= hi for a, b, lo, hi in g) for g in self.contact_any)

    def patterns(self) -> list[Chem.Mol]:
        rxn = AllChem.ReactionFromSmarts(self.smarts)
        # copies: the reaction owns its templates, and they die with it
        return [Chem.Mol(rxn.GetReactantTemplate(i)) for i in range(rxn.GetNumReactantTemplates())]

    def edits(self) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
        """(bonds to break, bonds to form) as pairs of map numbers, from reactants vs products."""
        rxn = AllChem.ReactionFromSmarts(self.smarts)

        def bonds(templates) -> set:
            out = set()
            for m in templates:
                for b in m.GetBonds():
                    a, c = b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()
                    if a and c:
                        out.add((min(a, c), max(a, c)))
            return out

        pre = bonds([rxn.GetReactantTemplate(i) for i in range(rxn.GetNumReactantTemplates())])
        post = bonds([rxn.GetProductTemplate(i) for i in range(rxn.GetNumProductTemplates())])
        return sorted(pre - post), sorted(post - pre)

    def orders(self) -> tuple[dict, dict]:
        """Bond orders the SMARTS states explicitly between mapped atoms, (reactants, products): {pair: order}.
        A bond written without a symbol has no stated order. Used to give a formed bond its order (an imine's C=N)
        and to change the order of a kept bond (Diels-Alder)."""
        rxn = AllChem.ReactionFromSmarts(self.smarts)
        sym = {"-": 1.0, "=": 2.0, "#": 3.0, ":": 1.5}

        def get(templates) -> dict:
            out = {}
            for m in templates:
                for b in m.GetBonds():
                    a, c = b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()
                    if a and c and b.GetSmarts() in sym:
                        out[(min(a, c), max(a, c))] = sym[b.GetSmarts()]
            return out
        return (get([rxn.GetReactantTemplate(i) for i in range(rxn.GetNumReactantTemplates())]),
                get([rxn.GetProductTemplate(i) for i in range(rxn.GetNumProductTemplates())]))


# Epoxide ring opening by an amine: the amine N bonds to the CH2 carbon of the epoxide, that carbon's C-O
# bond breaks, and an amine hydrogen ends up on the oxygen (a beta-hydroxy amine). A primary amine reacts
# twice (primary -> secondary -> tertiary), so there are two reactions.
# Sources read for this definition:
# * the bond changes, and the split into a primary-amine and a secondary-amine reaction: LAMMPS's own
#   example examples/PACKAGES/reaction/tiny_epoxy (tag stable_29Aug2024; its templates form N-C, break C-O,
#   then move the H from N to O);
# * cutoff-based crosslinking of an epoxy with an amine in MD: Varshney, Patnaik, Roy & Farmer,
#   "A Molecular Dynamics Study of Epoxy-Based Networks: Cross-Linking Procedure and Prediction of
#   Molecular and Material Properties", Macromolecules 2008, 41, 6837-6842.
_EPOXY_CITE = ("LAMMPS examples/PACKAGES/reaction/tiny_epoxy (stable_29Aug2024); Varshney, Patnaik, Roy & Farmer, "
               "Macromolecules 2008, 41, 6837-6842")
_EPOXY_PRODUCT = ">>[N:1][C:2][C:4][O:3][#1:5]"
EPOXY_AMINE_PRIMARY = ReactionDef(
    "epoxy-amine-1", "[N;X3;H2:1][#1:5].[C;H2;r3:2]1[O;r3:3][C;r3:4]1" + _EPOXY_PRODUCT, (1, 2), 3.5, _EPOXY_CITE,
    ((5, 3, OH_BOND),), "primary amine + epoxide -> secondary amine, beta-hydroxyl")
EPOXY_AMINE_SECONDARY = ReactionDef(
    "epoxy-amine-2", "[N;X3;H1:1][#1:5].[C;H2;r3:2]1[O;r3:3][C;r3:4]1" + _EPOXY_PRODUCT, (1, 2), 3.5, _EPOXY_CITE,
    ((5, 3, OH_BOND),), "secondary amine + epoxide -> tertiary amine, beta-hydroxyl")

# Disulfide metathesis (Phase 3b): two disulfides exchange partners in one step, R1S-SR2 + R3S-SR4 ->
# R1S-SR3 + R2S-SR4. Every atom keeps its GAFF type, so the reaction only rearranges the network.
# Sources read for this definition (2026-11-19):
# * the exchange criterion, "the reaction occurs when any two sulfur atoms from two disulfide pairs come within
#   a cutoff of 4.12 A. Then the reaction can proceed with an assigned probability" (fix bond/react templates,
#   DGEBA + 4-aminophenyl disulfide): Singh, Sundararaghavan & Varshney, "Understanding creep in vitrimers:
#   insights from molecular dynamics simulations", arXiv:2304.05518 (2023), section 2.1; the same 4.12 A
#   cutoff and a temperature-dependent probability in Singh & Sundararaghavan, Chem. Phys. Lett. 760 (2020)
#   137966 (who model the exchange in two steps).
# * MolForge's own choices, not from those papers: one step (as for the epoxy-amine reaction), rmin 2.5 A
#   (beyond the S-S bond: gaff2.dat line 1435, 'ss-ss 237.20 2.0950', so an S atom is never paired with its own
#   partner), and the
#   second new S-S pair must also start within the cutoff (``constraints``), so no new bond is created
#   stretched to twice the cutoff.
_DISULFIDE_CITE = ("Singh, Sundararaghavan & Varshney, arXiv:2304.05518 (2023) (S-S within 4.12 A, then an assigned "
                   "probability); Singh & Sundararaghavan, Chem. Phys. Lett. 760 (2020) 137966")
DISULFIDE_METATHESIS = ReactionDef(
    "disulfide-metathesis", "[S;X2:1]-[S;X2:2].[S;X2:3]-[S;X2:4]>>[S:1]-[S:3].[S:2]-[S:4]", (1, 3), 4.12,
    _DISULFIDE_CITE, (), "R1S-SR2 + R3S-SR4 -> R1S-SR3 + R2S-SR4 (associative, one step)",
    kind="exchange", rmin=2.5, constraints=((2, 4, 0.0, 4.12),))

# Phase 3b.3: exchanges that move a hydrogen. The chemistry (which groups exchange, associative) as reviewed in
# Denissen, Winne & Du Prez, "Vitrimers: permanent organic networks with glass-like fluidity", Chem. Sci. 2016, 7,
# 30-38 (doi:10.1039/c5sc02223a; read 2026-11-20 through Europe PMC, PMC5508697):
# * thiol-disulfide exchange: an associative addition/elimination with free thiols ("free thiols are required for the
#   exchange reaction"; base-catalysed thiol-disulfide networks);
# * transesterification: "catalysed transesterification of ester and free hydroxyl" (Montarnal, Capelot, Tournilhac &
#   Leibler, Science 2011, 334, 965-968, as reviewed).
# Closed-shell, one-step versions (the hydrogen moves in the same step, as for the epoxy-amine reaction); the
# catalyst and any charged intermediate are not modelled. Cutoffs and the 3 A limit on the moving hydrogen are
# MolForge's choices (the thiol S...S cutoff by analogy with disulfide metathesis's 4.12 A; the O...C cutoff by
# analogy with the epoxy-amine N...C 3.5 A). Bond lengths for the moved hydrogen: gaff2.dat line 946
# 'hs-sh 277.51 1.3503', line 937 'ho-oh 535.51 0.9725'.
SH_BOND = 1.3503
_REVIEW = ("Denissen, Winne & Du Prez, Chem. Sci. 2016, 7, 30-38 (review; associative exchange chemistries)")
THIOL_DISULFIDE = ReactionDef(
    "thiol-disulfide", "[S;X2;H1:1][#1:4].[S;X2:2]-[S;X2:3]>>[S:1]-[S:2].[S:3][#1:4]", (1, 2), 4.12,
    _REVIEW + "; thiol S...S cutoff by analogy with Singh, Sundararaghavan & Varshney, arXiv:2304.05518",
    ((4, 3, SH_BOND),), "R'SH + RS-SR'' -> R'S-SR + R''SH (associative, one step, H moves S -> S)",
    kind="exchange", rmin=2.5)
TRANSESTERIFICATION = ReactionDef(
    "transesterification", "[O;X2;H1;!$(O-C=O):1][#1:5].[C;X3:2](=[O;X1:6])[O;X2;H0:3]>>[O:1][C:2]=[O:6].[O:3][#1:5]",
    (1, 2), 3.5, _REVIEW + "; Montarnal, Capelot, Tournilhac & Leibler, Science 2011, 334, 965-968 (as reviewed)",
    ((5, 3, OH_BOND),), "R'OH + RC(=O)OR'' -> RC(=O)OR' + R''OH (associative, one step, H moves O -> O)",
    kind="exchange", rmin=1.6)
# Thiol-epoxy cure (Phase 3b.3; the network of a thiol-disulfide vitrimer). The chemistry: "Base-catalyzed reaction
# between a thiol and an epoxide group ... leads to the formation of a beta-hydroxythio-ether linkage. This reaction is
# efficient, regio-selective, and fast" (Stuparu & Khan, J. Polym. Sci. A: Polym. Chem. 2016, 54, 3057-3070, abstract,
# read 2026-11-23): the thiolate attacks the less substituted (CH2) carbon of the epoxide. Modelled closed-shell in one
# step, as the epoxy-amine reaction: the thiol H moves to the epoxide O; the base catalyst and the thiolate are not
# modelled (their effect is folded into the probability per encounter, as for every 3b.3 mechanism). The S...C cutoff
# (3.5 A) is MolForge's choice by analogy with the epoxy-amine N...C cutoff (LAMMPS tiny_epoxy): no MD value for
# thiol-epoxy was found (search 2026-11-23).
_THIOL_EPOXY_CITE = ("Stuparu & Khan, J. Polym. Sci. A: Polym. Chem. 2016, 54, 3057-3070 (base-catalysed thiol-epoxy, "
                     "beta-hydroxythioether, regioselective); S...C cutoff by analogy with " + _EPOXY_CITE)
THIOL_EPOXY = ReactionDef(
    "thiol-epoxy", "[S;X2;H1:1][#1:5].[C;H2;r3:2]1[O;r3:3][C;r3:4]1>>[S:1][C:2][C:4][O:3][#1:5]", (1, 2), 3.5,
    _THIOL_EPOXY_CITE, ((5, 3, OH_BOND),), "thiol + epoxide -> beta-hydroxy thioether (H moves S -> O)")
# Epoxy-acid cure (Phase 3b.3; the network of a transesterification vitrimer): a carboxylic acid opens the epoxide to
# a beta-hydroxy ester, the network of the epoxy-acid vitrimers of Montarnal, Capelot, Tournilhac & Leibler, Science
# 2011, 334, 965-968 (as reviewed by Denissen, Winne & Du Prez 2016). Modelled closed-shell in one step on the epoxide's
# CH2 (the primary ester; its regio-isomer appears only through exchange), the acid H moving to the epoxide O; the
# catalyst is not modelled. The O...C cutoff (3.5 A) is MolForge's choice by analogy with the epoxy-amine cutoff.
EPOXY_ACID = ReactionDef(
    "epoxy-acid", "[O;X2;H1;$(O-[C;X3]=[O;X1]):1][#1:5].[C;H2;r3:2]1[O;r3:3][C;r3:4]1>>[O:1][C:2][C:4][O:3][#1:5]",
    (1, 2), 3.5, _REVIEW + "; Montarnal, Capelot, Tournilhac & Leibler, Science 2011, 334, 965-968 (as reviewed); "
    "O...C cutoff by analogy with " + _EPOXY_CITE, ((5, 3, OH_BOND),),
    "carboxylic acid + epoxide -> beta-hydroxy ester (H moves O -> O)")

# Transesterification in a beta-hydroxy-ester network, one reaction per neighbour state (user, 2026-11-20; docs/
# phase3b.md section 5): the attacking OH is primary (p) or secondary (s) on its glycerol-type unit, and so is the
# ester's alkoxy O. With the unit state of each reactant model (``recipes.TRANSESTER_UNITS``) that fixes all 16
# templates. Each is TRANSESTERIFICATION with the two positions pinned in the SMARTS.
_POS = {"p": "$(O[CH2])", "s": "$(O[CH1])"}


def transesterification_at(oh_pos: str, ester_pos: str, name: str) -> ReactionDef:
    """TRANSESTERIFICATION with the attacking OH at ``oh_pos`` and the ester's alkoxy O at ``ester_pos`` (p or s)."""
    smarts = (f"[O;X2;H1;!$(O-C=O);{_POS[oh_pos]}:1][#1:5].[C;X3:2](=[O;X1:6])[O;X2;H0;{_POS[ester_pos]}:3]"
              ">>[O:1][C:2]=[O:6].[O:3][#1:5]")
    t = TRANSESTERIFICATION
    return ReactionDef(name, smarts, t.initiators, t.cutoff, t.citation, t.h_moves,
                       f"{t.description}; attacking OH {'primary' if oh_pos == 'p' else 'secondary'}, ester alkoxy O "
                       f"{'primary' if ester_pos == 'p' else 'secondary'}", kind="exchange", rmin=t.rmin)


# Imines (Phase 3b.3): a polyimine network forms by aldehyde-amine condensation and exchanges by transimination (an
# amine attacks an imine) and imine metathesis (two imines swap partners). The chemistry: catalyst-free imine networks
# that are malleable and recyclable, Taynton, Yu, Shoemaker, Jin, Qi & Zhang, Adv. Mater. 2014, 26, 3938-3942
# (doi:10.1002/adma.201400317; abstract read 2026-11-24); imine exchange as an associative chemistry in the review of
# Denissen, Winne & Du Prez 2016. Closed-shell one-step versions; the hemiaminal and aminal intermediates and any acid
# catalysis are not modelled (folded into the probability per encounter). Cutoffs (N...C 3.5 A) are MolForge's choice
# by analogy with the epoxy-amine cutoff; no MD value for imines was looked up. The condensation's water is a separate
# product molecule here; the recipe removes it after the cure ("water removed", docs/phase3b.md 3b.3). Bond lengths for
# the moving hydrogens: gaff2.dat line 937 'ho-oh 535.51 0.9725', line 920 'hn-n8 460.68 1.0192'. Initiators: the amine N
# first and the aldehyde C second, as every cure lists the nucleophile first: a cure's conversion counts the second role
# (network.limiting_sites), so it is the fraction of the aldehydes that reacted, as an epoxy cure's is of the epoxides.
NH_BOND = 1.0192
_IMINE_CITE = ("Taynton, Yu, Shoemaker, Jin, Qi & Zhang, Adv. Mater. 2014, 26, 3938-3942 (catalyst-free polyimine "
               "networks); " + _REVIEW + "; N...C cutoff by analogy with " + _EPOXY_CITE)
IMINE_CONDENSATION = ReactionDef(
    "imine-condensation",
    "[C;X3;H1:1]=[O;X1:2].[N;X3;H2;!$(N-C=O):3]([#1:4])[#1:5]>>[C:1]=[N:3].[O:2]([#1:4])[#1:5]", (3, 1), 3.5,
    _IMINE_CITE, ((4, 2, OH_BOND), (5, 2, OH_BOND)),
    "aldehyde + primary amine -> imine + water (both amine H move to the aldehyde O; the water is a separate molecule)")
TRANSIMINATION = ReactionDef(
    "transimination", "[C;X3:1]=[N;X2:2].[N;X3;H2;!$(N-C=O):3]([#1:4])[#1:5]>>[C:1]=[N:3].[N:2]([#1:4])[#1:5]", (1, 3),
    3.5, _IMINE_CITE, ((4, 2, NH_BOND), (5, 2, NH_BOND)),
    "R-CH=N-R' + R''-NH2 -> R-CH=N-R'' + R'-NH2 (associative, one step, both H move N -> N)", kind="exchange",
    rmin=1.6)
IMINE_METATHESIS = ReactionDef(
    "imine-metathesis", "[C;X3:1]=[N;X2:2].[C;X3:3]=[N;X2:4]>>[C:1]=[N:4].[C:3]=[N:2]", (1, 4), 3.5, _IMINE_CITE, (),
    "R1-CH=N-R2 + R3-CH=N-R4 -> R1-CH=N-R4 + R3-CH=N-R2 (associative, one step)", kind="exchange", rmin=1.6,
    constraints=((3, 2, 0.0, 3.5),))
# Thioesters (Phase 3b.3): a thiol-ene network that carries thioester groups, made with thiol in excess, exchanges by
# thiol-thioester exchange (a free thiol attacks a thioester's carbonyl C; the thioester's S leaves as a thiol). The
# chemistry: thioester-containing thiol-ene photopolymer networks degraded and recycled by thiol-thioester exchange,
# Wang, Goldman, Worrell, McBride, Alim & Bowman, Mater. Horiz. 2018, 5, 1042-1046 (doi:10.1039/C8MH00724A); exchange
# with the thiols left unreacted after a thiol-ene photopolymerisation, under base or nucleophilic catalysis, Worrell et
# al., Nat. Commun. 2018, 9, 2804 (doi:10.1038/s41467-018-05300-7); the radical thiol-ene reaction, Hoyle & Bowman,
# Angew. Chem. Int. Ed. 2010, 49, 1540-1573 (doi:10.1002/anie.200903924). Abstracts read 2026-11-24.
# Modelled closed-shell in one step each:
# * THIOL_ENE: the thiol S bonds to the terminal CH2 of a vinyl group (the anti-Markovnikov thioether of the radical
#   step-growth reaction) and the thiol H moves to the inner CH; the C=C becomes single (a kept bond whose order the
#   reaction changes). The thiyl and carbon radicals, the chain transfer and the photoinitiator are not modelled: their
#   effect is folded into the probability per encounter (and Ea), as for every 3b.3 mechanism. S...C cutoff 3.5 A by
#   analogy with the thiol-epoxy cure.
# * THIOL_THIOESTER: R'SH + RC(=O)SR'' -> RC(=O)SR' + R''SH, the H moving S -> S (so the two S swap types, sh <-> ss);
#   the base or nucleophilic catalyst and the tetrahedral intermediate are not modelled. S...C cutoff 3.5 A, the same
#   analogy. rmin 2.0 A keeps the pair beyond a C-S bond (gaff2.dat line 771 'c -ss 199.66 1.8104').
# Bond lengths for the moving hydrogen: gaff2.dat line 272 'c3-hc 345.25 1.0962', line 946 'hs-sh 277.51 1.3503'.
CH_BOND = 1.0962
_THIOESTER_CITE = ("Wang, Goldman, Worrell, McBride, Alim & Bowman, Mater. Horiz. 2018, 5, 1042-1046; Worrell et al., "
                   "Nat. Commun. 2018, 9, 2804; Hoyle & Bowman, Angew. Chem. Int. Ed. 2010, 49, 1540-1573; S...C cutoff "
                   "by analogy with the thiol-epoxy cure")
THIOL_ENE = ReactionDef(
    "thiol-ene", "[S;X2;H1:1][#1:2].[C;X3;H2:3]=[C;X3;H1:4]>>[S:1]-[C:3]-[C:4]-[#1:2]", (1, 3), 3.5, _THIOESTER_CITE,
    ((2, 4, CH_BOND),), "thiol + terminal alkene -> thioether (anti-Markovnikov; H moves S -> the inner C; C=C to C-C)")
THIOL_THIOESTER = ReactionDef(
    "thiol-thioester",
    "[S;X2;H1:1][#1:5].[C;X3:2](=[O;X1:6])[S;X2;H0:3]>>[S:1]-[C:2]=[O:6].[S:3][#1:5]", (1, 2), 3.5, _THIOESTER_CITE,
    ((5, 3, SH_BOND),), "R'SH + RC(=O)SR'' -> RC(=O)SR' + R''SH (associative, one step, H moves S -> S)",
    kind="exchange", rmin=2.0)
# Urethanes (Phase 3b.3): a polyurethane network forms from an isocyanate and an alcohol and exchanges by
# transcarbamoylation (a free OH attacks a urethane's carbonyl C; the urethane's alkoxy O leaves as an alcohol). The
# chemistry: a thermoset shape-memory polyurethane whose permanent shape is redefined by transcarbamoylation, Fang, Zou,
# Zhao & Xie, Angew. Chem. Int. Ed. 2016 (doi:10.1002/anie.201602847); the associative transcarbamoylation of
# polyhydroxyurethane vitrimers, Fortman, Brutman, Cramer, Hillmyer & Dichtel, J. Am. Chem. Soc. 2015, 137, 14019
# (doi:10.1021/jacs.5b08084). Abstracts read 2026-11-24. Modelled closed-shell in one step each:
# * ISOCYANATE_ALCOHOL: the alcohol O bonds to the isocyanate C, and the O-H hydrogen moves to the N; the N=C becomes
#   single (a kept bond whose order the reaction changes), the C=O stays double.
# * TRANSCARBAMOYLATION: R'OH + RNHC(=O)OR'' -> RNHC(=O)OR' + R''OH, the H moving O -> O; associative only.
# Not modelled: the catalyst, the dissociative route (a urethane back to isocyanate + alcohol), allophanate formation
# (an isocyanate on a urethane N-H) and moisture; their effect is folded into the probability per encounter (and Ea).
# O...C cutoffs (3.5 A) are MolForge's choice by analogy with the epoxy-amine cutoff. Bond lengths for the moving
# hydrogen: gaff2.dat line 929 'hn-ns 473.59 1.0132', line 937 'ho-oh 535.51 0.9725'. Initiators: the alcohol O first and
# the isocyanate C second (a cure's conversion counts the second role: the isocyanate groups reacted).
NS_BOND = 1.0132
_URETHANE_CITE = ("Fang, Zou, Zhao & Xie, Angew. Chem. Int. Ed. 2016, doi:10.1002/anie.201602847; Fortman, Brutman, "
                  "Cramer, Hillmyer & Dichtel, J. Am. Chem. Soc. 2015, 137, 14019; O...C cutoff by analogy with "
                  + _EPOXY_CITE)
ISOCYANATE_ALCOHOL = ReactionDef(
    "isocyanate-alcohol",
    "[O;X2;H1;!$(O-C=O):1][#1:2].[N;X2:3]=[C;X2:4]=[O;X1:5]>>[O:1]-[C:4](=[O:5])-[N:3]-[#1:2]", (1, 4), 3.5,
    _URETHANE_CITE, ((2, 3, NS_BOND),),
    "isocyanate + alcohol -> urethane (H moves O -> N; N=C to N-C)")
TRANSCARBAMOYLATION = ReactionDef(
    "transcarbamoylation",
    "[O;X2;H1;!$(O-C=O):1][#1:5].[C;X3;$(C-[N;X3]):2](=[O;X1:6])[O;X2;H0:3]>>[O:1]-[C:2]=[O:6].[O:3][#1:5]", (1, 2),
    3.5, _URETHANE_CITE, ((5, 3, OH_BOND),),
    "R'OH + RNHC(=O)OR'' -> RNHC(=O)OR' + R''OH (associative, one step, H moves O -> O)", kind="exchange", rmin=1.6)
# Vinylogous urethanes (Phase 3b.3): an acetoacetate condenses with a primary amine to a vinylogous urethane (a
# beta-enamino ester, R-NH-C(CH3)=CH-C(=O)OR') and water; free amines exchange with the vinylogous urethanes by
# transamination. The chemistry: catalyst-free transamination of vinylogous urethanes as a vitrimer exchange, Denissen,
# Rivero, Nicolay, Leibler, Winne & Du Prez, Adv. Funct. Mater. 2015, 25, 2451-2457 (doi:10.1002/adfm.201404553;
# abstract read 2026-11-24); additives control its kinetics, Denissen et al., Nat. Commun. 2017, 8, 14857 (title read).
# Modelled closed-shell in one step each:
# * ACETOACETATE_AMINE: the amine N bonds to the ketone C; the ketone O leaves as water with one H from the N and one
#   from the CH2 between the carbonyls; that CH2-C bond becomes the C=C (a kept bond whose order changes). The water is
#   a separate product molecule, removed after the cure (as the imine's).
# * VU_TRANSAMINATION: R''NH2 + R-NH-C(CH3)=CH-COOR' -> R''-NH-C(CH3)=CH-COOR' + RNH2, one H moving N -> N; the
#   addition-elimination intermediate and any acid or base additive are not modelled (folded into the probability per
#   encounter). The enamine's E/Z geometry is not specified: the conformer search embeds one.
# N...C cutoffs (3.5 A) are MolForge's choice by analogy with the epoxy-amine cutoff. Bond lengths for the moving
# hydrogens: gaff2.dat line 937 'ho-oh 535.51 0.9725', line 920 'hn-n8 460.68 1.0192'. Initiators: the amine N first and
# the ketone C second (a cure's conversion counts the second role: the acetoacetate groups reacted).
_VU_CITE = ("Denissen, Rivero, Nicolay, Leibler, Winne & Du Prez, Adv. Funct. Mater. 2015, 25, 2451-2457 (catalyst-free "
            "vinylogous urethane vitrimers); Denissen et al., Nat. Commun. 2017, 8, 14857; N...C cutoff by analogy with "
            + _EPOXY_CITE)
ACETOACETATE_AMINE = ReactionDef(
    "acetoacetate-amine",
    "[N;X3;H2;!$(N-C=O):1][#1:2].[C;X3;$([CX3](=O)([CH3])[CH2]C(=O)O):3](=[O;X1:4])-[C;X4;H2:5][#1:6]"
    ">>[N:1]-[C:3]=[C:5].[O:4]([#1:2])[#1:6]", (1, 3), 3.5, _VU_CITE, ((2, 4, OH_BOND), (6, 4, OH_BOND)),
    "acetoacetate + primary amine -> vinylogous urethane + water (H from N and from the CH2 go to the ketone O; "
    "C-C to C=C)")
VU_TRANSAMINATION = ReactionDef(
    "vu-transamination",
    "[N;X3;H2;!$(N-C=O):1][#1:4].[C;X3;$(C=[CH1]C(=O)O):2]-[N;X3;H1:3]>>[N:1]-[C:2].[N:3][#1:4]", (1, 2), 3.5,
    _VU_CITE, ((4, 3, NH_BOND),),
    "R''NH2 + R-NH-C(CH3)=CH-COOR' -> R''-NH-C(CH3)=CH-COOR' + RNH2 (associative, one step, H moves N -> N)",
    kind="exchange", rmin=1.6)
# Diels-Alder furan/maleimide (Phase 3b.4, dissociative): a furan (the diene) and a maleimide (the dienophile) add to
# an oxanorbornene adduct, which opens again by the retro-Diels-Alder reaction at higher temperature. The chemistry:
# the thermally reversible furan/maleimide coupling (retro-DA at about 100 C), reviewed by Gandini, Prog. Polym. Sci.
# 2013, 38, 1-29 (doi:10.1016/j.progpolymsci.2012.04.002); a re-mendable network whose furan/maleimide links break above
# 120 C and re-form on cooling, Chen, Dam, Ono, Mal, Shen, Nutt, Sheran & Wudl, Science 2002, 295, 1698-1702
# (doi:10.1126/science.1065879). Abstracts read 2026-11-24. Modelled closed-shell and concerted in one step:
# * DIELS_ALDER (the cure) and DA_FORWARD (the same reaction in a dissociative hold): the furan's two alpha carbons bond
#   to the maleimide's two C=C carbons; the furan's aromatic ring becomes the oxanorbornene's C=C between its beta
#   carbons and single bonds elsewhere, and the maleimide's C=C becomes single (kept bonds whose orders change). The
#   second new bond must also start within the cutoff (a constraint, as for disulfide metathesis). Endo and exo are not
#   distinguished: the adduct's stereochemistry is left open, and the conformer search embeds one.
# * RETRO_DIELS_ALDER: the reverse, the two bonds breaking at once; its initiators are bonded (allowed by fix
#   bond/react: "if the initiator atoms in the pre-reaction template are 1-2 neighbors (i.e. directly bonded) the
#   farthest potential partner is chosen", LAMMPS manual, fix bond/react), so its cutoff (2.0 A) sits above the C-C bond.
# The C...C cutoff of the forward reaction (3.5 A) is MolForge's choice by analogy with the epoxy-amine cutoff. No
# hydrogen moves.
_MALEIMIDE = "$([CH1]1=[CH1]C(=O)NC1=O)"
_SUCCINIMIDE = "$([CH1]1[CH1]C(=O)NC1=O)"
_DA_CITE = ("Gandini, Prog. Polym. Sci. 2013, 38, 1-29; Chen, Dam, Ono, Mal, Shen, Nutt, Sheran & Wudl, Science 2002, "
            "295, 1698-1702; C...C cutoff by analogy with " + _EPOXY_CITE)
_DA_SMARTS = (f"[c:1]1:[c:2]:[c:3]:[c:4]:[o:5]:1.[C;X3;H1;{_MALEIMIDE}:6]=[C;X3;H1;{_MALEIMIDE}:7]"
              ">>[C:1]12-[C:2]=[C:3]-[C:4](-[O:5]-1)-[C:7]-[C:6]-2")
DIELS_ALDER = ReactionDef(
    "diels-alder", _DA_SMARTS, (1, 6), 3.5, _DA_CITE, (),
    "furan + maleimide -> oxanorbornene adduct (two C-C bonds; aromatic furan to C=C; maleimide C=C to C-C)",
    constraints=((4, 7, 0.0, 3.5),))
DA_FORWARD = ReactionDef(
    "da-forward", _DA_SMARTS, (1, 6), 3.5, _DA_CITE, (), DIELS_ALDER.description + " (in a dissociative hold)",
    kind="dissociative", constraints=((4, 7, 0.0, 3.5),))
RETRO_DIELS_ALDER = ReactionDef(
    "retro-diels-alder",
    f"[C;X4:1]12-[C;X3:2]=[C;X3:3]-[C;X4:4](-[O;X2:5]-1)-[C;X4;{_SUCCINIMIDE}:7]-[C;X4;{_SUCCINIMIDE}:6]-2"
    ">>[c:1]1:[c:2]:[c:3]:[c:4]:[o:5]:1.[C:6]=[C:7]", (1, 6), 2.0, _DA_CITE, (),
    "oxanorbornene adduct -> furan + maleimide (the two C-C bonds break; the furan aromatic again)",
    kind="dissociative", retro=True)
# Dioxaborolane metathesis (ADR-0053, Si/B route; user 2026-12-22): Rottger, Domenech, van der Weegen, Breuillac,
# Nicolay & Leibler, Science 356, 62-65 (2017): two dioxaborolanes swap their diols (Fig. 1: B1-D1 + B2-D2 -> B1-D2 +
# B2-D1); PMMA with pendant 2-phenyl dioxaborolanes is crosslinked by 2,2'-(1,4-phenylene)bis(4-methyl-1,3,2-
# dioxaborolane), the free dioxaborolane released by the cure being distilled out (SI p. 12). MolForge's stage 0
# (pathway 1a, docs/adr/0053) found the direct route in two four-centre steps through a B2O2-bridged intermediate; the
# template does the net swap in one step (all four B-O bonds), so the product is the reactant up to labels and every
# count is conserved, as the 3b exchanges. The B...B cutoff 4.3 A: stage 0's reactant complexes put the borons 3.3-4.25
# A apart (B3LYP-D3/def2-SVP IRC ends of 1a, workspace stage 0 results; MolForge's own value, not the paper's).
_DIOXABOROLANE_CITE = ("Rottger, Domenech, van der Weegen, Breuillac, Nicolay & Leibler, Science 356, 62-65 (2017); "
                       "B...B cutoff from MolForge's stage 0 reactant complexes (ADR-0053)")
DIOXABOROLANE_METATHESIS = ReactionDef(
    "dioxaborolane-metathesis",
    "[B;X3:1]1-[O;X2;R:2]-[C;X4;R:3]-[C;X4;R:4]-[O;X2;R:5]-1.[B;X3:6]1-[O;X2;R:7]-[C;X4;R:8]-[C;X4;R:9]-[O;X2;R:10]-1"
    ">>[B:1]1-[O:7]-[C:8]-[C:9]-[O:10]-1.[B:6]1-[O:2]-[C:3]-[C:4]-[O:5]-1", (1, 6), 4.3, _DIOXABOROLANE_CITE, (),
    "R1-B(diol A) + R2-B(diol B) -> R1-B(diol B) + R2-B(diol A) (associative; two four-centre steps done as one)",
    kind="exchange", rmin=2.0,
    # each boron must touch the other ring: one of that ring's O within 3.65 A, the largest B...O(other ring) of stage
    # 0's 1a reactant complexes (2.95-3.65 A; workspace/si_b_stage0 end*_F.xyz). Without it the four new B-O bonds
    # formed up to 5.1 A long, and pairs still in contact swapped back every check (pilots 2026-12-27)
    contact_any=(((1, 7, 0.0, 3.65), (1, 10, 0.0, 3.65)), ((6, 2, 0.0, 3.65), (6, 5, 0.0, 3.65))),
    refire_guard=True)
# The cure: the same swap between a pendant group and a crosslinker end only. Its matching region reaches the
# crosslinker's second boron (five bonds from the mapped atoms), so the released dioxaborolane, which has a phenyl there,
# neither swaps with pendant groups nor takes a crosslink back (the paper distils it out).
DIOXABOROLANE_CURE = replace(DIOXABOROLANE_METATHESIS, name="dioxaborolane-cure", kind="cure", region_depth=5,
                             contact_any=(), refire_guard=False,      # the cure as run (2026-12-25), unchanged
                             region_extend=((6, 9),),
                             description="pendant R-B(polymer diol) + crosslinker Ar-B(propanediol) -> crosslink + the "
                                         "released dioxaborolane (one net diol swap)")
# the crosslinker's second end, once the first has reacted (its own template: the region reaches the other end)
DIOXABOROLANE_CURE_2 = replace(DIOXABOROLANE_CURE, name="dioxaborolane-cure-second",
                               description="the second end of a crosslinker whose first end has reacted")
REACTIONS = {r.name: r for r in (EPOXY_AMINE_PRIMARY, EPOXY_AMINE_SECONDARY, DISULFIDE_METATHESIS, THIOL_DISULFIDE,
                                 TRANSESTERIFICATION, THIOL_EPOXY, EPOXY_ACID, IMINE_CONDENSATION, TRANSIMINATION,
                                 IMINE_METATHESIS, THIOL_ENE, THIOL_THIOESTER, ISOCYANATE_ALCOHOL,
                                 TRANSCARBAMOYLATION, ACETOACETATE_AMINE, VU_TRANSAMINATION, DIELS_ALDER, DA_FORWARD,
                                 RETRO_DIELS_ALDER, DIOXABOROLANE_METATHESIS, DIOXABOROLANE_CURE,
                                 DIOXABOROLANE_CURE_2)}  # for saved recipes


# --------------------------------------------------------------------------- graph helpers
def adjacency(s: System) -> list[set[int]]:
    nb: list[set[int]] = [set() for _ in range(s.n_atoms)]
    for i, j in s.topology["bonds"]["atoms"]:
        nb[int(i)].add(int(j))
        nb[int(j)].add(int(i))
    return nb


def site_region(nb: list[set[int]], rdef: ReactionDef, maps: dict[int, int], depth: int) -> dict[int, int]:
    """The matching region of a site: ``within`` ``depth`` bonds of its mapped atoms (``maps``: map number -> atom),
    plus ``rdef.region_extend``'s deeper reach from single mapped atoms; {atom: bonds from the nearest start}."""
    out = within(nb, maps.values(), max(depth, rdef.region_depth))
    for m, d in rdef.region_extend:
        for a, k in within(nb, [maps[m]], d).items():
            out[a] = min(k, out.get(a, k))
    return out


def within(nb: list[set[int]], starts, depth: int) -> dict[int, int]:
    """``{atom: bonds from the nearest start atom}`` for every atom within ``depth`` bonds."""
    dist = {int(a): 0 for a in starts}
    frontier = list(dist)
    for d in range(1, depth + 1):
        nxt = []
        for a in frontier:
            for b in nb[a]:
                if b not in dist:
                    dist[b] = d
                    nxt.append(b)
        frontier = nxt
    return dist


def graph_mol(s: System, atoms=None) -> tuple[Chem.Mol, list[int]]:
    """An RDKit molecule of the bond graph (all atoms, or the listed ones), not sanitised beyond what
    substructure queries need. Returns (mol, the System index of each RDKit atom)."""
    idx = list(range(s.n_atoms)) if atoms is None else [int(a) for a in atoms]
    pos = {a: k for k, a in enumerate(idx)}
    rw = Chem.RWMol()
    for a in idx:
        at = Chem.Atom(int(s.atoms["element"][a]))
        at.SetNoImplicit(True)
        rw.AddAtom(at)
    bt = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE, 3.0: Chem.BondType.TRIPLE, 1.5: Chem.BondType.AROMATIC}
    b = s.topology["bonds"]
    for (i, j), o in zip(b["atoms"], b["order"]):
        if int(i) in pos and int(j) in pos:
            rw.AddBond(pos[int(i)], pos[int(j)], bt.get(float(o), Chem.BondType.SINGLE))
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    return mol, idx


def concat(parts: list[System], name: str = "site", gap: float = 6.0) -> System:
    """Several typed, charged molecules as one System, set side by side. Its type tables are provisional: every caller
    re-types the result from one parametrisation of all the molecules together (``network.type_set``,
    ``NetworkFF.retype``) or uses only the GAFF type labels and charges (templates). Per-molecule parmchk2 runs can
    give one label different analog values, so the label check of ``replicate_molecule`` is not applied here."""
    out = System(name)
    shift = 0.0
    for k, p in enumerate(parts):
        xyz = p.positions - p.positions.mean(axis=0)
        span = float(np.ptp(xyz[:, 0])) if p.n_atoms else 0.0
        out.replicate_molecule(p, [xyz + np.array([shift + span / 2, 0.0, 0.0])], check_types=False)
        shift += span + gap
    out.meta.update({k: v for k, v in parts[0].meta.items() if k in ("styles", "styles_source", "forcefield", "units")})
    return out


# --------------------------------------------------------------------------- templates
class TemplateError(ValueError):
    pass


@dataclass
class Template:
    rdef: ReactionDef
    pre: System                          # the reactant models as one System (GAFF2 types, RESP charges)
    post_types: list[str]                # GAFF type of each pre atom after the reaction
    post_q: np.ndarray                   # RESP charge of each pre atom in the product model
    maps: dict[int, int]                 # map number -> pre atom index
    region: dict[int, int]               # pre atom index -> bonds from the nearest mapped atom (<= REGION_DEPTH)
    charge_region: list[int]             # pre atom indices that take product charges
    models: dict = field(default_factory=dict)       # names / SMILES of the model compounds, for provenance

    @property
    def pre_types(self) -> list[str]:
        return [str(t) for t in self.pre.atoms["gaff_type"]]

    @property
    def changed(self) -> list[int]:
        """Pre atoms whose GAFF type changes."""
        return [i for i in self.region if self.pre_types[i] != self.post_types[i]]

    def summary(self) -> str:
        ch = ", ".join(f"{self.pre_types[i]}->{self.post_types[i]}" for i in sorted(self.changed))
        dq = float(self.post_q[self.charge_region].sum() - self.pre.atoms["charge"][self.charge_region].sum())
        return (f"{self.rdef.name}: {len(self.region)} atoms in the matching region, {len(self.charge_region)} take "
                f"product charges (their sum changes by {dq:+.4f} e before the offset); type changes: {ch or 'none'}")


def match_reactants(rdef: ReactionDef, models: list[System]) -> dict[int, int]:
    """Map numbers -> atom index in the concatenated models, one pattern per model, first match."""
    maps: dict[int, int] = {}
    off = 0
    pats = rdef.patterns()
    if len(pats) != len(models):
        raise TemplateError(f"{rdef.name} has {len(pats)} reactants, {len(models)} model compounds were given")
    for pat, m in zip(pats, models):
        mol, _ = graph_mol(m)
        hit = mol.GetSubstructMatch(pat)
        if not hit:
            raise TemplateError(f"{rdef.name}: the model compound {m.name} has no site matching "
                                f"{Chem.MolToSmarts(pat)}")
        for qa, a in zip(pat.GetAtoms(), hit):
            if qa.GetAtomMapNum():
                maps[qa.GetAtomMapNum()] = off + a
        off += m.n_atoms
    return maps


def reactant_matches(rdef: ReactionDef, models: list[System], limit: int = 2000):
    """Every way of placing the reaction on the models (map numbers -> atom index in the concatenated models), the
    first match first; at most ``limit``. A monomer with two different sites (a thioester diene's two vinyl ends) has
    several, and only one may give a given product model."""
    import itertools
    pats = rdef.patterns()
    if len(pats) != len(models):
        raise TemplateError(f"{rdef.name} has {len(pats)} reactants, {len(models)} model compounds were given")
    per, offs, off = [], [], 0
    for pat, m in zip(pats, models):
        mol, _ = graph_mol(m)
        hits = mol.GetSubstructMatches(pat, maxMatches=limit)
        if not hits:
            raise TemplateError(f"{rdef.name}: the model compound {m.name} has no site matching "
                                f"{Chem.MolToSmarts(pat)}")
        per.append([{qa.GetAtomMapNum(): off + a for qa, a in zip(pat.GetAtoms(), h) if qa.GetAtomMapNum()}
                    for h in hits])
        offs.append(off)
        off += m.n_atoms
    for k, combo in enumerate(itertools.product(*per)):
        if k >= limit:
            return
        maps: dict[int, int] = {}
        for d in combo:
            maps.update(d)
        yield maps


def apply_edits(s: System, rdef: ReactionDef, at: dict[int, int]) -> None:
    """Break and form the reaction's bonds between the atoms ``at[map number]`` (graph only). A formed bond, and a
    kept bond whose order the SMARTS changes, get the order the product side states (1 when it states none)."""
    breaks, forms = rdef.edits()
    pre_o, post_o = rdef.orders()
    b = s.topology["bonds"]
    kill = np.zeros(len(b["atoms"]), bool)
    for m1, m2 in breaks:
        pair = {at[m1], at[m2]}
        hit = [k for k, (i, j) in enumerate(b["atoms"]) if {int(i), int(j)} == pair]
        if not hit:
            raise TemplateError(f"{rdef.name}: atoms {sorted(pair)} are not bonded, cannot break that bond")
        kill[hit] = True
    for col in b:
        b[col] = b[col][~kill]
    for key, o in post_o.items():                 # a kept bond whose order changes (stated on both sides)
        if key in pre_o and pre_o[key] != o and key not in forms:
            pair = {at[key[0]], at[key[1]]}
            for k, (i, j) in enumerate(b["atoms"]):
                if {int(i), int(j)} == pair:
                    b["order"][k] = o
    s.add_bonds([(at[m1], at[m2]) for m1, m2 in forms], order=[post_o.get((m1, m2), 1.0) for m1, m2 in forms])


def build_template(rdef: ReactionDef, reactant_models: list[System], product_model: System | list[System],
                   region_depth: int = REGION_DEPTH, charge_depth: int = CHARGE_DEPTH,
                   charge_hydrogens: bool = CHARGE_HYDROGENS, placement: dict[int, int] | None = None) -> Template:
    """Combine typed, charged model compounds into a template. ``product_model`` is the adduct as its own
    molecule (typed and charged separately); its atoms are matched to the reactants' atoms by graph. An
    exchange has two products: pass both, as a list (they are matched together). ``placement``: the site to use
    (map number -> atom in the concatenated reactants); default the first that gives the product model."""
    products = list(product_model) if isinstance(product_model, (list, tuple)) else [product_model]
    region_depth = max(region_depth, rdef.region_depth)
    for m in [*reactant_models, *products]:
        if "gaff_type" not in m.atoms or "charge" not in m.atoms:
            raise TemplateError(f"model compound {m.name} must be typed (GAFF) and charged first")
    pre = concat(reactant_models, f"{rdef.name}-pre")
    if len(products) > 1:
        product_model = concat(products, f"{rdef.name}-products")         # keeps gaff_type and charge
        product_model.meta["smiles"] = ".".join(p.meta.get("smiles", "") for p in products)
        product_model.name = " + ".join(p.name for p in products)
    else:
        product_model = products[0]
    if charge_depth > region_depth:
        raise TemplateError(f"charge_depth ({charge_depth}) cannot exceed the matching region ({region_depth} bonds)")
    pm, _ = graph_mol(product_model)
    hit = ()
    for maps in ([placement] if placement is not None else reactant_matches(rdef, reactant_models)):
        # the site whose product is the product model
        graph = pre.copy()
        apply_edits(graph, rdef, maps)
        gm, _ = graph_mol(graph)
        if gm.GetNumAtoms() != pm.GetNumAtoms():
            raise TemplateError(f"{rdef.name}: the product model {product_model.name} has {pm.GetNumAtoms()} atoms, "
                                f"the reaction of the reactant models gives {gm.GetNumAtoms()}")
        hit = pm.GetSubstructMatch(gm)
        if hit:
            break
    if not hit:
        raise TemplateError(f"{rdef.name}: the product model {product_model.name} is not the product of this "
                            "reaction on the reactant models")
    post_types = [str(product_model.atoms["gaff_type"][h]) for h in hit]
    post_q = np.array([float(product_model.atoms["charge"][h]) for h in hit])
    nb = adjacency(pre)
    region = site_region(nb, rdef, maps, region_depth)
    # the product's bonds decide who is near whom for charges (the new N-C bond joins the two halves)
    gnb = adjacency(graph)
    charge = within(gnb, maps.values(), charge_depth)
    if charge_hydrogens:            # complete every group: the hydrogens of the heavy atoms at the edge too
        el = pre.atoms["element"]
        charge.update({h: charge[a] + 1 for a in list(charge) if el[a] != 1 for h in gnb[a] if el[h] == 1
                       and h not in charge})
    outside = [a for a in charge if a not in region]
    if outside:
        raise TemplateError(f"{rdef.name}: the charge region reaches {len(outside)} atoms beyond the matching region "
                            f"({region_depth} bonds); use region_depth >= {charge_depth + 1} with hydrogens included")
    charge_region = sorted(charge)
    return Template(rdef, pre, post_types, post_q, maps, region, charge_region,
                    {"reactants": [m.name for m in reactant_models], "product": product_model.name,
                     "smiles": [m.meta.get("smiles", "") for m in [*reactant_models, product_model]]})


def event_delta(t: Template) -> dict:
    """What one event of the template changes in the network's counts: {"types": {GAFF type: change}, "bonds":
    {"a-b" type pair, sorted: change}}. Zero for an associative exchange that swaps like for like; for Diels-Alder
    the adduct's types and bonds appear, the furan's and maleimide's disappear. Counted over the template, which holds
    every bond of an atom that changes type unless that atom sits at the edge of the matching region (then a
    TemplateError: the delta would miss bonds outside)."""
    from collections import Counter
    edge = [i for i in t.changed if t.region.get(i, 0) >= max(t.region.values())]
    if edge:
        raise TemplateError(f"{t.rdef.name}: an atom that changes type sits at the edge of the matching region; its "
                            "event delta is not known from the template")
    # only the matching region: what fix bond/react retypes and rebonds. The model compounds' atoms beyond it may be
    # labelled differently in the reactant and product models (GAFF2's cc/cd along an unreacted ring) and are not
    # touched by the reaction
    region = set(t.region)
    pre, post = t.pre_types, t.post_types
    types = Counter(post[i] for i in region)
    types.subtract(Counter(pre[i] for i in region))
    g = t.pre.copy()
    apply_edits(g, t.rdef, t.maps)

    def labels(s, tp):
        return Counter("-".join(sorted((tp[int(i)], tp[int(j)]))) for i, j in s.topology["bonds"]["atoms"]
                       if int(i) in region and int(j) in region)
    bonds = labels(g, post)
    bonds.subtract(labels(t.pre, pre))
    return {"types": {k: v for k, v in types.items() if v}, "bonds": {k: v for k, v in bonds.items() if v}}


def balance(measured: dict, deltas: dict[str, dict], events: dict[str, int] | None = None) -> dict:
    """Whether ``measured`` (the change of type and bond counts over a hold, as ``event_delta`` gives per event) is
    what the reactions can make. With ``events`` (count per reaction name): exactly the sum of events times deltas.
    Without: a whole number of net events along each independent direction (a forward and its retro are one
    direction), which is all a data file can tell. An associative exchange has no direction: nothing may change."""
    keys = sorted({("types", k) for d in [measured, *deltas.values()] for k in d.get("types", {})}
                  | {("bonds", k) for d in [measured, *deltas.values()] for k in d.get("bonds", {})})

    def vec(d):
        return np.array([float(d.get(a, {}).get(b, 0)) for a, b in keys])
    m = vec(measured)
    seen = {f"{a}:{b}": int(x) for (a, b), x in zip(keys, m) if x}
    if events is not None:
        exp = sum((events.get(n, 0) * vec(d) for n, d in deltas.items()), np.zeros(len(keys)))
        ok = bool(np.array_equal(m, exp))
        return {"balanced": ok, "measured": seen, "basis": "event counts", "events": dict(events),
                "unexplained": {f"{a}:{b}": float(x - y) for (a, b), x, y in zip(keys, m, exp) if x != y}}
    dirs = []
    for d in deltas.values():
        v = vec(d)
        if not v.any():
            continue
        if not any(np.array_equal(v, u) or np.array_equal(v, -u) for u in dirs):
            dirs.append(v)
    if not dirs:
        ok = not m.any()
        return {"balanced": ok, "measured": seen, "basis": "associative: no count may change", "net_events": [],
                "unexplained": {f"{a}:{b}": float(x) for (a, b), x in zip(keys, m) if x}}
    A = np.stack(dirs, axis=1)
    k, *_ = np.linalg.lstsq(A, m, rcond=None)
    kr = np.round(k)
    ok = bool(np.allclose(A @ kr, m) and np.allclose(k, kr, atol=1e-6))
    return {"balanced": ok, "measured": seen, "basis": "whole net events along each direction", "net_events": [int(x) for x in kr],
            "unexplained": {f"{a}:{b}": float(x - y) for (a, b), x, y in zip(keys, m, A @ kr) if abs(x - y) > 1e-9}}


VARIANT_SEP = "~"            # "diels-alder~2": the second type labelling of the same reaction


def template_signature(t: Template) -> tuple:
    """What a template's site looks like to ``fix bond/react``, which matches by type: the mapped atoms' types in map
    order, then every region atom's (depth, type)."""
    return (tuple(t.pre_types[t.maps[m]] for m in sorted(t.maps)),
            tuple(sorted((d, t.pre_types[i]) for i, d in t.region.items())))


def template_variants(rdef: ReactionDef, reactant_models: list[System], product_model, limit: int = 8,
                      **kw) -> list[Template]:
    """The template, and one more for each other type labelling of the same site in the model compounds. GAFF2 labels
    conjugated atoms cc/cd (ce/cf, ...) along each ring or chain independently: of a trifuran's three identical rings,
    antechamber typed one with cd alpha carbons and two with cc. ``fix bond/react`` matches types exactly, so one
    template reacts only the rings labelled as its own; each labelling needs its own template. Variants are named
    ``<name>~2``, ``~3``; each has the same product model. At most ``limit``."""
    from dataclasses import replace
    first = build_template(rdef, reactant_models, product_model, **kw)
    out, seen = [first], {template_signature(first)}
    for maps in reactant_matches(rdef, reactant_models):
        if len(out) >= limit:
            break
        try:
            t = build_template(replace(rdef, name=f"{rdef.name}{VARIANT_SEP}{len(out) + 1}"), reactant_models,
                               product_model, placement=maps, **kw)
        except TemplateError:
            continue                                     # this placement does not give the product model
        sig = template_signature(t)
        if sig in seen:
            continue
        seen.add(sig)
        t.models["variant_of"] = rdef.name
        out.append(t)
    return out


def base_name(name: str) -> str:
    """The reaction a template variant belongs to ("diels-alder~2" -> "diels-alder")."""
    return name.split(VARIANT_SEP)[0]


# --------------------------------------------------------------------------- applying to a system
@dataclass
class Event:
    reaction: str
    atoms: dict[int, int]                # map number -> system atom index
    distance: float
    iteration: int = 0
    offset: float = 0.0                  # e per atom, added to the product charges to keep the site's total
    charged: tuple = ()                  # system atoms whose charges the reaction set


class Reactor:
    """Applies templates to a System in place. Positions are used with the minimum-image convention
    when the System has an orthogonal cell."""

    def __init__(self, system: System, templates: list[Template], charge_scheme: str = "template"):
        if charge_scheme not in ("template", "keep"):
            raise ValueError("charge_scheme must be 'template' or 'keep'")
        self.s, self.templates, self.scheme = system, templates, charge_scheme
        self.nb = adjacency(system)
        self.events: list[Event] = []
        self._q = {id(t): self._query(t) for t in templates}

    # ---- matching
    @staticmethod
    def _query(t: Template):
        nb = adjacency(t.pre)
        region = t.region
        qnb = {a: sorted(b for b in nb[a] if b in region) for a in region}
        # atoms whose whole neighbourhood is inside the region must have the same degree in the system
        full = {a for a in region if all(b in region for b in nb[a])}
        return qnb, full, {a: len(nb[a]) for a in region}

    def _box(self) -> np.ndarray | None:
        c = self.s.cell
        if c is None:
            return None
        b = c.lammps_bounds()
        return np.array([b["xhi"] - b["xlo"], b["yhi"] - b["ylo"], b["zhi"] - b["zlo"]])

    def _delta(self, a: int, b: int) -> np.ndarray:
        d = self.s.positions[b] - self.s.positions[a]
        L = self._box()
        return d if L is None else d - L * np.round(d / L)

    def candidates(self, t: Template, cutoff: float | None = None,
                   rmin: float | None = None) -> list[tuple[float, int, int]]:
        """(distance, i, j) for initiator-type atom pairs within the cutoff, nearest first. ``i`` and ``j``
        play the roles of the first and second initiator. Pairs already bonded or in one small ring are kept
        out by the template match, not here. ``rmin`` overrides the reaction's lower bound (NCMC's weighted
        proposal passes 0 and weighs the distance itself)."""
        s = self.s
        r = t.rdef.cutoff if cutoff is None else cutoff
        m1, m2 = t.rdef.initiators
        t1, t2 = t.pre_types[t.maps[m1]], t.pre_types[t.maps[m2]]
        gt = s.atoms["gaff_type"]
        ia = np.flatnonzero(gt == t1)
        ib = np.flatnonzero(gt == t2)
        if not len(ia) or not len(ib):
            return []
        L = self._box()
        pos = s.positions if L is None else s.positions - L * np.floor(s.positions / L)
        if L is not None:
            pos = np.where(pos >= L, pos - L, pos)
        ta = cKDTree(pos[ia], boxsize=L)
        tb = cKDTree(pos[ib], boxsize=L)
        out = []
        rmin = t.rdef.rmin if rmin is None else rmin
        for a, hits in enumerate(ta.query_ball_tree(tb, r)):
            for h in hits:
                i, j = int(ia[a]), int(ib[h])
                if i != j:
                    d = float(np.linalg.norm(self._delta(i, j)))
                    if d > rmin:
                        out.append((d, i, j))
        return sorted(out)

    def satisfies(self, t: Template, mapping: dict[int, int]) -> bool:
        """The reaction's distance constraints between mapped atoms (``ReactionDef.constraints``) at a site."""
        return t.rdef.satisfied(
            lambda a, b: float(np.linalg.norm(self._delta(mapping[t.maps[a]], mapping[t.maps[b]]))))

    def match(self, t: Template, i: int, j: int, strict_types: bool = False) -> dict[int, int] | None:
        """Template (pre) atom -> system atom for the site with initiators ``i`` and ``j``, or None.

        The mapped atoms must have the template's GAFF types (that is what tells a primary from a
        secondary amine, or a closed from an opened epoxide). The rest of the region must match by element
        and connectivity. ``strict_types=True`` also requires every region atom's type to match, which is
        what ``fix bond/react`` requires of its pre-reaction template."""
        s, nb = self.s, self.nb
        qnb, full, qdeg = self._q[id(t)]
        el_q, el_s = t.pre.atoms["element"], s.atoms["element"]
        gq, gs = t.pre_types, s.atoms["gaff_type"]
        mapped = set(t.maps.values())
        m1, m2 = t.rdef.initiators
        start = {t.maps[m1]: int(i), t.maps[m2]: int(j)}

        def ok(q: int, x: int) -> bool:
            if el_q[q] != el_s[x]:
                return False
            if (q in mapped or strict_types) and gq[q] != str(gs[x]):
                return False
            return len(nb[x]) == qdeg[q] if q in full else len(nb[x]) >= len(qnb[q])

        if not all(ok(q, x) for q, x in start.items()):
            return None
        order = []                                  # region atoms in BFS order from the anchors
        seen = set(start)
        frontier = list(start)
        while frontier:
            nxt = []
            for q in frontier:
                for v in qnb[q]:
                    if v not in seen:
                        seen.add(v)
                        order.append((v, q))
                        nxt.append(v)
            frontier = nxt
        if len(seen) != len(qnb):
            raise TemplateError(f"{t.rdef.name}: the template region is not connected to the initiators")
        hmap = {m: t.maps[m] for m, _, _ in t.rdef.h_moves}

        def extend(k: int, cur: dict[int, int], used: set[int]) -> dict[int, int] | None:
            if k == len(order):
                return dict(cur)
            v, parent = order[k]
            options = [y for y in nb[cur[parent]] if y not in used and ok(v, y)]
            if v in hmap.values() and len(options) > 1:
                # several equivalent hydrogens: take the one nearest its new parent, when that is mapped already
                for hm, pm, _ in t.rdef.h_moves:
                    if t.maps[hm] == v and t.maps[pm] in cur:
                        options.sort(key=lambda y: float(np.linalg.norm(self._delta(cur[t.maps[pm]], y))))
            for y in options:
                # every already-mapped template neighbour of v must be bonded to y in the system too
                if any(w in cur and cur[w] not in nb[y] for w in qnb[v]):
                    continue
                cur[v] = y
                used.add(y)
                got = extend(k + 1, cur, used)
                if got is not None:
                    return got
                del cur[v]
                used.discard(y)
            return None

        if start[t.maps[m1]] == start[t.maps[m2]]:
            return None
        return extend(0, dict(start), set(start.values()))

    def first_site(self, t: Template, strict_types: bool = False,
                   max_pairs: int | None = None) -> tuple[int, int, dict[int, int]] | None:
        """A site for the template found by topology alone (distance ignored), two different molecules
        first. For building templates, the network site check and tests; a cure uses ``candidates``.
        ``max_pairs``: try at most this many initiator pairs (a random sample, fixed seed), for large networks."""
        s = self.s
        m1, m2 = t.rdef.initiators
        gt = s.atoms["gaff_type"].astype(str)
        mol = s.molecule_ids()
        pairs = [(int(i), int(j)) for i in np.flatnonzero(gt == t.pre_types[t.maps[m1]])
                 for j in np.flatnonzero(gt == t.pre_types[t.maps[m2]])]
        if max_pairs is not None and len(pairs) > max_pairs:
            rng = np.random.default_rng(7)
            pairs = [pairs[k] for k in rng.choice(len(pairs), max_pairs, replace=False)]
        pairs.sort(key=lambda p: mol[p[0]] == mol[p[1]])
        for i, j in pairs:
            mapping = self.match(t, i, j, strict_types)
            if mapping is not None:
                return i, j, mapping
        return None

    # ---- reacting
    def react(self, t: Template, mapping: dict[int, int], iteration: int = 0) -> Event:
        s = self.s
        at = {m: mapping[q] for m, q in t.maps.items()}
        m1, m2 = t.rdef.initiators
        dist = float(np.linalg.norm(self._delta(at[m1], at[m2])))
        breaks, forms = t.rdef.edits()
        apply_edits(s, t.rdef, at)
        for a, b in breaks:
            self.nb[at[a]].discard(at[b])
            self.nb[at[b]].discard(at[a])
        for a, b in forms:
            self.nb[at[a]].add(at[b])
            self.nb[at[b]].add(at[a])
        for hm, pm, length in t.rdef.h_moves:          # put the hydrogen at bonding distance from its new parent
            h, p = at[hm], at[pm]
            d = self._delta(p, h)
            n = float(np.linalg.norm(d))
            away = np.zeros(3)
            for other in self.nb[p]:
                if other != h:
                    u = self._delta(other, p)
                    away += u / max(float(np.linalg.norm(u)), 1e-9)
            direction = d / max(n, 1e-9) + 0.5 * away      # towards where it was, leaning away from the parent's bonds
            direction /= max(float(np.linalg.norm(direction)), 1e-9)
            s.positions[h] = s.positions[p] + length * direction
        gt = s.atoms["gaff_type"]
        for q in t.changed:
            gt[mapping[q]] = t.post_types[q]
        offset, sites = 0.0, []
        if self.scheme == "template":
            sites = [mapping[q] for q in t.charge_region]
            before = float(s.atoms["charge"][sites].sum())
            s.atoms["charge"][sites] = t.post_q[t.charge_region]
            offset = (before - float(s.atoms["charge"][sites].sum())) / len(sites)
            s.atoms["charge"][sites] += offset
        ev = Event(t.rdef.name, at, dist, iteration, offset, tuple(sites))
        self.events.append(ev)
        return ev


# --------------------------------------------------------------------------- charge bookkeeping of a cure
def charge_report(box: System, net: System, events: list[Event]) -> dict:
    """The charge offsets of a cure and a check that they stayed inside the reacted regions.

    ``max_shift``: the largest per-atom offset (e) of any reaction; ``warn`` when it exceeds ``SHIFT_WARN``.
    ``changed_outside``: atoms whose charge differs between ``box`` and ``net`` although no reaction's charge
    region contains them (must be 0)."""
    offs = np.array([abs(e.offset) for e in events]) if events else np.zeros(0)
    inside = set()
    for e in events:
        inside.update(e.charged)
    changed = np.flatnonzero(np.abs(np.asarray(net.atoms["charge"], float) - np.asarray(box.atoms["charge"], float)) > 1e-6)
    outside = [int(i) for i in changed if int(i) not in inside]
    per = {}
    for e in events:
        per[e.reaction] = max(per.get(e.reaction, 0.0), abs(e.offset))
    mx = float(offs.max()) if len(offs) else 0.0
    return {"sites": len(events), "max_shift": round(mx, 6), "mean_shift": round(float(offs.mean()), 6) if len(offs) else 0.0,
            "max_shift_per_reaction": {k: round(v, 6) for k, v in per.items()},
            "atoms_recharged": len(inside), "changed_outside": len(outside), "warn": mx > SHIFT_WARN,
            "threshold": SHIFT_WARN}


def shift_notes(rep: dict) -> list[str]:
    out = []
    if rep.get("warn"):
        out.append(f"largest charge offset at a reacted site is {rep['max_shift']:.4f} e per atom, above "
                   f"{rep['threshold']} e: the product model's charges differ a lot from the site's; check the model "
                   "compounds")
    if rep.get("changed_outside"):
        out.append(f"{rep['changed_outside']} atoms outside every reacted charge region changed charge")
    return out


def _bondset(s: System) -> set[tuple[int, int]]:
    return {(min(int(i), int(j)), max(int(i), int(j))) for i, j in s.topology["bonds"]["atoms"]}


@dataclass
class Replay:
    system: System                       # the box with the reactions re-applied: types and charges of the network
    events: list[Event]
    reversed_sites: set[int]             # first-initiator atoms whose reactions were re-applied in reverse order
    max_dev: float | None                # largest |charge difference| from the reference charges, if given
    notes: list[str] = field(default_factory=list)


def _pre_map_bonds(t: Template) -> list[tuple[int, int]]:
    """The reactant SMARTS's bonds between mapped atoms, as map-number pairs."""
    rxn = AllChem.ReactionFromSmarts(t.rdef.smarts)
    out = []
    for k in range(rxn.GetNumReactantTemplates()):
        for b in rxn.GetReactantTemplate(k).GetBonds():
            a, c = b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()
            if a and c:
                out.append((a, c))
    return out


def replay(box: System, net: System, templates: list[Template], reference=None,
           reversed_sites: set[int] | None = None) -> Replay:
    """Re-apply to ``box`` the reactions whose bonds ``net`` has (``net`` = ``box`` cured: same atoms).

    The new initiator bonds (for example amine N to epoxide C) are found by comparing the bonds; the hydrogen
    each reaction moved is read off ``net``. Reactions at one first initiator atom (the two reactions of a
    primary amine) are applied in index order, or reversed for the atoms in ``reversed_sites``. With
    ``reference`` (the network's charges), both orders are tried and each site keeps the one that reproduces
    the reference: the order a cure actually used is not stored in its output."""
    b0, b1 = _bondset(box), _bondset(net)
    formed = b1 - b0
    gt = box.atoms["gaff_type"].astype(str)
    el = box.atoms["element"]
    nb0 = adjacency(box)
    # how a formed bond leads to a site: (type of the first initiator, type of its new partner, type of the second
    # initiator, hops) with hops 0 when the initiators bond each other (amine N to epoxide C), 1 when the second
    # initiator is the new partner's neighbour before the reaction (a metathesis: B1 takes the O of B6's ring)
    routes = set()
    for t in templates:
        m1, m2 = t.rdef.initiators
        pre_b = {frozenset((t.maps[x], t.maps[y])) for x, y in _pre_map_bonds(t)}
        for x, y in t.rdef.edits()[1]:
            for p, q in ((x, y), (y, x)):
                if p != m1:
                    continue
                if q == m2:
                    routes.add((t.pre_types[t.maps[m1]], t.pre_types[t.maps[m2]], t.pre_types[t.maps[m2]], 0))
                elif frozenset((t.maps[q], t.maps[m2])) in pre_b:
                    routes.add((t.pre_types[t.maps[m1]], t.pre_types[t.maps[q]], t.pre_types[t.maps[m2]], 1))
    arms: dict[int, list[int]] = {}
    for a, b in formed:
        for i, k in ((a, b), (b, a)):
            for t1, tk, t2, hops in routes:
                if gt[i] != t1 or gt[k] != tk:
                    continue
                js = [k] if hops == 0 else [j for j in nb0[k] if gt[j] == t2 and j != i]
                for j in js:
                    if j not in arms.setdefault(i, []):
                        arms[i].append(j)
    for i in arms:
        arms[i].sort()
    nb1 = adjacency(net)
    # each moved hydrogen's parent before the reaction (map numbers), from the bonds the reaction breaks: the first
    # initiator for most reactions, another atom for some (the CH2 of an acetoacetate condensation)
    origin = {}
    for t in templates:
        brk = t.rdef.edits()[0]
        origin[t.rdef.name] = {hm: next((x for pair in brk if hm in pair for x in pair if x != hm), None)
                               for hm, _, _ in t.rdef.h_moves}

    def fix_hydrogens(t: Template, m: dict[int, int]) -> None:
        """Map each of the template's moving hydrogens to the hydrogen the network actually moved: bonded to its old
        parent in the box, to its new parent in the network (equivalent hydrogens are matched by graph only)."""
        used = set()
        for hm, pm, _ in t.rdef.h_moves:
            x = origin[t.rdef.name].get(hm)
            if x is None:
                continue
            P, Q = m[t.maps[x]], m[t.maps[pm]]
            cand = [h for h in sorted(nb0[P]) if el[h] == 1 and h not in nb1[P] and h in nb1[Q] and h not in used]
            if not cand:
                continue
            want, q = cand[0], t.maps[hm]
            used.add(want)
            other = next((k for k, v in m.items() if v == want), None)
            if other is not None and other != q:
                m[other], m[q] = m[q], want

    def run(rev: set[int]):
        w = box.copy()
        r = Reactor(w, templates, "template")
        done, failed, pairs = [], [], set()
        for i in sorted(arms):
            for j in (arms[i][::-1] if i in rev else arms[i]):
                if frozenset((i, j)) in pairs:          # a site found from both of its initiators: once
                    continue
                for t in templates:
                    m = r.match(t, i, j)
                    if m is None:
                        continue
                    fix_hydrogens(t, m)
                    done.append((i, r.react(t, m)))
                    pairs.add(frozenset((i, j)))
                    break
                else:
                    failed.append((i, j))
        failed = [f for f in failed if frozenset(f) not in pairs]           # a site may match only from one end
        seen_f: set = set()
        failed = [f for f in failed if not (frozenset(f) in seen_f or seen_f.add(frozenset(f)))]
        return w, done, failed

    def region(done, i):
        return sorted({a for k, e in done if k == i for a in e.charged})

    w, done, failed = run(set(reversed_sites or ()))
    chosen = set(reversed_sites or ())
    if reference is not None:
        ref = np.asarray(reference, float)
        w2, done2, failed2 = run(set(arms))
        q, q2 = w.atoms["charge"], w2.atoms["charge"]
        chosen, keep = set(), []
        for i in sorted(arms):
            a1, a2 = region(done, i), region(done2, i)
            d1 = float(np.abs(q[a1] - ref[a1]).max()) if a1 else np.inf
            d2 = float(np.abs(q2[a2] - ref[a2]).max()) if a2 else np.inf
            if len(arms[i]) > 1 and d2 < d1:
                chosen.add(i)
                q[a2] = q2[a2]
                keep += [x for x in done2 if x[0] == i]
            else:
                keep += [x for x in done if x[0] == i]
        done = keep
        failed = [f for f in failed if f[0] not in chosen] + [f for f in failed2 if f[0] in chosen]
    notes = []
    if failed:
        notes.append(f"{len(failed)} reacted sites did not match a template when re-applied: {failed[:5]}")
    owners: dict[int, set] = {}
    for i, e in done:
        for a in e.charged:
            owners.setdefault(a, set()).add(i)
    shared = sum(1 for v in owners.values() if len(v) > 1)
    if shared:
        notes.append(f"{shared} atoms lie in the charge regions of reactions at different first-initiator atoms; "
                     "their re-applied charges depend on the order of those reactions")
    events = [e for _, e in done]
    dev = None if reference is None else float(np.abs(w.atoms["charge"] - np.asarray(reference, float)).max())
    return Replay(w, events, chosen, dev, notes)
