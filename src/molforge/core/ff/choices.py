"""What the GUI offers for each force field (ADR-0022, the GUI step): its label, whether it is installed and how to
install it, its charge methods, the opt-ins it has, and how a structure gets it. Qt-free, so it is tested directly.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from . import charges as ch

TOOLS_SETUP = "Window › Tools Setup…"        # an ``install`` that starts with this is done there


@dataclass
class Choice:
    id: str
    label: str
    installed: bool
    install: str = ""              # "" (nothing to install), "download" (terms shown, then plugin.install), or a hint
    terms: str = ""                # the terms shown before a download
    charges: list[tuple[str, str]] = field(default_factory=list)       # (key, label), the first the default
    non_native: list[tuple[str, str]] = field(default_factory=list)    # charges offered only as a labelled option
    equivalents: bool = False      # the GAFF opt-in for penalty-0 equivalent types
    analogs: str = ""              # label of the opt-in for non-direct terms ("" = none)
    route: str = "smiles"          # "smiles" (types a built molecule), "car" (a typed .car/.mdf), "potential"
    note: str = ""


def choices() -> list[Choice]:
    from .. import tools
    from . import plugins
    out = []
    for vid, lab in (("gaff2", "GAFF2 (gaff2.dat v2.2.30)"), ("gaff", "GAFF (gaff.dat v1.81)")):
        out.append(Choice(vid, lab, tools.amberhome().ok, "" if tools.amberhome().ok else f"{TOOLS_SETUP} (AmberTools: antechamber)",
                          charges=[(k, ch.SHORT_NAMES.get(k, v)) for k, v in ch.METHODS.items()], equivalents=True,
                          analogs="Allow analog parameters (penalty > 0, labelled)"))
    op = plugins.get("oplsaa")
    out.append(Choice("oplsaa", "OPLS-AA (foyer)", tools.foyer().ok,
                      "" if tools.foyer().ok else f"{TOOLS_SETUP} (foyer and OpenMM, about 1.6 GB)",
                      charges=list(op.charge_methods().items()),
                      non_native=[(k, ch.SHORT_NAMES.get(k, v)) for k, v in op.non_native_charge_methods().items()],
                      note="Typed by foyer's SMARTS rules; charges are the OPLS-AA atom-type charges."))
    lp = plugins.get("oplsaa_lpg")
    have = tools.ligpargen().ok
    out.append(Choice("oplsaa_lpg", "OPLS-AA (LigParGen, local)", have,
                      "" if have else ("external https://jorgensenresearch.com/ligpargen/download — LigParGen is never "
                                       "bundled (it carries BOSS, whose licence forbids passing it on): download it "
                                       "free, install it and accept the BOSS licence yourself; MolForge then finds it"),
                      lp.licence, charges=list(lp.charge_methods().items()),
                      non_native=[(k, ch.SHORT_NAMES.get(k, v)) for k, v in lp.non_native_charge_methods().items()],
                      analogs="Allow terms BOSS estimated (labelled)",
                      note="Typed by your own LigParGen install (BOSS) on this computer; nothing is sent anywhere. "
                           "Charges: 1.14*CM1A-LBCC (neutral molecules) or CM1A (ions)."))
    for pid in ("pcff", "pcff_iff", "compass_published"):
        p = plugins.get(pid)
        route = "car" if pid == "compass_published" else "smiles"
        note = {"pcff": "Typed by PCFF's own templates; charges from the .frc file's bond increments.",
                "pcff_iff": "Organic molecules typed by PCFF's templates with IFF's parameters; minerals from IFF's "
                            "model database (Build, INTERFACE FF Model…) with their authors' charges.",
                "compass_published": "No typing rules: open a COMPASS-typed .car/.mdf (Build, Import Typed "
                                     "Structure…)."}[pid]
        out.append(Choice(pid, {"pcff": "PCFF (LAMMPS pcff.frc)", "pcff_iff": "PCFF-IFF (INTERFACE FF 1.5)",
                                "compass_published": "COMPASS (published subset)"}[pid],
                          p.installed(), "" if p.installed() else "download", p.licence,
                          charges=list(p.charge_methods().items()),
                          analogs="Set missing cross terms to zero (labelled)" if pid != "compass_published" else "",
                          route=route, note=note))
    out.append(Choice("potential", "ML / many-body potential", True, charges=[("none", "None (the potential's own)")],
                      route="potential", note="A potential from the library (Force Field, Potential Manager…): one "
                                              "type per element, no topology."))
    return out


def get(cid: str) -> Choice:
    return next(c for c in choices() if c.id == cid)
