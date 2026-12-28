"""Build page additions for Phase 3a: the polymer-chain card and the crosslinked-network sheet."""
from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QGroupBox,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from molforge.core.build import copolymer as cp
from molforge.core.build import polymer as pm
from molforge.core.react import recipes

from ..widgets.common import button, card, label, set_status

REPEAT_UNITS = [
    ("Poly(ethylene oxide)", "[*:1]OCC[*:2]"), ("Polyethylene", "[*:1]CC[*:2]"), ("Polypropylene", "[*:1]CC([*:2])C"),
    ("Polystyrene", "[*:1]CC([*:2])c1ccccc1"), ("Poly(methyl methacrylate)", "[*:1]CC(C)(C(=O)OC)[*:2]"),
]


class PolymerCard(QWidget):
    """Repeat unit -> chain. The chain becomes the current molecule; Force Field then types it from a
    three-unit oligomer, and Pack Box packs copies of it."""
    built = Signal(object)            # the chain's System

    def __init__(self, tasks=None, state=None):
        super().__init__()
        self.tasks, self.state = tasks, state
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        c, v = card("Polymer chain")
        f = QFormLayout()
        self.preset = QComboBox()
        self.preset.addItem("Repeat units…")
        for n, s in REPEAT_UNITS:
            self.preset.addItem(n, s)
        self.preset.setAccessibleName("Repeat unit library")
        # its longest name made the card 506 px wide, wider than the inspector's 500: a sideways scrollbar (2026-11-27)
        self.preset.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.preset.setMinimumContentsLength(12)
        self.preset.currentIndexChanged.connect(self._preset)
        self.repeat = QLineEdit()
        self.repeat.setPlaceholderText("[*:1]OCC[*:2]")
        self.repeat.setToolTip("Repeat unit SMILES. [*:1] marks the head, [*:2] the tail; units join head to tail.")
        self.repeat.setAccessibleName("Repeat unit SMILES")
        self.units = QSpinBox()
        self.units.setRange(1, 500)
        self.units.setValue(20)
        self.units.setSuffix(" units")
        self.tacticity = QComboBox()
        self.tacticity.addItems(["none", "isotactic", "syndiotactic", "atactic"])
        self.tacticity.setAccessibleName("Tacticity")
        self.head = QLineEdit("[*][H]")
        self.tail = QLineEdit("[*][H]")
        for w, n in ((self.head, "Head end cap"), (self.tail, "Tail end cap")):
            w.setToolTip("End cap SMILES with one [*], for example [*][H], [*]C or [*]O[H].")
            w.setAccessibleName(n)
        f.addRow("Library", self.preset)
        f.addRow("Repeat unit", self.repeat)
        f.addRow("Length", self.units)
        f.addRow("Tacticity", self.tacticity)
        f.addRow("Head cap", self.head)
        f.addRow("Tail cap", self.tail)
        v.addLayout(f)
        self.btn = button("Build Chain", tooltip="Builds one chain with 3D coordinates")
        self.btn.clicked.connect(self.build)
        v.addWidget(self.btn)
        self.status = label("", "caption")
        self.status.setWordWrap(True)
        v.addWidget(self.status)
        lay.addWidget(c)

    def _preset(self, i):
        if i > 0:
            self.repeat.setText(self.preset.itemData(i))

    def spec(self) -> pm.PolymerSpec:
        name = self.preset.currentText().lower().replace(" ", "_") if self.preset.currentIndex() > 0 else "polymer"
        name = "".join(ch for ch in name if ch.isalnum() or ch == "_")
        return pm.PolymerSpec(self.repeat.text().strip(), self.units.value(), self.head.text().strip() or "[*][H]",
                              self.tail.text().strip() or "[*][H]", self.tacticity.currentText(), name=name or "polymer")

    def build(self):
        if not self.repeat.text().strip():
            set_status(self.status, "error", "Enter a repeat unit, for example [*:1]OCC[*:2].")
            return
        spec = self.spec()
        proj = self.state.project if self.state is not None else None

        def done(chain):
            self.btn.setEnabled(True)
            if t._cancel or (self.state is not None and self.state.project is not proj):
                set_status(self.status, "info", "The chain was not kept: the build was cancelled or the project changed.")
                return
            s = chain.system
            s.meta["smiles"] = s.meta["polymer"]["smiles"]
            set_status(self.status, "ok", f"{chain.spec.n} units, {s.n_atoms} atoms. Assign the force field next: types "
                                          "and charges come from a three-unit oligomer.")
            self.built.emit(s)

        def failed(m):                  # bad SMILES, no stereocentre for the tacticity, embedding failed
            self.btn.setEnabled(True)
            set_status(self.status, "error", m.splitlines()[0].split(": ", 1)[-1])

        # in the background: 50 units of polystyrene take about a minute, and until 2026-12-26 the window stood still
        self.btn.setEnabled(False)
        set_status(self.status, "info", f"Building {spec.n} units…"
                   + (" The time grows steeply with the length: a chain of some 700 atoms takes about a minute."
                      if spec.n > 30 else ""))
        t = self.tasks.start(lambda report, cancelled: pm.build_chain(spec), f"Chain of {spec.n} units",
                             on_done=done, on_error=failed)


class NetworkDialog(QDialog):
    """Amine hardener + epoxy resin -> cured network. Collects the settings; the Build view runs the task."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Crosslinked Network")
        self.setMinimumWidth(520)
        v = QVBoxLayout(self)
        v.addWidget(label("Crosslinked network", "title"))
        intro = label("MolForge types and charges both monomers and their reaction products, packs the mixture, and "
                      "forms the crosslinks during a short simulation. A recipe with exchange reactions (S–S bonds, imines) "
                      "makes a network whose bonds can exchange (vitrimer).", "secondary")
        intro.setWordWrap(True)
        v.addWidget(intro)
        f = QFormLayout()
        self.kind = QComboBox()
        self.kind.addItem("Epoxy resin + amine hardener (built in)", "epoxy-amine")
        self.kind.addItem("Epoxy + amine with an S–S bond: disulfide exchange", "epoxy-disulfide")
        self.kind.addItem("Epoxy + thiol with an S–S bond: thiol–disulfide exchange", "epoxy-thiol")
        self.kind.addItem("Aldehyde + amine: imine exchange (water removed)", "aldehyde-imine")
        self.kind.addItem("Thiol + ene with a thioester: thiol–thioester exchange", "thiol-ene")
        self.kind.addItem("Isocyanate + alcohol: transcarbamoylation (urethane exchange)", "isocyanate-urethane")
        self.kind.addItem("Acetoacetate + amine: vinylogous urethane exchange (water removed)", "acetoacetate-vu")
        self.kind.addItem("Furan + maleimide: Diels–Alder (dissociative)", "furan-maleimide")
        self.kind.addItem("Defined by picking the reacting atoms", "picked")
        self.kind.setAccessibleName("Reaction")
        self.kind.setToolTip("Picked: click the reacting atoms of the two molecules in a 3D view; MolForge writes the "
                             "reaction from them. Types and charges still come from the real adducts.")
        self.pick_btn = QPushButton("Pick Atoms…")
        self.pick_btn.setToolTip("Show both molecules and click the atoms that react")
        self.pick_btn.clicked.connect(lambda _=False: self.pick_atoms())
        self.picked_defs: list = []
        self.picked_note = label("", "caption")
        self.picked_note.setWordWrap(True)
        f.addRow("Reaction", self.kind)
        self.epoxy = QLineEdit("C1OC1COCCOCC1CO1")
        self.amine = QLineEdit("NCCCCCCN")
        self.epoxy_model = QLineEdit("COCC1CO1")
        self.amine_model = QLineEdit("CCCCN")
        for w, n, tip in ((self.epoxy, "Epoxy SMILES", "The epoxy monomer."),
                          (self.amine, "Amine SMILES", "The amine hardener."),
                          (self.epoxy_model, "Epoxy model compound",
                           "Optional. A small molecule with the same epoxide end; it makes the charge calculation "
                           "cheaper. Leave empty to use the monomer itself."),
                          (self.amine_model, "Amine model compound",
                           "Optional. A small molecule with the same amine end. Leave empty to use the monomer itself.")):
            w.setAccessibleName(n)
            w.setToolTip(tip)
        self.n_epoxy = QSpinBox()
        self.n_amine = QSpinBox()
        for w, val in ((self.n_epoxy, 40), (self.n_amine, 20)):
            w.setRange(1, 100000)
            w.setValue(val)
            w.setSuffix(" molecules")
        self.density = QDoubleSpinBox()
        self.density.setRange(0.3, 2.0)
        self.density.setSingleStep(0.05)
        self.density.setValue(1.0)
        self.density.setSuffix(" g/cm³")
        self.target = QDoubleSpinBox()
        self.target.setRange(0.05, 1.0)
        self.target.setSingleStep(0.05)
        self.target.setValue(0.90)
        self.target.setToolTip("Stop when this fraction of the epoxide groups has reacted.")
        self.max_ps = QSpinBox()
        self.max_ps.setRange(1, 100000)
        self.max_ps.setValue(200)
        self.max_ps.setSuffix(" ps")
        self.form = QComboBox()
        self.form.addItem("Bulk network (one periodic box)", "bulk")
        self.form.addItem("Weld stack: two slabs, each cured between walls (for the weld protocol)", "weld")
        self.form.setAccessibleName("Form")
        self.form.setToolTip("Weld stack (ADR-0025): two slabs of the counts below, each packed and cured on its own "
                             "between repulsive walls, so no bond is cut, then stacked in a periodic box with two "
                             "interfaces. The Welding protocol runs on it.")
        self.engine = QComboBox()
        self.engine.addItem("LAMMPS fix bond/react (one run)", "bond/react")
        self.engine.addItem("Scripted loop (MolForge between runs)", "loop")
        self.engine.setAccessibleName("Crosslinking engine")
        self.where = QComboBox()
        self.where.addItem("Here, on this computer", "here")
        from molforge.core.remote.profile import list_profiles
        for p in list_profiles():
            self.where.addItem(f"Cluster {p.alias}, as a job bundle you submit", p.alias)
        self.where.setAccessibleName("Where to run the cure")
        self.where.setToolTip("A job bundle holds every input of the cure and a README with the commands to upload, "
                              "submit and copy back. MolForge makes no connection. Bundles use fix bond/react.")
        self.partition = QLineEdit()
        self.partition.setPlaceholderText("scheduler default")
        self.partition.setAccessibleName("Partition")
        self.gpus = QSpinBox()
        self.gpus.setRange(0, 16)
        self.gpus.setAccessibleName("GPUs")
        self.walltime = QSpinBox()
        self.walltime.setRange(5, 100000)
        self.walltime.setValue(60)
        self.walltime.setSuffix(" min")
        self.walltime.setAccessibleName("Wall time")
        self.account = QLineEdit()
        self.account.setPlaceholderText("required: the allocation to charge")
        self.account.setAccessibleName("Account")
        self.account.setToolTip("The allocation the cure bundle's job script names (#SBATCH --account). Every bundle "
                                "names its account; the README shows it with the projected SUs.")
        self.charges = QComboBox()
        self.charges.addItem("RESP HF/6-31G* (default)", "resp")
        self.charges.addItem("Gasteiger (preview only)", "gasteiger")
        self.charges.setAccessibleName("Charge method")
        f.addRow("Epoxy", self.epoxy)
        f.addRow("Amine", self.amine)
        f.addRow("", self.pick_btn)
        f.addRow("", self.picked_note)
        f.addRow("Epoxy model", self.epoxy_model)
        f.addRow("Amine model", self.amine_model)
        f.addRow("Epoxy count", self.n_epoxy)
        f.addRow("Amine count", self.n_amine)
        f.addRow("Packing density", self.density)
        f.addRow("Target conversion", self.target)
        f.addRow("Longest cure", self.max_ps)
        f.addRow("Form", self.form)
        f.addRow("Engine", self.engine)
        f.addRow("Charges", self.charges)
        f.addRow("Run the cure", self.where)
        f.addRow("Partition", self.partition)
        f.addRow("GPUs", self.gpus)
        f.addRow("Wall time", self.walltime)
        f.addRow("Account", self.account)
        self._form = f
        v.addLayout(f)
        self.kind.currentIndexChanged.connect(self._kind_changed)
        self._kind_changed()
        self.where.currentIndexChanged.connect(self._where_changed)
        self.form.currentIndexChanged.connect(self._where_changed)
        self._where_changed()
        self.msg = label("", "caption")
        self.msg.setWordWrap(True)
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.go = bb.addButton("Build Network", QDialogButtonBox.ButtonRole.AcceptRole)
        self.go.setProperty("variant", "prominent")
        bb.accepted.connect(self._accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.recipe = None

    # per kind: the hardener's name, and its default SMILES and model (swapped in while the field holds another
    # kind's default, so a typed-in hardener is never replaced)
    HARDENER = {"epoxy-amine": ("Amine", "NCCCCCCN", "CCCCN"),
                "epoxy-disulfide": ("Amine", recipes.AFD, ""),
                "epoxy-thiol": ("Thiol", recipes.DITHIOL_SS, ""),
                "aldehyde-imine": ("Amine", recipes.TREN, ""),
                "thiol-ene": ("Thiol", recipes.TRITHIOL, ""),
                "isocyanate-urethane": ("Alcohol", recipes.TRIOL, ""),
                "acetoacetate-vu": ("Amine", recipes.TRIAMINE, ""),
                "furan-maleimide": ("Furan", recipes.TRIFURAN, ""),
                "picked": ("First molecule", None, None)}
    # the other monomer, the same way: its name and default SMILES (an epoxy for every kind but the imine)
    RESIN = {"aldehyde-imine": ("Aldehyde", recipes.TPA), "thiol-ene": ("Ene", recipes.THIOESTER_DIENE),
             "isocyanate-urethane": ("Isocyanate", recipes.HDI),
             "acetoacetate-vu": ("Acetoacetate", recipes.HD_BISACETOACETATE),
             "furan-maleimide": ("Maleimide", recipes.BISMALEIMIDE), "picked": ("Second molecule", None)}
    EPOXY_DEFAULT = "C1OC1COCCOCC1CO1"
    NO_MODELS = ("picked", "aldehyde-imine", "thiol-ene", "isocyanate-urethane", "acetoacetate-vu",
                 "furan-maleimide")                                               # no model-compound fields
    GROUP = {"aldehyde-imine": "aldehyde", "thiol-ene": "C=C", "isocyanate-urethane": "isocyanate",
             "acetoacetate-vu": "acetoacetate", "furan-maleimide": "maleimide"}  # what a cure's conversion counts

    def _kind_changed(self, *_):
        kind = self.kind.currentData()
        picked = kind == "picked"
        name, smi, model = self.HARDENER[kind]
        defaults = {h[1] for h in self.HARDENER.values() if h[1]}
        if smi and self.amine.text().strip() in defaults:
            self.amine.setText(smi)
            self.amine_model.setText(model)
        rname, rsmi = self.RESIN.get(kind, ("Epoxy", self.EPOXY_DEFAULT))
        if rsmi and self.epoxy.text().strip() in {self.EPOXY_DEFAULT} | {r[1] for r in self.RESIN.values() if r[1]}:
            self.epoxy.setText(rsmi)
        f = self._form
        f.labelForField(self.epoxy).setText(rname)
        f.labelForField(self.amine).setText(name)
        f.labelForField(self.n_epoxy).setText(f"{rname} count")
        f.labelForField(self.n_amine).setText(f"{name} count")
        f.labelForField(self.amine_model).setText(f"{name} model")
        f.labelForField(self.epoxy_model).setText(f"{rname} model")
        self.amine.setAccessibleName(f"{name} SMILES")
        self.epoxy.setAccessibleName(f"{rname} SMILES")
        self.target.setToolTip(f"Stop when this fraction of the {self.GROUP.get(kind, 'epoxide')} groups has reacted.")
        for w in (self.epoxy_model, self.amine_model):
            f.setRowVisible(w, kind not in self.NO_MODELS)
        f.setRowVisible(self.pick_btn, picked)
        f.setRowVisible(self.picked_note, picked)

    def pick_atoms(self, accept_with: dict | None = None):
        """Open the 3D pick dialog. ``accept_with``: the picks as a dict (scripted use and tests)."""
        from .builder_input import PickReactionDialog
        d = PickReactionDialog(self.amine.text().strip(), self.epoxy.text().strip(), self)
        if accept_with is not None:
            for role in ("a", "b", "break", "h", "h_to"):
                if accept_with.get(role) is None:
                    d.skip_step()
                else:
                    d.pick(accept_with[role] + (d.a.n_atoms if role in ("b", "h_to") or
                                                (role == "break" and accept_with.get("break_on", "b") == "b") else 0))
            ok = bool(d.defs)
        else:
            ok = d.exec() == PickReactionDialog.DialogCode.Accepted
        if ok and d.defs:
            self.picked_defs = d.defs
            self.picked_note.setText(f"{len(d.defs)} reaction(s): " + "; ".join(x.smarts for x in d.defs))
        return d

    def _where_changed(self, *_):
        weld = self.form.currentData() == "weld"
        if weld:                                   # the first stack is cured here; replicas can go to a cluster
            self.where.setCurrentIndex(self.where.findData("here"))
        self.where.setEnabled(not weld)
        remote = self.where.currentData() != "here"
        for w in (self.partition, self.gpus, self.walltime, self.account):
            self._form.setRowVisible(w, remote)
        if remote or weld:
            self.engine.setCurrentIndex(self.engine.findData("bond/react"))
        self.engine.setEnabled(not (remote or weld))   # the loop needs MolForge between runs; walls need bond/react
        f = self._form
        f.labelForField(self.n_epoxy).setText(f.labelForField(self.n_epoxy).text().replace(" per slab", "")
                                              + (" per slab" if weld else ""))
        f.labelForField(self.n_amine).setText(f.labelForField(self.n_amine).text().replace(" per slab", "")
                                              + (" per slab" if weld else ""))

    def _accept(self):
        if self.where.currentData() != "here" and not self.account.text().strip():
            set_status(self.msg, "error", "Name the allocation this cure bundle is charged to (Account).")
            return
        try:
            if self.kind.currentData() == "picked":
                if not self.picked_defs:
                    raise ValueError("Pick the reacting atoms first (Pick Atoms…).")
                self.recipe = recipes.from_reactions(self.picked_defs, self.amine.text().strip(),
                                                     self.epoxy.text().strip(), names=("first", "second"))
            else:
                ep, hard = self.epoxy.text().strip(), self.amine.text().strip()
                ep_m, hard_m = self.epoxy_model.text().strip() or None, self.amine_model.text().strip() or None
                kind = self.kind.currentData()
                if kind == "aldehyde-imine":
                    self.recipe = recipes.aldehyde_amine_imine(aldehyde=ep, amine=hard)
                elif kind == "thiol-ene":
                    self.recipe = recipes.thiol_ene_thioester(ene=ep, thiol=hard)
                elif kind == "isocyanate-urethane":
                    self.recipe = recipes.isocyanate_alcohol_urethane(isocyanate=ep, alcohol=hard)
                elif kind == "acetoacetate-vu":
                    self.recipe = recipes.acetoacetate_amine_vu(acetoacetate=ep, amine=hard)
                elif kind == "furan-maleimide":
                    self.recipe = recipes.furan_maleimide_da(furan=hard, maleimide=ep)
                elif kind == "epoxy-thiol":
                    self.recipe = recipes.epoxy_thiol_disulfide(epoxy=ep, thiol=hard, thiol_model=hard_m,
                                                                epoxy_model=ep_m)
                else:
                    build = recipes.epoxy_disulfide if kind == "epoxy-disulfide" else recipes.epoxy_amine
                    self.recipe = build(epoxy=ep, amine=hard, amine_model=hard_m, epoxy_model=ep_m)
        except Exception as e:
            set_status(self.msg, "error", str(e).splitlines()[0])
            return
        self.accept()

    def values(self) -> dict:
        return {"recipe": self.recipe, "n_epoxy": self.n_epoxy.value(), "n_amine": self.n_amine.value(),
                "density": self.density.value(), "target": self.target.value(), "max_ps": self.max_ps.value(),
                "engine": self.engine.currentData(), "charges": self.charges.currentData(),
                "form": self.form.currentData(),
                "where": self.where.currentData(), "partition": self.partition.text().strip(),
                "gpus": self.gpus.value(), "walltime": self.walltime.value(), "account": self.account.text().strip()}


COPOLYMER_UNITS = [
    *REPEAT_UNITS, ("Poly(n-butyl acrylate)", "[*:1]CC([*:2])C(=O)OCCCC"),
    ("Poly(methyl acrylate)", "[*:1]CC([*:2])C(=O)OC"), ("Poly(vinyl acetate)", "[*:1]CC([*:2])OC(C)=O"),
    ("Poly(acrylonitrile)", "[*:1]CC([*:2])C#N"),
    ("Grafting methacrylate (side chain on the ester)", "[*:1]CC(C)([*:2])C(=O)OCC[*:3]"),
]
ARCHITECTURES = [("Random (Bernoulli)", "random"), ("Terminal model (reactivity ratios)", "terminal"),
                 ("Alternating or a repeating pattern", "pattern"), ("Blocks", "block"), ("Gradient", "gradient"),
                 ("Explicit sequences", "explicit")]


class CopolymerDialog(QDialog):
    """Monomers, the sequence statistics and an optional graft -> the chains, typed, charged and packed
    (ADR-0041). Collects the settings; the Build view runs the task."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Copolymer")
        self.setMinimumWidth(560)
        v = QVBoxLayout(self)
        v.addWidget(label("Copolymer", "title"))
        intro = label("Each chain draws its own sequence. Every monomer's types and charges come from its own "
                      "three-unit homopolymer, so any sequence is neutral; atoms whose type changes next to "
                      "another monomer are found by typing the cross-trimers.", "secondary")
        intro.setWordWrap(True)
        v.addWidget(intro)
        f = QFormLayout()
        self.library = QComboBox()
        self.library.addItem("Add a monomer from the library…")
        for n, smi in COPOLYMER_UNITS:
            self.library.addItem(n, smi)
        self.library.setAccessibleName("Monomer library")
        self.library.currentIndexChanged.connect(self._add_monomer)
        self.monomers = QPlainTextEdit()
        self.monomers.setPlaceholderText("S=[*:1]CC([*:2])c1ccccc1\nB=[*:1]CC([*:2])C(=O)OCCCC")
        self.monomers.setToolTip("One monomer per line, NAME=SMILES: [*:1] head, [*:2] tail, and [*:3] where a "
                                 "side chain joins a grafting monomer.")
        self.monomers.setAccessibleName("Monomers")
        self.monomers.setFixedHeight(84)
        f.addRow("Library", self.library)
        f.addRow("Monomers", self.monomers)
        self.arch = QComboBox()
        for n, k in ARCHITECTURES:
            self.arch.addItem(n, k)
        self.arch.setAccessibleName("Architecture")
        f.addRow("Architecture", self.arch)
        self.stack = QStackedWidget()
        self.fields: dict[str, QLineEdit] = {}

        def page(rows):
            w = QWidget()
            fl = QFormLayout(w)
            fl.setContentsMargins(0, 0, 0, 0)
            for key, title, hint in rows:
                e = QLineEdit()
                e.setPlaceholderText(hint)
                e.setAccessibleName(title)
                self.fields[key] = e
                fl.addRow(title, e)
            return w

        self.stack.addWidget(page([("random", "Composition", "S=0.25,B=0.75")]))
        tw = page([("terminal", "Reactivity ratios", "S,B=0.52;B,S=0.46"), ("feed", "Feed", "S=0.5,B=0.5"),
                   ("ratios_source", "Source of the ratios", "the paper or handbook")])
        self.conversion = QDoubleSpinBox()
        self.conversion.setRange(0.0, 0.99)
        self.conversion.setSingleStep(0.05)
        self.conversion.setToolTip("The batch's final conversion: chains made later have another composition "
                                   "(0 = the initial feed only)")
        self.conversion.setAccessibleName("Conversion")
        tw.layout().addRow("Conversion", self.conversion)
        self.stack.addWidget(tw)
        self.stack.addWidget(page([("pattern", "Pattern", "A,B (alternating) or A,B,A,C")]))
        self.stack.addWidget(page([("blocks", "Blocks", "A:50,B:50 or A:20,B:60,A:20")]))
        self.stack.addWidget(page([("gradient", "Head ; tail", "S=0.9,B=0.1;S=0.1,B=0.9")]))
        ew = QWidget()
        el = QFormLayout(ew)
        el.setContentsMargins(0, 0, 0, 0)
        self.sequences = QPlainTextEdit()
        self.sequences.setPlaceholderText("S-S-B-S-B-B\nB-S-S-S-B-B")
        self.sequences.setToolTip("One sequence per chain, names separated by '-'; fewer lines than chains repeat")
        self.sequences.setFixedHeight(60)
        self.sequences.setAccessibleName("Sequences")
        el.addRow("Sequences", self.sequences)
        self.stack.addWidget(ew)
        self.arch.currentIndexChanged.connect(self.stack.setCurrentIndex)
        f.addRow("", self.stack)
        self.units = QSpinBox()
        self.units.setRange(1, 500)
        self.units.setValue(20)
        self.units.setSuffix(" units")
        self.units.setToolTip("Backbone units per chain (blocks and explicit sequences set their own length)")
        self.chains = QSpinBox()
        self.chains.setRange(1, 500)
        self.chains.setValue(10)
        self.chains.setSuffix(" chains")
        self.tacticity = QComboBox()
        self.tacticity.addItems(["none", "isotactic", "syndiotactic", "atactic"])
        self.tacticity.setAccessibleName("Tacticity")
        self.head = QLineEdit("[*][H]")
        self.tail = QLineEdit("[*][H]")
        for w, n in ((self.head, "Head cap"), (self.tail, "Tail cap")):
            w.setAccessibleName(n)
        f.addRow("Length", self.units)
        f.addRow("Chains", self.chains)
        f.addRow("Tacticity", self.tacticity)
        f.addRow("Head cap", self.head)
        f.addRow("Tail cap", self.tail)
        v.addLayout(f)
        self.graft = QGroupBox("Graft side chains")
        self.graft.setCheckable(True)
        self.graft.setChecked(False)
        gf = QFormLayout(self.graft)
        self.graft_monomer = QLineEdit()
        self.graft_monomer.setPlaceholderText("G (a monomer with [*:3])")
        self.graft_monomer.setAccessibleName("Grafting monomer")
        self.side = QLineEdit()
        self.side.setPlaceholderText("E:10 (one monomer) or E=0.5,P=0.5 (random)")
        self.side.setAccessibleName("Side chains")
        self.side_units = QSpinBox()
        self.side_units.setRange(1, 200)
        self.side_units.setValue(10)
        self.side_units.setSuffix(" units")
        self.every = QSpinBox()
        self.every.setRange(0, 100)
        self.every.setSpecialValueText("as drawn")
        self.every.setToolTip("Every m-th backbone unit carries a side chain; 'as drawn': where the backbone's "
                              "statistics put the grafting monomer")
        self.side_cap = QLineEdit("[*]C")
        self.side_cap.setAccessibleName("Side chain cap")
        gf.addRow("Grafting monomer", self.graft_monomer)
        gf.addRow("Side chains", self.side)
        gf.addRow("Side chain length", self.side_units)
        gf.addRow("Graft every", self.every)
        gf.addRow("Side chain cap", self.side_cap)
        v.addWidget(self.graft)
        f2 = QFormLayout()
        self.charges = QComboBox()
        self.charges.addItem("RESP HF/6-31G* on each homopolymer (default)", "resp")
        self.charges.addItem("Gasteiger (preview only)", "gasteiger")
        self.charges.setAccessibleName("Charges")
        self.check = QCheckBox("Also check the junctions with RESP (two cross-trimers per pair)")
        self.allow = QCheckBox("Allow analog parameters (penalty > 0, labelled)")
        self.allow.setToolTip("Opt in to parmchk2 analogy for missing terms, as on the Force Field page; every analog "
                              "term is labelled in the parameter file")
        self.density = QDoubleSpinBox()
        self.density.setRange(0.05, 2.0)
        self.density.setValue(0.5)
        self.density.setSuffix(" g/cm³")
        self.density.setToolTip("Initial packing density; NPT compresses it. A long chain may need a lower one, "
                                "which MolForge chooses and says.")
        f2.addRow("Charges", self.charges)
        f2.addRow("", self.check)
        f2.addRow("", self.allow)
        f2.addRow("Packing density", self.density)
        v.addLayout(f2)
        self.msg = label("", "caption")
        self.msg.setWordWrap(True)
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.button(QDialogButtonBox.StandardButton.Ok).setText("Build Copolymer")
        bb.accepted.connect(self._accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.spec: cp.CopolymerSpec | None = None

    def _add_monomer(self, i):
        if i <= 0:
            return
        smi = self.library.itemData(i)
        used = {ln.partition("=")[0].strip() for ln in self.monomers.toPlainText().splitlines()}
        name = next(c for c in "ABCDEFGHJKLMNPQRSTUVWXYZ" if c not in used)
        text = self.monomers.toPlainText().rstrip()
        self.monomers.setPlainText((text + "\n" if text else "") + f"{name}={smi}")
        self.library.setCurrentIndex(0)

    def monomer_dict(self) -> dict[str, str]:
        out = {}
        for ln in self.monomers.toPlainText().splitlines():
            if ln.strip():
                k, _, val = ln.partition("=")
                if not k.strip() or not val.strip():
                    raise ValueError(f"write each monomer as NAME=SMILES (got {ln.strip()!r})")
                out[k.strip()] = val.strip()
        if not out:
            raise ValueError("Enter at least one monomer, NAME=SMILES.")
        return out

    def _accept(self):
        try:
            arch = self.arch.currentData()
            active = {"random": ["random"], "terminal": ["terminal", "feed", "ratios_source"], "pattern": ["pattern"],
                      "block": ["blocks"], "gradient": ["gradient"], "explicit": []}[arch]
            opts = {k: (self.fields[k].text().strip() if k in active else "") for k in self.fields}
            side = self.side.text().strip()
            g = self.graft.isChecked()
            self.spec = cp.spec_from_options(
                self.monomer_dict(), units=self.units.value(), chains=self.chains.value(),
                conversion=self.conversion.value() if arch == "terminal" else 0.0,
                sequences=self.sequences.toPlainText() if arch == "explicit" else "",
                graft=self.graft_monomer.text().strip() if g else "",
                side=side if g and "=" not in side else "", side_random=side if g and "=" in side else "",
                side_units=self.side_units.value(), graft_every=self.every.value(), side_cap=self.side_cap.text().strip(),
                head_cap=self.head.text().strip() or "[*][H]", tail_cap=self.tail.text().strip() or "[*][H]",
                tacticity=self.tacticity.currentText(), name="copolymer", **opts)
        except Exception as e:
            set_status(self.msg, "error", str(e).splitlines()[0])
            return
        self.accept()

    def values(self) -> dict:
        return {"spec": self.spec, "charges": self.charges.currentData(), "check": self.check.isChecked(),
                "density": self.density.value(), "allow_analogs": self.allow.isChecked()}


def adopt_network(state, res, typing, density: float) -> None:
    """Make a cured network the current molecule and box (Build view, or Jobs › Import Results)."""
    net = res.system
    net.name = "network"
    b = net.cell.lammps_bounds()
    state.set_molecule(net)
    state.typing = typing
    state.box = net
    state.box_info = {"count": 1, "density": density, "box_length": float(b["xhi"] - b["xlo"]), "min_d": 0.0}
    state.typing_changed.emit()
    state.box_changed.emit()
