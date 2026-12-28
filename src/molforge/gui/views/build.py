"""Build module: molecules from SMILES, a file, a 3D drawing or a 2D sketch; live geometry optimisation;
amorphous packing of one or several species (Avogadro-style)."""
from __future__ import annotations

from pathlib import Path

import pyqtgraph as pg
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QButtonGroup,
    QComboBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QMessageBox,
    QRadioButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from molforge.core.build.editor import DrawController, EditError, Editor
from molforge.core.build.optimize import optimize
from molforge.core.build.packmol import PackSpec, pack
from molforge.core.build.rdkit_bridge import from_smiles, n_atoms_of
from molforge.core.io import importers as im
from molforge.core.model.system import System

from ..widgets.common import OKABE_ITO, EmptyState, button, card, label, set_status, themed_plot
from ..widgets.viewport import MoleculeViewport
from .builder_input import DrawBar, ImportDialog, SketcherDialog, to_hit
from .network import CopolymerDialog, NetworkDialog, PolymerCard, adopt_network
from .pack_dialog import PackBoxDialog, PackRequest, is_typed

# Small starter library. Polymer repeat units are in views/network.py (Polymer chain card).
BACKGROUND_ATOMS = 150         # a SMILES with more atoms is built in the background

PRESETS = [
    ("Ethanol", "CCO"), ("Water", "O"), ("Benzene", "c1ccccc1"), ("Styrene", "C=Cc1ccccc1"),
    ("Methyl methacrylate", "C=C(C)C(=O)OC"),
    ("DGEBA (epoxy)", "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1"),
    ("IPDA (amine hardener)", "CC1(C)CC(N)CC(C)(CN)C1"),
    ("4-Aminophenyl disulfide (vitrimer)", "Nc1ccc(SSc2ccc(N)cc2)cc1"),
]


def canonical(smiles: str) -> str:
    """RDKit's canonical SMILES, or "" when there is none (an empty field, a drawing, a SMILES RDKit refuses)."""
    if not smiles:
        return ""
    from rdkit import Chem
    m = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(m) if m is not None else ""


def formula_name(smiles: str, default: str = "molecule") -> str:
    """A name for a molecule nobody named: its formula (C4H6), which is also a valid file name."""
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    m = Chem.MolFromSmiles(smiles) if smiles else None
    return CalcMolFormula(m).replace("+", "p").replace("-", "m") if m is not None else default


class BuildView(QWidget):
    title = "Build"
    status = Signal(str)

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        root = QHBoxLayout(self)
        root.setContentsMargins(16, 12, 16, 12)
        split = QSplitter(Qt.Orientation.Horizontal)
        root.addWidget(split)

        # ---- centre: input row + viewport (with empty state)
        centre = QWidget()
        cv = QVBoxLayout(centre)
        cv.setContentsMargins(0, 0, 8, 0)
        row = QHBoxLayout()
        self.preset = QComboBox()
        self.preset.addItem("Library…")
        for n, s in PRESETS:
            self.preset.addItem(n, s)
        self.preset.setAccessibleName("Molecule library")
        self.preset.currentIndexChanged.connect(self._preset)
        self.smiles = QLineEdit()
        self.smiles.setPlaceholderText("SMILES, e.g. CCO")
        self.smiles.setAccessibleName("SMILES")
        self.smiles.returnPressed.connect(self.build)
        self.name = QLineEdit("ethanol")
        self.name.setMaximumWidth(160)
        self.name.setPlaceholderText("name")
        self.name.setAccessibleName("Molecule name")
        # The name field names one molecule: the one whose SMILES is ``_name_smiles``, or what the user typed. A name
        # left from the previous molecule is not given to a different one (2026-11-30 report: a sketched butadiene
        # took the name "water" from the field and was written as structures/water.mol and data.water).
        self._name_smiles, self._name_typed = canonical("CCO"), False
        self.name.textEdited.connect(self._name_edited)
        self.build_btn = button("Build Molecule", tooltip="SMILES → 3D (RDKit ETKDG), explicit hydrogens")
        self.build_btn.clicked.connect(self.build)
        self.import_btn = button("Import…", tooltip="PDB, XYZ, CML, MOL/SDF, MOL2, CIF, Chemical JSON, ORCA or "
                                                     "Gaussian output, LAMMPS data")
        self.import_btn.clicked.connect(lambda: self.import_file())
        self.sketch_btn = button("Sketch…", tooltip="Draw in 2D (Ketcher); MolForge makes the 3D molecule")
        self.sketch_btn.clicked.connect(lambda: self.sketch())
        self.new_btn = button("New Drawing", tooltip="An empty molecule to draw in 3D")
        self.new_btn.clicked.connect(self.new_drawing)
        row.addWidget(self.preset)
        row.addWidget(self.smiles, 1)
        row.addWidget(self.name)
        row.addWidget(self.build_btn)
        row.addWidget(self.import_btn)
        row.addWidget(self.sketch_btn)
        row.addWidget(self.new_btn)
        cv.addLayout(row)
        self.drawbar = DrawBar()
        self.drawbar.mode_changed.connect(self._mode)
        self.drawbar.fragment_chosen.connect(self._fragment_chosen)
        self.drawbar.add_h_btn.clicked.connect(self.add_hydrogens)
        self.drawbar.clean_btn.clicked.connect(self.clean_up)
        cv.addWidget(self.drawbar)
        self._pending_fragment = None
        self.view_toggle = QHBoxLayout()
        self.show_mol = QRadioButton("Molecule")
        self.show_box = QRadioButton("Box")
        self.show_mol.setChecked(True)
        g = QButtonGroup(self)
        g.addButton(self.show_mol)
        g.addButton(self.show_box)
        self.show_mol.toggled.connect(lambda: self.refresh_view())
        self.view_toggle.addWidget(self.show_mol)
        self.view_toggle.addWidget(self.show_box)
        self.view_toggle.addStretch(1)
        cv.addLayout(self.view_toggle)
        self.stack = QStackedWidget()
        starts = [button("Use Ethanol", "prominent"), button("Draw in 3D"), button("Import File…"),
                  button("Sketch in 2D…")]
        self.empty = EmptyState("Start with a molecule", "Type a SMILES string, pick one from the library, draw it, "
                                "sketch it in 2D, or import a structure file.", starts)
        starts[0].clicked.connect(lambda: self._use("CCO", "ethanol"))
        starts[1].clicked.connect(self.new_drawing)
        starts[2].clicked.connect(lambda: self.import_file())
        starts[3].clicked.connect(lambda: self.sketch())
        self.viewport = MoleculeViewport(background=theme.t("viewport.bg"))
        self.viewport.pressed.connect(self._draw_press)
        self.viewport.released.connect(self._draw_release)
        self.viewport.deleted.connect(self._draw_delete)
        self._ctl = None
        theme.changed.connect(lambda: self.viewport.set_background(theme.t("viewport.bg")))
        self.stack.addWidget(self.empty)
        self.stack.addWidget(self.viewport)
        cv.addWidget(self.stack, 1)
        split.addWidget(centre)

        # ---- inspector
        self.inspector = insp = QWidget()
        iv = QVBoxLayout(insp)
        iv.setContentsMargins(8, 0, 0, 0)
        c, v = card("Molecule")
        self.props = label("No molecule yet.", "secondary")
        v.addWidget(self.props)
        iv.addWidget(c)
        c, v = card("Geometry optimisation")
        f = QFormLayout()
        self.ff = QComboBox()
        self.ff.addItems(["UFF", "MMFF94", "GAFF"])
        self.ff.setAccessibleName("Optimisation force field")
        self.steps = QSpinBox()
        self.steps.setRange(10, 100000)
        self.steps.setValue(1000)
        self.steps.setSuffix(" steps")
        f.addRow("Force field", self.ff)
        f.addRow("Max steps", self.steps)
        v.addLayout(f)
        self.energy_plot = themed_plot(theme, "energy", "step")
        self.energy_plot.setMinimumHeight(140)
        self.energy_plot.setMaximumHeight(200)       # taller pushed the box card below the fold
        self.energy_curve = self.energy_plot.plot([], [], pen=pg.mkPen(OKABE_ITO[0], width=2))
        v.addWidget(self.energy_plot)
        self.opt_status = label("", "caption")
        v.addWidget(self.opt_status)
        iv.addWidget(c)
        c, v = card("Amorphous box (Packmol)")
        self.box_summary = label("No species yet.", "secondary")
        self.box_summary.setWordWrap(True)
        v.addWidget(self.box_summary)
        self.pack_btn = button("Pack Box…", tooltip="Choose the species and their counts, the density, then pack")
        self.pack_btn.clicked.connect(lambda: self.pack_box())
        v.addWidget(self.pack_btn)
        self.pack_status = label("", "caption")
        self.pack_status.setWordWrap(True)
        v.addWidget(self.pack_status)
        self._species: list[tuple[System, int]] = []     # what the Pack Box dialog opens with
        self._unsaved: list[tuple[str, int]] = []         # a restored box's species whose molecule is not saved
        self.pack_settings: dict = {"density": 0.70, "tolerance": 2.0, "seed": 1234}
        self.ff_view = None                               # set by the main window: defaults for new species
        iv.addWidget(c)
        self.polymer = PolymerCard(self.tasks, self.state)
        self.polymer.built.connect(self._chain_built)
        iv.addWidget(self.polymer)
        c, v = card("Copolymer")
        note = label("Random, terminal-model, alternating, block, gradient or graft: each chain its own sequence, "
                     "typed, charged and packed.", "caption")
        note.setWordWrap(True)
        v.addWidget(note)
        self.copolymer_btn = button("New Copolymer…", tooltip="Monomers, sequence statistics, side chains, charges")
        self.copolymer_btn.clicked.connect(self.new_copolymer)
        v.addWidget(self.copolymer_btn)
        self.copolymer_status = label("", "caption")
        self.copolymer_status.setWordWrap(True)
        v.addWidget(self.copolymer_status)
        iv.addWidget(c)
        c, v = card("Crosslinked network")
        note = label("Epoxy resin + amine hardener, cured in a short reactive simulation.", "caption")
        note.setWordWrap(True)
        v.addWidget(note)
        self.network_btn = button("New Network…", tooltip="Monomers, counts, target conversion and engine")
        self.network_btn.clicked.connect(self.new_network)
        v.addWidget(self.network_btn)
        self.network_status = label("", "caption")
        self.network_status.setWordWrap(True)
        v.addWidget(self.network_status)
        iv.addWidget(c)
        iv.addStretch(1)
        scroll = QScrollArea()                    # five cards do not fit a small window
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        scroll.setWidget(insp)
        scroll.setMinimumWidth(300)
        scroll.setMaximumWidth(500)
        self.inspector = scroll                  # what View > Hide Inspector hides
        split.addWidget(scroll)
        split.setSizes([900, 340])

        state.molecule_changed.connect(self.refresh_view)
        state.box_changed.connect(self.refresh_view)
        state.box_changed.connect(self._box_is_network)
        state.typing_changed.connect(self._update_enabled)
        state.restored.connect(self._restored)
        self._update_enabled()

    # ---- primary action (toolbar)
    primary_text = "Optimize Geometry"

    def primary(self):
        self.optimize()

    def primary_enabled(self) -> bool:
        return self.state.molecule is not None

    # ---- actions
    def _preset(self, i):
        if i > 0:
            self._use(self.preset.itemData(i), self.preset.itemText(i).split(" (")[0].lower().replace(" ", "_"))

    def _use(self, smi, name):
        self.smiles.setText(smi)
        self._set_name(name, smi)
        self.build()

    def _name_edited(self, _text):
        self._name_typed = True

    def _set_name(self, name: str, smiles: str = "") -> None:
        """Show ``name`` as the name of the molecule with this SMILES (not a name the user typed)."""
        self.name.setText(name)
        self._name_smiles, self._name_typed = canonical(smiles), False

    def _name_for(self, smiles: str, fallback: str) -> str:
        """The name a new molecule with this SMILES gets: the field's, if the user typed it or it names this same
        molecule; otherwise ``fallback``."""
        typed = self.name.text().strip()
        if typed and (self._name_typed or (smiles and canonical(smiles) == self._name_smiles)):
            return typed
        return fallback

    def build(self):
        smi = self.smiles.text().strip()
        if not smi:
            set_status(self.opt_status, "error", "Enter a SMILES string first.")
            return
        name = self._name_for(smi, formula_name(smi))
        if (n := n_atoms_of(smi)) > BACKGROUND_ATOMS:       # 400 atoms take 10-15 s: not on the window's thread
            proj = self.state.project

            def done(s):
                self.build_btn.setEnabled(True)
                if t._cancel or self.state.project is not proj:
                    set_status(self.opt_status, "info", "Not kept: the build was cancelled or the project changed.")
                    return
                self._built(s, smi)

            def failed(m):
                self.build_btn.setEnabled(True)
                set_status(self.opt_status, "error", "Could not build: " + m.splitlines()[0].split(": ", 1)[-1])
            self.build_btn.setEnabled(False)
            set_status(self.opt_status, "info", f"Building {n} atoms; a large molecule can take a minute…")
            t = self.tasks.start(lambda report, cancelled: from_smiles(smi, name), f"Build {n} atoms",
                                 on_done=done, on_error=failed)
            return
        try:
            s = from_smiles(smi, name)
        except Exception as e:  # invalid SMILES → inline message, never a modal
            set_status(self.opt_status, "error", f"Could not build: {e}")
            return
        self._built(s, smi)

    def _built(self, s: System, smi: str) -> None:
        self.state.set_molecule(s)
        self._set_name(s.name, smi)
        self.energy_curve.setData([], [])
        set_status(self.opt_status, "info", f"Built {s.n_atoms} atoms from {smi}. Optimise next.")
        self.status.emit(f"Built {s.name}")

    def optimize(self):
        s = self.state.molecule
        if s is None:
            return
        ff, steps = self.ff.currentText().lower(), self.steps.value()
        xs, ys = [], []
        bonds = s.topology["bonds"]["atoms"]
        before = s.positions.copy()

        def work(report, cancelled):
            return optimize(s, ff, steps=steps, every=10, on_frame=lambda st, e, p: report((st, e, p)), cancel=cancelled)

        def partial(msg):
            st, e, p = msg
            xs.append(st)
            ys.append(e)
            self.energy_curve.setData(xs, ys)
            # live animated optimisation, only while the viewport shows this molecule: with Show box on it shows the
            # packed box, and the molecule's frames do not fit its atoms (2026-11-30 report: IndexError in bond_ends)
            if self.viewport.scene is not None and self.viewport.scene.n == len(p) and not self._showing_box():
                self.viewport.update_positions(p, bonds)

        def done(r):
            after = s.positions.copy()
            s.atoms["position"] = before                      # record as ONE undoable command
            with self.state.undo.edit(f"Optimize Geometry ({ff.upper()})"):
                s.atoms["position"] = after
            self.state.molecule_changed.emit()
            set_status(self.opt_status, "ok" if r.converged else "warning",
                       f"{r.force_field.upper()} E = {r.energy:.3f} {r.unit} · {'converged' if r.converged else 'not converged'}")
            self.status.emit("Optimisation finished")

        set_status(self.opt_status, "info", f"Optimising with {ff.upper()}…")
        self.tasks.start(work, f"Optimize {s.name} ({ff.upper()})", partial, done,
                         lambda m: set_status(self.opt_status, "error", m.splitlines()[0]))

    def _showing_box(self) -> bool:
        return self.show_box.isChecked() and self.state.box is not None and self.viewport.mode != "draw"

    def _chain_built(self, s):
        self.state.set_molecule(s)
        self._set_name(s.name, s.meta.get("smiles", ""))
        self.smiles.setText(s.meta.get("smiles", ""))
        self.energy_curve.setData([], [])
        set_status(self.opt_status, "info", f"Built a chain of {s.n_atoms} atoms.")
        self.status.emit(f"Built {s.name}")

    def new_copolymer(self):
        d = CopolymerDialog(self)
        if self.ff_view is not None and hasattr(self.ff_view, "allow"):
            d.allow.setChecked(self.ff_view.allow.isChecked())      # the Force Field page's opt-in
        if d.exec() != CopolymerDialog.DialogCode.Accepted:
            return
        self.start_copolymer(d.values())

    def start_copolymer(self, v: dict):
        """Build every chain, type and charge them (ADR-0041), pack them; the first chain becomes the molecule and the
        packed chains the box. The sequences go to system/sequence.json when a project is open."""
        import json

        from molforge.core.build import copolymer as cp

        from .forcefield import CostConfirm
        proj = self.state.project
        spec = v["spec"]
        confirm = CostConfirm(self)

        def work(report, cancelled):
            import tempfile
            from pathlib import Path
            base = proj.path(".molforge", "cache", "copolymer") if proj else Path(tempfile.mkdtemp(prefix="molforge_cp_"))
            chains = cp.build(spec, log=report)
            allow = bool(v.get("allow_analogs"))
            rep = cp.parametrize_copolymer(spec, chains, v["charges"], base / "ff", report, allow_analogs=allow,
                                           confirm=confirm)
            if v["check"]:
                fitted = {m: h for m, h in rep["homopolymers"].items() if h.get("requested") == "resp"}
                pairs = sorted({tuple(sorted((a, b))) for c in chains for a, b in zip(c.sequence, c.sequence[1:])
                                if a != b and cp.template(spec.monomers[a]).gd is None
                                and cp.template(spec.monomers[b]).gd is None})
                from molforge.core.ff.resp import ChargeError
                try:
                    rep["junction_check"] = [r for a, b in pairs
                                             for r in cp.resp_check(spec, a, b, base / "check", report, homo=fitted,
                                                                    confirm=confirm, allow_analogs=allow)]
                except ChargeError as e:                  # optional: the copolymer is kept without it
                    rep["junction_check"] = []
                    rep["junction_check_error"] = str(e).splitlines()[0]
                    report(f"Junction check not finished: {rep['junction_check_error']}")
            report("Packing the chains…")
            box, density = cp.pack(chains, v["density"], log=report, workdir=base / "packmol")
            return chains, rep, box, density

        def done(r):
            chains, rep, box, density = r
            typings = rep.pop("typing_results")
            bad = [i for t in typings if not t.ok for i in t.issues]
            if bad:
                set_status(self.copolymer_status, "error",
                           f"Typing has errors, so the chains were not kept: {str(bad[0]).splitlines()[0]}. Tick Allow "
                           "analog parameters in the Copolymer dialog to accept estimated terms (labelled).")
                return
            first = chains[0].system
            self.state.set_molecule(first)
            self.state.typing = typings[0]
            self.state.box = box.system
            self.state.box_info = {"count": len(chains), "density": density, "box_length": box.box_length,
                                   "min_d": box.min_distance, "species": [[c.system.name, 1] for c in chains]}
            self.state.typing_changed.emit()
            self.state.box_changed.emit()
            self._set_name(first.name)
            self.show_box.setChecked(True)
            if proj:
                cp.write_sequences(proj.path("system", "sequence.json"), spec, chains)
                proj.path("system", "copolymer_ff.json").write_text(json.dumps(rep, indent=1, default=float),
                                                                    encoding="utf-8")
            st = cp.statistics(spec, chains)["backbone"]
            comp = ", ".join(f"{k} {x:.2f}" for k, x in st["composition"].items())
            text = (f"{len(chains)} chains, {sum(c.system.n_atoms for c in chains)} atoms, composition {comp}; "
                    f"{len(rep['junction_changes'])} junction type changes. Write the protocol next.")
            if rep.get("junction_check_error"):
                text += (f" The junction check did not finish ({rep['junction_check_error']}); build again with it "
                         "ticked to finish it.")
            set_status(self.copolymer_status, "warning" if rep.get("junction_check_error") else "ok", text)
            self.status.emit("Copolymer built")

        def failed(m):
            first = m.splitlines()[0]
            if "stopped at the cost estimate" in m:
                first = "Not built: the charge calculation was not started."
            set_status(self.copolymer_status, "error", first)

        set_status(self.copolymer_status, "info", "Building the chains…")
        self.tasks.start(work, "Copolymer", lambda m: set_status(self.copolymer_status, "info", str(m)[:200]),
                         done, failed)

    def new_network(self):
        d = NetworkDialog(self)
        if d.exec() != NetworkDialog.DialogCode.Accepted:
            return
        self.start_network(d.values())

    def start_network(self, v: dict):
        """Type and charge the molecules of the recipe, pack, cure; the cured network becomes molecule and box."""
        from molforge.core.react import crosslink as cl
        from molforge.core.react import network as nw
        from molforge.core.react import recipes

        from .forcefield import CostConfirm
        proj = self.state.project
        wd = proj.path(".molforge", "cache", "react") if proj else None
        cache = proj.path("structures", "react_models") if proj else None
        confirm = CostConfirm(self)
        recipe = v["recipe"]
        names = list(recipe.monomers)

        remote = v.get("where", "here") != "here"
        if remote and proj is None:
            set_status(self.network_status, "error", "Open or create a project first: a job bundle is written into it.")
            return

        def work(report, cancelled):
            import tempfile
            from pathlib import Path
            base = wd or Path(tempfile.mkdtemp(prefix="molforge_react_"))
            from molforge.core.ff.torsion_fit import fits_for
            # MolForge's built-in fits and the project's own (2026-12-02); recorded in the network's rebuild spec
            prep = recipes.prepare(recipe, v["charges"], base, report, confirm=confirm, cache=cache,
                                   fits=fits_for(proj))
            cs = cl.CureSettings(target=v["target"], max_steps=int(v["max_ps"] * 1000))
            if remote:
                from molforge.core.remote.profile import ClusterProfile
                from molforge.core.remote.scheduler import Resources
                report("Packing and writing the job bundle…")
                rs = Resources(partition=v["partition"], gpus=v["gpus"], walltime_min=v["walltime"],
                               account=v.get("account") or "")
                return recipes.export_cure_bundle(proj, prep, {names[0]: v["n_epoxy"], names[1]: v["n_amine"]},
                                                  v["density"], ClusterProfile.load(v["where"]), rs, cs,
                                                  charge_method=v["charges"], log=report)
            if v.get("form") == "weld":
                from types import SimpleNamespace
                report("Two slabs: packing and curing each between walls…")
                st, results = recipes.weld_stack(prep, {names[0]: v["n_epoxy"], names[1]: v["n_amine"]}, v["density"],
                                                 base / "weld", cs, log=report)
                typing = prep.ff.retype(st)
                return SimpleNamespace(system=st, results=results), typing, None
            report("Packing and curing…")
            box, res = recipes.cure(prep, {names[0]: v["n_epoxy"], names[1]: v["n_amine"]}, v["density"], base / "cure",
                                    v["engine"], cs, log=report)
            typing = prep.ff.retype(res.system)
            return res, typing, nw.amine_census(res.system)

        def done(r):
            if remote:
                set_status(self.network_status, "ok",
                           f"Cure exported as job bundle {r.job.id} in bundles/. Follow README.txt in the folder, copy "
                           "the results back, then use Import Results on the Jobs page.")
                self.status.emit(f"Exported cure bundle {r.job.id}")
                return
            res, typing, census = r
            if census is None:                                     # a weld stack (ADR-0025)
                adopt_network(self.state, res, typing, v["density"])
                self._set_name("network")
                self.show_box.setChecked(True)
                w = res.system.meta["weld"]
                set_status(self.network_status, "ok",
                           f"Weld stack: {w['n_a']} + {w['n_b']} atoms, slab conversions "
                           f"{res.results[0].conversion:.0%} and {res.results[1].conversion:.0%}. Choose the Welding "
                           "protocol on the Protocol page.")
                self.status.emit("Weld stack built")
                return
            adopt_network(self.state, res, typing, v["density"])
            self._set_name("network")
            self.show_box.setChecked(True)
            set_status(self.network_status, "ok",
                       f"Cured to {res.conversion:.0%} conversion with {res.engine}: {census['tertiary']} tertiary, "
                       f"{census['secondary']} secondary, {census['primary']} primary amines. Write the protocol next.")
            self.status.emit("Network built")

        def failed(m):
            first = m.splitlines()[0]
            if "stopped at the cost estimate" in m:
                first = "Not built: the charge calculation was not started."
            set_status(self.network_status, "error", first)

        set_status(self.network_status, "info", "Preparing the molecules…")
        self.tasks.start(work, f"Crosslink {recipe.name}", lambda m: set_status(self.network_status, "info", str(m)[:200]),
                         done, failed)

    def pack_dialog(self) -> PackBoxDialog:
        """The Pack Box dialog, opened on the current species list (or the current molecule)."""
        s = self.state.molecule
        # the current molecule, if listed, as it is now (it may have been retyped since)
        species = [(s.copy(), n) if s is not None and sp.name == s.name else (sp, n) for sp, n in self._species]
        if not species and s is not None and s.n_atoms and not s.meta.get("crosslink"):
            species = [(s.copy(), 200)]
        settings = dict(self.pack_settings)
        if self.ff_view is not None and "charge_method" not in settings:
            settings["ff_version"] = self.ff_view.plugin_id()
            settings["charge_method"] = self.ff_view.charge.currentData()
        return PackBoxDialog(self.state, species, settings, PRESETS, self)

    def pack_box(self, accept: bool | None = None):
        """Open the Pack Box dialog and pack. ``accept``: for scripted use, pack with the dialog as it opens."""
        d = self.pack_dialog()
        if accept is None:
            if d.exec() != PackBoxDialog.DialogCode.Accepted:
                return d
        elif not accept or d.problems():
            return d
        self.start_pack(d.values(), d.settings())
        return d

    def start_pack(self, req: PackRequest, settings: dict | None = None):
        """Type the species that have no force field yet, then pack them (a background task)."""
        from molforge.core.io.cjson import write_cjson

        from .forcefield import CostConfirm
        self._species = list(req.species)
        self._unsaved = []
        if settings:
            self.pack_settings = dict(settings)
        self._update_summary()
        proj = self.state.project
        wd = proj.path(".molforge", "cache", "packmol") if proj else None
        ffwd = proj.path(".molforge", "cache", "ff") if proj else None
        allow = bool(self.ff_view and self.ff_view.allow.isChecked())
        allow_eq = not self.ff_view or self.ff_view.allow_eq.isChecked()
        confirm = CostConfirm(self)
        what = " + ".join(f"{n} × {sp.name}" for sp, n in req.species)
        name = "_".join(f"{sp.name}{n}" for sp, n in req.species)[:60]
        cur = self.state.molecule
        cur_name = cur.name if cur is not None else None

        pot_sha = self.ff_view.potential.currentData() if (self.ff_view and req.ff_version == "potential") else None
        if req.ff_version == "potential" and not pot_sha:
            set_status(self.pack_status, "warning", "Choose a potential first (Force Field, Potential Manager…).")
            return

        def work(report, cancelled):
            if req.ff_version == "potential":         # pack the molecules as they are, then the potential types the box
                from molforge.core.ff import plugins
                from molforge.core.potentials import get
                report("Packing with Packmol…")
                r = pack([PackSpec(s.copy(), n) for s, n in req.species], density_g_cm3=req.density,
                         box_length=req.edge, tolerance=req.tolerance, seed=req.seed, name=name, workdir=wd)
                issues = plugins.get("potential").assign(r.system, get(pot_sha))
                errs = [m for sev, m in issues if sev == "error"]
                if errs:
                    raise RuntimeError(errs[0])
                return r
            type_species([sp for sp, _ in req.species], req.ff_version, req.charge_method, allow, allow_eq, ffwd,
                         confirm, report)
            # the project keeps every species for the next box and on reopening; never over another molecule's file
            for s, _ in req.species:
                if proj is not None and s.name != cur_name and not proj.path("structures", f"{s.name}.cjson").exists():
                    write_cjson(s, proj.path("structures", f"{s.name}.cjson"))
            report("Packing with Packmol…")
            return pack(req.specs(), density_g_cm3=req.density, box_length=req.edge, tolerance=req.tolerance,
                        seed=req.seed, name=name, workdir=wd)

        def done(r):
            self.state.box = r.system
            self.state.box_info = {"count": sum(n for _, n in req.species), "density": r.density_g_cm3,
                                   "box_length": r.box_length, "min_d": r.min_distance,
                                   "species": [[sp.name, n] for sp, n in req.species],
                                   "pack": dict(self.pack_settings)}
            self.state.box_changed.emit()
            self.show_box.setChecked(True)
            self._update_summary()
            set_status(self.pack_status, "ok", f"Packed: edge {r.box_length:.2f} Å, {r.density_g_cm3:.3f} g/cm³, "
                                               f"closest molecules {r.min_distance:.2f} Å apart (PBC)")
            self.status.emit(f"Packed {what}")

        def failed(m):
            first = m.splitlines()[0]
            if "stopped at the cost estimate" in m:
                first = "Not packed: the charge calculation was not started."
            set_status(self.pack_status, "error", first)

        set_status(self.pack_status, "info", "Packing…" if not req.untyped else
                   f"Typing {', '.join(req.untyped)}, then packing…")
        return self.tasks.start(work, f"Pack {what}", lambda m: set_status(self.pack_status, "info", str(m)[:200]),
                                done, failed)

    def _update_summary(self):
        if self._species or self._unsaved:
            self.box_summary.setText(" + ".join([f"{n} × {sp.name}" for sp, n in self._species]
                                                + [f"{n} × {nm} (its molecule is not saved in this project)"
                                                   for nm, n in self._unsaved]))
        elif self.state.molecule is not None and self.state.molecule.n_atoms and \
                not self.state.molecule.meta.get("crosslink"):          # a network is never packed again
            self.box_summary.setText(f"Pack Box… starts with {self.state.molecule.name}; add more species there.")
        else:
            self.box_summary.setText("No species yet.")

    def _restore_species(self):
        """The species of the restored box, from the molecules saved in the project."""
        from molforge.core.io.cjson import read_cjson
        i, proj = self.state.box_info, self.state.project
        self._species, self._unsaved = [], []
        for nm, n in (i.get("species") or []) if proj else []:
            p = proj.path("structures", f"{nm}.cjson")
            try:
                self._species.append((read_cjson(p), int(n)))
            except Exception:                         # missing or unreadable: named, never replaced by another
                self._unsaved.append((nm, int(n)))
        self.pack_settings.update(i.get("pack") or {})
        if "density" in i and "pack" not in i:
            self.pack_settings["density"] = float(i["density"])
        if "species" not in i and i.get("count") and self.state.molecule is not None:
            self._species = [(self.state.molecule.copy(), int(i["count"]))]   # a one-species box saved before
            # the species were recorded (2026-12-05: an interface's water was shown as 800 × the open slab)
        self._update_summary()

    # ---- other ways in: files, the 2D sketcher, drawing
    def _adopt(self, s: System, what: str):
        self.state.set_molecule(s)
        self._set_name(s.name, s.meta.get("smiles", ""))
        self.smiles.setText(s.meta.get("smiles", ""))
        self.energy_curve.setData([], [])
        set_status(self.opt_status, "info", what)
        self.status.emit(what)

    def import_file(self, path: str | None = None, accept: bool | None = None):
        """Import a structure file. ``accept``: for scripted use, take the dialog's default answer."""
        if path is None:
            path, _ = QFileDialog.getOpenFileName(self, "Import Structure", "", im.file_filter())
            if not path:
                return None
        d = ImportDialog(path, self)
        if accept is None:
            if d.exec() != ImportDialog.DialogCode.Accepted:
                return d
        elif not accept or d.result is None:
            return d
        s = d.system()
        r = d.result
        self._adopt(s, f"Imported {s.n_atoms} atoms from {Path(path).name}"
                       + (f" ({len(r.molecules)} molecules)" if len(r.molecules) > 1 and s is r.combined else ""))
        return d

    # ---- class II structures, INTERFACE FF models, interfaces (ADR-0022 step 4)
    def _adopt_typed(self, res, what: str):
        s = res.system
        self._adopt(s, what)
        self.state.typing = res              # set_molecule cleared it: the structure comes typed
        self.state.typing_changed.emit()
        if not res.ok:
            first = next(i for i in res.issues if i.severity == "error")
            set_status(self.opt_status, "warning", f"{what}; {first.message} (Force Field shows every issue)")

    def import_typed(self, path: str | None = None, plugin_id: str | None = None):
        """A typed .car/.mdf pair (Materials Studio, an IFF model), with its own types and charges."""
        from .interface import TypedImportDialog, import_typed
        if path is None:
            path, _ = QFileDialog.getOpenFileName(self, "Import Typed Structure", "", "Materials Studio (*.car)")
            if not path:
                return None
        if plugin_id is None:
            d = TypedImportDialog(path, self)
            if d.exec() != TypedImportDialog.DialogCode.Accepted:
                return None
            plugin_id = d.ff.currentData()
        try:
            res = import_typed(path, plugin_id)
        except Exception as e:               # shown to the user
            set_status(self.opt_status, "error", f"{Path(path).name}: {str(e).splitlines()[0]}")
            return None
        self._adopt_typed(res, f"Imported {res.system.n_atoms} typed atoms from {Path(path).name}")
        return res

    def import_ligpargen(self, folder: str | None = None, allow: bool | None = None):
        """A folder of LigParGen output made anywhere (its web server, a colleague's install), as a typed OPLS-AA
        molecule. Terms BOSS estimated, or that cannot be checked here, are imported only if the user says so."""
        from molforge.core.ff.plugins.ligpargen import import_folder
        if folder is None:
            folder = QFileDialog.getExistingDirectory(self, "Import LigParGen Output (the folder with its files)")
            if not folder:
                return None
        try:
            res = import_folder(folder, allow_analogs=bool(allow))
            if not res.ok and allow is None and res.analog_terms and all(
                    i.fix for i in res.issues if i.severity == "error"):
                first = next(i for i in res.issues if i.severity == "error")
                m = QMessageBox(self)
                m.setIcon(QMessageBox.Icon.Question)
                m.setWindowTitle("Import LigParGen Output")
                m.setText(first.message)
                m.setInformativeText("Import them anyway? They are labelled in every file MolForge writes.")
                yes = m.addButton("Import, Labelled", QMessageBox.ButtonRole.AcceptRole)
                m.addButton(QMessageBox.StandardButton.Cancel)
                m.exec()
                if m.clickedButton() is not yes:
                    return None
                res = import_folder(folder, allow_analogs=True)
        except Exception as e:               # shown to the user
            set_status(self.opt_status, "error", f"{Path(folder).name}: {str(e).splitlines()[0]}")
            return None
        self._adopt_typed(res, f"Imported {res.system.n_atoms} atoms typed by LigParGen from {Path(folder).name}")
        return res

    def open_iff_model(self, model: str | None = None, reps=(1, 1, 1)):
        """A structure of INTERFACE FF's model database, typed and charged by its authors."""
        from molforge.core.ff import plugins

        from .interface import IffModelDialog
        if model is None:
            d = IffModelDialog(self)
            if d.exec() != IffModelDialog.DialogCode.Accepted or d.model() is None:
                return None
            model, reps = d.model(), d.repeats()
        try:
            res = plugins.get("pcff_iff").load_model(model, reps=reps)
        except Exception as e:               # shown to the user
            set_status(self.opt_status, "error", f"{model}: {str(e).splitlines()[0]}")
            return None
        res.system.meta["typed_from"] = "car"
        res.system.meta["source_file"] = model
        res.system.name = Path(model).name if tuple(reps) == (1, 1, 1) else f"{Path(model).name}_{'x'.join(map(str, reps))}"
        self._adopt_typed(res, f"INTERFACE FF model {model}" + (f" ({'×'.join(map(str, reps))})"
                                                                if tuple(reps) != (1, 1, 1) else ""))
        return res

    # ---- crystals and surfaces (ADR-0035)
    def _ff_choice(self):
        if self.ff_view is None:
            return "gaff2", "resp", False, True
        return (self.ff_view.plugin_id(), self.ff_view.charge.currentData(), self.ff_view.allow.isChecked(),
                self.ff_view.allow_eq.isChecked())

    def _type_and_place(self, what: str, sp, place, adopt_text: str):
        """Type a molecular crystal's (or slab's) species in the background with the Force Field page's choice, then
        ``place(typed)`` gives the typed structure, which becomes the molecule (periodic, typed)."""
        from .forcefield import CostConfirm
        ff, charge, allow, allow_eq = self._ff_choice()
        proj = self.state.project
        ffwd = proj.path(".molforge", "cache", "ff") if proj else None
        confirm = CostConfirm(self)
        mols = [m.copy() for m in sp.molecules]

        def work(report, cancelled):
            res = type_species(mols, ff, charge, allow, allow_eq, ffwd, confirm, report)
            out = place(mols)
            return out, next((r for r in res if r is not None), None)

        def done(r):
            out, res = r
            if res is not None:
                res.system = out
                self._adopt_typed(res, adopt_text)
            else:
                self._adopt(out, adopt_text)
            from molforge.core.ff.nonbonded import narrow_cell
            warn = narrow_cell(out)
            if warn:
                set_status(self.pack_status, "warning", f"{out.name}: {warn[0].upper()}{warn[1:]} (the Crystal "
                                                        "dialog's repeats).")
            else:
                set_status(self.pack_status, "ok", f"{out.name}: {out.n_atoms} atoms, its own cell. Build › Use "
                                                   "Structure as Box, or Build Interface… for a slab.")

        def failed(m):
            set_status(self.opt_status, "error", m.splitlines()[0])

        set_status(self.opt_status, "info", f"Typing {', '.join(m.name for m in mols)} ({ff.upper()}, {charge}), "
                                            f"then placing {what}…")
        return self.tasks.start(work, f"Type {what}", lambda m: set_status(self.opt_status, "info", str(m)[:200]),
                                done, failed)

    def open_crystal(self, path: str | None = None, values: dict | None = None):
        """Build › Crystal…: a crystal from a file, its cell chosen in the dialog. A molecular crystal's species are
        typed with the Force Field page's choice and put back at their places; another solid comes in untyped.
        ``values``: for scripted use, the dialog's settings (``CrystalDialog.values``), accepted as they are."""
        from .crystal import CrystalDialog
        d = CrystalDialog(self, path)
        if values:
            if values.get("cell"):
                d.cell.setCurrentIndex(max(0, d.cell.findData(values["cell"])))
            if values.get("orthogonal"):
                d.strain.setValue(100.0 * values.get("max_strain", 0.02))
                d.ortho.setChecked(True)
            for sp, n in zip(d.reps, values.get("repeats", (1, 1, 1))):
                sp.setValue(int(n))
        elif d.exec() != CrystalDialog.DialogCode.Accepted:
            return d
        cr = d.crystal()
        if cr is None:
            return d
        self._crystal = cr
        mols = cr.molecules()
        if cr.kind in ("molecular", "ionic") and any(len(g) > 1 for g in mols):
            from molforge.core.build import crystal as cx
            try:
                sp = cr.species()
            except cx.CrystalError as e:
                set_status(self.opt_status, "error", str(e).splitlines()[0])
                return d
            if sp.problems:
                set_status(self.opt_status, "error", f"{cr.name}: {sp.problems[0]}")
                return d
            self._type_and_place(f"{len(mols)} molecules in the crystal", sp,
                                 lambda typed: cx.assemble(cr, sp, typed, name=cr.name),
                                 f"Crystal {cr.name}: {cr.formula()}, {cr.space_group()}, {len(mols)} molecules")
        else:
            s = cr.system()
            self._adopt(s, f"Crystal {cr.name}: {cr.formula()}, {cr.space_group()}, a {cr.kind} solid: give it a "
                           "force field that covers it (Force Field)")
        return d

    def cleave_surface(self, values: dict | None = None, crystal=None):
        """Build › Cleave Surface…: a slab of the last crystal opened (Build › Crystal…), or of a crystal file chosen
        now. ``values``: for scripted use (``CleaveDialog.values``)."""
        from molforge.core.build import cleave as cl

        from .crystal import CleaveDialog, crystal_file_dialog
        cr = crystal or getattr(self, "_crystal", None)
        if cr is None:
            path = crystal_file_dialog(self)
            if not path:
                return None
            from molforge.core.build import crystal as cx
            try:
                cr = cx.read_crystal(path)
            except cx.CrystalError as e:
                set_status(self.opt_status, "error", str(e).splitlines()[0])
                return None
            self._crystal = cr
        d = CleaveDialog(cr, self)
        if values:
            for sp, n in zip(d.hkl, values["hkl"]):
                sp.setValue(int(n))
            d.layers.setValue(int(values.get("layers", 3)))
            d.vacuum.setValue(float(values.get("vacuum", 30.0)))
            for sp, n in zip(d.reps, values.get("repeats", (1, 1))):
                sp.setValue(int(n))
            d.symmetric.setChecked(bool(values.get("symmetric", True)))
            if d.find_terminations() is None:
                return d
            d.table.selectRow(int(values.get("termination", 0)))
        elif d.exec() != CleaveDialog.DialogCode.Accepted:
            return d
        v = d.values()
        try:
            slab, rep = cl.cleave(cr, v["hkl"], v["termination"], layers=v["layers"], vacuum=v["vacuum"],
                                  repeats=v["repeats"], symmetric=v["symmetric"], rectangular=v["rectangular"],
                                  terms=d.terms)
        except Exception as e:                   # shown to the user
            set_status(self.opt_status, "error", str(e).splitlines()[0])
            return d
        hkl = "".join(str(x) for x in v["hkl"])
        text = (f"({hkl}) slab of {cr.name}: {slab.n_atoms} atoms, {rep['thickness_A']:.1f} Å thick, "
                f"{rep['area_nm2']:.2f} nm², termination {v['termination'] + 1}"
                + (f", polar ({rep['termination']['dipole_D_nm2']:+.1f} D/nm²)" if rep["termination"]["polar"] else ""))
        if d.terms.route == "molecular":
            sp = d.terms.info["species"]
            self._type_and_place(f"the ({hkl}) slab", sp, lambda typed: cl.assemble_slab(slab, sp, typed), text)
        else:
            self._adopt(slab, text + ": give it a force field that covers it (Force Field)")
        return d

    def carbon_nanostructure(self, values: dict | None = None):
        """Build › Carbon Nanostructure…: graphene, graphite or a nanotube (ADR-0037), typed GAFF2 ``ca`` at charge 0
        with the accepted improper analog. ``values``: for scripted use (``CarbonDialog.values``)."""
        from molforge.core.build import carbon as cb

        from .carbon import CarbonDialog, build
        d = CarbonDialog(self)
        if values:
            k = d.kind.findData(values["kind"])
            d.kind.setCurrentIndex(k)
            for sp, n in zip(d.reps, values.get("repeats", (6, 10))):
                sp.setValue(int(n))
            d.layers.setValue(int(values.get("layers", 4)))
            for sp, n in zip(d.chi, values.get("chirality", (10, 10))):
                sp.setValue(int(n))
            d.walls.setValue(int(values.get("walls", 3)))
            d.cells.setValue(int(values.get("cells", 4)))
            if "vacuum" in values:
                d.vacuum.setValue(float(values["vacuum"]))
            if not d.ok.isEnabled():
                return d
        elif d.exec() != CarbonDialog.DialogCode.Accepted:
            return d
        try:
            s = build(d.values())
            proj = self.state.project
            res = cb.type_carbon(s, workdir=proj.path(".molforge", "cache", "ff", "carbon") if proj else None)
        except Exception as e:                       # shown to the user
            set_status(self.opt_status, "error", str(e).splitlines()[0])
            return d
        m = s.meta["carbon"]
        self._adopt_typed(res, f"{m['kind'].capitalize()}: {s.n_atoms} atoms, typed GAFF2 ca, charge 0 "
                               "(ca-ca-ca-ca improper: parmchk2 analog, labelled)")
        return d

    def stack_layers(self, slabs: list | None = None, values: dict | None = None):
        """Build › Stack Layers…: slabs (the project's saved slabs, the open one first if it is a slab) stacked along
        z with matched lateral cells. ``slabs``/``values``: for scripted use, accepted as they are."""
        from molforge.core.build import layers as ly
        from molforge.core.io.cjson import read_cjson

        from .crystal import StackDialog, project_slabs
        if slabs is None:
            slabs = []
            cur = self.state.molecule
            if cur is not None and cur.cell is not None and cur.meta.get("slab"):
                slabs.append(cur)
            for p in project_slabs(self.state.project):
                if cur is not None and p.stem == cur.name:
                    continue
                try:
                    slabs.append(read_cjson(p))
                except Exception:                    # unreadable: not offered
                    pass
        d = StackDialog(slabs, self)
        if values:
            d.gap.setValue(float(values.get("gap", 3.0)))
            d.vacuum.setValue(float(values.get("vacuum", 30.0)))
            d.strain.setValue(100.0 * float(values.get("max_strain", 0.02)))
            d.cells.setValue(int(values.get("max_cells", 12)))
            if not d.find_matches():
                return d
            d.table.setCurrentRow(int(values.get("match", 0)))
        elif d.exec() != StackDialog.DialogCode.Accepted:
            return d
        v = d.values()
        try:
            r = ly.stack(d.slabs(), d.matches[v["match"]], gaps=v["gap"], vacuum=v["vacuum"])
        except Exception as e:                       # shown to the user
            set_status(self.opt_status, "error", str(e).splitlines()[0])
            return d
        s = r.system
        self._adopt(s, f"Stack of {len(d.slabs())} slabs: {s.n_atoms} atoms, {s.meta['layers']['area_nm2']:.2f} nm²"
                       + ("; " + "; ".join(r.notes) if r.notes else ""))
        return d

    def use_as_box(self):
        """A periodic typed structure (a crystal, a slab, an IFF model) is its own simulation box."""
        s = self.state.molecule
        if s is None or s.cell is None:
            set_status(self.pack_status, "warning", "Only a periodic structure (one with a cell) is its own box.")
            return None
        if not is_typed(s):
            set_status(self.pack_status, "warning", "Assign its force field first (Force Field).")
            return None
        self.state.box = s.copy()
        self.state.box_info = {"count": 1, "species": [[s.name, 1]], "periodic_structure": True}
        self.state.box_changed.emit()
        self.show_box.setChecked(True)
        set_status(self.pack_status, "ok", f"{s.name} is the box ({s.n_atoms} atoms, its own cell)")
        self.status.emit(f"{s.name} used as the box")
        return self.state.box

    def build_interface(self, values: dict | None = None):
        """Molecules packed against a slab (Build Interface…): the open periodic slab, cellulose Iβ cut from a
        prepared file (ADR-0032), or graphite (001) accepted by a carbon check (ADR-0037); with either of the last two
        the new molecules are typed with GAFF2."""
        from molforge.core.build.interface import build_interface
        from molforge.core.build.packmol import PackSpec
        from molforge.core.ff import plugins

        from .interface import InterfaceDialog, ox_charges_file, prepared_carbon, prepared_cellulose
        slab = self.state.molecule
        if slab is not None and (slab.cell is None or not is_typed(slab)):
            slab = None
        pid = plugins.plugin_id_of(slab) if slab is not None else None
        if values is None:
            d = InterfaceDialog(slab, plugins.get(pid).name if pid else "", self,
                                prepared=prepared_cellulose(self.state.project),
                                carbon=prepared_carbon(self.state.project),
                                ox_charges=ox_charges_file(self.state.project))
            if d.exec() != InterfaceDialog.DialogCode.Accepted:
                return None
            values = d.values()
        cel = values.get("surface") == "cellulose"
        gra = values.get("surface") == "graphite"
        if gra:
            gspec = values.get("graphite") or {}
            if not gspec.get("model"):
                set_status(self.pack_status, "warning", "Choose a carbon check file (Build Interface…, Surface).")
                return None
            ox = gspec.get("oxidation")
            if ox is not None and not ox.get("densities"):
                set_status(self.pack_status, "warning", "Oxidised graphite: set a density above zero for at least one "
                                                        "group, or clear Oxidise both outer sheets.")
                return None
            pid, name = "gaff2", "graphite"
        elif cel:
            spec = values.get("cellulose") or {}
            if not spec.get("model"):
                set_status(self.pack_status, "warning", "Choose a prepared cellulose file (Build Interface…, Surface).")
                return None
            pid, name = "gaff2", "cellulose"
        else:
            if slab is None:
                set_status(self.pack_status, "warning", "Open a typed periodic slab first (for example Build, "
                                                        "INTERFACE FF Model…, a silica or clay surface), or choose "
                                                        "cellulose Iβ or graphite as the surface.")
                return None
            if pid == "potential":
                set_status(self.pack_status, "warning", "An interface with an ML potential: build the box with a force "
                                                        "field's slab, or pack the molecules and assign the potential.")
                return None
            name = slab.name
        proj = self.state.project
        wd = proj.path(".molforge", "cache", "interface") if proj else None
        ffwd = proj.path(".molforge", "cache", "ff") if proj else None
        charge = plugins.get(pid).default_charge_method()
        built = {}

        def work(report, cancelled):
            from molforge.core import workflow as wf
            surface = slab
            if gra:
                ox = gspec.get("oxidation")
                extra = {}
                if ox:
                    from molforge.core.ff.plugins.carbon import oxidation_spec
                    report("Placing the groups on both outer sheets and typing them…")
                    extra = {"oxidation": oxidation_spec(ox["densities"], ox["seed"], ox["charges_file"])}
                else:
                    report(f"Building the graphite slab from {Path(gspec['model']).name}…")
                surface = plugins.get("gaff2_carbon").load_model(gspec["model"], tuple(gspec["reps"]),
                                                                 **extra).system
            elif cel:
                report(f"Cutting the cellulose slab ({spec['face']}) from {Path(spec['model']).name}…")
                surface = plugins.get("gaff2_cellulose").load_model(spec["model"], tuple(spec["reps"]),
                                                                    face=spec["face"],
                                                                    charge_set=spec.get("charge_set")).system
            built["slab"] = surface
            mol = from_smiles(values["smiles"], values["name"])
            report(f"Typing {mol.name} with {plugins.get(pid).name}…")
            res = wf.parametrize(mol, charge, version=pid, log=report, workdir=ffwd)
            if not res.ok:
                first = next(i for i in res.issues if i.severity == "error")
                raise RuntimeError(f"{mol.name}: {first.message}")
            report("Packing against the slab…")
            return build_interface(surface, [PackSpec(mol, values["count"])], density_g_cm3=values["density"],
                                   thickness=values["thickness"], gap=values["gap"],
                                   allow_cleave=values["allow_cleave"] and not (cel or gra),
                                   name=f"{surface.name}_{values['name']}", workdir=wd)

        def done(r):
            surface = built["slab"]
            self.state.box = r.system
            self.state.box_info = {"count": values["count"], "species": [[values["name"], values["count"]]],
                                   "interface": r.system.meta["interface"]}
            self.state.box_changed.emit()
            self.show_box.setChecked(True)
            what = ((surface.meta.get("cellulose") or surface.meta.get("carbon") or {}).get("label")
                    or surface.name)
            set_status(self.pack_status, "ok", f"Interface: {values['count']} × {values['name']} against "
                                               f"{what}; layer {r.layer_thickness:.1f} Å at "
                                               f"{r.density_g_cm3:.3f} g/cm³, closest contact {r.min_distance:.2f} Å")
            self.status.emit(f"Built interface {r.system.name}")

        set_status(self.pack_status, "info", "Building the interface…")
        return self.tasks.start(work, f"Interface {name} + {values['name']}",
                                lambda m: set_status(self.pack_status, "info", str(m)[:200]), done,
                                lambda m: set_status(self.pack_status, "error", m.splitlines()[-1]))

    def sketch(self, accept_with=None):
        """The 2D sketcher. ``accept_with``: a molfile to use as if drawn (scripted use and tests)."""
        name = (self.name.text().strip() if self._name_typed else "") or "sketch"
        if accept_with is not None:
            from molforge.core.build.rdkit_bridge import from_molblock
            s = from_molblock(accept_with, name)
        else:
            d = SketcherDialog(self, name=name)
            if self.smiles.text().strip():
                d.set_molecule(self.smiles.text().strip())
            if d.exec() != SketcherDialog.DialogCode.Accepted or d.system is None:
                return None
            s = d.system
        smi = s.meta.get("smiles", "")
        s.name = self._name_for(smi, formula_name(smi) if smi else "sketch")
        self._adopt(s, f"Built {s.n_atoms} atoms from the 2D sketch ({s.meta.get('smiles', '')}). Optimise next.")
        return s

    def new_drawing(self):
        self._adopt(System(self._name_for("", "drawing")), "Draw: click to place atoms.")
        self.drawbar.draw.setChecked(True)
        self._mode("draw")

    def _mode(self, mode: str):
        self.viewport.set_mode(mode)
        if mode == "draw" and self.state.molecule is not None:
            self.show_mol.setChecked(True)
            self.stack.setCurrentWidget(self.viewport)

    def _controller(self) -> DrawController | None:
        if self.state.molecule is None or self.state.undo is None:
            return None
        if self._ctl is None or self._ctl.ed.undo is not self.state.undo:
            self._ctl = DrawController(Editor(self.state.undo))
        self._ctl.element = self.drawbar.z()
        self._ctl.order = float(self.drawbar.order.currentData())
        self._ctl.auto_h = self.drawbar.auto_h.isChecked()
        return self._ctl

    def _edited(self, what: str):
        if not what:
            return
        self.state.typing = None                     # the force field no longer fits the drawing
        self.state.typing_changed.emit()
        self.state.molecule_changed.emit()
        set_status(self.opt_status, "info", f"Draw: {what}. Clean Up or Optimize when done.")

    def _draw_press(self, raw):
        c = self._controller()
        if c is not None and self._pending_fragment is None:
            c.press(to_hit(c.ed, raw))

    def _draw_release(self, raw, moved=False):
        c = self._controller()
        if c is None:
            return
        hit = to_hit(c.ed, raw)
        try:
            if self._pending_fragment is not None:
                name, self._pending_fragment = self._pending_fragment, None
                self.drawbar.reset_fragment()
                if hit.kind == "atom":
                    c.ed.insert_fragment(name, at_uid=hit.uid)
                else:
                    c.ed.insert_fragment(name, position=hit.point if hit.kind == "empty" else None)
                self._edited(f"{name} inserted")
                return
            self._edited(c.release(hit))
        except EditError as e:
            set_status(self.opt_status, "warning", str(e))

    def _draw_delete(self, raw):
        c = self._controller()
        if c is not None:
            self._edited(c.delete(to_hit(c.ed, raw)))

    def _fragment_chosen(self, name: str):
        if self.state.molecule is None:
            self.new_drawing()
        self._pending_fragment = name
        self.drawbar.draw.setChecked(True)
        self._mode("draw")
        set_status(self.opt_status, "info", f"Click an atom to attach {name} in place of a hydrogen, or empty space "
                                            "to place it.")

    def add_hydrogens(self):
        c = self._controller()
        if c is None:
            return
        added, removed = c.ed.adjust_hydrogens()
        self._edited(f"{added} hydrogens added, {removed} removed" if added or removed else "")
        if not added and not removed:
            set_status(self.opt_status, "info", "Hydrogens already match the bonds.")

    def clean_up(self):
        c = self._controller()
        if c is None:
            return
        try:
            r = c.ed.clean_up()
        except EditError as e:
            set_status(self.opt_status, "warning", str(e))
            return
        self.state.molecule_changed.emit()
        if r:
            set_status(self.opt_status, "ok", f"Cleaned up with {r['force_field']}: "
                                              f"{r['energy_start']:.1f} → {r['energy']:.1f} {r['unit']}")

    def _box_is_network(self):
        """A cured network (built here or imported from a cluster job) replaces the packed box: the panels say so
        instead of still describing the species packed before (2026-11-21)."""
        box = self.state.box
        if box is None or not box.meta.get("crosslink"):
            return
        self._species, self._unsaved = [], []
        self._update_summary()
        set_status(self.pack_status, "info", f"The box is the cured network ({box.n_atoms} atoms). Pack Box… "
                                             "packs a new box from molecules instead.")
        set_status(self.opt_status, "", "")

    def _restored(self, st):
        i = self.state.box_info
        if self.state.box is not None:
            self.show_box.setChecked(True)
            self._restore_species()
            set_status(self.pack_status, "ok", f"Restored box: {self.state.box.n_atoms} atoms"
                       + (f", {i['box_length']:.2f} Å" if "box_length" in i else ""))
        if self.state.molecule is not None:
            o = self.state.molecule.meta.get("optimisation")
            if o:
                set_status(self.opt_status, "ok" if o.get("converged") else "warning",
                           f"Restored · {o['force_field']} E = {o['energy']:.3f} {o['unit']}")
            else:
                set_status(self.opt_status, "info", f"Restored {self.state.molecule.name}")
            self._set_name(self.state.molecule.name, self.state.molecule.meta.get("smiles", ""))
        self._box_is_network()

    # ---- view
    def _update_enabled(self):
        self._update_summary()

    def refresh_view(self):
        s = self.state.molecule
        box = self.state.box
        self.show_box.setEnabled(box is not None)
        self._update_summary()
        if s is None:
            self.stack.setCurrentWidget(self.empty)
            self.props.setText("No molecule yet.")
            return
        self.stack.setCurrentWidget(self.viewport)
        draw = self.viewport.mode == "draw"
        if self.show_box.isChecked() and box is not None and not draw:
            self.viewport.show_system(box.elements, box.positions, box.topology["bonds"]["atoms"],
                                      box.cell.matrix, box.cell.origin)
        else:
            # while drawing, keep the camera where the user put it
            self.viewport.show_system(s.elements, s.positions, s.topology["bonds"]["atoms"],
                                      cell=s.cell.matrix if s.cell is not None else None,
                                      cell_origin=s.cell.origin if s.cell is not None else None,
                                      reset_camera=not draw or s.n_atoms <= 1)
        from molforge.core.model.elements import hill_formula
        formula = hill_formula(s.atoms["element"], s.atoms.get("formal_charge")) if s.n_atoms else "empty"
        smi = s.meta.get("smiles", "")
        # 2026-11-27: a polymer chain's SMILES is one unbreakable word that widened the whole inspector: it may break
        # every 16 characters here (zero-width spaces), a long one is cut, and the tooltip has it whole
        short = smi if len(smi) <= 120 else smi[:117] + "…"
        short = "​".join(short[k:k + 16] for k in range(0, len(short), 16))
        self.props.setWordWrap(True)
        self.props.setText(f"{s.name} · {formula}\n{s.n_atoms} atoms · {s.n_bonds} bonds · "
                           f"{s.total_mass_amu():.2f} g/mol\nSMILES: {short}")
        self.props.setToolTip(smi)


def type_species(systems, ff_version: str, charge_method: str, allow: bool, allow_eq: bool, ffwd, confirm, report):
    """Type and charge each untyped species in place (Pack Box, and a molecular crystal's or slab's species): GAFF2 or
    GAFF typed then charged, another plugin in one step. Returns the TypingResults (None for species typed before)."""
    from molforge.core.build import polymer as pm
    from molforge.core.ff import charges as ch
    from molforge.core.ff.gaff import assign_gaff
    from molforge.core.session import typing_to_dict
    out = []
    for s in systems:
        if is_typed(s):
            out.append(None)
            continue
        if pm.chain_of(s) is not None:
            raise RuntimeError(f"{s.name} is a polymer chain: give it its force field on the Force Field "
                               "page first (it is typed from a three-unit oligomer).")
        report(f"Typing {s.name} ({ff_version.upper()})…")
        if ff_version in ("gaff2", "gaff"):
            res = assign_gaff(s, ff_version, allow_analogs=allow, workdir=ffwd, allow_equivalents=allow_eq)
        elif ff_version == "potential":
            raise RuntimeError(f"{s.name}: an ML potential types a box by its elements: pack first, then "
                               "assign the potential to the box (Force Field)")
        else:                         # another plugin types and charges in one step (ADR-0022)
            from molforge.core import workflow as wf
            res = wf.parametrize(s, charge_method, allow_analogs=allow, version=ff_version,
                                 log=report, workdir=ffwd, confirm=confirm)
        if not res.ok:
            first = next(i for i in res.issues if i.severity == "error")
            raise RuntimeError(f"{s.name}: {first.message} Open it on the Force Field page to review it or "
                               "opt in to labelled analog parameters.")
        if ff_version in ("gaff2", "gaff"):
            report(f"Charges for {s.name}…")
            ch.apply(s, ch.compute(s, charge_method, workdir=ffwd, log=report, confirm=confirm))
        s.meta["typing_result"] = typing_to_dict(res)
        out.append(res)
    return out
