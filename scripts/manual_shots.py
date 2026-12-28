"""Screenshots for the user manual (docs/manual/img), taken from the real MolForge window.

  .venv\\Scripts\\python.exe scripts\\manual_shots.py [--project C:\\MolForge\\manual\\my_first_project] [--part 1]

Part 4 (force fields and charges) follows docs/manual/04-force-fields.md: methyl acetate typed strictly (its one
analog improper refused), Apply Suggested Opt-in with RESP, the cost question for a larger molecule (shown from a real
estimate, no QM is run) and the Export QM Job Bundle form (not exported).

Part 5 (boxes) follows docs/manual/05-boxes.md: the Pack Box dialog on RESP ethanol and TIP3P water (the
typed ethanol of part 1's project), a GAFF2 + OPLS-AA mixture refused, and the packed box.

Part 4b (other force fields, interfaces and ML potentials) follows §4.11-4.13 of the same chapter: PCFF on ethanol, the
INTERFACE FF model list, a silica-water interface, the Potential Manager and the local ASE run form (not run).

Part 1 (getting started) follows docs/manual/01-getting-started.md: build ethanol, RESP charges, pack ethanol + water,
create the density protocol, run it here (shortened so the script finishes in minutes), analyze, then the cluster
steps with a made-up cluster "mycluster" (login.hpc.example.edu): the Add Cluster form, the Jobs page, a job bundle,
the This PC terminal and Import Results. Nothing connects anywhere: the profile is written directly, and the bundle's
job script is run on this PC by Git Bash with stand-ins for `module` and `srun`, as the cluster would run it.

Everything runs with its own MolForge settings folder (next to the project), so your clusters and keys are not used
and do not appear in the pictures. Re-run after a UI change to keep the manual's pictures current.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
IMG = ROOT / "docs" / "manual" / "img"


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", type=Path, default=Path(r"C:\MolForge\manual\my_first_project"))
    ap.add_argument("--npt-ps", type=float, default=10.0)
    ap.add_argument("--part", choices=("1", "2", "3", "4", "4b", "5", "6", "7", "8", "9", "10", "12", "13"), default="1",
                    help="the chapter whose pictures to take (4b: chapter 4, sections 4.11-4.13; 13: the example "
                         "projects, copied from MOLFORGE_EXAMPLES, default workspace/examples; MOLFORGE_SHOTS=a,b "
                         "takes only those)")
    a = ap.parse_args()
    proj_dir = a.project
    if a.part == "13" and a.project == ap.get_default("project"):
        proj_dir = Path(r"C:\MolForge\manual\examples")
    if a.part not in ("2", "7", "8", "9", "13") and proj_dir.exists() and any(proj_dir.iterdir()):
        raise SystemExit(f"{proj_dir} is not empty; give an empty or new folder with --project")
    work = proj_dir.parent / (proj_dir.name + "_settings")
    from molforge.core.home import isolate
    isolate(work)                    # its own MolForge home, key folder and credential store (core.home)
    os.environ["MOLFORGE_OFFLINE"] = "1"
    IMG.mkdir(parents=True, exist_ok=True)

    from gui_demo import shot as _shot
    from gui_demo import wait
    from PySide6.QtCore import QPoint
    from PySide6.QtGui import QDesktopServices
    from PySide6.QtWidgets import QApplication

    QDesktopServices.openUrl = staticmethod(lambda url: True)        # no Explorer windows during the script
    from molforge.core.remote.profile import ClusterProfile, LammpsInstall
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    from molforge.gui.views import forcefield as ffv

    ffv.CostConfirm.__call__ = lambda self, est: True                # "Run Here" on the cost question

    ClusterProfile(alias="mycluster", host="login.hpc.example.edu", user="you", scheduler="slurm",
                   key_path="C:/Users/you/.ssh/molforge_mycluster_ed25519", workdir="/work/you/molforge",
                   partitions=[{"name": "workq", "default": True, "timelimit_min": 4320, "nodes": 100, "cpus": 64,
                                "gpus_per_node": 0},
                               {"name": "gpu", "timelimit_min": 4320, "nodes": 8, "cpus": 64, "gpus_per_node": 4}],
                   lammps=LammpsInstall(module_lines=["module load lammps/29Aug2024"], exe="lmp", launcher="srun",
                                        version="29 Aug 2024 - Update 3", accelerators=["gpu", "omp"]),
                   qm_setup=["module load orca/6.0.1"]).save()

    app = QApplication(sys.argv)
    w = MainWindow(ThemeManager(app))
    w.resize(1440, 900)
    w.show()
    app.processEvents()
    B, F, P, J, A, C = w.views

    def shot(win, path):                                 # let the layout settle (button texts change with the page)
        for _ in range(5):
            app.processEvents()
        _shot(win, path)

    def grab(widget, name):
        app.processEvents()
        widget.grab().save(str(IMG / name))
        print("  ", name)

    parts = {"2": part2, "3": part3, "4": part4, "4b": part4b, "5": part5, "6": part6, "7": part7, "8": part8, "9": part9, "10": part10, "12": part12, "13": part13}
    if a.part in parts:
        return parts[a.part](app, w, proj_dir, shot, grab)

    print("1. New project")
    w.open_path(proj_dir, create=True)
    wait(app, w)
    shot(w, IMG / "gs-01-new-project.png")
    callouts(IMG / "gs-01-new-project.png", [
        _mark(w.rail_buttons[-1], w, 1, "below"), _mark(w.sub_lab, w, 2, "right"), _mark(w.search, w, 3, "end"),
        _mark(w.activity, w, 4, "below"), _mark(w.primary_btn, w, 5, "below"), _mark(w.path, w, 6, "inside"),
        _mark(B.empty, w, 7, "inside"), _mark(B.inspector, w, 8, "inside"), _mark(w.bottom, w, 9, "inside")])

    print("2. Build ethanol")
    B.smiles.setText("CCO")
    B.name.setText("ethanol")
    B.build()
    wait(app, w)
    B.optimize()
    wait(app, w)
    shot(w, IMG / "gs-02-build.png")
    callouts(IMG / "gs-02-build.png", [
        _mark(B.preset, w, 1, "end"), _mark(B.smiles, w, 2, "end"),
        _mark_at(B.name, w, 3, QPoint(B.name.width() - 12, B.name.height() // 2)),
        _mark_at(B.build_btn, w, 4, QPoint(B.build_btn.width() // 2, -9)),
        _mark_at(B.import_btn, w, 5, QPoint(B.import_btn.width() // 2, -9)),
        _mark_at(B.sketch_btn, w, 6, QPoint(B.sketch_btn.width() // 2, -9)),
        _mark(B.viewport, w, 7, "inside"), _mark(w.primary_btn, w, 8, "below"), _mark(B.energy_plot, w, 9, "inside"),
        _mark(B.opt_status, w, 10, "text")])

    print("3. Force field (RESP, this takes a few minutes)")
    w.set_module(1)
    F.charge.setCurrentIndex(F.charge.findData("resp"))
    F.primary()
    wait(app, w, 3600)
    shot(w, IMG / "gs-03-forcefield.png")
    callouts(IMG / "gs-03-forcefield.png", ff_page_marks(F, w, full=False))

    print("4. Pack Box")
    w.set_module(0)
    d = B.pack_dialog()
    d.add_tip3p()
    d.set_count("ethanol", 60)
    d.set_count("water", 150)
    d.resize(640, 620)
    d.show()
    grab(d, "gs-04-pack-dialog.png")
    callouts(IMG / "gs-04-pack-dialog.png", [
        _mark(d.table, d, 1, "inside"), _mark(d.add_btn, d, 2, "top"), _mark(d.remove_btn, d, 3, "top"),
        _mark(d.by_density, d, 4, "top"), _mark(d.by_edge, d, 5, "top"), _mark(d.tolerance, d, 6, "end"),
        _mark(d.seed, d, 7, "end"), _mark(d.ff_version, d, 8, "end"), _mark(d.charge, d, 9, "end"),
        _mark(d.summary, d, 10, "text"), _mark(d.pack_btn, d, 11, "left")])
    req, settings = d.values(), d.settings()
    d.close()
    B.start_pack(req, settings)
    wait(app, w)
    shot(w, IMG / "gs-05-box.png")
    callouts(IMG / "gs-05-box.png", [_mark(B.show_box, w, 1, "right"), _mark(B.viewport, w, 2, "inside"),
                                     _mark(B.pack_status, w, 3, "left")])

    print("5. Protocol")
    w.set_module(2)
    P.create_protocol()
    P.stage_list.setCurrentRow(2)                       # the NPT stage: its settings in the inspector
    P.validate()
    wait(app, w)
    shot(w, IMG / "gs-06-protocol.png")
    callouts(IMG / "gs-06-protocol.png", [
        _mark(P.stage_list, w, 1, "inside"), _mark(P.dispersion, w, 2, "top"), _mark(P.create_btn, w, 3, "end"),
        _mark(P.editor, w, 4, "inside"), _mark(P.insp, w, 5, "inside"), _mark(P.validation, w, 6, "text"),
        _mark(w.primary_btn, w, 7, "below")])
    st = w.state.protocol.stages()                      # shortened for the script; the manual says so
    st[1].params["steps"] = 2000
    st[2].params["steps"] = int(a.npt_ps * 1000)
    st[2].params["dump_every"] = 500
    P._regenerate()

    print("6. Run here (3 replicas)")
    w.set_module(3)
    J.primary()
    t0, mid = time.time(), False
    while w.tasks.running:
        app.processEvents()
        time.sleep(0.02)
        if not mid and time.time() - t0 > 8:
            w.set_module(3)
            shot(w, IMG / "gs-07-jobs-running.png")
            callouts(IMG / "gs-07-jobs-running.png", [
                _mark_at(J.t_plot, w, 1, QPoint(14, J.t_plot.height() - 14)),
                _mark_at(J.d_plot, w, 2, QPoint(14, J.d_plot.height() - 14)), _mark(J.log, w, 3, "inside"),
                _mark(J.table, w, 4, "bottom"), _mark(J.target, w, 5, "end"), _mark(J.accel["gpu"], w, 6, "left"),
                _mark(J.threads, w, 7, "right"), _mark(J.replicas, w, 8, "right"), _mark(J.cancel_btn, w, 9, "end"),
                _mark(w.primary_btn, w, 10, "below")])
            mid = True
    wait(app, w)

    print("7. Analyze")
    w.set_module(4)
    A.set_layout("one")
    A.slider.setValue(len(A.reader) - 1 if A.reader else 0)
    A.export()
    shot(w, IMG / "gs-08-analyze.png")
    pane = A.viewports.panes[A.viewports.active]
    callouts(IMG / "gs-08-analyze.png", [
        _mark(A.four_btn, w, 1, "top"), _mark(pane.viewport, w, 2, "inside"), _mark(A.play_btn, w, 3, "top"),
        _mark(A.frame_lab, w, 4, "top"), _mark_at(A.plot, w, 5, QPoint(14, A.plot.height() - 14)),
        _mark(A.dens, w, 6, "left"),
        _mark(w.primary_btn, w, 7, "below"), _mark(A.source_card, w, 8, "left")])

    print("8. Add Cluster form (filled, not connected)")
    from molforge.gui.remote_ui import AddClusterDialog
    ad = AddClusterDialog(w, w.tasks)
    ad.alias.setText("mycluster")
    ad.host.setText("login.hpc.example.edu")
    ad.user.setText("you")
    ad.resize(680, 560)
    ad.show()
    grab(ad, "gs-09-add-cluster.png")
    m = form_marks(ad, buttons=False)
    callouts(IMG / "gs-09-add-cluster.png", m + [_mark(ad.next_btn, ad, len(m) + 1, "top")])
    ad._go(1)
    grab(ad, "gs-10-add-cluster-auth.png")
    callouts(IMG / "gs-10-add-cluster-auth.png", [
        _mark(ad.auth_gen, ad, 1, "text"), _mark(ad.auth_imp, ad, 2, "text"), _mark(ad.auth_agent, ad, 3, "text"),
        _mark(ad.auth_pw, ad, 4, "text"), _mark(ad.key_path, ad, 5, "end"), _mark(ad.passphrase, ad, 6, "end"),
        _mark(ad.remember_pw, ad, 7, "text"), _mark(ad.next_btn, ad, 8, "top")])
    ad.close()

    print("9. Jobs page, cluster target, job bundle")
    w.set_module(3)
    J.reload_targets(select="mycluster")
    J.walltime.setValue(60)
    J.account.setText("hpc_alloc_A")                    # required: every job script names its allocation
    app.processEvents()
    shot(w, IMG / "gs-11-jobs-cluster.png")
    callouts(IMG / "gs-11-jobs-cluster.png", [
        _mark(J.target, w, 1, "end"), _mark(J.lammps_env, w, 2, "end"), _mark(J.partition, w, 3, "end"),
        _mark(J.nodes, w, 4, "end"), _mark(J.ntasks, w, 5, "end"), _mark(J.cpus, w, 6, "end"),
        _mark(J.gpus, w, 7, "end"), _mark(J.walltime, w, 8, "end"), _mark(J.account, w, 9, "end"),
        _mark(J.cluster_caps, w, 10, "left"), _mark(J.bundle_btn, w, 11, "end"), _mark(w.primary_btn, w, 12, "below"),
        _mark(J.refresh_btn, w, 13, "top"), _mark(J.fetch_btn, w, 14, "top")])
    before = {r["id"] for r in w.state.project.jobs()}
    J.export_bundle()
    wait(app, w)
    shot(w, IMG / "gs-12-bundle-exported.png")
    callouts(IMG / "gs-12-bundle-exported.png", [_mark(J.table, w, 1, "bottom"), _mark(J.run_status, w, 2, "left")])
    jid = next(r["id"] for r in w.state.project.jobs() if r["id"] not in before and r.get("profile"))

    print("10. This PC terminal")
    t = w.open_local_terminal(str(proj_dir))
    t0 = time.time()
    while not (t.shell is not None and t.shell.alive) and time.time() - t0 < 20:
        app.processEvents()
        time.sleep(0.05)
    time.sleep(2)
    t.send("export PS1='\\w $ '; clear; ls bundles\r")
    t0 = time.time()
    while time.time() - t0 < 4:
        app.processEvents()
        time.sleep(0.05)
    shot(w, IMG / "gs-13-terminal.png")
    callouts(IMG / "gs-13-terminal.png", [_tab_mark(w.bottom, w, w.bottom.currentIndex(), 1),
                                          _mark_at(w.bottom.currentWidget(), w, 2,
                                                   QPoint(w.bottom.currentWidget().width() // 2,
                                                          w.bottom.currentWidget().height() // 2))])
    w.terminals.close_all()
    w.bottom.setCurrentIndex(0)                         # back to the Log

    print("11. The bundle's job, run as the cluster would, then Import Results")
    from molforge.gui.localshell import find_shell
    kind, bash = find_shell()                            # Git Bash, never WSL's bash.exe
    if kind != "bash":
        raise SystemExit("the cluster stand-in needs Git Bash (Git for Windows)")
    from molforge.core import tools
    lmp = Path(str(getattr(tools.lammps(), "path", tools.lammps())))
    run_dir = work / "cluster_stand_in" / jid
    shutil.rmtree(run_dir, ignore_errors=True)
    shutil.copytree(proj_dir / "bundles" / jid, run_dir)
    stand_in = work / "cluster_stand_in" / "bin"          # srun as a program: job.slurm runs `timeout 120 srun ...`
    stand_in.mkdir(parents=True, exist_ok=True)
    (stand_in / "srun").write_bytes(
        ('#!/bin/bash\nwhile [ "${1#-}" != "$1" ]; do case "$1" in -n) shift 2;; *) shift;; esac; done\n'
         f'if [ "$1" = lmp ]; then shift; exec "$(cygpath -u "{lmp}")" "$@"; else exec "$@"; fi\n').encode())
    subprocess.run([bash, "-c", f'module() {{ :; }}; export -f module; export PATH="$(cygpath -u "{stand_in}"):$PATH"; '
                    f'cd "$(cygpath -u "{run_dir}")" && SLURM_SUBMIT_DIR="$PWD" bash job.slurm > slurm-1001.out 2>&1; '
                    'echo 1001 > .molforge_jobid'], timeout=3600)
    shutil.copytree(run_dir, proj_dir / "results" / jid, dirs_exist_ok=True)   # README step 4: copy back
    J.refresh_table()
    row = next(k for k in range(J.table.rowCount()) if J.table.item(k, 0).text() == jid)
    J.table.setCurrentCell(row, 0)
    J.import_selected()
    wait(app, w)
    w.set_module(3)
    shot(w, IMG / "gs-14-imported.png")
    m = [_mark(J.table, w, 1, "bottom"), _mark(J.fetch_btn, w, 2, "top")]
    if J.fetch_all_btn.isVisible():
        m.append(_mark(J.fetch_all_btn, w, 3, "top"))
    m += [_mark(J.import_btn, w, len(m) + 1, "top"), _mark(J.run_status, w, len(m) + 2, "left"),
          _mark_at(w.applog, w, len(m) + 3, QPoint(w.applog.width() - 60, w.applog.height() - 14))]
    callouts(IMG / "gs-14-imported.png", m)
    w.close()
    print("done; pictures in", IMG)
    return 0


def modal_grab(app, name, open_dialog, marks=None, width=None):
    """Open a modal dialog with ``open_dialog()``, save a picture of it and close it with Cancel. ``marks(d)``, when
    given, returns the numbered callouts (``_mark`` positions in ``d``)."""
    from PySide6.QtCore import QTimer

    def take():
        d = app.activeModalWidget()
        if d is None:
            QTimer.singleShot(200, take)
            return
        if width:
            d.resize(width, d.height())
        for _ in range(10):
            app.processEvents()
        d.grab().save(str(IMG / name))
        if marks is not None:
            callouts(IMG / name, marks(d))
        print("  ", name)
        d.reject() if hasattr(d, "reject") else d.close()

    QTimer.singleShot(600, take)
    open_dialog()


def callouts(path: Path, marks: list[tuple[int, int, int]]) -> None:
    """Numbered circles on a picture: ``marks`` = (x, y, number), the circle centred on (x, y). The manual's table
    under the picture says what each number is."""
    from PySide6.QtCore import QRectF, Qt
    from PySide6.QtGui import QColor, QFont, QImage, QPainter, QPen
    img = QImage(str(path))
    p = QPainter(img)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    f = QFont("Segoe UI", 9)
    f.setBold(True)
    p.setFont(f)
    for x, y, n in marks:
        r = QRectF(x - 11, y - 11, 22, 22)
        p.setPen(QPen(QColor("white"), 2))
        p.setBrush(QColor("#D9480F"))
        p.drawEllipse(r)
        p.setPen(QColor("white"))
        p.drawText(r, int(Qt.AlignmentFlag.AlignCenter), str(n))
    p.end()
    img.save(str(path))


def sketcher_shots(app, w, B, grab, settle):
    """§3.3: the 2D sketcher started from the SMILES field (numbered), a drawing with a stereocentre and charges, and
    the 3D molecule Use Molecule makes from it."""
    from molforge.gui.views.builder_input import SketcherDialog

    def ready(d, extra=50):
        t0 = time.time()
        while not d.ready and time.time() - t0 < 90:
            app.processEvents()
            time.sleep(0.05)
        if not d.ready:
            raise SystemExit("the 2D sketcher did not load (is Ketcher installed? molforge tools install ketcher)")
        settle(extra)

    print("bm-05: the 2D sketcher, started from the SMILES field (numbered)")
    d = SketcherDialog(B, "CCOC(C)=O", "ethyl_acetate")
    d.resize(1100, 760)
    d.show()
    ready(d)
    grab(d, "bm-05-sketcher.png")
    o = 11                                  # the web view's offset in the dialog
    callouts(IMG / "bm-05-sketcher.png", [        # positions from Ketcher's DOM (button titles), plus the offset
        (24 + o + 26, 102 + o, 1), (24 + o + 26, 134 + o, 2), (24 + o + 26, 176 + o, 3), (24 + o + 26, 208 + o, 4),
        (24 + o + 26, 240 + o, 5), (24 + o + 26, 288 + o, 6), (150 + o, 682 + o - 26, 7), (1052 + o - 28, 100 + o, 8),
        (1052 + o - 28, 402 + o, 9), (259 + o, 20 + o + 24, 10), (368 + o, 20 + o + 24, 11), (480 + o, 20 + o + 24, 12),
        (560 + o, 20 + o + 24, 13), (1040, 706, 14), (24 + o + 26, 378 + o, 15), (24 + o + 26, 537 + o, 16),
        (757 + o, 20 + o + 24, 17), (86 + o, 20 + o + 24, 18)])
    d.close()

    print("bm-06: a stereocentre and charges (zwitterionic L-alanine)")
    d = SketcherDialog(B, "C[C@@H](C(=O)[O-])[NH3+]", "alanine")
    d.resize(1100, 760)
    d.show()
    ready(d)
    d._js("window.ketcher.editor.zoom && window.ketcher.editor.zoom(1.6)")
    settle(30)
    grab(d, "bm-06-sketcher-stereo.png")

    print("bm-07: Use Molecule: the 3D molecule on the Build page")
    d.take()
    t0 = time.time()
    while d.result() == 0 and time.time() - t0 < 30:
        app.processEvents()
        time.sleep(0.05)
    molfile = d.molfile
    d.close()
    B.name.setText("alanine")
    B._name_typed = True
    B.smiles.setText("")
    B.sketch(accept_with=molfile)
    settle()


def _mark(widget, top, n, where="left"):
    """A callout position for ``widget`` in ``top``'s picture: left of it, right of it, near the right end inside it
    (``end``: clear of a combo's arrow), after its text (a label or a check box), or in a corner inside it."""
    from PySide6.QtCore import QPoint
    r = widget.rect()
    if where == "text":
        txt = widget.text().splitlines()[0] if widget.text() else ""
        x = widget.fontMetrics().horizontalAdvance(txt) + (40 if hasattr(widget, "isChecked") else 16)
        pt = QPoint(min(x, r.width() - 12), r.height() // 2)
    else:
        pt = {"left": QPoint(-14, r.height() // 2), "right": QPoint(r.width() + 14, r.height() // 2),
              "end": QPoint(r.width() - 44, r.height() // 2), "top": QPoint(r.width() // 2, -12),
              "inside": QPoint(r.width() - 16, 16), "bottom": QPoint(r.width() - 20, r.height() - 20),
              "below": QPoint(r.width() // 2, r.height() + 14)}[where]
    q = widget.mapTo(top, pt)
    dpr = top.devicePixelRatioF()
    return (int(q.x() * dpr), int(q.y() * dpr), n)


def _mark_at(widget, top, n, pt):
    """A callout at the point ``pt`` (a QPoint in ``widget``) of ``top``'s picture."""
    q = widget.mapTo(top, pt)
    dpr = top.devicePixelRatioF()
    return (int(q.x() * dpr), int(q.y() * dpr), n)


def _tab_mark(tabs, top, k, n):
    """A callout just right of tab ``k``'s title."""
    from PySide6.QtCore import QPoint
    bar = tabs.tabBar()
    r = bar.tabRect(k)
    return _mark_at(bar, top, n, QPoint(r.right() + 4, r.center().y()))


def form_marks(d, start=1, buttons=True):
    """Callouts on every visible row of every form in dialog ``d``, in order (a field at its right end, a check box
    or radio button after its text, a row of several widgets at its right), then the dialog's accept button. Prints
    each number with its row label, for the table under the picture."""
    from PySide6.QtWidgets import QCheckBox, QDialogButtonBox, QFormLayout, QLabel, QRadioButton, QWidget
    marks, n = [], start
    for f in d.findChildren(QFormLayout):
        for row in range(f.rowCount()):
            fi = f.itemAt(row, QFormLayout.ItemRole.FieldRole)
            li = f.itemAt(row, QFormLayout.ItemRole.LabelRole)
            w = fi.widget() if fi is not None else None
            if w is not None and type(w) is QWidget and w.layout() is not None:   # a container: its first widget
                inner = [w.layout().itemAt(k).widget() for k in range(w.layout().count())]
                inner = [x for x in inner if x is not None]
                w = inner[0] if inner else w
            if w is None and fi is not None and fi.layout() is not None:      # a row of several widgets
                lay = fi.layout()
                ws = [lay.itemAt(k).widget() for k in range(lay.count()) if lay.itemAt(k).widget() is not None]
                w = ws[0] if ws else None
            if w is None or not w.isVisible() or isinstance(w, (QLabel, QDialogButtonBox)):
                continue
            lab = li.widget().text() if li is not None and li.widget() is not None else ""
            if isinstance(w, (QCheckBox, QRadioButton)):
                marks.append(_mark(w, d, n, "text"))
                lab = lab or w.text()
            else:
                marks.append(_mark(w, d, n, "end"))
            print(f"      {n}: {lab}")
            n += 1
    if buttons:
        for bb in d.findChildren(QDialogButtonBox):
            for b in bb.buttons():
                if bb.buttonRole(b) == QDialogButtonBox.ButtonRole.AcceptRole and b.isVisible():
                    marks.append(_mark(b, d, n, "left"))
                    print(f"      {n}: [{b.text()}]")
                    n += 1
    return marks


def btn(root, text):
    """The button of ``root`` whose text is ``text``."""
    from PySide6.QtWidgets import QAbstractButton
    return next(b for b in root.findChildren(QAbstractButton) if b.text().replace("&", "") == text)


def ff_page_marks(F, w, full=True):
    """The Force Field page's callouts (ff-01, ff-05, ff-10)."""
    m = [_mark(F.summary, w, 1, "top"), _mark(F.tabs.tabBar(), w, 2, "right"),
         _mark(F.tabs.currentWidget(), w, 3, "inside"), _mark(F.version, w, 4, "end")]
    k = 5
    for wd, where in ((F.potential, "end"), (F.manager_btn, "left"), (F.charge, "end"), (F.allow_eq, "text"),
                      (F.allow, "text"), (F.qm_submit_btn, "right"), (F.qm_export_btn, "left"),
                      (F.qm_import_btn, "below")):
        if wd.isVisible() and (full or wd not in (F.qm_submit_btn, F.qm_export_btn, F.qm_import_btn)):
            m.append(_mark(wd, w, k, where))
            k += 1
    m += [_mark(F.issue_count, w, k, "left"), _mark(F.issues, w, k + 1, "bottom")]
    k += 2
    if F.fix_btn.isVisible():
        m.append(_mark(F.fix_btn, w, k, "below"))
        k += 1
    m.append(_mark(w.primary_btn, w, k, "below"))
    return m


def crystal_shots(app, w, B, grab, shot, settle, wait):
    """§3.9: the Crystal dialog on urea (numbered), Cleave Surface on alpha-quartz (0001) (numbered), a urea (001)
    slab typed with GAFF2/RESP on the Build page, Stack Layers with NaCl (100) on graphite (001) (numbered) and the
    stack it makes, side on."""
    import shutil

    from molforge.core.build import cleave as cv
    from molforge.core.build import crystal as cx
    from molforge.gui.views.crystal import CleaveDialog, CrystalDialog, StackDialog
    src = ROOT / "tests" / "fixtures" / "crystals"
    fix = Path(r"C:\MolForge\manual\crystals")        # copies, so the pictures show no home folder
    fix.mkdir(parents=True, exist_ok=True)
    for a, b in (("urea_cod9017316.cif", "urea.cif"), ("quartz_alpha.cif", "quartz.cif"), ("graphite.cif", "graphite.cif"),
                 ("nacl.cif", "nacl.cif")):
        shutil.copy(src / a, fix / b)

    print("bm-08: the Crystal dialog (urea, numbered)")
    d = CrystalDialog(B, str(fix / "urea.cif"))
    d.resize(760, 680)
    for sp, n in zip(d.reps, (3, 3, 4)):
        sp.setValue(n)
    d.show()
    settle(30)
    grab(d, "bm-08-crystal.png")
    callouts(IMG / "bm-08-crystal.png", [
        _mark(d.file, d, 1, "end"), _mark(d.arrangement, d, 2, "end"), _mark(d.cell, d, 3, "end"),
        _mark(d.ortho, d, 4, "text"), _mark(d.cands, d, 5, "inside"), _mark(d.reps[2], d, 6, "right"),
        _mark(d.report, d, 7, "inside"), _mark(d.ok, d, 8)])
    d.close()

    print("bm-09: Cleave Surface on alpha-quartz (0001), numbered")
    q = cx.read_crystal(fix / "quartz.cif")
    d = CleaveDialog(q, B)
    d.resize(900, 620)
    d.show()
    d.find_terminations()
    settle(30)
    grab(d, "bm-09-cleave.png")
    callouts(IMG / "bm-09-cleave.png", [
        _mark(d.hkl[2], d, 1, "right"), _mark(d.layers, d, 2, "end"), _mark(d.vacuum, d, 3, "end"),
        _mark(d.reps[1], d, 4, "right"), _mark(d.symmetric, d, 5, "text"), _mark(d.rect, d, 6, "text"),
        _mark(d.find, d, 7, "right"), _mark(d.table, d, 8, "bottom"), _mark(d.preview, d, 9, "text"),
        _mark(d.ok, d, 10)])
    d.close()

    print("bm-10: a urea (001) slab, typed per species (GAFF2, RESP)")
    B._crystal = cx.read_crystal(fix / "urea.cif")
    w.views[1].allow.setChecked(True)          # urea: one improper (c-hn-nt-hn) is a labelled analog estimate
    B.cleave_surface(values={"hkl": (0, 0, 1), "layers": 3, "vacuum": 20.0, "repeats": (3, 3), "termination": 0})
    wait(app, w)
    B.viewport.set_view("front")               # side on: the slab, its two faces and the vacuum above
    settle()
    shot(w, IMG / "bm-10-slab.png")

    print("bm-11: Stack Layers, graphite (001) under NaCl (100), numbered")
    n, _ = cv.cleave(cx.read_crystal(fix / "nacl.cif"), (1, 0, 0), layers=2, name="nacl_(100)_slab")
    g, _ = cv.cleave(cx.read_crystal(fix / "graphite.cif"), (0, 0, 1), layers=2, name="graphite_(001)_slab")
    d = StackDialog([g, n], B)
    d.resize(820, 640)
    d.gap.setValue(3.4)
    d.strain.setValue(3.0)
    d.cells.setValue(16)
    d.show()
    d.find_matches()
    d.list.setCurrentRow(1)
    settle(30)
    grab(d, "bm-11-stack.png")
    callouts(IMG / "bm-11-stack.png", [
        _mark(d.list, d, 1, "bottom"), _mark(d.add_file, d, 2, "left"), _mark(d.up, d, 3, "left"),
        _mark(d.gap, d, 4, "end"), _mark(d.vacuum, d, 5, "end"), _mark(d.strain, d, 6, "end"),
        _mark(d.cells, d, 7, "end"), _mark(d.find, d, 8, "inside"), _mark(d.table, d, 9, "inside"),
        _mark(d.ok, d, 10)])
    d.close()

    print("bm-12: the stack, side on")
    B.stack_layers(slabs=[g, n], values={"gap": 3.4, "max_strain": 0.03, "max_cells": 16, "match": 0})
    B.viewport.set_view("front")
    settle()
    shot(w, IMG / "bm-12-stacked.png")


def carbon_shots(app, w, B, grab, shot, settle, wait):
    """§3.9: Carbon Nanostructure… on a graphite (001) slab (numbered), and a multi-walled tube it makes, end on."""
    from molforge.gui.views.carbon import CarbonDialog

    print("bm-13: Carbon Nanostructure, a graphite (001) slab (numbered)")
    d = CarbonDialog(B)
    d.resize(640, 440)
    d.kind.setCurrentIndex(d.kind.findData("slab"))
    d.show()
    settle(30)
    grab(d, "bm-13-carbon.png")
    callouts(IMG / "bm-13-carbon.png", [
        _mark(d.kind, d, 1, "end"), _mark(d.reps[1], d, 2, "right"), _mark(d.layers, d, 3, "end"),
        _mark(d.vacuum, d, 4, "end"), _mark(d.preview, d, 5, "text"), _mark(d.ok, d, 6)])
    d.close()

    print("bm-14: a three-walled armchair tube, (5,5) to (15,15), end on")
    B.carbon_nanostructure(values={"kind": "mwcnt", "chirality": (5, 5), "walls": 3, "cells": 4})
    wait(app, w)
    B.viewport.set_view("top")                 # down the tube's axis: the three walls
    settle()
    shot(w, IMG / "bm-14-mwcnt.png")


def part3(app, w, proj_dir, shot, grab):
    """Chapter 3 (building molecules), in a new project: ethyl acetate from SMILES, optimised with MMFF94; a 3D
    drawing (benzene with a carboxylic acid fragment attached, Draw mode on); the Import window on an XYZ file (bond
    orders worked out, the charge asked); and a 20-unit poly(ethylene oxide) chain."""
    from gui_demo import wait

    from molforge.core.build.editor import Editor
    from molforge.gui.views.builder_input import ImportDialog

    w.open_path(proj_dir, create=True)
    wait(app, w)
    B = w.views[0]
    w.set_module(0)

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)

    if os.environ.get("MOLFORGE_SHOTS") == "carbon":        # only §3.9's carbon pictures
        carbon_shots(app, w, B, grab, shot, settle, wait)
        w.close()
        return 0

    print("bm-01: ethyl acetate from SMILES, MMFF94")
    B.smiles.setText("CCOC(C)=O")
    B.name.setText("ethyl_acetate")
    B.build()
    B.ff.setCurrentText("MMFF94")
    B.optimize()
    wait(app, w)
    settle()
    shot(w, IMG / "bm-01-smiles.png")

    sketcher_shots(app, w, B, grab, settle)
    shot(w, IMG / "bm-07-sketch-result.png")

    print("bm-03: the Import window on an XYZ file")
    s = w.state.molecule
    xyz = proj_dir.parent / (proj_dir.name + "_settings") / "ethyl_acetate.xyz"
    xyz.parent.mkdir(parents=True, exist_ok=True)
    rows = [f"{e} {x:.5f} {y:.5f} {z:.5f}" for e, (x, y, z) in zip(s.symbols(), s.positions, strict=True)]
    xyz.write_text("\n".join([str(s.n_atoms), "ethyl acetate", *rows]) + "\n")
    d = ImportDialog(xyz, B)
    d.resize(680, 560)
    d.show()
    settle()
    grab(d, "bm-03-import.png")
    d.close()

    print("bm-02: drawing in 3D")
    B.smiles.setText("c1ccccc1")
    B.name.setText("drawing")
    B.build()
    settle()
    ed = Editor(w.state.undo)
    c0 = next(k for k, e in enumerate(w.state.molecule.symbols()) if e == "C")      # a ring carbon: its H goes
    ed.insert_fragment("Carboxylic acid", at_uid=ed.uid(c0))
    w.state.molecule_changed.emit()
    B.drawbar.draw.setChecked(True)
    B._mode("draw")
    B.drawbar.element.setCurrentText("O")
    settle()
    shot(w, IMG / "bm-02-draw.png")
    B.drawbar.nav.setChecked(True)
    B._mode("navigate")

    print("bm-04: a 20-unit poly(ethylene oxide)")
    pc = B.polymer
    pc.preset.setCurrentIndex(1)                           # poly(ethylene oxide)
    pc.units.setValue(20)
    pc.build()
    settle()
    B.inspector.horizontalScrollBar().setValue(0)
    B.inspector.verticalScrollBar().setValue(pc.mapTo(B.inspector.widget(), pc.rect().topLeft()).y() - 8)
    settle()
    shot(w, IMG / "bm-04-polymer.png")

    crystal_shots(app, w, B, grab, shot, settle, wait)
    carbon_shots(app, w, B, grab, shot, settle, wait)
    w.close()
    print("done; pictures in", IMG)
    return 0


def part6(app, w, proj_dir, shot, grab):
    """Chapter 6 (reactions and networks), in a new project: the Crosslinked Network dialog, the Pick Atoms dialog
    with its first atom picked, and a small epoxy-amine cure on Gasteiger preview charges (minutes, not the RESP
    hour; the chapter says so)."""
    from gui_demo import shot as composite
    from gui_demo import wait

    from molforge.gui.views.builder_input import PickReactionDialog
    from molforge.gui.views.network import NetworkDialog

    w.open_path(proj_dir, create=True)
    wait(app, w)
    B = w.views[0]
    w.set_module(0)

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)

    print("nw-01: the Crosslinked Network dialog, numbered")
    d = NetworkDialog(B)
    d.resize(640, 720)
    d.show()
    settle()
    grab(d, "nw-01-dialog.png")
    callouts(IMG / "nw-01-dialog.png", [
        _mark(d.kind, d, 1, "end"), _mark(d.epoxy, d, 2, "end"), _mark(d.amine, d, 3, "end"),
        _mark(d.epoxy_model, d, 4, "end"), _mark(d.amine_model, d, 5, "end"), _mark(d.n_epoxy, d, 6, "end"),
        _mark(d.n_amine, d, 7, "end"), _mark(d.density, d, 8, "end"), _mark(d.target, d, 9, "end"),
        _mark(d.max_ps, d, 10, "end"), _mark(d.form, d, 11, "end"), _mark(d.engine, d, 12, "end"),
        _mark(d.charges, d, 13, "end"), _mark(d.where, d, 14, "end"), _mark(d.go, d, 15, "left")])

    print("nw-04: the cure on a cluster, as a bundle (numbered)")
    d.where.setCurrentIndex(max(d.where.findData("mycluster"), 0))
    d.walltime.setValue(120)
    d.account.setText("hpc_alloc_A")
    settle()
    grab(d, "nw-04-cure-cluster.png")
    callouts(IMG / "nw-04-cure-cluster.png", [
        _mark(d.engine, d, 1, "end"), _mark(d.where, d, 2, "end"), _mark(d.partition, d, 3, "end"),
        _mark(d.gpus, d, 4, "end"), _mark(d.walltime, d, 5, "end"), _mark(d.account, d, 6, "end")])

    print("nw-05: Form > Weld stack (numbered)")
    d.form.setCurrentIndex(d.form.findData("weld"))
    settle()
    grab(d, "nw-05-weld-form.png")
    callouts(IMG / "nw-05-weld-form.png", [
        _mark(d.n_epoxy, d, 1, "end"), _mark(d.n_amine, d, 2, "end"),
        _mark(d.form, d, 3, "end"), _mark(d.engine, d, 4, "end"), _mark(d.where, d, 5, "end")])
    d.close()

    print("nw-03: Pick Atoms, the amine N picked")
    pd = PickReactionDialog("CCCCN", "COCC1CO1", B)
    pd.resize(980, 620)
    pd.show()
    settle(60)
    pd.pick(4)                                             # butylamine's N (heavy atoms first)
    settle(30)
    composite(pd, IMG / "nw-03-pick.png")
    callouts(IMG / "nw-03-pick.png", [
        _mark(pd.step_label, pd, 1, "text"), _mark(pd.view, pd, 2, "inside"), _mark(pd.again, pd, 3, "text"),
        _mark(pd.restart, pd, 4, "top"), _mark(pd.skip, pd, 5, "top"), _mark(pd.result_text, pd, 6, "inside"),
        _mark(pd.ok, pd, 7, "left")])
    pd.close()

    print("nw-02: a small cure (Gasteiger preview charges)")
    d = NetworkDialog(B)
    d.charges.setCurrentIndex(d.charges.findData("gasteiger"))
    d.n_epoxy.setValue(20)
    d.n_amine.setValue(10)
    d.max_ps.setValue(100)
    d._accept()
    B.start_network(d.values())
    wait(app, w, 3600)
    settle()
    B.inspector.ensureWidgetVisible(B.network_status)     # the card with the cure's result
    settle()
    shot(w, IMG / "nw-02-cured.png")
    callouts(IMG / "nw-02-cured.png", [_mark(B.viewport, w, 1, "inside"), _mark(B.network_btn, w, 2, "end"),
                                       _mark(B.network_status, w, 3, "left")])
    w.close()
    print("done; pictures in", IMG)
    return 0


def part7(app, w, proj_dir, shot, grab):
    """Chapter 7 (protocols), on the project part 1 made: its protocol (set back to the default lengths), numbered;
    a disabled and a raw stage; the dispersion list; the property panel, numbered; the glass-transition preflight.
    Nothing connects anywhere."""
    from gui_demo import wait
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QPushButton

    if not (proj_dir / "molforge.toml").exists():
        raise SystemExit(f"{proj_dir}: run part 1 first (it makes the project, its runs and a bundle)")
    w.open_path(proj_dir)
    wait(app, w)
    P = w.views[2]

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)
        wait(app, w)

    print("pr-01: the protocol, NPT stage selected (default lengths)")
    w.set_module(2)
    st = w.state.protocol.stages()
    st[1].params["steps"] = 20000
    st[2].params["steps"] = 100000
    st[2].params["dump_every"] = 1000
    P._regenerate()
    P.stage_list.setCurrentRow(3)                          # settings are not a row: minimise, NVT, NPT, raw
    P.stage_list.setCurrentRow(2)
    settle()
    P.validate()                                           # the Validation card filled (lmp -skiprun, seconds)
    settle()
    shot(w, IMG / "pr-01-stages.png")
    plus = next(x for x in P.findChildren(QPushButton) if x.text() == "+ Minimize")
    callouts(IMG / "pr-01-stages.png", [
        _mark(P.stage_list, w, 1, "inside"), _mark(plus, w, 2, "top"), _mark(P.remove_btn, w, 3, "end"),
        _mark(P.dispersion, w, 4, "top"), _mark(P.create_btn, w, 5, "end"), _mark(P.delete_btn, w, 6, "end"),
        _mark(P.prop_combo, w, 7, "top"), _mark(P.file_chip, w, 8, "left"), _mark(P.editor, w, 9, "inside"),
        _mark(P.sync, w, 10, "text"), _mark(P.insp, w, 11, "inside"), _mark(P.validation, w, 12, "text"),
        _mark(w.primary_btn, w, 13, "left"), _mark(w.path, w, 14, "inside")])

    def row_mark(k, n):
        r = P.stage_list.visualItemRect(P.stage_list.item(k))
        q = P.stage_list.viewport().mapTo(w, QPoint(P.stage_list.viewport().width() - 16, r.center().y()))
        return (int(q.x() * w.devicePixelRatioF()), int(q.y() * w.devicePixelRatioF()), n)

    def text_mark(needle, n):
        c = P.editor.document().find(needle)
        r = P.editor.cursorRect(c)
        q = P.editor.viewport().mapTo(w, QPoint(P.editor.viewport().width() - 30, r.center().y()))
        return (int(q.x() * w.devicePixelRatioF()), int(q.y() * w.devicePixelRatioF()), n)

    print("pr-03: a stage disabled and a stage made raw by an edit in the script")
    orig = P.editor.toPlainText()
    out, inside = [], False
    for ln in orig.splitlines():
        if ln.startswith("#== end stage 1"):
            inside = False
        out.append("# (disabled) " + ln if inside and ln.strip() else ln)
        if ln.startswith("#== stage 1:"):
            inside = True
    txt = "\n".join(out) + "\n"
    txt = txt.replace("run             ${s2_steps}", "fix             s2_mom all momentum 100 linear 1 1 1\n"
                      "run             ${s2_steps}", 1)
    P.editor.setPlainText(txt)
    P._parse_script()
    settle()
    P.stage_list.setCurrentRow(1)
    cur = P.editor.document().find("s2_mom all")
    P.editor.setTextCursor(cur)
    P.editor.centerCursor()
    settle()
    shot(w, IMG / "pr-03-raw-disabled.png")
    callouts(IMG / "pr-03-raw-disabled.png", [row_mark(0, 1), row_mark(1, 2), text_mark("s2_mom all momentum", 3),
                                             _mark(P.sync, w, 4, "text")])
    P.editor.setPlainText(orig)
    P._parse_script()
    settle()

    print("pr-04: Ewald-summed dispersion: the settings block it writes")
    P.dispersion.setCurrentIndex(P.dispersion.findData("pppm/disp"))
    settle()
    P.stage_list.setCurrentRow(0)
    P.editor.verticalScrollBar().setValue(0)
    settle()
    shot(w, IMG / "pr-04-dispersion.png")
    callouts(IMG / "pr-04-dispersion.png", [_mark(P.dispersion, w, 1, "top"), text_mark("pair_style", 2),
                                           text_mark("kspace_style", 3)])
    P.dispersion.setCurrentIndex(P.dispersion.findData("auto"))
    settle()

    print("pr-05: the property panel, numbered (self-diffusion on the ethanol-water box), the inspector widened")
    from PySide6.QtWidgets import QSplitter
    split = P.findChild(QSplitter)
    sizes = split.sizes()
    P.insp.setMaximumWidth(640)
    split.setSizes([220, 420, 640])
    P.prop_combo.setCurrentIndex(P.prop_combo.findData("self_diffusion"))
    settle(80)
    P.prop._load_clusters()
    P.prop.cluster.setCurrentIndex(max(P.prop.cluster.findData("mycluster"), 0))
    P.prop.account.setCurrentText("hpc_alloc_A")
    P.prop.refresh()
    settle(80)
    pp = P.prop
    grab(pp, "pr-05-property-panel.png")
    marks = [_mark(pp.replicas, pp, 1, "end"), _mark(pp.form, pp, 2, "inside"), _mark(pp.checks, pp, 3, "inside"),
             _mark(pp.cluster, pp, 4, "end"), _mark(pp.partition, pp, 5, "end"), _mark(pp.account, pp, 6, "end"),
             _mark(pp.skip, pp, 7, "text")]
    marks += [_mark(pp.smoke_btn, pp, 8, "end"), _mark(pp.local_btn, pp, 9, "end"),
              _mark(pp.export_btn, pp, 10, "end")]
    if pp.pilot_btn.isVisibleTo(pp):
        marks.append(_mark(pp.pilot_btn, pp, 11, "end"))
    callouts(IMG / "pr-05-property-panel.png", marks)
    P.prop_combo.setCurrentIndex(0)
    P.insp.setMaximumWidth(460)
    split.setSizes(sizes)
    settle()

    print("pr-02: the glass-transition scan and its preflight")
    P.prop_combo.setCurrentIndex(P.prop_combo.findData("tg_scan"))
    settle(80)
    bar = P.insp.verticalScrollBar()
    bar.setValue(bar.maximum())                           # the preflight, below the settings
    settle()
    shot(w, IMG / "pr-02-tg-scan.png")
    P.prop_combo.setCurrentIndex(0)
    settle()

    w.close()
    print("done; pictures in", IMG)
    return 0


def menus_side_by_side(app, menus, name, at):
    """Open each QMenu in ``menus`` in turn and save them side by side in one picture (a menu's submenus)."""
    from PySide6.QtGui import QColor, QImage, QPainter
    imgs = []
    for m in menus:
        m.popup(at)
        for _ in range(20):
            app.processEvents()
            time.sleep(0.02)
        imgs.append(m.grab().toImage())
        m.hide()
    gap = 16
    out = QImage(sum(i.width() for i in imgs) + gap * (len(imgs) - 1), max(i.height() for i in imgs),
                 QImage.Format.Format_ARGB32)
    out.fill(QColor(0, 0, 0, 0))
    p = QPainter(out)
    x = 0
    for i in imgs:
        p.drawImage(x, 0, i)
        x += i.width() + gap
    p.end()
    out.save(str(IMG / name))
    print("  ", name)


def menu_grab(app, w, title, name):
    """A picture of one of the window's menus, open (``title`` without the ampersand)."""
    from PySide6.QtCore import QPoint
    act = next(a for a in w.menuBar().actions() if a.text().replace("&", "") == title)
    m = act.menu()
    m.popup(w.menuBar().mapToGlobal(QPoint(w.menuBar().actionGeometry(act).left(), w.menuBar().height())))
    for _ in range(20):
        app.processEvents()
        time.sleep(0.02)
    m.grab().save(str(IMG / name))
    m.hide()
    print("  ", name)
    return m


def part2(app, w, proj_dir, shot, grab):
    """Chapter 2 (the window), on the project part 1 made: the window on the Build page with the box (numbered), every
    menu open, the command palette with a search typed, and the Activity list."""
    from gui_demo import wait
    from PySide6.QtCore import QTimer

    if not (proj_dir / "molforge.toml").exists():
        raise SystemExit(f"{proj_dir}: run part 1 first (it makes the project)")
    w.open_path(proj_dir)
    wait(app, w)
    B = w.views[0]

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)
        wait(app, w)

    print("wn-01: the window, numbered")
    w.set_module(0)
    if w.state.box is not None:
        B.show_box.setChecked(True)
    settle(60)
    shot(w, IMG / "wn-01-window.png")
    callouts(IMG / "wn-01-window.png", [
        _mark(w.rail_buttons[-1], w, 1, "below"), _mark(w.sub_lab, w, 2, "right"), _mark(w.search, w, 3, "end"),
        _mark(w.activity, w, 4, "below"), _mark(w.primary_btn, w, 5, "below"), _mark(w.path, w, 6, "inside"),
        _mark(B.viewport, w, 7, "inside"), _mark(B.inspector, w, 8, "inside"), _mark(w.bottom, w, 9, "inside"),
        _mark(w.ambient, w, 10, "top")])

    print("wn-02 ... : the menus")
    for title, name in (("File", "wn-02-menu-file.png"), ("Edit", "wn-03-menu-edit.png"),
                        ("View", "wn-04-menu-view.png"), ("Build", "wn-05-menu-build.png"),
                        ("Force Field", "wn-06-menu-forcefield.png"), ("Protocol", "wn-07-menu-protocol.png"),
                        ("Analyze", "wn-08-menu-analyze.png"), ("Window", "wn-09-menu-window.png"),
                        ("Help", "wn-10-menu-help.png")):
        menu_grab(app, w, title, name)
        settle(5)

    print("wn-11: the command palette, 'qm exp' typed")

    def take():
        d = app.activeModalWidget()
        if d is None:
            QTimer.singleShot(200, take)
            return
        d.q.setText("qm exp")
        for _ in range(10):
            app.processEvents()
        d.grab().save(str(IMG / "wn-11-palette.png"))
        print("   wn-11-palette.png")
        d.reject()
    QTimer.singleShot(600, take)
    w.palette()
    settle()

    w.close()
    print("done; pictures in", IMG)
    return 0


def part8(app, w, proj_dir, shot, grab):
    """Chapter 8 (running jobs), on the project part 1 made: the Jobs page with the replica group (numbered), the Run
    menu, Run › Clusters… (numbered), a cluster job's request (numbered) and a bundle's README in the Code page
    (numbered). Nothing connects anywhere: the cluster is the made-up profile ``mycluster``."""
    from gui_demo import wait
    from PySide6.QtCore import QPoint, QTimer
    from PySide6.QtWidgets import QPushButton

    if not (proj_dir / "molforge.toml").exists():
        raise SystemExit(f"{proj_dir}: run part 1 first (it makes the project, its runs and a bundle)")
    w.open_path(proj_dir)
    wait(app, w)
    J, C = w.views[3], w.views[5]
    dpr = w.devicePixelRatioF()

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)
        wait(app, w)

    print("rj-01: the Jobs page with the replica group (numbered)")
    w.set_module(3)
    J.reload_targets()
    J.target.setCurrentIndex(0)
    J._target_activated(0)
    J.accel["omp"].setChecked(True)
    J.replicas.setValue(3)
    J.refresh_table()
    done = [k for k in range(J.table.rowCount()) if J.table.item(k, 1).text().startswith("completed")]
    if done:
        J.table.setCurrentCell(done[0], 0)
    settle()
    shot(w, IMG / "rj-01-jobs.png")
    callouts(IMG / "rj-01-jobs.png", [
        _mark(J.t_plot, w, 1, "inside"), _mark(J.log, w, 2, "inside"), _mark(J.refresh_btn, w, 3, "top"),
        _mark(J.fetch_btn, w, 4, "top"), _mark(J.fetch_all_btn, w, 5, "top"), _mark(J.import_btn, w, 6, "top"),
        _mark(J.table, w, 7, "bottom"), _mark(J.files, w, 8, "top"), _mark(J.target, w, 9, "end"),
        _mark(J.accel["gpu"], w, 10, "left"), _mark(J.threads, w, 11, "right"), _mark(J.replicas, w, 12, "right"),
        _mark(J.cancel_btn, w, 13, "end"), _mark(w.primary_btn, w, 14, "left")])

    print("rj-05: the Run menu")
    menu_grab(app, w, "Run", "rj-05-run-menu.png")
    settle(10)

    print("rj-02: Run › Clusters… (numbered)")

    def take():
        d = app.activeModalWidget()
        if d is None:
            QTimer.singleShot(200, take)
            return
        if d.list.count():
            d.list.setCurrentRow(0)
        for _ in range(10):
            app.processEvents()
        d.grab().save(str(IMG / "rj-02-clusters.png"))
        btn = {b.text(): b for b in d.findChildren(QPushButton)}
        marks = [_mark(d.list, d, 1, "inside")]
        for n, txt in enumerate(("Add Cluster…", "Edit / Detect Again…", "LAMMPS Environments…", "Remove"), 2):
            if txt in btn:
                marks.append(_mark(btn[txt], d, n, "top"))
        callouts(IMG / "rj-02-clusters.png", marks)
        print("   rj-02-clusters.png")
        d.reject()
    QTimer.singleShot(600, take)
    w.manage_clusters()
    settle()

    print("rj-03: a cluster job's request (numbered)")
    J.reload_targets(select="mycluster")
    J.walltime.setValue(120)
    J.account.setText("hpc_alloc_A")
    J.replicas.setValue(3)
    settle()
    ins = J.inspector
    grab(ins, "rj-03-cluster-request.png")
    callouts(IMG / "rj-03-cluster-request.png", [
        _mark(J.target, ins, 1, "end"), _mark(J.lammps_env, ins, 2, "end"), _mark(J.partition, ins, 3, "end"),
        _mark(J.nodes, ins, 4, "end"), _mark(J.ntasks, ins, 5, "end"), _mark(J.cpus, ins, 6, "end"),
        _mark(J.gpus, ins, 7, "end"), _mark(J.walltime, ins, 8, "end"), _mark(J.account, ins, 9, "end"),
        _mark(J.bundle_btn, ins, 10, "end"), _mark(J.replicas, ins, 11, "right")])

    print("rj-04: a bundle's README in the Code page (a bundle exported now, charged to hpc_alloc_A), numbered")
    J.replicas.setValue(1)
    J.export_bundle()
    wait(app, w)
    readme = sorted((proj_dir / "bundles").glob("*/README.txt"), key=lambda q: q.stat().st_mtime)
    if readme:
        w.set_module(5)
        C.set_root()
        C.open(readme[-1])
        settle()
        shot(w, IMG / "rj-04-bundle-readme.png")
        ed = C.editor

        def line_mark(needle, n):
            c = ed.document().find(needle)
            if c.isNull():
                return None
            c.movePosition(c.MoveOperation.EndOfLine)          # the circle just after the line's text
            r = ed.cursorRect(c)
            q = ed.viewport().mapTo(w, QPoint(min(r.right() + 22, ed.viewport().width() - 14), r.center().y()))
            if not (0 <= r.center().y() <= ed.viewport().height()):
                return None
            return (int(q.x() * dpr), int(q.y() * dpr), n)
        marks = [line_mark(s, n) for s, n in (("Charged to:", 1), ("Projected:", 2), ("Ledger:", 3),
                                              ("1. Upload", 4), ("2. Submit", 5), ("3. Watch", 6),
                                              ("4. Copy the results back", 7), ("5. Load them", 8))]
        callouts(IMG / "rj-04-bundle-readme.png", [m for m in marks if m])
        print("   README marks:", [n for m, n in zip(marks, range(1, 9)) if m])
    w.close()
    print("done; pictures in", IMG)
    return 0


def part9(app, w, proj_dir, shot, grab):
    """Chapter 9 (analysis) and gs-08, on the project part 1 made (its finished density runs) and on the cure test
    fixture of this repository (copied into the project as a job folder)."""
    import gzip
    from dataclasses import replace

    from gui_demo import wait
    from PySide6.QtCore import QPoint

    if not (proj_dir / "molforge.toml").exists():
        raise SystemExit(f"{proj_dir}: run part 1 first (it makes the project and its runs)")
    w.open_path(proj_dir)
    wait(app, w)
    A = w.views[4]
    jobs = sorted(d for d in (proj_dir / "jobs").iterdir() if any(d.glob("dump.*")))
    if not jobs:
        raise SystemExit("the project has no run with a trajectory")
    w.set_module(4)

    def settle(cond=lambda: True, timeout=300):
        t0 = time.time()
        while (not A.frame_done or w.tasks.running or not cond()) and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.02)
        for _ in range(20):
            app.processEvents()
            time.sleep(0.02)

    print("gs-08: a density run opened in Analyze")
    A.load(jobs[-1])
    settle()
    A.set_layout("one")
    A.slider.setValue(len(A.pipeline) - 1)
    settle()
    shot(w, IMG / "gs-08-analyze.png")
    pane = A.viewports.panes[A.viewports.active]
    callouts(IMG / "gs-08-analyze.png", [
        _mark(A.four_btn, w, 1, "top"), _mark(pane.viewport, w, 2, "inside"), _mark(A.play_btn, w, 3, "top"),
        _mark(A.frame_lab, w, 4, "top"), _mark_at(A.plot, w, 5, QPoint(14, A.plot.height() - 14)),
        _mark(A.dens, w, 6, "left"),
        _mark(w.primary_btn, w, 7, "below"), _mark(A.source_card, w, 8, "left")])

    print("an-01: an RDF computed (the O-O partial: the total is dominated by bonded pairs), numbered")
    A.add_modifier("RDF")
    j = A.selected
    A.replace_modifier(j, replace(A.pipeline.modifiers[j], pairs=["O-O", "O-H"]))
    A.compute(j)
    settle(lambda: not A.running)
    A.select(j)
    settle()
    A.y_pick.setCurrentText("g_O-O")
    settle()
    A.inspector.verticalScrollBar().setValue(0)
    settle()
    shot(w, IMG / "an-01-rdf.png")
    pane = A.viewports.panes[A.viewports.active]
    callouts(IMG / "an-01-rdf.png", [
        _mark(A.one_btn, w, 1, "top"), _mark(A.render_img_btn, w, 2, "top"), _mark(pane.caption, w, 3, "right"),
        _mark(pane.viewport, w, 4, "inside"), _mark(A.play_btn, w, 5, "top"), _mark(A.frame_lab, w, 6, "top"),
        _mark(A.results_tabs.tabBar(), w, 7, "right"), _mark(A.table_pick, w, 8, "end"),
        _mark(A.y_pick, w, 9, "end"), _mark(A.plot, w, 10, "inside"), _mark(A.source_card, w, 11, "left"),
        _mark(A.cards[-1].switch, w, 12, "left"), _mark(A.cards[-1].status, w, 13, "top"),
        _mark(A.add_btn, w, 14, "left"), _mark(A.preset_btn, w, 15, "right"), _mark(A.save_btn, w, 16, "left"),
        _mark(A.open_btn, w, 17, "right"), _mark(A.sel_title, w, 18, "text"), _mark(w.primary_btn, w, 19, "below")])

    print("an-05: the Settings and Results cards, numbered")
    A.inspector.ensureWidgetVisible(A.export_btn)
    settle()
    grab(A.inspector, "an-05-settings.png")
    first = next(iter(A.form.fields.values()))[1] if getattr(A.form, "fields", None) else A.sel_title
    callouts(IMG / "an-05-settings.png", [
        _mark(A.sel_title, A.inspector, 1, "text"), _mark(first, A.inspector, 2, "end"),
        _mark(A.compute_btn, A.inspector, 3, "top"), _mark(A.cancel_btn, A.inspector, 4, "top"),
        _mark(A.up_btn, A.inspector, 5, "below"), _mark(A.down_btn, A.inspector, 6, "below"),
        _mark(A.remove_btn, A.inspector, 7, "below"), _mark(A.dens, A.inspector, 8, "text"),
        _mark(A.export_btn, A.inspector, 9, "end")])
    A.inspector.verticalScrollBar().setValue(0)

    print("an-06: Add Modifier's two groups")
    A._fill_add_menu(A.add_menu)
    subs = [a.menu() for a in A.add_menu.actions() if a.menu() is not None]
    menus_side_by_side(app, subs, "an-06-add-modifier.png", A.add_btn.mapToGlobal(QPoint(0, A.add_btn.height())))

    print("an-07: a view's menu")
    pane.menu.popup(pane.caption.mapToGlobal(QPoint(0, pane.caption.height())))
    for _ in range(20):
        app.processEvents()
        time.sleep(0.02)
    pane.menu.grab().save(str(IMG / "an-07-view-menu.png"))
    pane.menu.hide()
    print("   an-07-view-menu.png")

    print("an-02: Select and Assign colour, four views")
    A.add_modifier("Select")
    j = A.selected
    A.replace_modifier(j, replace(A.pipeline.modifiers[j], expression='element == "O"'))
    A.select(j)
    A.add_modifier("AssignColor")
    A.set_layout("four")
    settle()
    A.select(j)
    settle()
    shot(w, IMG / "an-02-four-views.png")
    act = A.viewports.panes[A.viewports.active]
    callouts(IMG / "an-02-four-views.png", [
        _mark(A.four_btn, w, 1, "top"), _mark(A.viewports.panes[0].caption, w, 2, "right"),
        _mark(act.viewport, w, 3, "inside"), _mark(A.cards[-2].name, w, 4, "text"),
        _mark(A.cards[-1].name, w, 5, "text"), _mark(A.sel_title, w, 6, "text")])

    print("an-08: the Render Image dialog, numbered")
    modal_grab(app, "an-08-render-image.png", A.render_image, lambda d: [
        _mark(d.viewport, d, 1, "end"), _mark(d.size.pick, d, 2, "end"), _mark(d.dpi, d, 3, "end"),
        _mark(d.background, d, 4, "end"), _mark(d.fit, d, 5, "text"), _mark(d.file.edit, d, 6, "end"),
        _mark(d.note, d, 7, "text"), _mark(d.ok, d, 8, "left")], width=680)
    settle()

    print("an-03: the Render Video dialog, numbered")
    modal_grab(app, "an-03-render-video.png", A.render_video, lambda d: [
        _mark(d.format, d, 1, "end"), _mark(d.viewport, d, 2, "end"), _mark(d.first, d, 3, "right"),
        _mark(d.every, d, 4, "left"), _mark(d.fps, d, 5, "end"), _mark(d.size.pick, d, 6, "end"),
        _mark(d.background, d, 7, "end"), _mark(d.keep, d, 8, "text"), _mark(d.file.edit, d, 9, "end"),
        _mark(d.estimate, d, 10, "text"), _mark(d.ok, d, 11, "left")], width=680)
    settle()

    print("an-04: a cure (this repository's test fixture) and its gel point")
    src = ROOT / "tests" / "fixtures" / "eventlog_cure"
    job = proj_dir / "jobs" / "cure_example"
    job.mkdir(exist_ok=True)
    for f in src.iterdir():
        if f.suffix == ".gz":
            (job / f.name[:-3]).write_bytes(gzip.decompress(f.read_bytes()))
        else:
            shutil.copy(f, job / f.name)
    A.load(job)
    settle()
    A.add_modifier("CrosslinkDensity")
    A.add_modifier("GelPoint")
    j = A.selected
    A.replace_modifier(j, replace(A.pipeline.modifiers[j], f_a=2.0, f_b=4.0, ratio=1.0))
    A.compute(j)
    settle(lambda: not A.running)
    A.select(j)
    settle()
    A.inspector.verticalScrollBar().setValue(0)
    settle()
    shot(w, IMG / "an-04-gel-point.png")
    callouts(IMG / "an-04-gel-point.png", [
        _mark(A.source_card.name, w, 1, "text"), _mark(A.cards[-2].name, w, 2, "text"),
        _mark(A.cards[-1].name, w, 3, "text"), _mark(A.sel_title, w, 4, "text"), _mark(A.plot, w, 5, "inside")])
    w.close()
    print("done; pictures in", IMG)
    return 0


def part10(app, w, proj_dir, shot, grab):
    """Chapter 10 (projects and files), on a copy of the project part 1 made (trajectories left out, so part 1's
    project is not touched): the Not a MolForge Project question, the Log after reopening with a data file edited
    outside MolForge, the Code page with the protocol being edited, the Protocol page reloading a protocol changed
    outside it, and the Overwrite Edited Files? question. The pages are numbered; the two questions are not."""
    from gui_demo import wait

    src = proj_dir.parent / "my_first_project"
    if not (src / "molforge.toml").exists():
        raise SystemExit(f"{src}: run part 1 first (it makes the project copied here)")
    shutil.copytree(src, proj_dir, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("dump.*", "*.restart", "restart.*", "*.mfidx", "cache"))

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)

    print("pf-01: a folder that is not a project")
    other = proj_dir.parent / (proj_dir.name + "_not_a_project")
    other.mkdir(exist_ok=True)
    (other / "notes.txt").write_text("my notes\n", encoding="utf-8")
    modal_grab(app, "pf-01-not-a-project.png", lambda: w.open_path(other))
    settle()

    print("pf-02: reopened, with the data file edited outside MolForge (numbered)")
    data = next(f for f in (proj_dir / "system").glob("data.*") if f.suffix != ".units")
    lines = data.read_text(encoding="utf-8").splitlines(keepends=True)
    lines[0] = lines[0].rstrip("\n") + " (edited by hand)\n"
    data.write_text("".join(lines), encoding="utf-8", newline="\n")
    w.applog.clear()
    w.open_path(proj_dir)
    wait(app, w)
    settle(60)
    shot(w, IMG / "pf-02-reopened.png")
    callouts(IMG / "pf-02-reopened.png", [_mark(w.applog, w, 1, "inside"), _mark(w.rail_buttons[w.stack.currentIndex()], w, 2, "inside")])

    print("pf-03: the Code page, the protocol being edited (numbered)")
    w.set_module(5)
    C = w.views[5]
    settle()
    for sub in ("structures", "system", "forcefield", "protocol"):
        C.tree.expand(C.model.index(str(proj_dir / sub)))
        settle(10)
    prot = proj_dir / "protocol" / "in.ethanol"
    C.tree.setCurrentIndex(C.model.index(str(prot)))
    C.open(prot)
    cur = C.editor.textCursor()
    cur.movePosition(cur.MoveOperation.Start)
    C.editor.setTextCursor(cur)
    C.editor.insertPlainText("# T 310 K for the comparison run\n")
    settle(40)
    shot(w, IMG / "pf-03-code-page.png")
    callouts(IMG / "pf-03-code-page.png", [_mark(C.tree, w, 1, "inside"), _mark(C.chip, w, 2, "text"),
                                           _mark(C.editor, w, 3, "inside"), _mark(w.primary_btn, w, 4, "below")])
    C.editor.document().setModified(False)

    print("pf-04: the protocol changed outside the Protocol page, reloaded (numbered)")
    w.set_module(2)
    P = w.views[2]
    settle()
    P.sync_from_disk()                                     # records the file as read
    txt = prot.read_text(encoding="utf-8")
    txt = txt.replace("variable s3_steps        equal 100000", "variable s3_steps        equal 200000", 1)
    prot.write_text(txt, encoding="utf-8", newline="\n")
    P.sync_from_disk()
    P.stage_list.setCurrentRow(2)                          # the NPT stage, whose steps changed
    settle(40)
    shot(w, IMG / "pf-04-reloaded.png")
    callouts(IMG / "pf-04-reloaded.png", [_mark(P.sync, w, 1, "text"), _mark(P.stage_list, w, 2, "inside"),
                                          _mark(P.insp, w, 3, "inside"), _mark(P.editor, w, 4, "inside")])

    print("pf-05: Create Density Protocol with an edited data file: the question")
    modal_grab(app, "pf-05-overwrite.png", P.create_protocol)
    settle()
    w.close()
    print("done; pictures in", IMG)
    return 0


CENTRE_OF_MASS = '''from dataclasses import dataclass

import numpy as np

from molforge.api import Frame, Modifier


@dataclass
class CenterOfMass(Modifier):
    """The centre of mass of the selected atoms (all atoms when nothing is selected)."""
    mass_weighted: bool = True          # a setting

    molforge_api = "1.0"
    title = "Centre of mass"
    group = "My modifiers"              # the sub-menu of Add Modifier

    def evaluate(self, frame: Frame, ctx) -> Frame:
        sel = frame.selection()
        pos = frame.unwrapped()[sel]
        m = frame.particles.get("mass")
        w = np.asarray(m, float)[sel] if (m is not None and self.mass_weighted) else np.ones(len(pos))
        com = (pos * w[:, None]).sum(axis=0) / w.sum()
        frame.attributes.update(com_x=float(com[0]), com_y=float(com[1]), com_z=float(com[2]))
        return frame


PLUGINS = [CenterOfMass]
'''


def part12(app, w, proj_dir, shot, grab):
    """Chapter 12 (console and plugins), on a copy of the project part 1 made (trajectories left out): the Python
    console after a few lines (numbered), the manual's centre-of-mass plugin found as a drop-in file (the New Plugins
    prompt, numbered), the Plugins window once it is enabled (numbered), and its modifier in Add Modifier."""
    from gui_demo import wait
    from PySide6.QtCore import QPoint

    from molforge.core import plugins as pl
    from molforge.gui.views.plugins import NewPluginsDialog, PluginsDialog

    src = proj_dir.parent / "my_first_project"
    if not (src / "molforge.toml").exists():
        raise SystemExit(f"{src}: run part 1 first (it makes the project copied here)")
    shutil.copytree(src, proj_dir, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("*.restart", "restart.*", "*.mfidx", "cache"))

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)

    w.open_path(proj_dir)
    wait(app, w)
    w.set_module(0)
    settle()

    print("cp-01: the Python console after a few lines (numbered)")
    c = w.python_console()
    c.resize(900, 600)
    settle(60)
    for line in ("mf", "molecule.n_atoms, box.n_atoms", 'm = mf.build("CCCO", "propanol")', "m.n_atoms"):
        c.execute(line)
        wait(app, w)
        settle(20)
    settle(40)
    grab(c, "cp-01-console.png")
    callouts(IMG / "cp-01-console.png", [_mark(c.kind_lbl, c, 1, "text"), _mark(c.save_btn, c, 2, "left"),
                                         _mark(c.view, c, 3, "inside")])
    c.close()
    settle()

    print("cp-02: a drop-in plugin found, the New Plugins prompt (numbered)")
    folder = pl.drop_in_folder()
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "centre_of_mass.py").write_text(CENTRE_OF_MASS, encoding="utf-8")
    pl.reset()
    d = NewPluginsDialog(pl.pending(), w)
    d.show()
    settle()
    grab(d, "cp-02-new-plugins.png")
    callouts(IMG / "cp-02-new-plugins.png", [
        _mark(d.boxes[0], d, 1, "text"), _mark(d.enable_btn, d, 2, "below"), _mark(d.keep_btn, d, 3, "below"),
        _mark(d.later_btn, d, 4, "below")])
    d.close()

    print("cp-03: the Plugins window, the plugin enabled (numbered)")
    key = pl.find("centre_of_mass").key
    pl.set_enabled(key, True)
    w.plugins_changed()
    d = PluginsDialog(w)
    d.resize(900, 420)
    d.show()
    settle()
    grab(d, "cp-03-plugins.png")
    hdr = d.table.horizontalHeader()

    def col(k, n):
        q = hdr.mapTo(d, QPoint(hdr.sectionViewportPosition(k) + 16, hdr.height() // 2))   # header texts are centred
        dpr = d.devicePixelRatioF()
        return (int(q.x() * dpr), int(q.y() * dpr), n)
    callouts(IMG / "cp-03-plugins.png", [col(0, 1), col(1, 2), col(2, 3), col(3, 4), col(4, 5),
                                         _mark(d.folder_lbl, d, 6, "text"), _mark(d.open_btn, d, 7, "left"),
                                         _mark(d.note, d, 8, "text")])
    d.close()

    print("cp-04: its modifier in Add Modifier")
    w.set_module(4)
    settle()
    A = w.views[4]
    A._fill_add_menu(A.add_menu)
    sub = next(a.menu() for a in A.add_menu.actions() if a.menu() is not None and a.text() == "My modifiers")
    menus_side_by_side(app, [A.add_menu, sub], "cp-04-plugin-modifier.png",
                       A.add_btn.mapToGlobal(QPoint(0, A.add_btn.height())))
    w.close()
    print("done; pictures in", IMG)
    return 0


def part4(app, w, proj_dir, shot, grab):
    from gui_demo import wait
    from PySide6.QtCore import QPoint

    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import qmcost
    B, F, P, J, A, C = w.views
    print("1. New project, methyl acetate")
    w.open_path(proj_dir, create=True)
    wait(app, w)
    B.smiles.setText("COC(C)=O")
    B.name.setText("methyl_acetate")
    B.build()
    wait(app, w)
    B.optimize()
    wait(app, w)
    print("2. Strict typing: the analog improper is refused")
    w.set_module(1)
    F.charge.setCurrentIndex(F.charge.findData("resp"))
    F.allow.setChecked(False)
    F.primary()
    wait(app, w)
    shot(w, IMG / "ff-01-refused.png")
    callouts(IMG / "ff-01-refused.png", ff_page_marks(F, w))
    print("3. Apply Suggested Opt-in and Reassign (RESP, a few minutes)")
    F._apply_fix()
    wait(app, w, 3600)
    F.tabs.setCurrentIndex(5)                          # Impropers: the labelled analog row
    shot(w, IMG / "ff-02-analog.png")
    tab = F.tabs.currentWidget()
    callouts(IMG / "ff-02-analog.png", [
        _tab_mark(F.tabs, w, 5, 1),
        _mark_at(tab.viewport(), w, 2, QPoint(tab.visualItemRect(tab.item(0, 4)).center().x(),
                                              tab.visualItemRect(tab.item(0, 4)).bottom() + 16)),
        _mark(F.allow, w, 3, "text"), _mark(F.issue_count, w, 4, "left"), _mark(F.issues, w, 5, "bottom")])
    F.tabs.setCurrentIndex(0)
    print("4. The cost question (an estimate for DGEBA; nothing runs)")
    dg = from_smiles("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1", "DGEBA")
    est = qmcost.estimate(dg.elements, n_single_points=12, n_optimisations=3, nprocs=qmcost.default_nprocs())
    modal_grab(app, "ff-03-cost.png", lambda: F.confirm._on_ask({"est": est}))
    print("5. Export QM Job Bundle form (cancelled)")
    modal_grab(app, "ff-04-qm-bundle.png", F.export_qm_bundle, form_marks, width=520)
    print("6. Submit QM to Cluster form (cancelled; nothing connects)")
    modal_grab(app, "ff-05-qm-submit.png", F.submit_qm, form_marks, width=520)
    w.close()
    print("done; pictures in", IMG)
    return 0


def part5(app, w, proj_dir, shot, grab):
    """Chapter 5 (boxes), in a new project: the Pack Box dialog on RESP ethanol (from part 1's project) and TIP3P
    water, a mixture refused by the mixing guard (GAFF2 ethanol with acetone to be typed by OPLS-AA), and the packed
    ethanol-water box."""
    from gui_demo import wait

    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.io.cjson import read_cjson
    typed = proj_dir.parent / "my_first_project" / "structures" / "ethanol.cjson"
    if not typed.is_file():
        raise SystemExit(f"{typed} is missing: run --part 1 first (its RESP ethanol is used here)")
    w.open_path(proj_dir, create=True)
    wait(app, w)
    B = w.views[0]
    w.set_module(0)
    w.state.set_molecule(read_cjson(typed))

    def settle(n=40):
        for _ in range(n):
            app.processEvents()
            time.sleep(0.03)

    print("bx-01: the Pack Box dialog, ethanol + TIP3P water")
    d = B.pack_dialog()
    d.add_tip3p()
    d.set_count("ethanol", 100)
    d.set_count("water", 400)
    d.density.setValue(0.85)
    d.resize(640, 560)
    d.show()
    settle()
    grab(d, "bx-01-pack-dialog.png")
    callouts(IMG / "bx-01-pack-dialog.png", [
        _mark(d.table, d, 1, "inside"), _mark(d.add_btn, d, 2, "top"), _mark(d.remove_btn, d, 3, "top"),
        _mark(d.by_density, d, 4, "top"), _mark(d.by_edge, d, 5, "top"), _mark(d.tolerance, d, 6, "end"),
        _mark(d.seed, d, 7, "end"), _mark(d.ff_version, d, 8, "end"), _mark(d.charge, d, 9, "end"),
        _mark(d.summary, d, 10, "text"), _mark(d.pack_btn, d, 11, "left")])

    print("bx-04: Add Species, its menu")
    from PySide6.QtCore import QPoint
    d.add_menu.popup(d.add_btn.mapToGlobal(QPoint(0, d.add_btn.height())))
    settle(20)
    d.add_menu.grab().save(str(IMG / "bx-04-add-species.png"))
    d.add_menu.hide()
    print("   bx-04-add-species.png")
    req, settings = d.values(), d.settings()
    d.close()

    print("bx-02: GAFF2 ethanol with acetone for OPLS-AA, refused")
    d2 = B.pack_dialog()
    d2.add_species(from_smiles("CC(C)=O", "acetone"), 50)
    d2.ff_version.setCurrentIndex(d2.ff_version.findData("oplsaa"))
    d2.resize(640, 560)
    d2.show()
    settle()
    assert not d2.pack_btn.isEnabled(), d2.warn.text()
    grab(d2, "bx-02-mixing-refused.png")
    callouts(IMG / "bx-02-mixing-refused.png", [_mark(d2.ff_version, d2, 1, "end"), _mark(d2.warn, d2, 2, "below"),
                                                 _mark(d2.pack_btn, d2, 3, "left")])
    d2.close()

    print("bx-03: the packed box")
    B.start_pack(req, settings)
    wait(app, w, 600)
    settle()
    shot(w, IMG / "bx-03-box.png")
    callouts(IMG / "bx-03-box.png", [_mark(B.show_box, w, 1, "right"), _mark(B.viewport, w, 2, "inside"),
                                     _mark(B.pack_status, w, 3, "left")])
    print("  ", B.pack_status.text())
    w.close()
    print("done; pictures in", IMG)
    return 0


def cellulose_form(app, w, proj_dir) -> None:
    """§4.12: Build Interface with cellulose Iβ as the surface. The prepared file of the ADR-0032 example
    (``MOLFORGE_CELLULOSE_PREPARED``, default workspace/examples/cellulose_ib's), when it exists, is copied into the
    project so the Charges list shows its labelled sets (ADR-0046 d); the first labelled set is chosen."""
    import shutil
    dest = proj_dir / "system" / "surfaces" / "cellulose_Ib_A.json"
    src = Path(os.environ.get("MOLFORGE_CELLULOSE_PREPARED", ROOT / "workspace" / "examples" / "cellulose_ib"
                              / "system" / "surfaces" / "cellulose_ib.json"))
    if src.is_file():
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest)

    def form():
        from molforge.gui.views.interface import InterfaceDialog
        d = InterfaceDialog(w.state.molecule, "PCFF-IFF", w, prepared=[dest])
        d.use_cellulose.setChecked(True)
        if d.cel_charges.count() > 1:
            d.cel_charges.setCurrentIndex(1)
        d.exec()
    modal_grab(app, "ff-07b-interface-cellulose.png", form, form_marks)


def graphite_form(app, w, proj_dir, wait) -> int:
    """§4.12: Build Interface with graphite (001) as the surface, listing the carbon check of the ADR-0037 example
    (``MOLFORGE_CARBON_CHECK``, default workspace/examples/carbon/check_gaff1/carbon_check.json), oxidised with the
    fitted group charges when they exist (``MOLFORGE_OX_CHARGES``, default the graphite_ox example's)."""
    import shutil
    src = Path(os.environ.get("MOLFORGE_CARBON_CHECK",
                              ROOT / "workspace" / "examples" / "carbon" / "check_gaff1" / "carbon_check.json"))
    w.open_path(proj_dir, create=True)
    wait(app, w)
    dest = proj_dir / "system" / "surfaces" / "carbon_check.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    charges = Path(os.environ.get("MOLFORGE_OX_CHARGES", ROOT / "workspace" / "examples" / "graphite_ox" / "system"
                                  / "surfaces" / "graphite_ox_charges.json"))
    if charges.is_file():                                     # the fitted group charges: the oxidation rows enabled
        shutil.copy2(charges, dest.parent / charges.name)

    def form():
        from molforge.gui.views.interface import InterfaceDialog, ox_charges_file, prepared_carbon
        d = InterfaceDialog(None, "", w, carbon=prepared_carbon(w.state.project),
                            ox_charges=ox_charges_file(w.state.project))
        d.use_graphite.setChecked(True)
        if d.gr_ox.isEnabled():
            d.gr_ox.setChecked(True)
            for g, v in (("OH", 1.0), ("COOH", 0.5), ("epoxide", 0.5)):
                d.gr_dens[g].setValue(v)
        d.smiles.setText("C1OC1COCCOCC1CO1")
        d.name.setText("EGDGE")
        d.count.setValue(104)
        d.exec()
    modal_grab(app, "ff-07c-interface-graphite.png", form, form_marks)
    w.close()
    return 0


def part4b(app, w, proj_dir, shot, grab):
    """docs/manual/04-force-fields.md §4.11-4.13: PCFF on ethanol, the INTERFACE FF model list, an interface, the
    Potential Manager (Mishin's Cu from LAMMPS's potentials folder, MACE-MP-0b3 from a file already downloaded) and the
    local ASE run form."""
    from gui_demo import wait

    from molforge.core import tools
    B, F, P, J, A, C = w.views
    if os.environ.get("MOLFORGE_SHOTS") == "graphite":     # only §4.12's graphite form (a passing carbon check)
        return graphite_form(app, w, proj_dir, wait)
    if os.environ.get("MOLFORGE_SHOTS") == "cellulose":    # only §4.12's cellulose form
        w.open_path(proj_dir, create=True)
        wait(app, w)
        return cellulose_form(app, w, proj_dir)
    print("1. New project, ethanol with PCFF")
    w.open_path(proj_dir, create=True)
    wait(app, w)
    B.smiles.setText("CCO")
    B.name.setText("ethanol")
    B.build()
    wait(app, w)
    w.set_module(1)
    F.select("pcff")
    F.primary()
    wait(app, w)
    shot(w, IMG / "ff-05-pcff.png")
    callouts(IMG / "ff-05-pcff.png", ff_page_marks(F, w, full=False))
    print("2. INTERFACE FF models (filtered: silica)")

    def iff_list():
        from molforge.gui.views.interface import IffModelDialog
        d = IffModelDialog(w)
        d.filter.setText("silica_Q3")
        d.exec()
    modal_grab(app, "ff-06-iff-models.png", iff_list, lambda d: [
        _mark(d.filter, d, 1, "end"), _mark(d.list, d, 2, "inside"), _mark(d.reps[0], d, 3, "top"),
        _mark(d.ok, d, 4, "left")])
    print("3. A silica surface, the Build Interface form, the interface")
    w.set_module(0)
    B.open_iff_model("SILICA/silica_Q3_4_7OH_0pct_ion")
    wait(app, w)

    def iface_form():
        from molforge.gui.views.interface import InterfaceDialog
        InterfaceDialog(w.state.molecule, "PCFF-IFF", w).exec()
    modal_grab(app, "ff-07-interface-form.png", iface_form, form_marks)

    cellulose_form(app, w, proj_dir)
    B.build_interface({"smiles": "O", "name": "water", "count": 800, "density": 1.0, "thickness": None, "gap": 2.5,
                       "allow_cleave": False})
    wait(app, w, 600)
    shot(w, IMG / "ff-08-interface.png")
    callouts(IMG / "ff-08-interface.png", [_mark(B.show_box, w, 1, "right"), _mark(B.viewport, w, 2, "inside"),
                                           _mark(B.props, w, 3, "inside"), _mark(B.pack_status, w, 4, "left")])
    print("4. The Potential Manager")
    from molforge.core.potentials import from_file
    from molforge.gui.views.potentials import PotentialManagerDialog
    model = tools.tools_dir() / "_downloads" / "mace" / "mace-mp-0b3-medium.model"
    if model.is_file():
        from_file("mace-mp-0b3-medium", model)

    def manager():
        d = PotentialManagerDialog(w.tasks, w)
        d.import_files([str(Path(tools.lammps().require()).parent.parent / "Potentials" / "Cu_mishin1.eam.alloy")])
        d.status.clear()                                # the buttons' numbers go where the import message was
        d.exec()
    modal_grab(app, "ff-09-potential-manager.png", manager, lambda d: [
        _mark(d.table, d, 1, "inside"), _mark(btn(d, "Import Files…"), d, 2, "top"),
        _mark(btn(d, "Download Foundation Model…"), d, 3, "top"), _mark(d.use_btn, d, 4, "top"),
        _mark(d.cite_btn, d, 5, "top")])
    print("5. A potential for a crystal; the local run form")
    import numpy as np

    from molforge.core.model.system import Cell, System
    a = 5.43
    basis = np.array([[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]])
    basis = np.vstack([basis, basis + 0.25])
    pos = np.array([(b + [i, j, k]) * a for i in range(2) for j in range(2) for k in range(2) for b in basis])
    si = System("silicon")
    si.add_atoms(["Si"] * len(pos), pos)
    si.cell = Cell.orthorhombic(2 * a, 2 * a, 2 * a)
    w.state.set_molecule(si)
    w.set_module(1)
    F._fill_potentials()
    i = next((k for k in range(F.potential.count()) if "MACE" in F.potential.itemText(k)), 0)
    F.potential.setCurrentIndex(i)
    F.select("potential")
    F.primary()
    wait(app, w)
    shot(w, IMG / "ff-10-potential.png")
    callouts(IMG / "ff-10-potential.png", ff_page_marks(F, w, full=False))
    modal_grab(app, "ff-11-ase-run.png", lambda: F.run_potential_here(), form_marks, width=500)
    w.close()
    print("done; pictures in", IMG)
    return 0


SKIP_LARGE = {"shear.dat", "com.dat"}        # transport's per-step files: the result is read from the job record


def copy_example(src: Path, dst: Path) -> Path:
    """A copy of the example project ``src`` at ``dst`` for pictures, with every cluster detail replaced by the
    made-up ones of this script: host, alias, user, account, remote folder, key path, job numbers, this PC's name
    and home folder. Values are taken from the project's own job records, so none of them is written here. Copies
    neither the project's git history nor bundles' archives nor transport's per-step files. Raises if any replaced
    value is still found in the copy."""
    import json
    import re
    import sqlite3
    if dst.exists():
        if not (dst / ".manual_copy").is_file():
            raise SystemExit(f"{dst} exists and is not a copy this script made; give another --project")
        shutil.rmtree(dst)
    # QM bundles' returned folders (ORCA's binary files carry the cluster's paths) are not in any picture
    shutil.copytree(src, dst, ignore=lambda d, names: [n for n in names if n in SKIP_LARGE or n == ".git"
                                                       or n.endswith(".tgz") or n.startswith("qm-")])
    (dst / ".manual_copy").write_text("made by scripts/manual_shots.py --part 13\n")
    db = dst / ".molforge" / "jobs.sqlite"
    rep: dict[str, str] = {}
    con = sqlite3.connect(db)
    con.row_factory = sqlite3.Row
    rows = [dict(r) for r in con.execute("select * from jobs")]
    exported = [r["id"] for r in rows if r["status"] in ("exported", "submitted", "pending", "running")]

    def accounts(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k == "account" and isinstance(v, str) and v:
                    yield v
                else:
                    yield from accounts(v)
        elif isinstance(o, list):
            for v in o:
                yield from accounts(v)

    n_id = 0
    for r in rows:
        if r.get("host"):
            rep[r["host"]] = "login.hpc.example.edu"
        if r.get("profile"):
            rep[r["profile"]] = "mycluster"
        if r.get("owner_host"):
            rep[r["owner_host"]] = "workstation"
        if r.get("remote_dir"):
            rep[str(PurePosixPath(r["remote_dir"]).parent)] = "/work/you/molforge"
        m = re.search(r'-i "([^"]+)"', r.get("command") or "")
        if m:
            rep[m.group(1)] = "C:/Users/you/.ssh/molforge_mycluster_ed25519"
        m = re.search(r"(\S+)@" + re.escape(r.get("host") or "\0"), r.get("command") or "")
        if m:
            rep[m.group(1) + "@"] = "you@"
        if r.get("scheduler_id") and str(r["scheduler_id"]) not in rep:
            n_id += 1
            rep[str(r["scheduler_id"])] = str(1000 + n_id)
        for k in ("provenance", "summary", "notes"):
            try:
                for acct in accounts(json.loads(r.get(k) or "null")):
                    rep[acct] = "hpc_alloc_A" if acct.endswith("2026") else "hpc_alloc_B"
            except ValueError:
                pass
    home = str(Path.home())
    for h in (home, home.replace("\\", "/"), home.replace("\\", "\\\\")):
        rep[h] = "C:/Users/you"
    for s in (str(src), str(src).replace("\\", "/")):
        rep[s] = str(dst).replace("\\", "/")
    keys = sorted((k for k in rep if k and k != rep[k]), key=len, reverse=True)
    words = [k for k in keys if not k.isdigit()]      # job numbers only where they can be told from data

    def numbers_kept(f: Path) -> bool:
        return f.name.startswith(("data.", "dump.", "log.")) or f.suffix in (".dat", ".data", ".lammpstrj", ".cjson")

    def scrub(text: str, ks=None) -> str:
        for k in (keys if ks is None else ks):
            if k.isdigit():       # a job number, never the digits inside a coordinate (14.512345 is not job 512345)
                text = re.sub(rf"(?<![\d.]){k}(?![\d.])", rep[k], text)
            else:
                text = text.replace(k, rep[k])
        return text

    for jid in exported:          # bundles never submitted from here: the window would ask their scheduler
        con.execute("delete from jobs where id = ?", (jid,))
        con.execute("delete from job_events where job_id = ?", (jid,))
    for (table,) in con.execute("select name from sqlite_master where type='table'").fetchall():
        cols = [c[1] for c in con.execute(f"pragma table_info({table})")]
        for row in con.execute(f"select rowid, * from {table}").fetchall():
            new = {c: scrub(row[c]) for c in cols if isinstance(row[c], str) and scrub(row[c]) != row[c]}
            for c in new:
                con.execute(f"update {table} set {c} = ? where rowid = ?", (new[c], row["rowid"]))
    con.execute("update jobs set scheduler_id = NULL")
    con.commit()
    con.execute("vacuum")                             # no old pages keep the replaced values
    con.close()
    for f in sorted(dst.rglob("*"), reverse=True):
        if f.is_file() and f != db:
            try:
                t = f.read_text(encoding="utf-8")
            except (UnicodeDecodeError, OSError):
                t = None
            ks = words if numbers_kept(f) else keys
            if t is not None and scrub(t, ks) != t:
                f.write_text(scrub(t, ks), encoding="utf-8", newline="")
        if scrub(f.name) != f.name:
            f.rename(f.with_name(scrub(f.name)))
    def holds(k: str, data: bytes) -> bool:
        if k.isdigit():
            return re.search(rb"(?<![\d.])" + k.encode() + rb"(?![\d.])", data) is not None
        return k.encode() in data

    left = [(k, f) for f in dst.rglob("*") if f.is_file()
            for k in (words if numbers_kept(f) else keys) if len(k) > 3 and holds(k, f.read_bytes())]
    if left:
        raise SystemExit(f"{dst}: a cluster detail (to become {rep[left[0][0]]!r}) is left in {left[0][1]}")
    return dst


def part13(app, w, proj_dir, shot, grab):
    """Chapter 13 (examples): the example projects' own boxes and results, opened in the window as a reader opens
    them, so each picture is also a check that the window shows what the chapter reports. Each project is copied
    from ``--examples`` into the folder of ``--project`` first (copy_example: no cluster detail reaches a picture)."""
    import sqlite3

    from gui_demo import wait
    examples = Path(os.environ.get("MOLFORGE_EXAMPLES", ROOT / "workspace" / "examples"))
    proj_dir.mkdir(parents=True, exist_ok=True)
    B, F, P, J, A, C = w.views
    J.check_cluster_jobs = lambda *a, **k: None          # never ask a scheduler (the copies have no live jobs)

    def settle(cond=lambda: True, timeout=300):
        t0 = time.time()
        while (w.tasks.running or not cond()) and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.02)
        for _ in range(30):
            app.processEvents()
            time.sleep(0.02)

    def open_example(name):
        dst = copy_example(examples / name, proj_dir / name)
        w.open_path(dst)
        wait(app, w)
        settle()
        return dst

    def group_folder(dst, prop, pick=max):
        """The folder of the first replica of the property's largest (then latest) group."""
        con = sqlite3.connect(dst / ".molforge" / "jobs.sqlite")
        g = pick(con.execute("select n, created, id from job_groups where property = ?", (prop,)).fetchall())
        jid, res, jd = con.execute("select id, results_dir, job_dir from jobs where group_id = ? and status = "
                                   "'completed' order by replica", (g[2],)).fetchone()
        con.close()
        f = dst / res if res and (dst / res).is_dir() else dst / jd
        return f

    def property_shot(dst, prop, name, pick=max, latest=False):
        """``latest``: show the group's newest version, not the import-time one (a re-analysis the chapter reports)."""
        from PySide6.QtCore import QPoint, Qt
        from PySide6.QtWidgets import QSplitter
        w.set_module(4)
        A.load(group_folder(dst, prop, pick))
        settle(lambda: getattr(A, "frame_done", True))
        if latest and A.property.version.count() > 1:
            A.property.version.setCurrentIndex(A.property.version.count() - 1)
            settle()
        A.set_layout("one")
        for s in A.findChildren(QSplitter):                   # the results under the view: more room for the curves
            if s.orientation() == Qt.Orientation.Vertical:
                s.setSizes([300, 420])
        settle()
        bar = A.inspector.verticalScrollBar()                 # the Property card at the top of the inspector
        bar.setValue(A.property.mapTo(A.inspector.widget(), QPoint(0, 0)).y())
        settle()
        shot(w, IMG / name)
        pr = A.property
        plot = pr.plot if pr.plot.isVisible() else A.plot     # a result with no curve: the run's own plot
        m = [_tab_mark(A.results_tabs, w, 2, 1), _mark_at(plot, w, 2, QPoint(14, plot.height() - 14)),
             _mark(pr.title, w, 3, "left"), _mark(pr.version, w, 4, "end"), _mark(pr.report, w, 5, "left")]
        if getattr(pr, "form", None) is not None and pr.form.isVisible():
            m.append(_mark(pr.form, w, 6, "inside"))
        callouts(IMG / name, m)
        print("    ", A.property.title.text())
        print("    ", A.property.report.text().replace("\n", "\n      ")[:1200])

    def sorption_shot(folder: Path, name: str, show: str = "isotherm", **settings):
        """§9.11: a returned sorption bundle opened in Analyze: the Sorption module by itself, the isotherm beside
        its reference, numbered."""
        from PySide6.QtCore import QPoint
        w.set_module(4)
        A.load(folder)
        settle(lambda: A.property.run_result is not None)
        if show != "isotherm":
            A.property.form.fields["show"].setCurrentText(show)
            for k, v in settings.items():
                fld = A.property.form.fields[k]
                fld.setCurrentText(v) if hasattr(fld, "setCurrentText") else fld.setText(v)
            A.property.run_result = None
            A.property.reanalyse()
            settle(lambda: A.property.run_result is not None)
        settle()
        shot(w, IMG / name)
        pr = A.property
        marks = [_tab_mark(A.results_tabs, w, 2, 1), _mark_at(pr.plot, w, 2, QPoint(14, pr.plot.height() - 14)),
                 _mark(pr.title, w, 3, "left"), _mark(pr.report, w, 4, "left")]
        if show != "isotherm":                                 # the setting that switched the plot, scrolled to
            A.inspector.ensureWidgetVisible(pr.form)
            settle()
            shot(w, IMG / name)
            marks = [_tab_mark(A.results_tabs, w, 2, 1), _mark_at(pr.plot, w, 2, QPoint(14, pr.plot.height() - 14)),
                     _mark(pr.form.fields["show"], w, 3, "end"), _mark(pr.reanalyse_btn, w, 4, "left")]
        callouts(IMG / name, marks)
        print("    ", pr.report.text().replace("\n", "\n      ")[:1500])

    def box_shot(name, view=None):
        w.set_module(0)
        settle()
        if view:                                              # a slab or a stack seen from the side
            B.viewport.set_view(view)
            settle()
        shot(w, IMG / name)
        status = B.pack_status if B.pack_status.text() else B.network_status
        callouts(IMG / name, [_mark(B.show_box, w, 1, "right"), _mark(B.viewport, w, 2, "inside"),
                              _mark(B.props, w, 3, "inside"), _mark(status, w, 4, "left")])

    def scattering_shot(dst, name, **settings):
        """§13.22: a run's last frames through the Scattering modifier in Analyze, its S(q) on the plot."""
        from dataclasses import replace
        jobs = sorted(d for d in (dst / "jobs").iterdir() if any(d.glob("dump.*")))
        w.set_module(4)
        A.load(jobs[-1])
        settle(lambda: getattr(A, "frame_done", True))
        A.set_layout("one")
        A.slider.setValue(len(A.pipeline) - 1)
        settle()
        A.add_modifier("Scattering")
        j = A.selected
        A.replace_modifier(j, replace(A.pipeline.modifiers[j], **settings))
        A.compute(j)
        settle(lambda: not getattr(A, "running", False))
        A.select(j)
        settle()
        A.table_pick.setCurrentText("sq")
        settle()
        A.y_pick.setCurrentText("S")
        settle()
        A.inspector.verticalScrollBar().setValue(0)
        settle()
        shot(w, IMG / name)
        callouts(IMG / name, [_mark(A.sel_title, w, 1, "text"), _mark(A.table_pick, w, 2, "end"),
                              _mark(A.y_pick, w, 3, "end"), _mark(A.plot, w, 4, "inside")])

    shots = {
        "mma": lambda: (open_example("mma_adr31"), box_shot("ex-01-mma-box.png")),
        "ced": lambda: (property_shot(proj_dir / "mma_adr31", "cohesive_energy", "ex-02-mma-ced.png")),
        "ecdmc": lambda: (open_example("ec_dmc_adr31"),
                          property_shot(proj_dir / "ec_dmc_adr31", "cohesive_energy", "ex-03-ec-dmc-ced.png")),
        "peo": lambda: (open_example("peo"), box_shot("ex-04-peo-melt.png")),
        "silica": lambda: (open_example("silica_water"), box_shot("ex-05-silica-water.png", "front")),
        "epoxy": lambda: (open_example("egdge_hmda_adr31"), box_shot("ex-06-epoxy-network.png")),
        "tg": lambda: property_shot(proj_dir / "egdge_hmda_adr31", "tg_scan", "ex-07-epoxy-tg.png"),
        # §13.17: the one-network run at the default lengths (4 Dec 2026), then the three networks (9 Dec 2026)
        "alpha": lambda: (open_example("egdge_hmda_adr31"),
                          property_shot(proj_dir / "egdge_hmda_adr31", "thermal_expansion", "ex-08-epoxy-alpha.png",
                                        pick=lambda gs: max((g for g in gs if g[0] == 1 and g[1] < "2026-12-05"),
                                                            key=lambda g: g[1]))),
        "alpha3": lambda: (open_example("egdge_hmda_adr31"),
                           property_shot(proj_dir / "egdge_hmda_adr31", "thermal_expansion",
                                         "ex-20-epoxy-alpha-three.png", pick=lambda gs: max(gs, key=lambda g: g[1]))),
        "vitrimer": lambda: (open_example("ss_vitrimer"), box_shot("ex-09-vitrimer.png")),
        "weld": lambda: (open_example("ss_weld"), box_shot("ex-10-weld-stack.png", "front")),
        "ifss": lambda: (open_example("ifss_silica"), box_shot("ex-11-epoxy-on-silica.png", "front"),
                         property_shot(proj_dir / "ifss_silica", "adhesion", "ex-12-adhesion.png"),
                         property_shot(proj_dir / "ifss_silica", "interfacial_shear", "ex-13-ifss-three.png")),
        "ethanol": lambda: (open_example("ethanol_transport"),
                            property_shot(proj_dir / "ethanol_transport", "viscosity", "ex-14-ethanol-viscosity.png"),
                            property_shot(proj_dir / "ethanol_transport", "self_diffusion",
                                          "ex-15-ethanol-diffusion.png")),
        # §13.19 (ADR-0034): the runs the record keeps are each property's latest group
        "heat": lambda: (open_example("ethanol_transport"),
                         property_shot(proj_dir / "ethanol_transport", "thermal_conductivity",
                                       "ex-16-ethanol-kappa.png", pick=lambda gs: max(gs, key=lambda g: g[1])),
                         property_shot(proj_dir / "ethanol_transport", "dielectric_constant",
                                       "ex-17-ethanol-epsilon.png", pick=lambda gs: max(gs, key=lambda g: g[1])),
                         property_shot(proj_dir / "ethanol_transport", "surface_tension",
                                       "ex-18-ethanol-gamma.png", pick=lambda gs: max(gs, key=lambda g: g[1]))),
        # §13.23: creep of the three networks at 0.3 and 0.6 of yield (the re-analysis with per-network checks)
        "creep": lambda: (open_example("egdge_hmda_adr31"),
                          property_shot(proj_dir / "egdge_hmda_adr31", "creep", "ex-34-epoxy-creep.png",
                                        latest=True)),
        "epoxykappa": lambda: (open_example("egdge_hmda_adr31"),
                               property_shot(proj_dir / "egdge_hmda_adr31", "thermal_conductivity",
                                             "ex-19-epoxy-kappa.png")),
        # §13.20: the §13.16 epoxy cured against the cellulose Iβ (110) face (network 1, the project's system)
        "cellulose": lambda: (open_example("epoxy_cellulose"), box_shot("ex-21-epoxy-on-cellulose.png", "front"),
                              property_shot(proj_dir / "epoxy_cellulose", "adhesion", "ex-22-cellulose-adhesion.png",
                                            latest=True),
                              property_shot(proj_dir / "epoxy_cellulose", "interfacial_shear",
                                            "ex-23-cellulose-ifss.png", latest=True)),
        # §13.21: the same epoxy cured against pristine graphite (001) (network 1, the project's system)
        "epoxygraphite": lambda: (open_example("epoxy_graphite"), box_shot("ex-24-epoxy-on-graphite.png", "front"),
                                  property_shot(proj_dir / "epoxy_graphite", "adhesion", "ex-25-graphite-adhesion.png",
                                                latest=True),
                                  property_shot(proj_dir / "epoxy_graphite", "interfacial_shear",
                                                "ex-26-graphite-ifss.png", latest=True)),
        # §13.21: the same epoxy cured against oxidised graphite (network 1, the project's system)
        "epoxygraphiteox": lambda: (open_example("epoxy_graphite_ox"),
                                    box_shot("ex-30-epoxy-on-oxidised-graphite.png", "front"),
                                    property_shot(proj_dir / "epoxy_graphite_ox", "adhesion",
                                                  "ex-31-oxidised-adhesion.png", latest=True),
                                    property_shot(proj_dir / "epoxy_graphite_ox", "interfacial_shear",
                                                  "ex-32-oxidised-ifss.png", latest=True)),
        # §13.25: the 50 % P(S-co-nBA) melt and its Tg rescan (540 -> 300 K, the project's latest Tg group)
        "copolymer": lambda: (open_example("psba/psba50"), box_shot("ex-38-psba50-box.png"),
                              property_shot(proj_dir / "psba" / "psba50", "tg_scan", "ex-39-psba50-tg.png")),
        # §13.22: water's X-ray S(q) from the last 200 frames (200 ps) of its NPT run
        "scattering": lambda: (open_example("water_tip3p"),
                               scattering_shot(proj_dir / "water_tip3p", "ex-29-water-sq.png", start=-200,
                                               q_max=12.0, bins=120)),
        # §9.11: GCMC isotherms in silicalite-1 (ADR-0039), the returned bundles beside TraPPE-zeo's own isotherms
        "sorption": lambda: (sorption_shot(examples / "sorption_silicalite" / "ch4_308K", "an-09-sorption-ch4.png"),
                             sorption_shot(examples / "sorption_silicalite" / "ch4_308K", "an-10-sorption-qst.png",
                                           show="q_st"),
                             sorption_shot(examples / "sorption_silicalite" / "co2_305K", "an-11-sorption-sitemap.png",
                                           show="site_map", map_axis="b")),
    }
    only = [s for s in os.environ.get("MOLFORGE_SHOTS", "").split(",") if s] or list(shots)
    for key in only:
        print(key)
        shots[key]()
    w.close()
    print("done; pictures in", IMG)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
