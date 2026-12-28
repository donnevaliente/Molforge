"""Window sweep: open MolForge's window off screen in a given state and use every menu command and every enabled button
of every page and dialog, answering file choosers and questions in several ways. Any uncaught Python error, and any
background task that failed with an error that is not one of MolForge's own, is listed.

States: none (no project), empty (new project), broken (its saved files cut short), mol (a molecule), typed, box (packed, with a protocol).
Answers: cancel (dismiss everything) and accept (press OK, choose a file that is not what was asked for).

    .venv\\Scripts\\python.exe scripts\\gui_sweep.py [--states none empty ...] [--answers cancel accept] [--jobs 3]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

STATES = ("none", "empty", "broken", "mol", "typed", "box")
# not used: they leave the window (browser, Explorer, a shell), quit, or install programs
SKIP = {"Quit", "Reveal Project Folder", "User Manual", "New Terminal on This PC", "Activity", "Minimize",
        "Python Console"}
FREEZE_S = 2.0
N_PROPS = 4                 # the property protocols are swept in this many parts
SKIP_BUTTON = ("install", "open website", "download", "show in folder", "reveal", "show in explorer", "terminal",
               "open in", "build lammps", "manual", "generate")


def child(state: str, answer: str, out: Path, part: str = "all") -> None:
    from molforge.core.home import isolate
    isolate()
    from PySide6.QtCore import QCoreApplication, Qt, QTimer
    from PySide6.QtWidgets import (
        QAbstractButton,
        QApplication,
        QCheckBox,
        QComboBox,
        QDialog,
        QDialogButtonBox,
        QDoubleSpinBox,
        QFileDialog,
        QInputDialog,
        QLineEdit,
        QListWidget,
        QMessageBox,
        QSpinBox,
        QTabBar,
        QTabWidget,
        QWidget,
    )
    QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    app = QApplication([])
    import faulthandler
    if os.environ.get("SWEEP_DUMP"):
        faulthandler.dump_traceback_later(float(os.environ["SWEEP_DUMP"]), exit=True)
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager

    root = Path(tempfile.mkdtemp(prefix="mf_gui_sweep_"))
    os.chdir(root)
    wrong = root / "wrong_file.txt"
    wrong.write_text("this is not the file you asked for\n")
    plain = root / "plain"
    plain.mkdir()
    found, where = [], ["start"]

    def note(kind, summary, tb=""):
        key = (kind, summary[:160], tb[-400:])
        if key not in {f["key"] for f in found}:
            found.append({"key": key, "kind": kind, "at": where[0], "error": summary[:400], "tb": tb[-1500:]})
            out.write_text(json.dumps([{k: v for k, v in f.items() if k != "key"} for f in found], indent=1),
                           encoding="utf-8")

    sys.excepthook = lambda t, e, tb: note("UNCAUGHT", f"{t.__name__}: {e}",
                                           "".join(traceback.format_exception(t, e, tb)))
    yes = answer == "accept"
    QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: (str(wrong) if yes else "", ""))
    QFileDialog.getOpenFileNames = staticmethod(lambda *a, **k: ([str(wrong)] if yes else [], ""))
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(root / "saved.out") if yes else "", ""))
    QFileDialog.getExistingDirectory = staticmethod(lambda *a, **k: str(plain) if yes else "")
    QInputDialog.getText = staticmethod(lambda *a, **k: ("sweep", yes))
    QInputDialog.getItem = staticmethod(lambda p, t, lab, items, *a, **k: (items[0] if items else "", yes))
    QInputDialog.getInt = staticmethod(lambda *a, **k: (1, yes))
    B = QMessageBox.StandardButton
    for f in ("question", "warning", "information", "critical"):
        setattr(QMessageBox, f, staticmethod(lambda *a, **k: B.Yes if yes else B.Cancel))

    beat, stop = [time.time()], [False]
    main_id = threading.get_ident()

    def watch():
        """Where the window stands still: the main thread's stack once it has not come back for FREEZE_S."""
        said = 0.0
        while not stop[0]:
            time.sleep(0.25)
            b = beat[0]
            if time.time() - b > FREEZE_S and said != b:
                said = b
                fr = sys._current_frames().get(main_id)
                st = [x for x in traceback.extract_stack(fr) if "molforge" in x.filename and "scripts" not in x.filename]
                at = " < ".join(f"{Path(x.filename).stem}:{x.lineno} {x.name}" for x in reversed(st[-7:]))
                # a thread inside a C library that does not let go of Python's lock freezes the window as well
                for k, f in sys._current_frames().items():
                    ot = [x for x in traceback.extract_stack(f) if "molforge" in x.filename and "scripts" not in x.filename]
                    if k not in (main_id, threading.get_ident()) and ot:
                        at += " || other thread: " + " < ".join(f"{Path(x.filename).stem}:{x.lineno} {x.name}"
                                                                for x in reversed(ot[-4:]))
                place = where[0]
                while beat[0] == b and time.time() - b < 120:
                    time.sleep(0.1)
                note("FROZE", f"{time.time() - b:.0f} s: {at}")
                found[-1]["at"] = place
    # the window's own event loop: it also runs while a waiting window is shown, and stops when the window is frozen
    alive = QTimer()
    alive.timeout.connect(lambda: beat.__setitem__(0, time.time()))
    alive.start(50)
    threading.Thread(target=watch, daemon=True).start()

    def pump(s=0.05):
        t0 = time.time()
        while time.time() - t0 < s:
            beat[0] = time.time()
            app.processEvents()
            time.sleep(0.005)

    pressed: set = set()

    def press_all(w, budget=25.0):
        """Every visible, enabled button of ``w`` once, not the ones that close it."""
        t0 = time.time()
        for b in w.findChildren(QAbstractButton):
            try:
                text = (b.text() or b.accessibleName() or b.objectName()).replace("&", "")
                low = text.lower()
                if (not b.isVisible() or not b.isEnabled() or low in ("ok", "cancel", "close", "yes", "no", "")
                        or any(s in low for s in SKIP_BUTTON)):
                    continue
                key = (type(w).__name__, text)
                if key in pressed:
                    continue
                if time.time() - t0 > budget:
                    note("TIME", f"{type(w).__name__}: not every button was reached")
                    break
                pressed.add(key)
                old, where[0] = where[0], f"{where[0]} > [{type(w).__name__}] {text!r}"
                b.click()
                pump(0.03)
                where[0] = old
            except RuntimeError:                     # deleted by an earlier press
                continue

    def poke_all(w, budget=20.0):
        """Every drop-down through its items, every number field to its ends, every check box both ways."""
        t0 = time.time()
        old, where[0] = where[0], where[0]
        for nth, x in enumerate(w.findChildren(QWidget)):
            if time.time() - t0 > budget:
                note("TIME", f"{type(w).__name__}: not every field was reached")
                break
            try:
                if not x.isVisible() or not x.isEnabled():
                    continue
                name = x.accessibleName() or x.objectName() or f"{type(x).__name__} {nth}"
                key = (type(w).__name__, type(x).__name__, name)
                if key in pressed:
                    continue
                if isinstance(x, QComboBox):
                    pressed.add(key)
                    was = x.currentIndex()
                    for i in [*range(min(x.count(), 12)), was]:
                        where[0] = f"{old} > [{type(w).__name__}] {name} = {x.itemText(i)!r}"
                        x.setCurrentIndex(i)
                        x.activated.emit(i)
                        pump(0.01)
                elif isinstance(x, QSpinBox | QDoubleSpinBox):
                    pressed.add(key)
                    was = x.value()
                    for v in (x.minimum(), x.maximum(), was):
                        where[0] = f"{old} > [{type(w).__name__}] {name} = {v}"
                        x.setValue(v)
                        x.editingFinished.emit()
                        pump(0.01)
                elif isinstance(x, QCheckBox):
                    pressed.add(key)
                    for _ in range(2):
                        where[0] = f"{old} > [{type(w).__name__}] {name} toggled"
                        x.click()
                        pump(0.01)
                elif isinstance(x, QLineEdit) and not x.isReadOnly() and not isinstance(
                        x.parent(), QSpinBox | QDoubleSpinBox | QComboBox):
                    pressed.add(key)
                    was = x.text()
                    for v in ("", "???", "1e999", "é/\\:*", was):
                        where[0] = f"{old} > [{type(w).__name__}] {name} = {v!r}"
                        x.setText(v)
                        x.textEdited.emit(v)
                        x.editingFinished.emit()
                        pump(0.01)
            except RuntimeError:
                continue
        where[0] = old

    def try_all(w, budget=25.0, tabs=True):
        """Fields and buttons, on every tab and stacked page of ``w``."""
        if yes:
            poke_all(w, budget)
        press_all(w, budget)
        if not tabs:
            return
        for t in [*w.findChildren(QTabWidget), *w.findChildren(QTabBar), *w.findChildren(QListWidget)]:
            try:
                n = t.count()
                was = t.currentIndex() if not isinstance(t, QListWidget) else t.currentRow()
                go = t.setCurrentIndex if not isinstance(t, QListWidget) else t.setCurrentRow
                if not t.isVisible() or n < 2 or isinstance(t.parent(), QTabWidget):
                    continue
                for i in range(min(n, 40)):
                    if i != was:
                        go(i)
                        pump(0.05)
                        if yes:
                            poke_all(w, budget)
                        press_all(w, budget)
                go(was)
            except RuntimeError:
                continue

    real_exec = QDialog.exec
    depth = [0]

    def fake_exec(d, *a):
        depth[0] += 1
        try:
            if depth[0] > 4:
                return 0
            d.show()
            pump(0.05)
            old, where[0] = where[0], f"{where[0]} > {type(d).__name__}"
            if yes and not isinstance(d, QMessageBox):
                try_all(d)
                ok = [b for bb in d.findChildren(QDialogButtonBox) for b in bb.buttons()
                      if bb.buttonRole(b) in (QDialogButtonBox.ButtonRole.AcceptRole, QDialogButtonBox.ButtonRole.YesRole)]
                if ok and not any(b.isEnabled() for b in ok):
                    d.reject()                         # its OK is greyed out: the user cannot accept it either
                elif ok:
                    next(b for b in ok if b.isEnabled()).click()
                    if d.isVisible():                  # it refused the input and said why
                        d.reject()
                else:
                    d.accept()
                res = QDialog.result(d)
            else:
                d.reject()
                res = 0
            pump(0.05)
            where[0] = old
            return res
        finally:
            depth[0] -= 1
    QDialog.exec = fake_exec
    QMessageBox.exec = fake_exec
    assert real_exec is not fake_exec

    w = MainWindow(ThemeManager(app))
    w.show()

    def settle(limit=60.0):
        t0 = time.time()
        pump(0.05)
        while w.tasks.running and time.time() - t0 < limit:
            pump(0.05)
        for t in list(w.tasks.running.values()):
            t.cancel()
        if w.tasks.running:
            t0 = time.time()
            while w.tasks.running and time.time() - t0 < 10:
                pump(0.05)

    orig_end = w.tasks._end

    def end(t, outcome, cb, payload):
        if outcome.startswith("failed: ") and isinstance(payload, str):
            name = outcome[8:].split(":")[0]
            if name in ("AttributeError", "KeyError", "IndexError", "TypeError", "NameError", "UnboundLocalError",
                        "ZeroDivisionError", "AssertionError", "UnicodeDecodeError", "JSONDecodeError",
                        "NotADirectoryError", "RecursionError", "StopIteration", "LinAlgError"):
                note("TASK", f"{t.name}: {outcome}", payload)
        orig_end(t, outcome, cb, payload)
    w.tasks._end = end

    def reset():
        """The state the sweep is about, as a fresh project."""
        from molforge.core.home import molforge_home
        molforge_home()
        n = len(list(root.glob("proj*")))
        if state == "none":
            return
        w.open_path(root / f"proj{n}", create=True)
        if state == "broken":                  # a project whose saved files were cut short
            from molforge.core.build.rdkit_bridge import from_smiles
            w.state.set_molecule(from_smiles("CCO", "ethanol"))
            w.state.persist()
            for f in (*(root / f"proj{n}" / "structures").glob("*"), root / f"proj{n}" / ".molforge/session.json"):
                f.write_bytes(f.read_bytes()[:150])
            w.open_path(root / f"proj{n}")
            return
        if state == "empty":
            return
        from molforge.core.build.rdkit_bridge import from_smiles
        w.state.set_molecule(from_smiles("CCO", "ethanol"))
        if state == "mol":
            return
        import copy
        if "typed" not in cache:
            import numpy as np

            from molforge.core.ff.charges import gasteiger
            from molforge.core.ff.gaff import assign_gaff
            m = from_smiles("CCO", "ethanol")
            res = assign_gaff(m, allow_analogs=True)
            m.atoms["charge"] = np.asarray(gasteiger(m).charges, float)
            cache["typed"] = (m, res)
        m, res = copy.deepcopy(cache["typed"])
        w.state.set_molecule(m)
        w.state.typing = res
        w.state.typing_changed.emit()
        if state == "typed":
            return
        if "box" not in cache:
            from molforge.core.build.packmol import PackSpec, pack
            cache["box"] = pack([PackSpec(m, 150)], density_g_cm3=0.6).system
        w.state.box = copy.deepcopy(cache["box"])
        w.state.box_changed.emit()
        w.set_module(2)
        w.views[2].create_protocol()
        settle(20)
    cache: dict = {}

    where[0] = f"setting up {state}"
    try:
        reset()
    except Exception as e:
        note("SETUP", f"{type(e).__name__}: {e}", traceback.format_exc())
        raise
    QTimer.singleShot(0, lambda: None)
    t_all = time.time()
    n_act = 0
    for a in list(w.actions_registry) if part in ("all", "menu") else ():
        name = a.text().replace("&", "")
        if name in SKIP:
            continue
        where[0] = name
        mol, box = w.state.molecule, w.state.box
        print(f"AT {name} (molecule {mol and (mol.name, mol.n_atoms)}, box {box and (box.name, box.n_atoms)})", flush=True)
        n_act += 1
        try:
            a.trigger()
            settle(15)
            for d in app.topLevelWidgets():            # windows opened without exec()
                if isinstance(d, QDialog) and d.isVisible():
                    if yes:
                        try_all(d)
                    d.close()
            settle(5)
        except Exception as e:
            note("RAISED", f"{type(e).__name__}: {e}", traceback.format_exc())
        if state != "none" and (w.state.project is None or (state in ("mol", "typed", "box")
                                                            and w.state.molecule is None)):
            reset()
        if time.time() - t_all > 420:
            note("TIME", f"stopped after {n_act} commands")
            break
    for k in range(len(w.views)) if part in ("all", "pages") else ():
        if state != "none":
            reset()
        w.set_module(k)
        pump(0.1)
        where[0] = f"page {k}"
        print(f"AT page {k}", flush=True)
        try_all(w.views[k], 240)
        settle(15)
    if part.startswith("props") and state == "box":       # every property protocol's own form and buttons
        from molforge.gui.views import protocol as pv
        ids = sorted(pv.PROTOCOLS)[int(part[5:])::N_PROPS]
        for pid in ids:
            where[0] = f"property protocol {pid}"
            print(f"AT {where[0]}", flush=True)
            w.set_module(2)
            try:
                w.views[2].set_property(pid)
                settle(10)
                if w.views[2].prop.s is None:
                    print(f"   {pid}: did not start: {w.views[2].sync.text()}", flush=True)
                    continue
                pressed.clear()
                try_all(w.views[2].prop, 60, tabs=False)
                settle(4)
            except Exception as e:
                note("RAISED", f"{type(e).__name__}: {e}", traceback.format_exc())
            n_act += 1
    where[0] = "closing"
    w.close()
    pump(0.2)
    out.write_text(json.dumps([{k: v for k, v in f.items() if k != "key"} for f in found], indent=1), encoding="utf-8")
    print(f"DONE {n_act} commands, {len(pressed)} buttons and fields, {time.time() - t_all:.0f} s", flush=True)
    sys.stdout.flush()
    from molforge.core.tools import end_process
    end_process(0)


def run_tree(cmd: list[str], timeout: float, env: dict) -> tuple[str, str, int | str]:
    """The command's output and exit code; at the timeout the whole process tree is ended (LAMMPS, Open Babel)."""
    import psutil
    with tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as o, \
            tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as e:
        p = subprocess.Popen(cmd, stdout=o, stderr=e, env=env)
        try:
            rc: int | str = p.wait(timeout)
        except subprocess.TimeoutExpired:
            for c in (*psutil.Process(p.pid).children(recursive=True), p):
                try:
                    c.kill()
                except psutil.NoSuchProcess:
                    pass
            p.wait()
            rc = "timeout"
        o.seek(0)
        e.seek(0)
        return o.read(), e.read(), rc


def run(case) -> dict:
    state, answer, part = case
    out = Path(tempfile.mkdtemp(prefix="mf_gui_out_")) / "found.json"
    env = {**os.environ, "MOLFORGE_OFFLINE": "1", "QT_QPA_PLATFORM": "offscreen", "PYTHONIOENCODING": "utf-8",
           "PYTHONFAULTHANDLER": "1"}
    stdout, stderr, rc = run_tree([sys.executable, __file__, "--child", state, answer, str(out), part], 900, env)
    lines = [ln for ln in stdout.splitlines() if ln.startswith(("AT ", "DONE "))]
    found = json.loads(out.read_text(encoding="utf-8")) if out.exists() else []
    if rc != 0:
        found.append({"kind": "DIED", "at": lines[-1] if lines else "start", "error": f"exit {rc}",
                      "tb": stderr[-2500:]})
    return {"state": state, "answer": answer, "part": part, "last": lines[-1] if lines else "", "found": found,
            "stderr": stderr[-4000:]}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--states", nargs="*", default=STATES)
    ap.add_argument("--answers", nargs="*", default=("cancel", "accept"))
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--parts", nargs="*", help="menu, pages, props (all by default)")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--child", nargs=4)
    a = ap.parse_args()
    if a.child:
        child(a.child[0], a.child[1], Path(a.child[2]), a.child[3])
        return 0
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(run, [(s, x, p) for s in a.states for x in a.answers for p in (
            "menu", "pages", *(f"props{k}" for k in range(N_PROPS) if s == "box" and x == "accept"))
            if not a.parts or p.rstrip("0123456789") in a.parts]))
    if a.out:
        a.out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    for r in res:
        print(f"== {r['state']}/{r['answer']}/{r['part']}: {len(r['found'])} problem(s); {r['last']}")
        for f in r["found"]:
            print(f"   {f['kind']} at {f['at']}: {f['error'][:220]}")
    return 1 if any(r["found"] for r in res) else 0


if __name__ == "__main__":
    raise SystemExit(main())
