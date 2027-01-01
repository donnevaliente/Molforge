"""MolForge GUI entry point: ``molforge-gui [project_dir]``.

The installed app (PyInstaller) has no ``python -m``: worker processes start it as ``MolForge.exe --molforge-module
<module> [args]`` (``core.tools.module_cmd``), handled here before anything else loads.
"""
from __future__ import annotations

import sys
from pathlib import Path


def run_module(argv: list[str]) -> int:
    """``--molforge-module <module> [args]``: run that module as ``__main__``, as ``python -m`` would."""
    import runpy

    from molforge.core import tools
    tools.hide_child_consoles()                 # a worker of the installed app has no console either
    module = argv[2]
    sys.argv = [module, *argv[3:]]
    runpy.run_module(module, run_name="__main__", alter_sys=True)
    return 0


def selftest(report: str | None = None) -> int:
    """``MolForge.exe --selftest [report.txt]``: open the main window off screen, check what it needs, close it.
    Exit code 0 when it worked (the installer's smoke test; the window app has no console, so the report goes to a
    file)."""
    import os
    import traceback
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    lines, rc = [], 0
    try:
        from PySide6.QtWidgets import QApplication

        from molforge import __version__
        from molforge.core import tools, toolsetup
        app = QApplication.instance() or QApplication([sys.argv[0]])
        from .mainwindow import MainWindow
        from .theme import ThemeManager
        w = MainWindow(ThemeManager(app))
        w.show()
        app.processEvents()
        lines.append(f"MolForge {__version__}: the window opened ({len(w.views)} pages)")
        # the compiled standard-library modules MolForge uses: the first Linux package opened its window but had a
        # system libexpat too old for its pyexpat, and every XML import failed (2026-12-21)
        import importlib
        bad = []
        for m in ("pyexpat", "_ssl", "_hashlib", "zlib", "_ctypes"):
            try:
                importlib.import_module(m)
            except Exception as e:                  # reported, and the self-test fails
                bad.append(f"{m} ({e})")
        try:
            import xml.etree.ElementTree as ET
            ET.fromstring("<a><b/></a>")
        except Exception as e:
            bad.append(f"XML parsing ({e})")
        if bad:
            rc = 1
            lines.append("standard library modules failed: " + "; ".join(bad))
        else:
            lines.append("standard library modules: ok")
        lines.append(f"frozen: {tools.frozen()}; tools folder: {tools.tools_dir()}")
        for r in toolsetup.status_table():
            lines.append(f"  {'ok' if r['ok'] else 'missing':8s}{r['title']}: {r['path'] or r['link']}")
        w.close()
    except Exception:
        rc = 1
        lines.append(traceback.format_exc())
    text = "\n".join(lines) + "\n"
    if report:
        Path(report).write_text(text, encoding="utf-8")
    else:
        print(text)
    return rc


# the steps the loading screen names, in order: how far start-up is when each begins (in %), and what it imports.
# shortcut: the percentages are one Windows PC's timings (2026-12-30); re-time them if the bar visibly stalls
_STEPS = (("Loading the 3D view…", 0, ("vtkmodules.vtkRenderingOpenGL2", "molforge.gui.widgets.viewport")),
          ("Loading chemistry…", 30, ("rdkit.Chem", "molforge.core.build.rdkit_bridge")),
          ("Loading force fields…", 33, ("molforge.core.ff.plugins", "molforge.gui.views.forcefield")),
          ("Loading the analysis pipeline…", 43, ("molforge.core.analysis.pipeline", "molforge.gui.views.analyze")),
          ("Loading plugins…", 45, ("molforge.core.plugins",)),
          ("Opening the window…", 46, ("molforge.gui.mainwindow",)))


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv if argv is None else argv
    if len(argv) > 2 and argv[1] == "--molforge-module":
        return run_module(argv)
    if len(argv) > 1 and argv[1] == "--selftest":
        return selftest(argv[2] if len(argv) > 2 else None)
    from PySide6.QtCore import QCoreApplication, Qt
    from PySide6.QtWidgets import QApplication

    from molforge.core import tools
    tools.hide_child_consoles()                 # before anything starts a program
    # Qt WebEngine (embedded terminal) needs shared GL contexts set before the application exists
    QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    app = QApplication.instance() or QApplication(argv)
    app.setApplicationName("MolForge")
    app.setOrganizationName("MolForge")
    from molforge import __version__
    from molforge.core import diagnostics

    diagnostics.setup("gui")                    # first: a failed start-up must reach the log
    splash = None
    try:
        from .splash import Splash, app_icon
        app.setWindowIcon(app_icon())
        splash = Splash(__version__)
        splash.show()
        app.processEvents()
        import importlib
        for text, percent, modules in _STEPS:
            splash.message(text, percent)
            for m in modules:
                try:
                    importlib.import_module(m)
                except ImportError:                    # an optional part (VTK without OpenGL): the window copes
                    pass
        from .mainwindow import MainWindow
        from .theme import ThemeManager

        splash.message("Building the window…", 65)
        theme = ThemeManager(app)
        w = MainWindow(theme)
        # the dialog for uncaught errors (the installed window has no console)
        from .report import ErrorRelay
        w.error_relay = ErrorRelay(w)
        w.ask_on_close = True                       # work still running is asked about, then stopped
        diagnostics.setup("gui", on_error=w.error_relay)
        if len(argv) > 1:
            root = Path(argv[1]).absolute()
            if root.is_file():                         # a file of a project (molforge.toml, a structure): open its project
                root = next((d for d in root.parents if (d / "molforge.toml").is_file()), root.parent)
            # a project reopens with its state; a new or empty folder becomes a project (as before)
            splash.message(f"Opening {root.name}…", 90)
            try:
                create = not root.exists() or not any(root.iterdir())
            except OSError:                            # unreadable: open_path says why
                create = False
            w.open_path(root, create=create)
        w.show()
    except Exception as e:
        diagnostics.log.exception("MolForge could not start")
        if splash is not None:
            splash.finish()
        from PySide6.QtWidgets import QMessageBox
        QMessageBox.critical(None, "MolForge could not start",
                             f"{type(e).__name__}: {e}\n\nDetails are in "
                             f"{diagnostics.log_dir() / diagnostics.LOG_NAME}")
        return 1
    splash.finish()
    from .console import shutdown_kernel
    app.aboutToQuit.connect(shutdown_kernel)       # the Python console's kernel, if it was started
    rc = app.exec()
    if w.tasks.running:                            # a task that does not look at Cancel: Qt would wait for it, unseen
        diagnostics.shutdown()
        tools.end_process(rc)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
