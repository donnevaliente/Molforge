"""Embedded cluster terminal: xterm.js in Qt WebEngine on the session's existing SSH connection.

Decision 2026-11-16 (minimal version before Phase 3; the two-pane SFTP browser moves to Phase 4/5):
* **No second sign-in.** The shell is a PTY channel on the shared, already authenticated
  connection (``RemoteSession.open_shell``). If the connection has dropped, the sign-in runs
  through the pane's ``GuiPrompter``, created on the UI thread, from a worker task, never from
  the UI thread itself.
* **Bytes, not text.** SSH output reaches the page as raw bytes (base64 over QWebChannel), and
  xterm.js decodes the UTF-8. Keystrokes go back UTF-8-encoded. Window resizes are forwarded to
  the PTY.
* **Offline.** xterm.js 5.5.0 and addon-fit 0.10.0 are vendored in ``assets/xterm`` (MIT,
  npm-integrity verified, sha256 in ``assets/xterm/VENDORED.md``). The page loads nothing from the
  network.
* Copy: Ctrl+Shift+C; paste: Ctrl+Shift+V or the context menu. Ctrl+C is the shell's interrupt.
* **Sizes the remote side can trust.** A collapsed or tiny panel makes xterm.js fit 1 row, and
  programs such as ``ps`` then report "screen size is bogus". So a size below ``MIN_COLS`` x
  ``MIN_ROWS`` is never sent: resizes to it are ignored (the last good size stays), and a shell
  opened in a tiny panel starts at 80 x 24. Opening a terminal enlarges the panel, and *Maximize
  Terminal* gives it the whole window height.
* **This PC** (2026-11-20): a tab can also be a shell on this computer (``localshell.py``: Git Bash, else
  PowerShell), for the commands that must start on the PC: ``scp`` up and back, ``ssh host "squeue"``. A cluster tab
  is a shell *on* the cluster, where those commands cannot work. Cluster aliases are ssh host names there.
"""
from __future__ import annotations

import base64
import json
from pathlib import Path

from PySide6.QtCore import Property, QCoreApplication, QEvent, QObject, Qt, QUrl, Signal, Slot
from PySide6.QtGui import QGuiApplication, QKeySequence, QShortcut
from PySide6.QtWidgets import QHBoxLayout, QMenu, QStackedWidget, QTabWidget, QToolButton, QVBoxLayout, QWidget

from molforge.core.remote.profile import ClusterProfile, list_profiles

from .widgets.common import label

ASSETS = Path(__file__).parent / "assets" / "xterm"
MIN_COLS, MIN_ROWS = 20, 5          # never send a smaller PTY size to the cluster
DEFAULT_SIZE = (80, 24)


def pty_size(cols: int, rows: int) -> tuple[int, int] | None:
    """The size to send to the PTY, or None when the view is too small to mean anything."""
    return (int(cols), int(rows)) if cols >= MIN_COLS and rows >= MIN_ROWS else None


def xterm_options(theme) -> dict:
    """xterm.js options from the design tokens (follows light/dark and the text size)."""
    f = theme.mono_font()
    return {"fontFamily": f"'{f.family()}', Consolas, monospace", "fontSize": round(f.pointSizeF() * 96 / 72),
            "theme": {"background": theme.t("bg.surface"), "foreground": theme.t("text.primary"),
                      "cursor": theme.t("accent"), "cursorAccent": theme.t("bg.surface"),
                      "selectionBackground": theme.t("accent") + "59"}}     # accent at 35 % opacity


class TerminalBridge(QObject):
    """The object the page sees as ``bridge`` (QWebChannel)."""

    output = Signal(str)            # base64 bytes -> xterm.write
    notice = Signal(str)            # dim status line in the terminal
    options_changed = Signal(str)   # JSON xterm options
    focus_requested = Signal()
    refit = Signal()                # ask xterm.js to fit its container again
    typed = Signal(bytes)
    size = Signal(int, int)
    page_ready = Signal(int, int)

    def __init__(self, options: dict):
        super().__init__()
        self._initial = json.dumps(options)

    def _get_initial(self) -> str:
        return self._initial

    initial_options = Property(str, _get_initial, constant=True)

    @Slot(str)
    def input(self, data: str) -> None:
        self.typed.emit(data.encode("utf-8"))

    @Slot(str)
    def input_binary(self, data: str) -> None:
        self.typed.emit(data.encode("latin-1"))

    @Slot(int, int)
    def resized(self, cols: int, rows: int) -> None:
        self.size.emit(cols, rows)

    @Slot(int, int)
    def ready(self, cols: int, rows: int) -> None:
        self.page_ready.emit(cols, rows)


class TerminalSession(QWidget):
    """One terminal tab: a shell on ``profile``'s shared connection, optionally starting in ``cwd``; with
    ``profile=None``, a shell on this PC (``cwd`` is then a local folder)."""

    data_in = Signal(bytes)          # emitted on the SSH loop thread, delivered queued to this (UI) thread
    exited = Signal(int)
    title_changed = Signal(str)

    def __init__(self, profile: ClusterProfile | None, tasks, prompter, theme, cwd: str | None = None):
        super().__init__()
        from PySide6.QtWebChannel import QWebChannel
        from PySide6.QtWebEngineCore import QWebEngineSettings
        from PySide6.QtWebEngineWidgets import QWebEngineView
        self.profile, self.tasks, self.prompter, self.theme, self.cwd = profile, tasks, prompter, theme, cwd
        self.shell = None
        self._opening = False
        self.cols, self.rows = DEFAULT_SIZE
        self.bridge = TerminalBridge(xterm_options(theme))
        self.view = QWebEngineView(self)
        self.view.setAccessibleName(f"Terminal on {self.where}")
        s = self.view.page().settings()
        s.setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessRemoteUrls, False)
        s.setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessFileUrls, True)
        self.channel = QWebChannel(self.view.page())
        self.channel.registerObject("bridge", self.bridge)
        self.view.page().setWebChannel(self.channel)
        self.view.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.view.customContextMenuRequested.connect(self._menu)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.view)
        for seq, fn in (("Ctrl+Shift+C", self.copy), ("Ctrl+Shift+V", self.paste)):
            sc = QShortcut(QKeySequence(seq), self.view)
            sc.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
            sc.activated.connect(fn)
        self.bridge.page_ready.connect(self._page_ready)
        self.bridge.typed.connect(self._typed)
        self.bridge.size.connect(self._resize)
        self.data_in.connect(self._show)
        self.exited.connect(self._on_exit)
        theme.changed.connect(lambda: self.bridge.options_changed.emit(json.dumps(xterm_options(self.theme))))
        self.view.load(QUrl.fromLocalFile(str(ASSETS / "terminal.html")))

    @property
    def local(self) -> bool:
        return self.profile is None

    @property
    def where(self) -> str:
        return "this PC" if self.profile is None else self.profile.alias

    # ---- page <-> shell
    def _page_ready(self, cols: int, rows: int) -> None:
        self.cols, self.rows = pty_size(cols, rows) or DEFAULT_SIZE
        self.open_shell()

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self.bridge.refit.emit()

    def showEvent(self, e):
        super().showEvent(e)
        self.bridge.refit.emit()

    def open_shell(self) -> None:
        if self._opening or (self.shell is not None and self.shell.alive):
            return
        self._opening = True
        if self.local:
            self._open_local()
            return
        alias = self.profile.alias
        self.bridge.notice.emit(f"Opening a shell on {alias} over MolForge's connection…")

        def work(report, cancelled):
            from .remote_ui import shared_session
            s = shared_session(self.profile, self.prompter, f"MolForge is opening a terminal on {alias}.")
            return s.open_shell(self.cols, self.rows, on_data=self.data_in.emit, on_exit=self.exited.emit,
                                cwd=self.cwd)

        def done(sh):
            self._opening = False
            self.shell = sh
            sh.resize(self.cols, self.rows)
            self.bridge.focus_requested.emit()

        def failed(msg):
            self._opening = False
            self.bridge.notice.emit(f"Could not open a shell: {msg.splitlines()[0]}. Press Enter to try again.")

        self.tasks.start(work, f"Terminal on {alias}", None, done, failed)

    def _open_local(self) -> None:
        from .localshell import open_local_shell
        try:
            sh = open_local_shell(self.cols, self.rows, on_data=self.data_in.emit, on_exit=self.exited.emit,
                                  cwd=self.cwd)
        except Exception as e:                       # no shell installed, or the console could not start
            self._opening = False
            self.bridge.notice.emit(f"Could not start a shell on this PC: {str(e).splitlines()[0]} "
                                    "Press Enter to try again.")
            return
        self._opening = False
        self.shell = sh
        self.bridge.focus_requested.emit()

    def _show(self, data: bytes) -> None:
        self.bridge.output.emit(base64.b64encode(data).decode("ascii"))

    def _typed(self, data: bytes) -> None:
        if self.shell is not None and self.shell.alive:
            self.shell.write(data)
        elif not self._opening and data in (b"\r", b"\n"):
            self.open_shell()

    def _resize(self, cols: int, rows: int) -> None:
        size = pty_size(cols, rows)
        if size is None:                 # collapsed or tiny panel: keep the last good size
            return
        self.cols, self.rows = size
        if self.shell is not None:
            self.shell.resize(*size)

    def _on_exit(self, status: int) -> None:
        why = f"The shell ended (exit {status})." if status >= 0 or self.local else "The connection closed the shell."
        self.bridge.notice.emit(f"{why} Press Enter for a new shell on {self.where}.")

    def close_shell(self) -> None:
        if self.shell is not None and self.shell.alive:
            self.shell.close()

    def send(self, text: str) -> None:
        """Type ``text`` into the shell (tests, 'Open Terminal Here')."""
        self._typed(text.encode("utf-8"))

    # ---- clipboard
    def copy(self) -> None:
        self.view.page().runJavaScript("window.molforgeTerm ? window.molforgeTerm.getSelection() : ''", 0,
                                       lambda sel: sel and QGuiApplication.clipboard().setText(sel))

    def paste(self) -> None:
        text = QGuiApplication.clipboard().text()
        if text and self.shell is not None and self.shell.alive:
            self.shell.write(text.replace("\r\n", "\r").replace("\n", "\r").encode("utf-8"))

    def _menu(self, pos) -> None:
        m = QMenu(self)
        m.addAction("Copy", self.copy, QKeySequence("Ctrl+Shift+C"))
        m.addAction("Paste", self.paste, QKeySequence("Ctrl+Shift+V"))
        m.addSeparator()
        m.addAction("New Shell", self.open_shell).setEnabled(not (self.shell and self.shell.alive))
        m.exec(self.view.mapToGlobal(pos))

    def screen_text(self, cb) -> None:
        """The visible buffer as text, passed to ``cb`` (asynchronous; for tests and accessibility)."""
        js = ("(function(){var t=window.molforgeTerm;if(!t)return '';var b=t.buffer.active,o=[];"
              "for(var i=0;i<b.length;i++){var l=b.getLine(i);if(l)o.push(l.translateToString(true));}"
              "return o.join('\\n');})()")
        self.view.page().runJavaScript(js, 0, cb)


class TerminalPane(QWidget):
    """Bottom-panel 'Terminal' tab: one tab per shell, a New Terminal menu, and an empty state."""

    add_cluster_requested = Signal()
    maximize_requested = Signal()

    def __init__(self, tasks, theme, local_cwd=None):
        super().__init__()
        from .remote_ui import GuiPrompter
        self.tasks, self.theme = tasks, theme
        self.local_cwd = local_cwd or (lambda: None)     # where a shell on this PC starts (the project folder)
        self.prompter = GuiPrompter(self)      # UI thread; workers only call it
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        self.new_menu = QMenu(self)
        self.new_menu.aboutToShow.connect(self._fill_menu)
        # the buttons live in the tab bar's corner, so the shell gets the height
        corner = QWidget()
        cl = QHBoxLayout(corner)
        cl.setContentsMargins(0, 0, 4, 0)
        self.new_btn = self._tool("New Terminal", "New terminal on a cluster (Ctrl+Shift+T) or on this PC "
                                  "(Ctrl+Alt+T)", menu=True)
        self.max_btn = self._tool("Maximize", "Give the terminal the whole window height (Ctrl+Alt+M)")
        self.max_btn.setCheckable(True)
        self.max_btn.clicked.connect(self.maximize_requested.emit)
        cl.addWidget(self.new_btn)
        cl.addWidget(self.max_btn)
        self.stack = QStackedWidget()
        empty = QWidget()
        ev = QVBoxLayout(empty)
        ev.addStretch(1)
        self.empty = label("No terminal open. New Terminal opens a shell on a cluster (Run › New Terminal, "
                           "Ctrl+Shift+T; it uses MolForge's existing connection, so there is no second sign-in) "
                           "or on this PC (Run › New Terminal on This PC, Ctrl+Alt+T), where scp and ssh commands "
                           "that copy to and from the cluster run.", "secondary")
        self.empty.setWordWrap(True)
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        ev.addWidget(self.empty)
        row = QHBoxLayout()
        row.addStretch(1)
        self.empty_new_btn = self._tool("New Terminal", "New terminal on a cluster or on this PC", menu=True)
        row.addWidget(self.empty_new_btn)
        row.addStretch(1)
        ev.addLayout(row)
        ev.addStretch(1)
        self.empty_page = empty
        self.tabs = QTabWidget()
        self.tabs.setTabsClosable(True)
        self.tabs.setMovable(True)
        self.tabs.setDocumentMode(True)
        self.tabs.setCornerWidget(corner, Qt.Corner.TopRightCorner)
        self.tabs.tabCloseRequested.connect(self.close_tab)
        self.stack.addWidget(empty)
        self.stack.addWidget(self.tabs)
        lay.addWidget(self.stack, 1)

    def _tool(self, text: str, tip: str, menu: bool = False) -> QToolButton:
        b = QToolButton()
        b.setText(text)
        b.setToolTip(tip)
        b.setAccessibleName(tip)
        b.setAutoRaise(True)
        if menu:
            b.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
            b.setMenu(self.new_menu)
        return b

    def _fill_menu(self) -> None:
        from .localshell import shell_name
        self.new_menu.clear()
        self.new_menu.addAction(shell_name(), self.open_local_terminal)
        self.new_menu.addSeparator()
        profs = list_profiles()
        for p in profs:
            self.new_menu.addAction(f"{p.alias}  ({p.user}@{p.host})", lambda p=p: self.open_terminal(p))
        if profs:
            self.new_menu.addSeparator()
        self.new_menu.addAction("Add Cluster…", self.add_cluster_requested.emit)

    def open_terminal(self, profile: ClusterProfile, cwd: str | None = None, title: str | None = None) -> TerminalSession:
        t = TerminalSession(profile, self.tasks, self.prompter, self.theme, cwd=cwd)
        i = self.tabs.addTab(t, title or profile.alias)
        self.tabs.setTabToolTip(i, f"{profile.user}@{profile.host}" + (f":{cwd}" if cwd else ""))
        self.tabs.setCurrentIndex(i)
        self.stack.setCurrentWidget(self.tabs)
        t.view.setFocus()
        return t

    def open_local_terminal(self, cwd: str | None = None) -> TerminalSession:
        """A shell on this PC, starting in ``cwd`` (default: the open project's folder)."""
        cwd = cwd or self.local_cwd()
        t = TerminalSession(None, self.tasks, self.prompter, self.theme, cwd=str(cwd) if cwd else None)
        i = self.tabs.addTab(t, "This PC" + (f": {Path(cwd).name}" if cwd else ""))
        self.tabs.setTabToolTip(i, f"A shell on this PC{f' in {cwd}' if cwd else ''}: run scp and ssh here to copy "
                                   "to and from a cluster (cluster names from MolForge work as host names)")
        self.tabs.setCurrentIndex(i)
        self.stack.setCurrentWidget(self.tabs)
        t.view.setFocus()
        return t

    def close_tab(self, i: int) -> None:
        w = self.tabs.widget(i)
        self.tabs.removeTab(i)
        if w is not None:
            w.close_shell()
            w.deleteLater()
        if self.tabs.count() == 0:
            self.stack.setCurrentWidget(self.empty_page)

    def close_all(self) -> None:
        while self.tabs.count():
            self.close_tab(0)
        # 2026-11-27: the web views' deferred deletion never ran when nothing turned the event loop afterwards (the
        # app quitting, a test ending), and a QtWebEngine page alive at interpreter exit crashed it (access
        # violation, exit code 139). Delete them now.
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)

    def sessions(self) -> list[TerminalSession]:
        return [self.tabs.widget(i) for i in range(self.tabs.count())]
