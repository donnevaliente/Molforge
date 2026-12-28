"""Screenshot of the embedded terminal + remote file list against the mock cluster.

    python scripts/gui_terminal_demo.py <out_dir>

Runs in its own home folder and keyring (like gui_cluster_demo.py), signs in once with a scripted
Duo-style prompter, then opens a terminal in a job folder and lists that folder.
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))
out = Path(sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp(prefix="molforge_term_"))
out.mkdir(parents=True, exist_ok=True)
from molforge.core.home import isolate  # noqa: E402

isolate(out / "home")      # its own MolForge home, key folder and credential store (core.home)

from PySide6.QtCore import QCoreApplication, Qt, QTimer  # noqa: E402

QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
from PySide6.QtWidgets import QApplication  # noqa: E402

from molforge.core.project import Project  # noqa: E402
from molforge.core.remote.connection import LoopThread, close_all, session_for  # noqa: E402
from molforge.core.remote.profile import ClusterProfile  # noqa: E402
from tests.mock_cluster import MockCluster, ScriptedPrompter  # noqa: E402

app = QApplication(sys.argv)
from molforge.gui.mainwindow import MainWindow  # noqa: E402
from molforge.gui.theme import ThemeManager  # noqa: E402

c = MockCluster(out / "cluster")
LoopThread.get().run(c.start())
prof = ClusterProfile(alias="hpc-demo", host="127.0.0.1", port=c.port, user=c.user, auth="password")
prof.save()
session_for(prof, ScriptedPrompter()).run("true")
job = f"/scratch/{c.user}/molforge/ethanol/20261116-120000-ab12cd"
d = c.local(job)
(d / "restart").mkdir(parents=True)
(d / "log.lammps").write_text((ROOT / "tests/fixtures/remote/log_ethanol_npt_trimmed.lammps").read_text())
for n in ("in.protocol", "data.ethanol", "ethanol.params", "job.slurm", "slurm-1001.out"):
    (d / n).write_text("# demo\n")
proj = Project.create(out / "proj", "ethanol")
w = MainWindow(ThemeManager(app))
w.resize(1440, 900)
w.show()
w.state.set_project(proj)
w.set_module(3)
w.views[3].files.set_job({"id": "20261116-120000-ab12cd", "profile": "hpc-demo", "remote_dir": job, "status": "running"})
t = w.open_terminal(prof, cwd=job)
w.findChild(type(w.bottom)).parentWidget().setSizes([520, 330])
steps = [(3000, lambda: t.send("pwd\r")), (3600, lambda: t.send("echo Stage 2 NPT running: 298.15 K, 1 atm\r")),
         (4200, lambda: t.send("squeue -u alice\r")), (6500, None)]


def shot():
    w.grab().save(str(out / "terminal_files.png"))
    print("saved", out / "terminal_files.png", "shells:", c.shells, "kbdint logins:", c.kbdint_logins)
    w.terminals.close_all()
    close_all()
    LoopThread.get().run(c.stop())
    app.quit()


for ms, fn in steps:
    QTimer.singleShot(ms, fn or shot)
app.exec()
