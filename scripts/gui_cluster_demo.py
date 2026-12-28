"""Phase 2 GUI demo against the built-in MOCK cluster (tests/mock_cluster.py): Add Cluster (key generation
and installation, MFA prompt, detection, review), submit from Jobs, live monitoring, automatic fetch,
results in Analyze. Saves screenshots.

  .venv\\Scripts\\python.exe scripts\\gui_cluster_demo.py <scratch_dir> [--shots docs/screenshots]

Everything runs in <scratch_dir>: its own MOLFORGE_HOME, SSH key folder and an in-memory keyring,
so your real ~/.ssh, ~/.molforge and Windows Credential Manager are never touched.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(ROOT))


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("scratch", type=Path)
    ap.add_argument("--shots", default="docs/screenshots")
    a = ap.parse_args()
    shots = Path(a.shots)
    a.scratch.mkdir(parents=True, exist_ok=True)
    from molforge.core.home import isolate
    isolate(a.scratch / "home")      # its own MolForge home, key folder and credential store (core.home)

    from gui_demo import shot, wait
    from PySide6.QtWidgets import QApplication

    from molforge.core import workflow as wf
    from molforge.core.project import Project
    from molforge.core.remote.connection import LoopThread
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.remote_ui import AddClusterDialog, KbdIntDialog
    from molforge.gui.theme import ThemeManager
    from tests.mock_cluster import MockCluster, ScriptedPrompter

    cluster = MockCluster(a.scratch / "mock_cluster_fs")
    LoopThread.get().run(cluster.start())
    print(f"mock cluster listening on 127.0.0.1:{cluster.port}")

    app = QApplication(sys.argv)
    w = MainWindow(ThemeManager(app))
    w.resize(1440, 900)
    w.show()
    app.processEvents()

    print("1. A small project (ethanol, Gasteiger preview charges to keep the demo quick)")
    proj_dir = a.scratch / "ethanol_cluster"
    proj = Project.create(proj_dir, "ethanol_cluster")
    mol = wf.build_molecule("CCO", "ethanol", steps=300)
    res = wf.parametrize(mol, "gasteiger", workdir=proj.path(".molforge", "cache", "ff"))
    box = wf.pack_box(mol, 60, 0.7, workdir=proj.path(".molforge", "cache", "packmol"))
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=1000, npt_steps=2000)
    wf.write_project_files(proj, mol, box.system, prot, typing=res, box_info={"count": 60, "density": 0.7})
    w.open_path(proj_dir)
    wait(app, w)

    print("2. Add Cluster: connection, authentication, MFA prompt, detection, review")
    d = AddClusterDialog(w, w.tasks)
    d.alias.setText("hpc-demo")
    d.host.setText("127.0.0.1")
    d.port.setValue(cluster.port)
    d.user.setText(cluster.user)
    d.resize(680, 600)
    d.show()
    app.processEvents()
    d.grab().save(str(shots / "phase2_01_add_cluster_connection.png"))
    d._go(1)
    app.processEvents()
    d.grab().save(str(shots / "phase2_02_add_cluster_auth.png"))
    mfa = KbdIntDialog(w, "127.0.0.1", "Duo two-factor login", "Enter your password, then a Duo passcode.",
                       [("Password: ", False), ("Passcode or option (1-3): ", True)],
                       "MolForge is setting up this cluster.")
    mfa.edits[0].setText("secret")
    mfa.show()
    app.processEvents()
    mfa.grab().save(str(shots / "phase2_03_mfa_prompt.png"))
    mfa.close()
    d.prompter = ScriptedPrompter()                 # the scripted user answers the real prompts
    d._connect_and_detect()
    t0 = time.time()
    while d.stack.currentIndex() != 2 and time.time() - t0 < 60:
        app.processEvents()
        time.sleep(0.05)
    app.processEvents()
    d.grab().save(str(shots / "phase2_04_add_cluster_review.png"))
    d._save()
    w.views[3].reload_targets(select="hpc-demo")
    print("   cluster saved with key auth:", (a.scratch / "home" / ".ssh").exists())

    print("3. Jobs: submit to the cluster's GPU partition, monitor live, fetch")
    w.set_module(3)
    jv = w.views[3]
    jv.partition.setCurrentIndex(max(0, jv.partition.findData("gpu")))
    jv.walltime.setValue(30)
    app.processEvents()
    shot(w, shots / "phase2_05_jobs_cluster_target.png")
    w.run_primary()
    wait(app, w)
    for k in range(3):
        jv.check_cluster_jobs(only_connected=False)
        wait(app, w)
        if k == 1:
            shot(w, shots / "phase2_06_jobs_cluster_running.png")
    wait(app, w)
    shot(w, shots / "phase2_07_jobs_cluster_done.png")
    w.set_module(4)
    wait(app, w)
    shot(w, shots / "phase2_08_analyze_fetched.png")
    for j in proj.jobs():
        print("  ", j["id"], j["status"], j["profile"], j["scheduler_id"], j["results_dir"])
    w.close()
    LoopThread.get().run(cluster.stop())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
