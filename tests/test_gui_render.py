"""Stage 4.5 in the GUI: several viewports on one pipeline, and Render Image / Render Video (docs/phase4.md).

Offscreen Qt has no OpenGL context, so the viewports are the stand-in that keeps the scene, camera and visual
elements; the images are rendered off screen by VTK, the same way Render Image draws them.
"""
import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("vtk")
from tests.gl_probe import offscreen_ok

if not offscreen_ok():
    pytest.skip("VTK cannot render off screen here (no OpenGL 3.2)", allow_module_level=True)
pytestmark = pytest.mark.gui

from tests.test_gui_analyze import _job, _view, _wait_frame  # noqa: E402


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def test_four_views_show_one_frame_and_an_edit_updates_both(window, qtbot, tmp_path):
    """The gate: two viewports show different cameras of the same frame, and a pipeline edit updates both."""
    v = _view(window, _job(tmp_path / "job", frames=6, n=120))
    _wait_frame(qtbot, v)
    panel = v.viewports
    assert [p.view for p in panel.panes] == ["top", "front", "left", "perspective"]
    assert panel.layout_mode == "four" and v.viewport is panel.panes[3].viewport           # perspective is active
    scenes = {id(p.viewport.scene) for p in panel.panes}
    assert len(scenes) == 1 and panel.scene is not None                                   # one shared frame
    top, persp = panel.snapshot(0, 160, 120), panel.snapshot(3, 160, 120)
    assert not np.array_equal(top, persp)                                                 # different cameras
    before = [p.viewport.updates for p in panel.panes]
    v.add_modifier("AssignColor")                                                         # a pipeline edit
    _wait_frame(qtbot, v)
    assert all(p.viewport.updates > b for p, b in zip(panel.panes, before, strict=True))
    top2, persp2 = panel.snapshot(0, 160, 120), panel.snapshot(3, 160, 120)
    for a, b in ((top, top2), (persp, persp2)):
        assert not np.array_equal(a, b)
        assert (b[:, :, 0].astype(int) - b[:, :, 2] > 60).mean() > 0.02                  # the new orange
    v.slider.setValue(4)                                                                   # a new frame: all panes
    _wait_frame(qtbot, v)
    assert np.allclose(panel.scene.positions, v.pipeline.frame(4).positions)


def test_layouts_views_and_visual_elements(window, qtbot, tmp_path):
    v = _view(window, _job(tmp_path / "job", frames=3, n=60))
    _wait_frame(qtbot, v)
    panel = v.viewports
    v.set_layout("one")
    assert [not p.isHidden() for p in panel.panes] == [False, False, False, True] and v.one_btn.isChecked()
    panel.panes[0].maximize.emit(0)                                                        # Maximize on Top
    assert panel.active == 0 and not panel.panes[0].isHidden() and panel.panes[3].isHidden()
    v.set_layout("four")
    assert all(not p.isHidden() for p in panel.panes) and v.four_btn.isChecked()
    pane = panel.panes[1]
    pane.set_view("bottom")
    assert pane.viewport.camera().view == "bottom" and pane.caption.text().startswith("Bottom")
    assert panel.active == 1
    img = panel.snapshot(1, 120, 90)
    pane.cell_action.setChecked(False)
    assert not pane.viewport.visuals.cell and not np.array_equal(img, panel.snapshot(1, 120, 90))
    other = panel.panes[0].viewport.visuals
    assert other.cell                                                                      # per viewport


def test_render_image_and_video_from_the_view(window, qtbot, tmp_path):
    from PIL import Image

    from molforge.render import video
    v = _view(window, _job(tmp_path / "job", frames=8, n=80))
    _wait_frame(qtbot, v)
    t = v.render_image({"viewport": 0, "width": 240, "height": 160, "dpi": 150, "background": "White",
                        "path": tmp_path / "out" / "top.png"})
    qtbot.waitUntil(lambda: v._render_task is None, timeout=30000)
    assert t is not None and "Image:" in v.render_status.text()
    im = Image.open(tmp_path / "out" / "top.png")
    assert im.size == (240, 160) and im.info["dpi"][0] == pytest.approx(150, abs=0.5)
    fmt = "mp4" if video.availability()["mp4"][0] else "webp"
    v.render_video({"viewport": 3, "format": fmt, "start": 1, "stop": 7, "every": 2, "fps": 10, "width": 200,
                    "height": 150, "background": "Viewport colour", "keep_frames": False,
                    "path": tmp_path / "out" / f"movie.{fmt}"})
    assert not v.render_img_btn.isEnabled()                                                # one render at a time
    qtbot.waitUntil(lambda: v._render_task is None, timeout=60000)
    assert (tmp_path / "out" / f"movie.{fmt}").exists(), v.render_status.text()
    assert "Video:" in v.render_status.text() and "4 frames" in v.render_status.text()
    assert v.last_render.frames == 4 and v.render_img_btn.isEnabled()


def test_cancel_a_video(window, qtbot, tmp_path):
    v = _view(window, _job(tmp_path / "job", frames=40, n=200))
    _wait_frame(qtbot, v)
    out = tmp_path / "c.webp"
    v.render_video({"format": "webp", "width": 640, "height": 480, "path": out})
    v.cancel_render()
    qtbot.waitUntil(lambda: v._render_task is None, timeout=60000)
    assert "cancelled" in v.render_status.text() and not out.exists()


def test_the_video_dialog_estimates_the_size(window, qtbot, tmp_path, monkeypatch):
    from molforge.gui.widgets.render_dialogs import RenderVideoDialog
    from molforge.render import video
    d = RenderVideoDialog(window, tmp_path / "a.mp4", ["Top", "Perspective"], 1, n_frames=120)
    qtbot.addWidget(d)
    assert d.size.size() == (1280, 720) and d.fps.value() == 15
    d.format.setCurrentIndex(0)
    if video.availability()["mp4"][0]:
        assert d.fmt() == "mp4" and d.estimate.text().startswith(f"About {video.human(video.estimate_bytes('mp4', 1280, 720, 120))}")
    d.every.setValue(2)
    assert "60 frames" in d.estimate.text() and "4.0 s at 15 fps" in d.estimate.text()
    d.format.setCurrentIndex(2)                                                            # GIF
    assert d.fmt() == "gif" and "256 colours" in d.warning.text() and d.file.path().suffix == ".gif"
    d.last.setValue(1)
    d.first.setValue(5)
    assert not d.ok.isEnabled()
    monkeypatch.setattr(video, "ffmpeg_path", lambda: None)
    d2 = RenderVideoDialog(window, tmp_path / "a.mp4", ["Top"], 0, n_frames=10)
    qtbot.addWidget(d2)
    assert d2.fmt() == "webp" and "ffmpeg" in d2.format_note.text()
    assert not d2.format.model().item(0).isEnabled()


def test_renders_run_on_the_ui_thread_where_the_platform_demands_it(window, qtbot, tmp_path, monkeypatch):
    """macOS lets VTK make its window only on the main thread (a render in a worker segfaulted the macOS CI runner,
    2026-11-28). With that rule switched on here, both renders run on the UI thread and still finish, and Render
    Video still returns at once with the render in progress."""
    import threading

    from molforge.render import offscreen
    monkeypatch.setattr(offscreen, "needs_main_thread", lambda: True)
    threads = []
    real = offscreen.OffscreenRenderer.__init__

    def spy(self, *a, **k):
        threads.append(threading.current_thread() is threading.main_thread())
        real(self, *a, **k)

    monkeypatch.setattr(offscreen.OffscreenRenderer, "__init__", spy)
    v = _view(window, _job(tmp_path / "job", frames=8, n=80))
    _wait_frame(qtbot, v)
    threads.clear()
    v.render_image({"viewport": 0, "width": 200, "height": 120, "path": tmp_path / "a.png"})
    qtbot.waitUntil(lambda: v._render_task is None, timeout=30000)
    assert (tmp_path / "a.png").exists() and threads == [True]
    v.render_video({"viewport": 0, "format": "webp", "start": 0, "stop": 6, "every": 2, "width": 160, "height": 120,
                    "path": tmp_path / "m.webp"})
    assert not v.render_img_btn.isEnabled()                       # returned at once; the render runs next
    qtbot.waitUntil(lambda: v._render_task is None, timeout=60000)
    assert (tmp_path / "m.webp").exists(), v.render_status.text()
    assert threads[1:] and all(threads)


def test_a_main_thread_task_starts_after_start_returns(qtbot):
    import threading

    from molforge.gui.tasks import TaskCenter
    tc = TaskCenter()
    seen, done, parts = [], [], []

    def work(report, cancelled):
        seen.append(threading.current_thread() is threading.main_thread())
        report(("msg", "half way"))
        return 42

    t = tc.start(work, "on the UI thread", on_partial=parts.append, on_done=done.append, main_thread=True)
    assert not seen and id(t) in tc.running
    qtbot.waitUntil(lambda: done == [42], timeout=5000)
    assert seen == [True] and parts == [("msg", "half way")] and not tc.running
