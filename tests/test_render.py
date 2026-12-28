"""Stage 4.5: rendered images and videos, headless (docs/phase4.md *4.5 Videos*).

VTK renders off screen without Qt: the images come from the same scene code as the GUI's viewports. MP4 needs an
ffmpeg with libx264 on PATH (MolForge does not ship it); those tests are skipped without one.
"""
import os
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("vtk")
from tests.gl_probe import offscreen_ok

if not offscreen_ok():
    pytest.skip("VTK cannot render off screen here (no OpenGL 3.2)", allow_module_level=True)

from molforge.core.analysis.pipeline import Pipeline
from molforge.core.analysis.pipeline.modifiers.general import AssignColor
from molforge.core.analysis.pipeline.sources import DumpSource
from molforge.render import VIEWS, Camera, Visuals, movie, video
from molforge.render.offscreen import OffscreenRenderer
from molforge.render.scene import Scene

needs_mp4 = pytest.mark.skipif(not video.availability()["mp4"][0], reason="no ffmpeg with libx264 on PATH")


def _dump(folder: Path, frames: int = 12, n: int = 120, name: str = "dump.s1.lammpstrj") -> Path:
    from tests.analysis_frames import liquid, write_dump
    folder.mkdir(parents=True, exist_ok=True)
    pos, types, L = liquid(n=n, L=12.0, seed=3, d_min=1.2)
    rng = np.random.default_rng(3)
    fr = []
    for k in range(frames):
        fr.append((k * 100, pos.copy(), types, L))
        pos = pos + rng.normal(0, 0.15, pos.shape)
    p = folder / name
    write_dump(p, fr, unwrapped=True)
    return p


@pytest.fixture
def pipeline(tmp_path):
    return Pipeline(DumpSource(_dump(tmp_path / "job")))


def _project(cam: Camera, pts: np.ndarray, aspect: float) -> np.ndarray:
    """Normalised image coordinates of ``pts`` through ``cam`` (|x|, |y| <= 1 is inside the image)."""
    d, r, u = cam.axes()
    rel = pts - cam.position()
    depth, x, y = rel @ d, rel @ r, rel @ u
    if cam.is_parallel:
        return np.c_[x / (cam.parallel_scale * aspect), y / cam.parallel_scale]
    t = np.tan(np.radians(cam.view_angle) / 2)
    return np.c_[x / (depth * t * aspect), y / (depth * t)]


@pytest.mark.parametrize("view", list(VIEWS))
@pytest.mark.parametrize("aspect", [0.5, 1.0, 16 / 9])
def test_a_fitted_camera_frames_every_point(view, aspect):
    rng = np.random.default_rng(0)
    pts = rng.uniform([-3, 0, 5], [7, 20, 9], (200, 3))
    cam = Camera(view).fit(pts, aspect)
    lo, hi = pts.min(0), pts.max(0)
    box = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
    assert np.abs(_project(cam, pts, aspect)).max() <= 1.0 + 1e-9      # nothing outside the image
    xy = np.abs(_project(cam, box, aspect))
    assert xy.max() <= 1.0 + 1e-9 and xy.max() > 0.9                    # the box fills it, within the 5 % margin
    d, r, u = cam.axes()
    assert np.allclose([d @ r, d @ u, r @ u], 0) and np.allclose(np.linalg.norm([d, r, u], axis=1), 1)


def test_views_and_visuals_are_checked():
    with pytest.raises(ValueError):
        Camera("diagonal")
    with pytest.raises(ValueError):
        Visuals(radius_scale=0)
    assert Camera("top").is_parallel and not Camera("perspective").is_parallel
    c = Camera("front").fit(np.eye(3), 1.0)
    assert c.fitted and not c.unfitted().fitted and c.zoomed(2).parallel_scale == pytest.approx(c.parallel_scale / 2)


def test_an_image_renders_headless(pipeline, tmp_path):
    from PIL import Image
    p = movie.render_frame(pipeline, 0, tmp_path / "a.png", 320, 240, Camera("perspective"), dpi=300)
    im = Image.open(p)
    assert im.size == (320, 240) and im.mode == "RGB"
    assert im.info["dpi"][0] == pytest.approx(300, abs=0.5)                 # the print resolution is recorded
    arr = np.asarray(im)
    assert (arr != 255).any(axis=2).mean() > 0.05                           # atoms, not just the background
    t = movie.render_frame(pipeline, 0, tmp_path / "t.png", 200, 100, Camera("top"), transparent=True, dpi=None)
    ta = np.asarray(Image.open(t))
    assert ta.shape == (100, 200, 4) and ta[0, 0, 3] == 0 and ta[:, :, 3].max() == 255


def test_two_cameras_of_one_frame_differ_and_a_pipeline_edit_reaches_both(pipeline):
    """The headless half of the 4.5 gate: two views of the same frame are different images; an edit to the
    pipeline (a colour) changes both."""
    sc = movie.scene_for(pipeline.frame(0))
    with OffscreenRenderer(160, 120) as r:
        top, front = r.render(sc, Camera("top")), r.render(sc, Camera("front"))
        again = r.render(sc, Camera("top"))
    assert not np.array_equal(top, front) and np.array_equal(top, again)     # deterministic per camera
    pipeline.modifiers.append(AssignColor(color="#0072B2"))
    sc2 = movie.scene_for(pipeline.frame(0))
    with OffscreenRenderer(160, 120) as r:
        top2, front2 = r.render(sc2, Camera("top")), r.render(sc2, Camera("front"))
    for before, after in ((top, top2), (front, front2)):
        blue = (after[:, :, 2].astype(int) - after[:, :, 0] > 60).mean()
        assert not np.array_equal(before, after) and blue > 0.05


def test_visual_elements_change_the_image():
    pos = np.array([[0, 0, 0], [1.5, 0, 0], [3.0, 0.5, 0]], float)
    s = Scene([6, 8, 1], pos, np.array([[0, 1], [1, 2]]), np.diag([6.0, 6, 6]), np.array([-1.5, -3, -3]))
    with OffscreenRenderer(160, 120) as r:
        imgs = [r.render(s, Camera("front"), v) for v in (Visuals(), Visuals(cell=False), Visuals(bonds=False),
                                                          Visuals(radius_scale=1.5))]
    for k in range(1, 4):
        assert not np.array_equal(imgs[0], imgs[k])


def test_a_scene_moves_without_being_rebuilt(pipeline):
    s = movie.scene_for(pipeline.frame(0))
    s2 = movie.scene_for(pipeline.frame(5), s)
    assert s2 is s and np.allclose(s.positions, pipeline.frame(5).positions)
    assert not s.matches(s.n + 1)


@pytest.mark.parametrize("fmt", ["webp", "gif", pytest.param("mp4", marks=needs_mp4)])
def test_a_video_renders_headless(pipeline, tmp_path, fmt):
    from PIL import Image
    s = movie.VideoSettings(tmp_path / f"v.{fmt}", fps=10, every=2, width=161, height=121)
    r = movie.render_video(pipeline, s)
    assert r.path.exists() and r.frames == 6 and r.bytes == r.path.stat().st_size > 0 and r.format == fmt
    assert r.frames_folder is None
    if fmt == "mp4":
        assert (s.width, s.height) == (160, 120) and "even" in r.notes[0]
        import subprocess
        out = subprocess.run([video.ffmpeg_path(), "-hide_banner", "-i", str(r.path), "-f", "null", "-"],
                             capture_output=True, text=True).stderr
        assert "h264" in out and "yuv420p" in out and "160x120" in out
        assert any(ln.strip().startswith("frame=") and "frame=    6" in ln for ln in out.replace("\r", "\n").splitlines())
    else:
        with Image.open(r.path) as im:
            assert im.n_frames == 6 and im.size == (161, 121)
    assert r.camera.fitted                                          # one camera for every frame


def test_frames_are_deleted_unless_kept(pipeline, tmp_path, monkeypatch):
    import tempfile
    made = []
    real = tempfile.mkdtemp
    monkeypatch.setattr(tempfile, "mkdtemp", lambda **k: made.append(real(dir=tmp_path, **k)) or made[-1])
    movie.render_video(pipeline, movie.VideoSettings(tmp_path / "a.gif", width=64, height=48, stop=3))
    assert made and not os.path.exists(made[0])
    r = movie.render_video(pipeline, movie.VideoSettings(tmp_path / "b.webp", width=64, height=48, stop=3,
                                                         keep_frames=True))
    assert r.frames_folder == tmp_path / "b_frames" and len(video.frames_in(r.frames_folder)) == 4


def test_cancel_leaves_no_files(pipeline, tmp_path):
    class Stop:
        n = 0

        def is_set(self):
            self.n += 1
            return self.n > 3

    s = movie.VideoSettings(tmp_path / "c.webp", width=64, height=48, keep_frames=True)
    with pytest.raises(video.Cancelled):
        movie.render_video(pipeline, s, cancel=Stop())
    assert not s.path.exists() and not s.frames_folder().exists()


def test_formats_sizes_and_ranges(monkeypatch):
    assert video.format_for("a.MP4") == "mp4" and video.format_for("a.mp4", "gif") == "gif"
    with pytest.raises(ValueError):
        video.format_for("a.avi")
    assert video.even_size(641, 361) == (640, 360)
    e = video.estimate_bytes("mp4", 1280, 720, 120)
    assert e == pytest.approx(video.RATES["mp4"] * 1280 * 720 * 120) and video.estimate_bytes("gif", 1280, 720, 120) > e
    assert video.human(4_200_000) == "4.2 MB" and video.human(512) == "512 bytes"
    assert movie.frame_indices(10) == list(range(10)) and movie.frame_indices(10, 2, 8, 3) == [2, 5, 8]
    assert movie.frame_indices(10, 0, 99) == list(range(10))
    for bad in ((10, 5, 2, 1), (10, 0, None, 0)):
        with pytest.raises(ValueError):
            movie.frame_indices(*bad)
    monkeypatch.setattr(video, "ffmpeg_path", lambda: None)
    a = video.availability()
    assert not a["mp4"][0] and "ffmpeg" in a["mp4"][1] and video.default_format() in ("webp", "gif")


def test_mp4_command_has_the_agreed_settings():
    cmd = video.mp4_command("ffmpeg", Path("f"), Path("o.mp4"), 15)
    s = " ".join(cmd)
    for part in ("-c:v libx264", "-preset medium", "-crf 18", "-pix_fmt yuv420p", "-movflags +faststart", "-framerate 15",
                 "pad=ceil(iw/2)*2:ceil(ih/2)*2"):
        assert part in s


def test_the_cli_renders_an_image_and_a_video(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    job = tmp_path / "job"
    _dump(job)
    r = CliRunner().invoke(app, ["render", str(job), "--image", str(tmp_path / "i.png"), "--frame", "3",
                                 "--view", "top", "--size", "200x150", "--video", str(tmp_path / "v.gif"),
                                 "--every", "4", "--no-cell"])
    assert r.exit_code == 0, r.output
    assert (tmp_path / "i.png").exists() and (tmp_path / "v.gif").exists()
    assert "frame 3 of 12" in r.output and "3 frames" in r.output
    bad = CliRunner().invoke(app, ["render", str(job), "--image", str(tmp_path / "x.png"), "--view", "sideways"])
    assert bad.exit_code == 2 and "unknown view" in bad.output
