"""Video sizes and quality on MolForge's own renderer (docs/phase4.md, *4.5 Videos*; the RATES of render/video.py).

  .venv\\Scripts\\python.exe scripts\\video_sizes.py DATA_FILE OUT_FOLDER [--frames 120] [--size 1280x720] [--busy]

``--busy``: space-filling atoms, zoomed until they fill the frame (the plan's first measurement).

The system of DATA_FILE is drawn by ``molforge.render`` (ball and stick, the cell, a fixed perspective camera) while
every atom moves: a slow random drift plus a vibration, as in the measurement the plan's table first came from.
The frames are encoded the way MolForge encodes them (``render.video.encode``), plus the alternatives of the table,
and each video is compared with the lossless frames by SSIM (Gaussian window, sigma 1.5, on luma, averaged over
frames). For MP4 ffmpeg's own ssim filter (RGB) is reported as well, as the first table did.
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
from PIL import Image, ImageSequence
from scipy.ndimage import gaussian_filter

from molforge.core.home import isolate
from molforge.core.io.lammps_data import read_data
from molforge.render import Camera, Visuals, video
from molforge.render.offscreen import OffscreenRenderer, save_png
from molforge.render.scene import Scene

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def luma(a: np.ndarray) -> np.ndarray:
    a = a[..., :3].astype(np.float64)
    return 0.299 * a[..., 0] + 0.587 * a[..., 1] + 0.114 * a[..., 2]


def ssim(x: np.ndarray, y: np.ndarray) -> float:
    """Wang et al. (2004), Gaussian window sigma 1.5, on 8-bit luma."""
    c1, c2 = (0.01 * 255) ** 2, (0.03 * 255) ** 2
    f = lambda a: gaussian_filter(a, 1.5, truncate=3.5)
    mx, my = f(x), f(y)
    sxx, syy, sxy = f(x * x) - mx * mx, f(y * y) - my * my, f(x * y) - mx * my
    m = ((2 * mx * my + c1) * (2 * sxy + c2)) / ((mx * mx + my * my + c1) * (sxx + syy + c2))
    return float(m.mean())


def decode_mp4(path: Path, w: int, h: int) -> list[np.ndarray]:
    raw = subprocess.run([video.ffmpeg_path(), "-v", "error", "-i", str(path), "-f", "rawvideo", "-pix_fmt", "rgb24",
                          "-"], capture_output=True, check=True).stdout
    return list(np.frombuffer(raw, np.uint8).reshape(-1, h, w, 3))


def decode_pillow(path: Path) -> list[np.ndarray]:
    with Image.open(path) as im:
        return [np.asarray(f.convert("RGB")) for f in ImageSequence.Iterator(im)]


def mean_ssim(ref: list[np.ndarray], got: list[np.ndarray]) -> float:
    if len(ref) != len(got):
        raise RuntimeError(f"{len(got)} frames decoded, {len(ref)} rendered")
    return float(np.mean([ssim(luma(a), luma(b)) for a, b in zip(ref, got, strict=True)]))


def ffmpeg_ssim(path: Path, folder: Path, fps: float) -> str:
    r = subprocess.run([video.ffmpeg_path(), "-hide_banner", "-i", str(path), "-framerate", f"{fps:g}", "-i",
                        str(folder / video.FRAME_NAME), "-lavfi", "[0:v]format=rgb24[a];[1:v]format=rgb24[b];[a][b]ssim",
                        "-f", "null", "-"], capture_output=True, text=True).stderr
    m = re.findall(r"All:([0-9.]+)", r)
    return m[-1] if m else "?"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("data", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--frames", type=int, default=120)
    ap.add_argument("--size", default="1280x720")
    ap.add_argument("--fps", type=float, default=15)
    ap.add_argument("--busy", action="store_true")
    a = ap.parse_args()
    w, h = (int(v) for v in a.size.lower().split("x"))
    out = a.out
    if out.exists():
        shutil.rmtree(out)
    frames = out / "frames"
    frames.mkdir(parents=True)

    s = read_data(a.data)
    pos0 = np.asarray(s.positions, float)
    bonds = s.topology["bonds"]["atoms"] if "bonds" in s.topology else None
    scene = Scene(s.elements, pos0, bonds, s.cell.matrix, s.cell.origin)
    rng = np.random.default_rng(1)
    drift = np.zeros_like(pos0)
    ref = []
    t0 = time.perf_counter()
    with OffscreenRenderer(w, h) as r:
        cam = Camera("perspective")
        vis = Visuals(bonds=False, cell=False, radius_scale=2.0) if a.busy else Visuals()
        if a.busy:
            cam = cam.fit(scene.bounds_points(), w / h).zoomed(2.2)
        for k in range(a.frames):
            drift += rng.normal(0, 0.04, pos0.shape)                    # a slow diffusion
            scene.update(pos0 + drift + rng.normal(0, 0.08, pos0.shape))  # plus a vibration
            img = r.render(scene, cam, vis)
            cam = r.camera                                              # fixed from the first frame
            ref.append(img)
            save_png(img, frames / (video.FRAME_NAME % k))
    t_render = time.perf_counter() - t0
    png = sum(p.stat().st_size for p in video.frames_in(frames))
    rows = [("PNG sequence", png, "lossless", "")]

    def add(name, path, decoded, extra=""):
        rows.append((name, path.stat().st_size, f"{mean_ssim(ref, decoded):.4f}", extra))

    t = time.perf_counter()
    video.encode(frames, out / "default.mp4", "mp4", a.fps)
    t_mp4 = time.perf_counter() - t
    add(f"MP4 H.264, CRF {video.CRF} (MolForge's default)", out / "default.mp4", decode_mp4(out / "default.mp4", w, h),
        f"ffmpeg ssim {ffmpeg_ssim(out / 'default.mp4', frames, a.fps)}")
    cmd = video.mp4_command(video.ffmpeg_path(), frames, out / "crf23.mp4", a.fps)
    cmd[cmd.index("-crf") + 1] = "23"
    subprocess.run(cmd, check=True, capture_output=True)
    add("MP4 H.264, CRF 23", out / "crf23.mp4", decode_mp4(out / "crf23.mp4", w, h),
        f"ffmpeg ssim {ffmpeg_ssim(out / 'crf23.mp4', frames, a.fps)}")
    t = time.perf_counter()
    video.encode(frames, out / "default.webp", "webp", a.fps)
    t_webp = time.perf_counter() - t
    add(f"Animated WebP, quality {video.WEBP_QUALITY} (fallback)", out / "default.webp", decode_pillow(out / "default.webp"))
    ims = [Image.open(p).convert("RGB") for p in video.frames_in(frames)]
    ims[0].save(out / "lossless.webp", save_all=True, append_images=ims[1:], duration=int(1000 / a.fps), loop=0,
                lossless=True, method=4)
    add("WebP lossless", out / "lossless.webp", decode_pillow(out / "lossless.webp"))
    t = time.perf_counter()
    video.encode(frames, out / "default.gif", "gif", a.fps)
    t_gif = time.perf_counter() - t
    add("GIF (on request)", out / "default.gif", decode_pillow(out / "default.gif"))

    px = w * h * a.frames
    print(("busy (space-filling, zoomed): " if a.busy else "default view (ball and stick, fitted): ")
          + f"{a.frames} frames at {w}x{h}, {a.fps:g} fps, {len(pos0)} atoms; rendered in {t_render:.1f} s "
          f"({1000 * t_render / a.frames:.0f} ms per frame); encoded MP4 {t_mp4:.1f} s, WebP {t_webp:.1f} s, "
          f"GIF {t_gif:.1f} s; {video.ffmpeg_version(video.ffmpeg_path())}")
    print(f"| {'Format':44s} | {'Size':>8s} | bytes/px/frame | SSIM (luma) | |")
    for name, b, q, extra in rows:
        print(f"| {name:44s} | {video.human(b):>8s} | {b / px:.4f} | {q} | {extra} |")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
