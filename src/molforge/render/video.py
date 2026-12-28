"""Encoding rendered frames into a video (docs/phase4.md, *4.5 Videos*; the user's defaults of 2026-11-27).

- **MP4, H.264** (the default) through an ``ffmpeg`` already on PATH: MolForge never ships it, and calls it as a
  separate program. CRF 18, ``yuv420p``, ``+faststart`` and even frame sizes, so it plays in PowerPoint, browsers
  and journal uploads.
- **Animated WebP**, quality 85, through Pillow, when there is no ffmpeg with libx264.
- **GIF** only when asked for.

The PNG frames are written to a temporary folder and deleted after encoding, unless they are kept (the lossless
master). The sizes per pixel and frame of ``RATES`` are measured (``scripts/video_sizes.py``), so the render dialog
can show the size before anything is rendered.
"""
from __future__ import annotations

import functools
import shutil
import subprocess
from pathlib import Path

FORMATS = {"mp4": "MP4 (H.264)", "webp": "Animated WebP", "gif": "GIF"}
SUFFIX = {"mp4": ".mp4", "webp": ".webp", "gif": ".gif"}
CRF = 18
# x264's default: 2026-11-27, on 120 busy 720p frames, "slow" took 26.6 s and "medium" 17.3 s for a 3.7 % larger
# file at the same SSIM (0.9935 and 0.9934)
PRESET = "medium"
WEBP_QUALITY = 85
DEFAULT_FPS = 15
RESOLUTIONS = {"720p": (1280, 720), "1080p": (1920, 1080), "480p": (854, 480), "4K": (3840, 2160)}
DEFAULT_RESOLUTION = "720p"
FRAME_NAME = "frame_%06d.png"
# Bytes per pixel and frame, measured on this renderer by scripts/video_sizes.py (2026-11-27): the 1,008-atom weld
# system with every atom moving, 120 frames at 1280×720 and 15 fps, space-filling and zoomed until the atoms fill the
# frame (the busy case, so the estimate errs high; the default fitted ball-and-stick view came out 0.78× for MP4).
RATES = {"mp4": 0.0486, "webp": 0.0856, "gif": 0.430, "png": 0.463}
TIPS = ("A plain background, a fixed camera, 10–15 frames per second and a resolution matched to the use keep a "
        "video small: 720p for slides and the web, 1080p for a large screen.")


class EncodeError(RuntimeError):
    pass


class Cancelled(Exception):
    pass


def ffmpeg_path() -> str | None:
    return shutil.which("ffmpeg")


@functools.lru_cache(maxsize=4)
def _has_x264(exe: str) -> bool:
    try:
        r = subprocess.run([exe, "-hide_banner", "-encoders"], capture_output=True, encoding="utf-8", errors="replace", timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return "libx264" in r.stdout


@functools.lru_cache(maxsize=4)
def ffmpeg_version(exe: str) -> str:
    try:
        r = subprocess.run([exe, "-version"], capture_output=True, encoding="utf-8", errors="replace", timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return ""
    first = r.stdout.splitlines()[0] if r.stdout else ""
    return first.split(" Copyright")[0].strip()


def _pillow_webp() -> bool:
    try:
        from PIL import features
        return bool(features.check("webp"))
    except Exception:
        return False


def availability() -> dict[str, tuple[bool, str]]:
    """Each format: whether it can be written here, and why not (or with what)."""
    exe = ffmpeg_path()
    if exe is None:
        mp4 = (False, "needs ffmpeg on PATH (install it from ffmpeg.org; MolForge does not ship it)")
    elif not _has_x264(exe):
        mp4 = (False, f"the ffmpeg on PATH ({exe}) has no libx264 encoder")
    else:
        mp4 = (True, ffmpeg_version(exe) or exe)
    webp = (True, "Pillow") if _pillow_webp() else (False, "this Pillow was built without WebP")
    return {"mp4": mp4, "webp": webp, "gif": (True, "Pillow")}


def default_format() -> str:
    a = availability()
    return "mp4" if a["mp4"][0] else ("webp" if a["webp"][0] else "gif")


def format_for(path: str | Path, fmt: str | None = None) -> str:
    if fmt:
        if fmt not in FORMATS:
            raise ValueError(f"video format {fmt!r}: one of {', '.join(FORMATS)}")
        return fmt
    s = Path(path).suffix.lower()
    for k, v in SUFFIX.items():
        if s == v:
            return k
    raise ValueError(f"{Path(path).name}: give a .mp4, .webp or .gif file")


def even_size(width: int, height: int) -> tuple[int, int]:
    """H.264 in yuv420p needs even sides."""
    return int(width) // 2 * 2, int(height) // 2 * 2


def estimate_bytes(fmt: str, width: int, height: int, n_frames: int) -> int:
    return int(RATES[fmt] * width * height * max(n_frames, 0))


def memory_bytes(width: int, height: int, n_frames: int) -> int:
    """What Pillow holds while it writes a WebP or GIF (every frame decoded)."""
    return 4 * width * height * n_frames


def human(n: float) -> str:
    for unit in ("bytes", "KB", "MB", "GB"):
        if n < 1000 or unit == "GB":
            return f"{n:.0f} {unit}" if unit == "bytes" else f"{n:.1f} {unit}"
        n /= 1000
    return f"{n:.1f} GB"


def frames_in(folder: Path) -> list[Path]:
    return sorted(Path(folder).glob("frame_*.png"))


def encode(folder: str | Path, out: str | Path, fmt: str, fps: float = DEFAULT_FPS, progress=None,
           cancel=None) -> Path:
    """Encode ``folder``'s ``frame_000000.png``… into ``out``. ``progress(fraction)``; ``cancel.is_set()``."""
    folder, out = Path(folder), Path(out)
    frames = frames_in(folder)
    if not frames:
        raise EncodeError(f"no frames in {folder}")
    if not fps > 0:
        raise ValueError("the frame rate must be above 0")
    out.parent.mkdir(parents=True, exist_ok=True)
    ok, why = availability()[fmt]
    if not ok:
        raise EncodeError(f"{FORMATS[fmt]} {why}")
    if fmt == "mp4":
        _encode_mp4(folder, out, fps, len(frames), progress, cancel)
    else:
        _encode_pillow(frames, out, fmt, fps, progress, cancel)
    return out


def mp4_command(exe: str, folder: Path, out: Path, fps: float) -> list[str]:
    return [exe, "-y", "-hide_banner", "-loglevel", "error", "-nostats", "-progress", "pipe:1",
            "-framerate", f"{fps:g}", "-i", str(folder / FRAME_NAME),
            "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-preset", PRESET, "-crf", str(CRF),
            "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(out)]


def _encode_mp4(folder: Path, out: Path, fps: float, n: int, progress, cancel) -> None:
    cmd = mp4_command(ffmpeg_path(), folder, out, fps)
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8", errors="replace", creationflags=flags) as p:
        _watch_ffmpeg(p, out, n, progress, cancel)


def _watch_ffmpeg(p, out: Path, n: int, progress, cancel) -> None:
    try:
        for line in p.stdout:
            if cancel is not None and cancel.is_set():
                p.kill()
                raise Cancelled()
            if line.startswith("frame=") and progress is not None:
                try:
                    progress(min(int(line.split("=")[1]) / n, 1.0))
                except ValueError:
                    pass
        err = p.stderr.read()
        if p.wait() != 0:
            raise EncodeError(f"ffmpeg failed: {err.strip()[-400:]}")
    except BaseException:
        if p.poll() is None:
            p.kill()
        p.wait()
        out.unlink(missing_ok=True)
        raise


def _encode_pillow(frames: list[Path], out: Path, fmt: str, fps: float, progress, cancel) -> None:
    from PIL import Image
    ims = []
    try:
        for k, f in enumerate(frames):
            if cancel is not None and cancel.is_set():
                raise Cancelled()
            with Image.open(f) as im:
                ims.append(im.convert("RGB") if fmt == "gif" or im.mode not in ("RGB", "RGBA") else im.copy())
            if progress is not None:
                progress(0.5 * (k + 1) / len(frames))
        ms = int(round(1000 / fps))
        if fmt == "webp":
            ims[0].save(out, save_all=True, append_images=ims[1:], duration=ms, loop=0, quality=WEBP_QUALITY,
                        method=4)
        else:
            ims[0].save(out, save_all=True, append_images=ims[1:], duration=ms, loop=0, optimize=True)
        if progress is not None:
            progress(1.0)
    except BaseException:
        out.unlink(missing_ok=True)
        raise
    finally:
        for im in ims:
            im.close()
