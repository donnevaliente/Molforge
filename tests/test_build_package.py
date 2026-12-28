"""The Linux and macOS packages' own checks (roadmap 6.8): the macOS floor read from the bundled Mach-O files."""
import importlib.util
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("build_package", ROOT / "scripts" / "build_package.py")
bp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bp)


def _macho(major: int, minor: int) -> bytes:
    """A 64-bit Mach-O header with one LC_BUILD_VERSION (platform macOS, minos major.minor)."""
    cmd = struct.pack("<IIIIII", 0x32, 24, 1, (major << 16) | (minor << 8), (26 << 16), 0)
    return struct.pack("<IiiIIIII", 0xFEEDFACF, 0x0100000C, 0, 6, 1, len(cmd), 0, 0) + cmd


def _fat(arm64: bytes) -> bytes:
    """A universal file holding an x86_64 slice that asks for 11.0 and the given arm64 slice."""
    x86 = _macho(11, 0)
    off1, off2 = 64, 64 + len(x86)
    head = struct.pack(">II", 0xCAFEBABE, 2) + struct.pack(">iiIII", 0x01000007, 3, off1, len(x86), 0) + \
        struct.pack(">iiIII", 0x0100000C, 0, off2, len(arm64), 0)
    return head.ljust(64, b"\0") + x86 + arm64


def test_the_macos_floor_is_the_newest_minimum_any_bundled_binary_asks_for(tmp_path):
    app = tmp_path / "MolForge.app" / "Contents"
    (app / "Frameworks" / "PySide6").mkdir(parents=True)
    (app / "MacOS").mkdir()
    (app / "MacOS" / "MolForge").write_bytes(_macho(11, 0))
    (app / "Frameworks" / "PySide6" / "QtCore.abi3.so").write_bytes(_fat(_macho(15, 0)))   # the arm64 slice counts
    (app / "Frameworks" / "notes.txt").write_text("not a binary")
    floor, files = bp.macos_floor(tmp_path / "MolForge.app")
    assert floor == "15.0" and files == [str(Path("Contents/Frameworks/PySide6/QtCore.abi3.so"))]
    (app / "Frameworks" / "packmol").write_bytes(_macho(26, 0))             # the CI runner's own target
    assert bp.macos_floor(tmp_path / "MolForge.app")[0] == "26.0"
    assert bp.MACOS_MIN == "15.0"
    spec = (ROOT / "packaging" / "molforge.spec").read_text(encoding="utf-8")
    boot = (ROOT / "scripts" / "bootstrap_tools.py").read_text(encoding="utf-8")
    assert 'MACOS_MIN = "15.0"' in spec and '"LSMinimumSystemVersion": MACOS_MIN' in spec
    assert 'MACOS_MIN = "15.0"' in boot and 'env["MACOSX_DEPLOYMENT_TARGET"] = MACOS_MIN' in boot
