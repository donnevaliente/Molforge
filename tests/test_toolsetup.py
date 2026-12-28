"""Packaging (Phase 5.5): the external programs and how the installed app gets them, the frozen-app plumbing, the
loading screen, the self-test."""
import hashlib
import sys
import zipfile
from pathlib import Path

import pytest

from molforge.core import tools, toolsetup

ROOT = Path(__file__).resolve().parents[1]


def test_every_program_says_how_it_is_obtained():
    its = {i.id: i for i in toolsetup.items()}
    assert {"lammps", "packmol", "ambertools", "openbabel", "xtb", "ketcher", "orca", "mace", "foyer"} <= set(its)
    assert its["packmol"].how == "bundled" and its["packmol"].licence == "MIT"
    assert its["orca"].how == "external"
    if sys.platform == "win32":
        assert its["lammps"].how == "external" and its["lammps"].link.startswith("https://")
    for i in its.values():                    # nothing under the (L)GPL is bundled
        if "GPL" in i.licence:
            assert i.how in ("pixi", "pack", "external", "download", "build"), i.id


def test_downloads_are_refused_unless_the_checksum_matches(tmp_path):
    src = tmp_path / "file.bin"
    src.write_bytes(b"pinned content")
    good = hashlib.sha256(b"pinned content").hexdigest()
    url = src.as_uri()
    with pytest.raises(toolsetup.SetupError, match="not the pinned"):
        toolsetup.download(url, tmp_path / "out" / "a.bin", "0" * 64)
    assert not (tmp_path / "out" / "a.bin").exists() and not list((tmp_path / "out").glob("*.part"))
    got = toolsetup.download(url, tmp_path / "out" / "a.bin", good)
    assert got.read_bytes() == b"pinned content"


def test_archives_cannot_write_outside_their_folder(tmp_path):
    z = tmp_path / "evil.zip"
    with zipfile.ZipFile(z, "w") as f:
        f.writestr("../escaped.txt", "x")
    with pytest.raises(toolsetup.SetupError, match="unsafe path"):
        toolsetup._extract(z, tmp_path / "dest")
    assert not (tmp_path / "escaped.txt").exists()


def test_tar_archives_cannot_write_outside_their_folder(tmp_path):
    import io
    import tarfile
    t = tmp_path / "evil.tar.gz"
    with tarfile.open(t, "w:gz") as f:
        data = b"x"
        ti = tarfile.TarInfo("../escaped.txt")
        ti.size = len(data)
        f.addfile(ti, io.BytesIO(data))
    with pytest.raises(toolsetup.SetupError, match="unsafe path"):
        toolsetup._extract(t, tmp_path / "dest")
    assert not (tmp_path / "escaped.txt").exists()
    good = tmp_path / "pixi.tar.gz"                # the shape of pixi's Linux and macOS releases: one file at the top
    with tarfile.open(good, "w:gz") as f:
        ti = tarfile.TarInfo("pixi")
        ti.size, ti.mode = 4, 0o755
        f.addfile(ti, io.BytesIO(b"\x7fELF"))
    toolsetup._extract(good, tmp_path / "px")
    assert (tmp_path / "px" / "pixi").read_bytes() == b"\x7fELF"


def test_pixi_is_pinned_for_every_platform_the_lock_covers():
    import tomllib
    platforms = tomllib.loads((ROOT / "tools" / "pixi.toml").read_text(encoding="utf-8"))["workspace"]["platforms"]
    assert set(platforms) == {"win-64", "linux-64", "osx-arm64"}
    for p in platforms:
        pin = toolsetup.pixi_pin(p)
        assert pin["url"].startswith("https://github.com/prefix-dev/pixi/releases/download/v0.84.2/")
        assert len(pin["sha256"]) == 64 and pin["url"].endswith(".zip" if p == "win-64" else ".tar.gz")
    with pytest.raises(toolsetup.SetupError, match="no pinned pixi"):
        toolsetup.pixi_pin("osx-64")
    assert toolsetup.PIXI == toolsetup.pixi_pin("win-64")      # bootstrap_tools.py's pin


def test_on_linux_and_macos_lammps_and_ambertools_come_from_the_lock(monkeypatch):
    monkeypatch.setattr(toolsetup.os, "name", "posix")
    its = {i.id: i for i in toolsetup.items()}
    assert its["lammps"].how == its["ambertools"].how == "pixi"
    assert "REACTION" in its["lammps"].notes[0]
    assert "MOLFORGE_ORCA" in its["orca"].notes[0]
    assert toolsetup.PIXI_ENV["lammps"] == "lammps" and toolsetup.PIXI_ENV["ambertools"] == "ambertools"
    import tomllib
    man = tomllib.loads((ROOT / "tools" / "pixi.toml").read_text(encoding="utf-8"))
    for env in ("lammps", "ambertools"):
        assert env in man["environments"] and man["feature"][env]["platforms"] == ["linux-64", "osx-arm64"]
    lock = (ROOT / "tools" / "pixi.lock").read_text(encoding="utf-8")
    assert "lammps-2024.08.29-cpu_" in lock and "_nompi_" in lock and "ambertools-26.0-" in lock


def test_on_linux_and_macos_lammps_with_reaction_and_fep_can_be_built_here(monkeypatch):
    import tomllib
    monkeypatch.setattr(toolsetup.os, "name", "posix")
    its = {i.id: i for i in toolsetup.items()}
    b = its["lammps-build"]
    assert b.how == "build" and not b.essential and b.licence == "GPL-2.0" and b.check is tools.lammps_built
    assert "REACTION" in b.purpose or "REACTION" in b.title + b.purpose
    assert "built here" in its["lammps"].notes[0]                    # conda-forge's row points at it
    monkeypatch.undo()                                                # Path needs the real os.name
    src = toolsetup.LAMMPS_SOURCE
    assert src["tag"] == "stable_29Aug2024_update3" and src["url"].endswith(src["tag"] + ".tar.gz")
    assert len(src["sha256"]) == 64
    man = tomllib.loads((ROOT / "tools" / "pixi.toml").read_text(encoding="utf-8"))
    assert man["feature"]["lammps-build"]["platforms"] == ["linux-64", "osx-arm64"]
    assert man["feature"]["lammps-build"]["dependencies"]["cmake"] == ">=3.24,<4"    # CMake 4 refuses old projects
    assert "lammps-build" in man["environments"]
    assert "lammps-build:" in (ROOT / "tools" / "pixi.lock").read_text(encoding="utf-8")
    a = toolsetup.lammps_cmake_args(Path("/s"), Path("/p"))
    assert a[a.index("-C") + 1].replace("\\", "/").endswith("cmake/presets/most.cmake")
    assert {"-DPKG_VORONOI=OFF", "-DPKG_MACHDYN=OFF", "-DBUILD_MPI=OFF", "-DBUILD_OMP=ON", "-DFFT=FFTW3"} <= set(a)
    assert "-DZLIB_INCLUDE_DIR=$PREFIX/include" in a                 # never the system's zlib
    assert {"-DWITH_CURL=OFF", "-DWITH_PNG=OFF", "-DWITH_JPEG=OFF", "-DWITH_FFMPEG=OFF"} <= set(a)
    script = toolsetup.lammps_build_script(Path("/s"), Path("/b"), Path("/p"), 4)
    assert 'PREFIX="$CONDA_PREFIX"' in script
    assert "set -euo pipefail" in script and "${CMAKE_ARGS:-}" in script and "-j 4" in script


def test_lammps_is_never_built_on_windows(monkeypatch):
    monkeypatch.setattr(toolsetup.os, "name", "nt")
    assert "lammps-build" not in {i.id for i in toolsetup.items()}
    with pytest.raises(toolsetup.SetupError, match="installer"):
        toolsetup.build_lammps(lambda m: None)


def test_lammps_built_here_is_used_before_conda_forges(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_TOOLS", str(tmp_path))
    monkeypatch.delenv("MOLFORGE_LAMMPS", raising=False)
    monkeypatch.delenv("LOCALAPPDATA", raising=False)
    monkeypatch.setattr(tools.shutil, "which", lambda name: None)
    for d in (".pixi/envs/lammps/bin/lmp", "lammps-build/install/bin/lmp"):
        f = tmp_path / d
        f.parent.mkdir(parents=True)
        f.write_text("")
    tools.lammps.cache_clear()
    try:
        assert tools.lammps().path == tmp_path / "lammps-build" / "install" / "bin" / "lmp"
        assert tools.lammps_built().ok
    finally:
        tools.lammps.cache_clear()


def test_tools_find_lammps_and_ambertools_in_their_environments(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_TOOLS", str(tmp_path))
    monkeypatch.delenv("MOLFORGE_LAMMPS", raising=False)
    monkeypatch.delenv("MOLFORGE_AMBERHOME", raising=False)
    monkeypatch.delenv("LOCALAPPDATA", raising=False)
    monkeypatch.setattr(tools.shutil, "which", lambda name: None)
    for d in ("lammps/bin/lmp", "ambertools/bin/antechamber"):
        f = tmp_path / ".pixi" / "envs" / d
        f.parent.mkdir(parents=True)
        f.write_text("")
    tools.lammps.cache_clear()
    tools.amberhome.cache_clear()
    try:
        assert tools.lammps().path == tmp_path / ".pixi" / "envs" / "lammps" / "bin" / "lmp"
        a = tools.amberhome()
        assert a.ok and a.env["AMBERHOME"] == (tmp_path / ".pixi" / "envs" / "ambertools").as_posix()
        assert "conda-forge" in a.version
    finally:
        tools.lammps.cache_clear()
        tools.amberhome.cache_clear()


def test_a_pack_is_accepted_only_with_its_pinned_checksum(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_TOOLS", str(tmp_path / "tools"))
    fake = tmp_path / "molforge-ambertools-26.0-win64.zip"
    with zipfile.ZipFile(fake, "w") as f:
        f.writestr("bin/antechamber.exe", "not it")
    with pytest.raises(toolsetup.SetupError, match="not the pinned ambertools pack"):
        toolsetup.install_pack_file(fake)
    assert not (tmp_path / "tools" / "amber").exists()


@pytest.mark.amber
def test_the_built_pack_installs_and_types(tmp_path, monkeypatch):
    if not (ROOT / "tools" / "amber" / "bin" / "antechamber.exe").exists():
        pytest.skip("the AmberTools programs are not built on this machine")
    import subprocess
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "build_tool_pack.py"), "ambertools"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    pack = ROOT / "dist" / "packs" / toolsetup.PACKS["ambertools"]["file"]
    assert toolsetup.sha256_of(pack) == toolsetup.PACKS["ambertools"]["sha256"]      # reproducible and pinned
    monkeypatch.setenv("MOLFORGE_TOOLS", str(tmp_path / "tools"))
    monkeypatch.delenv("MOLFORGE_AMBERHOME", raising=False)
    toolsetup.install_pack_file(pack)
    names = zipfile.ZipFile(pack).namelist()
    assert "BUILD.txt" in names and "AmberTools_LICENSE" in names
    assert toolsetup.PACKS["ambertools"]["source_sha256"] in zipfile.ZipFile(pack).read("BUILD.txt").decode()
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.gaff import assign_gaff
    s = from_smiles("CCN", "ethylamine")
    assert assign_gaff(s, "gaff2").ok and "n8" in list(s.atoms["gaff_type"])


def test_worker_commands_in_a_checkout_and_in_the_installed_app(monkeypatch, tmp_path):
    assert tools.module_cmd("x.y")[1:] == ["-m", "x.y"]
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    monkeypatch.delenv("MOLFORGE_TOOLS", raising=False)
    assert tools.module_cmd("x.y")[1:] == ["--molforge-module", "x.y"]
    assert tools.tools_dir() == tmp_path / "MolForge" / "tools"
    with pytest.raises(FileNotFoundError, match="Tools Setup"):
        tools.ob_worker_cmd()                          # the installed app never falls back to a bundled Open Babel
    monkeypatch.delattr(sys, "frozen")
    ob = tools.openbabel()
    if ob.ok:
        cmd = tools.ob_worker_cmd()
        assert cmd[1] == "-I" and cmd[2].endswith("ob_worker.py")


def test_downloads_trust_the_system_store_and_certifi():
    """A fresh Windows lacks most root certificates until Windows itself fetches them, so downloads also trust
    certifi's bundle (2026-11-28: the clean-install gate failed with "unable to get local issuer certificate")."""
    import ssl

    import certifi

    from molforge.core import tools
    ctx = tools.https_context()
    assert ctx.verify_mode == ssl.CERT_REQUIRED and ctx.check_hostname
    bundle = ssl.create_default_context(cafile=certifi.where())
    assert len(ctx.get_ca_certs()) >= len(bundle.get_ca_certs())


def test_a_missing_program_is_a_message_and_exit_code_3(monkeypatch, capsys):
    from molforge import cli

    def missing():
        raise FileNotFoundError("Open Babel is not installed: Window › Tools Setup… installs it")
    monkeypatch.setattr(cli, "app", missing)
    with pytest.raises(SystemExit) as e:
        cli.main()
    assert e.value.code == 3 and "Error: Open Babel is not installed" in capsys.readouterr().err
