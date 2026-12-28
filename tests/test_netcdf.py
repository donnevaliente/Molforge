"""Stage 4.6: LAMMPS ``dump netcdf`` (ADR-0026 decision 1; docs/phase4.md).

The fixture is one real run (LAMMPS 30 Sep 2026 develop with the NETCDF package, an epoxy-amine system of 760 atoms,
NPT in a triclinic cell, 2 frames) that wrote the same frames three ways: a text dump at ``%.17g``, a NetCDF dump in
single precision and one in double precision with ``thermo yes``. ``tests/fixtures/netcdf/in.lammps`` is its input.
"""
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("netCDF4")

from molforge.core.analysis.pipeline.sources import DumpSource
from molforge.core.io.lammps_netcdf import NetCDFReader, cell_from_lengths_angles, is_netcdf

FIX = Path(__file__).parent / "fixtures"
NC = FIX / "netcdf"
DATA = FIX / "eventlog_cure" / "data.in"


def _sources(**kw):
    return [DumpSource(NC / n, data=DATA, **kw) for n in ("dump.nc1.lammpstrj.gz", "dump.nc1.double.nc", "dump.nc1.nc")]


def test_a_netcdf_dump_reads_the_same_as_the_text_dump_of_the_same_run():
    """The 4.6 gate: every column, the cell and the bonds equal the text dump's (exactly in double precision, to
    float32 precision otherwise)."""
    text, dbl, sgl = _sources(timestep_fs=1.0)
    assert len(text) == len(dbl) == len(sgl) == 2
    assert text.timesteps() == dbl.timesteps() == sgl.timesteps() == [1000, 1050]
    for i in range(2):
        a, b, c = text.frame(i), dbl.frame(i), sgl.frame(i)
        assert set(a.particles) == set(b.particles) == set(c.particles)
        for k, col in a.particles.items():
            x, y, z = np.asarray(col), np.asarray(b.particles[k]), np.asarray(c.particles[k])
            if x.dtype == object:                                       # elements and labels from the data file
                assert (x == y).all() and (x == z).all()
                continue
            assert np.array_equal(x, y), k                              # double: identical
            assert np.allclose(x, z, rtol=0, atol=2e-6 * max(1.0, np.abs(x).max())), k   # float32
        assert np.allclose(a.cell.matrix, b.cell.matrix, atol=1e-12) and np.allclose(a.cell.origin, b.cell.origin)
        assert np.allclose(a.cell.matrix, c.cell.matrix, atol=1e-5)
        assert abs(a.cell.matrix[1, 0] - 2.5) < 0.2 and a.cell.matrix[2, 0] < 0           # triclinic: xy, xz kept
        assert np.array_equal(a.bonds.pairs, b.bonds.pairs) and len(a.bonds) > 700
        assert b.attributes["time_ps"] == pytest.approx(a.attributes["time_ps"])


def _stale_step_file(path: Path) -> Path:
    """What the 21-frame run of ``workspace/netcdf_check`` wrote with ``thermo yes`` (thermo every 100, a frame every
    50): ``Step`` repeats the last thermo output between thermo steps."""
    import netCDF4
    with netCDF4.Dataset(path, "w") as d:
        d.Conventions = "AMBER"
        d.createDimension("frame", None)
        d.createDimension("atom", 2)
        d.createDimension("spatial", 3)
        d.createDimension("cell_spatial", 3)
        d.createDimension("cell_angular", 3)
        t = d.createVariable("time", "f8", ("frame",))
        t.units = "femtosecond"
        t[:] = [1000.0, 1050.0, 1100.0]
        d.createVariable("Step", "i8", ("frame",))[:] = [1000, 1000, 1100]
        d.createVariable("cell_lengths", "f4", ("frame", "cell_spatial"))[:] = np.full((3, 3), 10.0)
        d.createVariable("cell_angles", "f4", ("frame", "cell_angular"))[:] = np.full((3, 3), 90.0)
        d.createVariable("id", "i4", ("frame", "atom"))[:] = [[2, 1]] * 3
        d.createVariable("coordinates", "f4", ("frame", "atom", "spatial"))[:] = [[[2, 2, 2], [1, 1, 1]]] * 3
    return path


def test_the_timestep_comes_from_the_time_not_the_stale_thermo_step(tmp_path):
    """``dump_modify thermo yes`` repeats the last thermo output between thermo steps, so ``Step`` is used only when
    no timestep is known and it rises at every frame."""
    stale = NetCDFReader(_stale_step_file(tmp_path / "stale.nc"))
    assert stale.timesteps == [0, 1, 2] and "frame's index" in stale.timestep_note
    assert NetCDFReader(tmp_path / "stale.nc", timestep_fs=1.0).timesteps == [1000, 1050, 1100]
    f0 = stale.frame(0)
    assert list(f0.data["id"]) == [1, 2] and np.allclose(f0.positions(), [[1, 1, 1], [2, 2, 2]])   # sorted by id
    r = NetCDFReader(NC / "dump.nc1.double.nc")
    assert r.timesteps == [1000, 1050] and not r.timestep_note       # Step fresh here: 1050 was a thermo step
    assert NetCDFReader(NC / "dump.nc1.double.nc", timestep_fs=1.0).timesteps == [1000, 1050]
    assert NetCDFReader(NC / "dump.nc1.nc", timestep_fs=0.5).timesteps == [2000, 2100]
    r = NetCDFReader(NC / "dump.nc1.nc")
    fr = r.frame(1)
    assert fr.time_fs == 1050.0 and fr.n_atoms == 760 and fr.columns[:3] == ["id", "mol", "type"]
    assert {"x", "y", "z", "xu", "yu", "zu", "vx", "vy", "vz", "ix", "iy", "iz", "q"} <= set(fr.columns)


@pytest.mark.parametrize("seed", range(5))
def test_cell_lengths_and_angles_give_back_lammps_tilts(seed):
    rng = np.random.default_rng(seed)
    lx, ly, lz = rng.uniform(10, 40, 3)
    xy, xz, yz = rng.uniform(-0.4, 0.4, 3) * np.array([lx, lx, ly])
    a, b, c = lx, np.hypot(ly, xy), np.sqrt(lz ** 2 + xz ** 2 + yz ** 2)          # LAMMPS's own formulas
    alpha = np.degrees(np.arccos((xy * xz + ly * yz) / (b * c)))
    beta, gamma = np.degrees(np.arccos(xz / c)), np.degrees(np.arccos(xy / b))
    ll, tilt = cell_from_lengths_angles([a, b, c], [alpha, beta, gamma])
    assert np.allclose(ll, [lx, ly, lz]) and np.allclose(tilt, [xy, xz, yz])
    ll, tilt = cell_from_lengths_angles([a, b, c], [90.0, 90.0, 90.0])
    assert np.array_equal(tilt, np.zeros(3)) and np.allclose(ll, [a, b, c])


def test_netcdf_files_are_recognised_and_found_in_a_job(tmp_path):
    import shutil

    from molforge.core.analysis.pipeline import presets
    assert is_netcdf(NC / "dump.nc1.nc") and not is_netcdf(NC / "dump.nc1.lammpstrj.gz")
    job = tmp_path / "job"
    job.mkdir()
    shutil.copy(NC / "dump.nc1.nc", job / "dump.s2.nc")
    shutil.copy(DATA, job / "data.in")
    (job / "in.protocol").write_text("read_data data.in\nvariable s2_timestep equal 1.0\ntimestep ${s2_timestep}\n")
    src = presets.source_for(job)
    assert type(src).__name__ == "DumpSource" and src.dump_files()[0].name == "dump.s2.nc"
    assert len(src) == 2


def test_the_md_stages_write_netcdf_only_when_asked():
    from molforge.core.protocol.script import Protocol, Settings
    from molforge.core.protocol.stages import NPT, NVT
    ctx = {"type_elements": "C O H"}
    plain = NVT(id="s2").body(ctx)
    assert not any("netcdf" in ln for ln in plain) and any("dump.s2.lammpstrj" in ln for ln in plain)
    st = NPT(id="s3", params={"dump_netcdf": True})
    body = st.body(ctx)
    dump = [ln for ln in body if ln.startswith("dump ")]
    assert dump == ["dump            s3_dump all netcdf ${s3_dump_every} dump.s3.nc id mol type q x y z ix iy iz"]
    assert not any("dump_modify" in ln for ln in body)
    assert any(ln.split()[:2] == ["variable", "s3_dump_netcdf"] and ln.split()[3] == "1" for ln in body)
    back = NPT.from_block(3, "s3", "NPT", body, ctx)
    assert back is not None and back.params["dump_netcdf"] is True
    p = Protocol(name="t", settings=Settings(styles=["units           real", "atom_style      full"],
                                             data_file="data.x", params_file="x.params"), ctx=dict(ctx))
    p.add("npt", "Prod", steps=1000, dump_netcdf=True)
    text = p.to_script()
    assert Protocol.from_script(text, ctx).to_script() == text


def test_a_cluster_without_netcdf_is_refused_before_upload():
    from molforge.core.remote.profile import ClusterProfile, LammpsEnv, LammpsInstall
    from molforge.core.remote.scheduler import check_compatibility, required_styles
    script = ("pair_style lj/cut 10\ndump d all netcdf 100 dump.p.nc id type x y z\n"
              "dump t all custom 100 dump.t.lammpstrj id x y z\n")
    assert required_styles(script)["dump"] == {"netcdf", "custom"}
    styles = {"pair": ["lj/cut"], "dump": ["custom", "local", "xyz"]}
    env = LammpsEnv("e", "module", LammpsInstall(exe="lmp", version="29Aug2024", styles=styles))
    prof = ClusterProfile(alias="c", host="h", user="u", environments=[env], default_env="e")
    issues = check_compatibility(script, prof, "e")
    assert issues == [("error", "dump style 'netcdf' is not in the cluster's LAMMPS environment 'e' (lmp 29Aug2024)")]
    env.lammps.styles["dump"].append("netcdf")
    assert check_compatibility(script, prof, "e") == []


def test_the_build_kit_offers_the_netcdf_package():
    from molforge.core.remote import buildenv
    assert "NETCDF" in buildenv.EXTRA_PACKAGES
    for route in ("none", "mace-mliap"):
        s = buildenv.BuildSpec("x", route=route, packages=["NETCDF"])
        assert "-D PKG_NETCDF=ON" in buildenv.cmake_args(s) and '-D NETCDF_DIR="$PREFIX"' in buildenv.cmake_args(s)
        assert "  - libnetcdf" in buildenv.environment_yml(s)
    assert "libnetcdf" not in buildenv.environment_yml(buildenv.BuildSpec("x", route="none"))
