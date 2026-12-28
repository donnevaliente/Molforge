"""Plugin API v1 (ADR-0027): discovery without running plugin code, the user's approval, loading with failure
isolation, and one plugin of each kind (the example package) working where MolForge's own do."""
import sys
from pathlib import Path

import numpy as np
import pytest

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "molforge-example-plugin"
ENTRY_POINTS = """[molforge.modifiers]
center_of_mass = molforge_example.modifiers:CenterOfMass

[molforge.stages]
nve_limit = molforge_example.stages:NVELimit

[molforge.io]
turbomole_coord = molforge_example.formats:COORD
gro_trajectory = molforge_example.formats:GroTrajectory

[molforge.backends]
lsf = molforge_example.lsf:Lsf
"""


def _install(site: Path, version: str = "0.1.0") -> None:
    """The example package as pip would leave it: its code importable and a dist-info with its entry points."""
    import shutil
    for old in site.glob("molforge_example_plugin-*.dist-info"):
        shutil.rmtree(old)
    d = site / f"molforge_example_plugin-{version}.dist-info"
    d.mkdir(parents=True)
    (d / "METADATA").write_text(f"Metadata-Version: 2.1\nName: molforge-example-plugin\nVersion: {version}\n")
    (d / "entry_points.txt").write_text(ENTRY_POINTS)
    if not (site / "molforge_example").exists():
        shutil.copytree(EXAMPLE / "src" / "molforge_example", site / "molforge_example")


@pytest.fixture
def registry(tmp_path, monkeypatch):
    """An isolated MolForge home, drop-in folder and site folder; every registry restored afterwards."""
    from molforge.core import plugins
    from molforge.core.analysis.pipeline.pipeline import MODIFIERS
    from molforge.core.ff import plugins as ffp
    from molforge.core.io import formats
    from molforge.core.protocol.stages import STAGE_TYPES
    from molforge.core.remote.scheduler import BACKENDS
    saved = [(d, dict(d)) for d in (MODIFIERS, STAGE_TYPES, BACKENDS, formats.READERS, formats.WRITERS)]
    traj = list(formats.TRAJECTORY_READERS)
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    monkeypatch.setenv("MOLFORGE_PLUGIN_DIR", str(tmp_path / "dropins"))
    site = tmp_path / "site"
    site.mkdir()
    monkeypatch.syspath_prepend(str(site))
    for m in [m for m in sys.modules if m.startswith(("molforge_example", "molforge_dropin_"))]:
        del sys.modules[m]                       # an earlier test's import must not count as this one's
    plugins.reset()
    yield plugins, site, tmp_path
    plugins.approvals_file().unlink(missing_ok=True)    # the reload below must not load this test's plugins again
    plugins.reset()
    ffp.reload()
    for d, copy in saved:
        d.clear()
        d.update(copy)
    formats.TRAJECTORY_READERS[:] = traj
    for m in [m for m in sys.modules if m.startswith(("molforge_example", "molforge_dropin_"))]:
        del sys.modules[m]
    plugins.reset()                                     # the next load() looks in the next test's folders


def test_new_sources_are_listed_disabled_and_nothing_runs(registry):
    plugins, site, _ = registry
    from molforge.core.analysis.pipeline.pipeline import MODIFIERS
    _install(site)
    found = {s.name: s for s in plugins.load()}
    assert set(found) == {"center_of_mass", "nve_limit", "turbomole_coord", "gro_trajectory", "lsf"}
    assert all(s.status == "new" and s.needs_decision for s in found.values())
    assert found["center_of_mass"].path.endswith("modifiers.py") and "molforge_example" in found["center_of_mass"].path
    assert found["lsf"].fingerprint == "molforge-example-plugin==0.1.0"
    assert "molforge_example" not in sys.modules and "CenterOfMass" not in MODIFIERS      # not imported, not added
    assert len(plugins.pending()) == 5


def test_enabling_runs_the_plugin_and_a_new_version_asks_again(registry):
    plugins, site, _ = registry
    from molforge.core.analysis.pipeline.frame import Frame
    from molforge.core.analysis.pipeline.pipeline import MODIFIERS
    _install(site)
    src = plugins.set_enabled(plugins.find("center_of_mass").key, True)
    assert src.status == "enabled" and [r.id for r in src.registered] == ["CenterOfMass"]
    com = MODIFIERS["CenterOfMass"]()
    f = Frame({"position": np.array([[0.0, 0, 0], [2.0, 0, 0]]), "mass": np.array([1.0, 3.0])})
    assert com.evaluate(f, None).attributes["com_x"] == pytest.approx(1.5)
    assert MODIFIERS["CenterOfMass"].group == "Example plugin"
    plugins.reset()                                         # the next start: remembered, loaded without asking
    assert plugins.find("center_of_mass").status == "enabled" and not any(
        s.name == "center_of_mass" for s in plugins.pending())
    _install(site, "0.2.0")                                 # an upgrade: disabled until approved again
    plugins.reset()
    s = plugins.find("center_of_mass")
    assert s.status == "changed" and s.needs_decision and not s.registered


def test_every_kind_works_where_molforge_s_own_do(registry, tmp_path):
    plugins, site, _ = registry
    from molforge.core.analysis.pipeline.sources import DumpSource
    from molforge.core.io import importers as im
    from molforge.core.protocol.script import Protocol
    from molforge.core.remote import scheduler
    from molforge.core.remote.profile import ClusterProfile
    _install(site)
    for s in plugins.load():
        plugins.set_enabled(s.key, True)
    assert not plugins.problems(), plugins.problems()
    # a stage: added, written, and read back from the script as that stage (not raw text)
    p = Protocol()
    p.add("nve_limit", steps=2000)
    text = p.to_script()
    assert "fix             s1_int all nve/limit ${s1_xmax}" in text
    back = Protocol.from_script(text)
    assert [type(b).__name__ for b in back.stages()] == ["NVELimit"] and back.stages()[0].params["steps"] == 2000
    # a reader and a writer: imported through the same window (bonds and orders worked out), written back
    coord = tmp_path / "water.coord"
    coord.write_text("$coord\n 0.0 0.0 0.0 o\n 1.43 1.11 0.0 h\n -1.43 1.11 0.0 h\n$end\n")
    r = im.read_structure(coord)
    assert r.combined.n_atoms == 3 and r.combined.n_bonds == 2 and "reader plugin" in r.reader
    assert "*.coord" in im.file_filter()
    out = im.write_structure(r.combined, tmp_path / "out.coord")
    assert np.allclose(im.read_structure(out).combined.positions, r.combined.positions, atol=1e-8)
    # a trajectory reader: a two-frame .gro file as an Analyze source
    gro = tmp_path / "traj.gro"
    frames = []
    for k, dx in enumerate((0.0, 0.1)):
        frames += [f"water t= {k}.0 step= {k * 500}", "    3",
                   f"    1SOL     OW    1{0.1 + dx:8.3f}{0.1:8.3f}{0.1:8.3f}",
                   f"    1SOL    HW1    2{0.2 + dx:8.3f}{0.1:8.3f}{0.1:8.3f}",
                   f"    1SOL    HW2    3{0.1 + dx:8.3f}{0.2:8.3f}{0.1:8.3f}", "   2.00000   2.00000   2.00000"]
    gro.write_text("\n".join(frames) + "\n")
    src = DumpSource([gro])
    assert len(src) == 2 and src.timesteps() == [0, 500]
    f1 = src.frame(1)
    assert np.allclose(f1.positions[0], [2.0, 1.0, 1.0]) and np.allclose(np.diag(f1.cell.matrix), 20.0)
    # a scheduler: in the cluster form's choices, and its job script rendered from its own template
    assert ("LSF (example plugin)", "lsf") in scheduler.choices()
    prof = ClusterProfile(alias="lsfc", host="login.example.edu", user="u", scheduler="lsf")
    res = scheduler.Resources(partition="normal", ntasks=8, walltime_min=90, account="hpc_alloc_A")
    text = scheduler.render_script(prof, res, "test job")
    assert "#BSUB -J test_job" in text and "#BSUB -P hpc_alloc_A" in text and "#BSUB -W 1:30" in text
    assert 'cd "${LS_SUBCWD:-$PWD}"' in text and ".molforge_exit" in text
    from molforge.core.remote.bundle import charge_lines
    assert "#BSUB -P hpc_alloc_A" in charge_lines(prof, res)


def test_drop_in_files_failures_and_conflicts_are_reported_never_fatal(registry):
    plugins, _, tmp = registry
    from molforge.core.analysis.pipeline.pipeline import MODIFIERS
    d = tmp / "dropins"
    d.mkdir()
    (d / "good.py").write_text(
        "from dataclasses import dataclass\nfrom molforge.api import Modifier\n"
        "@dataclass\nclass Doubler(Modifier):\n    molforge_api = '1.0'\n    factor: float = 2.0\n    title = 'Doubler'\n"
        "PLUGINS = [Doubler]\n")
    (d / "crash.py").write_text("raise RuntimeError('cannot import')\n")
    (d / "quits.py").write_text("import sys\nsys.exit(3)\n")
    (d / "clash.py").write_text(
        "from dataclasses import dataclass\nfrom typing import ClassVar\nfrom molforge.api import Stage, Modifier\n"
        "@dataclass\nclass MyNVT(Stage):\n    molforge_api: ClassVar[str] = '1.0'\n    kind: ClassVar[str] = 'nvt'\n"
        "    def body(self, ctx):\n        return []\n"
        "@dataclass\nclass Future(Modifier):\n    molforge_api = '2.0'\n"
        "@dataclass\nclass Undeclared(Modifier):\n    pass\n"
        "PLUGINS = [MyNVT, Future, Undeclared]\n")
    assert {s.name: s.status for s in plugins.load()} == dict.fromkeys(["clash", "crash", "good", "quits"], "new")
    for s in plugins.sources():
        plugins.set_enabled(s.key, True)
    st = {s.name: s for s in plugins.sources()}
    assert st["good"].status == "enabled" and "Doubler" in MODIFIERS
    assert st["crash"].status == "failed" and "cannot import" in st["crash"].error
    assert st["quits"].status == "failed" and "SystemExit" in st["quits"].error
    msg = st["clash"].error
    assert "kind 'nvt' exists already" in msg and "plugin API 2.0" in msg and "does not declare molforge_api" in msg
    from molforge.core.protocol.stages import NVT, STAGE_TYPES
    assert STAGE_TYPES["nvt"] is NVT                                     # MolForge's own stage untouched
    (d / "good.py").write_text((d / "good.py").read_text() + "# edited\n")
    plugins.reset()
    assert plugins.find("good").status == "changed"                     # a changed file asks again


def test_a_plugin_cannot_take_a_builtin_format_or_scheduler(registry):
    plugins, _, _ = registry
    from molforge.api import Backend, PluginError, StructureReader
    from molforge.core.plugins import register_class

    class Pdb(StructureReader):
        molforge_api = "1.0"
        extensions = (".pdb",)

        def read(self, path):
            return []

    class Slurm2(Backend):
        molforge_api = "1.0"
        name = "slurm"

    for cls, why in ((Pdb, "read by MolForge"), (Slurm2, "exists already")):
        with pytest.raises((PluginError, ValueError), match=why):
            register_class(cls, "test")


def test_the_command_line_lists_and_enables(registry):
    plugins, site, _ = registry
    from typer.testing import CliRunner

    from molforge.cli import app
    _install(site)
    run = CliRunner()
    out = run.invoke(app, ["plugins", "list"]).output
    assert "center_of_mass  [new]" in out and "enable with: molforge plugins enable center_of_mass" in out
    r = run.invoke(app, ["plugins", "enable", "nve_limit"], input="n\n")
    assert r.exit_code == 1 and plugins.find("nve_limit").status == "new"      # declined: nothing runs
    r = run.invoke(app, ["plugins", "enable", "nve_limit", "--yes"])
    assert r.exit_code == 0 and "adds Protocol stage: NVE/limit (capped displacement) (nve_limit)" in r.output
    assert run.invoke(app, ["plugins", "disable", "nve_limit"]).exit_code == 0
    plugins.reset()
    assert plugins.find("nve_limit").status == "disabled"
