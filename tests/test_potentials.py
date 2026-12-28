"""ADR-0022 step 5 (ADR-0017 Potential Manager): the potential library, the kinds and what they read from each
format, the mlip plugin and its mixing guard, the build check, LAMMPS files, and each kind against a reference:
LAMMPS's own example logs (SNAP + ZBL, MEAM, ReaxFF), published values (Tersoff Si, Mishin Cu EAM), EAM in ASE
against LAMMPS, and MACE through the local ASE route."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pytest

from molforge.core import tools
from molforge.core.ff import plugins
from molforge.core.model.system import Cell, System


@pytest.fixture
def lib(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", str(tmp_path / "potentials"))
    from molforge.core import potentials
    return potentials


def _lammps_root() -> Path:
    """The LAMMPS installation, whose example potential files some tests read; they skip without one (CI)."""
    t = tools.lammps()
    if not t.ok:
        pytest.skip("needs a LAMMPS installation (its example potential files)")
    root = Path(t.require()).parent.parent
    if not (root / "Potentials").is_dir():        # the Windows installer's layout; conda-forge's LAMMPS has none
        pytest.skip("this LAMMPS installation has no Potentials folder of examples")
    return root


def crystal(el, kind, a, n):
    b = {"bcc": [[0, 0, 0], [.5, .5, .5]], "fcc": [[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]]}
    b["diamond"] = b["fcc"] + [[x + .25 for x in v] for v in b["fcc"]]
    basis = np.array(b[kind], float)
    pos = np.array([(v + [i, j, k]) * a for i in range(n) for j in range(n) for k in range(n) for v in basis])
    s = System(f"{el}_{kind}")
    s.add_atoms([el] * len(pos), pos)
    s.cell = Cell.orthorhombic(n * a, n * a, n * a)
    return s


def _setfl(path: Path, elements=("Cu",)) -> Path:
    """A tiny valid setfl file (zero functions): enough to read its header."""
    nr = nrho = 5
    lines = ["# test", "# DATE: 2026-11-24 UNITS: metal CONTRIBUTOR: MolForge CITATION: none", "# 3",
             f"{len(elements)} " + " ".join(elements), f"{nrho} 0.1 {nr} 0.1 4.5"]
    for _ in elements:
        lines += ["29 63.546 3.615 fcc"] + ["0.0"] * (nrho + nr)
    lines += ["0.0"] * (nr * len(elements) * (len(elements) + 1) // 2)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_the_library_is_content_addressed_and_reads_the_format(lib, tmp_path):
    f = _setfl(tmp_path / "CuNi.eam.alloy", ("Cu", "Ni"))
    p = lib.add(f)
    assert p.kind == "eam/alloy" and p.elements == ["Cu", "Ni"] and p.cutoff == 4.5 and p.units == "metal"
    assert p.name == "CuNi" and p.folder.is_dir() and (p.folder / "potential.toml").is_file()
    assert lib.add(f).sha256 == p.sha256 and len(lib.list_all()) == 1            # the same file once
    assert lib.get(p.sha256[:10]).elements == ["Cu", "Ni"]
    with pytest.raises(lib.PotentialError, match="cannot tell the kind"):
        lib.guess_kind([tmp_path / "x.dat"])


def test_a_citation_can_be_given_after_import(lib, tmp_path, qtbot):
    """An imported file often states no citation (UMA's checkpoint does not; its model card does, 2026-12-20): the
    Potential Manager's Edit Citation sets it, and the library record keeps it."""
    from molforge.core.potentials import library
    p = lib.add(_setfl(tmp_path / "Cu.eam.alloy"))
    assert library.set_citation(p.sha256, "  Doe et al. 2026  ").citation == "Doe et al. 2026"
    assert lib.get(p.sha256).citation == "Doe et al. 2026"
    from molforge.gui.views.potentials import PotentialManagerDialog
    dlg = PotentialManagerDialog(None)
    qtbot.addWidget(dlg)
    assert dlg.edit_citation("x") is None                          # nothing selected
    dlg.table.selectRow(0)
    assert dlg.edit_citation("Roe 2027").citation == "Roe 2027" and lib.get(p.sha256).citation == "Roe 2027"
    assert "Roe 2027" in dlg.table.item(0, 0).toolTip()


def test_restricted_licences_need_acceptance(lib, tmp_path):
    e = lib.CATALOG["mace-off24-medium"]
    assert e.restricted and "not for commercial purposes" in e.licence and e.git_sha1
    with pytest.raises(lib.PotentialError, match="accept its licence"):
        lib.download("mace-off24-medium")
    with pytest.raises(lib.PotentialError, match="restricts use"):
        lib.add(_setfl(tmp_path / "x.eam.alloy"), restricted=True, licence="ASL")
    assert not lib.CATALOG["mace-mp-0b3-medium"].restricted and lib.CATALOG["mace-mp-0b3-medium"].sha256


def test_the_mlip_plugin_types_by_element_and_refuses_mixtures(lib, tmp_path):
    from molforge.core.build.packmol import combine_forcefields
    from molforge.core.ff.plugins.mlip import check_build
    from molforge.core.remote.profile import LammpsInstall
    p = lib.add(_setfl(tmp_path / "Cu.eam.alloy"))
    s = crystal("Cu", "fcc", 3.615, 2)
    issues = plugins.get("potential").assign(s, p)
    assert not [m for sev, m in issues if sev == "error"]
    assert [r.label for r in s.types["atom"]] == ["Cu"] and s.meta["forcefield"]["potential"] == p.sha256
    assert plugins.plugin_id_of(s) == "potential" and not s.atoms["charge"].any()
    au = crystal("Au", "fcc", 4.08, 1)
    err = plugins.get("potential").assign(au, p)
    assert err[0][0] == "error" and "no parameters for Au" in err[0][1]
    with pytest.raises(plugins.MixingError):
        plugins.check_mixture(["potential", "pcff"])                  # no classical molecules with a potential
    other = tmp_path / "Cu2.eam.alloy"
    other.write_text(_setfl(tmp_path / "tmp.eam.alloy").read_text(encoding="utf-8") + "0.0\n", encoding="utf-8")
    q = lib.add(other)
    s2 = crystal("Cu", "fcc", 3.615, 1)
    plugins.get("potential").assign(s2, q)
    with pytest.raises(plugins.MixingError, match="different potentials"):
        combine_forcefields(System("box"), [s, s2])
    bare = LammpsInstall(packages=["KSPACE"], styles={"pair": ["lj/cut"]})
    errs = [m for sev, m in check_build(p, bare, "the cluster's LAMMPS") if sev == "error"]
    assert any("MANYBODY" in m for m in errs) and any("eam/alloy" in m for m in errs)


def test_mace_has_no_lammps_route_on_these_builds(lib):
    from molforge.core.ff.plugins.mlip import check_build
    from molforge.core.potentials.library import Potential
    from molforge.core.remote.profile import LammpsInstall
    fake = Potential("0" * 64, "mace", "m", {"file": "m.model"}, ["H", "O"], "metal", 6.0)
    errs = [m for _, m in check_build(fake, LammpsInstall(packages=["ML-IAP"], styles={"pair": ["mliap"]}))]
    assert any("PYTHON" in m and "through ASE" in m for m in errs)
    from molforge.core.potentials.kinds import Mace
    ace = LammpsInstall(packages=["ML-MACE", "KOKKOS"], styles={"pair": ["mace", "mace/kk"]})
    gpu = LammpsInstall(packages=["ML-IAP", "PYTHON", "KOKKOS"], styles={"pair": ["mliap", "mliap/kk"]})
    assert (Mace.route_of(ace), Mace.route_of(gpu)) == ("libtorch", "mliap")
    assert not check_build(fake, ace) and not check_build(fake, gpu)
    lines = Mace().pair_lines_for(fake, ["O", "H"], lambda r: "m.model", "libtorch")
    assert lines == ["pair_style      mace no_domain_decomposition", "pair_coeff      * * m.model-lammps.pt O H"]
    assert Mace().pair_lines_for(fake, ["O", "H"], lambda r: "m.model", "mliap")[0] == (
        "pair_style      mliap unified m.model-mliap_lammps.pt 0")


def test_the_gpu_memory_estimate_follows_the_measurements():
    """Measured on the RTX 4050 with MACE-MP-0b3 (water, 192 and 768 atoms): float64 2571.5 / 10052.9 MiB, float32
    1297.1 / 5041.8 MiB. 768 waters' atoms in float64 exceed the card and are warned about."""
    from molforge.core.ff.plugins.mlip import check_system, mace_memory_mib
    from molforge.core.potentials.library import Potential
    pot = Potential("0" * 64, "mace", "m", {"file": "m.model"}, ["H", "O"], "metal", 6.0)

    def water(n_atoms):
        s = System("w")
        s.add_atoms(["O", "H", "H"] * (n_atoms // 3), np.zeros((n_atoms, 3)))
        s.cell = Cell.orthorhombic(*(3 * [(n_atoms / 0.1003) ** (1 / 3)]))     # 1 g/cm3: 0.1003 atoms per Å3
        return s
    assert mace_memory_mib(water(192), pot, "float64") == pytest.approx(2571.5, rel=0.02)
    assert mace_memory_mib(water(768), pot, "float64") == pytest.approx(10052.9, rel=0.02)
    assert mace_memory_mib(water(768), pot, "float32") == pytest.approx(5041.8, rel=0.02)
    assert not [m for sev, m in check_system(water(192), pot) if sev == "warning"]
    assert any("float32 needs about" in m for sev, m in check_system(water(768), pot) if sev == "warning")


# --------------------------------------------------------------------------------------------- references
def _single_point(s, pot, wd: Path) -> float:
    from molforge.core.ff.plugins.mlip import local_build, write_lammps
    f = write_lammps(s, pot, wd, build=local_build())
    (wd / "in.sp").write_text("\n".join([*f["header"], "thermo_style custom step pe",
                                         "thermo_modify format float %.10f", "run 0"]) + "\n", encoding="utf-8")
    tools.run([tools.lammps().require(), "-in", "in.sp", "-log", "log.sp", "-screen", "none"], cwd=wd, timeout=600)
    log = (wd / "log.sp").read_text(encoding="utf-8", errors="replace")
    return float(re.search(r"Step\s+PotEng\s*\n\s*0\s+(\S+)", log).group(1))


@pytest.mark.lammps
def test_the_lammps_kinds_reproduce_their_references(lib, tmp_path):
    from molforge.core.io.lammps_data import read_data
    root = _lammps_root()
    P, E = root / "Potentials", root / "Examples"
    if not (P / "Ta06A.snap").is_file():
        pytest.skip("this LAMMPS install has no Potentials/Examples folders")

    def meam_data():
        s = read_data(E / "meam" / "data.meam")         # no masses: types 1, 2 are Si, C (the example's pair_coeff)
        s.atoms["element"] = np.where(np.asarray(s.atoms["type"]) == 0, 14, 6).astype(s.atoms["element"].dtype)
        return s
    cases = [  # kind, files, options, structure, reference energy, tolerance (the reference's printed digits)
        ("snap", [P / "Ta06A.snapcoeff", P / "Ta06A.snapparam", P / "Ta06A.snap"], None,
         lambda: crystal("Ta", "bcc", 3.316, 4), -11.85157 * 128, 1e-3),        # examples/snap log.15Jun20 Ta06A
        ("meam", [P / "library.meam", P / "SiC.meam"], {"entries": ["Si", "C"]}, meam_data,
         -636.38121, 1e-3),                                                    # examples/meam log.27Nov18
        ("reaxff", [E / "reaxff" / "ffield.reax", E / "reaxff" / "control.reax_c.rdx"], None,
         lambda: read_data(E / "reaxff" / "data.rdx"), -1884.3081, 1e-3),       # examples/reaxff log.21Jul21 rdx
        ("tersoff", [P / "Si.tersoff"], None, lambda: crystal("Si", "diamond", 5.432, 3),
         -4.63 * 216, 0.005 * 216),                                            # Tersoff 1988: E_c 4.63 eV
        ("eam/alloy", [P / "Cu_mishin1.eam.alloy"], None, lambda: crystal("Cu", "fcc", 3.615, 4),
         -3.54 * 256, 0.005 * 256),                                            # Mishin 2001: E_c 3.54 eV
    ]
    for kind, files, opts, build, ref, tol in cases:
        pot = lib.add(files, kind, options=opts)
        s = build()
        assert not [m for sev, m in plugins.get("potential").assign(s, pot) if sev == "error"]
        e = _single_point(s, pot, tmp_path / kind.replace("/", "_"))
        assert e == pytest.approx(ref, abs=tol), (kind, e, ref)
    snap = lib.add(cases[0][1], "snap")
    assert snap.extra["zbl"] == [4.0, 4.8]                         # the definition's ZBL core repulsion, kept
    with pytest.raises(lib.PotentialError, match="particular entries"):
        lib.add([P / "library.meam", P / "SiC.meam"], "meam")
    from molforge.core.ff.plugins.mlip import check_build, local_build
    pace = lib.add(P / "Cu-PBE-core-rep.ace")
    assert pace.elements == ["Cu"] and pace.units == "metal"
    if "ML-PACE" not in local_build().packages:                    # this machine's build: refused, naming the package
        assert any("ML-PACE" in m for _, m in check_build(pace, local_build()))


@pytest.mark.lammps
@pytest.mark.mace
def test_eam_in_ase_matches_lammps(lib, tmp_path):
    from molforge.core.potentials.ase_run import run
    P = _lammps_root() / "Potentials"
    pot = lib.add(P / "Cu_mishin1.eam.alloy")
    s = crystal("Cu", "fcc", 3.615, 3)
    plugins.get("potential").assign(s, pot)
    e_lmp = _single_point(s, pot, tmp_path / "lmp")
    r = run(s, pot, "single", device="cpu", workdir=tmp_path / "ase")
    assert r.energy_eV == pytest.approx(e_lmp, abs=1e-6) and r.record["potential"]["sha256"] == pot.sha256


@pytest.mark.mace
def test_mace_mp_relaxes_silicon_locally(lib, tmp_path):
    from molforge.core.potentials.ase_run import run
    f = tools.tools_dir() / "_downloads" / "mace" / "mace-mp-0b3-medium.model"
    if not f.is_file():
        pytest.skip("MACE-MP-0b3 not downloaded (potentials.download('mace-mp-0b3-medium'))")
    pot = lib.from_file("mace-mp-0b3-medium", f)
    assert pot.kind == "mace" and pot.cutoff == 6.0 and len(pot.elements) == 89 and pot.licence == "MIT"
    s = crystal("Si", "diamond", 5.43, 1)
    plugins.get("potential").assign(s, pot)
    r = run(s, pot, "relax", params={"cell": True, "fmax": 1e-3, "steps": 300}, workdir=tmp_path / "relax")
    a = float(np.mean(np.diag(r.final.cell.matrix)))
    assert r.rows[-1]["converged"] and a == pytest.approx(5.471, abs=0.005)      # PBE-trained: about 5.47 Å
    assert r.energy_eV / 8 == pytest.approx(-5.384, abs=0.01)
    md = run(s, pot, "md", params={"steps": 20, "every": 10, "T": 300}, workdir=tmp_path / "md")
    assert [r["step"] for r in md.rows] == [0, 10, 20] and md.record["dtype"] == "float32" and (md.folder / "trajectory.extxyz").is_file()


@pytest.mark.lammps
def test_a_potential_box_runs_the_standard_protocol_in_metal_units(lib, tmp_path):
    """Stage parameters stay in fs, atm and kcal/mol/A; a metal-units box converts in the LAMMPS line, and the script
    reads back unchanged. Mishin's Cu at 300 K and 1 atm in NPT: about 8.8 g/cm3 (a = 3.63 A)."""
    from molforge.core.ff.plugins.mlip import local_build, write_lammps
    from molforge.core.protocol.script import Protocol
    from molforge.core.workflow import default_protocol, protocol_ctx
    pot = lib.add(_lammps_root() / "Potentials" / "Cu_mishin1.eam.alloy")
    s = crystal("Cu", "fcc", 3.615, 4)
    plugins.get("potential").assign(s, pot)
    ctx = protocol_ctx(s)
    assert (ctx["units"], ctx["atom_style"], ctx["barostat"]) == ("metal", "atomic", "iso")
    write_lammps(s, pot, tmp_path, data_name="data.cu", include_name="cu.potential.in", build=local_build())
    text = default_protocol(s, "data.cu", "cu.potential.in", T=300.0, nvt_steps=500, npt_steps=3000,
                            dump_every=500, thermo_every=500).to_script()
    assert "timestep        $(v_s2_timestep*0.001)" in text and "$(v_s3_P_start*1.01325)" in text
    assert "$(v_s1_ftol*0.0433641)" in text and "pair_modify" not in text and "kspace" not in text
    assert " id type element x y z" in text                                       # atomic: no mol, no q
    assert Protocol.from_script(text, ctx).to_script() == text
    (tmp_path / "in.protocol").write_text(text, encoding="utf-8")
    tools.run([tools.lammps().require(), "-in", "in.protocol", "-log", "log.lammps", "-screen", "none"],
              cwd=tmp_path, timeout=1200)
    log = (tmp_path / "log.lammps").read_text(encoding="utf-8", errors="replace")
    assert "ERROR" not in log
    rho = [float(ln.split()[7]) for ln in log.splitlines() if re.match(r"\s+\d+\s+\d+\s+[\d.]+\s", ln)]
    assert 8.6 < rho[-1] < 9.0


def test_property_stages_refuse_other_units():
    from molforge.core.protocol.property_stages import STAGE_TYPES
    st = next(c for k, c in STAGE_TYPES.items() if k == "heat_equilibrate")()
    with pytest.raises(ValueError, match="units real"):
        st.body({"units": "metal"})
    st.body({"units": "real"})


# ------------------------------------------------------------------- POD, UF3, RANN, HDNNP, ML-IAP, table, SW, Vashishta
def _examples() -> tuple[Path, Path]:
    root = _lammps_root()
    if not (root / "Potentials" / "Nb.uf3").is_file():
        pytest.skip("this LAMMPS install has no Potentials/Examples folders")
    return root / "Potentials", root / "Examples"


def test_each_new_format_is_read_and_its_gaps_refused(lib, tmp_path):
    """What each format declares, and what the import must state where the format does not: n2p2's units, an
    ML-IAP model without its definition, a table section not named by an element pair."""
    P, E = _examples()
    hd = sorted((E / "PACKAGES" / "hdnnp" / "hdnnp-data").iterdir())
    assert lib.guess_kind(hd).name == "hdnnp"
    with pytest.raises(lib.PotentialError, match="do not record their units"):
        lib.add(hd)
    h = lib.add(hd, options={"length_unit": "bohr", "energy_unit": "hartree"})
    assert h.elements == ["H", "O"] and h.cutoff == pytest.approx(12.0 / 1.8897261328) and h.extra["maxew"] == 0
    with pytest.raises(lib.PotentialError, match="missing weights.008.data"):
        lib.add([p for p in hd if p.name != "weights.008.data"], options={"length_unit": "bohr", "energy_unit": "eV"})
    pod = lib.add([P / "Ta_param.pod", P / "Ta_coeff.pod"])
    assert (pod.kind, pod.name, pod.elements, pod.cutoff) == ("pod", "Ta", ["Ta"], 5.0)
    env = tmp_path / "X_param.pod"
    env.write_text((P / "Ta_param.pod").read_text().replace("number_of_environment_clusters 1",
                                                            "number_of_environment_clusters 3"))
    with pytest.raises(lib.PotentialError, match="environment-adaptive"):
        lib.add([env, P / "Ta_coeff.pod"])
    uf3 = lib.add(P / "Nb.uf3")
    assert uf3.extra["body"] == 3 and uf3.extra["pairs"] == ["Nb-Nb"] and uf3.cutoff == 8.0 and uf3.units == "metal"
    m = lib.add([P / "Ta06A.mliap", P / "Ta06A.mliap.model", P / "Ta06A.mliap.descriptor"])
    assert (m.kind, m.extra["model"], m.extra["descriptor"], m.extra["zbl"]) == ("mliap", "linear", "sna", [4.0, 4.8])
    with pytest.raises(lib.PotentialError, match="name its model"):
        lib.add([P / "Ta06A.mliap.model", P / "Ta06A.mliap.descriptor"])
    bare = lib.add([P / "Ta06A.mliap.model", P / "Ta06A.mliap.descriptor"], options={"model": "linear"})
    assert "zbl" not in bare.extra                        # without the definition: no core repulsion, as LAMMPS would
    so3 = lib.add([P / "Si.nn.mliap.model", P / "Si.nn.mliap.descriptor"])
    assert (so3.extra["model"], so3.extra["descriptor"]) == ("nn", "so3")
    with pytest.raises(lib.PotentialError, match="PYTHON package"):
        lib.add([E / "mliap" / "Ta06A.mliap.pytorch.model.pt", P / "Ta06A.mliap.descriptor"], "mliap")
    wh = lib.add(P / "W_He_JW2013.table")
    assert wh.extra["pairs"] == {"He-W": "WHe"} and "read as the He-W pair" in wh.notes[0]
    assert wh.elements == ["He", "W"]
    odd = tmp_path / "odd.table"
    odd.write_text("LJ\nN 2 R 1.0 2.0\n\n1 1.0 0.5 1.0\n2 2.0 0.0 0.0\n")
    with pytest.raises(lib.PotentialError, match="not named by an element pair"):
        lib.add(odd)
    t = lib.add(odd, options={"pairs": {"Ar-Ar": "LJ"}}, units="metal")
    assert t.extra == {"pairs": {"Ar-Ar": "LJ"}, "n": 2} and t.cutoff == 2.0
    from molforge.core.potentials.kinds import KINDS
    with pytest.raises(lib.PotentialError, match="no table for He-He"):          # W-He alone has no He-He or W-W
        KINDS["table"].pair_lines(wh, ["W", "He"], lambda r: wh.files[r])
    sw = lib.add(P / "Si.sw")
    assert sw.cutoff == pytest.approx(2.0951 * 1.80) and lib.add(P / "SiO.1990.vashishta").elements == ["O", "Si"]


def test_where_each_new_kind_runs(lib):
    """This PC's build has every new package; the cluster's (its saved profile's packages, written out here) has
    all but ML-HDNNP, so an HDNNP bundle is refused there, naming the package. RANN carries the measured warning."""
    from molforge.core.ff.plugins.mlip import check_build, check_system, local_build
    from molforge.core.remote.profile import LammpsInstall
    P, E = _examples()
    hd = lib.add(sorted((E / "PACKAGES" / "hdnnp" / "hdnnp-data").iterdir()),
                 options={"length_unit": "bohr", "energy_unit": "hartree"})
    pots = [hd, lib.add([P / "Ta_param.pod", P / "Ta_coeff.pod"]), lib.add(P / "Nb.uf3"), lib.add(P / "Ti.rann"),
            lib.add([P / "Cu.nn.mliap.model", P / "Cu.snap.mliap.descriptor"]), lib.add(P / "Si.sw"),
            lib.add(P / "InP.vashishta"), lib.add(P / "He_He_JW2013.table")]
    for p in pots:
        assert not [m for s, m in check_build(p, local_build()) if s == "error"], p.kind
    cluster = LammpsInstall(packages=["MANYBODY", "ML-IAP", "ML-PACE", "ML-POD", "ML-RANN", "ML-SNAP", "ML-UF3"],
                            styles={"pair": ["pod", "uf3", "rann", "table", "sw", "mliap", "snap", "vashishta"]})
    assert any("ML-HDNNP" in m for _, m in check_build(hd, cluster, "the cluster's LAMMPS"))
    assert all(not check_build(p, cluster) for p in pots[1:])
    s = crystal("Ti", "fcc", 4.1, 2)
    assert any("pair rann" in m for sev, m in check_system(s, pots[3]) if sev == "warning")


def _built(cmds: list[str], elements: list[str], wd: Path) -> System:
    """An example's structure as LAMMPS builds it (its own lattice commands, then write_data), elements by type."""
    from molforge.core.io.lammps_data import read_data
    from molforge.core.model.elements import Z_OF
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "in.build").write_text("\n".join(["units metal", "boundary p p p", *cmds, "mass * 1.0",
                                            "write_data data.built"]) + "\n", encoding="utf-8")
    tools.run([tools.lammps().require(), "-in", "in.build", "-log", "log.build", "-screen", "none"], cwd=wd,
              timeout=120)
    s = read_data(wd / "data.built")
    s.atoms["element"] = np.array([Z_OF[elements[k]] for k in np.asarray(s.atoms["type"])]).astype(
        s.atoms["element"].dtype)
    return s


@pytest.mark.lammps
def test_the_new_kinds_reproduce_lammps_example_logs(lib, tmp_path):
    """Each kind against the log LAMMPS ships with its example (29 Aug 2024 install), on the example's own structure:
    POD Ta and InP, UF3 Nb, HDNNP water (360 molecules), ML-IAP linear + ZBL (Ta06A), nn + ZBL (Ta06A), nn (Cu),
    nn on so3 (Si), explicit multi-element linear + ZBL (InP), quadratic + ZBL (W), Vashishta InP and SiO2. The
    tolerance is the log's printed digits. Stillinger-Weber Si: -4.3366 eV/atom at a = 5.431 Å (2 epsilon, the
    1985 paper's cohesive energy)."""
    from molforge.core.io.lammps_data import read_data
    P, E = _examples()
    X = E / "PACKAGES"
    inp = "create_atoms 1 box basis 5 2 basis 6 2 basis 7 2 basis 8 2"

    def lat(kind, a, n, nt=1, atoms="create_atoms 1 box"):
        return [f"lattice {kind} {a}", f"region box block 0 {n} 0 {n} 0 {n}", f"create_box {nt} box", atoms]
    s3 = (0.09 / 20 + 1) ** (1 / 3)                      # the Vashishta InP example's first change_box
    quartz = str(E / "vashishta" / "data.quartz").replace("\\", "/")
    cases = [  # name, files, options, structure (commands, elements by type), reference, per atom, tolerance
        ("pod_Ta", [X / "pod/Ta/Ta_param.pod", X / "pod/Ta/Ta_coeff.pod"], None,
         (lat("bcc", 3.316, 4), ["Ta"]), -11.842971, True, 1e-6),
        ("pod_InP", [X / "pod/InP/InP_param.pod", X / "pod/InP/InP_coefficients.pod"], None,
         (lat("diamond", 5.83, 4, 2, inp), ["In", "P"]), -4.8392777, True, 1e-7),
        ("uf3_Nb", [P / "Nb.uf3"], None, (lat("bcc", 3.3005, 4), ["Nb"]), -4.4256832, True, 1e-7),
        ("hdnnp_H2O", sorted((X / "hdnnp" / "hdnnp-data").iterdir()), {"length_unit": "bohr", "energy_unit": "hartree"},
         None, -750069.48, False, 0.005),
        ("mliap_Ta06A", [P / "Ta06A.mliap", P / "Ta06A.mliap.model", P / "Ta06A.mliap.descriptor"], None,
         (lat("bcc", 3.316, 4), ["Ta"]), -11.85157, True, 1e-5),
        ("mliap_nn_Ta06A", [P / "Ta06A.nn.mliap", P / "Ta06A.nn.mliap.model", P / "Ta06A.mliap.descriptor"], None,
         (lat("bcc", 3.316, 4), ["Ta"]), -11.85157, True, 1e-5),
        ("mliap_nn_Cu", [P / "Cu.nn.mliap.model", P / "Cu.snap.mliap.descriptor"], None,
         (lat("fcc", 3.621262, 4), ["Cu"]), -4.0935581, True, 1e-7),
        ("mliap_so3_Si", [P / "Si.nn.mliap.model", P / "Si.nn.mliap.descriptor"], None,
         (lat("diamond", 5.43, 2), ["Si"]), -3.8376374, True, 1e-7),
        ("mliap_chem_InP", [P / "InP_JCPA2020.mliap", P / "InP_JCPA2020.mliap.model",
                            P / "InP_JCPA2020.mliap.descriptor"], None,
         (lat("diamond", 5.83, 4, 2, inp), ["In", "P"]), -3.4805794, True, 1e-7),
        ("mliap_quadratic_W", [P / "W.quadratic.mliap", P / "W.quadratic.mliap.model",
                               P / "W.quadratic.mliap.descriptor"], None,
         (lat("bcc", 3.1803, 4) + ["displace_atoms all random 0.01 0.01 0.01 12345"], ["W"]), -1.1602728, True, 1e-7),
        ("vashishta_InP", [P / "InP.vashishta"], None,
         ([f"lattice diamond {20.0 ** (1 / 3) * 2}", "region box prism 0 1 0 1 0 1 0 0 0", "create_box 2 box",
           inp, f"change_box all x scale {s3} y scale {s3} z scale {s3} remap"], ["In", "P"]), -24.633958, False, 1e-6),
        ("vashishta_SiO2", [P / "SiO.1990.vashishta"], None,
         (["atom_style atomic", f'read_data "{quartz}"', "replicate 4 4 4",
           "displace_atoms all move 0.05 0.9 0.4 units box"], ["Si", "O"]), -5280.875, False, 1e-3),
        ("sw_Si", [P / "Si.sw"], None, (lat("diamond", 5.431, 3), ["Si"]), -4.3366, True, 1e-6),
    ]
    for name, files, opts, structure, ref, per_atom, tol in cases:
        pot = lib.add(files, options=opts)
        s = _built(*structure, tmp_path / name) if structure else read_data(X / "hdnnp" / "data.H2O-360mol")
        assert not [m for sev, m in plugins.get("potential").assign(s, pot) if sev == "error"], name
        e = _single_point(s, pot, tmp_path / f"{name}_sp")
        e = e / s.n_atoms if per_atom else e
        assert e == pytest.approx(ref, abs=tol), (name, e, ref)


@pytest.mark.lammps
def test_a_table_and_rann_against_their_own_definitions(lib, tmp_path):
    """No example log covers a pure tabulated pair or a sound RANN potential (the RANN example's TiZr_2.rann moves
    by 0.6 eV when its atoms move 1e-6 Å). A Lennard-Jones table (20000 rows) reproduces the analytic sum; Ti.rann
    on hcp Ti gives the same energy through MolForge as LAMMPS's own pair lines on the same data file."""
    import shutil

    from molforge.core.model.system import Cell
    eps, sig, rc = 0.0104, 3.40, 10.0
    r = np.linspace(0.5, rc, 20000)
    u = 4 * eps * ((sig / r) ** 12 - (sig / r) ** 6)
    f = 4 * eps * (12 * sig ** 12 / r ** 13 - 6 * sig ** 6 / r ** 7)
    tab = tmp_path / "ArAr.table"
    rows = "\n".join(f"{i + 1} {a:.10f} {b:.12e} {c:.12e}" for i, (a, b, c) in enumerate(zip(r, u, f)))
    tab.write_text("# DATE: 2026-11-24 UNITS: metal CONTRIBUTOR: MolForge test CITATION: none\n\nArAr\n"
                   f"N {len(r)} R 0.5 {rc}\n\n{rows}\n", encoding="utf-8")
    pot = lib.add(tab)
    L, rng, pos = 22.0, np.random.default_rng(3), []
    for p in rng.uniform(0, L, (60, 3)):
        if all(np.linalg.norm((p - q + L / 2) % L - L / 2) > 3.0 for q in pos):
            pos.append(p)
    pos = np.round(np.array(pos), 6)                       # as the data file holds them
    s = System("argon")
    s.add_atoms(["Ar"] * len(pos), pos)
    s.cell = Cell.orthorhombic(L, L, L)
    plugins.get("potential").assign(s, pot)
    d = pos[:, None, :] - pos[None, :, :]
    d -= L * np.round(d / L)                               # L > 2 rc: the minimum image is the only one in range
    rr = np.linalg.norm(d, axis=-1)[np.triu_indices(len(pos), 1)]
    rr = rr[rr < rc]
    exact = float(np.sum(4 * eps * ((sig / rr) ** 12 - (sig / rr) ** 6)))
    assert _single_point(s, pot, tmp_path / "table") == pytest.approx(exact, abs=1e-5)
    P, _ = _examples()
    ti = lib.add(P / "Ti.rann")
    s = _built(["lattice hcp 2.936", "region box block 0 4 0 4 0 4", "create_box 1 box", "create_atoms 1 box"],
               ["Ti"], tmp_path / "ti")
    plugins.get("potential").assign(s, ti)
    sp = tmp_path / "ti_sp"
    e = _single_point(s, ti, sp)
    wd = tmp_path / "ti_direct"
    wd.mkdir()
    shutil.copy2(ti.path("file"), wd / "Ti.rann")
    shutil.copy2(sp / "data.system", wd / "data.system")
    (wd / "in.d").write_text("\n".join(["units metal", "read_data data.system", "pair_style rann",
                                        "pair_coeff * * Ti.rann Ti", "neighbor 2.0 bin", "thermo_style custom step pe",
                                        "thermo_modify format float %.10f", "run 0"]) + "\n", encoding="utf-8")
    tools.run([tools.lammps().require(), "-in", "in.d", "-log", "log.d", "-screen", "none"], cwd=wd, timeout=120)
    direct = float(re.search(r"Step\s+PotEng\s*\n\s*0\s+(\S+)", (wd / "log.d").read_text()).group(1))
    assert e == pytest.approx(direct, abs=1e-8) and e / s.n_atoms == pytest.approx(-4.93, abs=0.01)
