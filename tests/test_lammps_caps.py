"""LAMMPS capabilities without its Python module (conda-forge's LAMMPS, which Tools Setup installs on Linux and macOS,
keeps the module in its own environment): ``lmp -h`` gives the same facts."""
from __future__ import annotations

import subprocess

import pytest

from molforge.core import tools
from molforge.core.engine import lammps as eng

HELP = """
Large-scale Atomic/Molecular Massively Parallel Simulator - 29 Aug 2024

Usage example: lmp -var t 300 -echo screen -in in.alloy

MPI v1.0: LAMMPS MPI STUBS for LAMMPS version 29 Aug 2024

Accelerator configuration:

GPU package API: CUDA
GPU package precision: mixed
OPENMP package API: OpenMP
OPENMP package precision: double
OpenMP standard: OpenMP 4.5

Active compile time flags:

-DLAMMPS_GZIP
-DLAMMPS_SMALLBIG

Installed packages:

CLASS2 EXTRA-PAIR FEP GPU KSPACE MC
MOLECULE OPENMP RIGID

List of individual style options included in this LAMMPS executable

* Pair styles:

born            lj/cut          lj/cut/coul/long
lj/cut/coul/long/gpu            lj/long/coul/long

* Fix styles

adapt           nvt             widom

* KSpace styles:

ewald           pppm            pppm/gpu

"""


def test_capabilities_are_read_from_the_help_text():
    q = ["pair:lj/cut/coul/long", "pair:lj/cut/coul/long/gpu", "pair:mace", "fix:bond/react", "fix:widom",
         "kspace:pppm/gpu", "kspace:pppm/disp"]
    c = eng.parse_help(HELP, q)
    assert c.version == 20240829 and c.has_exceptions and not c.has_mpi
    assert c.packages == ["CLASS2", "EXTRA-PAIR", "FEP", "GPU", "KSPACE", "MC", "MOLECULE", "OPENMP", "RIGID"]
    assert c.accelerators["GPU"] == {"api": ["cuda"], "precision": ["mixed"]} and c.gpu_api() == "cuda"
    assert c.styles == {"pair:lj/cut/coul/long": True, "pair:lj/cut/coul/long/gpu": True, "pair:mace": False,
                        "fix:bond/react": False, "fix:widom": True, "kspace:pppm/gpu": True, "kspace:pppm/disp": False}


@pytest.mark.lammps
def test_the_help_text_agrees_with_the_python_module_where_both_exist():
    exe = tools.lammps().require()
    try:
        py = eng.capabilities()
    except RuntimeError:
        pytest.skip("this LAMMPS has no Python module for this Python")
    h = subprocess.run([str(exe), "-h"], capture_output=True, text=True, timeout=120).stdout
    c = eng.parse_help(h, list(py.styles))
    assert c.version == py.version and c.has_mpi == py.has_mpi and c.packages == py.packages
    assert c.styles == py.styles
    assert {k: v.get("api") for k, v in c.accelerators.items()} == \
        {k: [a.lower() for a in v["api"]] for k, v in py.accelerators.items() if v.get("api")}   # INTEL: no API
