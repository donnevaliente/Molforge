"""Clean-environment build test of the mace-mliap kit (ADR-0024 Amendment 1; user decision 2026-11-25).

Writes, into OUTDIR, the conda-toolchain kit for a machine without modules (a fresh Linux or WSL), and
``run_clean_build.sh``. That script installs a brand-new Miniforge beside the kit, then runs the kit's own steps:
``build.sh fetch``, ``build.sh compile``, and the environment probe. Nothing from an existing conda is used.

    python scripts/clean_build_test.py OUTDIR [--cuda-arch sm_89] [--root /var/tmp/molforge-clean] [--jobs 8]

Then, in WSL or on the Linux machine:

    bash OUTDIR/run_clean_build.sh        (OUTDIR as that machine sees it, e.g. /mnt/c/...)

and bring back OUTDIR/kit/build.log and OUTDIR/kit/probe.txt. ``molforge`` reads the probe with
``envprobe.parse_probe``. The kit is written from a throwaway profile: no cluster profile is changed and no
allocation is charged.
"""
from __future__ import annotations

import argparse
import shlex
from pathlib import Path

from molforge.core.home import isolate
from molforge.core.remote import buildenv
from molforge.core.remote.envprobe import probe_script
from molforge.core.remote.profile import ClusterProfile

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

MINIFORGE = "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--cuda-arch", default="sm_89", choices=sorted(buildenv.KOKKOS_ARCH))
    ap.add_argument("--root", default="/var/tmp/molforge-clean",
                    help="where the test puts Miniforge, the environment, the source and the build (Linux path)")
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    root = a.root.rstrip("/")
    prof = ClusterProfile(alias="clean-test", host="localhost", user="test", home="/nonexistent-home",
                          workdir=root, scheduler="slurm")
    conda_setup = f"export PATH={shlex.quote(root + '/miniforge/bin')}:$PATH"
    spec = buildenv.resolve(buildenv.BuildSpec("clean-mliap", "mace-mliap", "kokkos-cuda", a.cuda_arch,
                                               toolchain="conda", conda_setup=conda_setup, jobs=a.jobs), prof)
    kit = a.outdir / "kit"
    kit.mkdir(parents=True, exist_ok=True)
    env = buildenv.planned_env(spec)
    files = {"environment.yml": buildenv.environment_yml(spec), "build.sh": buildenv.build_sh(spec, prof),
             "probe.sh": probe_script(env)}
    for n in buildenv.NOTICE_FILES:
        files[n] = (buildenv.NOTICE_DIR / n).read_text(encoding="utf-8")
    for n, text in files.items():
        (kit / n).write_text(text, encoding="utf-8", newline="\n")
    run = f"""#!/bin/bash
# MolForge clean-environment build test (scripts/clean_build_test.py). A fresh Miniforge in {root}/miniforge,
# then the kit's own fetch, compile and probe. Takes about 1 h and 15-20 GB under {root}.
set -euo pipefail
KIT="$(cd "$(dirname "$0")/kit" && pwd)"
ROOT={shlex.quote(root)}
mkdir -p "$ROOT"
exec > >(tee -a "$KIT/clean_build.log") 2>&1
trap 'echo "=== FAILED (exit $?) at line $LINENO of run_clean_build.sh"' ERR
echo "=== $(date -Iseconds) clean build test on $(hostname): $(uname -sr)"
grep -E '^(NAME|VERSION)=' /etc/os-release || true
command -v nvidia-smi >/dev/null && nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv || echo "no nvidia-smi"
if [ ! -x "$ROOT/miniforge/bin/conda" ]; then
    [ -e "$ROOT/miniforge" ] && {{ echo "$ROOT/miniforge exists without conda: remove it first"; exit 1; }}
    curl -fsSL -o "$ROOT/miniforge.sh" {MINIFORGE}
    bash "$ROOT/miniforge.sh" -b -p "$ROOT/miniforge"
fi
"$ROOT/miniforge/bin/conda" --version
for tool in git make; do command -v $tool >/dev/null || echo "note: $tool is not on the system; the environment provides it"; done
cd "$KIT"
start=$(date +%s)
bash build.sh fetch
bash build.sh compile
echo "=== build took $(( $(date +%s) - start )) s"
bash probe.sh > probe.txt 2>&1 || echo "the probe exited with $?"
echo "=== done: bring back $KIT/build.log, $KIT/clean_build.log and $KIT/probe.txt"
"""
    (a.outdir / "run_clean_build.sh").write_text(run, encoding="utf-8", newline="\n")
    print(f"kit written to {kit}; run: bash {a.outdir / 'run_clean_build.sh'} (in WSL or Linux)")


if __name__ == "__main__":
    main()
