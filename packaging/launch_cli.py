"""The installed MolForge's command line (PyInstaller entry point): molforge-cli.exe <command> ...

Worker processes started from it come back as ``molforge-cli.exe --molforge-module <module> [args]``
(``core.tools.module_cmd``), run here as ``python -m`` would.
"""
import runpy
import sys

if len(sys.argv) > 2 and sys.argv[1] == "--molforge-module":
    module = sys.argv[2]
    sys.argv = [module, *sys.argv[3:]]
    runpy.run_module(module, run_name="__main__", alter_sys=True)
    raise SystemExit(0)
from molforge.cli import main

raise SystemExit(main())
