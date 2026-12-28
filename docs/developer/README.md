# MolForge developer guide

For people who extend MolForge: plugin authors, and contributors to MolForge itself. It assumes Python and
molecular dynamics; the user manual (`docs/manual/`) covers using MolForge, and chapter 12 there is the short
introduction to the console and to writing a plugin.

| Chapter | For |
|---|---|
| [1. Architecture](01-architecture.md) | everyone: the layers, the project folder, how a job travels, where the code lives |
| [2. Plugins](02-plugins.md) | plugin authors: discovery and approval, each kind's contract, versions, testing, packaging |
| [3. Force-field plugins](03-forcefield-plugins.md) | the `ForceFieldPlugin` contract of ADR-0022: typing, provenance tiers, combinations |
| [4. Property modules](04-property-modules.md) | contributors: a property's protocol, analysis, feasibility check and report (ADR-0028) |
| [5. Contributing](05-contributing.md) | contributors: the rules, the ADR process, tests, style, commits |
| [6. The console and scripts](06-console-and-scripts.md) | developers: how the console is built, adding to `mf`, scripts on `molforge.core` without the window, and what is (not) promised |
| [API reference](../api/index.md) | every name in `molforge.api`, generated from its docstrings: `pip install -e .[docs]`, then `python -m sphinx -W -n -b html docs/api docs/api/_build` |

**Status:** the plugin API is `v1 (provisional)` during 0.x (ADR-0027): it may still change, and every change is
named in the CHANGELOG. From 1.0.0 its promised members keep working until 2.0 and are deprecated before they go
(ADR-0036; chapter 2, *Versions*).

**The working example** for every plugin kind is `examples/molforge-example-plugin/`. It is the package the tests
install and load (`tests/test_plugin_api.py`), and the script of chapter 6 is
`examples/scripts/ethanol_headless.py`. `tests/test_developer_guide.py` checks that the guide's code is the
example's code, so the code in this guide is code that runs.
