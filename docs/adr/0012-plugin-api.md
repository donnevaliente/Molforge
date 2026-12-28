# ADR-0012: Plugin API via entry points

**Status:** Accepted 2026-11-15; built as ADR-0027 (2026-11-27), which holds where they differ

**Decision.**
- **Plugin kinds** are discovered through `importlib.metadata` entry-point groups, plus a drop-in folder `~/.molforge/plugins/`:

  | Group | Kind |
  |---|---|
  | `molforge.builders` | builders |
  | `molforge.forcefields` | typers and parameter sources |
  | `molforge.stages` | protocol stages: generator + matcher |
  | `molforge.modifiers` | pipeline modifiers |
  | `molforge.backends` | job and scheduler backends |
  | `molforge.io` | readers and writers |

- Every plugin declares its parameters as a **JSON-Schema-style spec** (type, default, min/max, unit, help). The GUI **auto-generates the form** from it, an idea borrowed from Avogadro's script `--print-options`, so built-in and third-party plugins look the same.
- **Built-in features are written as plugins against the same API.** This dogfoods it.
- **Compatibility:** the API is a stable façade module `molforge.api` with semver. Plugins declare `molforge_api = ">=1,<2"`.
- **Failure isolation:** a plugin that raises an error is disabled and reported in the Problems panel. It never crashes the app.
