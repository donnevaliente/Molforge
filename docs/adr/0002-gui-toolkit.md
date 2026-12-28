# ADR-0002: GUI toolkit is PySide6 / Qt 6

**Status:** Accepted 2026-11-15

**Context.** The app has to run on Windows, Linux and macOS. It needs docking, VTK/OpenGL embedding, a web view for the terminal, accessibility and a permissive licence.

**Decision.**
- **PySide6 6.12** (LGPL-3.0, the official Qt for Python), with the **Fusion** style and a QSS generated from design tokens.
- A single binding (no `qtpy` indirection).
- `QtWebEngine` only for the xterm.js terminal and HTML help, lazy-loaded.

**Alternatives.**
- PyQt6: GPL or commercial licence, and the API is the same.
- Electron or Tauri web UI: the VTK and scientific Python stack would have to run out of process.
- Dear PyGui: weak native widgets and accessibility.

**Consequences.**
- LGPL compliance requires dynamic linking, which a PyInstaller one-folder bundle satisfies.
- QtWebEngine adds about 150 MB to the installer.
