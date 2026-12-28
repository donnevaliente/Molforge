# ADR-0016: MolForge licence and dependency-licence hygiene ⚑ (irreversible once shared)

**Status:** Accepted 2026-11-15 (amended per user decisions, see *Amendment* below)

*This is engineering analysis, not legal advice.*

**Dependency licences that matter**

| Dependency | Licence | How MolForge uses it |
|---|---|---|
| LAMMPS | GPL-2.0-only | Run as a **separate program** (subprocess) or loaded in a **child worker process** |
| Open Babel | GPL-2.0-only | Python bindings for typing, force fields and format I/O |
| PySide6 / Qt | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only (from the installed metadata) | The GUI |
| RDKit (BSD-3), VTK (BSD), moltemplate (MIT), pywinpty (MIT), asyncssh (EPL-2.0 OR GPL-2.0-or-later), ASE, NumPy, SciPy, networkx | Permissive or compatible | Libraries |
| MDAnalysis | **LGPL-3.0-or-later** (from the installed 2.11 metadata) | Library |
| ORCA | Proprietary EULA | Detected only, never bundled |
| xterm.js | MIT | Embedded terminal |

**The issue.** GPL-2.0-*only* code (Open Babel) and (L)GPL-3.0 code (MDAnalysis, and Qt under its LGPL option) are widely considered **incompatible when combined into one distributed program**. Choosing Qt's GPL-2.0 option does not help, because MDAnalysis is LGPL-3.0+ and has no GPL-2.0 option.

**Decision.**
1. **Open Babel runs only in an isolated worker process** (`molforge.core.workers.ob_worker`, which talks over a pipe). It is **never imported into the GUI process**. This also gives crash isolation, and mirrors how LAMMPS is used (ADR-0007).
2. **MolForge's own code licence**, which needs your choice:
   - **BSD-3-Clause:** permissive, matches Avogadro and RDKit, and maximises reuse. *(recommended)*
   - **GPL-3.0-or-later:** copyleft.
   - **Proprietary / private:** keep all rights.
3. Each dependency's licence text ships in `LICENSES/` within installers, and an SBOM is generated in CI.

**Consequences.** Nothing here matters for **private use on your own PC**. It matters once installers or source are shared (lab members, GitHub, a paper's SI).

**⚑ Sign-off:** choose the licence (recommended **BSD-3-Clause**) and approve Open Babel process isolation.

## Amendment (2026-11-15, user decisions)
- **MolForge is free and open source under BSD-3-Clause.**
- **Open Babel stays in a separate worker process** to avoid the GPL-2.0-only vs (L)GPL-3.0 conflict.
- AmberTools programs (antechamber, parmchk2) are GPL-family tools run as **external programs**, never linked.
- The `ovito` module is MIT (see ADR-0011), so it is fine in-process.
- `LICENSE` (BSD-3-Clause) is added at the repository root in Phase 1.
