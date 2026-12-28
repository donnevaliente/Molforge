# ADR-0013: Crosslinking strategy (direction now, details in Phase 3)

**Status:** Accepted 2026-11-15

**Context.**
- Epoxy–amine networks and vitrimers (disulfide and imine exchange, transesterification) are central to the definition of done.
- The local LAMMPS has the **REACTION** package (`fix bond/react`).

**Decision.** Support both established approaches, driven by **one GUI reaction definition**: the reactive atom pair, the cutoff, the target conversion, the product bond, and the type and charge updates.

| Approach | Used for | How it works |
|---|---|---|
| **A. Scripted iterative crosslinking** (the common approach in the polymer-MD literature) | Building the network to a target conversion | Short MD, then find candidate pairs within the cutoff (`cKDTree`), form bonds in the `System`, retype and recharge from the reaction template, relax, and repeat. It runs as a readable `crosslink_*.py` driver around LAMMPS (local or HPC) |
| **B. `fix bond/react`** | Reactions *during* MD, especially **vitrimer bond exchange** in stress-relaxation runs | MolForge generates the pre- and post-reaction molecule templates and the map file from the same reaction definition, and validates them with `-skiprun` |

- Every reaction definition carries a citation for the chemistry. Specific literature protocols are added as templates in Phase 3 with their references.

**⚑ To confirm in Phase 3:** the default approach for network building (proposed: A), and which vitrimer chemistries to ship first.

**Amendment 1 (2026-11-17).** Both approaches are built (Phase 3a). ADR-0019 proposes `fix bond/react`
as the default for building networks, instead of the scripted loop proposed above, because cluster
work is now a user-run job bundle and only bond/react runs as one job; the measured comparison
showed no difference in the networks' density or bookkeeping. Waiting for the user's confirmation.
