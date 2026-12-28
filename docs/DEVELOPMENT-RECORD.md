# The development record

MolForge was built in phases between 2026-11 and 2026-12. Each phase has a report (`docs/phase*.md`, with its data
files and screenshots), and the work was tracked in a running log (`docs/STATE.md`) and in costed plans (for example
`docs/si_b_plan.md`). Those working documents are kept outside the public repository.

Comments, design records (`docs/adr/`), the changelog and the fitted-parameter files cite them, for example
"docs/phase3b.md §9" as the place a check was first run. What the public needs from them is here:

- **The methods and decisions:** the design records in [docs/adr/](adr/0000-index.md).
- **The validation:** the worked examples in manual chapter 13 and the benchmark in [docs/benchmark.md](benchmark.md).
- **Fitted parameters:** each file in `src/molforge/core/ff/fits/` carries its QM level, data and fit statistics.

Ask the maintainer for a phase report if a citation matters to your work.
