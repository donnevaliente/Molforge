# Vendored xterm.js

These files come from the npm registry and are used offline. The page `terminal.html` loads nothing
from the network.

| Package | Version | npm `dist.integrity` (verified on download, 2026-11-16) |
|---|---|---|
| `@xterm/xterm` | 5.5.0 | `sha512-hqJHYaQb5OptNunnyAnkHyM8aCjZ1MEIDTQu1iIbbTD/xops91NB5yq1ZK/dC2JDbVWtF23zUtl9JE2NqwT87A==` |
| `@xterm/addon-fit` | 0.10.0 | `sha512-UFYkDm4HUahf2lnEyHvio51TNGiLK66mqP2JoATy7hRZeXaGMRDr00JiSF7m63vR5WKATF605yEggJKsw0JpMQ==` |

SHA-256 of the files copied from those packages. `tests/test_gui_terminal.py` checks these:

| File | From | SHA-256 |
|---|---|---|
| `xterm.js` | `@xterm/xterm/lib/xterm.js` | `1f991ac3b4b283ebf96e60ae23a00a52765dd3a2e46fa6fdda9f1aab032f7495` |
| `xterm.css` | `@xterm/xterm/css/xterm.css` | `ba8e6985669488981ccf40c0cefe3aba80722cb6c92de7ad628b0bd717faf2b6` |
| `addon-fit.js` | `@xterm/addon-fit/lib/addon-fit.js` | `bdaefa370b1bfc42ee88d46fe6072400902a4d4b2d45cd93438dda9b23c97089` |

**Licence.** Both packages are MIT; the notices are in `LICENSE.xterm` and `LICENSE.addon-fit`. MIT
is compatible with MolForge's BSD-3-Clause licence.

**To update:** download the new tarballs from `https://registry.npmjs.org/@xterm/<name>/-/<name>-<version>.tgz`.
Check them against the registry's `dist.integrity`, copy the three files, and update both tables.
