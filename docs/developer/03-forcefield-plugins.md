# 3. Force-field plugins

A force field is a plugin in the `molforge.forcefields` group that derives from `ForceFieldPlugin` (ADR-0022).
GAFF/GAFF2, OPLS-AA, PCFF, COMPASS (published subset), PCFF-IFF, AMBER-IFF and TIP3P are built the same way, so the
built-in plugins in `core/ff/plugins/` are the best examples.

## What a plugin declares

| Member | What it gives |
|---|---|
| `id`, `name`, `version`, `family` | for example `gaff2`, "GAFF2", "2.2.30", `amber`; families: `amber`, `opls`, `class2`, `charmm`, `iff`, `mlip` |
| `citation`, `licence` | the literature to cite; the licence as read, or "not stated" |
| `sources()` | each data file as a `Source`: bundled, or downloaded on request with its URL, sha256 and licence |
| `conventions()` | a `Conventions` record: units, atom style, the bonded styles, the pair style with its cutoff, the mixing rule, `special_bonds` with the 1–4 weights it means, the k-space style, the tail policy |
| `requires()` | external tools and the LAMMPS styles a run needs; the default derives the styles from `conventions()`. Checked against the local LAMMPS and the cluster profile before a run |
| `charge_methods()` | the charge models valid for this force field; the window offers only these |
| `charges_in_typing` | optional, `False` by default. `True` when the charges come out of the typing itself (LigParGen's CM1A): `type()` is then also given `charge_method=` |
| `type(system, **options)` | atom types and every parameter, each with its provenance and tier (below) |
| `install(dest, accept)` | for download-on-request data: fetches it after the user has seen and accepted its terms |
| `combines_with` | the documented combinations with other force fields (below) |

## Typing: every parameter has a tier

`type()` returns a typing result in which every bonded and non-bonded parameter carries where it came from (file,
line, sha256, citation) and one of MolForge's tiers:

| Tier | Meaning | Default |
|---|---|---|
| direct | the force field's own parameter for these types | used |
| equivalent | a parameter for equivalent types (penalty 0) | used, labelled |
| analog | a parameter for similar types (penalty > 0) | refused unless the user opts in; labelled in every result |
| refit recommended | penalty above 50 | refused; the Fit Term feature fits it to QM |

A source without penalties maps a missing parameter to an error: **nothing is invented to fill a gap**. Charges are a
separate, named step from `charge_methods()`; a method the force field was not parametrised with (RESP for OPLS-AA,
for example) is only an explicit, labelled option.

## Conventions are the force field's, not the user's

The box's input header and parameter file take the styles, the mixing rule and the 1–4 weights from the plugin of the
molecules in the box. The window does not override them; a user who edits the written files sees a warning naming the
line. The per-box non-bonded choice (cutoff with tail correction, `pppm/disp`, a switched LJ) is MolForge's own and
is applied on top (`ff/nonbonded.py`); a plugin can refuse a choice that has no form in its functional (class II has
no `pppm/disp`).

## Combinations: the mixing guard

Every molecule records the plugin id and version that typed it. A box whose molecules come from different plugins
is **refused** unless the pair is a documented `Combination`:

```python
Combination(a="gaff2", b="tip3p", citation="...", cross="arithmetic (Lorentz–Berthelot)", conditions="...")
```

Each combination names the citation that defines it, how the cross terms are computed and its conditions; `verify`
can check the conditions on the molecules. The user cannot opt in to an undefined combination, because no label makes
it meaningful.

## Data the plugin does not own

MolForge is BSD-3 (ADR-0016). Data whose terms are not stated, or restrict redistribution, are downloaded on request,
never shipped: `sources()` lists them with their URL and licence as read, `install()` fetches them after the user
accepts, and the provenance of every run records them. GPL programs a plugin needs run as separate processes.

## Before a plugin is accepted

- Its conventions are checked against the force field's own reference LAMMPS inputs (for example msi2lmp output for
  class II, foyer or LigParGen output for OPLS-AA): energies of reference molecules agree term by term.
- Its typing is tested on molecules with known types, including the refusals.
- A liquid from the benchmark set runs and its density is reported against the measured value (manual Chapter 13).
