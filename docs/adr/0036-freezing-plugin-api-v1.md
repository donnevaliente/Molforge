# ADR-0036: Freezing plugin API v1, and the rules until 2.0

**Status:** Accepted 2026-12-07: the user took the recommended option of each question (*Answers*, at the end).
Proposed 2026-12-06. Roadmap 6.7 (`docs/roadmap.md`).

## Context

ADR-0027 made `molforge.api` the one module a plugin imports and said the API is "frozen at 1.0; from then on
everything here keeps working until 2.0". It did not say what "everything" covers, and the answer is not obvious:

- **33 names** are exported: 7 base classes a plugin derives from, about 20 types it receives or returns, 4
  functions, 4 values.
- **Most of the types are MolForge's own core classes, re-exported whole.** `System`, `Frame`, `Pipeline` and
  `Cell` are used everywhere in MolForge, not only by plugins. Counting public methods, properties, fields and the
  attributes `__init__` sets, the exported classes have **226 members**
  (`docs/api/surface_v1.json`). The example plugin, which has one plugin of every kind, uses about 60.
- If all 226 are frozen, MolForge cannot add an argument to `System.replicate_molecule` or retire
  `Pipeline.level_keys` (the analysis cache's internals) before 2.0. If too few are frozen, a plugin built on the
  guide can break in a 1.x release.

Three more gaps:
- **Versions inside 1.x.** `api_compatible("1.3")` is true on MolForge's API 1.0, because only the major number is
  compared. A plugin that needs names added in 1.3 therefore registers on 1.0 and fails later, at import or in use.
- **No deprecation path.** Nothing warns a plugin author that a name will go.
- **The console's `mf`** has no promise (developer guide, chapter 6). Console sessions are saved as scripts
  (Save Session as Script), so users will keep code that calls `mf`.

## Decision

### 1. Two tiers on every exported class (⚑ a)

- **Promised:** the members a plugin implements or calls, listed below. From 1.0.0 each keeps its name, its
  signature (new optional keyword arguments are allowed), its meaning and its units until 2.0.
- **Reachable, not promised:** every other public member. It may change in a 1.x release, named in the CHANGELOG.
  The reference marks these "not part of API v1".

| Name | Promised | Reachable, not promised |
|---|---|---|
| `Stage` | `molforge_api`, `kind`, `title`, `schema`, `body(ctx)`, `var_lines(names)`; the fields `id`, `name`, `params`, `enabled` | `header`, `footer`, `generate`, `from_block` (how a script is written and read back) |
| `Modifier` | `molforge_api`, `title`, `group`, `kind`, `cites`, the setting fields and `enabled`, `evaluate(frame, ctx)`, `compute(pipeline, index, progress, cancel)`, `settings()` | `key`, `figures` |
| `Context` | `pipeline`, `modifier_index`, `frame_index` | |
| `Pipeline` | `frame(i, upto)`, `frames(upto, cancel, every)`, `results(j, progress, cancel)`, `source`, `modifiers`, `name` | `all_results`, `cache`, `cached_results`, `disk`, `evaluations`, `key`, `level_keys`, `status` (the cache) |
| `Frame` | `particles`, `attributes`, `positions`, `cell`, `bonds`, `timestep`, `n_atoms`, `selection()`, `unwrapped()`, `set(name, values)`, `copy()` | `tables`, `nbytes` |
| `Table`, `Cancelled`, `PluginError` | all (`name`, `columns`, `units`, `meta`; the exceptions) | `Table.nbytes` |
| `StructureReader`, `StructureWriter`, `TrajectoryReader`, `StructureRecord`, `DumpFrame` | all: each is a hook or a field the file formats exchange | |
| `Backend`, `Resources` | all: each of `Backend`'s 18 members is a hook, and `Resources` is what a job asks for | |
| `ForceFieldPlugin`, `Conventions`, `Source`, `Combination` | all: ADR-0022's contract | |
| `System` | `name`, `elements`, `symbols`, `positions`, `cell`, `types`, `meta`, `n_atoms`, `n_bonds`, `masses`, `net_charge`, `total_mass_amu`, `molecule_ids`, `neighbors`, `copy`, `add_atoms`, `add_bonds`, `delete_atoms` | `atoms`, `topology`, `perceive_topology`, `index_of_uid`, `replicate_molecule`, `set_column`, `set_impropers`, `summary` |
| `Cell`, `TypeTable`, `TypeRow`, `Provenance` | all | |
| the functions and values | all: `api_compatible`, `register`, `lammps_value`, `walltime`, `API_*`, `GROUPS`, `Schema` | |

`Bonds` (the type of `Frame.bonds`) is promised with `Frame.bonds` (⚑ b).

### 2. Versions within 1.x (⚑ d)

- **`API_VERSION` gains a minor number** whenever promised names or members are added: 1.1, 1.2, and so on.
  Nothing is ever removed from it within 1.x.
- **A declared `"1.N"` means `">=1.N,<2"`:** a plugin written for 1.3 is refused by a MolForge whose API is 1.2,
  with a message naming both versions. Today it registers and fails later. A specifier (`">=1,<2"`) keeps its
  meaning.
- **At 2.0,** a plugin that declares 1.x is refused with a message naming the API it was written for, as any
  incompatible declaration already is.

### 3. Deprecation (⚑ d)

- In 1.x a promised member can be **deprecated, never removed**. It keeps working and warns once per plugin with
  the replacement and "removed in 2.0".
- The warning is a `MolForgeDeprecationWarning`, attributed to the plugin's source and shown on its row in
  **Window › Plugins** and in `molforge plugins list`. A plugin author sees it without enabling Python warnings.
- The reference marks the member deprecated, and the CHANGELOG lists it under *Deprecated* in the release that
  deprecates it.
- **Removal happens only at 2.0,** and the 2.0 release notes list every removal with its replacement.

### 4. The console (⚑ c)

The functions and names of manual §12.2 (`mf.build`, `edit`, `run`, `wait`, `pack`, `open_job`, `add_modifier`,
`compute`, `results`, `frame`, and the live names) keep working through 1.x. A change is first deprecated, with a
warning printed in the console, for at least one minor release. Anything else in the console is not promised.

### 5. Guarding the surface (built)

- `scripts/api_snapshot.py` records the whole surface: names, members, signatures, fields, and the attributes
  `__init__` sets. Python's own inherited members (an exception's `args`) are left out.
- `tests/test_api_surface.py` fails when the running code differs from the record. Every removal, change and
  addition is listed by name.
- A deliberate change is made by rerunning the script and naming the change in the CHANGELOG.
- After the answers, the record marks each member's tier (§1). From 1.0.0, a change to a promised member fails
  outright, unless it is the deprecation of §3 or an addition with the minor version raised. A change to a
  reachable member still has to be recorded, but is allowed.

### 6. When (⚑ e)

The frozen list is recorded now, and `API_STATUS` stays "provisional" through the beta. It becomes "stable" in the
1.0.0 release (6.9), so a problem the beta finds can still be fixed in the API.

## Alternatives

- **Freeze all 226 members:** the simplest rule to state, but it holds core's internals (the analysis cache, how a
  script is read back) to plugin rules for the whole of 1.x.
- **Freeze the base classes' hooks only:** the smallest promise, but the data a plugin receives (a `Frame`'s columns,
  a `System`'s positions) could then change under it. A hook is of little use if its arguments can change.
- **Copy-on-export façades** (thin wrapper classes in `molforge.api` instead of core's own): a clean separation, but
  a copy step on every frame and every structure, and two classes to keep in step. Kept in reserve for 2.0.

## Consequences

- Core keeps the freedom to change everything outside the promised tier, at the cost of a CHANGELOG line and a
  re-recorded surface.
- A plugin written against the guide and the reference keeps working through 1.x, and is told in advance before
  anything it uses goes away.
- Every change to `molforge.api`'s surface, even during 0.x, now goes through `scripts/api_snapshot.py`. That is
  deliberate: an accidental change is caught when it is made, not by a plugin author.

## Questions for the user (answered below)

- **⚑ a. What the freeze covers:**
  1. the promised tier of §1, with the rest reachable but not promised (recommended);
  2. all 226 members;
  3. the base classes' hooks only.
  The table in §1 is the proposal; any row can be moved.
- **⚑ b. The list of names:**
  1. the 33 names as they are, plus `Bonds` (`Frame.bonds` is promised, so its type has to be) (recommended);
  2. the 33 as they are;
  3. also `Registered` and `DiskCache` (documented today as types a plugin meets, but not names).
- **⚑ c. The console's `mf`:**
  1. §4: the §12.2 functions keep working through 1.x, with a deprecation first (recommended);
  2. the same promise as `molforge.api`;
  3. no promise, as now.
- **⚑ d. Versions and deprecation:**
  1. §2 and §3: minor versions for additions, `"1.N"` read as `">=1.N,<2"`, deprecated members kept until 2.0 and
     shown on the plugin's row (recommended);
  2. the same, but a deprecated member may be removed two minor releases later, inside 1.x;
  3. no deprecation period: changes only at 2.0, with nothing announced before.
- **⚑ e. When:**
  1. record the list now, and mark the API "stable" in the 1.0.0 release, after the beta (recommended);
  2. mark it stable now.

## Answers (user, 2026-12-07: "go with the recommendations")

- **⚑ a:** (1) the promised tier of §1, as tabled; the rest reachable but not promised.
- **⚑ b:** (1) the 33 names, plus `Bonds`.
- **⚑ c:** (1) the console's §12.2 functions keep working through 1.x, with a deprecation first.
- **⚑ d:** (1) minor versions for additions, `"1.N"` read as `">=1.N,<2"`, deprecated members kept until 2.0 and
  shown on the plugin's row.
- **⚑ e:** (1) the list recorded now; the API marked "stable" in the 1.0.0 release, after the beta.

## As built

**2026-12-06, before the answers:** `scripts/api_snapshot.py`, `docs/api/surface_v1.json` (33 names, 226 members)
and `tests/test_api_surface.py` (§5).

**2026-12-07, after them:**
- **The tiers** live in `core/plugins/contract.py` (`PROMISED`, `CONSOLE_PROMISED`). The snapshot, the tests and the
  reference all read this one list. `molforge.api` exports **35 names**: the 33, `Bonds` (⚑ b), and
  `MolForgeDeprecationWarning`, the warning §3 names, which a plugin needs in order to filter it or turn it into an
  error in its tests. Of 236 class members, 210 are promised.
- `Stage` and `Modifier` now carry `molforge_api = "1.0"` like the other five base classes. Their table rows promised
  it, but only the plugins declared it. A plugin must still declare its own.
- **The record** (`surface_v1.json`) lists each class's promised members and the console's promised `mf` members.
  Once `API_STATUS` is "stable", `scripts/api_snapshot.py` refuses to record a promised member that was removed or
  changed incompatibly (`--major` for 2.0). The only compatible change is a new parameter with a default; a moved
  parameter, a dropped default or a new return annotation is not. `tests/test_api_freeze.py` checks that every
  promised member exists and that the refusal works.
- **Versions:** `api_compatible("1.N")` means `">=1.N,<2"`. It takes an optional `api` argument, so the rule can be
  tested against other versions.
- **Deprecation:** `core.plugins.deprecated(what, since, use)` and the decorator `deprecated_member`.
  - The warning is attributed to the plugin whose module is on the call stack, given once per plugin, and points at
    the plugin's own line.
  - It is recorded on the source and in `plugins.json` with the source's fingerprint, so `molforge plugins list` and
    the next start show it until the plugin changes.
  - `DEPRECATED_HOOKS` reports a plugin that overrides a deprecated hook when it loads.
  - `origin="console"` warns once per console session.
  - **Window › Plugins** marks the row *uses deprecated API*, puts the messages in the problems box, and adds them to
    the status tooltip.
  - Nothing is deprecated yet.
- **The reference** marks every member that is not promised (*Not part of plugin API v1*) through an autodoc hook,
  and explains the promise, the versions and deprecation at the top.
- **Docs:** developer guide ch. 2 (*Versions*) and ch. 6, and manual ch. 12 (§12.2's promise, §12.5, §12.6).
- **Unchanged:** `API_STATUS` stays "provisional" until the 1.0.0 release (⚑ e).
