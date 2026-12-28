# MolForge Design System v0.2

> **v0.2 (2026-11-15)** applies the **apple-design** skill review in [design-review-v0.1.md](design-review-v0.1.md), which cites Apple's HIG pages. Changes from v0.1:
> - type tokens scale with the OS font;
> - the app follows the system appearance (no in-app toggle);
> - a full menu bar, and Settings in the app menu;
> - one prominent action per toolbar;
> - critical status moved to the top (Activity) or inline;
> - a new signature element, the **thermodynamic path**;
> - the decorative viewport gradient removed;
> - shortcut collisions fixed;
> - capitalisation rules made explicit.
>
> **Licensing:** SF Symbols and SF Pro are licensed for Apple platforms only. MolForge uses **Lucide icons (ISC)**, **Inter and JetBrains Mono (SIL OFL)**, and the system UI font on each OS.

## 1. Principles
1. **Content first.** The viewport, the protocol and the plots are the content. Chrome is quiet: neutral surfaces, monochrome toolbars, and an accent used only for interactivity.
2. **One signature: the thermodynamic path.** The protocol's T(t) profile, with P and strain lanes, is the app's spine (§5). All boldness is spent there.
3. **One obvious next step.** Each module toolbar has exactly one prominent action, at its trailing edge (`toolbars.md › Actions`).
4. **Files are visible.** File chips (`in.npt ●`) open the generated file. The GUI never hides its output.
5. **Never block, never time out.** Long tasks report progress where they started and in Activity. Nothing important disappears on a timer (`accessibility.md › Cognitive`).
6. **Every command, three ways:** menu bar, command palette, and shortcut or toolbar where it is frequent (`toolbars.md › Desktop`).
7. **Respect the system:** appearance, text size, standard shortcuts, accent colour and reduced motion all come from the OS (`dark-mode.md`, `settings.md › Best practices`).

## 2. Layout: the main window
```
┌──────────────────────────────────────────────────────────────────────────────────────┐
│ vitrimer_dgeba   Protocol          [⌘K Search…]          ◔ 1 job   │  Validate ▸  │  toolbar: title+subtitle · search · Activity · ONE primary
├────┬──── thermodynamic path ─────────────────────────────────────────┬──────────────────┤
│ ⬡  │ 300K ▁▁▁▁╱▔▔▔▔▔▔▔▔▔▔╲▁▁▁▁▁▁╲╲╲╲╲╲▁▁  T(t)  · P · ε lanes ▾         │                  │  28 px signature strip
│Build│───────────────────────────────────────────────────────────────│   INSPECTOR      │
│ ⚛  │                                                               │   (260–480 px,   │
│ FF │                   main canvas                                 │    hideable)     │
│ ▤  │    (3D viewport / stage cards / job table / pipeline)          │                  │
│Prot│                                                               │   edits the      │
│ ⇅  │                                                               │   current        │
│Jobs│                                                               │   selection;     │
│ ◫  ├───────────────────────────────────────────────────────────────┤   issues shown   │
│Anal│  bottom panel (hideable): Console · Log · Terminal             │   inline here    │
│ </>│                                                               │                  │
│Code│                                                               │                  │
├────┴───────────────────────────────────────────────────────────────┴──────────────────┤
│ ~/projects/vitrimer_dgeba · main ● · LAMMPS 29Aug2024 (GPU OpenCL)                   │  status bar: ambient context only
└──────────────────────────────────────────────────────────────────────────────────────┘
```
- **Window title:** the project name. The subtitle is the current module. On Windows and Linux the title is `project — MolForge` for the taskbar (a deliberate platform trade-off, see the review).
- **Module rail** (sidebar, 64 px, icon + label, one level): Build, Force Field, Protocol, Jobs, Analyze, Code.
  - Ctrl/⌘+1…6 switches module.
  - Hide it with View › Hide Sidebar (⌃⌘S on macOS, Ctrl+Alt+S elsewhere). It auto-collapses below a 1100 px window width.
  - Nothing critical sits at its bottom (`sidebars.md › Desktop`).
- **Toolbar:** at most three groups (`toolbars.md › Item groupings`): module tools on the leading side, search in the centre, then **Activity** and the **single prominent action** on the trailing side. No settings gear, no appearance toggle.
- **Inspector:** a `QDockWidget` that always edits the selection. Validation issues for the selection appear at its top.
- **Bottom panel:** tools only (Console with live `system`/`traj`/`project` objects, LAMMPS Log, Terminal). It is hideable, 120 px to 60% of the window height.
- **Dividers:** 1 px separators with a 6 px invisible grab area. Every hidden pane has a menu item, a toolbar button and a shortcut to bring it back (`split-views.md › Desktop`).
- **Minimum window size:** 960×640. Below 1280 px the inspector becomes an overlay (the layout follows the available space, `layout.md › Size classes`).

## 3. Menu bar
`QMenuBar`, which is native on macOS. Every toolbar and palette command appears here. Items are disabled, never hidden, and show/hide titles reflect state.

| Menu | Contents |
|---|---|
| *(macOS app menu)* MolForge | About MolForge · Settings… ⌘, · Hide/Quit (`QAction.MenuRole`) |
| File | New Project…, Open…, Open Recent ▸, Close Project, Save ⌘S, Import Structure…, Export ▸ (Data File, Image, Video, CSV), Reveal in Explorer/Finder |
| Edit | Undo, Redo (`StandardKey`), Cut/Copy/Paste, Select All, Invert Selection, Find… · *(Win/Linux)* Settings… Ctrl+, |
| View | Show/Hide Sidebar, Inspector, Bottom Panel, Thermodynamic Path · Zoom In/Out/Actual Size (UI zoom, 80–200%) · Enter Full Screen |
| Build | Draw, Select, Measure, Rotate, Move, Torsion tools · Add from SMILES… · Insert Fragment/Monomer… · Optimize Geometry · Build Polymer… · Pack Box… · Cell ▸ |
| Force Field | Assign Types · Assign Charges ▸ · Validate · Allow Analog Parameters… · Export Data File |
| Protocol | Add Stage ▸ · Templates ▸ · Validate (Dry Run) · Estimate Run Time · Show Code ⌘E |
| Run | Run Locally · Submit to Cluster ▸ · Cancel Job · Fetch Results · Add Cluster… |
| Analyze | Open Job Folder… · Add Modifier ▸ (General, Polymer & Network) · Presets ▸ · Compute Selected Modifier · Compute All · Cancel Computation · Save Pipeline… · Export Results · One View · Four Views · Render Image… · Render Video… · Cancel Rendering · Network Conservation Report |
| Window | Minimize, Zoom, Activity ⌥⌘A, Terminal, Cluster Files (SFTP) |
| Help | MolForge Help, Guided Tour, Keyboard Shortcuts, Report an Issue (opens a local issue draft only) |

## 4. Tokens
Tokens live in `molforge/gui/theme/tokens.json`. A generator writes the QSS and the `QPalette`. The theme **follows the OS** through `QStyleHints.colorScheme()` and `colorSchemeChanged`. The only fallback is when the platform reports `Unknown` (some Linux desktops): then a single setting appears under Settings › General. The base style is Fusion.

### 4.1 Colour (semantic; one colour, one meaning)
| Token | Light | Dark | Meaning |
|---|---|---|---|
| `bg.window` | `#F5F5F7` | `#1C1C1E` | app background |
| `bg.surface` | `#FFFFFF` | `#232326` | panels, inspector, tables |
| `bg.raised` | `#FFFFFF` | `#2C2C2E` | cards, popovers |
| `bg.sidebar` | `#ECECEF` | `#18181A` | module rail |
| `bg.hover` | `rgba(0,0,0,.04)` | `rgba(255,255,255,.06)` | hover |
| `bg.selected` | `rgba(10,102,232,.12)` | `rgba(61,139,255,.22)` | selected rows and cards |
| `separator` | `rgba(0,0,0,.10)` | `rgba(255,255,255,.10)` | 1 px hairlines |
| `text.primary` | `#1D1D1F` | `#F2F2F7` | body |
| `text.secondary` | `#6E6E73` | `#A1A1A8` | labels, units |
| `text.tertiary` | `#86868B` | `#8E8E93` | placeholders and disabled text **only** |
| `accent` | `#0A66E8` | `#5A9CFF` | **interactive only**: links, focus, selection, accent text and icons |
| `accent.fill` / `accent.fg` | `#0A66E8` / `#FFF` | `#1F6FE5` / `#FFF` | the one prominent button |
| `success` | `#18794A` | `#34C26B` | done, validation pass |
| `warning` | `#995C00` | `#F0A030` | warnings, analog parameters, queued |
| `danger` | `#C4271B` | `#FF5A4F` | errors, destructive |
| `info` | `#5856D6` | `#8F8CFF` | running |
| `path.cold` → `path.hot` | `#0072B2` → `#D55E00` | `#56B4E9` → `#E69F00` | **temperature along the thermodynamic path** (data colour, never interactive) |
| `viewport.bg` | `#FFFFFF` (flat) | `#17171A` (flat) | 3D background. Export can use white, theme or transparent |

- On macOS, `accent` follows the **system accent colour** when it isn't the default (`QPalette.Accent`, Qt ≥ 6.6). The token is the fallback.
- When the OS asks for increased contrast, separators go to 30% opacity and `text.secondary` uses the primary colour at 80%.

**Computed contrast** (WCAG 2.x, minimum over the theme's `bg.*` surfaces):

| Token | Light | Dark |
|---|---|---|
| `text.primary` | 15.5 | 12.5 |
| `text.secondary` | 4.66 | 5.43 |
| `accent` | 4.73 | 5.07 |
| `success` | 4.98 | 6.02 |
| `warning` | 4.96 | 6.49 |
| `danger` | 5.28 | 4.53 |
| `info` | 5.19 | 4.89 |
| white on `accent.fill` | 5.15 | 4.70 |
| `path.cold` | 4.76 | 6.04 |
| `path.hot` | 3.55 | 6.19 |
| `text.tertiary` | 3.33 | 4.27 |

- Text tokens are ≥ 4.5:1 (`accessibility.md › Vision`), except `text.tertiary`, which is limited to disabled and placeholder text.
- The path colours are graphical objects, so they need ≥ 3:1.
- A unit test recomputes these ratios from `tokens.json`.

### 4.2 Typography: relative to the OS font, so it scales
**base** = `QApplication.font().pointSizeF()` from the OS. It is about 13 px on macOS and is the Segoe UI 9 pt (12 px) default at 100% on Windows, and it follows the OS text-size setting. On top of it, **View › Zoom** multiplies by 0.8–2.0. The QSS is regenerated on `ApplicationFontChange` and screen DPI changes.

| Token | Size | Line height | Weight | Use (HIG equivalent) |
|---|---|---|---|---|
| `title.large` | 1.7 × base | 1.25 | 600 | empty-state titles, onboarding (Large Title) |
| `title` | 1.3 × base | 1.3 | 600 | panel and sheet titles (Title 2) |
| `headline` | 1.0 × base | 1.25 | 600 | card titles, section headers (Headline) |
| `body` | 1.0 × base | 1.25 in controls, 1.45 in help/console | 400 | default (Body 13/16) |
| `callout` | 0.92 × base | 1.25 | 400 | field labels, table cells (Callout 12/15) |
| `caption` | 0.85 × base, **≥ 10 pt** | 1.3 | 400 | units, hints, status bar (Subheadline/Caption) |
| `mono` | 0.92 × base | 1.45 | 400 | code, LAMMPS preview, terminal, numeric tables (tabular figures) |

- Font faces:
  - UI: `Segoe UI Variable` on Windows, the system font on macOS, Inter on Linux and as fallback.
  - Mono: `Cascadia Mono` on Windows, `SF Mono`/`Menlo` on macOS, JetBrains Mono everywhere else.
- No light or thin weights (`typography.md › Ensuring legibility`).
- **Acceptance test:** at 200% (OS text scale × zoom), no clipped labels in the inspector forms or sheets.

### 4.3 Spacing, size, radius, elevation, motion
- **Spacing:** 4 pt grid (`2 4 8 12 16 20 24 32 48`). About 12 px around bezelled controls and 24 px around bezel-less ones (`accessibility.md › Mobility`). Panel padding is 16; sections are separated by 24.
- **Control heights:** 28 default (the macOS default control size), 24 for compact table rows, never below 20 (`accessibility.md › Mobility`). Heights are multiplied by the zoom factor.
- **Radius:** 6 for controls, 10 for cards, 12 for popovers and sheets, 999 for pills and chips.
- **Elevation:** `e0` none; `e1` cards (1 px separator ring + `0 1 2 rgba(0,0,0,.06)`); `e2` popovers and the palette (`0 8 24 rgba(0,0,0,.18)`). In dark mode, raised surfaces get lighter instead of relying on shadow.
- **Motion:**
  - 120 ms for hover and toggles, 200 ms for panels, 280 ms for sheets; easing `cubic-bezier(.2,0,0,1)`.
  - Camera fly-to is 350 ms, and **Esc cancels** it.
  - With reduced motion, everything becomes a cross-fade of ≤ 80 ms, and the "now" marker on the path jumps instead of gliding.
  - **One orchestrated moment:** when a job finishes, its path strip fills from left to right in 400 ms. With reduced motion it simply appears filled.

## 5. Signature: the thermodynamic path
- **What it is:** a 28 px strip under the toolbar, drawing the protocol as T(t). Optional lanes show P(t) and strain ε(t); toggle them with the ▾ menu or View › Thermodynamic Path.
  - Stage boundaries are hairlines.
  - The stroke is coloured by temperature (`path.cold`→`path.hot`, normalised to the protocol's T range).
  - Each stage segment is labelled on hover with its name, ensemble, T/P and duration.
- **Protocol module:** the strip is the editor's overview. Click a segment to select its stage card. Drag a stage edge to change its duration (undoable). The ns/step axis is read from the stage cards.
- **Jobs module:** for the selected job, a **"now" marker** follows thermo output along the planned path. The measured T (thin, `text.secondary`) is drawn over the plan, so a lagging thermostat is visible at a glance.
- **Analyze module:** a fit's input range (for example the cooling ramp used for Tg) is highlighted on the path, linking the result back to the protocol that produced it.
- **Accessibility:**
  - It has an accessible name ("Thermodynamic path: 6 stages, 300 K to 600 K, 12 ns").
  - Each segment can be reached with arrow keys when the strip has focus.
  - The numbers are always readable in the stage cards. The strip duplicates information and is never the only place it appears.

## 6. Components
**Capitalisation rule** (`buttons.md › Content`, `writing.md › Best practices`):
- **Title Case:** buttons, menu items, toolbar items, window and sheet titles, segmented-control labels.
- **Sentence case:** field labels, checkbox and radio labels, help text, tooltips, messages.

| Component | Spec |
|---|---|
| **Button** | **Prominent** (`accent.fill`; exactly one per toolbar or sheet, on the trailing side), **Bordered** (neutral fill + 1 px separator), **Plain**, **Destructive** (danger text; filled only inside its own confirmation). Labels start with a verb: "Validate Protocol", "Submit Job", "Fetch Results". `Enter` triggers the prominent action in sheets, and `Esc` cancels |
| **Number field** | Value + **unit suffix** (`300 K`, `1.0 fs`). Drag the label to scrub (Shift ×10, Alt ×0.1); arrow keys step. Accepts expressions and `${vars}`. Invalid input gets an inline message under the field, never a modal |
| **Segmented control** | 2–5 Title Case options (*NVT · NPT · NVE*, *CPU · GPU*) |
| **Disclosure group** | Inspector sections. *Advanced* is collapsed by default, with the state remembered |
| **Stage card** | 10 px radius, `e1`. Header: drag handle, stage icon, name, ensemble pill, duration, enable toggle. Body: 4–6 key fields. Footer: chips for the fixes and computes the stage adds. Selecting a card highlights its segment on the path and its lines in the code preview |
| **Raw block card** | Same shape, monospace body, a "Raw LAMMPS" pill. Kept verbatim |
| **Pipeline item** | Enable checkbox, icon, name, one-line result summary, status icon + label (Cached / Computing 40% / Error). Drag to reorder. **The flow runs top to bottom**, with the source at the top |
| **Validation issue** | Icon + severity word + message + location link + an optional fix action ("Distribute −0.003 e"). **Analog parameters** use `warning` and an "Analog" badge naming the source atom types (ADR-0006). Shown inline (inspector, code gutter, a count badge on the Validate button) |
| **Activity** (toolbar item + popover) | A ring with a count. The popover lists running and recent jobs and tasks with determinate progress, ETA, Cancel and Open. It is the permanent record of completions (`feedback.md`, `loading.md › Showing progress`) |
| **Completion banner** | Appears top-right in the content area, under the toolbar. It **does not time out**: it stays until closed or the user acts elsewhere, and is always mirrored in Activity. One action ("Open Results") |
| **Status pill** | Icon + label: Draft, Queued, Running 43%, Done, Failed. Never colour only |
| **File chip** | `▤ in.npt ●`. The dot means the file was hand-edited since it was generated (ADR-0005). A pin means a derived file is now user-owned |
| **Command palette** | Ctrl/⌘+K, indexing the same `QAction`s as the menu bar, plus files, atoms, stages, jobs and templates. Top centre, 560 px, `e2` |
| **Dialog / sheet** | Window-modal `QDialog`, one at a time, **always with Cancel**, a short single task, sized to its content (`sheets.md`). Multi-step flows (Add Cluster, first run) are **panes** (Settings › Clusters) with a step list, not sheets |
| **Settings window** | Opened by the Preferences role (⌘, / Ctrl+,). A fixed toolbar of panes: General, Tools, Clusters, Potentials, Editor. Reopens on the last pane; the title shows the pane (`settings.md › Desktop`) |
| **Table** | 24 px rows × zoom, hover highlight, sticky header, right-aligned numbers with units in the header (`Density (g/cm³)`) |
| **Plot** | pyqtgraph themed from tokens. `text.secondary` axes, 1 px grid at 50% separator, Okabe–Ito series colours, a crosshair readout, a context menu to export CSV/PNG/SVG |
| **Code editor** | Mono font, line numbers, LAMMPS/SLURM/Python highlighting. GUI-generated regions are marked by a gutter bar in `text.tertiary` (structure, not the accent); hand-edited regions get a `warning` bar |
| **Terminal** | xterm.js themed from tokens, same mono font |

## 7. Iconography
- **Lucide** (ISC) at 16 px in toolbars and lists and 20 px in the rail, with a 1.5 px stroke in `currentColor`. Icons scale with the zoom.
- Domain icons (atom, bond, ring, crosslink, cell, thermostat, barostat, deform, cluster) are drawn on the same 24-unit grid. Every icon-only control has an accessible name and a tooltip.
- **App icon:** an original design; a stylised forged hexagon and bond motif. There is a dark variant, it has no text, and nothing copies the reference programs.

## 8. Domain colour standards
- **Elements:** Jmol/CPK colours (H `#FFFFFF`, C `#909090`, N `#3050F8`, O `#FF0D0D`, F `#90E050`, Si `#F0C8A0`, S `#FFFF30`, Cl `#1FF01F` …).
  - On the light viewport, white H is separated from the white background by the spheres' Lambert shading (the limb darkens). This was verified in a light-mode render (`docs/screenshots/phase1_light_build.png`), so the planned 1 px rim is not needed at ball-and-stick scale.
  - A grey background was rejected because it lowers carbon's contrast (`#909090` drops from 3.2:1 to 2.5:1).
  - If dense boxes need more definition, add a silhouette or SSAO pass.
- **3D selection:** an accent-coloured silhouette halo, so element colours are never replaced.
- **Data viz:** Okabe–Ito categorical colours (`#0072B2 #E69F00 #009E73 #D55E00 #CC79A7 #56B4E9 #F0E442`), *viridis* for sequential data, *RdBu* for diverging data.
- **Tg plots:** the glassy fit in `#0072B2`, the rubbery fit in `#D55E00`, the intersection labelled with a ±CI band. These are the same two hues as the path ends, by design: cold and hot.

## 9. Empty states and onboarding
- **Empty states** have an icon (48 px, `text.tertiary`), a one-line title, one sentence, and at most two buttons. Examples:
  - Build: *"Start with a molecule"*, "Type a SMILES string, pick a monomer, or open a file." [Enter SMILES] [Browse Library]
  - Jobs: *"No clusters yet"*, "Run on this PC now, or add your cluster to submit jobs." [Run Locally] [Add Cluster]
- **Launch is instant and opens the last project** (`onboarding.md` principle: teach through use).
  - First launch shows a **Get Started pane**, not a modal: detected tools (LAMMPS · GPU OpenCL ✓, Packmol ✓, ORCA ✓, xtb ✓, antechamber ✓/✗) each with a *Locate…* button; create or open a project; an optional *Guided Tour* that runs the definition-of-done path with dismissible coach marks.
  - Nothing is ever advertised on launch.

## 10. Keyboard map
Standard shortcuts come from `QKeySequence.StandardKey`, so they follow each platform (Redo is Ctrl+Y on Windows and ⇧⌘Z on macOS). Modifiers are written in the order ⌃⌥⇧⌘.

| Keys | Action |
|---|---|
| ⌘/Ctrl+K | Command palette |
| ⌘/Ctrl+1…6 | Switch module |
| ⌘/Ctrl+E | Show Code for the current module |
| ⌘/Ctrl+Return | The toolbar's prominent action |
| ⌘/Ctrl+, | Settings |
| ⌘/Ctrl + / − / 0 | UI zoom in / out / actual size |
| Build tools (single letter, Build module only) | `D` Draw · `V` Select · `M` Measure · `R` Rotate · `G` Move · `T` Torsion · `F` Frame Selection · `E` element type-ahead ("Cl" ↵) · `1 2 3` bond order while Draw is active · Delete removes the selection |
| Viewport | Left-drag rotate, middle-drag or Shift-drag pan, wheel zoom, double-click to centre; `X Y Z` axis views; Esc cancels camera motion |
| Timeline | Space play/pause, ←/→ one frame, ⇧←/→ ten frames, Home/End |

## 11. Accessibility and i18n
- Full keyboard navigation with visible 3 px focus rings, accessible names on every control, and a logical tab order in forms.
- Text follows the OS size plus zoom up to 200% (§4.2). Reduced motion is honoured (§4.3). Increased contrast is honoured (§4.1).
- Nothing is conveyed by colour alone (status pills, validation issues and the path strip all carry text).
- Strings are wrapped in `tr()` from day one. Layouts are built with Qt layouts (they handle right-to-left via `Qt.RightToLeft`), never fixed positions.

## 12. Implementation notes (Qt)
- `tokens.json` → `theme.py` generates the QSS and `QPalette` and listens to `colorSchemeChanged`, `ApplicationFontChange` and screen changes.
- Widgets are styled by object name and dynamic properties (`[variant="prominent"]`), never by inline colours.
- `ThemeManager.changed` re-themes VTK (viewport background), pyqtgraph and xterm.js live.
- Every user command is a `QAction` registered once, in one `ActionRegistry` that feeds the menu bar, the palette, toolbars and shortcuts. A test asserts that every toolbar item is also in a menu.
