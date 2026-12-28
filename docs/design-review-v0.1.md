# Design review: MolForge design system v0.1

*Run through the **apple-design** skill (HIG pages pulled from developer.apple.com, Oct 2026). Every citation below names the file I opened in `references/hig/`. Points not covered by a page are labelled **judgment**.*

**Context.**
- Desktop (Windows, Linux, macOS) Qt 6 / PySide6 app. The macOS desktop rules apply as conventions, and the foundations apply everywhere.
- Audience: a PhD researcher running polymer MD for hours at a time.
- Artefact: a written design system (tokens, components, a wireframe). No screens exist yet, so layout is reviewed from the wireframe and contrast from hex values.
- **Thesis of the main window:** turn a molecule into a simulation and back into an answer, with every step leaving an editable file.

Pages loaded: `accessibility.md`, `layout.md`, `typography.md`, `color.md`, `designing-for-macos.md`, `../cross-platform.md`, `dark-mode.md`, `sidebars.md`, `split-views.md`, `toolbars.md`, `settings.md`, `the-menu-bar.md`, `keyboards.md`, `feedback.md`, `loading.md`, `writing.md`, `buttons.md`, `sheets.md`.

### Summary
**Rating: Critical issues** (one Critical, six High).
- The structure is sound: an inspector that edits the selection, files kept visible, computed contrast, and status never shown by colour alone.
- But v0.1 is a **neutral template**: grey surfaces, one blue accent and a decorative gradient. Nothing in it says *molecular dynamics*.
- It also breaks several desktop conventions: an in-app appearance toggle, a settings gear in the toolbar, two prominent actions, no menu bar, and job progress shown at the bottom of the window.
- **v0.2's signature:** the **thermodynamic path**. This is the protocol's T/P/strain-versus-time profile, drawn as one thin strip that runs through Protocol, Jobs and Analyze.

### Critical
- **What:** Type tokens are fixed pixel sizes (`body 13/18 px`, …). The doc says the UI "honours the OS text scale", but fixed px sizes in a Qt style sheet **ignore** the Windows *Text size* setting and the Linux font-scaling setting.
  - **Why:** `accessibility.md › Vision`: "Make sure people can adjust the size of your text … Ideally, give people the option to enlarge text by at least 200 percent". And `typography.md › Supporting Dynamic Type`: "Make sure your app's layout adapts to all font sizes."
  - **Fix:**
    - Define type tokens as **ratios of the platform base font**, which is `QApplication.font().pointSizeF()` and already reflects the OS setting: body = 1.0×, callout 0.92×, caption 0.85× (never below 10 pt), headline 1.0× semibold, title 1.3×, large title 1.7×.
    - Regenerate the QSS on `QEvent.ApplicationFontChange` and on screen DPI changes.
    - Add an in-app **View › Zoom** (Ctrl/⌘ + and −, 80–200%) that multiplies the base. A zoom is not an appearance setting.
    - Add a pytest-qt check at 200%: no clipped labels in the inspector forms.

### Improvements
- **High: in-app appearance switch.** The wireframe has a ◐ toolbar button and the tokens mention a "manual override".
  - **Why:** `dark-mode.md › Best practices`: "Avoid offering an app-specific appearance setting … they may think your app is broken because it doesn't respond to their systemwide appearance choice."
  - **Fix:**
    - Follow `QStyleHints.colorScheme()` and react to `colorSchemeChanged`. Remove the toggle.
    - *Judgment, the trade-off:* some Linux desktops report `Qt.ColorScheme.Unknown`. Only in that case, show one fallback setting under Settings › General.
    - Separately, the **3D viewport background** is a *content* property (images for papers often want white or transparent). It goes in the viewport's own menu, not in the app appearance.
- **High: no menu bar specified.**
  - **Why:** `toolbars.md › Desktop (macOS)`: "Make every toolbar item available as a command in the menu bar." `the-menu-bar.md › App-specific menus`: "Provide app-specific menus for custom commands." `../cross-platform.md` (desktop): "A native menu bar with every command".
  - **Fix:**
    - A `QMenuBar` with **File · Edit · View · Build · Force Field · Protocol · Run · Analyze · Window · Help**. On macOS add the app menu, populated automatically through `QAction.MenuRole` (About, Settings, Quit).
    - Menu items are always present and disabled when unavailable, never hidden (`the-menu-bar.md › Best practices`: "disable the action instead of hiding it").
    - Show/hide items reflect their state ("Show Inspector" / "Hide Inspector", `the-menu-bar.md › View menu`).
    - The command palette indexes the same `QAction`s, so there is a single source.
- **High: settings gear in the toolbar.**
  - **Why:** `settings.md › Desktop (macOS)`: "Include a settings item in the App menu. Avoid adding settings buttons to a window's toolbar".
  - **Fix:** remove ⚙. Use `QAction(PreferencesRole)` with `QKeySequence.StandardKey.Preferences`: ⌘, on macOS (app menu) and Ctrl+, under Edit › Settings… on Windows and Linux. The settings window uses a fixed toolbar of panes (General, Tools, Clusters, Potentials, Editor) and reopens on the last-used pane (`settings.md › Desktop (macOS)`).
- **High: two prominent actions.** The title bar has a global "Run ▸" and every module toolbar has its own primary action.
  - **Why:** `toolbars.md › Actions`: "Only specify one primary action, and put it on the trailing side of the toolbar."
  - **Fix:** remove the global Run. Each module toolbar has exactly **one** prominent action at the trailing edge (Optimize / Validate / Submit / Compute). Everything else is plain.
- **High: critical status at the bottom.** The status bar carries "job ▸ 43%", and validation lives in a bottom "Problems" tab.
  - **Why:** `layout.md › Desktop (macOS)`: "Avoid placing controls or critical information at the bottom of a window." `feedback.md › Best practices`: "Consider integrating status feedback into your interface … near the items it describes."
  - **Fix:**
    - Add an **Activity** item at the toolbar's trailing edge, before the primary action: a ring plus a count, opening a popover with running jobs, progress, ETA and Cancel (like Xcode's activity view).
    - Show validation **inline**: a count badge on the module toolbar's validate button, issue rows inside the inspector, and gutter marks in the code view.
    - The status bar keeps only ambient context (project path, git branch, LAMMPS build).
    - The bottom panel stays, because it holds *tools* (Console, Log, Terminal), not critical information.
- **High: window title uses the app name.** The title reads "MolForge — vitrimer_dgeba_ipda".
  - **Why:** `toolbars.md › Titles`: "Don't title windows with your app name." "keep the title under 15 characters".
  - **Fix:** the title is the **project name**, and the toolbar subtitle is the current module ("Protocol"). *Judgment, the trade-off:* on Windows and Linux the taskbar groups by window title, so the title there is "project — MolForge" (the Windows convention of document, then app). macOS shows the project name only.
- **High: shortcut collision.** `S` is mapped to both Select (tool) and sulfur (element while drawing), and `F` to both Frame Selection and fluorine.
  - **Why:** `keyboards.md › Custom keyboard shortcuts`: "Define custom keyboard shortcuts for only the most frequently used app-specific commands." *Judgment:* one key with two meanings is a usability defect whatever the platform.
  - **Fix:**
    - Single-letter keys are for **tools only**: `D` Draw, `V` Select (the Figma, Photoshop and Blender convention), `M` Measure, `R` Rotate, `G` Move, `T` Torsion, `F` Frame.
    - Elements are entered by pressing **`E`**, which opens a type-ahead element field ("Cl" ↵). This covers all 118 elements with no collisions.
    - Standard shortcuts come from `QKeySequence.StandardKey`, so Redo is Ctrl+Y on Windows and ⇧⌘Z on macOS. Modifiers are listed in Apple's order (⌃⌥⇧⌘, `keyboards.md › Custom keyboard shortcuts`).
- **Medium: toasts auto-dismiss after 5 s.**
  - **Why:** `accessibility.md › Cognitive`: "Minimize use of time-boxed interface elements … Prefer dismissing views with an explicit action."
  - **Fix:** a completion banner stays until it is dismissed or the user clicks elsewhere in the app. It is also logged in the Activity popover, which is the permanent record. An action such as "Open Results" is never available only in a transient view.
- **Medium: split-view details missing.**
  - **Why:** `split-views.md › Desktop (macOS)`: "Prefer the thin divider style … Set reasonable defaults for minimum and maximum pane sizes … Provide multiple ways to reveal hidden panes."
  - **Fix:**
    - 1 px separators with a 6 px invisible grab area.
    - Pane limits: inspector 260–480 px; bottom panel 120 px up to 60% of the window height; module rail collapsible to icons.
    - Every pane can be hidden and restored three ways: menu item, toolbar button and shortcut.
    - The sidebar hides automatically below 1100 px (`sidebars.md › Desktop (macOS)`).
- **Medium: capitalisation was "sentence case" everywhere.**
  - **Why:** `buttons.md › Content`: use "title-style capitalization … starting the label with a verb". `writing.md › Best practices`: "Choose a style for each UI element type and use it consistently".
  - **Fix:**
    - **Title Case** for buttons, menu items, toolbar items, window and sheet titles, and segmented-control labels.
    - **Sentence case** for field labels, checkbox and radio labels, help text, tooltips and messages.
    - Write this down as a table so it is applied mechanically.
- **Low: control line height.** Body 13/18 is looser than the system's 13/16 (`typography.md › macOS built-in text styles`: Body 13/16, Callout 12/15, Subheadline 11/14, Caption 10/13).
  - **Fix:** 13/16 inside controls and tables, so density matches native widgets. Keep 13/19 for multi-line help and console text.

### Craft notes
- **High: no point of view.** v0.1 would fit any productivity app: neutral greys, a blue accent and a gradient viewport. Rather than decorating it, the fix is a **signature element that is information**.
  - **The thermodynamic path:** a 28 px strip under the module toolbar that draws the protocol as T(t) (with P and strain as optional lanes), stage by stage.
    - In **Protocol** it is the editor's overview: click a segment to select its stage card.
    - In **Jobs** a live "now" marker moves along the same path as thermo data arrives.
    - In **Analyze** the region feeding a fit (for example the cooling ramp of a Tg fit) is highlighted on it.
  - The line is coloured by temperature, from `path.cold` to `path.hot` (contrast below), so **colour carries data, not decoration** (`color.md › Best practices`: "Avoid using the same color to mean different things"; the accent stays reserved for interactivity).
  - This is the one bold element. Everything around it stays quiet (`buttons`/`toolbars`: monochrome).
- **Medium: remove one accessory.** The viewport's vertical gradient (`#FBFBFD → #E8EAF0`) is decoration. Images for publication need a flat or transparent background.
  - **Fix:** a flat `viewport.bg`, plus viewport ▸ Background (White / Theme / Transparent for export).
- **Typography carries no brand, and that is right here.** System UI fonts for controls; a monospace face for numbers, code and thermo tables. Personality comes from the data (the path, the plots), not from a display face. *Judgment.*

### What works (keep it)
- An inspector that always edits the current selection; progressive disclosure through "Advanced".
- **File chips** with a modified dot: they make the "files are the truth" principle visible.
- Contrast computed from hex values, with tertiary text limited to disabled and placeholder use; status always shown as icon + label + colour (`accessibility.md › Vision`: "Convey information with more than color alone").
- A command palette, an undoable command stack, and number fields with units, scrubbing and inline validation (`feedback.md`, `loading.md` patterns).
- Empty states with one sentence and at most two actions (`writing.md › Best practices`: "Provide clear next steps on any blank screens").
- No blur or glass materials, which is correct for a Qt app that can't use the platform's real materials (`../cross-platform.md`: "Prefer the platform's real materials … over a web imitation").

### Platform notes
- Qt maps the HIG concepts as follows:

  | HIG concept | Qt implementation |
  |---|---|
  | Menu bar | `QMenuBar` (native global menu on macOS) |
  | App menu | `QAction.MenuRole` |
  | Standard shortcuts | `QKeySequence.StandardKey` |
  | Appearance | `QStyleHints.colorScheme` |
  | Sheets | Window-modal `QDialog` (`Qt.WindowModal`, attached to the parent on macOS), one at a time, always with Cancel (`sheets.md › Best practices`) |
  | Panels | Non-modal `QDockWidget`s |

- Multi-step flows such as **Add Cluster** are not sheets, because sheets are for short tasks (`sheets.md › Best practices`: "For complex or prolonged user flows, consider alternatives to sheets"). Add Cluster is a **Settings › Clusters pane** with an inline step list, so you can leave and return mid-setup, for example during a Duo prompt.
