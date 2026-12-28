# ADR-0033: Transport in liquids: self-diffusion, shear viscosity, ionic conductivity

**Status:** Accepted 2026-12-03 (*Answers*, at the end): self-diffusion and viscosity first, the time-decomposition
method, ions from the user's published file; references for the seven benchmark liquids collected from the
literature for the user to check. Proposed 2026-12-03. The scope is
work-queue item 19 (`docs/STATE.md`): "liquids, then the deferred list", whose first entry in ADR-0028's plan of
2026-11-29 is "transport and electrolytes".

## Context

**What exists:**

- **Liquid validation** (ADR-0028 §7, `core/properties/liquid.py`): a liquid's bulk box settles under NPT (blocks of
  250 ps until two block means agree) and then produces; density and ΔHvap are reported against a sourced reference,
  with 3 replicas by default.
- **The MSD modifier** (Phase 4, `analysis/pipeline/modifiers/trajectory.py`): MSD(t) per group from a dump, unwrapped
  with the image flags (or minimum-image steps, stated), with D = slope / 6 over a chosen fit range. It is an analysis
  step; no protocol makes the dump it needs, and nothing corrects D for the box size.
- **Feasibility** (ADR-0028 §4, `core/properties/feasibility.py`): every module states the SE it expects against the
  signal before a bundle is exported; the noise registry learns the scatter between replicas.
- **Speeds** on the cluster's A100, one rank (`docs/benchmark.md`): from 87 ns/day (methanol, 3,000 atoms) to
  31 ns/day (diethylamine, 8,000 atoms).

**What is missing:** viscosity, a box-size-corrected D and ionic conductivity. There are no ion parameters: GAFF2 and
the other built-in force fields type neutral organic molecules, and no Li⁺ or PF₆⁻ (or any other ion) is offered.

**Three cautions that shape this record:**

1. **Viscosity is the noisiest property MolForge would report.** The Green–Kubo integral of the pressure-tensor
   autocorrelation from a single run does not converge: its tail is noise that grows with the upper limit. The
   *time-decomposition method* (Zhang, Otani and Maginn, *J. Chem. Theory Comput.* 2015, 11, 3537) runs many
   independent replicas, averages their running integrals, weights the fit by the replicas' scatter, and states where
   the integral is cut. It is the method I recommend (⚑ b), and it costs replicas, not length.
2. **D depends on the box.** The periodic images slow diffusion by ξ k_B T / (6π η L), with ξ = 2.837297 for a cubic
   box (Yeh and Hummer, *J. Phys. Chem. B* 2004, 108, 15873). The correction needs η: the one computed here (when the
   viscosity module ran on the same system) or a sourced reference value. Without either, D is reported
   uncorrected and labelled so, never corrected with a guess.
3. **Electrolytes need ion parameters, and MolForge has none.** The project rule stands: no invented parameters.
   Ions come from a published set with its source, or from a file the user provides; full-charge ions in a
   non-polarisable force field are known to slow transport, and charge scaling is a model choice the user makes,
   labelled in every result (⚑ d).

## Decision (proposed)

### 1. Self-diffusion (`self_diffusion`)

- **Protocol:** liquid validation's settle stage, then an NVT production at the settled density (the mean volume of
  the last settled block), with a dump of unwrapped molecule centres of mass every 1 ps (positions only; the
  molecules' centres, not every atom, keep the dump small).
- **Analysis:** MSD of the centres per species, D from the linear part (the fit range is chosen where the log–log
  slope is within 0.1 of 1, and reported), mean ± SE over the replicas; D∞ with the Yeh–Hummer correction (caution 2)
  beside the raw value, with the η used and its source.
- **Defaults:** 3 replicas × 2 ns production; the feasibility check predicts D's SE from the pilot's MSD.

### 2. Shear viscosity (`viscosity`)

- **Protocol:** the same settle, then NVT at the settled density; the five independent shear components of the
  pressure tensor (P_xy, P_xz, P_yz, (P_xx − P_yy)/2, (P_yy − P_zz)/2) written every 2 fs by `fix ave/time`, nothing
  else. The integral is taken here, from the files, so the analysis can change without rerunning.
- **Analysis (⚑ b):** the time-decomposition method: the running Green–Kubo integral of each replica (the five
  components averaged), their mean and SD against time, a fit of A·α·τ₁(1 − e^(−t/τ₁)) + A(1 − α)τ₂(1 − e^(−t/τ₂))
  weighted by 1/t^b (b from fitting the SD to A·t^b), and the cut where the SD reaches 40 % of the mean, all as in
  the paper and all reported.
- **Defaults:** 30 replicas × 2 ns (⚑ c); each replica is an independent start (its own seed, from the settled
  state), not slices of one run.

### 3. Ionic conductivity (`ionic_conductivity`, only once ions exist: ⚑ d)

- **Protocol:** the self-diffusion protocol with the ions' centres dumped too.
- **Analysis:** σ from the collective (Einstein–Helfand) charge displacement, σ = lim (1 / 6 V k_B T) d/dt
  ⟨|Σ q_i Δr_i|²⟩, and the Nernst–Einstein σ_NE from the ions' D beside it, with their ratio (the ionicity). The
  collective term is noisy; its SE is stated, and the feasibility check says when it is not resolvable.

### 4. Shared

- Each is a property module (ADR-0028) with `needs`, an analysis schema, a feasibility check, a report section and
  `molforge reanalyse` support; the smoke test shrinks every new stage (as `test_the_smoke_scaling_shortens_every_
  stage_kind` already requires).
- References: the project's `references.json` keys `diffusion`, `viscosity`, `conductivity`, each with a source and
  temperature. MolForge ships none until the user supplies or accepts them (⚑ e).
- Validation: a worked example in Chapter 13 (⚑ f).

## Alternatives

- **Green–Kubo on one long run:** cheapest in replicas, but its result depends on where the integral is cut, chosen
  by eye. Not recommended as the default; available as an analysis option on the same files.
- **Reverse non-equilibrium MD** (Müller-Plathe, LAMMPS `fix viscosity`): converges faster per ns, but its shear rate
  must be checked against shear thinning at every state point, and it needs a different protocol per rate. Offered
  later if the time-decomposition method proves too costly.
- **D from the velocity autocorrelation:** the same information as the MSD with a noisier tail; not added.

## Consequences

- **Cost:** viscosity dominates. For ethanol (4,500 atoms, 60 ns/day on one A100 rank), 30 × 2 ns is about 1 GPU-day,
  plus the settles. A box of 2,000–3,000 atoms is enough for η (it barely depends on the box) and halves that; D's
  box correction then matters more, and the module states it.
- **Ions** remain out of scope until ⚑ d is answered; the conductivity module is built only after that.
- **Storage:** five components every 2 fs for 2 ns is a million rows, about 75 MB of text per replica (over 2 GB
  for 30); fetched by default, because the analysis needs them. Averaging to 4 fs halves it; whether that biases η
  is checked on the worked example before it becomes a default.

## Questions for the user (answered below)

- **⚑ a. Order:** (1) self-diffusion and viscosity for neutral liquids first, ionic conductivity after the ion
  question (recommended); (2) all three together, starting with the ion parameters.
- **⚑ b. Viscosity method:** (1) the time-decomposition method, with plain Green–Kubo as an analysis option on the
  same files (recommended); (2) Green–Kubo only; (3) reverse NEMD.
- **⚑ c. Viscosity defaults:** 30 replicas × 2 ns at the project's box size (recommended), or a smaller dedicated box
  (2,000–3,000 atoms) built for viscosity.
- **⚑ d. Ion parameters, for when electrolytes come:** (1) none built in; the user adds a published set as a
  force-field data file with its source (recommended); (2) MolForge ships a named published set (which one is then
  the user's choice, checked against its paper before use); and separately: charge scaling offered as a labelled
  opt-in, never a default (recommended), or not offered.
- **⚑ e. References:** (1) none shipped; each project's `references.json` holds the experimental values with their
  sources (recommended); (2) I collect experimental D and η for the seven benchmark liquids from the literature, each
  with its source, for you to check before they are used.
- **⚑ f. The worked example:** D and η of ethanol at 298 K (one of the seven, already parametrised and settled,
  about 1 GPU-day on the cluster; recommended), or of the §13.5 EC/DMC mixture (the electrolyte solvent, without
  salt).

## Answers (user, 2026-12-03)

- **⚑ a:** (1) self-diffusion and viscosity for neutral liquids first; ionic conductivity after the ion question.
- **⚑ b:** (1) the time-decomposition method, with plain Green–Kubo as an analysis option.
- **⚑ c:** not asked; the recommended default stands (30 replicas × 2 ns at the project's box size).
- **⚑ d:** (1) none built in: the user adds a published ion set as a force-field data file with its source; charge
  scaling only as a labelled opt-in.
- **⚑ e:** (2) I collect experimental D and η of the seven benchmark liquids from the literature, each with its source
  and temperature, for the user to check before they are used.
- **⚑ f:** not asked; the recommended example stands (ethanol at 298 K).

## As built (2026-12-03)

- **Stage** `transport_produce` (`protocol/property_stages.py`): NPT for `vol_ps` with the volume averaged, the box
  scaled to the mean (`change_box … scale … remap`), NVT for `nvt_ps`, then the NVT production writing `shear.dat`
  (five components, `fix ave/time` every `shear_every` steps, instantaneous) and/or `com.dat` (`compute com/chunk`
  per molecule, unwrapped, every `com_ps`). The smoke test shrinks it like every other stage kind.
- **Protocols** `self_diffusion` (3 replicas, 2 ns, centres every 1 ps) and `viscosity` (30 replicas, 2 ns, shear
  every 2 steps; the settle shortened to 0.5–2 ns because each replica settles its own start). Both refuse a
  crosslinked network. `PropertyProtocol.default_replicas` gives the panel's and `molforge property check`'s default.
- **Modules** (`core/properties/transport.py`): MSD by FFT over every origin, the diffusive range from the log–log
  slope over each doubling, four time blocks for a run's SE; the Yeh–Hummer correction with the η source named;
  the running Green–Kubo integral; the time-decomposition fit with a 200-resample bootstrap SE; the plain Green–Kubo
  value at `gk_cut_ps` beside it.
- **Feasibility:** neither module has a thermal model before the run; the check says so, and the noise registry
  learns the scatter between replicas from the first group (D per species; η at the cut).
- **References** (`core/transport_refs.py`, ⚑ e): the measured viscosities of methanol, ethanol (two sources),
  acetone, ethyl acetate and diethylamine at 298.15 K, each read in its article's ThermoML data file, all marked
  unchecked. Self-diffusion coefficients (2026-12-04, from the articles the user supplied): methanol and ethanol
  (Hurle, Easteal and Woolf 1985), ethanol and acetone (Bellaire et al. 2020, PFG n.m.r.), ethyl acetate (Uminski et
  al. 1965, read in the Suárez-Iglesias et al. 2015 compilation), also unchecked. Not found: D of diethylamine,
  dimethyl disulfide and benzophenone imine (not in the compilation), and the viscosities of dimethyl disulfide and
  benzophenone imine.
- **Checked in LAMMPS** on 30 methanol molecules with shortened lengths (`tests/test_transport.py`, slow).
- **The worked example** (ethanol at 298.15 K, ⚑ f; manual §13.18), run on the cluster 2026-12-04: η = 0.949 ±
  0.020 mPa·s (time decomposition, 30 replicas; Green–Kubo at 20 ps 0.920 ± 0.015), D in the box 1.010 ± 0.018
  and D∞ 1.188 ± 0.019 × 10⁻⁹ m²/s (Yeh–Hummer with the computed η, + 0.178). Against the collected, unchecked
  references: η −12 %, D∞ +9 to +11 %, consistent with each other (GAFF2/RESP ethanol about 10 % too fluid).
  The 40 % cut was not reached within 100 ps (σ ∝ t^0.60), reported as a warning. 1,073 SUs (projected 1,242).
