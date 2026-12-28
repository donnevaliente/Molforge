# ADR-0021: Bond exchange in vitrimer networks: `fix bond/react` (Monte Carlo dropped, see Amendment 1)

**Status:** Accepted 2026-11-19. The user chose the engine split, the mechanisms, the rate model and the
protocols at the start of Phase 3b; this records them and how they are built.

**Context.**

- Phase 3b adds vitrimers: networks whose crosslinks swap partners. Phase 3a already builds networks
  with one reaction definition and two engines (ADR-0019): `fix bond/react` (one LAMMPS run, so it fits
  a cluster job bundle) and a scripted loop (MolForge between LAMMPS runs, local only).
- An exchange is a reaction too: it breaks and forms bonds at a site matched by a template, but conserves
  the number of bonds of each kind. With model compounds that are the network's own monomer, a degenerate
  exchange (for example disulfide metathesis between two aminophenyl disulfides) changes no type and no
  charge.
- `fix bond/react` accepts a reaction when the initiators are between Rmin and Rmax apart, its constraints
  hold, and a random number passes `prob` (fix bond/react page, LAMMPS manual 29 Aug 2024, Update 3). Its
  `arrhenius` constraint is also a probability per attempt, `A T^n exp(-Ea/kB T)` compared with a uniform
  random number, not a calibrated rate. Neither tests the energy change of the swap.
- Published atomistic vitrimer simulations with this tool use the same criterion: "the reaction occurs
  when any two sulfur atoms from two disulfide pairs come within a cutoff of 4.12 Å. Then the reaction can
  proceed with an assigned probability" (Singh, Sundararaghavan & Varshney, arXiv:2304.05518, 2023, DGEBA +
  4-aminophenyl disulfide, CVFF); Singh & Sundararaghavan, Chem. Phys. Lett. 760 (2020) 137966, set that
  probability as a function of temperature around the topology-freezing temperature.
- MD reaches nanoseconds; real exchange takes seconds. Any simulated exchange is accelerated.

**Decision (user, 2026-11-19).**

1. **Engine:** `fix bond/react` by default (`core/react/exchange.py`), using the same site templates,
   checks and type set as the cure. **Metropolis Monte Carlo swaps** accepted on the force-field energy
   change are a local-only option and the reference the default is tested against (milestone 3b.2).
2. **Mechanisms:** disulfide metathesis; thiol–disulfide exchange; imine exchange (transimination and
   imine metathesis); transesterification (with an epoxy–acid cure); Diels–Alder furan/maleimide
   (dissociative); vinylogous urethane; transcarbamoylation; thioester exchange; boronic ester and
   siloxane exchange. **GAFF2 v2.2.30 has no silicon or boron atom types**, so the last two wait for a force
   field the user approves (nothing is invented).
3. **Rates:** a dimensionless probability per attempt that the user sets; exchange is reported per
   nanosecond of simulated time (`rate_per_site_per_ns`), with no claim about experimental kinetics. For
   the dissociative Diels–Alder chemistry, the forward and retro probabilities set the equilibrium; that is
   a model setting and is reported as one.
4. **Protocols:** stress relaxation (against the same network with exchange off), exchange rate against
   temperature (an Arrhenius plot of the simulated rate), network conservation, and welding of two slabs.
   Three replicas, mean ± SE, each replica its own network (as for every network property).

**How an exchange is set up** (MolForge's choices, labelled as such in the code):

- One step, like the epoxy–amine reaction: both old bonds break and both new ones form at once.
- `rmin` (2.5 Å for disulfides, beyond the GAFF2 S–S bond of 2.095 Å) keeps an atom from pairing with its
  own bonded partner.
- A distance constraint on the second new pair (within the same 4.12 Å) keeps the second new bond from
  being created stretched to up to twice the cutoff. It makes the exchange a four-centre event. Measured
  on a cured DGEBA + aminophenyl disulfide network at 600 K (`docs/phase3b.md` §2): with the constraint,
  12 exchanges per site per ns and the temperature and energy of the run with exchange off; without it
  (one pair, in one step), 1500 per site per ns, mostly the same few sites swapping back and forth, with
  the system 100 K above the thermostat. Singh et al. use the one-pair criterion with a two-step reaction.
- The run releases the reaction fix, minimises and runs a short NVT before writing the network, as a cure
  does.

**Checks on every exchange run.** LAMMPS's angles and dihedrals against a rebuild from its bonds; the
number of dynamic bonds, of all bonds and of every atom type unchanged; the net charge unchanged; for
degenerate templates, every charge unchanged.

**Consequences.**

- Exchange runs as one cluster job, the same way as a cure.
- The probability is not a rate constant: rates are comparable between runs with the same settings, not
  with experiment.
- Neither engine models the transition state. The Monte Carlo option samples the topology with the
  energy change; `fix bond/react` accepts any geometrically eligible swap.

## Amendment 1 (2026-11-20): Monte Carlo dropped

**Decision (user, 2026-11-20):** the Metropolis Monte Carlo option is dropped; `fix bond/react` is the only exchange
engine. The relaxed-energy Monte Carlo the user chose (each attempt scored after the same local minimisation of the
swapped and unswapped states) was built and failed the detailed-balance test in liquid dimethyl disulfide
(`docs/phase3b.md` §4, data `docs/phase3b_mc_detailed_balance.json`): 491 attempts at 400 K, forward acceptance
7.1 % against 50 % for the reverse of each accepted swap, ⟨exp(−ΔE/kB T)⟩ = 3.8 instead of 1, ΔE_forward +
ΔE_reverse = +1.15 kcal/mol on average (up to 24). A local minimisation is not an invertible map, so relaxed
energies do not define a reversible move. Raw (unrelaxed) energies are not usable either: a swapped S–S bond
starts about 2 Å from its equilibrium length, about 1000 kcal/mol.

The code (`core/react/montecarlo.py`, `engine/lammps_worker.py`, `scripts/mc_detailed_balance.py`) is removed from
the product; it is in commit `5c90d02`, which reproduces the test.

**Roadmap:** non-equilibrium candidate Monte Carlo (NCMC: the swap is driven over a short switching protocol and
accepted on the work done, which keeps detailed balance) is the correct method for an energy-based exchange.
It is not built now.

## Amendment 2 (2026-11-24): dissociative exchange (Diels–Alder, 3b.4)

A dissociative mechanism runs its forward and retro reactions together in the hold (`ReactionDef.kind ==
"dissociative"`; the retro one has `retro=True`). Each direction has its own probability per attempt
(`ExchangeSettings.prob` and `prob_retro`, with optional separate activation energies). Their ratio sets the
equilibrium, as decision 3 says, and is reported as a model setting.

**What is conserved changes.** The number of bonds of each kind is not conserved: an adduct that opens loses two C–C
bonds. The atoms and the net charge are conserved. Every change of atom-type and bond-label counts must also be a whole
number of reaction events, each template changing its matching region by a fixed amount (`reaction.event_delta`,
`reaction.balance`). With event counts (the engine) the balance is exact; from data files alone (a protocol's hold) it
is a whole number of net events along each independent direction. For an associative exchange every delta is zero, so
this is the earlier rule.

The retro reaction's initiators are bonded; `fix bond/react` allows this and picks the farthest candidate partner
(LAMMPS manual). Measured in `docs/phase3b.md` §23.
