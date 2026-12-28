# 6. Reactions and networks

MolForge builds crosslinked networks by running the crosslinking chemistry in a short reactive simulation. Every
atom type and charge the reactions write comes from typing and charging real molecules, never from a guess. A
recipe can also carry **exchange reactions**, the bond swaps of a vitrimer. The network can then run exchange holds,
the property protocols of Chapter 7, and welding.

[6.1 Building a network](#61-building-a-network) · [6.2 The recipes](#62-the-recipes) ·
[6.3 Where types and charges come from](#63-where-types-and-charges-come-from) ·
[6.4 The two engines](#64-the-two-engines) · [6.5 Curing on a cluster](#65-curing-on-a-cluster) ·
[6.6 Reactions defined by picking atoms](#66-reactions-defined-by-picking-atoms) ·
[6.7 Exchange reactions (vitrimers)](#67-exchange-reactions-vitrimers) · [6.8 Welding](#68-welding) ·
[6.9 Checks](#69-checks) · [6.10 Files](#610-files) ·
[6.11 In the window and on the command line](#611-in-the-window-and-on-the-command-line)

*The pictures in this chapter use Gasteiger preview charges and a small box so that they can be made in minutes.
A network you report on needs RESP charges (the default).*

## 6.1 Building a network

On **Build**, the **Crosslinked network** card has **New Network…**:

![The Crosslinked Network dialog, epoxy–amine](img/nw-01-dialog.png)

| | Field | Default | What it does |
|---|---|---|---|
| 1 | **Reaction** | Epoxy resin + amine hardener | The recipe (§6.2). Choosing one fills in its example monomers. |
| 2 | **Epoxy** | a diglycidyl ether | The first monomer, as SMILES. The label follows the recipe (Aldehyde, Thiol, Isocyanate…). |
| 3 | **Amine** | hexamethylenediamine | The second monomer, the same way. |
| 4 | **Epoxy model** | glycidyl methyl ether | Optional smaller model compound for the charges (§6.3); empty uses the monomer. |
| 5 | **Amine model** | butylamine | The same for the second monomer. |
| 6 | **Epoxy count** | 40 | Molecules of the first monomer in the box. |
| 7 | **Amine count** | 20 | Molecules of the second. |
| 8 | **Packing density** | 1.0 g/cm³ | The mixture is packed and cured at this density. |
| 9 | **Target conversion** | 0.90 | The cure stops when this fraction of the limiting groups (the epoxides, aldehydes…) has reacted. |
| 10 | **Longest cure** | 200 ps | The cure also stops here. |
| 11 | **Form** | Bulk network | Or **Weld stack** (§6.8). |
| 12 | **Engine** | LAMMPS fix bond/react | Or the scripted loop (§6.4). |
| 13 | **Charges** | RESP HF/6-31G\* | Gasteiger only as a preview. |
| 14 | **Run the cure** | here | Or one of your clusters, as a job bundle (§6.5). |
| 15 | **Build Network** | | Starts the steps below. |

**Build Network** then:
1. types and charges the monomers, the model compounds and the reaction products;
2. writes the reaction templates;
3. packs the mixture;
4. runs the cure.

All of it runs in the background, with progress in the card. When it ends, the network becomes the current molecule
and box, and the card reports the conversion and, for amines, how many ended primary, secondary and tertiary.

![A cured network on the Build page](img/nw-02-cured.png)

| | |
|---|---|
| 1 | The cured network, now the current molecule and box. The view's mouse controls are those of §2.8. |
| 2 | **New Network…** opens the dialog again, for another network. |
| 3 | The card's result: the conversion, the engine, and how many amines ended tertiary, secondary and primary. |

Then, on **Protocol**, **Create Density Protocol** writes the protocol for the network like any box (Chapter 7).

**The cure is a simulation setting, not a cure schedule.** It runs at 500 K (`molforge crosslink
--cure-temperature` changes it). A reaction happens when the two reacting atoms come within the reaction's cutoff.
This reaches a high conversion in picoseconds; it does not model cure kinetics, and the conversion against time is
not a prediction.

## 6.2 The recipes

| Reaction | Cure | Exchange |
|---|---|---|
| **Epoxy resin + amine hardener** | epoxide + primary amine, then + secondary amine | none |
| **Epoxy + amine with an S–S bond** | epoxy–amine (4-aminophenyl disulfide as the default amine) | disulfide metathesis |
| **Epoxy + thiol with an S–S bond** | thiol + epoxide → β-hydroxy thioether | thiol–disulfide exchange |
| **Aldehyde + amine** | imine condensation; the water is removed after the cure | transimination, imine metathesis |
| **Thiol + ene with a thioester** | thiol–ene addition | thiol–thioester exchange |
| **Isocyanate + alcohol** | urethane formation | transcarbamoylation |
| **Acetoacetate + amine** | vinylogous urethane formation; the water is removed | vinylogous urethane transamination |
| **Furan + maleimide** | Diels–Alder | Diels–Alder and retro-Diels–Alder (dissociative) |
| **Dioxaborolane polymer + bis-dioxaborolane** (command line, below) | dioxaborolane metathesis with the crosslinker; the released dioxaborolane is removed | dioxaborolane metathesis |
| **Defined by picking the reacting atoms** | your reaction (§6.6) | none |

Each recipe fills in example monomers when chosen; type your own over them. Each reaction carries its source: the
chemistry is cited, and where a value is MolForge's own choice (a cutoff, one-step instead of a catalysed two-step
mechanism), the definition says so. In every case the reaction is modelled closed-shell in one step. Catalysts,
charged intermediates and the real kinetics are not modelled; their effect is folded into the probability per
encounter.

## 6.3 Where types and charges come from

A reaction changes atom types and charges near the new bond. MolForge never invents them:

1. **The adducts.** For each reaction it builds the product of the reaction on the model compounds from the
   reaction's definition; you never type a product in.
2. **Typing and charges.** It types every molecule (monomers, models, adducts) with GAFF2 and charges it with RESP,
   like any molecule (Chapter 4). The parameter policy applies as usual, and an analog term must be accepted.
3. **The site's charges.** A reacted site gets the product model's charges. These go on the heavy atoms within two
   bonds of the reacting atoms, with all their hydrogens. One uniform offset on those atoms then restores the site's
   total charge, so the network's net charge is exactly conserved. Each reaction's offset is recorded, and one above
   0.02 e per atom is flagged.
4. **A closed type set.** Every atom, bond, angle, dihedral and improper type any reaction can produce is put in the
   data file from the start, because LAMMPS cannot add a type during a run. A structure that needs a term outside
   the set is an error, never a type added quietly.

**Model compounds** make the RESP step cheaper: a small molecule with the same reactive end, such as glycidyl methyl
ether for a diglycidyl epoxy. A model must contain the monomer's reactive site with the same neighbourhood out to
the template's depth (three bonds), which MolForge checks by matching. Leave the field empty to use the monomer
itself.

RESP results are kept in `structures/react_models/`, so a second network from the same monomers does not repeat the
QM.

## 6.4 The two engines

- **LAMMPS fix bond/react** (default): the whole cure is one LAMMPS run (the REACTER method, Gissinger, Jensen and
  Wise, *Polymer* 2017, 128, 211). LAMMPS finds pairs within the cutoff, matches the surrounding topology to the
  pre-reaction template, and rewrites the site. MolForge writes the templates and the map files. A newly formed site
  runs for 100 steps on a displacement-limited integrator, so the stretched new bond relaxes gently. This is the
  engine for clusters, welding and exchange.
- **Scripted loop**: LAMMPS runs a short MD segment (2,000 steps). MolForge then reads the positions, applies the
  reactions to the pairs within the cutoff, minimises, and continues (the approach of Varshney et al.,
  *Macromolecules* 2008, 41, 6837). It needs MolForge between the runs, so it runs only here.

Both engines use the same templates, so they write the same types, charges and topology; a test checks this on a
single site. Both equilibrate for 20 ps before the first reaction.

**The cure's record of its topology.** A bond/react cure writes a full bond dump with bond vectors every 2 ps
(`bonds.cure.dump`). On LAMMPS from 10 Dec 2025 on it also writes bond/react's event log (`reactions.cure.json`).
Analyze uses them for the gel point and the network modifiers (Chapter 9). A cure bundle's README states their
projected size, about 20 MB for a 4,000-atom cure.

## 6.5 Curing on a cluster

Set **Run the cure** to a cluster (one you added on the Jobs page, Chapter 8). The cluster's rows appear:

![The cure as a job bundle for a cluster](img/nw-04-cure-cluster.png)

| | Field | What it does |
|---|---|---|
| 1 | **Engine** | Set to fix bond/react and locked: the scripted loop needs MolForge between its runs. |
| 2 | **Run the cure** | The cluster the bundle is written for. |
| 3 | **Partition** | The queue; empty uses the scheduler's default. |
| 4 | **GPUs** | GPUs per job (0 runs on CPUs). |
| 5 | **Wall time** | The job's time limit. The README projects the job's cost from it. |
| 6 | **Account** | The allocation the job is charged to, written in the job script (`#SBATCH --account=…`). Required: **Build Network** refuses a cluster cure without it. |

**Build Network** then:
- prepares the molecules and packs the mixture here;
- writes the bond/react cure as a job bundle in `bundles/`, with a README naming the allocation, the projected cost
  and the commands (Chapter 8). It connects nowhere.

When the results are back, **Jobs › Import Results** (or `molforge import-cure PROJECT JOB`) reads the cured network
and makes it the current box.

## 6.6 Reactions defined by picking atoms

For a chemistry the recipes do not cover:
1. Choose **Defined by picking the reacting atoms** and give the two molecules' SMILES.
2. Press **Pick Atoms…**. The two molecules appear side by side in 3D.
3. Click, step by step:
   1. the atom of the first molecule that forms the new bond;
   2. the atom of the second molecule that forms it;
   3. the atom bonded to the second whose bond breaks (for an epoxide, the ring oxygen), or **Skip**;
   4. the hydrogen of the first molecule that moves, or **Skip**;
   5. the atom of the second molecule it moves to.

![Picking the reacting atoms](img/nw-03-pick.png)

| | Control | What it does |
|---|---|---|
| 1 | **The step** | Which atom to click next, and in which molecule. |
| 2 | **The view** | The two molecules side by side; click an atom to pick it. The list (6) names each pick. |
| 3 | **React again at the same atom** | Also writes the second reaction at the first atom (below). |
| 4 | **Start Over** | Clears every pick. |
| 5 | **Skip** | Passes over an optional step (the breaking bond, the moving hydrogen). |
| 6 | **The list** | What you picked so far, then the reactions it gives. |
| 7 | **Use Reaction** | Finishes; enabled once the picks make a reaction. |

**What MolForge writes from the picks:**
- **The reaction.** It describes each picked atom by element, connections, hydrogens and ring membership, which is
  what tells a primary amine from a secondary one, or an epoxide CH₂ from any other CH₂.
- **A second reaction** (**React again at the same atom**, on by default), when the moving hydrogen leaves the first
  atom with another hydrogen: the next reaction at the same atom, the way a primary amine reacts twice.

Picking butylamine's N, glycidyl methyl ether's CH₂, its ring oxygen and an amine hydrogen gives exactly the
built-in epoxy–amine reactions. As for every recipe, types and charges come from the real adducts (§6.3).

## 6.7 Exchange reactions (vitrimers)

A recipe with exchange reactions makes a network whose crosslinks can swap partners. An exchange is a reaction like
the cure's, with templates from typed and charged models:
- **Associative** exchanges rearrange bonds but keep the count of each kind.
- **A dissociative one** (Diels–Alder) runs a forward and a retro reaction. The number of crosslinks then changes,
  and what is conserved is the atoms, the charge and the balance of the counts.

**Where they run.** Exchange runs with fix bond/react, on the cure's templates. They run in the property protocols
of Chapter 7, as holds with exchange on:
- step-strain relaxation (exchange off against on);
- the exchange rate against temperature;
- welding.

**Rates are accelerated simulation rates.**
- **When an exchange happens:** when the two initiators come within the cutoff, with a probability per attempt that
  you set (**prob**, 0.01 by default; at most 0.01 for one-step exchanges, see below).
- **Why it is faster than real:** real exchange takes seconds, MD reaches nanoseconds, so a high probability per
  encounter and a temperature well above use make exchange happen at all.
- **How it is labelled:** every result says so. The exchange-rate analysis marks the temperatures above 480 K as
  accelerated.
- **The time mapping:** where the project has a measured relaxation time and activation energy
  (`system/references.json`, with sources), the analysis also says how much faster than the material the run was.

**What every exchange hold is checked for (network conservation):**
- the dynamic bonds before and after, and the fraction exchanged;
- the total bond count, the count of every atom type, and the net charge;
- the number of molecules and the largest molecule's share.

For an associative exchange, everything but the exchanged fraction must be unchanged. **Analyze › Network
Conservation Report** lists the result of every exchange hold of the project, by mechanism.

**Barriers from QM.** For chemistries where an activation energy would anchor the probability, `molforge
barriers-export` writes the QM workflow for model reactions as cluster bundles, and `barriers-import` reads the
results back. It covers silyl ether, siloxane and dioxaborolane exchange, with both disputed pathways where the
literature disagrees.

### Dioxaborolane vitrimers

Dioxaborolane networks (Röttger et al., *Science* **356**, 62 (2017)) are built from a polymer with pendant
dioxaborolanes and a bis-dioxaborolane crosslinker. They cure and exchange by the same reaction, dioxaborolane
metathesis: two rings swap their diols. In the cure each swap ties a crosslinker to a chain and releases a small
dioxaborolane (2-phenyl-4-methyl-1,3,2-dioxaborolane), which MolForge removes, as the paper does by distilling it.

Boron uses the fitted b3 terms (§4.9). MolForge ships an accepted set; every typing that uses it states that its
ring-vibration check failed. A boron set you fit and accept in the project takes its place. Then:

```
molforge dioxaborolane-network pmma_v1 --cluster mycluster --account hpc_alloc_B
```

builds the PMMA network of the paper's V1 sample by default: 8 chains of 153 units (117 MMA, 36 with a pendant
dioxaborolane, Mn 22 kg/mol) and 16 crosslinkers (2.2 wt %), about 27,000 atoms. Change `--chains`, `--units`,
`--pendant-fraction` and `--crosslinkers` for another composition. The chains are typed from their oligomers
(Chapter 5), packed dilute, and the cure goes to the cluster as one bundle: NPT at 1 atm and `--cure-temperature`
(500 K) for `--compress-ps` to compress the box, then the metathesis cure to `--target`. Read it back with
`molforge import-cure`; the released dioxaborolane is removed on import.

**Options.** `--charges gasteiger` gives a quick preview without RESP. For exchange rates on the cured network, set the
Exchange rate protocol's **Ea_kJ_mol** to the measured activation energy, 15.9 kJ/mol (the paper's small-molecule
kinetics, SI fig. S6), so the probability follows it with temperature (§7.8); the QM barrier (`barriers-import`) is
reported beside it.

**Replica networks.** `molforge dioxaborolane-network pmma_v1 --replica 2 --cluster mycluster --account hpc_alloc_B`
builds and exports the cure of replica 2's network: the same composition with the sequence, packing and cure seeds
shifted by 1. Property protocols with replicas use these networks (§7.8). In the window, the **Replica networks** card exports them.

**Reading an exchange hold.** The event count and the exchanged fraction measure different things. Two rings that
have just swapped diols are still in contact, so they often swap back at the next reaction check. These events count,
but the net exchange is zero. In a 20 ps test hold at 480 K on a small network there were 254 events and an exchanged
fraction of 0.000. Use the exchanged fraction (and stress relaxation) as the measure of exchange, and run holds long
enough for exchanged partners to move apart (nanoseconds).

**Limits on one-step exchanges.** A one-step exchange makes its new bonds where the old ones were, so they start
stretched, and the two groups are still in contact afterwards, so they can swap straight back. Two settings keep a
hold stable:
- **A probability limit (every one-step exchange).** The probability per attempt may not exceed 0.01 (attempts every
  10 steps, 100 stabilisation steps), so a site in contact fires at most about once per ps. MolForge refuses an export
  or a pilot above it, with the reason. With an activation energy, set **prob** 0.01 and **T_ref** at your hottest
  temperature; the cooler ones get less. Diels–Alder (dissociative) is not limited.
- **A contact condition (dioxaborolane).** The dioxaborolane swap moves four B–O bonds at once, so each boron must
  also be within 3.65 Å of an oxygen of the other ring (stage 0's reactant complexes) before it can fire.

At probability 1, a melt-density V1 network overheated by 120 K in 50 ps and its pressure reached 5×10⁵ atm. Only the
dioxaborolane has been checked in a real hold so far: before the first hold of another chemistry, run a 20 ps hold
here and check the temperature, the pressure and the length of the new bonds.

## 6.8 Welding

**Form › Weld stack** builds the system the **Welding** protocol (Chapter 7) runs on:

![Form › Weld stack](img/nw-05-weld-form.png)

| | Field | What changes |
|---|---|---|
| 1 | **Epoxy count per slab** | The counts are now per slab: each slab gets this many. |
| 2 | **Amine count per slab** | The same for the second monomer. |
| 3 | **Form** | **Weld stack**. |
| 4 | **Engine** | Set to fix bond/react and locked: the walls need it. |
| 5 | **Run the cure** | Set to here and locked: the first stack is cured on this computer (the replicas' stacks can go to a cluster, below). |

**Build Network** then:
1. **Two slabs.** Two slabs of the counts you give (the counts become *per slab*) are packed and cured, each on its
   own between repulsive walls, so no bond is cut and both faces are free surfaces.
2. **The stack.** They are stacked in a box that is periodic in all three directions, with a 3 Å gap that the
   protocol's equilibration closes. That gives two interfaces: A's top against B's bottom, and B's top against A's
   bottom through the boundary.
3. **The record.** Slab A keeps atom IDs 1 to n_A, and the stack records n_A, so every later dump splits into the
   two slabs by ID.

The first stack is cured here. The replicas' stacks are built by **Replica networks** on the Protocol page, here or
as cluster bundles.

## 6.9 Checks

- **During preparation:**
  - every model must match its monomer's site;
  - every reaction's template must be unambiguous (one state of the neighbourhood per template);
  - the type set must be closed.
- **After a cure:**
  - LAMMPS's angles, dihedrals and impropers are rebuilt from the bonds with the fixed type set;
  - the atom count must match the mixture;
  - each reaction's charge offset is reported, and large ones flagged.
- **After every exchange hold:** network conservation (§6.7).
- **For a property:** replicas of a crosslinked system build their own networks by default, because the spread
  between networks is larger than between velocity seeds (Chapter 8).

## 6.10 Files

```
structures/react_models/      the typed and charged monomers, models and adducts (RESP kept)
system/data.network           the cured network
system/data.network.units     each atom's precursor molecule (after a cure, LAMMPS's mol holds the networks)
bundles/<job id>/             a cure bundle for a cluster
system/networks/net<k>/       replica networks for property protocols
```

The `.units` file is what Analyze's network modifiers and `mol0` column read (Chapter 9).

## 6.11 In the window and on the command line

`molforge crosslink` builds an epoxy–amine network from a terminal. The other recipes, picked reactions and the weld
stack are in the window only.

| In the window | On the command line |
|---|---|
| **Reaction** Epoxy resin + amine hardener, **Epoxy**, **Amine** | `molforge crosslink mynet --epoxy "SMILES" --amine "SMILES" --n-epoxy 40 --n-amine 20` |
| **Epoxy model**, **Amine model** | `--epoxy-model "COCC1CO1" --amine-model "CCCCN"` |
| **Packing density**, **Target conversion**, **Longest cure** | `--density 1.0 --target 0.9 --max-ps 200` |
| the cure temperature (500 K) | `--cure-temperature 500` (the command line only) |
| **Engine** | `--engine bond/react` or `--engine loop` |
| **Charges** | `--charges resp` (the default) or `--charges gasteiger` (a preview only) |
| **Run the cure** a cluster, **Partition**, **GPUs**, **Wall time**, **Account** | `--cluster mycluster --partition workq --gpus 0 --walltime 120 --account hpc_alloc_A` |
| **Jobs › Import Results** on a cure bundle | `molforge import-cure mynet JOB_ID` |
| **Protocol › Create Density Protocol** after the cure | written by `crosslink` itself (`--temperature`, `--npt-ps`) |
| **Reaction** with exchange, **Defined by picking…**, **Form › Weld stack** | the window only |
| (none) | `molforge barriers-export`, `barriers-import`, `barriers-followup` (§6.7) |

`molforge crosslink --help` lists every option; [Chapter 11](11-command-line.md#molforge-crosslink) has them with
examples. With `--cluster`, `--account` is required, and MolForge checks it before any work starts: every job
script names the allocation it charges.
