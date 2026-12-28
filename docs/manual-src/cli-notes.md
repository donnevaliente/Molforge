# Notes for the command-line reference

This file is not a manual page. `scripts/cli_reference.py` reads it and writes `docs/manual/11-command-line.md`: for
every command it takes the definition, usage and option table from MolForge itself, then appends the section below
whose heading is the command (`## slice`, `## cluster add`). Every command needs a section; the test
`tests/test_manual_reference.py` fails when one is missing or the chapter is out of date. After editing, run

    .venv\Scripts\python.exe scripts\cli_reference.py


## uff-scaling-check

A box that mixes UFF and GAFF2 molecules runs with GAFF2's 1-4 scaling, since LAMMPS has one `special_bonds` per
box. This command measures what that does to one UFF molecule. RDKit embeds and minimises its conformers, and
LAMMPS gives each one's energy with the molecule's charges under UFF's full 1-4 pairs and under GAFF2's scaling. The
table lists each conformer's energy above the lowest under both, and the shift between them. The summary says
whether the shift is well below, near or above RT at 298 K. `scaling_check.json` keeps every number.

```
molforge uff-scaling-check hmdso_box/structures/hmdso.cjson
molforge uff-scaling-check tmb_box/structures/tmb.cjson --conformers 50 --out tmb_scaling
```

## doctor

Run it first on a new computer, and again whenever a run fails with "not found". It prints one line per program
(a tick, the path and the version), then what the local LAMMPS build contains: its version, whether it was built
with exceptions and MPI, the GPU package's API, and a yes/no list of the packages MolForge uses (MOLECULE, KSPACE,
REACTION, EXTRA-MOLECULE…).

```
molforge doctor
```

Variations:
- `molforge tools status` gives the same programs with their licences and how MolForge gets each one; use it when
  you want to install what is missing.
- To make MolForge use a LAMMPS that is not on PATH, set `MOLFORGE_LAMMPS` to the program's full path before running
  `doctor` (in PowerShell: `$env:MOLFORGE_LAMMPS = "C:\LAMMPS\bin\lmp.exe"`).

## new

Creates the folder with MolForge's sub-folders (`structures`, `system`, `forcefield`, `protocol`, `jobs`,
`analysis`, `results`, `.molforge`), a `molforge.toml` and a git repository (when git is installed). Most other commands create the project themselves when the
folder does not exist yet, so `new` is only needed when you want an empty project to open in the window.

```
molforge new C:\MolForge\projects\ethanol_density
```

Variations:
- An existing folder that is not empty is accepted: its files are left as they are.
- In the window, **File › New Project…** does the same.

## slice

The whole Chapter 1 path in one command: build or read the molecule, assign GAFF2 types (or another force field's,
`--forcefield`), compute charges, pack the
box with Packmol, write the density protocol (minimise, NVT, NPT) and, unless `--no-run`, run it here and plot the
density. Its name comes from "a vertical slice through MolForge".

Examples:

```
# ethanol, 200 molecules, RESP charges, run on the GPU
molforge slice ethanol_box --smiles CCO --name ethanol --count 200

# hexamethyldisiloxane, which GAFF2 cannot type: UFF types and parameters (RDKit), RESP charges
molforge slice hmdso_box --smiles "C[Si](C)(C)O[Si](C)(C)C" --name hmdso --forcefield uff

# write everything but do not run (inspect or edit the files first, then `molforge run`)
molforge slice ethanol_box --smiles CCO --name ethanol --no-run

# a quick preview on a laptop: Gasteiger charges, short stages, serial LAMMPS
molforge slice preview --smiles CCO --charges gasteiger --nvt-ps 2 --npt-ps 5 --accel cpu --threads 2
```

Variations:
- **From a file instead of SMILES:** `--structure caffeine.mol2`. Files whose bond orders come from the geometry
  (XYZ, PDB without CONECT orders, QM outputs) need the total charge: `--structure ion.xyz --charge -1`.
- **A mixture:** repeat `--species SMILES-or-file:COUNT`; `tip3p:COUNT` adds rigid TIP3P water.
  `molforge slice mix --species CCO:100 --species tip3p:400 --density 0.85`.
- **Other conditions:** `--temperature 350 --pressure 1 --npt-ps 200`.
- **Cheaper RESP:** `--resp-hf-window 0` fits only xtb's best conformer; `--max-qm-minutes 30` stops before any HF
  calculation estimated to take longer (exit code 4; then use `molforge qm-bundle`).
- **CHELPG** instead of RESP: `--charges chelpg`.
- **Missing GAFF2 parameters:** typing stops with exit code 2 and names them. `--allow-analogs` accepts parmchk2's
  estimates (penalty > 0, labelled in the parameter file); `--strict-equivalents` refuses even the penalty-0
  equivalences.
- **Dispersion:** `--dispersion pppm/disp` for interfaces and slabs, `cut` for a plain cutoff (see §7.5).
- **Hardware:** `--accel gpu` (the GPU package), `omp` (OpenMP with `--threads`) or `cpu` (serial).

See Chapter 1 for the same steps in the window.

## import

Reads any structure file MolForge understands and prints the import report: what was read, how bonds and bond
orders were found, the formal charges, and anything it had to assume. Without `--directory` nothing is written.

```
# only look at the report
molforge import ligand.pdb

# make the file the project's molecule
molforge import ligand.pdb --directory myproj --name ligand
```

Variations:
- **A geometry without bond orders** (XYZ, a QM output): give the charge, `--charge 1`. Without it MolForge assumes 0
  and says so; with `--directory` it then stops with exit code 3 and writes nothing, so a script notices.
- **Hydrogens missing** (a crystal structure): `--add-h` (Open Babel).
- **One molecule out of several** (a multi-molecule SDF, a PDB with a solvent): `--molecule 2`.
- **A drawing saved from a sketcher** (a 2D MOL or SDF from Ketcher, ChemDraw, MarvinSketch): read as the window's
  sketcher reads it (§3.3): hydrogens added from the valences, 3D coordinates (ETKDG v3, then MMFF94), the drawn
  stereochemistry kept and checked. `molforge import drawing.mol --directory myproj`.

## crystal

Reads a crystal (CIF, POSCAR/CONTCAR, extended XYZ) and prints its report: formula, space group (spglib), cell,
density, the kind of crystal (molecular, ionic, chain, layered, framework) and, for a molecular crystal, its distinct
molecules with their SMILES. The window's **Build › Crystal…** (§3.9). Without `--directory` nothing is written.

```
# the report
molforge crystal urea.cif

# a 3 x 3 x 4 supercell of a molecular crystal as the project's box: each distinct molecule typed once (GAFF2, RESP),
# every copy put back at its place, an NPT protocol whose barostat relaxes each cell length (aniso)
molforge crystal urea.cif --supercell 3,3,4 --directory urea_crystal
```

Variations:
- **An orthogonal cell from an oblique one**: `--orthogonal` lists the near-orthogonal supercells (up to 8 cells)
  with their strain and uses the best; `--max-strain 0.01` accepts at most 1 %. Molecules move rigidly.
- **A general supercell**: `--matrix 1,0,0/1,2,0/0,0,1` (rows are the new a, b, c in the old ones).
- **The standard cells**: `--cell conventional` or `--cell primitive`.
- **Partly occupied sites**: `--keep A` (the CIF's disorder group); without it the reader lists them and stops.
- **A solid that is not molecular** with `--directory` becomes the project's molecule untyped: GAFF2 does not cover
  it; give it a force field that does (Force Field page), then **Build › Use Structure as Box**.
- **Analog parameters**: `--allow-analogs` (urea needs one, an improper, labelled in the parameter file).

## cleave

Lists the distinct terminations of a surface (h k l) and builds the slab of the one chosen, with vacuum above it. The
window's **Build › Cleave Surface…** (§3.9). Molecular crystals are cut between whole molecules (what each cut costs:
hydrogen bonds and close contacts per nm², the gap between the faces); other solids through pymatgen (bonds cut per
nm² per face). Each termination says whether the slab is symmetric, polar (its dipole along the normal per nm²) and
stoichiometric, and which atoms are on each face.

```
# only the terminations
molforge cleave quartz.cif --hkl 0001 --list

# termination 1, three periods thick, the surface cell repeated 2 x 2, 30 Å of vacuum, as the project's molecule
molforge cleave quartz.cif --hkl 0001 --termination 1 --layers 3 --repeats 2,2 --directory quartz_surface
```

Variations:
- **A polar surface** (NaCl (111)): a symmetric slab would be charged and is refused; `--asymmetric` builds the
  polar slab with its dipole stated.
- **An oblique surface lattice**: a rectangular surface supercell is used when an exact one exists (`--no-rectangular`
  keeps the oblique cell; `--max-strain 0.01` accepts up to 1 % to make it rectangular).
- **A molecular crystal** with `--directory`: the slab's molecules are typed per species (`--charges`,
  `--allow-analogs`), ready for **Build › Build Interface…**.

## morphology

Predicts the habit a crystal grows in by BFDH (ADR-0048): each face's growth rate is taken as 1/d_eff, where d_eff
is its interplanar spacing after the space group's reflection conditions. A face whose reflection is systematically
absent takes the spacing of its first allowed multiple: urea's (100) uses (200), because of its 2₁ axis along a.
The habit is the Wulff shape of those rates. The report lists each face family with its multiplicity, d(hkl), the
order n, d_eff and its share of the surface, then the aspect ratio. BFDH uses geometry only, so no force field is
needed. It often gets right which faces appear, but less often their sizes in hydrogen-bonded crystals.
With `--attachment`, the molecules are typed with GAFF2 (as for `molforge crystal --directory`) and the crystal is
relaxed with the force field at 0 K: cell and positions, with the strain against the CIF reported and a warning
above 2 %. Each face family's slice of thickness d_eff is then cut at every whole-molecule cut. Its attachment energy
is E_att = E_latt − E_slice (Hartman and Bennema 1980), from LAMMPS single points with a 12 Å pair cutoff and no
tail correction. Each slice sits in a tall periodic cell with the Yeh–Berkowitz dipole term. The cut with the
smallest |E_att| sets the face's growth rate (as in HABIT); the other cuts are listed. Everything runs on this PC in
seconds to minutes.

```
# urea: {110}, {101} and {001}, with the report, the shape (OBJ) and a picture (PNG) beside the CIF
molforge morphology urea.cif

# more faces, and the files in their own folder
molforge morphology quartz.cif --max-families 25 --d-fraction 0.25 --out quartz_habit

# BFDH and the attachment-energy habit, GAFF2 with RESP charges
molforge morphology urea.cif --attachment --allow-analogs --out urea_habit
```

Variations:
- **Indices in another cell**: `--cell conventional` or `--cell primitive`. Indices refer to the cell used.
- **A shape that does not close** (too few faces in a low-symmetry crystal): raise `--max-families` or lower
  `--d-fraction`.

## stack

Stacks two or more slabs along z (the window's **Build › Stack Layers…**, §3.9). The slabs' lateral cells are
matched by surface supercells: each match lists, per slab, its supercell and the strain that makes it fit the first
slab's (rotation in the plane is free). The first slab keeps its cell; the others are strained onto it, molecules
moving rigidly. A slab cleaved from a molecular crystal and typed per species stays typed; other slabs come untyped,
and the stack is then typed as a whole.

```
# two slabs saved by molforge cleave --directory, bottom first (quoted: the names have brackets): list the
# matches within 3 % strain and 16 surface cells per slab
molforge stack "graphite/structures/graphite_(001)_slab.cjson" "nacl/structures/nacl_(100)_slab.cjson" --max-strain 0.03 --max-cells 16 --list

# the first match, 3.4 Å between the slabs, 30 Å of vacuum, as a project's molecule
molforge stack "graphite/structures/graphite_(001)_slab.cjson" "nacl/structures/nacl_(100)_slab.cjson" --max-strain 0.03 --max-cells 16 --gap 3.4 --directory stack
```

Variations:
- **More than two slabs**: give them bottom first; `--gap` once for every gap, or once per gap.
- **No match**: raise `--max-strain` (the strain is applied to the slab, so keep it small) or `--max-cells`.
- **Which slab keeps its cell**: the first. Put the stiffer one first (graphite here), so the softer one takes the
  strain.

## xrd

The powder pattern of a crystal file (CIF, POSCAR, extended XYZ) (ADR-0038, ADR-0055), from MolForge's kinematic sum
over every reflection (it gives pymatgen's intensities when no option below is used). X-ray or neutron
(`--radiation neutron`, with `--deuterate` for H as D). The peaks are pseudo-Voigt (`--eta`) of a constant instrumental
width (`--fwhm`) or Caglioti's U, V, W (`--caglioti`). Crystallite size (`--size`) and microstrain (`--strain`)
broadening are added in quadrature. Options for a real sample:
- `--ka2`: the Kα2 line
- `--b` or `--b-from-cif`: Debye–Waller factors
- `--preferred` with `--md-r`: March–Dollase preferred orientation
- `--zero-shift`

It prints the strongest peaks with 2θ, d, hkl and multiplicity, and writes the peak list, the profile and a figure.

`--compare` draws a second crystal (the force field's relaxed cell, a polymorph) and lists each peak's shift by hkl.
`--measured` overlays a two-column pattern (2θ, intensity) after least-squares scaling, with R_wp over the shared range.
With it:
- `--refine` fits the cell to the measured peak positions within the crystal system, with a zero shift (positions
  only, not Rietveld).
- `--size-strain` gives Williamson–Hall size and strain from the measured widths, after removing the instrumental width.

The window's Analyze › **Powder Pattern…** does the same interactively (§9).

```
# cellulose Iβ with Cu Kα1, 5–40° 2θ, 0.1° peaks
molforge xrd cellulose_ib.cif --two-theta 5,40

# a lab pattern: Kα1 + Kα2, Caglioti widths, B factors from the CIF, plates along (0 0 1)
molforge xrd sample.cif --ka2 --caglioti 0.01,-0.005,0.004 --b-from-cif --preferred "0 0 1" --md-r 0.8

# the force field's relaxed cell against the CIF, and the cell refined to a measured pattern
molforge xrd cellulose_ib.cif --compare relaxed.cif --measured measured.xy --refine --size-strain

# neutrons, deuterated
molforge xrd sample.cif --radiation neutron --deuterate --wavelength 1.5
```

## fibre

The diffraction picture of an oriented sample on a flat detector (ADR-0055 C4): fibres, drawn films, a stretched
rubber's crystals. The crystal's direction `--axis` [u v w] (for a polymer crystal, usually its chain axis) lies
along the fibre, which stands vertical on the detector. The crystallites are spun at random about it and tilted
from it by a Gaussian spread `--spread` σ.
- **What you see:** reflections perpendicular to the axis (ψ = 90°) as arcs on the equator, along it (ψ = 0°) on the
  meridian, the rest at their own azimuth. The arcs widen as σ grows; a large σ gives the powder rings.
- **The Ewald sphere is exact:** a reflection close to the axis needs a tilt of at least θ to appear, so a
  well-aligned fibre loses it from the meridian. Tilting the sample, as on a real diffractometer, isn't modelled.
- **Intensities:** each reflection keeps its powder intensity (form factors, B, Lorentz–polarisation), spread over
  its ring by the orientation. Summed around a ring, the fibre pattern gives the powder pattern.
- **Herman's orientation factor** of the spread, ⟨3 cos² β − 1⟩/2 (1 aligned, 0 random), is printed, so a spread can
  be set from a measured Herman factor.
- **Output:** the detector picture (√ intensity, PNG and SVG), the equator, meridian and 45° cuts, and every
  reflection with its 2θ and ψ.

```
# cellulose Iβ fibre, chain axis c, σ 8°
molforge fibre cellulose_ib.cif --axis "0 0 1" --spread 8 --two-theta 5,40
# broader peaks for small crystallites (5 nm), molybdenum radiation
molforge fibre cellulose_ib.cif --spread 15 --size 5 --wavelength MoKa --two-theta 3,25
```

**From an MD box.** Give a run folder or a LAMMPS data file instead of a CIF, and the pattern comes from the
atoms themselves: a stretched network, a drawn melt, an MD crystal. Here `--axis` is a lab direction in the box
(x y z), for a tensile run the stretch axis. The intensity is computed on the box's own reciprocal lattice and
binned by |q| and by the angle to the axis, and the sample is taken as spun about the axis, as a fibre is.
- **The halo's direction:** ⟨P2⟩ of the strongest q range (0 isotropic, −0.5 all on the equator), the
  equator/meridian ratio, and where the halo peaks along each. Chains aligned with the axis scatter sideways, so
  their halo moves to the equator.
- **Frames:** `--frames start:stop:every` picks the frames to average; `-20:` is the last 20. A box that changes shape gets each frame's own
  k-vectors.
- **Resolution:** `--q-step` (default 0.05 Å⁻¹) sets the |q| bins. Nothing below 2π over the box's widest plane
  spacing exists in the box, and a small box has few k-vectors per bin. Empty angle bins are filled only from
  neighbours at most two bins away.
- **Single frames are noisy.** In an amorphous box the halo's peak moves by about ±0.1 Å⁻¹ from frame to frame, so
  average several frames before reading a shift from a stretch.

```
# a tensile run stretched along x: last 20 frames
molforge fibre runs/tensile_x --axis "1 0 0" --frames -20:
# an MD crystal, chain axis z
molforge fibre lattice_end.data --two-theta 10,40 --q-step 0.02
```

## debye

The scattering of a finite object, with no periodic cell (ADR-0055 C3): a nanoparticle, a cluster, a molecule, a
single chain or a nanotube. The Debye equation, I(q) = Σ_i Σ_j w_i w_j sin(q r_ij)/(q r_ij), averages over every
orientation exactly; MolForge sums it through each element pair's distance histogram (`--bin-width`, 0.005 Å).
- **Input:** any structure file MolForge reads. Give a crystal with `--sphere D` (nm) for a spherical nanoparticle
  cut from it. Its peaks sit at the Bragg angles and broaden with size, with the small fringes of a finite crystal
  beside them.
- **Output:** the intensity per atom against q, and against 2θ with the X-ray polarisation factor (no Lorentz
  factor, absorption or Compton scattering); the curve's maxima are printed.
- **Thermal motion:** `--b-iso` damps the pair terms by exp(−B q²/8π²).
- **Size:** up to 60,000 atoms (about a minute); the work grows as N².
- **The object must be whole:** a molecule split across a periodic box scatters as two pieces. Unwrap it first.

```
# a 5 nm silicon particle
molforge debye si.cif --sphere 5 --two-theta 20,80
# a molecule, neutrons, against q
molforge debye c60.xyz --q-range 0.2,10 --radiation neutron
```

## frames

A run's frames for a fine-tune (ADR-0050), as extended XYZ, picked by a rule: `count` (N evenly spaced, the default
100), `every` (every Nth) or `random` (N frames drawn with `--seed`; the same seed gives the same frames), from the
frames in `--frames start:stop`. Each frame's info line has `charge` and `spin` (the keys fairchem reads), the run,
frame, timestep, time and the potential that made it. A `.json` record beside the file lists the rule and the frames.
Charge, spin and task come from the run's fairchem chain when it has one; otherwise give them, or 0 and 1 are
written and labelled as defaults. No energies or forces are written: the frames are for labelling.

```
# 200 frames evenly spaced, skipping the first 100 saved frames
molforge frames uma/results/<job> --count 200 --frames 100:

# every 20th frame of a GAFF2 run of an anion, charge and spin given
molforge frames ions/jobs/<job> --rule every --every 20 --charge -1 --spin 1
```

## nve-drift

Energy conservation in an NVE stage (§7.3): the drift of the total energy per atom (the slope of TotEng against
time, meV/atom/ps), its RMS fluctuation about that line, and the kinetic energy's RMS for scale. It reads the log of
the NVE stage of a chained ML run, else `log.lammps`; `--log` names another. The atom count comes from the job's
data file, or `--atoms`. `--skip` leaves out the first ps.

```
# the NVE stage of a UMA gate job, first 0.5 ps left out
molforge nve-drift uma_gate/results/<job> --skip 0.5
```

## sq

The total structure factor S(q) of a box, Faber–Ziman normalised, X-ray or neutron weighted (with `--deuterate` for
hydrogen), each element pair's share of S(q) − 1, and the reduced pair distribution function G(r) (ADR-0038), as
Analyze's **Scattering** modifier computes them. The default route sums exactly on the box's own reciprocal lattice;
`--route rdf` transforms the partial g(r) with a Lorch window instead. q below 2π/L of the box is not reported. The
target is a job folder with a trajectory, or a LAMMPS data file (one frame); a job that saved no frames is refused,
so that its input structure is never analysed by mistake.

```
# X-ray S(q) of a stored network, to 20 Å⁻¹
molforge sq epoxy/system/data.network

# neutron S(q) of a trajectory, every 5th frame, hydrogen as deuterium
molforge sq water/jobs/<job> --radiation neutron --deuterate --frames ::5
```

## sorption

An adsorption isotherm by grand-canonical Monte Carlo (ADR-0039): LAMMPS `fix gcmc` on a rigid host, with no time
integration, the gas's fugacity from Peng–Robinson. The host is any crystal file, repeated until each width is twice
the cutoff, with a framework model: `trappe-zeo` (TraPPE-zeo, Bai et al. 2013, Table 2, for all-silica zeolites) or a
JSON file of per-element ε/k_B, σ and charge with its source. The gas is TraPPE CH₄, CO₂ or N₂. Each pressure gives the
absolute loading (molecules per cell, mol/kg) with its block-averaged SE and a drift check, the isosteric heat by the
fluctuation formula, and the acceptance rates; replicas are combined, and `isotherm.csv` names every source. With
`--pore-volume` (from `molforge henry --sorbate he`) the excess loading is given too. It also draws `isotherm.png` and `.svg`, with SE bars and any `--reference` isotherms (a CSV of `P_bar` and `mol_per_kg`, `per_cell` or `density_mol_L`, with a `# label:` line) as open markers. `--box` runs the gas alone in a
cubic box, to compare the gas model's density with Peng–Robinson.

With `--bundle`, the runs are not started here: a short pilot at the highest pressure times one run, and the one-core
runs are packed into 32-, 16- or 8-core jobs on the `single` partition, showing the SUs they hold; copy the bundle to
the cluster, submit it, copy the results back and read them with `molforge sorption-import`.

```
# CO2 in silicalite-1 at 305 K, three replicas per pressure, here
molforge sorption runs --framework MFI.cif --model trappe-zeo --sorbate co2 --T 305 --pressures 0.1,1,5,10,20 --replicas 3

# the same as a cluster bundle charged to an allocation
molforge sorption runs --framework MFI.cif --model trappe-zeo --sorbate co2 --T 305 --pressures 0.1,1,5,10,20 --replicas 3 --bundle --cluster mycluster --account hpc_alloc_A

# TraPPE CO2 as a bulk gas in a 30 Å box, against Peng-Robinson
molforge sorption runs --box 30 --sorbate co2 --T 300 --pressures 1,10,20,30
```

## sorption-import

Reads a sorption bundle copied back into `<folder>/results/<id>/`: every run's loading, SE, drift check and
acceptance, the isotherm with replicas combined (or, for `--box` runs, the gas density beside Peng–Robinson),
`isotherm.csv` and the figure. Runs that failed are named with the reason; a run stopped by the wall-time limit is
kept, and labelled, when at least half its samples were written.

```
molforge sorption-import runs sorption-20261211-101500

# with measured points beside it
molforge sorption-import runs sorption-20261211-101500 --reference measured_305K.csv
```

## sorption-continue

Carries returned GCMC runs on, for points that had not settled: each run starts from its final configuration (or its
last checkpoint, written every 5000 steps) with a new seed, and its earlier samples are kept in front of the new ones,
so the equilibration start is found over the whole history. By default it takes every replica of each pressure where
any replica failed the drift check. The wall time comes from the runs' own cluster logs. Import the bundle first;
runs from older versions wrote no final configuration and cannot be continued.

```
molforge sorption-continue runs sorption-20261212-101500 --steps 20000 --cluster mycluster --account hpc_alloc_A

# chosen runs only
molforge sorption-continue runs sorption-20261212-101500 --runs p05_r1,p05_r2 --cluster mycluster --account hpc_alloc_A
```

## sorption-sitemap

Where the sorbate sits (ADR-0039 §7): each molecule's centre from the runs at one pressure, folded into one unit cell
and copied by the crystal's symmetry (found from the framework), as a smoothed density. Per pressure it writes a cube
file with the framework (VMD, OVITO), the densest sites as CSV (fractional position, multiplicity, molecules within
1.5 Å per unit cell) and projections along a, b and c (PNG and SVG), into `<folder>/sitemap`. Runs save 200
configurations each; runs from older versions give only their final configuration and last checkpoint.

```
molforge sorption-sitemap runs/results/sorption-20261212-101500

# one pressure, a finer grid
molforge sorption-sitemap runs/results/sorption-20261212-101500 --pressure 1 --spacing 0.3
```

## water-mu

TIP3P's own saturated chemical potential at a temperature (ADR-0039 caution 3): the reference a relative humidity is
measured against, since TIP3P's vapour pressure is not water's. One molecule is decoupled from its liquid in 22
windows, its charges first and then its Lennard-Jones by a soft core, with BAR between neighbouring windows. Each
window and replica is one core in a cluster bundle; a 1000-step pilot here sizes the jobs (`--ms-per-step` skips it).
The pair settings are GAFF's (10 Å, tail correction, PPPM), the same as the uptake runs'.

```
molforge water-mu runs --T 298 --replicas 2 --cluster mycluster --account hpc_alloc_B
```

## water-mu-import

Reads a returned water-mu bundle: μ_ex (BAR over all replicas, its SE from replica and time blocks), the liquid
density, and the saturation fugacity f_sat = ρ k_B T exp(βμ_ex) with the relative SE it gives a humidity. Writes
`water_mu_<T>K.json` in the bundle; any window that did not finish is named and the result refused.

```
molforge water-mu-import runs sorption-20261212-164010
```

## water-uptake

Water uptake of flexible hosts (ADR-0039 §6): for each host (a cured network's data file and its parameter include)
and each water fugacity, one run that equilibrates the dry host by NPT, then inserts and deletes rigid TIP3P with
`fix gcmc` while NPT MD lets the host swell. Each run is one core; the bundle names its allocation and SUs. Give
the host's one-core MD speed on the cluster (`--ms-per-step`, e.g. from an earlier run's log); the attempts are
counted on top. Humidities are attached on import, from TIP3P's own saturation fugacity.

```
molforge water-uptake runs --data net1/data.network --params net1/network.params --data net2/data.network --params net2/network.params --ms-per-step 12 --cluster mycluster --account hpc_alloc_B
```

## water-uptake-import

Reads a returned water-uptake bundle: per run the water molecules, wt % and mmol/g of the dry host, the swelling
against the same run's dry volume, the drift check and the acceptance; per fugacity the mean over the hosts. With
`--water-mu` (the `water_mu_<T>K.json` of water-mu-import) each fugacity gets its humidity and the uptake is
interpolated at 30, 60 and 90 %, with f_sat's SE carried in. Writes `uptake_results.json` and the isotherm figure.

```
molforge water-uptake-import runs sorption-20261213-101500 --water-mu water/results/sorption-20261212-164010/water_mu_298K.json
```

## water-uptake-continue

Carries returned water-uptake runs on when their water count is still rising. Each run starts again from its final
configuration (its waters, the anchor water and the velocities), with a new seed and no second dry NPT. Its dry
volume and earlier samples come along, so the swelling keeps its reference and the production start is found over
the whole history. By default every host at a fugacity where any host drifts is continued, so the hosts stay the
same length. The wall time comes from the runs' own cluster logs. Import the new bundle with water-uptake-import.

```
molforge water-uptake-continue runs sorption-20261213-101500 --production-ps 4000 --cluster mycluster --account hpc_alloc_A
```

## gas-transport

Gas solubility, diffusion and permeability in a polymer (ADR-0047). For each replica box (an equilibrated
polymer's data file, its parameter include and the input that ran it), rigid TraPPE gas molecules (10 of each gas
by default) are placed at random at least 2.2 Å from any atom, and the box runs NVT. The gases' positions give D.
Before the gases go in, the polymer alone runs NVT and saves frames (21 over `--host-ps`) for Widom: S comes from
those frames, computed by MolForge at import (`--widom local`, the default) or by LAMMPS's `fix widom` in the job
(`--widom cluster`, with `--ms-per-insertion`). `--npt-ps` runs NPT at `--T` first and sets the box to its mean
volume, for a temperature the box was not equilibrated at. One job per replica; `--ms-per-step` is the MD's speed
on `--cores` cores, from a pilot.

```
molforge gas-transport runs --data nr_1.data --params nr_1.params --protocol nr_1.in --data nr_2.data --params nr_2.params --protocol nr_2.in --data nr_3.data --params nr_3.params --protocol nr_3.in --production-ps 40000 --ms-per-step 4.1 --cluster mycluster --account hpc_alloc_A
```

## gas-transport-import

Reads a returned gas-transport bundle: per gas S (cm³(STP) cm⁻³ bar⁻¹), D (cm²/s) and P = S·D (Barrer), mean ±
SE over the replicas, and the selectivities. D is reported only in the diffusive regime: a decade of lag time,
within the first 30 % of the run, whose log–log MSD slope is within 0.1 of 1, with the MSD at least 50 Å² at its
start. The MSD is taken relative to the polymer's centre of mass, which each run records in `host_com.txt`, so a
drift of the whole box is not counted as diffusion. Otherwise D and P are "not determined", with the slope and MSD
reached. S is MolForge's own Widom on the returned frames (1,000,000 insertions per frame, `--insertions`; LJ
with the tail term and Ewald, as the run's force field), computed once and kept as `samples_np_<gas>.txt`;
`--widom cluster` reads the samples of a job that ran LAMMPS's Widom. A replica with too few Widom frames keeps its
D, and S is reported as not determined, with the reason. Writes `gas_transport_results.json`.

```
molforge gas-transport-import runs gas-20261218-101500
```

## gas-transport-arrhenius

D at one temperature from imported gas-transport runs at others: the weighted fit of ln D against 1/T, each D with
the SE of its gas molecules' own D's, gives D at `--at` with its SE and the activation energy. With `--s-from` (a
run at `--at`), P = S × D. Labelled as extrapolated; with two temperatures nothing tests that the dependence is
Arrhenius. Writes `arrhenius_results.json`.

```
molforge gas-transport-arrhenius runs/results/gas-350 runs/results/gas-400 --at 298 --s-from runs/results/gas-298
```

## henry

Widom insertion into the empty host (ADR-0039): ⟨exp(−βΔU)⟩, the excess chemical potential and the Henry constant
in mol/(kg·bar). With `--sorbate he`, it gives the helium void fraction and pore volume (Myers and Monson 2002), which
`molforge sorption --pore-volume` turns into excess loadings; helium needs the model file's own helium–framework terms
(`cross`) with their source, and is refused without them.

```
molforge henry runs --framework MFI.cif --model trappe-zeo --sorbate co2 --T 305
molforge henry runs --framework MFI.cif --model mfi_with_helium.json --sorbate he --T 298
```

## carbon

Builds graphene, AB-stacked graphite (a bulk box, or a (001) slab with vacuum) or a single- or multi-walled carbon
nanotube, periodic with no edges (ADR-0037). It prints the atoms, the box and the kind's geometry: the sheets and
their spacing, or each tube's (n, m), diameter, chiral angle and axial period. With `--directory` the structure is
typed with GAFF2's aromatic carbon `ca` at charge 0 and becomes the project's molecule. GAFF2 has no improper for a
carbon with three carbon neighbours; parmchk2's `ca-ca-ca-ca` (1.1 kcal/mol, the value of GAFF2's own aromatic
improper) is used and labelled as an analog, and no other analog is accepted. The model has no π polarisation, and
its label says so.

```
# a graphite (001) slab: 4 sheets, 6 x 10 rectangular cells (25.6 x 24.6 Å), 30 Å of vacuum, as a project's molecule
molforge carbon slab --repeats 6,10 --layers 4 --directory graphite_slab

# a (10,10) nanotube, 4 axial periods, periodic along its axis
molforge carbon nanotube --chirality 10,10 --cells 4
```

Variations:
- **Bulk graphite**: `molforge carbon graphite --layers 4`; the number of sheets must be even, so the ABAB stacking
  closes across the box.
- **A multi-walled tube**: `mwcnt --chirality 5,5 --walls 3` grows armchair walls (n + 5k, n + 5k) outward, 3.39 Å
  apart; `--tubes 5,5/10,10` gives the walls yourself, innermost first. Their axial periods must agree (armchair with
  armchair, zigzag with zigzag), or the command refuses.
- **The box around a tube**: `--vacuum` sets its width (default: the outer diameter + 20 Å).

## carbon-check

Runs the carbon model's check here (ADR-0037 §4), as the cellulose lattice check does for cellulose. Bulk AB
graphite (8 × 14 cells, 6 sheets, 2688 atoms) runs in NPT with x, y and z free and independent, Lennard-Jones only
(the model has no charges). Its interlayer spacing and density are compared with the crystal's (Trucano and Chen,
*Nature* 258 (1975) 136: a = 2.464 Å, c = 6.711 Å), and each must be within 2 %. The in-plane cell and each sheet's
out-of-plane spread are reported. Then a periodic (10,10) nanotube runs in NPT along its axis: its diameter against
the ideal one, and its bonds, none of which may stretch past 1.75 Å. The result is written to `carbon_check.json`
in the folder. The command exits with 3 if the check fails.

**The Lennard-Jones it checks.** By default (`--lj gaff`) the carbons take GAFF1's `ca` Lennard-Jones (σ 3.400 Å,
ε 0.086 kcal/mol, from AmberTools' `gaff.dat`), the graphite surface's. GAFF2's own `ca` (σ 3.315 Å, `--lj gaff2`)
packs the sheets too close: spacing 3.289 Å (−1.99 %) and density 2.357 g/cm³ (+4.27 %), a failed check. With
GAFF1's the check passes: spacing 3.373 Å (+0.54 %), density 2.288 g/cm³ (+1.22 %), in-plane a 2.443 Å (−0.87 %). The
record names the Lennard-Jones it tested, and **Build Interface…** accepts only a check of the surface's own.

```
# 200 ps of NPT, then 1 ns averaged, for each; about 1.5 h on 10 threads
molforge carbon-check carbon_check --threads 10
```

## carbon-qm-bundle

Exports the RESP steps of oxidised graphite's groups (ADR-0037) as QM bundles to run on a cluster: hydroxyl,
carboxyl and epoxide, each on coronene. A hydroxyl or carboxyl alone on a sheet leaves an unpaired electron, which
RESP cannot fit, so its model compound carries a hydrogen on the para carbon of the same ring. The hydrogen is
only in the model. MolForge makes no connection; each bundle's README names the account and the projected SUs.

```
# all three groups, 8 cores each
molforge carbon-qm-bundle myproject --cluster mycluster --account hpc_alloc_A --cores 8
```

## carbon-charges

Fits RESP for one group from its QM bundle's results, copied back from the cluster. The group and the sheet
carbon(s) it is bonded to are held to a neutral total, an epoxide's two carbons to one charge. The charges are kept
in `system/surfaces/graphite_ox_charges.json`; in an oxidised slab every other sheet carbon stays at 0.

```
molforge carbon-charges myproject --group OH --qm-results myproject/results/qm-coronene_OH-20261209-235942
```

## polymer

A linear polymer: the repeat unit is a SMILES with `[*:1]` at the head and `[*:2]` at the tail. GAFF2 types and
RESP charges come from a 3-unit oligomer (the middle unit is the chain's repeat unit), so every chain atom has
the environment it has in the chain.

```
# poly(ethylene oxide), 10 chains of 20 units
molforge polymer peo --repeat "[*:1]OCC[*:2]" --units 20 --chains 10 --name peo

# atactic polystyrene, methyl end caps, a longer NPT
molforge polymer ps --repeat "[*:1]CC([*:2])c1ccccc1" --tacticity atactic --head-cap "[*]C" --tail-cap "[*]C" --npt-ps 500

# PDMS with trimethylsilyl ends, in UFF (GAFF2 has no silicon)
molforge polymer pdms --forcefield uff --repeat "[*:1][Si](C)(C)O[*:2]" --head-cap "[*]C" --tail-cap "[*][Si](C)(C)C"
```

Variations:
- **Charges:** `--charge-scheme unit` (default) constrains each unit to zero charge in the fit; `shift` fits freely
  and shifts each block to zero afterwards. `--charges gasteiger` for a preview.
- **Packing:** short chains are packed loose by Packmol (`--density 0.5`) and the NPT compresses the box; for long
  chains give the NPT more time.
- **Long chains** (`--packing auto`, the default): when a chain is too long for a Packmol box at `--density`, the
  chains are placed whole at `--melt-density` (default 0.8 g/cm³) and pushed apart in LAMMPS with soft pairs and
  the bonded terms on (20 ps, about a minute for 5,000 atoms). This is the "slow push-off" of Auhl et al., J. Chem.
  Phys. 119, 12718 (2003). Each chain keeps the size the walk gave it. A dilute Packmol box would let each chain
  collapse on itself before the NPT compressed it: ten 40-unit polyisoprene chains fell to a third of their
  measured size. The pushed box is checked for bonds through rings and placed again if it has any.
  `--packing packmol` keeps the dilute Packmol route, and `auto` falls back to it, with a warning, when LAMMPS isn't
  installed.
- **Chain shapes:** chains of more than 200 atoms are built by the chain walk (§3.7), each chain its own shape;
  `--conformation walk` uses it for shorter chains too, `--conformation etkdg` turns it off, and `--walk-T` sets
  the temperature of its torsion statistics.
- `--seed` changes the tacticity draw and the packing.
- **Force field:** `--forcefield uff` for a silicon or boron backbone. The 3-mer is typed and charged with UFF, and the
  chain is typed by UFF directly; MolForge stops if the chain's types differ from the 3-mer's.

The command prints `Run it with: molforge run DIRECTORY`; it does not run LAMMPS itself.

## copolymer

Copolymer chains (ADR-0041): several monomers, each a repeat unit with `[*:1]` and `[*:2]`; each chain draws its own
sequence. Every monomer's types and charges come from its own 3-unit homopolymer, so any sequence is neutral, and
atoms whose GAFF2 type changes next to another monomer are found by typing the cross-trimers. The sequences and their
statistics go to `system/sequence.json`; the junction types and the charge report to `system/copolymer_ff.json`.

```
# a random styrene / n-butyl acrylate copolymer, 25 % styrene, 10 chains of 40 units
molforge copolymer psba --monomer "S=[*:1]CC([*:2])c1ccccc1" --monomer "B=[*:1]CC([*:2])C(=O)OCCCC" --random S=0.25,B=0.75 --units 40 --chains 10 --allow-analogs

# a comb: a methacrylate backbone with a PEO side chain on every third unit
molforge copolymer comb --monomer "M=[*:1]CC(C)([*:2])C(=O)OC" --monomer "G=[*:1]CC(C)([*:2])C(=O)OCC[*:3]" --monomer "E=[*:1]OCC[*:2]" --random M=1 --graft G --graft-every 3 --side E:10 --side-cap "[*]C" --units 30 --chains 6 --allow-analogs
```

Variations:
- **Architectures** (one of): `--random S=0.25,B=0.75`; `--terminal "S,B=0.52;B,S=0.46" --feed S=0.5,B=0.5
  --ratios-source "..." --conversion 0.8` (Mayo–Lewis; chains made later in the batch have another composition);
  `--pattern A,B` (alternating, or any repeat); `--blocks A:50,B:50`; `--gradient "S=0.9,B=0.1;S=0.1,B=0.9"`;
  `--sequence-file FILE` (one sequence per line, names separated by `-`; `--chains` the number of lines, or one
  line for every chain).
- **Graft copolymers:** a grafting monomer has `[*:3]` where the side chain joins. `--graft G` with `--side E:10` (one
  monomer) or `--side-random E=0.5,P=0.5 --side-units 10`; `--graft-every 3` places a side chain on every third
  backbone unit, otherwise where the backbone's statistics put G. The ends are never grafted.
- **Junction check:** `--check-junctions` also fits RESP on each pair's cross-trimers (A‑B‑A and B‑A‑B) and reports
  how far the junction moves each unit's charges and dipole: two more RESP fits per pair.
- **Packing:** the chains go into Packmol as rigid coils. When the box at `--density` is not at least 1.25 times the
  longest chain's span, the chains are placed whole at `--melt-density` and pushed apart in LAMMPS, as for
  `polymer` (`--packing auto`). With `--packing packmol`, or without LAMMPS, the box is packed at the density at
  which it fits instead; when Packmol cannot place all the chains, it tries again at 0.6 of the density (three tries
  in all). Such a box is still treated as bulk (tail correction); NPT compresses it. If all three fail, the
  sequences and charges are kept: run again with a lower `--density` and `--charges-from` the project.
- `--seed` changes every sequence draw and the packing.

The command prints `Run it with: molforge run DIRECTORY`; it does not run LAMMPS itself.

## copolymer-check

The junction check on a copolymer project already built, by itself: RESP on each pair's cross-trimers, and how far
the junction moves each middle unit's charges and dipole against its homopolymer's. Use it when the build ran
without `--check-junctions`, or when the check stopped. ORCA runs already finished in the project are reused. The
result goes into `system/copolymer_ff.json`; the copolymer's own types and charges are not changed.

```
# finish a check here
molforge copolymer-check psba --allow-analogs

# with one cross-trimer's HF steps run on a cluster (copolymer-check-bundle)
molforge copolymer-check psba --qm S-B-S=psba/results/qm-check_SBS-20261212-084321 --allow-analogs
```

## copolymer-check-bundle

The junction check's HF/6-31G* steps as QM job bundles, one per cross-trimer, to run on a cluster yourself. Each
bundle's README ends with the `copolymer-check` command that finishes the check from the copied-back results.

```
molforge copolymer-check-bundle psba --cluster mycluster --account hpc_alloc_B --trimer S-B-S --partition single --walltime 180 --allow-analogs
```

Variations:
- Without `--trimer`, every cross-trimer of the project gets a bundle.
- `--cores` (default 16) and `--walltime` (minutes) set each job's request; the README shows the projected SUs and
  what the scheduler holds at submission.

## crosslink

An epoxy–amine network: reaction templates from model compounds, a packed mixture, a cure to the target conversion,
then a protocol for the cured network. Chapter 6 explains the recipe and the two engines.

```
# DGEBA + IPDA, stoichiometric (2 epoxy groups per molecule, 4 amine hydrogens)
molforge crosslink dgeba_ipda --epoxy "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1" --amine "CC1(C)CC(N)CC(C)(CN)C1" --n-epoxy 40 --n-amine 20

# the same with small model compounds for the reactive ends (faster RESP for the templates)
molforge crosslink dgeba_ipda --epoxy "..." --amine "..." --n-epoxy 40 --n-amine 20 --epoxy-model "COCC1CO1" --amine-model "CC(C)N"
```

Variations:
- **Engine:** `--engine bond/react` (default; one LAMMPS run with fix bond/react) or `--engine loop` (MolForge
  forms bonds between short LAMMPS runs; see ADR-0019).
- **How far:** `--target 0.95` for a higher conversion, `--max-ps 400` to allow more time, `--cure-temperature 550` to
  speed it up (a simulation setting, not a cure schedule).
- **Cure on a cluster:** `--cluster mycluster --account hpc_alloc_A --gpus 1 --walltime 240` writes a cure bundle
  instead of curing here (bond/react only). After it ran: `molforge import-cure DIRECTORY JOB_ID`.
- **Preview:** `--charges gasteiger`. A network on preview charges cannot run a property protocol.

## import-cure

The second half of `crosslink --cluster`: reads the cured network from the bundle folder you copied back, makes it
the project's system and writes the protocol for it.

```
# the bundle folder was copied back into results/<job id>/
molforge import-cure dgeba_ipda 20261128-143200-9b1d0e

# the folder is somewhere else
molforge import-cure dgeba_ipda 20261128-143200-9b1d0e --from D:\copied\20261128-143200-9b1d0e
```

Variations: `--temperature 300 --npt-ps 500` set the protocol written for the cured network.


## adopt-final

Makes a finished job's final configuration (its `final.data`) the project's box, so that the next protocols start
from it: the positions, the box and the image flags change; the types, charges, bonds and parameters do not. Use it
after equilibrating a polymer melt, before a Tg scan or another property protocol. The file must hold the same
atoms in the same order with the same bonds; a reacting run's network is read with `import-cure` instead.

```
# a job run here (jobs/<job id>/), or copied back from a cluster into results/<job id>/
molforge adopt-final psba50 20261211-180412-3c9e1f
```

With `--replica k` (k = 2, 3, ...), the configuration becomes replica k's starting state for property protocols
(stored in `system/networks/net<k>/`) and the project's box is left alone. With three melt replicas, each replica
of a Tg scan then starts from its own melt:

```
molforge adopt-final psba50 20261212-102919-0ec5fb
molforge adopt-final psba50 20261212-102919-d30dd6 --replica 2
molforge adopt-final psba50 20261212-102920-0740ae --replica 3
```

## potential-assign

Gives the project's box an ML or many-body potential, as the window's **Force Field › Potential** does: the files go
into the potential library, every atom takes its element's type, and the box's data file, the potential's include
and a minimise → NVT → NPT protocol are written. A ReaxFF box gets 0.25 fs and 25 fs / 250 fs damping. Bonds stay in
the project for analysis; the potential ignores them. Build and equilibrate the box with its classical force field
first (a cured network: `crosslink`), then assign the potential, then run a property protocol such as
`reaxff_pyrolysis`.

```
# Li et al. 2021's parameter set: Strachan et al. 2003, LAMMPS's ffield.reax.rdx
molforge potential-assign dgeba_detda "C:\Program Files\LAMMPS\Potentials\ffield.reax.rdx" --kind reaxff --citation "Strachan et al., Phys. Rev. Lett. 91, 098301 (2003)"
```

## run

Stages the project's current files as a new job and runs LAMMPS here. The job is a folder under `jobs/` named by
the date, the time and a short code (`jobs/20261128-101500-3fa2c1`); its inputs are hash-locked and committed.
Files you edited by hand are used as they are.

```
molforge run ethanol_box
```

Variations:
- **Several protocols in `protocol/`:** name one, `--protocol in.tg`.
- **Hardware:** `--accel omp --threads 8`, or `--accel cpu`.
- **Replicas:** `--replicas 5` runs five independent runs with different velocity seeds and reports mean ± standard
  error (property protocols default to 3).
- **Crosslinked networks:** by default each replica after the first builds its own network;
  `--same-network` runs every replica on the same one.
- A property protocol on Gasteiger (preview) charges is refused (exit code 4).

## analyze

Reads the `Density` column of a job's `log.lammps` and writes `density.csv` and `density.png` beside it. It prints
the final density and the block-averaged mean of the last half with its uncertainty.

```
molforge analyze ethanol_box\jobs\20261128-101500-3fa2c1
molforge analyze ethanol_box\jobs\20261128-101500-3fa2c1 --reference 0.785
```

`--reference` draws a horizontal line at an experimental value. For any other analysis, save a pipeline in the
window and use `molforge analyse`.

## jobs

Lists the project's jobs from its job database, one line each: id, state, name, where it ran (`local` or the
cluster profile), the first characters of the input hash, and the final density when there is one.

```
molforge jobs ethanol_box
molforge jobs ethanol_box --refresh
molforge jobs ethanol_box --bundles
```

`--refresh` signs in to each cluster that has unfinished jobs and asks its scheduler (it uses your cluster profile).
`--bundles` signs in and checks every exported bundle not yet fetched, including bundles you uploaded and submitted
by hand: *not uploaded*, *uploaded, not submitted*, *pending*, *running*, or *ready to fetch*.

## bundle

Writes a job bundle: a folder with the inputs, the job script, `submit.sh` and a `README.txt` with the exact commands.
You copy it to the cluster and submit it yourself; MolForge makes no connection.

```
molforge bundle ethanol_box --cluster mycluster --account hpc_alloc_A --partition gpu --gpus 1 --walltime 120
```

Variations:
- **CPU job:** `--ntasks 32 --cpus-per-task 1` (no `--gpus`).
- **Another LAMMPS build on the cluster:** `--env mace-gpu` (list them with `molforge cluster env-list mycluster`).
- **Replicas:** `--replicas 3` writes three bundles with different seeds.
- **Several protocols:** `--protocol in.tg`.

Bring the results back with `molforge import-results` (copied by hand) or `molforge fetch` (signs in).

## audit

The penalty audit (§4.12): every term parmchk2 filled by analogy, its penalty, how often it acts in the box, and the
fit plans that would replace the estimated terms with fitted ones.

```
molforge audit dgeba_ipda
molforge audit --smiles "C1CC2(CC1)OCCO2"
molforge audit dgeba_ipda --min-penalty 10
```

Each plan has an id (for example `dihedral c3-cx`) that `molforge fit-export --plan` takes.

## fit-export

A Fit Term QM bundle for one plan from `molforge audit`: the scan of the term, and the ring check on the same model
compound. MolForge makes no connection.

```
molforge fit-export dgeba_ipda --plan "dihedral c3-cx" --cluster mycluster --account hpc_alloc_A
```

Variations: `--smiles` takes the terms from another molecule than the project's box; `--cores 32 --hours 6` for a
larger compound; `--level` changes the QM level (default: MolForge's torsion-fit level).

## fit-import

Reads a finished Fit Term bundle (copied back into `results/<id>/`), fits the terms and checks them. Nothing is used
until you accept it.

```
molforge fit-import dgeba_ipda fit-dihedral-c3-cx-20261128-091200
molforge fit-import dgeba_ipda fit-dihedral-c3-cx-20261128-091200 --source D:\copied\fit-dihedral-c3-cx-20261128-091200
```

## fit-accept

Accepts an imported fit: its terms go into the project's `structures/fits/`, and recipes use them from then on.

```
molforge fit-accept dgeba_ipda fit-dihedral-c3-cx-20261128-091200
molforge fit-accept dgeba_ipda fit-dihedral-c3-cx-20261128-091200 --ring keep
```

`--ring keep` also records the ring check's terms, keeping the analog values and marking them checked.

## dioxaborolane-network

The dioxaborolane vitrimer (§6.7): copolymer chains with pendant dioxaborolanes and bis-dioxaborolane crosslinkers,
typed with the accepted boron set, packed, and exported as one cure bundle (NPT compression, then the metathesis
cure). The defaults are Röttger's PMMA V1 sample. MolForge makes no connection.

```
molforge dioxaborolane-network pmma_v1 --cluster mycluster --account hpc_alloc_B
molforge dioxaborolane-network pmma_small --chains 2 --units 40 --crosslinkers 4 --charges gasteiger --cluster mycluster --account hpc_alloc_B
```

Read it back with `molforge import-cure pmma_v1 <job id>`.

## boron-fit-export

The two QM bundles for GAFF2's trigonal boron (§4.9): the dioxaborolane ring model (optimisation, Hessian and Ph–B
scan) and the open boronic ester (B–O scan), each about 16 SU. MolForge makes no connection.

```
molforge boron-fit-export pmma_v1 --cluster mycluster --account hpc_alloc_B --partition single
```

## boron-fit-import

Fits the boron set from both finished bundles (copied back into `results/<id>/`), checks it against the ring's QM
Hessian and prints PASSED or FAILED. Nothing is used until you accept it.

```
molforge boron-fit-import pmma_v1 fit-boron-ring-20261222-232026 fit-boron-open-20261222-232949
```

## boron-fit-accept

Puts an imported boron set into the project (`structures/fits/boron/b3.json`); GAFF2 typing uses it from then on.

```
molforge boron-fit-accept pmma_v1 fit-boron-ring-20261222-232026
```

## barriers-export

Stage 0 of the Si/B route (vitrimer chemistries GAFF2 has no types for): xtb path searches here (cached in the
project), then a bundle of DFT and DLPNO-CCSD(T) jobs, one per pathway. The SU estimate is printed per chemistry;
chemistries are dropped from the bottom until the estimate fits `--budget`.

```
molforge barriers-export sib_stage0 --cluster mycluster --account hpc_alloc_A
molforge barriers-export sib_stage0 --cluster mycluster --account hpc_alloc_A --chemistry 1 --chemistry 2 --budget 400
```

Chemistries: 1 dioxaborolane metathesis, 2 silyl ether exchange, 3 siloxane equilibration.

## barriers-import

Reads a finished stage 0 bundle: barriers at 450, 500 and 600 K, events per site per ns, and the route assessments,
saved to `results/<id>/stage0_report.json`.

```
molforge barriers-import sib_stage0 barriers-20261128-101000
```

## barriers-followup

Some minima of a stage 0 bundle stop at ORCA's cycle limit and have no frequencies. This writes a follow-up bundle
that restarts each from its last geometry; `barriers-import` of the follow-up merges its results.

```
molforge barriers-followup sib_stage0 barriers-20261128-101000 --cluster mycluster --account hpc_alloc_A
```

## analyse

Runs a pipeline you saved on the Analyze page (`analysis/analysis_NAME.py`) without the window: every result as CSV
with provenance lines, and figures as PNG (300 dpi) and SVG.

```
molforge analyse ethanol_box rdf_water
molforge analyse ethanol_box rdf_water --out D:\paper\fig3
```

Variation: a saved pipeline is a Python script; `python analysis\analysis_rdf_water.py` runs it too.

## render

Images and videos of a run without the window, through a saved pipeline's per-frame modifiers (selections,
colours) and a fixed camera fitted to the first frame.

```
# the last frame of a job, as the Analyze page opens it
molforge render ethanol_box\jobs\20261128-101500-3fa2c1 --image last.png

# a video of a saved pipeline, every 5th frame
molforge render dgeba_ipda --pipeline cure_colours --video cure.mp4 --every 5 --fps 24

# a print figure: frame 1, front view, transparent background, larger atoms
molforge render ethanol_box\jobs\20261128-101500-3fa2c1 --image fig.png --frame 1 --view front --transparent --atom-size 1.3 --size 3000x2000
```

Variations:
- `.mp4` needs ffmpeg on PATH; `.webp` and `.gif` do not. `--keep-frames` keeps the PNG frames as a lossless master.
- `--no-cell`, `--no-bonds`, `--background "#000000"`.
- `--start 100 --stop 400` for a frame range.

## mace-validate

Checks a MACE potential on the cluster against this PC: a single point with ASE here, and one bundle per LAMMPS
environment that converts the model on the node and runs the same single point. **Import Results** compares them.

```
molforge mace-validate macecheck --cluster mycluster --env mace-gpu --potential 3f2a9c --account hpc_alloc_A
```

Variations: repeat `--env` for each environment with a MACE route; `--device cpu` for the local reference on a PC
without CUDA. `--potential` takes the first characters of the sha256 shown in the Potential Manager.

## qm-bundle

When RESP is too long for this PC: writes the HF/6-31G* steps of RESP for the project's molecule as a bundle you run
on the cluster. The conformer search (xtb) runs here first.

```
molforge qm-bundle ethanol_box --cluster mycluster --account hpc_alloc_A --orca-setup "module load orca/6.0.1"
```

Variations: `--cores 32 --walltime 480` for a large molecule; `--orca-setup` is repeatable and remembered in the
cluster profile, so it is needed only once. Finish with `molforge import-qm`.

## import-qm

Finishes RESP from a QM bundle: checks the outputs, computes the ESP and fits the charges here.

```
molforge import-qm ethanol_box qm-ethanol-20261128-110000
molforge import-qm ethanol_box qm-ethanol-20261128-110000 --from D:\copied\qm-ethanol-20261128-110000
```

`--resp-hf-window` must be the window the bundle was exported with (default 3.0).

## cellulose-qm-bundle

Cellulose Iβ for interfaces (ADR-0032): reads your crystal file (Nishiyama et al. 2002; MolForge ships no
coordinates), cuts the capped cellotetraose from it, and writes the HF/6-31G* steps of its RESP as a bundle you run on
the cluster. The conformer search (xtb) runs here first. A file with several data blocks is read from the first block
with complete atoms (the paper's neutron block); deuterium sites are read as hydrogen.

```
molforge cellulose-qm-bundle cellulose_proj "D:\papers\cellulose_Ib.cif" --cluster mycluster --account hpc_alloc_A
```

Variations: `--keep B` for the other hydroxyl arrangement; `--cores 32 --walltime 2880` if the README's estimate is
longer than the wall time. The README's last step is the `molforge cellulose-prepare` line for this bundle.

## cellulose-prepare

Types and charges cellulose Iβ from its cellotetraose (RESP with three residue groups held at zero charge), and
saves `system/surfaces/cellulose_ib.json`, which **Build › Build Interface…** lists once its lattice check
has passed.

```
molforge cellulose-prepare cellulose_proj "D:\papers\cellulose_Ib.cif" --qm-results cellulose_proj\results\qm-cellotetraose-20261203-230000
```

Without `--qm-results`, RESP's QM steps run on this PC.

## cellulose-bond-fit

Fits the rest lengths of cellulose's ring bonds (`c6-c6`, `c3-c6`, `c6-os`; the force constants stay GAFF2's) to a
QM optimisation of an oligomer cut from the crystal. The QM run must hold the oligomer's glycosidic, ω and hydroxyl
torsions at the crystal's values, and the force field side holds the same ones. `--apply` keeps the fit in the
prepared file. The lattice check must then be run again; until it passes, the surface is refused.

```
molforge cellulose-bond-fit cellulose_proj --qm-xyz cellulose_proj\qm\cellobiose_held.xyz --residues 2 --apply
```

Without `--charges`, the oligomer's RESP charges are computed on this PC.

## cellulose-ring-bundle

The QM checks of the ring-bond fit, as a job bundle you run on a cluster:
- a cellotetraose optimised with its 24 torsions held, so the fit can be repeated on its interior residues;
- a cellobiose optimised freely with frequencies, for the ring check.

The README shows the allocation and the projected SUs.

```
molforge cellulose-ring-bundle cellulose_proj --cluster mycluster --account hpc_alloc_A --qm-results cellulose_proj\results\qm-cellotetraose-20261203-230000
```

`--qm-results` is the cellulose QM bundle the prepared file was made from. The cellotetraose's charges are fitted
again from it, and must give the prepared file's charges back.

## cellulose-ring-import

Reads a finished ring-bond bundle back. It writes a report (`results/<id>/ringqm_report.json`) with:
- the fit on the cellotetraose's interior residues;
- the ring check with GAFF2's and with the fitted rest lengths.

```
molforge cellulose-ring-import cellulose_proj ringqm-20261205-120000
```

Add `--apply` to keep the cellotetraose fit in the prepared file.

## conservation

For vitrimer exchange runs: did every analysed exchange hold keep its network, per mechanism? Written to
`analysis/network_conservation.json`. **Analyze › Network Conservation Report** shows the same.

```
molforge conservation vitrimer_proj
```

## cite

Writes `citations.bib`: the papers to cite for what the project used. MolForge reads its own records (each
structure's force field and charge method, the packing, the cure, an imported file's reader, the saved analysis
pipelines) and the lists the programs wrote themselves, LAMMPS in each `log.lammps` and ORCA in each `.bibtex` file.
A comment above each entry says what it was used for, so you can drop what your paper does not need. The same file
comes from **File › Export Citations…**, and every job folder and job bundle has its own `citations.bib`.

```
molforge cite epoxy_net
```

Variations:
- `molforge cite epoxy_net -o D:\paper\refs.bib` writes it where you say.
- `molforge cite epoxy_net --show` prints the BibTeX without writing a file.
- A citation recorded only as text (a reaction's literature, a potential you added with your own citation) has no
  BibTeX entry; it is listed as a comment at the top of the file.

## import-results

Loads a job folder you copied back from the cluster: its status, density statistics and diagnostics, as
**Import Results** on the Jobs page.

```
# copied into results/<job id>/
molforge import-results ethanol_box 20261128-101500-3fa2c1

# copied somewhere else
molforge import-results ethanol_box 20261128-101500-3fa2c1 --from D:\copied\20261128-101500-3fa2c1
```

## withdraw-bundle

Exported bundles you decided not to submit. Each job is marked cancelled, with your reason in its history, and its
projected SUs leave the allocation ledger, so later bundles' READMEs count what is really left. Only jobs still in the
exported state are accepted; a job that ran keeps its actual SUs on the ledger. The bundle folders stay where they are.

```
molforge withdraw-bundle blend75 20261213-082420-dbc051 20261213-082422-f196e2 --reason "chi not resolvable"
```

## clone

Copies a job's inputs into `protocol/` as a new protocol you can edit and run again, for example to extend a run or
change one setting.

```
molforge clone ethanol_box 20261128-101500-3fa2c1 --name longer_npt
molforge run ethanol_box --protocol in.longer_npt
```

## submit

Stages the protocol as a job and submits it with the cluster's scheduler (SLURM or PBS), signing in with your
cluster profile. The resource options are the same as for `bundle`.

```
molforge submit ethanol_box --cluster mycluster --account hpc_alloc_A --partition gpu --gpus 1 --walltime 120
```

Variations: `--env`, `--replicas`, `--protocol` as for `bundle`. Follow it with `molforge jobs --refresh` and
`molforge fetch`.

## dft-bundle

A CP2K job bundle (§4.15) as a project job: PBE-D3(BJ), DZVP-MOLOPT-SR-GTH with GTH-PBE pseudopotentials from
CP2K's own data folder on the cluster, k-points from a spacing. The structure is any file ASE reads (CIF, extended
XYZ, POSCAR) or MolForge imports. The README names the allocation and the SUs held; MolForge makes no connection.
`submit-bundle`, `jobs --bundles` and `fetch` then handle it like any bundle, and the import writes
`dft_report.json`.

```
molforge dft-bundle myproj --structure si.cif --task cell --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1"
molforge dft-bundle myproj --structure graphite.cif --task cell --no-d3 --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1"
molforge dft-bundle myproj --structure complex.extxyz --slab slab.extxyz --molecule mol.extxyz --task binding --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1" --walltime 120
molforge dft-bundle myproj --task frames --frames jobs/JOB/dump.s3.lammpstrj --data jobs/JOB/data.box --every 10 --max-frames 20 --cluster mycluster --account hpc_alloc_A --setup "module load cp2k/2024.1" --walltime 240
```

Variations: `--kpoints 6x6x6` instead of `--kspacing`; `--cutoff` and `--rel-cutoff` (Ry); `--charge`,
`--multiplicity`; `--cores 8|16|32`; `--vacuum` for a structure without a cell; `--launcher srun|mpirun|none` or a
command line, and `--exe`, for a CP2K that `srun` can't start (a container, another MPI).

## dft-score

Scores charge sets against the periodic potential of a finished `dft-bundle --task charges` job. For each set it
reports how far that set's potential is from CP2K's (RRMS) on the points CP2K's fit used, with the best constant
offset. CP2K's own fit always comes first. Its RRMS must match the one CP2K printed, which checks that MolForge
picked the same points and built the same potential; if not, the command says not to use the scores. "No charges"
gives the scale. A charge set is a file with one charge per atom, in the job's atom order: a JSON list, or one
number per line. Charges jobs exported by older versions did not write the potential and must be exported again.

```
molforge dft-score myproj 20261216-161459-d60e35 --charges gaff2=sets/crystal_gaff2.json --charges fragment=sets/crystal_fragment_pbe.json
```

## cellulose-charge-set

Adds the charges of a finished CP2K charges job on a unit cell of the prepared cellulose crystal to the prepared file,
as a second, labelled set (ADR-0046). Each atom is matched to the crystal's by element and position; each residue
atom name gets the mean over the cell's residues, shifted to a neutral residue. Scores from `dft-score`, if the job
has them, are stored with the set. The file's own charges stay the default: a slab takes the set only when Build
Interface's **Charges** list, or a surface's `"charge_set"`, names it.

```
molforge cellulose-charge-set myproj results/20261216-161459-d60e35 --name periodic_pbe
```

## submit-bundle

Uploads exported job bundles to the cluster named in each one and runs the bundle's own `submit.sh`, as its README
would have you do by hand. A bundle that already has a job number on the cluster is recorded, not submitted again;
a multi-job bundle that stopped part-way submits only its missing jobs; a bundle with the same runs as one submitted
before from this folder is refused unless you add `--again` (§8.7, "Never the same runs twice"). Stops at the first failure and lists the bundles it did not try. Signs in with your cluster profile.

```
molforge submit-bundle psba75 20261213-143633-ac75c0 20261213-143635-78b629
```

`molforge property export … --submit` exports a property protocol's bundles and submits them in one step.

## fetch

Downloads a cluster job's results into `results/<job id>/` and imports them. Without a job id it fetches every
finished job bundle of the project. Signs in with your cluster profile.

```
molforge fetch ethanol_box 20261128-101500-3fa2c1
molforge fetch ethanol_box
molforge fetch ethanol_box 20261128-101500-3fa2c1 --checkpoints
```

Variations: `--no-dumps` skips the trajectory files (only logs and results); `--checkpoints` also copies
`ckpt_*.data` of a job bundle.

## cluster add

Adds a cluster profile: connects once with your password (and MFA), installs a key, detects the scheduler,
partitions, accounts and LAMMPS, and saves the profile under the alias you give.

```
molforge cluster add mycluster --host login.hpc.example.edu --user jdoe
```

Variations:
- **Through a jump host:** `--jump jdoe@gateway.example.edu` (repeat for a chain).
- **Your own key:** `--key C:\Users\me\.ssh\id_ed25519` (with `--no-generate-key`).
- **A particular LAMMPS module:** `--lammps-module lammps/2Aug2023`.
- Another SSH port: `--port 2222`.

## cluster detect

Runs auto-detection again for a saved profile, for example after the cluster's modules changed.

```
molforge cluster detect mycluster
molforge cluster detect mycluster --lammps-module lammps/29Aug2024
```

## cluster record

Runs the detection probes and saves their raw outputs to `~/.molforge/probes/`. No password or key is kept. Send the
file to MolForge's developers when detection gets your cluster wrong.

```
molforge cluster record mycluster
```

## cluster list

Lists the saved cluster profiles: alias, host, user, scheduler.

```
molforge cluster list
```

## cluster env-list

Lists a profile's LAMMPS environments (module builds, conda environments, custom binaries), their state
(planned, probed) and which one is the default.

```
molforge cluster env-list mycluster
```

## cluster env-probe

Writes the probe script for an environment, and a job that runs it on a GPU node. You run them on the cluster; then
`cluster env-import` reads the output.

```
# a conda environment
molforge cluster env-probe mycluster mace-gpu --kind conda --prefix /work/jdoe/envs/mace-gpu --setup "module load cuda/12.1.1"

# a module build
molforge cluster env-probe mycluster lammps-mod --kind module --setup "module load lammps/29Aug2024"

# a binary you built
molforge cluster env-probe mycluster mybuild --kind custom --exe /work/jdoe/lammps/build/lmp
```

## cluster env-import

Reads a probe's output into the profile: what the build contains, which MolForge features it supports.

```
molforge cluster env-import mycluster probe_mace-gpu.txt --default
```

`--default` makes it the profile's default environment.

## cluster env-survey

For a LAMMPS you already built on the cluster: writes a read-only survey script that you run on a login node. It
looks at the build folder and the modules it used.

```
molforge cluster env-survey mycluster mybuild /work/jdoe/lammps
```

## cluster env-from-survey

Reads the survey's output: proposes the environment (planned) and writes its probe and GPU-node probe job.

```
molforge cluster env-from-survey mycluster survey_mybuild.txt --account hpc_alloc_A
```

## cluster env-default

Makes an environment the one jobs use when you do not name one.

```
molforge cluster env-default mycluster mace-gpu
```

## cluster env-build

Writes a build kit for a new LAMMPS on the cluster: a conda environment file, the build script, a probe and the
LAMMPS licence notice. You run it.

```
# MACE through libtorch with Kokkos on A100 GPUs, using the cluster's modules
molforge cluster env-build mycluster mace-gpu --route mace-libtorch --accelerator kokkos-cuda --cuda-arch sm_80 --account hpc_alloc_A

# everything from conda-forge (the ML-IAP route only)
molforge cluster env-build mycluster mace-mliap --route mace-mliap --toolchain conda
```

Variations: `--package ML-PACE` adds packages (repeatable); `--route none` for a plain LAMMPS;
`--compiler-module`, `--mpi-module`, `--cuda-module` choose the modules; `--host-arch ICELAKE` for Kokkos.

## cluster upload-checkpoint

Puts a fairchem checkpoint (UMA) from the Potential Manager in the cluster's one copy,
`<job area>/checkpoints/<sha256>.pt`, which fairchem bundles read instead of carrying the file. It signs in with your
cluster profile and skips the upload when a file of the same size is already there. `molforge submit-bundle` does
this for you the first time.

```
molforge cluster upload-checkpoint mycluster uma-s-1p2p1
```

## cluster clean

Removes a finished job's folder from the cluster once its results are here (§14.5). Without `--yes` it only lists
what would go, checkpoints included; nothing is removed. It refuses a folder that is not the job's own, a job that has
not finished, and a job with files not yet copied to `results/<job id>/`.

```
molforge cluster clean . 20261226-142124-6503c8          # what would be removed
molforge cluster clean . 20261226-142124-6503c8 --yes    # remove it
```

## trusted

The files you allowed to run code (§14.2): edited analysis scripts and model files, each by SHA-256, with its kind,
when it was added, why, and where it was. `--remove` takes one off (at least 12 characters of its hash); MolForge
asks again the next time it meets the file.

```
molforge trusted
molforge trusted --remove 3f9a2c41d0b7
```

## plugins list

Every plugin MolForge found (installed packages and files in the drop-in folder), whether it is enabled, and what it
adds (stages, modifiers, readers, schedulers).

```
molforge plugins list
```

## plugins enable

Enables a plugin after showing its name and path. A plugin is Python code that runs with your permissions: enable
only plugins whose source you trust.

```
# an entry point of an installed package, by its name in `plugins list`
molforge plugins enable center_of_mass

# a drop-in file (~/.molforge/plugins/my_modifier.py), by its name without .py
molforge plugins enable my_modifier --yes
```

NAME is the name `plugins list` shows (an entry point's name, or a drop-in file's name without `.py`), or the full
path. `--yes` skips the question (for scripts). The approval is tied to the file's checksum or the package's version: after
an update MolForge asks again.

## plugins disable

```
molforge plugins disable center_of_mass
```

The plugin stops running from the next start of MolForge.

## chi

The Flory–Huggins χ of two polymers from mixing energies (ADR-0042). Each project's newest replica group with a
trajectory is used (runs on this PC, or results copied back from a cluster): the two pure melts (`--a`, `--b`) and one or more blends of them. Every
frame of the last stage's second half is rerun here, once whole and once per molecule alone in the same box, so each
chain keeps its conformation and only the energy between molecules is counted (no gas phase). From the CEDs:

- Δe_mix = φ_A CED_A + φ_B CED_B − CED_blend (J/cm³), with φ by volume from the chains and the pure melts' densities;
- B = Δe_mix / (φ_A φ_B), which needs no reference volume;
- χ = V_ref B / RT, V_ref the geometric mean of the two repeat units' molar volumes unless `--v-ref` is given;
- χ from solubility parameters, V_ref (δ_A − δ_B)² / RT, beside it, and χ_c for the chains simulated.

χ is "resolved" when it is more than twice its SE. It is enthalpic only (no non-combinatorial entropy), and it is the
force field's χ. A blend is mixed at the start and does not have time to separate; Δe_mix is that of the mixed state.

```
# PS / PnBA at three compositions (the runs copied back into each project's results/)
molforge chi --a ps --b pnba --blend blend25 --blend blend50 --blend blend75
```

Variations:
- `--v-ref 100` reports χ at another reference volume (a source's convention); B is unchanged.
- `--unit-mass-a`, `--unit-mass-b`: the repeat units' molar masses when the projects were not built by the polymer
  or copolymer builders.
- The reruns are cached in each run's `inter_energy.json`; a second `chi` reads them.
- Without `--blend`: only χ from the solubility parameters of the two pure melts. It is always ≥ 0 and blind to
  specific interactions, but needs no blend run; it is the χ a DPD blend takes (`cg-dpd`, §13.26):
  `molforge chi --a nr --b ps --temperature 450 --unit-mass-a 68.119`.

## chi-check

Run this before building or exporting a blend. From the two pure melts alone, it predicts the SE of χ that a blend at
each `--phi` (A's volume fraction) would give with `--replicas` replicas, and how many replicas of each of the three
systems would resolve `--target` (|χ| > 2 SE; default 0.03). The pure melts are rerun as `chi` does, from the same
cache. Exit code 4 when a planned blend would not resolve the target.

The blend has not been run, so its replica scatter is taken as the volume-weighted mean of the pure melts'. Treat the
SE as a lower bound: in the PS/PnBA example the blends' measured SE came out 1.6 (50 %) and 2.4 (25 %) times larger.

```
# Would three replicas at 25, 50 and 75 % PS resolve chi = 0.03?
molforge chi-check --a ps --b pnba --phi 0.25 --phi 0.5 --phi 0.75
```

## solvation

Hydration free energy by decoupling (ADR-0044; §7.8 *Hydration free energy*). The solute is typed with GAFF2 and
charged (RESP by default), then each replica gets its own TIP3P box and its 18 water windows. The 6 gas-phase
windows run here straight away, in about a minute. With `--run-water` the water windows run here too, on the CPU
(`--parallel N` side by side, one core each); without it, export them with `solvation-export`. Run the command again on the same folder to finish
windows that are missing. Finished ones are kept.

```
# A local pilot: one replica, every window here, 10 at a time
molforge solvation runs/ethanol --smiles CCO --name ethanol --replicas 1 --run-water --parallel 10
# Three replicas, water windows for the cluster
molforge solvation runs/phenol --smiles "c1ccc(O)cc1" --name phenol
```

## solvation-export

The water windows that haven't run, as one-core runs packed into 32-, 16- and 8-core jobs. Before export, the
slowest kind of window (fully decoupled) is timed here on one core for 2.5 ps; `--ms-per-step` gives a timing
measured elsewhere instead. Each job asks for `--margin` times the projected time. The README names the allocation
and the projected SUs, and MolForge makes no connection. `--pilot` takes a finished one-replica pilot and predicts
the SE of this run from its BAR SE (inflated by 1.5 and divided by √replicas).

```
molforge solvation-export runs/phenol --cluster mycluster --account my_allocation --pilot runs/ethanol
```

## solvation-analyse

ΔG_hyd from the gas-phase windows and every replica's water windows, found here or in a bundle copied back into
`results/<bundle>/`. Each pair of neighbouring windows gets BAR (pymbar) on decorrelated samples, with its SE and
overlap, and TI is reported beside it. The report gives each replica, the mean with its SE between replicas, the
charge and vdW parts, and the checks: BAR against TI, the smallest overlap, and replica scatter against the BAR SE.
It writes `solvation_result.json`. A missing window is named, and that replica is left out.

```
molforge solvation-analyse runs/phenol solvation-20261213-120000
```

## property list

Every property module (ADR-0028): its protocol, its analysis settings with their defaults, and the files a job must
leave for it.

```
molforge property list
```

## property analyse

A replica group again with other analysis settings, or a module on any run folder that has the files it needs. A
re-analysis costs no simulation: it is saved as a new version beside the import-time result, which is never
replaced. Every report says which version it shows and why, how many versions exist and the spread of their results.

```
# the group's import-time result, with its versions
molforge property analyse myproject G20261129-101500-ab12

# again with other analysis settings: saved as the next version
molforge property analyse myproject G20261129-101500-ab12 --set low_shifts=2 --set high_shifts=2

# show version 1, and write it (JSON, CSV, citations.bib) into a folder
molforge property analyse myproject G20261129-101500-ab12 --version 1 --export results/tg_v1

# a run folder from outside a protocol group
molforge property analyse myproject runs/scan1 --module tg_scan
```

A folder that lacks a file the module reads is refused (exit code 3), with the file and the setting that writes it.
A group whose summary failed at import gets a re-analysis with the module's defaults, and the report says why.

## property gas

The gas phase of a liquid validation or cohesive energy group, here, for ΔHvap: one molecule cut from the project's
packed box, no periodic box, at the group's temperature, one run per replica. Each replica's `log.gas` goes into its
own job folder, then the group is re-analysed. Finished gas runs are not repeated. It works whether or not the
protocol named the liquid; the window's **Run Gas Phase Here** needs the name.

```
molforge property gas myproject G20261213-050312-cc6b
```

## property check

The feasibility check alone: the signal the protocol is trying to measure against the SE it will have for this box,
its run lengths and the replica count (thermal noise from the system's noise pilot, scatter between replicas from
the noise registry or the module's reference case).

```
molforge property check myproject step_strain --replicas 3
molforge property check myproject step_strain --pilot                # run the noise pilot here first
molforge property check myproject tg_scan --skip-pilot "a quick look"  # recorded as skipped
molforge property check myproject step_strain --set hold_off_ns=20
```

Exit code 4 when the signal is not resolvable at this size (an export then asks you to confirm).

## property smoke

The smoke test alone (the Protocol page's **Run Smoke Test**, §7.8): every job of replica 1, with every time length
scaled down about 2000 times, here. Same stages, checkpoints and output files, in seconds to minutes. A passed test
is remembered by its script, so `property run` and `property export` do not repeat it.

```
molforge property smoke myproject tg_scan
molforge property smoke myproject step_strain --set exchange=0     # the exchange-off job only
```

## property run

Every job of every replica here, one after another, as one replica group (the Protocol page's **Run Locally**). Each
job is analysed as `import-results` analyses a cluster job, and the group's summary is printed at the end.

```
molforge property run myproject liquid_validation --replicas 3
molforge property run myproject tensile --set rate=0.5 --accel gpu          # 0.5 per ns
```

## property export

One job bundle per job and replica (the Protocol page's **Export Bundles**), after the same guards in the same order:
charges (preview charges refused), exchange templates, the Tg gate, replica networks, feasibility, the smoke test,
the cost. Every bundle names `--account` and shows its projected SUs; MolForge makes no connection, unless you add
`--submit`: then, once every bundle is written, it signs in with your cluster profile, uploads each one and runs its
`submit.sh` (the Property panel's **Submit to Cluster**).

```
# the Tg scan: 3 replicas, the smoke test first (here), then the bundles
molforge property export myproject tg_scan --cluster mycluster --account hpc_alloc_A

# stress relaxation: the Tg comes from the project's newest Tg scan, or give it with its source
molforge property export myproject step_strain --cluster mycluster --account hpc_alloc_A --tg 412 --tg-source "DSC, Smith 2021"

# a setting changed, the smoke test skipped with a reason (recorded in each README)
molforge property export myproject tg_scan --cluster mycluster --account hpc_alloc_A --set T_low=250 --skip-smoke "ran yesterday"

# exported and submitted in one step
molforge property export myproject tg_scan --cluster mycluster --account hpc_alloc_A --submit
```

Variations:
- **Scripts edited on the Protocol page** (`protocol/property/<protocol>/in.<job>`) are used, and the command says so.
- **A crosslinked network** needs one network per replica: build them first (the Protocol page's **Replica networks**
  card), or use `--replicas 1`.
- **A refusal** prints the reason. Exit code 3: fix it. Exit code 4: a warning you may accept with
  `--confirm-below-tg` (a hold below Tg + 50 K) or `--confirm-unresolvable` (the feasibility check finds the signal
  too small for this box).
- **Liquid validation and cohesive energy** need their gas phase: run it on the Protocol page (**Run Gas Phase Here**).

## qm read

Reads an ORCA output, a Gaussian log or a formatted checkpoint and prints a summary: method, energy, the geometry,
and the gradient, Hessian and charges when present.

```
molforge qm read job.out
molforge qm read freq.log --json freq.json
```

`--json` saves the result in MolForge's own format, which `qm extxyz` and `finetune build` take.

## qm region

Cuts a QM region out of an MD structure (a LAMMPS data file): every molecule fragment within `--radius` of the
centre atoms, cut at sp3 C–C bonds and capped with hydrogen link atoms, and its charge.

```
# around two atoms
molforge qm region system\data.dgeba_ipda --centre 120,121 --radius 6 --out region.xyz

# around the first bond the cure formed
molforge qm region system\data.cured --before system\data.uncured --site 1
```

## qm export

Exports the project's molecule, any structure, or a region of a data file to ORCA, and runs it here (`--here`) or
writes a bundle (`--cluster`).

```
# an HF single point of the current molecule, here
molforge qm export myproj --here

# a B3LYP optimisation + frequencies as a cluster bundle
molforge qm export myproj --kind optfreq --level b3lyp --cluster mycluster --account hpc_alloc_A

# a region of a cured network, gradient with ωB97X
molforge qm export myproj --structure system\data.cured --centre 120,121 --radius 5 --kind engrad --level wb97x --cluster mycluster --account hpc_alloc_A
```

Variations: `--keywords "! PBE0 D3BJ def2-TZVP"` instead of a level; `--charge` and `--mult` override the defaults;
`--kind scan` and `--kind nebts` for scans and transition states.

## qm import

Reads a finished QM bundle (copied back into `results/`) or any QM output file into the project.

```
molforge qm import myproj qmx-ethanol-20261128-120000
molforge qm import myproj D:\gaussian\freq.log
```

## qm extxyz

Writes QM results as an extended XYZ file (energies in eV, forces in eV/Å), the format MACE trains on.

```
molforge qm extxyz train.xyz results\qmx-ethanol-20261128-120000\job.out results\qmx-ethanol-20261128-123000\job.out
molforge qm extxyz all.xyz a.json b.json --all-frames
```

Windows does not expand `*` for programs: list the files, or use a folder with `finetune build`.

`--all-frames` also writes frames without forces (an optimisation's steps).

## finetune labels

Cuts neutral regions around random C, N, O or S atoms of an MD structure and labels each with an energy and forces,
here or as a bundle.

```
molforge finetune labels myproj --data system\data.cured --n 200 --cluster mycluster --account hpc_alloc_A
molforge finetune labels myproj --data system\data.cured --n 10 --level xtb --here
```

Variations: `--radius 5` for larger regions; `--level` as in `qm export`; `--seed` for another draw.

## finetune labels-import

```
molforge finetune labels-import myproj qml-cured-20261128-130000
```

## finetune build

Train, validation and test sets from QM results. Mixed QM levels and charged frames are refused; frames are split by
source, so neighbouring frames of one trajectory never sit in both train and test.

```
# from a labelling bundle's results folder
molforge finetune build ft_set results\qml-cured-20261128-130000

# several sources, larger validation and test sets
molforge finetune build ft_set results\qml-cured-20261128-130000 results\qmx-ethanol-20261128-120000\job.out --valid 0.15 --test 0.15 --seed 7
```

OUT is a folder: it receives `train.xyz`, `valid.xyz`, `test.xyz` and `manifest.json`. The inputs are QM outputs,
saved results (`.json`) or folders of them.

## finetune export

The fine-tune bundle: one GPU job per seed, with the foundation model copied in.

```
molforge finetune export myproj ft_set --foundation 3f2a9c1e --cluster mycluster --account hpc_alloc_A --env mace-gpu
```

TRAINING_SET is the folder `finetune build` wrote. `--foundation` takes the model's name in the Potential Manager or
the first characters of its sha256.

Variations: `--seeds 1,2,3,4,5`, `--epochs 400`, `--batch 16`, `--e0s average`, `--walltime 1440`.

## finetune import

Reads a finished fine-tune bundle: the models go into the Potential Manager, with the test errors MACE logged and the
same errors recomputed here.

```
molforge finetune import myproj ft-finetune-20261128-140000
molforge finetune import myproj ft-finetune-20261128-140000 --device cpu
```

## tools status

Each program MolForge uses: found or not, where, its licence and how MolForge gets it (bundled, a pinned download,
a locked environment, a tool pack, or your own installer).

```
molforge tools status
```

## tools install

Installs programs into MolForge's tools folder. Without names, every missing essential program it can install.

```
molforge tools install
molforge tools install openbabel xtb
molforge tools install ketcher mace
```

The ids are `ambertools`, `openbabel`, `xtb`, `ketcher`, `mace` and `foyer`. LAMMPS and ORCA have their own installers
(see `tools status` for the links); Packmol comes with MolForge. Every download is checked against the checksum pinned
in this version of MolForge.

## tools install-pack

Installs a tool pack from a file, for a computer without internet access or when the download host is unreachable.
Only the pack whose checksum is pinned in this MolForge is accepted.

```
molforge tools install-pack D:\molforge-ambertools-26.0-win64.zip
```

## report

Packs a problem report to send when something goes wrong: your note, MolForge's version, your system, the programs
it found (as `tools status` lists them), the plugins, and the end of `molforge.log` and `crash.log` from
`~/.molforge/logs`. Cluster profiles, SSH files and allocations are never included, and your home folder and user
name are replaced by `~` and `<user>`.

```
molforge report --note "slice stopped at Packing with no message"
```

Variations:
- `molforge report --show` prints every file the report would hold, without writing it. Read it first if you are
  unsure what you send.
- `molforge report D:\beta\ethanol-run.zip -n "density 0.67 after 7 ps"` writes the zip where you say (`.zip` is
  added when missing).

## cg-target

Coarse-graining step 1 (ADR-0054): map an atomistic run onto beads and store what IBI matches. The run's frames
(`--frames start:stop:every`) are mapped with a built-in mapping or your own mapping file. The built-in mappings:
- `polyisoprene-1`: one bead per isoprene unit
- `polystyrene-2`: backbone and phenyl beads
- `polystyrene-1`: one bead per styrene unit
- `egdge-hmda`: glycidyl-ether halves and HMDA halves of the epoxy network

The folder gets:
- the bead bond, angle and dihedral distributions and the bead RDFs to `--rc` (at most half the box)
- the atomistic density, chain sizes and bead mean-square displacement, for the checks after IBI
- the last frame's beads, as the CG start

Bead centres are taken by minimum image within each bead, so a cured network whose image flags are inconsistent
still maps.

The run is checked first for tangles: a bond threaded through a ring, or a bond stretched far past its length. A
tangled pair stays locked for the whole run, and IBI would turn its false RDF peak into an attractive well. A tangled
run is refused; rebuild the system (the chain builders now embed a tangled chain again), or give `--exclude-tangled`
to leave the tangled beads' pairs out of the RDFs. The pairs left out are listed in `cg.json`.

```
# PS melt at 450 K, 2:1 mapping, from frame 100 on
molforge cg-target ps_melt/results/20261212-102913-99594b ps_cg --mapping polystyrene-2 --frames 100: --T 450
```

## cg-ibi

Coarse-graining step 2 (ADR-0054): iterative Boltzmann inversion on this computer.
- **Bonded potentials:** Boltzmann inverted from the targets.
- **Pair potentials:** start from −kT ln g(r) and are refined with a damped update (`--alpha`, at most ±1 kT per
  iteration).
- **Pressure:** a linear ramp brings it towards `--p-target`.
- **Dihedrals:** fade out as a bond angle nears 180°, where they are singular (LAMMPS's `dihedral_style table/cut`).

Each iteration's tables, LAMMPS run and distributions are kept in `ibi/itNNN`, and the scores in `ibi/ibi.json`. A
stopped run continues where it stopped; `--restart` starts again.

It stops when every RDF's RMS error is below `--tol-rdf` (0.02) and the pressure is within `--tol-p` (100 atm) of the
target.

How the pressure ramp is sized:
- **First two iterations:** Reith's rule, reaching full strength (0.1 kT) at `--p-scale` atm from the target.
- **After that:** from the pressure's measured response to the ramp (atm per kcal/mol), so each step aims at the
  target instead of overshooting. CG models are very soft: the PS 2:1 model moves about 15,500 atm per kcal/mol.

The model kept (`ibi/final_state.json`) is the measured iteration nearest the target pressure whose RDFs are all
within `--tol-rdf`, not the last update, which was never run. `--from N` goes back to iteration N and drops the later
ones. A soft model can still drift in density at 100 atm: to finish one nearer, run it again with a tighter `--tol-p`.
It carries on from the last iteration.

```
# 40 iterations of 150 ps at the temperature cg-target stored, 4 threads
molforge cg-ibi ps_cg --iterations 40 --cores 4

# no pressure correction, no dihedrals
molforge cg-ibi ps_cg --no-pressure --no-dihedrals --restart

# finish a converged model nearer 1 atm: 300 ps per iteration for a steadier pressure
molforge cg-ibi ps_cg --iterations 60 --tol-p 20 --run-ps 300 --cores 4

# go back to iteration 18 and continue from there
molforge cg-ibi ps_cg --from 18 --tol-p 20 --cores 4

# a second, fixed-density model from the converged one (iteration 19), in a copy of the folder (ps_cg_fd)
molforge cg-ibi ps_cg_fd --fixed-density --from 19 --iterations 80 --cores 4
```

**Two models per system.** IBI with a pressure correction matches structure and pressure but can leave a model
several times too compressible; `cg-saxs --compare` shows it. Matched RDFs fix the pair potential (Henderson's
theorem), so the long-range tail of the potential can serve the pressure or the compressibility, not both. Fit two
models when you need both:

| Model | Matches | Use it for |
|---|---|---|
| constant pressure (default) | structure, pressure | NPT runs, density, anything at another pressure |
| fixed density (`--fixed-density`) | structure, compressibility | NVT at the atomistic density: big melts, SAXS, blends |

With `--fixed-density` the ramp is sized from S_NN on the box's lowest k (|n| = 1 and √2) instead of the pressure,
Kirkwood–Buff IBI in spirit (Ganguly et al. 2012). S_NN tends to ρ kT κ_T as q → 0.
- **Target:** the atomistic frames mapped to beads, measured the same way in the same mean box; stored in
  `kappa_target.json` and printed with its κ_T.
- **Convergence:** every RDF within `--tol-rdf` and S_NN within `--tol-s0` (15 %) of the target. The pressure is
  reported, not matched.
- **The label:** `model.json` in the folder says which model it is. `cg-check` runs a fixed-density model at the
  atomistic volume only, and MolForge refuses an NPT run with it.

Start it from the converged constant-pressure model with `--from`, in a copy of the folder.

## cg-check

Coarse-graining step 3 (ADR-0054): the converged model against the atomistic run, in `final/checks.json`.
- **Structure:** an NVT run at the target volume, far longer than an iteration (`--run-ps`, 1 ns), scored again. A
  model that only held its structure for an iteration's 150 ps shows here.
- **Chain size:** Rg and end-to-end distance, with each chain made whole along its bonds.
- **Time scaling:** how many times faster the CG clock runs, from the times at which the bead MSD reaches 5, 10 and
  15 Å² in each run. Label every CG time with it.
- **Density:** an NPT run at the target pressure (`--npt-ps`). A fixed-density model skips it: its pressure at the
  atomistic volume is reported instead.
- **Compressibility:** S_NN on the box's lowest k and κ_T, the CG run against the bead-mapped atomistic run.

**Transferability:** `--potentials` runs the model fitted in another CG folder on this folder's system. The other
system needs only `cg-target`, with the same mapping. Use it for a second network of the same resin, or the same
melt at another temperature. Results go to `transfer/<other folder>/checks.json`. A bead pair, bond or angle the
model has no potential for is named, and nothing runs.

```
molforge cg-check ps_cg --cores 4

# the potentials fitted on epoxy network 1, run on network 2
molforge cg-target epoxy_net2_job epoxy2 --mapping egdge-hmda --rc 12 --T 450
molforge cg-check epoxy2 --potentials epoxy1 --cores 4
```

## cg-saxs

Small-angle scattering from a CG box (ADR-0055 C5). A CG box of tens of nanometres reaches q of 0.01–0.05 Å⁻¹, where
blend domains and network heterogeneity show; an atomistic box stops near 0.15 Å⁻¹.
- **Weights:** each bead scatters with the electrons of the atoms it stands for, or with the sum of their neutron
  scattering lengths (`--radiation neutron`). `--deuterate` takes bead types whose hydrogens count as deuterium,
  the contrast used in SANS of blends.
- **Point beads:** the bead's own size is left out, which holds up to about q = 0.3 Å⁻¹ (`--q-max`).
- **Output:** S(q) with the bead types as scatterers, and the absolute intensity I(q) in cm⁻¹, in `saxs.json` and
  `saxs.csv` beside the dump. The lowest q is 2π/L.

By default it reads the `cg-check` NVT run; give `--dump` for a bigger run of the same beads.

`--compare` checks the CG model's density fluctuations. At low q the absolute intensity doesn't depend on how atoms
are grouped, so it is computed three ways:

| Column | What it is | Its gap from the next column measures |
|---|---|---|
| CG | the CG run | the CG model's error |
| mapped to beads | the atomistic frames mapped to beads, same weights | the point-bead approximation |
| atomistic | the atomistic run, every atom weighted by Z | |

As q → 0 the intensity gives the isothermal compressibility, I(0)/V = n² kT κ_T. Both κ_T values are printed, taken
at the lowest q (a melt is already on its low-q plateau there).

IBI matches structure and pressure but not compressibility (Wang, Junghans and Kremer 2009). The PS 2:1 and
polyisoprene models fitted here are 2.5× and 4.4× too compressible:

| Model | κ_T CG (GPa⁻¹) | κ_T atomistic (GPa⁻¹) |
|---|---|---|
| PS 2:1, 450 K | 3.4 | 1.4 |
| polyisoprene 1:1, 298 K | 3.3 | 0.74 |

Read their low-q intensities with that in mind, or fit a fixed-density model (`cg-ibi --fixed-density`), which
matches the compressibility at the atomistic density. The PS fixed-density model gives 0.066 cm⁻¹ at q = 0.167 Å⁻¹
(atomistic 0.052; the constant-pressure model 0.162), and κ_T 1.39 GPa⁻¹ from its intensity (atomistic 1.40).

S(q) here is the Faber–Ziman total with the bead types as scatterers. It can go below zero when the beads differ
strongly in weight: in PS 2:1 each phenyl bead (41 electrons) is bonded to a backbone bead (15), which keeps the
composition more even than random mixing would. I(q) is the quantity to compare with a measurement.

```
# X-ray S(q) and I(q) of the cg-check run, with the atomistic comparison
molforge cg-saxs ps_cg --compare

# neutrons, a big blend run, the PS beads deuterated
molforge cg-saxs blend_cg --dump big/cg.dump --radiation neutron --deuterate A,B
```

## cg-melt

Coarse-graining step 4 (ADR-0054 §4): a melt of many long chains from a fitted model. Use it for the scales a
small atomistic box can't reach: chain size of long chains, entanglement (`cg-ppa`), and low-q scattering
(`cg-saxs --dump`).
- **Chains:** each chain is grown bead by bead, every bond length, bond angle and dihedral drawn from the model's
  target distributions (the atomistic melt's). A bead isn't placed nearer the chain's own earlier beads than the
  distance where the like-pair g(r) reaches 0.05. In a melt, chains are ideal beyond a few units, so they start
  near their equilibrium size (Auhl et al. 2003); nothing has to relax over the whole chain.
- **Push-off:** the chains are placed at random and overlap. A soft cosine repulsion is ramped up over
  `--push-ps` with the bonded tables on, then the model's pair tables take over.
- **Run:** NVT with a Langevin thermostat; `--npt-atm` for a constant-pressure model. MolForge refuses NPT with a
  fixed-density model.
- **Checks:** Rg, ⟨R²⟩/M and the internal distances ⟨R²(n)⟩/n at the start, after the push-off and in the run. If
  ⟨R²(n)⟩/n still changes through the run, run longer. `--ref-r2m` prints a measured ⟨R²⟩₀/M beside it (Fetters
  et al. 1994 list them for many polymers).

Linear homopolymers only: the model's mapping must have one rule per repeat unit. A network keeps the mapped-network
route (`cg-target` on the cured atomistic network).

Size the box so that the chains' end-to-end distance, √(⟨R²⟩₀/M × M), stays below the box edge, and the chains are
several entanglement lengths long if `cg-ppa` follows.

```
# natural rubber, 100 chains of 200 units, at the fixed-density model's density, 2 ns on 3 threads
molforge cg-melt nr_cg_fd nr_melt --chains 100 --units 200 --run-ps 2000 --dump-ps 20 --cores 3 --ref-r2m 0.679

# only build and write the inputs (to run elsewhere)
molforge cg-melt nr_cg_fd nr_melt --chains 100 --units 200 --no-run
```

## cg-ppa

The entanglement spacing of a `cg-melt` run by primitive path analysis (Everaers et al. 2004). Chain ends are held
fixed, every bond becomes a spring of zero rest length, pairs within a chain are switched off, and pairs between
chains are a WCA repulsion. The chains shrink to their primitive paths, which can't cross.
- **Backbone only:** side beads are left out, and each backbone bond is split by two extra beads so that no gap
  along a chain is wider than the WCA diameter.
- **Estimators:** N_e by the classical estimator (N − 1)⟨R²⟩/⟨L_pp⟩², and by the modified-coil one
  (N − 1)/(⟨L_pp²⟩/⟨R²⟩ − 1) (Hoy, Foteinopoulou and Kröger 2009). The second is less biased for chains only a few
  N_e long. M_e = N_e × the repeat-unit mass.
- **Thickness:** `--sigma` (3 Å) is the WCA diameter between chains. A thicker chain makes the primitive path
  longer and M_e smaller, so give M_e with the diameter, or run two or three.

To compare with rheology: Fetters et al. 1994 define M_e = 4ρRT/(5G_N⁰). Without the 4/5, measured values are 25 %
higher.

```
molforge cg-ppa nr_melt --ref-me 2347
molforge cg-ppa nr_melt --sigma 2 --ref-me 2347
```

## cg-backmap

Coarse-graining step 5 (ADR-0054 §4): a `cg-melt` frame rebuilt as atoms. A big CG melt equilibrates long chains in
hours, which an atomistic box never could; backmapping turns it into an atomistic starting structure with those
chain sizes. For linear chains of one or more beads per repeat unit (e.g. `polyisoprene-1`, `polystyrene-1`,
`polystyrene-2`).
- **Topology:** the atomistic chain the model was fitted on is extended to the CG chain length by repeating one of
  its interior units between its own end units. Types, charges and bonded terms are the atomistic run's, so no new
  parameters are made. MolForge refuses a source chain whose interior units differ in atom types or charges. If the
  interior unit isn't neutral, the difference is spread over the interior atoms and reported. When a bonded term
  reaches two units ahead (PS's backbone dihedrals: two backbone carbons per unit), the source's last three units
  are copied at the tail instead of two.
- **Placement:** fragments come from the atomistic run's frames (`--lib-frames`, from its second half): each unit's
  atoms in a frame set by its backbone bead and the two neighbouring units' backbone beads. Each CG unit gets the
  fragment whose two bond lengths and bond angle are nearest, and for units of several beads also the side beads'
  positions in that frame (so a PS fragment's ring sits on its phenyl bead, which also sets each unit's
  tacticity), at random among the nearest eight.
- **Relaxation (`in.backmap`):**
  1. heavy atoms held at their placed positions by springs (10 kcal/mol/Å²), and the bonded terms alone
     minimised: the bonds between placed units are mended;
  2. the nonbonded terms switched on with soft-core potentials (λ 0 → 1 over `--soft-ps`, then `--hold-ps` at
     λ = 1), still held;
  3. the production force field (with its k-space) minimised, still held;
  4. the springs released in three 2 ps steps of NVT (full, 1/10, 1/100 strength), then free NVT (`--nvt-ps`) and
     NPT at 1 atm (`--npt-ps`), at the CG melt's temperature unless `--T` is given.

  The springs stay on through every minimisation: a free minimiser mends a junction's torsion by swinging the rest
  of the chain about it.
- **Check (`check.json`, or `--check` on a relaxed folder):** chain size (⟨R²⟩/M, Rg) from the beads mapped back
  from the atoms, against the CG frame; how far the beads drifted from their CG positions (each chain's own
  centre-of-mass motion removed); every bond, angle and dihedral type's distribution against the atomistic run
  (overlap, 1 = identical); the density against the atomistic run's.

The relaxation is local: it changes bonds, angles and the packing, not the chain's large-scale shape, which is what
the CG melt is for. Run the production protocol on `relaxed.data` from there.

```
# the natural-rubber melt as atoms, on 6 threads
molforge cg-backmap nr_melt nr_melt_aa --cores 6

# only build and write the inputs (to run elsewhere), then check after the run
molforge cg-backmap nr_melt nr_melt_aa --no-run
molforge cg-backmap nr_melt nr_melt_aa --check
```

## cg-dpd

A blend of two polymers at the mesoscale by dissipative particle dynamics (Groot and Warren 1997). Use it for blend
structure on scales beyond the CG melts: tens of chain sizes, and de-mixing.
- **Beads:** every bead stands for the same volume (`--v-bead`, default `--v-ref`). The bead size follows from
  it, r_c = (3 v_b)^⅓, printed in Å. A chain of molar mass M at density ρ is M/(ρ v_b) beads (`--beads`).
- **Forces:** soft repulsions at ρ = 3 beads per r_c³, a_ii = 25 k_BT, chains joined by springs (C = 4, Groot and
  Madden 1998), dt 0.04 τ.
- **χ:** the blend's χ at `--v-ref` (for example `molforge chi`, which quotes it at the mean repeat-unit volume) is
  rescaled to one bead, χ_bead = χ v_b/V_ref, and set as a_ij = 25 + χ_bead/slope. The slope is χ per unit Δa:
  `--slope`, default 0.286 (Groot and Warren's Eq. 24 for monomers at ρ = 3; their Eq. 27 gives 0.306 for chains of 2–10
  beads). MolForge's own coexistence runs give 0.282 at
  Δa = 15.
- **Before the run:** the bead count, r_c, χN and the spinodal χN for these chain lengths and `--phi`
  (1/(2φN_A) + 1/(2(1 − φ)N_B), times √(N_A N_B)).
- **After the run:** the temperature is checked (a run more than 5 % off is refused). The composition structure
  factor S(q) on the box's lowest wave vectors is set beside ideal mixing (χ = 0) and the RPA at the set χ, both
  with the chains' Rg measured in the run. χ_fit is the χ that the RPA would need for each measured S. Below the
  spinodal the RPA column reads "unstable": there S grows with time instead of settling.

Size the box for the question. The lowest q is 2π/L: to see de-mixing, it must reach q Rg ≲ 1.5, where the RPA
first goes unstable, so L ≳ 4 Rg. Long runs of big boxes take hours to days on a PC; give `--no-run` to write the
inputs for a cluster.

```
# NR/PS at 450 K, χ 0.010 at 96.7 cm³/mol, one bead per reference volume, chains of 400 beads (χN 4)
molforge cg-dpd nrps --chi 0.010 --v-ref 96.7 --names NR,PS --beads 400 --cores 6
# chains of different length, a 30/70 blend, a bigger box, inputs only
molforge cg-dpd nrps_big --chi 0.010 --v-ref 96.7 --beads 200,400 --phi 0.3 --box 40 --no-run
```

## cg-dpd-report

The report of a finished DPD blend, for a run that `cg-dpd` did not run itself: one from `--no-run` that ran on a
cluster (copy the job's dump into the folder as `dpd.dump` and its log as `log.lammps`), or one stopped and resumed.
- **S(q)** against ideal mixing and the RPA, as `cg-dpd` reports it, from frames after `--start` × the run.
- **Chain diffusion:** D of the chains' centres of mass, from the MSD over lags of a tenth to half the run, and the
  chain diffusion time Rg²/D. A blend de-mixes on that time; the report says how many of them the run spans.
- **Against time:** S on the two lowest shells of wave vectors and the spread of the first component's fraction
  over 8³ blocks, one row per frame (every tenth printed). Both flat: the blend has settled, and S can be read
  against the RPA. Both growing: it is still de-mixing.

Frames must be evenly spaced; a restart frame written twice is refused.

```
molforge cg-dpd-report nrps40
molforge cg-dpd-report nrps40 --start 0.25
```
