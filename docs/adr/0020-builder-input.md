# ADR-0020: Builder input: structure files, the 3D draw tool, the 2D sketcher

**Status:** Accepted 2026-11-18. The user specified the scope (Phase 3a.1); the choices below are how it is
built. Two of them change what a user sees and are marked ⚑ so they can be revisited.

**Context.** Until Phase 3a the Builder took SMILES only. The user asked for, in this order: file import
(PDB, XYZ, CML, MOL/SDF, MOL2, CIF, Avogadro .cjson, ORCA/Gaussian output geometries, LAMMPS data) with
bond perception, a charge prompt, Add hydrogens, a choice among several molecules, stereochemistry from
3D and an import report; an Avogadro-style 3D draw tool; and Ketcher (Apache-2.0) as a 2D sketcher. All
three must feed the same System and pipeline, a box may hold several species, and the reacting atoms of a
reaction may be picked in the 3D view.

**Decisions.**

1. **Readers.** RDKit reads MOL/SDF, MOL2 and PDB; ASE reads CIF (symmetry-expanded cell); MolForge
   reads XYZ, CML, Chemical JSON, ORCA and Gaussian outputs (last geometry, charge and multiplicity from
   the output) and LAMMPS data (elements from the masses). Open Babel is used, in its separate worker
   process (ADR-0016), for MOL2 records RDKit refuses, for formats nothing else reads, and for Add
   hydrogens. The Open Babel 3.1.0 wheel installed here has no CML (its XML formats are not built), which
   is why MolForge reads and writes CML itself.
2. **Bond perception** where a file has no bonds or no bond orders: RDKit's `rdDetermineBonds`
   (connectivity from covalent radii, then bond orders and formal charges for the given total charge;
   RDKit's implementation of xyz2mol). The total charge is asked for, never guessed silently: the import
   is perceived with 0 and flagged until the user confirms (the CLI refuses to write a project without
   `--charge`). QM outputs and LAMMPS data supply it (per molecule from its partial charges).
3. ⚑ **Hypervalent S and P are written S=O / P=O.** xyz2mol returns sulfoxides, sulfones and phosphoryl
   groups charge-separated (S⁺–O⁻); MolForge converts those to the neutral double-bonded form, the way
   they are usually drawn and the way RDKit parses `CS(C)=O`. Nitro groups stay charge-separated.
   Both forms are the same molecule; the choice only fixes which one the SMILES and the typing input see.
4. ⚑ **The 3D coordinates decide the stereochemistry.** For every 3D input, R/S, E/Z and ring cis/trans
   come from the geometry (`AssignStereochemistryFrom3D`); wedges or "either" flags in a 3D molfile do not
   override it. A 2D drawing (Ketcher) keeps its drawn stereochemistry through the 3D embedding, and the
   import refuses a 3D result whose stereochemistry differs from the drawing.
5. **Molecules whole again.** Molecules cut by a periodic boundary (CIF, LAMMPS data) are unwrapped along
   their bonds (image flags first, where the file has them).
6. **The draw tool** is a Qt-free model (`core/build/editor.py`) on the existing undo stack and stable
   uids, with a controller that maps clicks to edits as Avogadro's draw tool does (click: atom; drag from
   an atom: bonded atom; drag between atoms: bond; click a bond: cycle its order; right click: delete;
   right drag: rotate). Hydrogens are adjusted on the atoms an edit touches and are part of the same undo
   step. New atoms are placed at the sum of covalent radii (a drawing aid, not a parameter); Clean Up is
   RDKit MMFF94, or UFF when MMFF94 lacks parameters.
7. **Ketcher** 3.18.0 standalone, installed by `bootstrap_tools.py ketcher` from the pinned release, is
   shown in Qt WebEngine from `file://` (its WebAssembly is inlined, so no local server or custom URL
   scheme is needed). The drawing is read back as a V2000 molfile and made 3D by RDKit (ETKDGv3, MMFF94).
8. **Reactions from picked atoms** (`core/react/custom.py`): the picked atoms become a reaction SMARTS
   whose atoms carry element, connections, hydrogen count and small-ring membership; the second reaction
   at the same atom (a primary amine's second N-H) differs only in the hydrogen count. Picking the epoxy
   and amine atoms reproduces the built-in epoxy-amine reactions exactly (tested). Recipes now store full
   reaction definitions, so a picked reaction survives a cure bundle and network replicas; saved recipes
   that name a built-in reaction still load.

**Consequences.** Every way in produces the same `System` (explicit hydrogens, bond orders, formal charges,
3D coordinates, isomeric SMILES in `meta`), and from there typing, RESP, Packmol and crosslinking are
unchanged. Ethanol drawn, imported from XYZ, PDB and MOL, and built from SMILES gives the same canonical
SMILES, GAFF2 types and RESP charges (`tests/test_builder_input.py`).

**Alternatives considered.** Open Babel for all perception (it also guesses bond orders): not the default,
because it needs no charge and so cannot be told an ion from a radical, and it runs in another process;
it remains the route for structures without hydrogens. A local web server or a custom URL scheme for
Ketcher: unnecessary once the bundle loaded from `file://`, and a custom scheme must be registered before
the application object exists.
