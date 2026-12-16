# Ligands are every small molecule

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 3)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**Ligands are every small molecule.** A residue is a small molecule
unless it is a standard amino acid, its name is in the AminoAcid or
NucleicAcid category of OEBio's residue category database
(`OEResidueCategoryData`, which lists polymer residues such as MSE, DA
and PSU), or it has fewer than two heavy atoms that are not metals
(waters, single ions, metal ions). Ligands, cofactors, saccharides,
lipids, buffer molecules such as sulfate and glycerol, covalent ligands
and a molecule with no residue data are therefore covered. A bond is
assessed when at least one of its atoms is in a small molecule and
neither is a metal or a hydrogen, so a covalent ligand's attachment bond
and an N-glycan's link to its asparagine are covered. A probe on four
PDB entries (2026-11-21) showed the residue database classifying MSE as
AminoAcid, DA and PSU as NucleicAcid, NAG as Saccharide, HEM as
Cofactor and PLM as Lipid, and leaving STI, PJE, 010, 02J and UNL out of
every category. Rejected: OEBio's complex splitter
(`OEGetMolComplexFragments` with category filters), which the same probe
showed keeping the N-glycans of 1IGT in the protein and, even with
covalent splitting on, keeping the 02J cap of the 6LU7 inhibitor N3 in
the protein; every residue Engh & Huber does not cover, including
modified amino acids and nucleic acids (polymer residues need their own
crystallographic standards, as the 20 amino acids have Engh & Huber);
ligands alone (it leaves out cofactors such as heme and NAD, which are
often built by hand and worth checking).

## What implementation changed

From 2026-11-21-ligand-allen-table.md: Implemented in `src/ligand/small_molecules.cpp`. `is_small_molecule` returns false for a standard amino acid, for a name in the AminoAcid or NucleicAcid category of a once-built static `OEResidueCategoryData`, and for a residue with fewer than two heavy non-metal atoms. `small_molecule_residues` lists the qualifying residues of a `StructureContext`. Bond eligibility is in `is_eligible` in `src/ligand/allen_matcher.cpp`: at least one atom in a small molecule, and neither a hydrogen nor a metal. Beyond the spec's eligibility rule, `is_eligible` also drops a bond whose atom repeats an earlier atom name in its residue. `match_allen_rows` returns each bond once, in original bond-index order. The `SmallMolecules.*` tests cover MSE, DA and PSU left out, buffers and metal cofactors taken in, water and single ions left out, crambin with none, and an SDF ligand as one small molecule. `AllenMatcher.EligibleBondCountsOnFixtures` pins the eligible-bond counts on 1A6M, 1IEP, 1IGT, 6LU7 and `STI_ideal.sdf`.

From 2026-11-25-ligand-geometry-assessments.md: No change.
