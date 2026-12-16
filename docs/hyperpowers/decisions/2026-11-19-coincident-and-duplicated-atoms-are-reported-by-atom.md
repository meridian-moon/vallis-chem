# Coincident and duplicated atoms are reported by `atom_integrity`, and undefined measurements are skipped

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 11)
- Recorded: 2026-11-20; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**Coincident and duplicated atoms are reported by `atom_integrity`, and
undefined measurements are skipped.** An atom on top of another is a
real error, often left by an atom copied by accident. A new assessment,
`atom_integrity`, examines every atom of the molecule, in any residue,
and reports three cases as ERROR: two or more atoms of one residue with
the same name whose alternate locations conflict; atoms closer than
`coincident_distance` (0.5 Å by default), whatever their element, bonds
or residue; and atoms with a non-finite coordinate. Two atoms conflict
unless both have alternate location codes and the codes differ.
`protein_health` runs it after `missing_atoms`. Every measurement check
(`bond_lengths`, `bond_angles`, `ramachandran`, `chain_breaks`,
`peptide_omega`, `ca_chirality`, `cbeta_deviation`) skips a measurement
that cannot be computed, with no finding and without counting it, and
`atom_integrity` reports the cause (for three bonded atoms on a line,
`bond_angles` reports the 180° angle). A bond length of zero is defined
and stays a `bond_lengths` outlier. Before this decision a copied atom
record passed every check: OEChem bonds the copy to the original's
neighbours, so `clashes` skips the pair as within three bonds, and the
residue checks read only the first atom of each name. Rejected:
reporting an undefined measurement as an ERROR in each check (an exact
copy is never measured, and ligand and water atoms are not covered);
removing every measurement that involves a flagged atom from the other
checks (it would also drop well-defined results, such as the 0.000 Å
bond, and tie every check to one shared policy); extending `clashes` (it
would change what `clashes` means and turn passing clash results into
failures, the reason decision 1 keeps checks separate); a 0.1 Å cutoff
(it catches only near-exact copies, while 0.5 Å is still below the
shortest real bond in deposited models, about 0.82 Å for a restrained
O–H).

## What implementation changed

The plan implemented this decision as written: `AtomIntegrityAssessment` reports duplicated names with conflicting alternate locations, atoms closer than `coincident_distance`, and non-finite coordinates, all as ERROR, using `OEGetNearestNbrs` with a strict double-precision distance test and a union-find to group close atoms. `geometry::angle_defined` was added beside `torsion_defined`, and `assess_geometry_terms` uses it so `bond_lengths` and `bond_angles` skip undefined terms; a bond length of zero still counts as an outlier, and both return NOT_APPLICABLE when no term could be measured. Execution added two things beyond the decision's text. `his_variant_rmsz` in the targets code skips undefined distances and angles, so a NaN ring atom cannot make every HIS variant score NaN and pick HISE. `ramachandran` checks phi and psi before trusting OEBio, including through a bonded C or N of the adjacent residue in the same chain only, and skips residues with a non-finite phi or psi; this was narrowed with the repository owner's approval after a wider bonded-neighbour check wrongly dropped residues with unrelated cross-residue bonds.
