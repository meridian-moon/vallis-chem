# 3D selections use the serials in cnotebook's own molecule text

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 7)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**3D selections use the serials in cnotebook's own molecule text.**
`show_3d` converts the molecule with cnotebook's converter and matches
each referenced atom to the serial in that text by chain, residue number,
insertion code, residue name, atom name and alternate location (by order
for SDF text), then selects with `entry <name> and (index a or index b
...)`, where `<name>` is an entry name `show_3d` made safe and unique
(see View module). Rejected: chain, residue and name selections (the selection
language has no alternate-location term, so they pick the wrong atom when
alternate locations are present); OEChem atom indices (they are not the
order of atoms in the written file).

## What implementation changed

Three plan corrections changed how `vallis.chem.MolHealth.view.show_3d` finds serials. It converts a numbered copy of the molecule (`_numbered_copy`) whose atoms carry serials 1 to N in atom order, so each serial names one atom and the caller's molecule is untouched. cnotebook's PDB text is read (`_pdb_records`, `_serials`) only to confirm that a record with that serial exists and that its atom name, residue number and alternate location equal the reference's. Chain is never compared, because a PDB record keeps one character of an extended chain id. A reference whose `alt_loc` is neither empty nor `A` is counted as not drawn, since 3Dmol.js loads only blank and A conformers from PDB text. The final review amended the name check: it is skipped when a finding's atom name is empty, so unnamed ligand atoms are drawn (`test_unnamed_ligand_atoms_are_drawn`). The final Codex gate fix makes `show_3d` raise `ValueError` for a molecule written as PDB text with more than 99,999 atoms, checked by atom count before conversion (`test_structure_over_99999_atoms_raises_before_drawing`); the parse-based overflow check in `_pdb_records` remains only as a second check.
