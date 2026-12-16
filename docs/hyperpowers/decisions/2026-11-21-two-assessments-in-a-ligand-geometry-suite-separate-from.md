# Two assessments in a `ligand_geometry` suite, separate from `protein_health`

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 2)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**Two assessments in a `ligand_geometry` suite, separate from
`protein_health`.** `ligand_bond_lengths` and `ligand_planarity` are
separate `Assessment` subclasses, following the decision "One assessment
per check", and `make_ligand_geometry_suite()` groups them. Rejected:
giving `bond_lengths` a second reference for ligands (it would change the
meaning of results that check already publishes); adding the checks to
`protein_health` (its name and its recorded scope are protein-only).

## What implementation changed

From 2026-11-21-ligand-allen-table.md: Plan 1 did not implement this decision: there are no `Assessment` subclasses, no suite and no options structs yet. It built only what they will call: `small_molecule_residues`, `WorkingCopy` and `match_allen_rows`, all under `src/ligand/`.

From 2026-11-25-ligand-geometry-assessments.md: The two assessments, `LigandBondLengthAssessment` and `LigandPlanarityAssessment`, are separate `Assessment` subclasses, and `make_ligand_geometry_suite()` in `src/suite.cpp` groups them under the name `ligand_geometry`. Both are exported through `MolHealth.h`, the SWIG interface and the Python package, and are covered by `tests/cpp/test_ligand_suite.cpp` and `tests/python/test_ligand_geometry.py`. Protein `bond_lengths` and `protein_health` are unchanged.
