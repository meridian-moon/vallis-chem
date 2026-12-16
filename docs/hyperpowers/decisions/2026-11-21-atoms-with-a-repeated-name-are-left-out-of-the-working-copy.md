# Atoms with a repeated name are left out of the working copy

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 11)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**Atoms with a repeated name are left out of the working copy.** An atom
whose name repeats an earlier atom's name in the same residue (an
alternate location the reader kept) is left out of the working copy
together with its bonds, in every residue the copy reaches, protein
residues included, so no pattern matches across two alternate positions.
The owner decided this during Plan 1 (2026-11-22). Rejected: checking
repeated names in small-molecule residues only (a protein neighbour with
two positions would still give a pattern two copies of one atom).

## What implementation changed

From 2026-11-25-ligand-geometry-assessments.md: No change.
