# Bond angles and strain energy wait for the strain round

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 9)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**Bond angles and strain energy wait for the strain round.** Strain
energy needs a decision on how to relax a ligand and which energy model
to trust. Allen (1987) has no angles, and the angle source considered
(an MMFF94 minimization of a copy of the ligand) depends on the same
relaxation question. The owner chose to design strain first. Rejected:
MMFF94-based angle targets in this round (they would settle the
relaxation question by default).

## What implementation changed

From 2026-11-21-ligand-allen-table.md: No change.

From 2026-11-25-ligand-geometry-assessments.md: No change.
