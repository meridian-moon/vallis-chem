# One assessment per check

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 1)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**One assessment per check.** `missing_atoms`, `chain_breaks`,
`peptide_omega`, `ca_chirality` and `cbeta_deviation` are separate
`Assessment` subclasses, as each first-round check is. Each has its own
metrics and options and can run alone. Rejected: two grouped assessments,
`completeness` and `backbone` (their metrics and options would mix
unrelated checks, a WARN status would not say which check raised it, and
splitting them later would rename JSON fields); folding the checks into
`ramachandran` and `bond_lengths` (it would change the meaning of results
those assessments already publish).

## What implementation changed

From 2026-11-19-protein-health.md: No change.

From 2026-11-20-atom-integrity.md: The decision's list of separate assessments gained a sixth member, `atom_integrity` (`AtomIntegrityAssessment`, with `AtomIntegrityOptions`), which has its own metrics and options and runs alone like the other five. The first-round `bond_lengths`, `bond_angles` and `ramachandran` assessments were not folded together or merged with it; they only changed to skip measurements that cannot be computed.
