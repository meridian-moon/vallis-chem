# Facts only an assessment knows are recorded where they are found

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 3)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**Facts only an assessment knows are recorded where they are found.**
`buried_unsatisfied_hbonds` adds the nearest candidate partner as a
`PARTNER` atom, `missing_atoms` fills `missing_atom_names`,
`cbeta_deviation` adds the `ideal_cb` point, and `make_atom_ref` fills
`alt_loc`. Rejected: recovering them later from the molecule (the partner
and the ideal position depend on the assessment's own rules, and a
structure read with every alternate location has several atoms with the
same chain, residue and name).

## What implementation changed

No change.
