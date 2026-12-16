# The JSON schema goes to version 2, and MolHealth to 0.3.0

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 9)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**The JSON schema goes to version 2, and MolHealth to 0.3.0.** The new
fields are added to every atom and finding object. MolHealth is 0.x, so a
minor version marks the change. Rejected: keeping schema version 1 (a
reader could not tell whether `kind` and `role` are present).

## What implementation changed

No change.
