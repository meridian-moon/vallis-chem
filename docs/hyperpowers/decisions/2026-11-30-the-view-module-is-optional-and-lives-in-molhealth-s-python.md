# The view module is optional and lives in MolHealth's Python package

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 6)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**The view module is optional and lives in MolHealth's Python package.**
`vallis.chem.MolHealth.view` is installed by the `view` extra, which depends on
`cnotebook>=4.0`; the core package never imports it. Rejected: putting the
drawing code in cnotebook (two repositories would change and release in
step, and cnotebook would depend on MolHealth's data model); keeping it
only in the demo notebook (not reusable and not tested).

## What implementation changed

No change.
