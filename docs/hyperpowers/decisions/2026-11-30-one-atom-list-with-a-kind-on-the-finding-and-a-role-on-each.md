# One atom list, with a kind on the finding and a role on each atom

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 2)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**One atom list, with a kind on the finding and a role on each atom.**
`Finding::kind` is a `FindingKind` (`ATOM`, `BOND`, `ANGLE`, `TORSION`,
`CONTACT`, `LINK`, `GROUP`, `RESIDUE`) and `AtomRef::role` is an
`AtomRole` (`SUBJECT`, `CONTEXT`, `PARTNER`). Every current code fits one
kind; the table under Finding kinds and roles fixes each one. Rejected:
separate typed lists per finding (`bonds`, `contacts`, `residues`,
`points`), which can describe a finding with two shapes but leaves most
lists empty and makes every consumer walk several lists; no current code
has two shapes.

## What implementation changed

No change.
