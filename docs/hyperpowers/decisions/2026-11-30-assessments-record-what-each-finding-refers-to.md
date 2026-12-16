# Assessments record what each finding refers to

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 1)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**Assessments record what each finding refers to.** Each C++ assessment
sets the finding's kind, each atom's role, and any extra location facts,
so C++, JSON and Python consumers all read the same meaning. Rejected:
adding only missing facts in C++ and interpreting finding codes in a
Python registry (the meaning would live in two places, every new code
would need a matching adapter, and JSON consumers would have to repeat the
interpretation; the partner atom and the ideal CB are known only inside
the assessments anyway); a report-level graph of deduplicated atoms and
relations that findings point into by id (suites would have to merge and
renumber the tables, one assessment's result would no longer stand alone,
against the record "Findings refer to atoms by copied identifiers, not
OpenEye pointers", and nothing requested needs graph queries).

## What implementation changed

No change.
