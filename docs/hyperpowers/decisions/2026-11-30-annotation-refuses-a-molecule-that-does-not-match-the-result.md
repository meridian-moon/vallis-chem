# Annotation refuses a molecule that does not match the result

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 5)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**Annotation refuses a molecule that does not match the result.** Atom
indices are meaningful only for the molecule that was assessed, so
`annotate_molecule` checks every atom the result references against every
identifier the reference copies (name, residue name, chain, residue
number, insertion code, alternate location) before writing anything, and
throws `std::invalid_argument` (Python `ValueError`) on a mismatch. The
check covers referenced atoms only: atoms the result does not reference,
and coordinates, are not compared, so a result with no findings checks
nothing. Rejected: writing what matches and skipping the rest (a copy that
was modified, or a different molecule, would be annotated wrongly without
any sign); storing a fingerprint of the whole molecule in the result (a
new kind of field on every result for a check that the referenced atoms
already make in practice).

## What implementation changed

No change.
