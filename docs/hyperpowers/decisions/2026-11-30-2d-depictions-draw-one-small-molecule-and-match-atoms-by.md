# 2D depictions draw one small molecule and match atoms by index

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 8)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**2D depictions draw one small molecule and match atoms by index.**
`depict_2d` draws the molecule when it is a single small molecule, or the
named residue of a complex, and highlights findings with OEDepict.
Atoms of an extracted residue are mapped back through their original
indices, so unnamed atoms (from SDF) still match. Rejected: matching by
atom name (SDF atoms are unnamed); depicting whole proteins (unreadable in
2D).

## What implementation changed

No change.
