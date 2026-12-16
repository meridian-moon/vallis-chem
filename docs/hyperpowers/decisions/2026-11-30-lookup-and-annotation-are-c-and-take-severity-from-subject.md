# Lookup and annotation are C++ and take severity from subject atoms

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 4)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**Lookup and annotation are C++ and take severity from subject atoms.**
`FindingIndex` flattens a result tree and answers by atom index and by
residue; its severity rollups count `SUBJECT` atoms only, and residues
also take the severity of `RESIDUE` findings. `annotate_molecule` writes
0 (no finding), 1 (INFO), 2 (WARNING) or 3 (ERROR) to every atom's
B-factor and to generic data tags, optionally spreading each residue's
worst severity to all its atoms. Rejected: Python-only helpers (the record
"C++ first" keeps logic in C++ with thin Python); counting context and
partner atoms in rollups (a buried atom's partner would be coloured as a
problem).

## What implementation changed

No change.
