# Bond reference values come from Allen et al. (1987)

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 4)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**Bond reference values come from Allen et al. (1987).** Each assessed
bond is compared with the mean `d` and standard deviation `sigma` of the
table row that describes its chemical environment. The table gives
crystallographic means from the Cambridge Structural Database for 685 bond
environments. Rejected: MMFF94 reference bond lengths (`r0` is 1.374 Å for
an aromatic C–C bond, while MMFF's own minimized geometries put that bond
at 1.39–1.40 Å); sums of covalent radii by bond order (too crude for
aromatic and conjugated bonds); targets from an MMFF94 minimization of a
copy of each ligand (it is half of a local strain calculation and waits
for the strain round, decision 9); CCDC Mogul (needs a CSD license);
CCP4 AceDRG's tables (172 MB keyed by AceDRG's own atom types, which
would have to be reimplemented).

## What implementation changed

From 2026-11-21-ligand-allen-table.md: Implemented as data. `src/data/allen_1987_organic_bonds.csv` holds all 742 extracted rows: 598 are `use = yes` and 144 are `use = no`. `src/data/allen_1987.cpp` and `src/data/allen_1987.h` expose each usable row's number, label, substructure, SMARTS, `d`, `sigma` and `n` through `allen_rows()`. The rows were curated task by task, and a reviewer other than the pattern's author filled each `reviewed` cell. Comparing bond lengths with these values is Plan 2's.

From 2026-11-25-ligand-geometry-assessments.md: `LigandBondLengthAssessment` compares each matched bond with the Allen row's `d` and `sigma` from `src/data/allen_1987.cpp`. Findings carry the row number, `sigma`, `sigma_eff` and `n` as details. Nineteen rows were rewritten so they still match after the working copy is normalized; their values did not change.
