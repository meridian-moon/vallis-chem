# Ligand checks are origin agnostic and use the chemistry the molecule carries

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 1)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**Ligand checks are origin agnostic and use the chemistry the molecule
carries.** Connectivity, bond orders, formal charges and hydrogen counts
come from the molecule as given, including bond orders OEChem's PDB
reader assigned from the coordinates; the checks do not look up a
ligand's chemistry by name. Aromaticity is the one perceived property:
it is recomputed from those bond orders with OEChem's OpenEye
aromaticity model on the copy the checks work on, so a pattern written
for that model matches however the input was read. When the
reader infers bond orders wrongly for a badly distorted ligand, the checks
judge the molecule as the reader understood it, as `clashes` assesses the
atoms as given. Rejected: chemistry from the wwPDB Chemical Component
Dictionary (a large external data dependency, and a deposited structure
and a model of the same complex would be checked differently); different
handling for modeled and deposited structures (the owner asked that the
checks "just check the structure it is given").

## What implementation changed

From 2026-11-21-ligand-allen-table.md: Plan 1 built the part of this decision that the working copy carries. `WorkingCopy` (`src/ligand/working_copy.cpp`) copies each atom's atomic number, formal charge, implicit hydrogen count and isotope, and each bond's order, from the molecule as given, with no lookup by residue name. It then calls `assign_openeye_aromaticity` (`src/ligand/allen_matcher.cpp`), which clears the aromatic flags and reassigns them with the OpenEye model, on the copy only. The `WorkingCopy.AromaticityIsReassignedWithTheOpenEyeModel` test covers this. The fixtures are read as PDB files and one SDF, so OEChem's bond perception is what the matcher sees. The assessments that apply the decision to findings are Plan 2's.

From 2026-11-25-ligand-geometry-assessments.md: The working copy's `prepare_for_matching` in `src/ligand/working_copy.cpp` now runs QuacPac's `OEHypervalentNormalization` before it clears and reassigns aromaticity with the OpenEye model, so aromaticity is no longer the only property recomputed on the copy (decision 14 records the amendment). The input molecule is still never modified, and the checks still take connectivity, bond orders, charges and hydrogen counts as given. `OERemoveFormalCharge` is not used, so protonation stays as the molecule carries it.
