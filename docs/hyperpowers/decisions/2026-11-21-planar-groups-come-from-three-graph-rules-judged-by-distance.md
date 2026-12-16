# Planar groups come from three graph rules, judged by distance to the best plane

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 8)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**Planar groups come from three graph rules, judged by distance to the
best plane.** The groups are aromatic rings of five or six atoms with the
heavy atoms bonded to them, non-aromatic double bonds between C, N with at
most three connections, O and divalent S with their heavy neighbours, and
amide-like groups (stated
exactly under `ligand_planarity`). A group's largest atom distance from
its least-squares plane of 0.10 Å or more is a WARNING and 0.25 Å or more
an ERROR. 0.25 Å is the PoseBusters limit, which every crystal ligand in
its Astex Diverse and PoseBusters Benchmark sets passes by a wide margin
(Buttenschoen, Morris and Deane, Chem. Sci. 2024, 15, 3130); 0.10 Å is
five times the 0.020 Å plane `dist_esd` of the CCP4 monomer library (for
example `PHE.cif` and `ATP.cif` in CCP4 9). Rejected: PoseBusters' groups
alone, aromatic rings and C=C bonds (they miss carbonyls and amides);
planarity judged against a relaxed copy of the ligand (deferred with
decision 9).

## What implementation changed

From 2026-11-21-ligand-allen-table.md: Plan 1 did not implement this decision: there are no planar groups, plane fit or planarity assessment yet. It supplies the working copy, with OpenEye aromaticity and a map from each copy atom to its original atom, which those groups will be built on.

From 2026-11-25-ligand-geometry-assessments.md: `src/ligand/planar_groups.cpp` builds the three group kinds on the normalized working copy, and `src/geometry/plane_fit.cpp` fits the plane with a Jacobi eigenvalue routine. `LigandPlanarityOptions` defaults are 0.10 and 0.25 Angstrom. During execution the `double_bond` rule was limited so an N atom has at most three connections, because normalization draws amine N-oxides, aminimides and ammonium ylides with a four-connected nitrogen. An ideal trimethylamine N-oxide had failed at 1.386 Angstrom. `PlanarGroups.SmallAndExcludedDoubleBondsGiveNoGroup` covers the amine N-oxide and the ammonium ylide, `PlanarGroups.AminimideKeepsOnlyItsAcylGroup` the aminimide, and the README states the rule. After the finish the second-double-bond exclusion was narrowed to cumulated atoms (two or more double or triple bonds and at most two connections), so nitro groups, nitrones, azoxy groups and the N=O of a pyridine N-oxide, which normalization draws with two double bonds on a three-connected N, form groups, while allenes, ketenes, isocyanates, azides and diazo compounds still do not. `PlanarGroups.NitroNitroneAndNOxideGiveDoubleBondGroups` pins this.
