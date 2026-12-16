# The first matching row in the curated file wins

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 6)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**The first matching row in the curated file wins.** Every usable row
carries a SMARTS pattern whose first two mapped atoms are the bond. Rows
are ordered within each bond type from specific to general, so a row such
as "C*-Car (overall)" serves as the fallback for its bond type, and the
first row whose pattern matches a bond gives its reference. Rejected: a
computed specificity score (harder to review and test than an order);
averaging every matching row (rows overlap by design, and an average has
no published meaning).

## What implementation changed

From 2026-11-21-ligand-allen-table.md: Implemented in `first_matching_rows` and `match_allen_rows` (`src/ligand/allen_matcher.cpp`). Rows are tried in file order, and the first row whose match maps atoms 1 and 2 onto the bond, in either order, wins. Every row is compiled up front, so an invalid SMARTS throws `std::logic_error` on every call, and `SetMaxMatches(0)` removes OEChem's 1024-match cap. The tests are `FirstMatchingRows.*`, `AllenRows.EveryUsableRowWinsForItsExample` and `AllenRows.NegativeExamplesDoNotWin`. The first checks that each usable row wins on its example, with implicit and with explicit hydrogens. The second checks the `negative_smiles` examples (207 rows carry one). `AllenMatcher.FixtureMatchCountsWithTheCuratedTable` pins the matched and unmatched counts on the fixtures.

From 2026-11-25-ligand-geometry-assessments.md: The matcher and the first-match rule are unchanged. Row 41's pattern gained single-ring exclusions (pyridine-like and azole-like nitrogen) so it does not shadow row 42 for heteroaromatic borane adducts, and the rewritten rows 515, 548 and 652 are adjusted for order and for both input drawings. The test `AllenRows.EveryRedrawnRowWinsForTheOtherDrawing` checks that each redrawn row also wins for the other drawing. Row 548's negative still stops row 547 winning.
