# The working copy is drawn with QuacPac's hypervalent normalization

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 14)
- Recorded: 2026-11-25; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**The working copy is drawn with QuacPac's hypervalent normalization.**
Before aromaticity is reassigned, the working copy is passed to
`OEHypervalentNormalization` (OpenEye QuacPac), so a group drawn either
charge-separated or hypervalent reaches the row patterns in one drawing,
and every row gives the same result for either input drawing. A probe on
2026-11-24 showed what it does: `C[S+](C)[O-]` becomes `CS(=O)C`,
`C[S+2]([O-])([O-])C` becomes `CS(=O)(=O)C`, `CN=[S+][S-]` becomes
`CN=S=S`, perchlorate keeps one `[O-]`, nitro groups become `N(=O)=O`,
N-oxides `n(=O)`, azides `N=N#N`, diazo groups `C=N#N`, borane adducts
`B=N`, `B=P` and `B=S`, and sulfur and phosphorus ylides `S=C` and
`P=C`; carboxylates, ammonium ions and sulfate are unchanged. Rows are
written against these normalized drawings: the probe found the examples
of rows 41, 42, 49, 51, 162, 360, 368, 371, 620, 621, 625, 626, 627, 634
and 738 winning no row after normalization, and row 548's negative (a
charge-separated sulfoxide) now winning row 547, so these are rewritten;
the nitro and nitrate rows already match. The input molecule is never
changed. This amends decision 1, which named aromaticity as the only
property recomputed on the copy; the drawing is now the second, and
MolHealth links OEQuacPac beside OEChem and OEBio and needs its licence.
The owner decided this after Plan 1 (2026-11-24), when the final review
found rows disagreeing on the two drawings (rows 519, 522 and 523
against 704 and 709; 664 against 733), and asked that the toolkit's
normalization be used rather than a rule written in MolHealth.
`OERemoveFormalCharge`, which QuacPac's documentation pairs with this
function before tautomer enumeration, is not used: it changes
protonation (acetate to acetic acid, methylammonium to methylamine,
phosphate and sulfonate anions to acids), which is chemistry the
molecule carries under decision 1 and selects different Allen rows.
Rejected: a redrawing rule written in MolHealth for P, S, Cl and Se only
(it would leave the nitrogen rows untouched, but duplicates a toolkit
function); rewriting every affected row to accept both drawings (close
to a hundred rows re-curated and re-reviewed, with longer patterns);
requiring one drawing in the input (a structure from a tool that writes
the other would silently lose those bonds).

## What implementation changed

The working copy is drawn with QuacPac's `OEHypervalentNormalization` in `prepare_for_matching`, which runs before aromaticity is reassigned. The build links `OpenEye::OEQuacpac` in the root, test and SWIG CMake files. Nineteen Allen rows (41, 42, 49, 51, 162, 360, 368, 371, 515, 548, 620, 621, 625, 626, 627, 634, 652, 711 and 738) were rewritten, three more than the probe found. Rows 711, 515 and 652 broke under the same rule: the silatrane Si-N becomes Si=N, and Ph3P=N+=PPh3 is redrawn as Ph3P=N-P+Ph3. Row 41 also needed ring exclusions for heteroaromatic borane adducts, whose rings lose aromaticity when redrawn as B=N. Tests pin 20 drawings as the probe recorded them, so a QuacPac release that draws any differently fails before it changes row matching. The independent review of the rewritten rows found two changes in scope. Row 42 (B(4)-N(3) in pyrazaboles) now accepts any bond order around the B2N4 ring, so it also matches 4,5-dihydropyrazaboles, whose pyrazoline N-N bond is not aromatic. Row 548 (Car-S+-X2) no longer matches aryl sulfilimines or sulfonium ylides, because the normalization draws them with S=N and S=C and no S+; only sulfonium cations reach it.
