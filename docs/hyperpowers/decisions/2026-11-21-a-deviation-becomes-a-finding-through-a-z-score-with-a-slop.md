# A deviation becomes a finding through a Z-score with a slop added in quadrature

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 7)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**A deviation becomes a finding through a Z-score with a slop added in
quadrature.** For each bond, σ_eff = √(σ² + slop²) and
Z = (observed − d) / σ_eff, with slop 0.02 Å by default. |Z| ≥ 4 is a
WARNING and |Z| ≥ 10 an ERROR, the thresholds `bond_lengths` uses. The
slop stands for the structure's own coordinate error, which Allen's σ (the
spread of crystal measurements, as small as 0.003 Å) does not include.
Rejected: Allen's σ alone (4σ is 0.036 Å for an aryl CH2, a deviation many
correct models show); a fixed tolerance in Å (it ignores the difference
between a stiff and a soft bond, and its numbers are not comparable with
the protein Z-scores).

## What implementation changed

From 2026-11-21-ligand-allen-table.md: Plan 1 did not implement this decision: there is no Z-score, slop, threshold or finding yet. It supplies the `d`, `sigma` and `n` of the winning row through `AllenRow` and `BondMatch`, which Plan 2 will use for the Z-score. `tests/cpp/test_allen_table.cpp` checks that `sigma` is at least 0.003.

From 2026-11-25-ligand-geometry-assessments.md: `LigandBondLengthAssessment` computes sigma_eff as the root of sigma squared plus slop squared and Z as (observed minus d) over sigma_eff. `LigandBondLengthOptions` defaults are slop 0.02, warning Z 4 and error Z 10. The constructor throws `std::invalid_argument` for a non-finite or negative slop or threshold, or an error threshold below the warning threshold. A non-finite length is skipped and not counted, and a zero length stays an outlier. Metrics are `n_ligands`, `n_bonds`, `n_assessed`, `n_unmatched`, `n_outliers` and `rmsz`, and the NOT_APPLICABLE messages are as the spec states.
