/// \file align.h
/// \brief Pairwise sequence alignment with affine gaps: global, semi-global, local, and global
/// with free gaps where a chain is broken.
#pragma once

#include "vallis/chem/detail/sequence/matrices.h"

#include <cstddef>
#include <optional>
#include <string_view>
#include <vector>

namespace vallis::chem::detail::sequence {

/// \brief Which part of the two sequences an alignment covers.
enum class AlignMode {
    GLOBAL, ///< Both sequences from end to end. Free end gaps make it semi-global.
    LOCAL   ///< The highest-scoring region (Smith-Waterman).
};

/// \brief The cost of a gap, subtracted from the score.
///
/// A gap of `n` residues costs `open + (n - 1) * extend`. Both costs are zero or positive;
/// Biopython's `open_gap_score` is `-open` and its `extend_gap_score` is `-extend`.
struct GapCost {
    double open = 10.0;  ///< Cost of the first residue of a gap.
    double extend = 1.0; ///< Cost of each further residue.

    bool operator==(const GapCost& other) const {
        return open == other.open && extend == other.extend;
    }
};

/// \brief The costs of gaps at the ends of a global alignment.
///
/// Each field names the sequence whose residues hang over that end, unaligned. An end is
/// free when its cost is `{0, 0}`. With Biopython's target as `a` and its query as `b`,
/// `a_leading` is `query_left`, `a_trailing` is `query_right`, `b_leading` is `target_left`
/// and `b_trailing` is `target_right`.
struct EndGapCosts {
    GapCost a_leading;  ///< Residues of `a` before the first residue of `b`.
    GapCost a_trailing; ///< Residues of `a` after the last residue of `b`.
    GapCost b_leading;  ///< Residues of `b` before the first residue of `a`.
    GapCost b_trailing; ///< Residues of `b` after the last residue of `a`.

    bool operator==(const EndGapCosts& other) const {
        return a_leading == other.a_leading && a_trailing == other.a_trailing &&
               b_leading == other.b_leading && b_trailing == other.b_trailing;
    }
};

/// \brief How align scores two sequences and how many alignments it returns.
struct AlignOptions {
    AlignMode mode = AlignMode::GLOBAL;
    /// How two aligned letters score. The NCBI matrices take letters in either case and score
    /// an unknown letter as `X` (see matrix_score).
    Matrix matrix = Matrix::BLOSUM62;
    /// Score of two identical characters. `Matrix::MATCH_MISMATCH` only; `A` and `a` differ.
    double match = 1.0;
    /// Score of two different characters. `Matrix::MATCH_MISMATCH` only.
    double mismatch = -1.0;
    /// Cost of a gap that is not at an end.
    GapCost internal;
    /// Costs of the gaps at the ends. Unset, the ends are ordinary gaps of cost `internal`.
    /// `AlignMode::LOCAL` ignores it.
    std::optional<EndGapCosts> end_gaps;
    /// A character that scores 0 against every character, itself included, with every matrix.
    /// It is compared exactly, so `X` does not stand for `x`.
    std::optional<char> wildcard;
    /// The most alignments to return; at least 1.
    std::size_t max_alignments = 1;

    bool operator==(const AlignOptions& other) const {
        return mode == other.mode && matrix == other.matrix && match == other.match &&
               mismatch == other.mismatch && internal == other.internal &&
               end_gaps == other.end_gaps && wildcard == other.wildcard &&
               max_alignments == other.max_alignments;
    }
};

/// \brief The kind of one alignment run.
enum class RunKind {
    MATCH,  ///< Residues of `a` and `b` aligned with each other, identical or not.
    A_ONLY, ///< Residues of `a` with none of `b`: a gap in `b`.
    B_ONLY  ///< Residues of `b` with none of `a`: a gap in `a`.
};

/// \brief A stretch of an alignment of one kind.
struct Run {
    RunKind kind = RunKind::MATCH;
    std::size_t length = 0; ///< Number of columns.

    bool operator==(const Run& other) const { return kind == other.kind && length == other.length; }
};

/// \brief One alignment of two sequences, `a` and `b`.
///
/// Positions are 0-based and spans half-open. The runs cover `[a_begin, a_end)` and
/// `[b_begin, b_end)` in order, and neighbouring runs differ in kind. A global alignment
/// spans both sequences completely, gaps at the ends included.
struct Alignment {
    double score = 0.0;
    std::size_t a_begin = 0;
    std::size_t a_end = 0;
    std::size_t b_begin = 0;
    std::size_t b_end = 0;
    std::vector<Run> runs;

    bool operator==(const Alignment& other) const {
        return score == other.score && a_begin == other.a_begin && a_end == other.a_end &&
               b_begin == other.b_begin && b_end == other.b_end && runs == other.runs;
    }
};

/// \brief Align two sequences with a Gotoh affine-gap dynamic programme.
///
/// One character is one position.
///
/// **Gaps.** A gap in one sequence may directly follow a gap in the other; each is charged
/// on its own. In `AlignMode::GLOBAL` with `end_gaps` set, residues of `a` before all of `b`
/// cost `a_leading` and those after all of `b` cost `a_trailing`, and the same for `b`; every
/// other gap costs `internal`.
///
/// **Local alignments.** No score falls below 0. An alignment starts after the last point
/// where its running score is 0 and ends where it first reaches the best score, so it never
/// has a zero-scoring stretch at either end. These are the alignments Biopython reports.
///
/// **Which alignments, and in what order.** Only alignments with the best score are
/// returned, up to `max_alignments` of them, without repeats. They are compared from the end
/// backwards:
///
/// 1. By end cell, the pair of positions where the traceback starts: smallest end in `a`,
///    then smallest end in `b`. A local alignment ends at its end cell. A global alignment
///    has a choice only when `end_gaps` makes a trailing end free (`{0, 0}`): the free
///    trailing residues follow the end cell, so `AA` against `A` with the ends of `a` free
///    aligns the first `A` and leaves the second over. Otherwise the end cell is the end of
///    both sequences.
/// 2. By the first step, from the end cell backwards, where they differ: MATCH before A_ONLY
///    before B_ONLY.
///
/// Ties are found by comparing sums of doubles exactly. They are therefore exact when a
/// double holds every score and cost exactly, as it does integers and halves; with costs such
/// as 0.1, rounding can separate alignments whose scores are equal on paper.
///
/// **Cost.** Time is O(len(a) * len(b)), plus O(len(a) + len(b)) for each alignment returned.
/// The traceback takes 2 bytes for each of the (len(a) + 1) * (len(b) + 1) cells, about 50 MB
/// for two sequences of 5,000 residues; everything else is linear in the lengths and in the
/// number of best end cells and alignments returned.
///
/// \param a The first sequence.
/// \param b The second sequence.
/// \param options Scoring, mode and number of alignments.
/// \returns The alignments, best first; empty when a sequence is empty and when no local
/// alignment scores above 0.
/// \throws std::invalid_argument for a `max_alignments` of 0, a negative gap cost, a cost or
/// score that is not finite, or scores that add up beyond the range of a double. Options are
/// checked even when a sequence is empty.
std::vector<Alignment> align(std::string_view a, std::string_view b, const AlignOptions& options);

/// \brief A place where two neighbors in a sequence are not linked in the chain, as beside a
/// loop that a structure does not show.
struct ChainBreak {
    /// The chain is broken before this 0-based position, from 1 to the length less 1.
    std::size_t before = 0;
    /// How many residues are missing there, when something tells, as residue numbers can. It is
    /// a preference only (see align_with_breaks); 0 prefers nothing, like no value.
    std::optional<std::size_t> missing;

    bool operator==(const ChainBreak& other) const {
        return before == other.before && missing == other.missing;
    }
};

/// \brief The breaks of two sequences, each list in order of position.
struct ChainBreaks {
    std::vector<ChainBreak> a;
    std::vector<ChainBreak> b;

    bool operator==(const ChainBreaks& other) const { return a == other.a && b == other.b; }
};

/// \brief Align two sequences from end to end with free gaps where a chain is broken.
///
/// This is align in `AlignMode::GLOBAL` with one change: residues of `b` without a partner that
/// lie at a break of `a` cost nothing, and the other way round. Without breaks the result is
/// the first alignment that align returns.
///
/// **Gaps at a break.** A run of residues of `b` without a partner is at the break of `a` before
/// position p when its place in the alignment is between the columns of `a[p - 1]` and `a[p]`.
/// Only the place counts, not whether `a[p - 1]` and `a[p]` have partners: of the runs A_ONLY 1,
/// B_ONLY 2, A_ONLY 1 the middle one is at a break before position 1 of `a`, and in A_ONLY 2,
/// B_ONLY 2 the second one is not. The same holds for `b`. A gap between linked residues costs
/// `internal`.
///
/// **End gaps.** They cost what `options` says, also at no cost. A break inside residues that
/// hang over an end has a gap only when residues of the other sequence lie between them.
///
/// **Which alignment.** Of the alignments with the best score it takes the one in which the
/// most breaks have a gap of exactly ChainBreak::missing residues, then the one in which the
/// most breaks have a gap, then the first in align's order. So `missing` decides only between
/// places that the letters and the links leave open, and a wrong value cannot cost score.
/// Scores are compared exactly, as in align, and the two counts as integers. With costs that a
/// double does not hold exactly, such as 0.1, rounding can decide before the counts do.
///
/// **Cost.** Time is O(len(a) * len(b)), whatever the number of breaks. The traceback takes 2
/// bytes per cell, as in align. Each break of `b` adds 24 bytes for each of its
/// `missing` residues, at most len(a) of them.
///
/// \param a The first sequence.
/// \param b The second sequence.
/// \param options Scoring. The mode must be `AlignMode::GLOBAL`; `max_alignments` is ignored.
/// \param breaks Where `a` and `b` are broken.
/// \returns The alignment. Its score is the sum of the pair scores less the costs of the gaps
/// that are not free. When a sequence is empty, an `Alignment` without runs.
/// \throws std::invalid_argument for `AlignMode::LOCAL`; for a break that is not between two
/// residues of its sequence, out of order or given twice; and for the gap costs and scores that
/// align refuses. Options and breaks are checked even when a sequence is empty.
Alignment align_with_breaks(std::string_view a, std::string_view b, const AlignOptions& options,
                            const ChainBreaks& breaks);

} // namespace vallis::chem::detail::sequence
