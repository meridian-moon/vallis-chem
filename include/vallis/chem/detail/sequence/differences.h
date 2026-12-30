/// \file differences.h
/// \brief The differences between the two sequences of a pairwise alignment.
#pragma once

#include "vallis/chem/detail/sequence/align.h"

#include <cstddef>
#include <string_view>
#include <vector>

namespace vallis::chem::detail::sequence {

/// \brief What a difference does to `a` to give `b`.
enum class DifferenceKind {
    SUBSTITUTION, ///< One letter of `a` replaced by another letter of `b`.
    INSERTION,    ///< Residues of `b` with none of `a`.
    DELETION,     ///< Residues of `a` with none of `b`.
    DELINS        ///< Residues of `a` replaced by residues of `b`.
};

/// \brief One difference; positions are 0-based and spans half-open.
///
/// A side with no residues has `begin == end`: the position between its neighbours.
struct Difference {
    DifferenceKind kind = DifferenceKind::SUBSTITUTION;
    /// The run lies before the first or after the last `MATCH` column.
    bool terminal = false;
    std::size_t a_begin = 0; ///< Replaced positions of `a`.
    std::size_t a_end = 0;
    std::size_t b_begin = 0; ///< Observed positions of `b`.
    std::size_t b_end = 0;

    bool operator==(const Difference& other) const {
        return kind == other.kind && terminal == other.terminal && a_begin == other.a_begin &&
               a_end == other.a_end && b_begin == other.b_begin && b_end == other.b_end;
    }
};

/// \brief The differences inside the span of an alignment, in column order.
///
/// Each column of a `MATCH` run whose letters differ is a `SUBSTITUTION`; letters are compared
/// exactly, so `a` and `A` differ. All the gap runs between two `MATCH` runs are one
/// difference: an `INSERTION`, a `DELETION`, or a `DELINS` when they hold residues of both
/// sequences. Before the first and after the last `MATCH` run (everywhere, when there is
/// none) each run is its own difference with `terminal` set. Neighbouring runs of one kind are
/// read as one run, and a run of length 0 is skipped. `a` is the reference side by convention.
///
/// \param alignment An alignment of `a` and `b`.
/// \param a The first sequence.
/// \param b The second sequence.
/// \returns The differences; empty when the aligned region is identical.
/// \throws std::invalid_argument when the alignment does not fit the sequences: a span ends
/// past its sequence or begins after its end, the lengths of the runs do not add up to the
/// spans, or a run has no known kind.
std::vector<Difference> differences(const Alignment& alignment, std::string_view a,
                                    std::string_view b);

} // namespace vallis::chem::detail::sequence
