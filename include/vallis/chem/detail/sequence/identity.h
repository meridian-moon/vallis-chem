/// \file identity.h
/// \brief The fraction of identical columns in a pairwise alignment.
#pragma once

#include "vallis/chem/detail/sequence/align.h"

#include <optional>
#include <string>
#include <string_view>

namespace vallis::chem::detail::sequence {

/// \brief Which columns identity counts, and which it counts as identical.
///
/// Letters are compared exactly, so `a` and `A` differ.
struct IdentityOptions {
    /// False: the columns before the first and after the last identical column are not counted.
    bool include_end_gaps = true;
    /// A column is not counted when any letter it holds is in this set. A gap column holds one
    /// letter, so it is dropped when that letter is in the set.
    std::string ignore;
    /// A column where either letter is this character counts as identical, a gap column that
    /// holds it included.
    std::optional<char> wildcard;
};

/// \brief Identical columns divided by counted columns.
///
/// A column is any column of a `MATCH` or gap run, so only the alignment's span is read.
/// Ignored columns are removed first and the end columns after them.
///
/// \param alignment An alignment of `a` and `b`.
/// \param a The first sequence.
/// \param b The second sequence.
/// \param options Which columns count.
/// \returns A value from 0 to 1; 0 when no column is counted.
/// \throws std::invalid_argument when the alignment does not fit the sequences: a span ends
/// past its sequence or begins after its end, the lengths of the runs do not add up to the
/// spans, or a run has no known kind.
double identity(const Alignment& alignment, std::string_view a, std::string_view b,
                const IdentityOptions& options = {});

} // namespace vallis::chem::detail::sequence
