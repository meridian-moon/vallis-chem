/// \file align.h
/// \brief Semi-global affine-gap alignment of a construct to a reference sequence.
#pragma once

#include <string_view>
#include <vector>

namespace vallis::chem::detail::sequence {

/// \brief The kind of one alignment run.
enum class RunType {
    MATCH,          ///< Reference and construct positions aligned (identical or not).
    REFERENCE_ONLY, ///< Reference residues with no construct position.
    CONSTRUCT_ONLY  ///< Construct positions with no reference residue.
};

/// \brief A stretch of an alignment of one type.
struct Run {
    RunType type = RunType::MATCH;
    int reference_begin = -1; ///< 1-based; -1 for a CONSTRUCT_ONLY run.
    int construct_begin = -1; ///< 1-based; -1 for a REFERENCE_ONLY run.
    int length = 0;
};

/// \brief The runs of an alignment and its score.
struct AlignmentResult {
    std::vector<Run> runs;
    int score = 0;
};

/// \brief The BLOSUM62 score of two residue letters; any letter outside the matrix scores as `X`.
int blosum62_score(char a, char b);

/// \brief Align a construct to a reference with a Gotoh affine-gap dynamic programme.
///
/// A gap of length `k` costs `gap_open + (k - 1) * gap_extend`. With
/// `free_reference_end_gaps`, reference residues before the first and after the last
/// aligned construct position cost nothing; leading and trailing gaps in the construct
/// cost as internal gaps. Ties break toward a match, then a gap in the construct
/// (REFERENCE_ONLY), then a gap in the reference (CONSTRUCT_ONLY); among equal ends, the
/// one with the fewest reference residues wins.
AlignmentResult align_semi_global(std::string_view reference, std::string_view construct,
                                  int gap_open, int gap_extend,
                                  bool free_reference_end_gaps = true);

} // namespace vallis::chem::detail::sequence
