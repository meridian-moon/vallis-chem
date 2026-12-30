/// \file matrices.h
/// \brief NCBI's residue scoring matrices.
#pragma once

namespace vallis::chem::detail::sequence {

/// \brief How a pair of residue letters is scored.
enum class Matrix {
    BLOSUM62,
    BLOSUM80,
    PAM30,
    PAM70,
    MATCH_MISMATCH ///< Identity scoring, which has no table.
};

/// \brief The score of two residue letters in one of NCBI's matrices.
///
/// The letters are `ARNDCQEGHILKMFPSTWYVBZX*`, in either case; any other letter scores as
/// `X`.
///
/// \throws std::invalid_argument for `Matrix::MATCH_MISMATCH`, which the aligner scores
/// itself, and for a value that names no enumerator.
int matrix_score(Matrix matrix, char a, char b);

} // namespace vallis::chem::detail::sequence
