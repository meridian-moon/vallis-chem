#ifndef OEHEALTH_DATA_ALLEN_1987_H
#define OEHEALTH_DATA_ALLEN_1987_H

#include "data/row_span.h"

namespace OEHEALTH::data {

/// \brief One usable row of the Allen et al. (1987) table.
///
/// Rows come from src/data/allen_1987_organic_bonds.csv in file order, which
/// is the order the matcher tries them: the first row whose pattern matches
/// a bond gives its reference. Text fields are UTF-8.
struct AllenRow {
    /// Position in the extracted CSV (1 to 742), stable across reordering.
    int row;
    /// The paper's bond label, e.g. "Csp3-Csp3".
    const char* bond;
    /// The paper's substructure text.
    const char* substructure;
    /// Atoms mapped 1 and 2 are the two atoms of the bond.
    const char* smarts;
    /// Mean length in angstroms.
    double d;
    /// Sample standard deviation in angstroms.
    double sigma;
    /// Number of observations.
    int n;
};

/// \brief The usable rows, in matching order.
RowSpan<AllenRow> allen_rows();

} // namespace OEHEALTH::data

#endif // OEHEALTH_DATA_ALLEN_1987_H
