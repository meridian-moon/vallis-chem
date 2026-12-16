#ifndef VALLIS_MOLHEALTH_SRC_LIGAND_ALLEN_MATCHER_H
#define VALLIS_MOLHEALTH_SRC_LIGAND_ALLEN_MATCHER_H

#include "data/allen_1987.h"
#include "ligand/working_copy.h"

#include <oechem.h>

#include <vector>

namespace Vallis::MolHealth::ligand {

/// \brief An eligible small-molecule bond and the Allen row that describes it.
struct BondMatch {
    /// A bond of the original molecule.
    const OEChem::OEBondBase* bond;
    /// The first matching row, or nullptr when none matches.
    const data::AllenRow* row;
};

/// \brief For each bond, the first row in ``rows`` whose pattern matches it, or nullptr.
///
/// A row matches a bond when a match of its pattern puts the atoms mapped 1
/// and 2 on the bond's two atoms, in either order. ``mol`` must be drawn by
/// prepare_for_matching. Throws std::logic_error when any row's SMARTS does
/// not parse, which is a defect in the generated table; every row is compiled
/// before matching starts, so the error does not depend on the molecule.
std::vector<const data::AllenRow*> first_matching_rows(
    const OEChem::OEMolBase& mol, const std::vector<const OEChem::OEBondBase*>& bonds,
    data::RowSpan<data::AllenRow> rows);

/// \brief The eligible bonds, in original bond-index order, each with its first matching row.
///
/// A bond is eligible when at least one of its atoms is in a small-molecule
/// residue, neither atom is a hydrogen or a metal, and neither repeats an
/// earlier atom name in its small-molecule residue. Each bond appears once,
/// however many small-molecule residues it joins.
std::vector<BondMatch> match_allen_rows(const WorkingCopy& copy,
                                        data::RowSpan<data::AllenRow> rows = data::allen_rows());

} // namespace Vallis::MolHealth::ligand

#endif // VALLIS_MOLHEALTH_SRC_LIGAND_ALLEN_MATCHER_H
