/// \file near.h
/// \brief Residues within a distance of given atoms.
#pragma once

#include "vallis/chem/hierarchy/residue_table.h"

#include <cstddef>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::hierarchy {

/// \brief Which atoms and residues ``residues_near`` considers.
struct NearOptions {
    /// Measure to the heavy atoms of the searched residues only. The query atoms are all used as
    /// given, hydrogens included.
    bool heavy_atoms_only = true;
    /// Leave out every residue that contains a query atom.
    bool exclude_residues_of_query = true;
};

/// \brief The indices of the residues with an atom within a radius of any query atom, in table
/// order.
///
/// Distances are computed in double precision, and one equal to the radius counts as within it.
/// Atoms with a non-finite coordinate are near nothing.
///
/// \param table The residues to search, built from mol.
/// \param mol The molecule the coordinates come from.
/// \param atom_indices The query atoms, as OEChem atom indices; repeats are allowed. An empty list
///     gives an empty result.
/// \param radius The distance in angstroms; 0 is allowed.
/// \param options Which atoms and residues to consider.
/// \throws std::invalid_argument if the radius is negative or not finite, if mol has no atom with
///     one of the query indices, or if the table names an atom that mol does not have.
std::vector<std::size_t> residues_near(const ResidueTable& table, const OEChem::OEMolBase& mol,
                                       const std::vector<std::size_t>& atom_indices, double radius,
                                       const NearOptions& options = {});

} // namespace vallis::chem::hierarchy
