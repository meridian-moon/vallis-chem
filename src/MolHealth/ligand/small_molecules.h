#ifndef VALLIS_MOLHEALTH_SRC_LIGAND_SMALL_MOLECULES_H
#define VALLIS_MOLHEALTH_SRC_LIGAND_SMALL_MOLECULES_H

#include "vallis/chem/MolHealth/context.h"

#include <cstddef>
#include <vector>

namespace Vallis::MolHealth::ligand {

/// \brief Whether a residue is a small molecule for the ligand checks.
///
/// A residue is a small molecule unless it is a standard amino acid, its name
/// is in the AminoAcid or NucleicAcid category of OEBio's residue category
/// database (which lists polymer residues such as MSE, DA and PSU), or it has
/// fewer than two heavy atoms that are not metals (waters, single ions). The
/// rule is a name lookup and an atom count, so it takes in ligands, cofactors,
/// sugars, lipids, buffer molecules and covalent ligands however they are
/// bonded, which OEBio's complex splitter does not (it keeps N-glycans and
/// parts of covalent inhibitors in the protein).
bool is_small_molecule(const ResidueInfo& residue);

/// \brief Indices into StructureContext::GetResidues() of the small-molecule residues, in order.
std::vector<std::size_t> small_molecule_residues(const StructureContext& context);

} // namespace Vallis::MolHealth::ligand

#endif // VALLIS_MOLHEALTH_SRC_LIGAND_SMALL_MOLECULES_H
