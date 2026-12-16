#ifndef VALLIS_MOLHEALTH_SRC_LIGAND_ATOM_LABELS_H
#define VALLIS_MOLHEALTH_SRC_LIGAND_ATOM_LABELS_H

#include "vallis/chem/MolHealth/result.h"

#include <oechem.h>

#include <vector>

namespace Vallis::MolHealth::ligand {

/// \brief Copies of atom references for messages, with a name for every atom.
///
/// SDF and SMILES input leaves atoms unnamed, so an unnamed atom is shown as
/// its element symbol and its index plus one (C12). Findings keep the real,
/// empty name; only messages use these.
std::vector<AtomRef> message_refs(const std::vector<const OEChem::OEAtomBase*>& atoms);

} // namespace Vallis::MolHealth::ligand

#endif // VALLIS_MOLHEALTH_SRC_LIGAND_ATOM_LABELS_H
