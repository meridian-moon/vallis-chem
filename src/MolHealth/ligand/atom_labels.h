#ifndef OEHEALTH_SRC_LIGAND_ATOM_LABELS_H
#define OEHEALTH_SRC_LIGAND_ATOM_LABELS_H

#include "oehealth/result.h"

#include <oechem.h>

#include <vector>

namespace OEHEALTH::ligand {

/// \brief Copies of atom references for messages, with a name for every atom.
///
/// SDF and SMILES input leaves atoms unnamed, so an unnamed atom is shown as
/// its element symbol and its index plus one (C12). Findings keep the real,
/// empty name; only messages use these.
std::vector<AtomRef> message_refs(const std::vector<const OEChem::OEAtomBase*>& atoms);

} // namespace OEHEALTH::ligand

#endif // OEHEALTH_SRC_LIGAND_ATOM_LABELS_H
