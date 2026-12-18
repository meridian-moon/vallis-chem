/// \file construct.h
/// \brief The construct of a chain: its residue sequence and which positions are observed.
#pragma once

#include "vallis/chem/MolAnnotation/sequence.h"

#include <string>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace Vallis::MolAnnotation {

/// \brief The positions of one chain, in construct order.
struct Construct {
    std::string entity_id;                  ///< The header entity, empty without one.
    std::vector<ConstructResidue> residues; ///< One per construct position.
    bool from_entity = false;               ///< True when the header's entity sequence gave it.
};

/// \brief Build the construct of a chain.
///
/// With a polypeptide entity of the molecule's header whose strands include ``chain``, the
/// construct is the entity sequence: observed residues sit at their ``label_seq_id`` and
/// expression tags come from SEQADV records. Otherwise it is the chain's observed protein
/// residues in residue order. Every observed key carries ``chain`` and ``component``.
/// Throws std::invalid_argument when the chain has no protein residues.
Construct build_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                          const std::string& component = "");

} // namespace Vallis::MolAnnotation
