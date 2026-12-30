/// \file construct.h
/// \brief The construct of a chain: its residue sequence and which positions are observed.
#pragma once

#include "vallis/chem/annotation/sequence.h"

#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::io::structure {
struct Entity;
struct Structure;
} // namespace vallis::chem::io::structure

namespace vallis::chem::annotation {

/// \brief The positions of one chain, in construct order.
struct Construct {
    std::string entity_id;                  ///< The header entity, empty without one.
    std::vector<ConstructResidue> residues; ///< One per construct position.
    bool from_entity = false;               ///< True when the header's entity sequence gave it.
};

/// \brief The parent standard residue of each modified residue the header's MODRES records name.
std::map<std::string, std::string> modres_parents(
    const vallis::chem::io::structure::Structure& header);

/// \brief True for a polymer entity with a full sequence whose polymer type is a polypeptide
/// (or not given, as in PDB-format records): the entities a construct can come from.
bool is_polypeptide_entity(const vallis::chem::io::structure::Entity& entity);

/// \brief True when ``text`` equals the upper-case ``upper`` ignoring case.
///
/// The mmCIF reader keeps SEQADV conflict text as written (lower case in wwPDB files) and the
/// PDB reader gives it upper case, so header text is compared this way.
bool equals_ignoring_case(std::string_view text, std::string_view upper);

/// \brief Build the construct of a chain.
///
/// With a polypeptide entity of the molecule's header whose strands include ``chain``, the
/// construct is the entity sequence: observed residues sit at their ``label_seq_id`` (or, when
/// the label ids were derived, as for a PDB-format record, where their sequence aligns, with
/// REMARK 465 records locating the gaps) and expression tags come from SEQADV records.
/// Otherwise it is the chain's observed protein residues in residue order. An unknown residue
/// is ``X``, and a residue that is ``X`` sits on an entity ``X`` only where the entity names
/// it, so a code-less ligand the entity lists elsewhere does not take an ``UNK`` position.
/// Every observed key carries ``chain`` and ``component``. An unobserved position is an
/// expression tag when a SEQADV names its estimated author number: counted from the one
/// observed neighbour of a terminal run, and inside a run only when the flanking author numbers
/// leave exactly the run's length between them, since otherwise nothing says which numbers the
/// run holds.
/// Throws std::invalid_argument when the chain has no protein residues, or when its residues
/// cannot sit on identical letters of the entity sequence.
Construct build_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                          const std::string& component = "");

/// \brief build_construct with the molecule's header already read by io's ``from_oemol``, so a
/// caller that builds several chains (annotate_from_header) parses the header once.
Construct build_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                          const std::string& component,
                          const vallis::chem::io::structure::Structure& header);

} // namespace vallis::chem::annotation
