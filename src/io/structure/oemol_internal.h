#pragma once
/// \file oemol_internal.h
/// \brief Helpers shared by oemol_from.cpp, oemol_to.cpp, chain_copies.cpp and their tests (not
/// installed).

#include <string>
#include <unordered_map>

#include "vallis/chem/io/structure/structure.h"

namespace OEChem {
class OEAtomBase;
class OEMolBase;
} // namespace OEChem

namespace vallis::chem::io::structure {

/// \brief True when \p mol carries no label ids and from_oemol would derive
/// the ones \p fingerprint records (from the molecule, its PDB pairs and its
/// MMCIF block).
///
/// to_oemol leaves label ids off a molecule only when this holds, so that
/// from_oemol gets exactly them back whatever else of the Structure was
/// edited.
bool derives_label_ids(const OEChem::OEMolBase& mol, const std::string& fingerprint);

/// \brief Where from_oemol puts each atom of \p mol: the chain, the residue and the atom of
/// models[0] of the Structure it gives.
std::unordered_map<const OEChem::OEAtomBase*, AtomRef> atom_refs(const OEChem::OEMolBase& mol);

/// \brief The label asym id that from_oemol derives for each atom of \p mol, a molecule whose
/// atoms carry no label ids: the subchains are named in the order of the residues, whatever the
/// header says. Empty when an atom carries label ids, which are then not derived.
std::unordered_map<const OEChem::OEAtomBase*, std::string> derived_subchains(
    const OEChem::OEMolBase& mol);

/// \brief True when to_oemol indexes the atoms it creates for \p model (an
/// element of \p s.models) by label atom id to resolve connection partners.
///
/// The reader resolves a partner's author atom name through models[0], and a
/// later model may give that label atom another author name. Only a model
/// after the first that has no bonds of its own, in a Structure with a
/// connection that becomes a bond, resolves partners at all.
bool needs_label_index(const Structure& s, const Model& model);

} // namespace vallis::chem::io::structure
