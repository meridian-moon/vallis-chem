/// \file residue_table.h
/// \brief The residues of a molecule, looked up by key, chain and atom name.
#pragma once

#include "vallis/chem/hierarchy/residue_key.h"

#include <cstddef>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::hierarchy {

/// \brief One residue of a molecule, as plain values.
struct Residue {
    ResidueKey key; ///< The component is always empty.
    /// Every atom of the residue, alternate locations included, in atom index order.
    std::vector<std::size_t> atom_indices;
    /// The distinct non-blank alternate-location ids of the atoms, sorted.
    std::vector<char> alt_locs;
    /// Table indices of the residues at the same chain, number and insertion code with another
    /// name (microheterogeneity), in table order.
    std::vector<std::size_t> alternate_residues;
};

/// \brief The residues of a molecule in the order of their first atom index.
///
/// Atoms are grouped by the chain, number, insertion code and name of their OEChem residue data.
/// The chain is the extended chain id; the chain and the names are trimmed, and insertion codes go
/// through ``normalize_insertion_code``. Atoms without residue data form one residue whose key is
/// ``ResidueKey{}``.
///
/// The table copies what it needs and holds no pointer to the molecule. After a change to the
/// molecule's atoms or residue data, build a new table.
class ResidueTable {
public:
    explicit ResidueTable(const OEChem::OEMolBase& mol);

    /// \brief Every residue; a residue's position here is its residue index.
    const std::vector<Residue>& Residues() const;

    /// \brief The chain ids in order of first appearance.
    std::vector<std::string> Chains() const;

    /// \brief The residue indices of a chain in table order; empty for an unknown chain.
    std::vector<std::size_t> ResiduesInChain(const std::string& chain) const;

    /// \brief The indices of the residues equal to a key, in table order.
    ///
    /// Key equality ignores the name, so a microheterogeneous position gives several indices. A
    /// key with a component matches nothing.
    std::vector<std::size_t> Find(const ResidueKey& key) const;

    /// \brief The index of the residue equal to a key that also has exactly the key's name.
    ///
    /// An empty name is not a wildcard, unlike in ``SameName``.
    std::optional<std::size_t> FindNamed(const ResidueKey& key) const;

    /// \brief The indices of a residue's atoms of one name, one for each alternate location, in
    /// atom index order.
    ///
    /// Names are compared trimmed.
    ///
    /// \throws std::out_of_range if residue_index is not a residue index of this table.
    std::vector<std::size_t> FindAtoms(std::size_t residue_index,
                                       const std::string& atom_name) const;

private:
    std::vector<Residue> residues_;
    /// The trimmed atom names, parallel to the atom_indices of each residue.
    std::vector<std::vector<std::string>> atom_names_;
    std::unordered_map<ResidueKey, std::vector<std::size_t>> residues_by_key_;
};

} // namespace vallis::chem::hierarchy
