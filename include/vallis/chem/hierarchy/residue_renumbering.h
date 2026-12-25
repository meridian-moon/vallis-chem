/// \file residue_renumbering.h
/// \brief The map from the residues of a molecule before a renumbering to those after it.
#pragma once

#include "vallis/chem/hierarchy/residue_key.h"

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace vallis::chem::hierarchy {

/// \brief One residue of a molecule, before and after a renumbering.
struct RenumberedResidue {
    ResidueKey from; ///< The residue as it was; the component is empty.
    ResidueKey to;   ///< The residue as it is now, with the same chain and name.
    /// Whether ``ResidueRenumbering::Place`` may use the residue as a neighbor. False for waters,
    /// ligands and other residues whose numbers say nothing about the chain's.
    bool polymer = true;
};

/// \brief Gives the new key of a residue from its old one.
///
/// Built from every residue of a molecule, changed or not. It answers for the residues of the
/// molecule (``Find``) and for residues that a record names but the molecule lacks, such as
/// unobserved ones (``Place``).
///
/// Keys compare as ``ResidueKey`` does, so insertion codes are normalized. Both lookups ignore the
/// component of the key they are given and return it, with the name, in the result.
class ResidueRenumbering {
public:
    /// \brief An empty map: ``Find`` finds nothing and ``Place`` returns every key as it is.
    ResidueRenumbering() = default;

    /// \param residues Every residue of the molecule, changed or not, in chain order.
    ///     Residues that move to one new position are accepted; a caller that needs unique new
    ///     positions checks them itself.
    /// \throws std::invalid_argument if a pair changes the chain or the name, if a key has a
    ///     component, or if two entries have the same old key and name.
    explicit ResidueRenumbering(std::vector<RenumberedResidue> residues);

    /// \brief The entries as they were given.
    const std::vector<RenumberedResidue>& Residues() const;

    /// \brief True when the old and the new key of any entry differ.
    bool ChangesAnything() const;

    /// \brief The new key of a residue of the molecule; empty when it has no such residue.
    ///
    /// The name matters only when several residues share the position (microheterogeneity). It then
    /// picks one of them, and an empty name is found only when they all move to one position.
    std::optional<ResidueKey> Find(const ResidueKey& key) const;

    /// \brief The new key of a residue the molecule may lack; empty when it has no place.
    ///
    /// The result of ``Find`` when there is one. Otherwise, in a chain without a changed entry, or
    /// one the map does not know, the key as it is. Otherwise the key moves with its neighbors: the
    /// nearest polymer entries of the chain before and after it, in the order of ``residue_order``
    /// on the old keys. The order of the entries does not matter, not even in a chain whose
    /// numbers run backwards. The number changes by the neighbors' shift and the insertion code
    /// stays.
    ///
    /// The key has no place when
    ///
    /// - the molecule has residues at its position, but ``Find`` cannot tell which one is meant;
    /// - no polymer entry is in the chain;
    /// - the two neighbors have different shifts, or a neighbor's insertion code changes;
    /// - residues that share a neighbor's position have different shifts;
    /// - an entry of the chain, polymer or not, moves to the new position or stays there;
    /// - the new number does not fit in an ``int``.
    std::optional<ResidueKey> Place(const ResidueKey& key) const;

private:
    std::vector<RenumberedResidue> residues_;
    /// The new keys by old key: several for a microheterogeneous position.
    std::unordered_map<ResidueKey, std::vector<ResidueKey>> new_keys_;
    std::unordered_set<ResidueKey> taken_;
    std::unordered_set<std::string> changed_chains_;
    /// The change of number at each old position with a polymer entry; empty when the insertion
    /// code changes too, or when the entries of the position disagree. The keys sort by chain and
    /// then as ``residue_order`` does.
    std::map<ResidueKey, std::optional<std::int64_t>> shifts_;
};

} // namespace vallis::chem::hierarchy
