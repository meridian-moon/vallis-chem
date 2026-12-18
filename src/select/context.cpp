/**
 * @file context.cpp
 * @brief Evaluation context with caching implementation.
 */

#include "vallis/chem/select/detail/context.h"
#include "vallis/chem/select/selection.h"
#include "vallis/chem/select/detail/spatial_index.h"

#include <oechem.h>
#include <unordered_map>

namespace vallis::chem::select::detail {

/// PIMPL containing molecule reference, selection, and caches
struct Context::Impl {
    OEChem::OEMolBase& mol;
    const Selection& sele;
    std::unique_ptr<SpatialIndex> spatial_index;

    // Caches keyed by predicate canonical form
    std::unordered_map<std::string, std::unordered_set<unsigned int>> residue_cache;
    std::unordered_map<std::string, std::unordered_set<unsigned int>> chain_cache;
    std::unordered_map<std::string, std::vector<bool>> around_cache;

    Impl(OEChem::OEMolBase& m, const Selection& s) : mol(m), sele(s) {}
};

Context::Context(OEChem::OEMolBase& mol, const Selection& sele)
    : pimpl_(std::make_unique<Impl>(mol, sele)) {}

Context::~Context() = default;

OEChem::OEMolBase& Context::Mol() { return pimpl_->mol; }
const OEChem::OEMolBase& Context::Mol() const { return pimpl_->mol; }
const Selection& Context::Sele() const { return pimpl_->sele; }

SpatialIndex& Context::GetSpatialIndex() {
    // Lazy initialization - only create when needed
    if (!pimpl_->spatial_index) {
        pimpl_->spatial_index = std::make_unique<SpatialIndex>(pimpl_->mol);
    }
    return *pimpl_->spatial_index;
}

const std::unordered_set<unsigned int>& Context::GetResidueAtoms(const std::string& key) {
    return pimpl_->residue_cache[key];
}

void Context::SetResidueAtoms(const std::string& key, std::unordered_set<unsigned int> atoms) {
    pimpl_->residue_cache[key] = std::move(atoms);
}

bool Context::HasResidueCache(const std::string& key) const {
    return pimpl_->residue_cache.find(key) != pimpl_->residue_cache.end();
}

const std::unordered_set<unsigned int>& Context::GetChainAtoms(const std::string& key) {
    return pimpl_->chain_cache[key];
}

void Context::SetChainAtoms(const std::string& key, std::unordered_set<unsigned int> atoms) {
    pimpl_->chain_cache[key] = std::move(atoms);
}

bool Context::HasChainCache(const std::string& key) const {
    return pimpl_->chain_cache.find(key) != pimpl_->chain_cache.end();
}

const std::vector<bool>& Context::GetAroundCache(const std::string& key) {
    return pimpl_->around_cache[key];
}

void Context::SetAroundCache(const std::string& key, std::vector<bool> cache) {
    pimpl_->around_cache[key] = std::move(cache);
}

bool Context::HasAroundCache(const std::string& key) const {
    return pimpl_->around_cache.find(key) != pimpl_->around_cache.end();
}

}  // namespace vallis::chem::select::detail
