/**
 * @file select.cpp
 * @brief Select implementation - molecule-bound selector.
 */

#include "vallis/chem/select/select.h"
#include "vallis/chem/select/detail/context.h"

#include <oechem.h>

namespace vallis::chem::select {

/// PIMPL containing evaluation context and selection
struct Select::Impl {
    std::unique_ptr<detail::Context> ctx;
    Selection sele;

    Impl(OEChem::OEMolBase& mol, const Selection& s)
        : ctx(std::make_unique<detail::Context>(mol, s)), sele(s) {}
};

Select::Select(OEChem::OEMolBase& mol, const Selection& sele)
    : pimpl_(std::make_unique<Impl>(mol, sele)) {}

Select::Select(OEChem::OEMolBase& mol, const std::string& sele)
    : Select(mol, Selection::Parse(sele)) {}

Select::Select(const Select& other)
    : pimpl_(std::make_unique<Impl>(other.pimpl_->ctx->Mol(), other.pimpl_->sele)) {}

Select& Select::operator=(const Select& other) {
    if (this != &other) {
        pimpl_ = std::make_unique<Impl>(other.pimpl_->ctx->Mol(), other.pimpl_->sele);
    }
    return *this;
}

Select::~Select() = default;

bool Select::operator()(const OEChem::OEAtomBase& atom) const {
    return pimpl_->sele.Root().Evaluate(*pimpl_->ctx, atom);
}

OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>* Select::CreateCopy() const {
    return new Select(*this);
}

const Selection& Select::GetSelection() const {
    return pimpl_->sele;
}

const OEChem::OEMolBase& Select::GetMol() const {
    return pimpl_->ctx->Mol();
}

}  // namespace vallis::chem::select
