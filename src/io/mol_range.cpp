/// \file mol_range.cpp
/// \brief Implementation of Reader and its Iterator.

#include "vallis/chem/io/mol_range.h"

namespace vallis::chem::io {

// ============================================================================
// Reader
// ============================================================================

Reader::Reader(std::unique_ptr<Source> source) : source_(std::move(source)) {}

Reader::Reader(Reader&&) noexcept = default;
Reader& Reader::operator=(Reader&&) noexcept = default;

Reader::Iterator Reader::begin() { return Iterator(source_.get()); }

Reader::Sentinel Reader::end() const { return Sentinel{}; }

bool Reader::ReadInto(OEChem::OEMolBase& mol) { return source_ && source_->Next(mol); }

bool Reader::ReadInto(OEChem::OEMolBase& mol, const std::vector<OESystem::OEScalarGrid*>& grids,
                      int* num_grids) {
    return source_ && source_->Next(mol, grids, num_grids);
}

ReadResult Reader::TryReadInto(OEChem::OEMolBase& mol) {
    if (!source_) {
        return read_end();
    }
    return source_->TryNext(mol);
}

bool Reader::CanResynchronize() const { return source_ && source_->CanResynchronize(); }

GridReader Reader::WithGrids() { return GridReader(ReleaseSource()); }

std::unique_ptr<Source> Reader::ReleaseSource() { return std::move(source_); }

// ============================================================================
// Reader::Iterator
// ============================================================================

Reader::Iterator::Iterator() = default;

Reader::Iterator::Iterator(Source* source) : source_(source), done_(false) {
    ++(*this); // Prime the first molecule.
}

Reader::Iterator::reference Reader::Iterator::operator*() { return mol_; }

Reader::Iterator::pointer Reader::Iterator::operator->() { return &mol_; }

Reader::Iterator& Reader::Iterator::operator++() {
    done_ = !source_ || !source_->Next(mol_);
    return *this;
}

bool Reader::Iterator::operator==(const Sentinel&) const { return done_; }

bool Reader::Iterator::operator!=(const Sentinel& s) const { return !(*this == s); }

} // namespace vallis::chem::io
