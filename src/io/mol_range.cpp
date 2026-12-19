/// \file mol_range.cpp
/// \brief Implementation of Reader and its Iterator.

#include "vallis/chem/io/mol_range.h"

#include <stdexcept>

namespace vallis::chem::io {

// ============================================================================
// Reader
// ============================================================================

Reader::Reader(std::unique_ptr<Source> source) : source_(std::move(source)) {}

Reader::Reader(Reader&&) noexcept = default;
Reader& Reader::operator=(Reader&&) noexcept = default;

Reader::Iterator Reader::begin() { return Iterator(source_.get(), reported_.get()); }

Reader::Sentinel Reader::end() const { return Sentinel{}; }

bool Reader::ReadInto(OEChem::OEMolBase& mol) {
    const bool ok = source_ && source_->Next(mol);
    if (ok) {
        ++*reported_;
    }
    return ok;
}

bool Reader::ReadInto(OEChem::OEMolBase& mol, const std::vector<OESystem::OEScalarGrid*>& grids,
                      int* num_grids) {
    const bool ok = source_ && source_->Next(mol, grids, num_grids);
    if (ok) {
        ++*reported_;
    }
    return ok;
}

ReadResult Reader::TryReadInto(OEChem::OEMolBase& mol) {
    if (!source_) {
        return read_end();
    }
    ReadResult result = source_->TryNext(mol);
    // A failed record is still a record: downstream rows that skip or report
    // it must keep pointing at the right place in the input.
    if (result.status != ReadStatus::EndOfStream) {
        ++*reported_;
    }
    return result;
}

std::uint64_t Reader::RecordsReported() const { return reported_ ? *reported_ : 0; }

std::uint64_t Reader::RecordIndex() const {
    const std::uint64_t reported = RecordsReported();
    if (reported == 0) {
        throw std::logic_error("Reader::RecordIndex: no record has been reported yet");
    }
    return reported - 1;
}

bool Reader::CanResynchronize() const { return source_ && source_->CanResynchronize(); }

GridReader Reader::WithGrids() { return GridReader(ReleaseSource()); }

std::unique_ptr<Source> Reader::ReleaseSource() { return std::move(source_); }

// ============================================================================
// Reader::Iterator
// ============================================================================

Reader::Iterator::Iterator() = default;

Reader::Iterator::Iterator(Source* source, std::uint64_t* reported)
    : source_(source), reported_(reported), done_(false) {
    ++(*this); // Prime the first molecule.
}

Reader::Iterator::reference Reader::Iterator::operator*() { return mol_; }

Reader::Iterator::pointer Reader::Iterator::operator->() { return &mol_; }

Reader::Iterator& Reader::Iterator::operator++() {
    done_ = !source_ || !source_->Next(mol_);
    if (!done_) {
        ++*reported_;
    }
    return *this;
}

bool Reader::Iterator::operator==(const Sentinel&) const { return done_; }

bool Reader::Iterator::operator!=(const Sentinel& s) const { return !(*this == s); }

} // namespace vallis::chem::io
