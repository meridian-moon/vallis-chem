#include "vallis/chem/fingerprint/count_batch.h"

#include <stdexcept>
#include <utility>

namespace vallis::chem::fingerprint {
namespace {

fingerprint::Spec validate_counted_batch_spec(fingerprint::Spec spec) {
    if (spec.value_type != ValueType::COUNTED) {
        throw std::invalid_argument("OEFPCountBatch supports counted fingerprints only.");
    }
    return spec;
}

std::uint64_t pointer_address(const void* data) {
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

} // namespace

CountBatch::CountBatch(fingerprint::Spec spec)
    : spec_(validate_counted_batch_spec(std::move(spec))) {}

CountBatch CountBatch::FromFingerprints(const std::vector<CountFingerprint>& fingerprints) {
    if (fingerprints.empty()) {
        return {};
    }

    CountBatch batch(fingerprints.front().Spec());
    for (const auto& fp : fingerprints) {
        batch.Append(fp);
    }
    return batch;
}

void CountBatch::Append(const CountFingerprint& fp) { Append(fp, {}, Size()); }

void CountBatch::Append(const CountFingerprint& fp, std::string_view title,
                        std::uint64_t record_index) {
    ValidateFingerprint(fp);

    auto next_indices = indices_;
    auto next_counts = counts_;
    auto next_offsets = row_offsets_;
    const auto& fp_indices = fp.Indices();
    const auto& fp_counts = fp.Counts();
    next_indices.insert(next_indices.end(), fp_indices.begin(), fp_indices.end());
    next_counts.insert(next_counts.end(), fp_counts.begin(), fp_counts.end());
    next_offsets.push_back(static_cast<std::uint64_t>(next_indices.size()));

    // Only the moves below follow, and they cannot throw.
    identity_.Append(title, record_index);
    indices_ = std::move(next_indices);
    counts_ = std::move(next_counts);
    row_offsets_ = std::move(next_offsets);
}

std::vector<std::string> CountBatch::Titles() const { return identity_.Titles(); }

const std::vector<std::uint64_t>& CountBatch::RecordIndices() const {
    return identity_.record_indices;
}

const chem::detail::IdentityColumns& CountBatch::Identity() const { return identity_; }

const fingerprint::Spec& CountBatch::Spec() const { return spec_; }

std::size_t CountBatch::Size() const {
    return row_offsets_.empty() ? 0u : row_offsets_.size() - 1u;
}

std::uint64_t CountBatch::SizeBits() const { return spec_.size_bits; }

std::size_t CountBatch::EntryCount() const { return indices_.size(); }

std::uint64_t CountBatch::RowOffset(std::size_t row) const {
    CheckOffsetIndex(row);
    return row_offsets_[row];
}

std::size_t CountBatch::RowEntryCount(std::size_t row) const {
    CheckRowIndex(row);
    return static_cast<std::size_t>(row_offsets_[row + 1u] - row_offsets_[row]);
}

const std::uint32_t* CountBatch::RowIndices(std::size_t row) const {
    const auto count = RowEntryCount(row);
    if (count == 0u) {
        return nullptr;
    }
    return indices_.data() + static_cast<std::size_t>(row_offsets_[row]);
}

const std::uint32_t* CountBatch::RowCounts(std::size_t row) const {
    const auto count = RowEntryCount(row);
    if (count == 0u) {
        return nullptr;
    }
    return counts_.data() + static_cast<std::size_t>(row_offsets_[row]);
}

const std::vector<std::uint32_t>& CountBatch::Indices() const { return indices_; }

const std::vector<std::uint32_t>& CountBatch::Counts() const { return counts_; }

const std::vector<std::uint64_t>& CountBatch::RowOffsets() const { return row_offsets_; }

const std::uint32_t* CountBatch::IndexData() const {
    if (indices_.empty()) {
        return nullptr;
    }
    return indices_.data();
}

const std::uint32_t* CountBatch::CountData() const {
    if (counts_.empty()) {
        return nullptr;
    }
    return counts_.data();
}

const std::uint64_t* CountBatch::RowOffsetData() const {
    if (row_offsets_.empty()) {
        return nullptr;
    }
    return row_offsets_.data();
}

std::uint64_t CountBatch::IndexDataAddress() const { return pointer_address(IndexData()); }

std::uint64_t CountBatch::CountDataAddress() const { return pointer_address(CountData()); }

std::uint64_t CountBatch::RowOffsetDataAddress() const { return pointer_address(RowOffsetData()); }

void CountBatch::ValidateFingerprint(const CountFingerprint& fp) const {
    if (fp.Spec() != spec_) {
        throw std::invalid_argument("Count fingerprint spec does not match batch spec.");
    }
    if (fp.SizeBits() == 0u) {
        throw std::invalid_argument("Cannot append zero-width count fingerprints to a batch.");
    }
}

void CountBatch::CheckRowIndex(std::size_t row) const {
    if (row >= Size()) {
        throw std::out_of_range("Count batch row index is out of range.");
    }
}

void CountBatch::CheckOffsetIndex(std::size_t row) const {
    if (row > Size()) {
        throw std::out_of_range("Count batch row offset index is out of range.");
    }
}

bool operator==(const CountBatch& lhs, const CountBatch& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Indices() == rhs.Indices() &&
           lhs.Counts() == rhs.Counts() && lhs.RowOffsets() == rhs.RowOffsets() &&
           lhs.Identity() == rhs.Identity();
}

bool operator!=(const CountBatch& lhs, const CountBatch& rhs) { return !(lhs == rhs); }

} // namespace vallis::chem::fingerprint
