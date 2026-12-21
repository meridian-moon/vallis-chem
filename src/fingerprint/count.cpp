#include "vallis/chem/fingerprint/count.h"

#include <stdexcept>
#include <utility>

namespace vallis::chem::fingerprint {
namespace {

fingerprint::Spec validate_counted_spec(fingerprint::Spec spec) {
    if (spec.value_type != ValueType::COUNTED) {
        throw std::invalid_argument("CountFingerprint requires counted fingerprint metadata.");
    }
    return spec;
}

} // namespace

CountFingerprint::CountFingerprint(fingerprint::Spec spec)
    : spec_(validate_counted_spec(std::move(spec))) {}

CountFingerprint::CountFingerprint(fingerprint::Spec spec, std::vector<std::uint32_t> indices,
                                   std::vector<std::uint32_t> counts)
    : spec_(std::move(spec)), indices_(std::move(indices)), counts_(std::move(counts)) {
    ValidateCountedSpec();
    ValidateSparseStorage();
}

const fingerprint::Spec& CountFingerprint::Spec() const { return spec_; }

std::uint64_t CountFingerprint::SizeBits() const { return spec_.size_bits; }

std::size_t CountFingerprint::NonzeroCount() const { return indices_.size(); }

std::uint64_t CountFingerprint::TotalCount() const {
    std::uint64_t total = 0;
    for (const auto count : counts_) {
        total += count;
    }
    return total;
}

const std::vector<std::uint32_t>& CountFingerprint::Indices() const { return indices_; }

const std::vector<std::uint32_t>& CountFingerprint::Counts() const { return counts_; }

std::uint32_t CountFingerprint::Index(std::size_t row) const {
    CheckRow(row);
    return indices_[row];
}

std::uint32_t CountFingerprint::Count(std::size_t row) const {
    CheckRow(row);
    return counts_[row];
}

const std::uint32_t* CountFingerprint::IndexData() const {
    if (indices_.empty()) {
        return nullptr;
    }
    return indices_.data();
}

const std::uint32_t* CountFingerprint::CountData() const {
    if (counts_.empty()) {
        return nullptr;
    }
    return counts_.data();
}

std::uint64_t CountFingerprint::IndexDataAddress() const {
    const auto* data = IndexData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

std::uint64_t CountFingerprint::CountDataAddress() const {
    const auto* data = CountData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

void CountFingerprint::ValidateCountedSpec() const {
    if (spec_.value_type != ValueType::COUNTED) {
        throw std::invalid_argument("CountFingerprint requires counted fingerprint metadata.");
    }
}

void CountFingerprint::ValidateSparseStorage() const {
    if (indices_.size() != counts_.size()) {
        throw std::invalid_argument(
            "Count fingerprint indices and counts must have the same length.");
    }
    for (std::size_t row = 0; row < indices_.size(); ++row) {
        if (indices_[row] >= spec_.size_bits) {
            throw std::out_of_range("Count fingerprint index is out of range.");
        }
        if (counts_[row] == 0u) {
            throw std::invalid_argument("Count fingerprint sparse counts must be positive.");
        }
        if (row > 0 && indices_[row - 1] >= indices_[row]) {
            throw std::invalid_argument("Count fingerprint indices must be strictly increasing.");
        }
    }
}

void CountFingerprint::CheckRow(std::size_t row) const {
    if (row >= indices_.size()) {
        throw std::out_of_range("Count fingerprint row is out of range.");
    }
}

bool operator==(const CountFingerprint& lhs, const CountFingerprint& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Indices() == rhs.Indices() &&
           lhs.Counts() == rhs.Counts();
}

bool operator!=(const CountFingerprint& lhs, const CountFingerprint& rhs) { return !(lhs == rhs); }

CountFingerprint64::CountFingerprint64(fingerprint::Spec spec)
    : spec_(validate_counted_spec(std::move(spec))) {}

CountFingerprint64::CountFingerprint64(fingerprint::Spec spec, std::vector<std::uint64_t> indices,
                                       std::vector<std::uint32_t> counts)
    : spec_(std::move(spec)), indices_(std::move(indices)), counts_(std::move(counts)) {
    ValidateCountedSpec();
    ValidateSparseStorage();
}

const fingerprint::Spec& CountFingerprint64::Spec() const { return spec_; }

std::uint64_t CountFingerprint64::SizeBits() const { return spec_.size_bits; }

std::size_t CountFingerprint64::NonzeroCount() const { return indices_.size(); }

std::uint64_t CountFingerprint64::TotalCount() const {
    std::uint64_t total = 0;
    for (const auto count : counts_) {
        total += count;
    }
    return total;
}

const std::vector<std::uint64_t>& CountFingerprint64::Indices() const { return indices_; }

const std::vector<std::uint32_t>& CountFingerprint64::Counts() const { return counts_; }

std::uint64_t CountFingerprint64::Index(std::size_t row) const {
    CheckRow(row);
    return indices_[row];
}

std::uint32_t CountFingerprint64::Count(std::size_t row) const {
    CheckRow(row);
    return counts_[row];
}

const std::uint64_t* CountFingerprint64::IndexData() const {
    if (indices_.empty()) {
        return nullptr;
    }
    return indices_.data();
}

const std::uint32_t* CountFingerprint64::CountData() const {
    if (counts_.empty()) {
        return nullptr;
    }
    return counts_.data();
}

std::uint64_t CountFingerprint64::IndexDataAddress() const {
    const auto* data = IndexData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

std::uint64_t CountFingerprint64::CountDataAddress() const {
    const auto* data = CountData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

void CountFingerprint64::ValidateCountedSpec() const {
    if (spec_.value_type != ValueType::COUNTED) {
        throw std::invalid_argument("CountFingerprint64 requires counted fingerprint metadata.");
    }
}

void CountFingerprint64::ValidateSparseStorage() const {
    if (indices_.size() != counts_.size()) {
        throw std::invalid_argument(
            "Count fingerprint indices and counts must have the same length.");
    }
    for (std::size_t row = 0; row < indices_.size(); ++row) {
        if (indices_[row] >= spec_.size_bits) {
            throw std::out_of_range("Count fingerprint index is out of range.");
        }
        if (counts_[row] == 0u) {
            throw std::invalid_argument("Count fingerprint sparse counts must be positive.");
        }
        if (row > 0 && indices_[row - 1] >= indices_[row]) {
            throw std::invalid_argument("Count fingerprint indices must be strictly increasing.");
        }
    }
}

void CountFingerprint64::CheckRow(std::size_t row) const {
    if (row >= indices_.size()) {
        throw std::out_of_range("Count fingerprint row is out of range.");
    }
}

bool operator==(const CountFingerprint64& lhs, const CountFingerprint64& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Indices() == rhs.Indices() &&
           lhs.Counts() == rhs.Counts();
}

bool operator!=(const CountFingerprint64& lhs, const CountFingerprint64& rhs) {
    return !(lhs == rhs);
}

} // namespace vallis::chem::fingerprint
