#include "vallis/chem/fingerprint/sparse.h"

#include <stdexcept>
#include <utility>

namespace vallis::chem::fingerprint {
namespace {

fingerprint::Spec validate_binary_spec(fingerprint::Spec spec) {
    if (spec.value_type != ValueType::BINARY) {
        throw std::invalid_argument("SparseFingerprint requires binary fingerprint metadata.");
    }
    return spec;
}

} // namespace

SparseFingerprint::SparseFingerprint(fingerprint::Spec spec)
    : spec_(validate_binary_spec(std::move(spec))) {}

SparseFingerprint::SparseFingerprint(fingerprint::Spec spec, std::vector<std::uint32_t> indices)
    : spec_(std::move(spec)), indices_(std::move(indices)) {
    ValidateBinarySpec();
    ValidateSparseStorage();
}

const fingerprint::Spec& SparseFingerprint::Spec() const { return spec_; }

std::uint64_t SparseFingerprint::SizeBits() const { return spec_.size_bits; }

std::size_t SparseFingerprint::CountOnBits() const { return indices_.size(); }

const std::vector<std::uint32_t>& SparseFingerprint::Indices() const { return indices_; }

std::uint32_t SparseFingerprint::Index(std::size_t row) const {
    CheckRow(row);
    return indices_[row];
}

const std::uint32_t* SparseFingerprint::IndexData() const {
    if (indices_.empty()) {
        return nullptr;
    }
    return indices_.data();
}

std::uint64_t SparseFingerprint::IndexDataAddress() const {
    const auto* data = IndexData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

void SparseFingerprint::ValidateBinarySpec() const {
    if (spec_.value_type != ValueType::BINARY) {
        throw std::invalid_argument("SparseFingerprint requires binary fingerprint metadata.");
    }
}

void SparseFingerprint::ValidateSparseStorage() const {
    for (std::size_t row = 0; row < indices_.size(); ++row) {
        if (indices_[row] >= spec_.size_bits) {
            throw std::out_of_range("Sparse fingerprint index is out of range.");
        }
        if (row > 0 && indices_[row - 1] >= indices_[row]) {
            throw std::invalid_argument("Sparse fingerprint indices must be strictly increasing.");
        }
    }
}

void SparseFingerprint::CheckRow(std::size_t row) const {
    if (row >= indices_.size()) {
        throw std::out_of_range("Sparse fingerprint row is out of range.");
    }
}

bool operator==(const SparseFingerprint& lhs, const SparseFingerprint& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Indices() == rhs.Indices();
}

bool operator!=(const SparseFingerprint& lhs, const SparseFingerprint& rhs) {
    return !(lhs == rhs);
}

} // namespace vallis::chem::fingerprint
