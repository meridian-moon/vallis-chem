#include "vallis/chem/fingerprint/sparse_batch.h"

#include "build_pipeline.h"
#include "growth.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/record_producer.h"
#include "vallis/chem/fingerprint/detail/build.h"
#include "vallis/chem/fingerprint/generator.h"

#include <cstddef>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint {
namespace {

fingerprint::Spec validate_sparse_batch_spec(fingerprint::Spec spec) {
    if (spec.value_type != ValueType::BINARY) {
        throw std::invalid_argument("OEFPSparseBatch supports binary fingerprints only.");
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

SparseBatch::SparseBatch(fingerprint::Spec spec)
    : spec_(validate_sparse_batch_spec(std::move(spec))) {}

SparseBatch SparseBatch::FromFingerprints(const std::vector<SparseFingerprint>& fingerprints) {
    if (fingerprints.empty()) {
        return {};
    }

    SparseBatch batch(fingerprints.front().Spec());
    std::size_t entry_count = 0;
    for (const auto& fp : fingerprints) {
        entry_count += fp.Indices().size();
    }
    batch.indices_.reserve(entry_count);
    batch.row_offsets_.reserve(fingerprints.size() + 1);
    batch.identity_.Reserve(fingerprints.size());
    for (const auto& fp : fingerprints) {
        batch.Append(fp);
    }
    return batch;
}

SparseBatch SparseBatch::FromReader(io::Reader&& reader, const Generator& generator,
                                    const BuildOptions& options) {
    chem::detail::ReaderProducer producer(reader);
    return detail::sparse_batch_from_producer(producer, generator, options, {});
}

void SparseBatch::Append(const SparseFingerprint& fp) { Append(fp, {}, Size()); }

void SparseBatch::Append(const SparseFingerprint& fp, std::string_view title,
                         std::uint64_t record_index) {
    ValidateFingerprint(fp);

    const auto& fp_indices = fp.Indices();
    // Room for the row comes first, so nothing after the identity append can throw and
    // a failed allocation leaves the batch as it was. Growing in place, geometrically,
    // keeps building a batch one row at a time linear.
    chem::detail::reserve_for_append(indices_, indices_.size() + fp_indices.size());
    chem::detail::reserve_for_append(row_offsets_, row_offsets_.size() + 1);
    identity_.Append(title, record_index);
    indices_.insert(indices_.end(), fp_indices.begin(), fp_indices.end());
    row_offsets_.push_back(static_cast<std::uint64_t>(indices_.size()));
}

std::vector<std::string> SparseBatch::Titles() const { return identity_.Titles(); }

const std::vector<std::uint64_t>& SparseBatch::RecordIndices() const {
    return identity_.record_indices;
}

const chem::detail::IdentityColumns& SparseBatch::Identity() const { return identity_; }

const fingerprint::Spec& SparseBatch::Spec() const { return spec_; }

std::size_t SparseBatch::Size() const {
    return row_offsets_.empty() ? 0u : row_offsets_.size() - 1u;
}

std::uint64_t SparseBatch::SizeBits() const { return spec_.size_bits; }

std::size_t SparseBatch::EntryCount() const { return indices_.size(); }

std::uint64_t SparseBatch::RowOffset(std::size_t row) const {
    CheckOffsetIndex(row);
    return row_offsets_[row];
}

std::size_t SparseBatch::RowEntryCount(std::size_t row) const {
    CheckRowIndex(row);
    return static_cast<std::size_t>(row_offsets_[row + 1u] - row_offsets_[row]);
}

const std::uint32_t* SparseBatch::RowIndices(std::size_t row) const {
    const auto count = RowEntryCount(row);
    if (count == 0u) {
        return nullptr;
    }
    return indices_.data() + static_cast<std::size_t>(row_offsets_[row]);
}

const std::vector<std::uint32_t>& SparseBatch::Indices() const { return indices_; }

const std::vector<std::uint64_t>& SparseBatch::RowOffsets() const { return row_offsets_; }

const std::uint32_t* SparseBatch::IndexData() const {
    if (indices_.empty()) {
        return nullptr;
    }
    return indices_.data();
}

const std::uint64_t* SparseBatch::RowOffsetData() const {
    if (row_offsets_.empty()) {
        return nullptr;
    }
    return row_offsets_.data();
}

std::uint64_t SparseBatch::IndexDataAddress() const { return pointer_address(IndexData()); }

std::uint64_t SparseBatch::RowOffsetDataAddress() const { return pointer_address(RowOffsetData()); }

void SparseBatch::ValidateFingerprint(const SparseFingerprint& fp) const {
    if (fp.Spec() != spec_) {
        throw std::invalid_argument("Sparse fingerprint spec does not match batch spec.");
    }
    if (fp.SizeBits() == 0u) {
        throw std::invalid_argument("Cannot append zero-width sparse fingerprints to a batch.");
    }
}

void SparseBatch::CheckRowIndex(std::size_t row) const {
    if (row >= Size()) {
        throw std::out_of_range("Sparse batch row index is out of range.");
    }
}

void SparseBatch::CheckOffsetIndex(std::size_t row) const {
    if (row > Size()) {
        throw std::out_of_range("Sparse batch row offset index is out of range.");
    }
}

bool operator==(const SparseBatch& lhs, const SparseBatch& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Indices() == rhs.Indices() &&
           lhs.RowOffsets() == rhs.RowOffsets() && lhs.Identity() == rhs.Identity();
}

bool operator!=(const SparseBatch& lhs, const SparseBatch& rhs) { return !(lhs == rhs); }

namespace detail {

SparseBatch sparse_batch_from_producer(chem::detail::RecordProducer& producer,
                                       const Generator& generator, const BuildOptions& options,
                                       const chem::detail::Checkpoint& checkpoint) {
    SparseBatch batch(generator.SparseSpec());
    const std::function<SparseFingerprint(const OEChem::OEMolBase&)> compute =
        [&generator](const OEChem::OEMolBase& mol) { return generator.Sparse(mol); };
    // Row by row: Append keeps its own strong guarantee and grows geometrically, and an
    // exception here ends the build and discards the batch, so no caller sees a chunk
    // half appended.
    const std::function<void(std::vector<SparseFingerprint>&&,
                             const chem::detail::IdentityColumns&)>
        append = [&batch](std::vector<SparseFingerprint>&& rows,
                          const chem::detail::IdentityColumns& identity) {
            for (std::size_t row = 0; row < rows.size(); ++row) {
                batch.Append(rows[row], identity.Title(row), identity.record_indices[row]);
            }
        };
    chem::detail::run_pipeline<SparseFingerprint>(producer, compute, append, options, checkpoint,
                                                  "fingerprint");
    return batch;
}

} // namespace detail

} // namespace vallis::chem::fingerprint
