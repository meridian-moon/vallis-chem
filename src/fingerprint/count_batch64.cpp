#include "vallis/chem/fingerprint/count_batch64.h"

#include "build_pipeline.h"
#include "copy_on_write.h"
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

fingerprint::Spec validate_counted_batch_spec(fingerprint::Spec spec) {
    if (spec.value_type != ValueType::COUNTED) {
        throw std::invalid_argument("CountBatch64 supports counted fingerprints only.");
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

CountBatch64::CountBatch64(fingerprint::Spec spec)
    : spec_(validate_counted_batch_spec(std::move(spec))) {}

CountBatch64 CountBatch64::FromFingerprints(const std::vector<CountFingerprint64>& fingerprints) {
    if (fingerprints.empty()) {
        return {};
    }

    CountBatch64 batch(fingerprints.front().Spec());
    std::size_t entry_count = 0;
    for (const auto& fp : fingerprints) {
        entry_count += fp.Indices().size();
    }
    Storage& storage = chem::detail::detach(batch.storage_);
    storage.indices.reserve(entry_count);
    storage.counts.reserve(entry_count);
    storage.row_offsets.reserve(fingerprints.size() + 1);
    chem::detail::detach(batch.identity_).Reserve(fingerprints.size());
    for (const auto& fp : fingerprints) {
        batch.Append(fp);
    }
    return batch;
}

CountBatch64 CountBatch64::FromReader(io::Reader&& reader, const Generator& generator,
                                      const BuildOptions& options) {
    chem::detail::ReaderProducer producer(reader);
    return detail::count_batch64_from_producer(producer, generator, options, {});
}

void CountBatch64::Append(const CountFingerprint64& fp) { Append(fp, {}, Size()); }

void CountBatch64::Append(const CountFingerprint64& fp, std::string_view title,
                          std::uint64_t record_index) {
    ValidateFingerprint(fp);

    const auto& fp_indices = fp.Indices();
    const auto& fp_counts = fp.Counts();
    // Detaching from shared storage copies it without changing its values, so a
    // failure after it still leaves the batch as it was. Room for the row comes next,
    // so nothing after the identity append can throw. Growing in place, geometrically,
    // keeps building a batch one row at a time linear.
    Storage& storage = chem::detail::detach(storage_);
    chem::detail::IdentityColumns& identity = chem::detail::detach(identity_);
    chem::detail::reserve_for_append(storage.indices, storage.indices.size() + fp_indices.size());
    chem::detail::reserve_for_append(storage.counts, storage.counts.size() + fp_counts.size());
    chem::detail::reserve_for_append(storage.row_offsets, storage.row_offsets.size() + 1);
    identity.Append(title, record_index);
    storage.indices.insert(storage.indices.end(), fp_indices.begin(), fp_indices.end());
    storage.counts.insert(storage.counts.end(), fp_counts.begin(), fp_counts.end());
    storage.row_offsets.push_back(static_cast<std::uint64_t>(storage.indices.size()));
}

std::vector<std::string> CountBatch64::Titles() const { return Identity().Titles(); }

const std::vector<std::uint64_t>& CountBatch64::RecordIndices() const {
    return Identity().record_indices;
}

const chem::detail::IdentityColumns& CountBatch64::Identity() const {
    static const chem::detail::IdentityColumns empty;
    return identity_ ? *identity_ : empty;
}

const CountBatch64::Storage& CountBatch64::Data() const {
    static const Storage empty;
    return storage_ ? *storage_ : empty;
}

const fingerprint::Spec& CountBatch64::Spec() const { return spec_; }

std::size_t CountBatch64::Size() const {
    const auto& row_offsets = Data().row_offsets;
    return row_offsets.empty() ? 0u : row_offsets.size() - 1u;
}

std::uint64_t CountBatch64::SizeBits() const { return spec_.size_bits; }

std::size_t CountBatch64::EntryCount() const { return Data().indices.size(); }

std::uint64_t CountBatch64::RowOffset(std::size_t row) const {
    CheckOffsetIndex(row);
    return Data().row_offsets[row];
}

std::size_t CountBatch64::RowEntryCount(std::size_t row) const {
    CheckRowIndex(row);
    const auto& row_offsets = Data().row_offsets;
    return static_cast<std::size_t>(row_offsets[row + 1u] - row_offsets[row]);
}

const std::uint64_t* CountBatch64::RowIndices(std::size_t row) const {
    const auto count = RowEntryCount(row);
    if (count == 0u) {
        return nullptr;
    }
    const Storage& storage = Data();
    return storage.indices.data() + static_cast<std::size_t>(storage.row_offsets[row]);
}

const std::uint32_t* CountBatch64::RowCounts(std::size_t row) const {
    const auto count = RowEntryCount(row);
    if (count == 0u) {
        return nullptr;
    }
    const Storage& storage = Data();
    return storage.counts.data() + static_cast<std::size_t>(storage.row_offsets[row]);
}

const std::vector<std::uint64_t>& CountBatch64::Indices() const { return Data().indices; }

const std::vector<std::uint32_t>& CountBatch64::Counts() const { return Data().counts; }

const std::vector<std::uint64_t>& CountBatch64::RowOffsets() const { return Data().row_offsets; }

const std::uint64_t* CountBatch64::IndexData() const {
    const auto& indices = Data().indices;
    if (indices.empty()) {
        return nullptr;
    }
    return indices.data();
}

const std::uint32_t* CountBatch64::CountData() const {
    const auto& counts = Data().counts;
    if (counts.empty()) {
        return nullptr;
    }
    return counts.data();
}

const std::uint64_t* CountBatch64::RowOffsetData() const {
    const auto& row_offsets = Data().row_offsets;
    if (row_offsets.empty()) {
        return nullptr;
    }
    return row_offsets.data();
}

std::uint64_t CountBatch64::IndexDataAddress() const { return pointer_address(IndexData()); }

std::uint64_t CountBatch64::CountDataAddress() const { return pointer_address(CountData()); }

std::uint64_t CountBatch64::RowOffsetDataAddress() const {
    return pointer_address(RowOffsetData());
}

void CountBatch64::ValidateFingerprint(const CountFingerprint64& fp) const {
    if (fp.Spec() != spec_) {
        throw std::invalid_argument("Count fingerprint spec does not match batch spec.");
    }
    if (fp.SizeBits() == 0u) {
        throw std::invalid_argument("Cannot append zero-width count fingerprints to a batch.");
    }
}

void CountBatch64::CheckRowIndex(std::size_t row) const {
    if (row >= Size()) {
        throw std::out_of_range("Count batch row index is out of range.");
    }
}

void CountBatch64::CheckOffsetIndex(std::size_t row) const {
    if (row > Size()) {
        throw std::out_of_range("Count batch row offset index is out of range.");
    }
}

bool operator==(const CountBatch64& lhs, const CountBatch64& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Indices() == rhs.Indices() &&
           lhs.Counts() == rhs.Counts() && lhs.RowOffsets() == rhs.RowOffsets() &&
           lhs.Identity() == rhs.Identity();
}

bool operator!=(const CountBatch64& lhs, const CountBatch64& rhs) { return !(lhs == rhs); }

namespace detail {

CountBatch64 count_batch64_from_producer(chem::detail::RecordProducer& producer,
                                         const Generator& generator, const BuildOptions& options,
                                         const chem::detail::Checkpoint& checkpoint) {
    CountBatch64 batch(generator.SparseCount64Spec());
    const std::function<CountFingerprint64(const OEChem::OEMolBase&)> compute =
        [&generator](const OEChem::OEMolBase& mol) { return generator.SparseCount64(mol); };
    chem::detail::run_pipeline<CountFingerprint64>(
        producer, compute, chem::detail::append_rows<CountFingerprint64>(batch), options,
        checkpoint, "fingerprint");
    return batch;
}

} // namespace detail

} // namespace vallis::chem::fingerprint
