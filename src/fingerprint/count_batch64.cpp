#include "vallis/chem/fingerprint/count_batch64.h"

#include "build_pipeline.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/record_producer.h"
#include "vallis/chem/fingerprint/detail/build.h"
#include "vallis/chem/fingerprint/generator.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint {

CountBatch64::CountBatch64(fingerprint::Spec spec) : rows_(std::move(spec), "CountBatch64") {}

CountBatch64 CountBatch64::FromFingerprints(const std::vector<CountFingerprint64>& fingerprints) {
    if (fingerprints.empty()) {
        return {};
    }
    CountBatch64 batch(fingerprints.front().Spec());
    batch.rows_.AppendAll(fingerprints);
    return batch;
}

CountBatch64 CountBatch64::FromReader(io::Reader&& reader, const Generator& generator,
                                      const BuildOptions& options) {
    chem::detail::ReaderProducer producer(reader);
    return detail::count_batch64_from_producer(producer, generator, options, {});
}

void CountBatch64::Append(const CountFingerprint64& fp) { rows_.Append(fp, {}, rows_.Size()); }

void CountBatch64::Append(const CountFingerprint64& fp, std::string_view title,
                          std::uint64_t record_index) {
    rows_.Append(fp, title, record_index);
}

std::vector<std::string> CountBatch64::Titles() const { return Identity().Titles(); }

const std::vector<std::uint64_t>& CountBatch64::RecordIndices() const {
    return Identity().record_indices;
}

const chem::detail::IdentityColumns& CountBatch64::Identity() const { return rows_.Identity(); }

const fingerprint::Spec& CountBatch64::Spec() const { return rows_.Spec(); }

std::size_t CountBatch64::Size() const { return rows_.Size(); }

std::uint64_t CountBatch64::SizeBits() const { return Spec().size_bits; }

std::size_t CountBatch64::EntryCount() const { return Indices().size(); }

std::uint64_t CountBatch64::RowOffset(std::size_t row) const { return rows_.RowOffset(row); }

std::size_t CountBatch64::RowEntryCount(std::size_t row) const { return rows_.RowEntryCount(row); }

const std::uint64_t* CountBatch64::RowIndices(std::size_t row) const {
    return rows_.RowIndices(row);
}

const std::uint32_t* CountBatch64::RowCounts(std::size_t row) const { return rows_.RowCounts(row); }

const std::vector<std::uint64_t>& CountBatch64::Indices() const { return rows_.Data().indices; }

const std::vector<std::uint32_t>& CountBatch64::Counts() const { return rows_.Data().counts; }

const std::vector<std::uint64_t>& CountBatch64::RowOffsets() const {
    return rows_.Data().row_offsets;
}

const std::uint64_t* CountBatch64::IndexData() const { return rows_.IndexData(); }

const std::uint32_t* CountBatch64::CountData() const { return rows_.CountData(); }

const std::uint64_t* CountBatch64::RowOffsetData() const { return rows_.RowOffsetData(); }

std::uint64_t CountBatch64::IndexDataAddress() const { return rows_.IndexDataAddress(); }

std::uint64_t CountBatch64::CountDataAddress() const { return rows_.CountDataAddress(); }

std::uint64_t CountBatch64::RowOffsetDataAddress() const { return rows_.RowOffsetDataAddress(); }

bool operator==(const CountBatch64& lhs, const CountBatch64& rhs) {
    return lhs.rows_.Equals(rhs.rows_);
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
        checkpoint, "fingerprint", build_stays_on_calling_thread(generator));
    return batch;
}

} // namespace detail

} // namespace vallis::chem::fingerprint
