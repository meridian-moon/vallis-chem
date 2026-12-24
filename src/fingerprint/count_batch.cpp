#include "vallis/chem/fingerprint/count_batch.h"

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

CountBatch::CountBatch(fingerprint::Spec spec) : rows_(std::move(spec), "CountBatch") {}

CountBatch CountBatch::FromFingerprints(const std::vector<CountFingerprint>& fingerprints) {
    if (fingerprints.empty()) {
        return {};
    }
    CountBatch batch(fingerprints.front().Spec());
    batch.rows_.AppendAll(fingerprints);
    return batch;
}

CountBatch CountBatch::FromReader(io::Reader&& reader, const Generator& generator,
                                  const BuildOptions& options, CountForm form) {
    chem::detail::ReaderProducer producer(reader);
    return detail::count_batch_from_producer(producer, generator, options, {}, form);
}

void CountBatch::Append(const CountFingerprint& fp) { rows_.Append(fp, {}, rows_.Size()); }

void CountBatch::Append(const CountFingerprint& fp, std::string_view title,
                        std::uint64_t record_index) {
    rows_.Append(fp, title, record_index);
}

std::vector<std::string> CountBatch::Titles() const { return Identity().Titles(); }

const std::vector<std::uint64_t>& CountBatch::RecordIndices() const {
    return Identity().record_indices;
}

const chem::detail::IdentityColumns& CountBatch::Identity() const { return rows_.Identity(); }

const fingerprint::Spec& CountBatch::Spec() const { return rows_.Spec(); }

std::size_t CountBatch::Size() const { return rows_.Size(); }

std::uint64_t CountBatch::SizeBits() const { return Spec().size_bits; }

std::size_t CountBatch::EntryCount() const { return Indices().size(); }

std::uint64_t CountBatch::RowOffset(std::size_t row) const { return rows_.RowOffset(row); }

std::size_t CountBatch::RowEntryCount(std::size_t row) const { return rows_.RowEntryCount(row); }

const std::uint32_t* CountBatch::RowIndices(std::size_t row) const { return rows_.RowIndices(row); }

const std::uint32_t* CountBatch::RowCounts(std::size_t row) const { return rows_.RowCounts(row); }

const std::vector<std::uint32_t>& CountBatch::Indices() const { return rows_.Data().indices; }

const std::vector<std::uint32_t>& CountBatch::Counts() const { return rows_.Data().counts; }

const std::vector<std::uint64_t>& CountBatch::RowOffsets() const {
    return rows_.Data().row_offsets;
}

const std::uint32_t* CountBatch::IndexData() const { return rows_.IndexData(); }

const std::uint32_t* CountBatch::CountData() const { return rows_.CountData(); }

const std::uint64_t* CountBatch::RowOffsetData() const { return rows_.RowOffsetData(); }

std::uint64_t CountBatch::IndexDataAddress() const { return rows_.IndexDataAddress(); }

std::uint64_t CountBatch::CountDataAddress() const { return rows_.CountDataAddress(); }

std::uint64_t CountBatch::RowOffsetDataAddress() const { return rows_.RowOffsetDataAddress(); }

bool operator==(const CountBatch& lhs, const CountBatch& rhs) {
    return lhs.rows_.Equals(rhs.rows_);
}

bool operator!=(const CountBatch& lhs, const CountBatch& rhs) { return !(lhs == rhs); }

namespace detail {

CountBatch count_batch_from_producer(chem::detail::RecordProducer& producer,
                                     const Generator& generator, const BuildOptions& options,
                                     const chem::detail::Checkpoint& checkpoint, CountForm form) {
    const bool unfolded = form == CountForm::UNFOLDED;
    CountBatch batch(unfolded ? generator.SparseCountSpec() : generator.CountSpec());
    const std::function<CountFingerprint(const OEChem::OEMolBase&)> compute =
        [&generator, unfolded](const OEChem::OEMolBase& mol) {
            return unfolded ? generator.SparseCount(mol) : generator.Count(mol);
        };
    chem::detail::run_pipeline<CountFingerprint>(producer, compute,
                                                 chem::detail::append_rows<CountFingerprint>(batch),
                                                 options, checkpoint, "fingerprint");
    return batch;
}

} // namespace detail

} // namespace vallis::chem::fingerprint
