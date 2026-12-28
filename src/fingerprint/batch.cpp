#include "vallis/chem/fingerprint/batch.h"

#include "build_pipeline.h"
#include "copy_on_write.h"
#include "growth.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/record_producer.h"
#include "vallis/chem/fingerprint/detail/build.h"
#include "vallis/chem/fingerprint/generator.h"

#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint {

Batch::Batch(fingerprint::Spec spec)
    : spec_(std::move(spec)), words_per_fingerprint_(dense_word_count(spec_.size_bits)) {
    if (spec_.value_type != ValueType::BINARY) {
        throw std::invalid_argument("Batch supports binary fingerprints only.");
    }
}

Batch Batch::FromFingerprints(const std::vector<fingerprint::Fingerprint>& fingerprints) {
    if (fingerprints.empty()) {
        return {};
    }

    Batch batch(fingerprints.front().Spec());
    batch.ReserveRows(fingerprints.size());
    for (const auto& fp : fingerprints) {
        batch.Append(fp);
    }
    return batch;
}

Batch Batch::FromReader(io::Reader&& reader, const Generator& generator,
                        const BuildOptions& options) {
    chem::detail::ReaderProducer producer(reader);
    return detail::dense_batch_from_producer(producer, generator, options, {});
}

void Batch::Append(const fingerprint::Fingerprint& fp) { Append(fp, {}, Size()); }

void Batch::Append(const fingerprint::Fingerprint& fp, std::string_view title,
                   std::uint64_t record_index) {
    ValidateFingerprint(fp);

    const auto popcount = fp.CountOnBits();
    if (popcount > std::numeric_limits<std::uint32_t>::max()) {
        throw std::invalid_argument("Fingerprint popcount exceeds uint32 storage.");
    }

    const auto& fp_words = fp.Words();
    // Detaching from shared storage copies it without changing its values, so a
    // failure after it still leaves the batch as it was. Room for the row comes next,
    // so neither insert below can throw and leave the identity one row ahead of the
    // data. It grows geometrically, because building a batch one row at a time is the
    // common case.
    Storage& storage = chem::detail::detach(storage_);
    chem::detail::IdentityColumns& identity = chem::detail::detach(identity_);
    chem::detail::reserve_for_append(storage.words, storage.words.size() + words_per_fingerprint_);
    chem::detail::reserve_for_append(storage.popcounts, storage.popcounts.size() + 1);
    identity.Append(title, record_index);
    storage.words.insert(storage.words.end(), fp_words.begin(), fp_words.end());
    storage.popcounts.push_back(static_cast<std::uint32_t>(popcount));
}

Batch Batch::Take(const std::vector<std::size_t>& indices) const {
    const std::size_t row_count = Size();
    for (const std::size_t index : indices) {
        if (index >= row_count) {
            throw std::out_of_range("Batch index " + std::to_string(index) +
                                    " is out of range for " + std::to_string(row_count) + " rows.");
        }
    }

    Batch taken(spec_);
    taken.ReserveRows(indices.size());
    const Storage& source = Data();
    const chem::detail::IdentityColumns& source_identity = Identity();
    for (const std::size_t index : indices) {
        const std::uint64_t* row = source.words.data() + index * words_per_fingerprint_;
        taken.storage_->words.insert(taken.storage_->words.end(), row,
                                     row + words_per_fingerprint_);
        taken.storage_->popcounts.push_back(source.popcounts[index]);
        taken.identity_->Append(source_identity.Title(index),
                                source_identity.record_indices[index]);
    }
    return taken;
}

const fingerprint::Spec& Batch::Spec() const { return spec_; }

std::size_t Batch::Size() const { return Data().popcounts.size(); }

std::uint64_t Batch::SizeBits() const { return spec_.size_bits; }

std::size_t Batch::WordsPerFingerprint() const { return words_per_fingerprint_; }

std::size_t Batch::WordCount() const { return Data().words.size(); }

const std::uint64_t* Batch::RowWords(std::size_t row) const {
    CheckRowIndex(row);
    return Data().words.data() + row * words_per_fingerprint_;
}

const std::vector<std::uint64_t>& Batch::Words() const { return Data().words; }

const std::vector<std::uint32_t>& Batch::PopCounts() const { return Data().popcounts; }

std::uint32_t Batch::PopCount(std::size_t row) const {
    CheckRowIndex(row);
    return Data().popcounts[row];
}

const std::uint64_t* Batch::WordData() const {
    const auto& words = Data().words;
    if (words.empty()) {
        return nullptr;
    }
    return words.data();
}

const std::uint32_t* Batch::PopCountData() const {
    const auto& popcounts = Data().popcounts;
    if (popcounts.empty()) {
        return nullptr;
    }
    return popcounts.data();
}

std::uint64_t Batch::WordDataAddress() const {
    const auto* data = WordData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

std::uint64_t Batch::PopCountDataAddress() const {
    const auto* data = PopCountData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

std::vector<std::string> Batch::Titles() const { return Identity().Titles(); }

const std::vector<std::uint64_t>& Batch::RecordIndices() const { return Identity().record_indices; }

const chem::detail::IdentityColumns& Batch::Identity() const {
    static const chem::detail::IdentityColumns empty;
    return identity_ ? *identity_ : empty;
}

const Batch::Storage& Batch::Data() const {
    static const Storage empty;
    return storage_ ? *storage_ : empty;
}

void Batch::ReserveRows(std::size_t row_count) {
    if (words_per_fingerprint_ != 0 &&
        row_count > std::numeric_limits<std::size_t>::max() / words_per_fingerprint_) {
        throw std::invalid_argument("Requested batch word capacity is too large.");
    }

    Storage& storage = chem::detail::detach(storage_);
    storage.words.reserve(row_count * words_per_fingerprint_);
    storage.popcounts.reserve(row_count);
    chem::detail::detach(identity_).Reserve(row_count);
}

void Batch::ValidateFingerprint(const fingerprint::Fingerprint& fp) const {
    if (fp.Spec() != spec_) {
        throw std::invalid_argument("Fingerprint spec does not match batch spec.");
    }
    if (fp.WordCount() != words_per_fingerprint_) {
        throw std::invalid_argument("Fingerprint word count does not match batch row width.");
    }
    if (words_per_fingerprint_ == 0) {
        throw std::invalid_argument("Cannot append zero-width fingerprints to a batch.");
    }
}

void Batch::CheckRowIndex(std::size_t row) const {
    if (row >= Size()) {
        throw std::out_of_range("Batch row index is out of range.");
    }
}

bool operator==(const Batch& lhs, const Batch& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Words() == rhs.Words() && lhs.Size() == rhs.Size() &&
           lhs.Identity() == rhs.Identity();
}

bool operator!=(const Batch& lhs, const Batch& rhs) { return !(lhs == rhs); }

namespace detail {

Batch dense_batch_from_producer(chem::detail::RecordProducer& producer, const Generator& generator,
                                const BuildOptions& options,
                                const chem::detail::Checkpoint& checkpoint) {
    Batch batch(generator.BinarySpec());
    const std::function<fingerprint::Fingerprint(const OEChem::OEMolBase&)> compute =
        [&generator](const OEChem::OEMolBase& mol) { return generator.Fingerprint(mol); };
    chem::detail::run_pipeline<fingerprint::Fingerprint>(
        producer, compute, chem::detail::append_rows<fingerprint::Fingerprint>(batch), options,
        checkpoint, "fingerprint", build_stays_on_calling_thread(generator));
    return batch;
}

} // namespace detail

} // namespace vallis::chem::fingerprint
