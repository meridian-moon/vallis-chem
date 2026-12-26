#include "vallis/chem/fingerprint/detail/count_rows.h"

#include "copy_on_write.h"
#include "growth.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint::detail {
namespace {

fingerprint::Spec validate_counted_batch_spec(fingerprint::Spec spec, const char* batch_type) {
    if (spec.value_type != ValueType::COUNTED) {
        throw std::invalid_argument(std::string(batch_type) +
                                    " supports counted fingerprints only.");
    }
    return spec;
}

std::uint64_t pointer_address(const void* data) {
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

/// The elements of \p values, or nullptr when there are none.
template <typename T>
const T* data_or_null(const std::vector<T>& values) {
    return values.empty() ? nullptr : values.data();
}

} // namespace

template <typename Index>
CountRows<Index>::CountRows(fingerprint::Spec spec, const char* batch_type)
    : spec_(validate_counted_batch_spec(std::move(spec), batch_type)) {}

template <typename Index>
void CountRows<Index>::Append(const Fingerprint& fp, std::string_view title,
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

template <typename Index>
void CountRows<Index>::AppendAll(const std::vector<Fingerprint>& fingerprints) {
    Storage& storage = chem::detail::detach(storage_);
    const std::size_t rows = Size() + fingerprints.size();
    std::size_t entry_count = storage.indices.size();
    for (const auto& fp : fingerprints) {
        entry_count += fp.Indices().size();
    }
    storage.indices.reserve(entry_count);
    storage.counts.reserve(entry_count);
    storage.row_offsets.reserve(rows + 1);
    chem::detail::detach(identity_).Reserve(rows);
    for (const auto& fp : fingerprints) {
        Append(fp, {}, Size());
    }
}

template <typename Index>
const fingerprint::Spec& CountRows<Index>::Spec() const {
    return spec_;
}

template <typename Index>
std::size_t CountRows<Index>::Size() const {
    return storage_ ? storage_->row_offsets.size() - 1u : 0u;
}

template <typename Index>
std::uint64_t CountRows<Index>::RowOffset(std::size_t row) const {
    CheckOffsetIndex(row);
    return Data().row_offsets[row];
}

template <typename Index>
std::size_t CountRows<Index>::RowEntryCount(std::size_t row) const {
    CheckRowIndex(row);
    // A row in range means there is storage, so this and the row pointers below, which the
    // similarity kernels read for every pair, skip Data()'s fallback.
    const auto& row_offsets = storage_->row_offsets;
    return static_cast<std::size_t>(row_offsets[row + 1u] - row_offsets[row]);
}

template <typename Index>
const Index* CountRows<Index>::RowIndices(std::size_t row) const {
    if (RowEntryCount(row) == 0u) {
        return nullptr;
    }
    return storage_->indices.data() + static_cast<std::size_t>(storage_->row_offsets[row]);
}

template <typename Index>
const std::uint32_t* CountRows<Index>::RowCounts(std::size_t row) const {
    if (RowEntryCount(row) == 0u) {
        return nullptr;
    }
    return storage_->counts.data() + static_cast<std::size_t>(storage_->row_offsets[row]);
}

template <typename Index>
const Index* CountRows<Index>::IndexData() const {
    return data_or_null(Data().indices);
}

template <typename Index>
const std::uint32_t* CountRows<Index>::CountData() const {
    return data_or_null(Data().counts);
}

template <typename Index>
const std::uint64_t* CountRows<Index>::RowOffsetData() const {
    return data_or_null(Data().row_offsets);
}

template <typename Index>
std::uint64_t CountRows<Index>::IndexDataAddress() const {
    return pointer_address(IndexData());
}

template <typename Index>
std::uint64_t CountRows<Index>::CountDataAddress() const {
    return pointer_address(CountData());
}

template <typename Index>
std::uint64_t CountRows<Index>::RowOffsetDataAddress() const {
    return pointer_address(RowOffsetData());
}

template <typename Index>
const typename CountRows<Index>::Storage& CountRows<Index>::Data() const {
    static const Storage empty;
    return storage_ ? *storage_ : empty;
}

template <typename Index>
const chem::detail::IdentityColumns& CountRows<Index>::Identity() const {
    static const chem::detail::IdentityColumns empty;
    return identity_ ? *identity_ : empty;
}

template <typename Index>
std::vector<std::shared_ptr<const void>> CountRows<Index>::Owners() const {
    return {storage_, identity_};
}

template <typename Index>
bool CountRows<Index>::Equals(const CountRows& other) const {
    const Storage& lhs = Data();
    const Storage& rhs = other.Data();
    return spec_ == other.spec_ && lhs.indices == rhs.indices && lhs.counts == rhs.counts &&
           lhs.row_offsets == rhs.row_offsets && Identity() == other.Identity();
}

template <typename Index>
void CountRows<Index>::ValidateFingerprint(const Fingerprint& fp) const {
    if (fp.Spec() != spec_) {
        throw std::invalid_argument("Count fingerprint spec does not match batch spec.");
    }
    if (fp.SizeBits() == 0u) {
        throw std::invalid_argument("Cannot append zero-width count fingerprints to a batch.");
    }
}

template <typename Index>
void CountRows<Index>::CheckRowIndex(std::size_t row) const {
    if (row >= Size()) {
        throw std::out_of_range("Count batch row index is out of range.");
    }
}

template <typename Index>
void CountRows<Index>::CheckOffsetIndex(std::size_t row) const {
    if (row > Size()) {
        throw std::out_of_range("Count batch row offset index is out of range.");
    }
}

template class CountRows<std::uint32_t>;
template class CountRows<std::uint64_t>;

} // namespace vallis::chem::fingerprint::detail
