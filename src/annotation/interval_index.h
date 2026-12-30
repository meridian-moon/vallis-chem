/// \file interval_index.h
/// \brief Closed-interval lookup keyed by a string, used for residue and reference ranges.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace vallis::chem::annotation {

/// \brief Make room for ``extra`` more elements, growing the capacity geometrically.
///
/// ``reserve(size() + extra)`` allocates exactly that much, so calling it before every
/// insert reallocates every time and makes N inserts cost O(N^2). Doubling keeps them
/// amortised O(1) while still letting the caller insert afterwards without throwing.
template <class T>
void reserve_extra(std::vector<T>& values, std::size_t extra) {
    const std::size_t needed = values.size() + extra;
    if (needed > values.capacity()) {
        values.reserve(std::max(needed, 2 * values.capacity()));
    }
}

/// \brief Stores closed integer ranges per key and finds the ones overlapping a query range.
///
/// Each key splits its entries by length class: class 0 holds ranges of length
/// ``end - begin <= 0`` and class ``c > 0`` those of length in ``[2^(c-1), 2^c)``. Each
/// class keeps its entries sorted by ``(begin, end, position)``, and every mutation keeps
/// that order, so queries never write and may run concurrently. A query scans each class
/// from the first entry whose begin is not below ``begin`` minus the longest length the
/// class admits, because no earlier entry of the class can reach ``begin``. One long range
/// therefore widens the scan of its own class only, not that of the short ranges.
/// The ``position`` of an entry is the stable serial the owning set assigns to an
/// annotation, which does not change when other annotations are removed.
class IntervalIndex {
public:
    /// \brief A closed range ``[begin, end]``.
    struct Range {
        std::int64_t begin;
        std::int64_t end;
    };

    /// \brief Make room for ``ranges`` under ``key`` so that inserting them cannot throw.
    ///
    /// ``ranges`` must be every entry that will be inserted under the key before the next
    /// Reserve. May throw std::bad_alloc; the index is unchanged in meaning when it does.
    void Reserve(const std::string& key, const std::vector<Range>& ranges);
    /// \brief Add a range; call Reserve for the key first when Insert must not throw.
    void Insert(const std::string& key, std::int64_t begin, std::int64_t end,
                std::size_t position) noexcept(false);
    /// \brief Remove one exactly matching entry; unknown entries are ignored.
    ///
    /// The storage of an emptied class stays, so room a Reserve made is not lost.
    void Erase(const std::string& key, std::int64_t begin, std::int64_t end,
               std::size_t position) noexcept;
    /// \brief Drop the key's empty classes, and the key's storage when it holds no entries.
    void Prune(const std::string& key) noexcept;
    /// \brief Positions of entries overlapping ``[begin, end]``, ascending and unique.
    ///
    /// When ``visited`` is not null it receives the number of entries the query examined,
    /// which tests use to check the scan stays narrow.
    std::vector<std::size_t> Overlapping(const std::string& key, std::int64_t begin,
                                         std::int64_t end, std::size_t* visited = nullptr) const;

private:
    struct Entry {
        std::int64_t begin;
        std::int64_t end;
        std::size_t position;

        bool operator<(const Entry& o) const {
            if (begin != o.begin) {
                return begin < o.begin;
            }
            if (end != o.end) {
                return end < o.end;
            }
            return position < o.position;
        }
    };
    /// The entries of one length class under one key.
    struct Bucket {
        int length_class;
        std::vector<Entry> entries;
    };
    /// The buckets of one key, ordered by length class; a handful at most in practice.
    using Buckets = std::vector<Bucket>;

    static int LengthClass(std::int64_t begin, std::int64_t end) noexcept;
    /// \brief The bucket of a length class, or nullptr.
    static Bucket* FindBucket(Buckets& buckets, int length_class) noexcept;

    std::unordered_map<std::string, Buckets> buckets_;
};

} // namespace vallis::chem::annotation
