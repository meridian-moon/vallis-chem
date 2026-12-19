/// \file interval_index.h
/// \brief Closed-interval lookup keyed by a string, used for residue and reference ranges.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace vallis::chem::annotation {

/// \brief Stores closed integer ranges per key and finds the ones overlapping a query range.
///
/// Each key holds its entries sorted by ``(begin, end, position)``. Every
/// mutation keeps that order, so queries never write and may run concurrently.
/// A query starts at the first entry whose begin is not below ``begin`` minus the
/// longest range stored under the key, because no earlier entry can reach ``begin``.
/// The ``position`` of an entry is the stable serial the owning set assigns to an
/// annotation, which does not change when other annotations are removed.
class IntervalIndex {
public:
    /// \brief Make room for ``count`` more entries under ``key`` so that Insert cannot throw.
    ///
    /// ``count`` must be every entry that will be inserted under the key before the next
    /// Reserve. May throw std::bad_alloc; the index is unchanged in meaning when it does.
    void Reserve(const std::string& key, std::size_t count);
    /// \brief Add a range; call Reserve for the key first when Insert must not throw.
    void Insert(const std::string& key, std::int64_t begin, std::int64_t end,
                std::size_t position) noexcept(false);
    /// \brief Remove one exactly matching entry; unknown entries are ignored.
    void Erase(const std::string& key, std::int64_t begin, std::int64_t end,
               std::size_t position) noexcept;
    /// \brief Drop the key's storage when it holds no entries.
    void Prune(const std::string& key) noexcept;
    /// \brief Positions of entries overlapping ``[begin, end]``, ascending and unique.
    std::vector<std::size_t> Overlapping(const std::string& key, std::int64_t begin,
                                         std::int64_t end) const;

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
    struct Bucket {
        std::vector<Entry> entries;
        std::int64_t max_length = 0;
    };

    std::unordered_map<std::string, Bucket> buckets_;
};

} // namespace vallis::chem::annotation
