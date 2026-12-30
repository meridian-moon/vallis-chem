#include "interval_index.h"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <limits>

namespace vallis::chem::annotation {

namespace {

/// The lowest begin an entry of the class can have and still reach ``begin``.
std::int64_t scan_start(std::int64_t begin, int length_class) {
    constexpr std::int64_t LOWEST = std::numeric_limits<std::int64_t>::min();
    // Class 64 holds lengths beyond INT64_MAX, which only a range across nearly the whole
    // int64 line has; it is scanned from its first entry.
    if (length_class >= 64) {
        return LOWEST;
    }
    // The longest length in class c is 2^c - 1 (0 for class 0).
    const auto reach =
        static_cast<std::int64_t>((std::uint64_t{1} << static_cast<unsigned>(length_class)) - 1U);
    return begin < LOWEST + reach ? LOWEST : begin - reach;
}

} // namespace

int IntervalIndex::LengthClass(std::int64_t begin, std::int64_t end) noexcept {
    // A reversed range cannot reach below its begin, so it scans like a length-0 one.
    if (end <= begin) {
        return 0;
    }
    // The unsigned difference is exact for any end > begin, so it cannot overflow.
    const auto length = static_cast<std::uint64_t>(end) - static_cast<std::uint64_t>(begin);
    return static_cast<int>(std::bit_width(length));
}

IntervalIndex::Bucket* IntervalIndex::FindBucket(Buckets& buckets, int length_class) noexcept {
    const auto found =
        std::find_if(buckets.begin(), buckets.end(),
                     [length_class](const Bucket& b) { return b.length_class == length_class; });
    return found == buckets.end() ? nullptr : &*found;
}

void IntervalIndex::Reserve(const std::string& key, const std::vector<Range>& ranges) {
    Buckets& buckets = buckets_[key];
    for (const Range& range : ranges) {
        const int length_class = LengthClass(range.begin, range.end);
        if (FindBucket(buckets, length_class) != nullptr) {
            continue;
        }
        const auto at =
            std::lower_bound(buckets.begin(), buckets.end(), length_class,
                             [](const Bucket& b, int value) { return b.length_class < value; });
        buckets.insert(at, Bucket{length_class, {}});
    }
    // Each class needs room for all of this call's ranges in it, on top of what it holds.
    for (Bucket& bucket : buckets) {
        const auto in_class = static_cast<std::size_t>(
            std::count_if(ranges.begin(), ranges.end(), [&bucket](const Range& r) {
                return LengthClass(r.begin, r.end) == bucket.length_class;
            }));
        reserve_extra(bucket.entries, in_class);
    }
}

void IntervalIndex::Insert(const std::string& key, std::int64_t begin, std::int64_t end,
                           std::size_t position) noexcept(false) {
    Buckets& buckets = buckets_[key];
    const int length_class = LengthClass(begin, end);
    Bucket* bucket = FindBucket(buckets, length_class);
    if (bucket == nullptr) {
        // Reserve was skipped; make the class here, which may allocate.
        Reserve(key, {{begin, end}});
        bucket = FindBucket(buckets, length_class);
    }
    const Entry entry{begin, end, position};
    // Debug-only check of the Reserve contract that lets SetIndex::Link be noexcept.
    assert(bucket->entries.capacity() > bucket->entries.size() && "Reserve missed an interval");
    bucket->entries.insert(std::lower_bound(bucket->entries.begin(), bucket->entries.end(), entry),
                           entry);
}

void IntervalIndex::Erase(const std::string& key, std::int64_t begin, std::int64_t end,
                          std::size_t position) noexcept {
    const auto buckets_it = buckets_.find(key);
    if (buckets_it == buckets_.end()) {
        return;
    }
    Bucket* bucket = FindBucket(buckets_it->second, LengthClass(begin, end));
    if (bucket == nullptr) {
        return;
    }
    const Entry entry{begin, end, position};
    const auto found = std::lower_bound(bucket->entries.begin(), bucket->entries.end(), entry);
    if (found == bucket->entries.end() || found->begin != begin || found->end != end ||
        found->position != position) {
        return;
    }
    bucket->entries.erase(found);
}

void IntervalIndex::Prune(const std::string& key) noexcept {
    const auto buckets_it = buckets_.find(key);
    if (buckets_it == buckets_.end()) {
        return;
    }
    Buckets& buckets = buckets_it->second;
    buckets.erase(std::remove_if(buckets.begin(), buckets.end(),
                                 [](const Bucket& b) { return b.entries.empty(); }),
                  buckets.end());
    if (buckets.empty()) {
        buckets_.erase(buckets_it);
    }
}

std::vector<std::size_t> IntervalIndex::Overlapping(const std::string& key, std::int64_t begin,
                                                    std::int64_t end, std::size_t* visited) const {
    std::vector<std::size_t> found;
    std::size_t examined = 0;
    const auto buckets_it = buckets_.find(key);
    if (buckets_it != buckets_.end()) {
        for (const Bucket& bucket : buckets_it->second) {
            const std::int64_t lowest_begin = scan_start(begin, bucket.length_class);
            auto it = std::lower_bound(
                bucket.entries.begin(), bucket.entries.end(), lowest_begin,
                [](const Entry& entry, std::int64_t value) { return entry.begin < value; });
            for (; it != bucket.entries.end() && it->begin <= end; ++it) {
                ++examined;
                if (it->end >= begin) {
                    found.push_back(it->position);
                }
            }
        }
    }
    if (visited != nullptr) {
        *visited = examined;
    }
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    return found;
}

} // namespace vallis::chem::annotation
