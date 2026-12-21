#include "interval_index.h"

#include <algorithm>
#include <cassert>

namespace vallis::chem::annotation {

void IntervalIndex::Reserve(const std::string& key, std::size_t count) {
    Bucket& bucket = buckets_[key];
    bucket.entries.reserve(bucket.entries.size() + count);
}

void IntervalIndex::Insert(const std::string& key, std::int64_t begin, std::int64_t end,
                           std::size_t position) noexcept(false) {
    Bucket& bucket = buckets_[key];
    const Entry entry{begin, end, position};
    // Debug-only check of the Reserve contract that lets SetIndex::Link be noexcept.
    assert(bucket.entries.capacity() > bucket.entries.size() && "Reserve missed an interval");
    bucket.entries.insert(std::lower_bound(bucket.entries.begin(), bucket.entries.end(), entry),
                          entry);
    bucket.max_length = std::max(bucket.max_length, end - begin);
}

void IntervalIndex::Erase(const std::string& key, std::int64_t begin, std::int64_t end,
                          std::size_t position) noexcept {
    const auto bucket_it = buckets_.find(key);
    if (bucket_it == buckets_.end()) {
        return;
    }
    Bucket& bucket = bucket_it->second;
    const Entry entry{begin, end, position};
    const auto found = std::lower_bound(bucket.entries.begin(), bucket.entries.end(), entry);
    if (found == bucket.entries.end() || found->begin != begin || found->end != end ||
        found->position != position) {
        return;
    }
    bucket.entries.erase(found);
    if (end - begin == bucket.max_length) {
        // The longest range may have just left, so the bound must be recomputed
        // or later queries would start further back than they need to.
        std::int64_t longest = 0;
        for (const Entry& e : bucket.entries) {
            longest = std::max(longest, e.end - e.begin);
        }
        bucket.max_length = longest;
    }
}

void IntervalIndex::Prune(const std::string& key) noexcept {
    const auto bucket_it = buckets_.find(key);
    if (bucket_it != buckets_.end() && bucket_it->second.entries.empty()) {
        buckets_.erase(bucket_it);
    }
}

std::vector<std::size_t> IntervalIndex::Overlapping(const std::string& key, std::int64_t begin,
                                                    std::int64_t end) const {
    std::vector<std::size_t> found;
    const auto bucket_it = buckets_.find(key);
    if (bucket_it == buckets_.end()) {
        return found;
    }
    const Bucket& bucket = bucket_it->second;
    const std::int64_t lowest_begin = begin - bucket.max_length;
    auto it = std::lower_bound(
        bucket.entries.begin(), bucket.entries.end(), lowest_begin,
        [](const Entry& entry, std::int64_t value) { return entry.begin < value; });
    for (; it != bucket.entries.end() && it->begin <= end; ++it) {
        if (it->end >= begin) {
            found.push_back(it->position);
        }
    }
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    return found;
}

} // namespace vallis::chem::annotation
