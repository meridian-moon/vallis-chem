#include "vallis/chem/mmpa/transform_query.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace vallis::chem::mmpa {

namespace {

std::shared_ptr<const std::optional<std::vector<TransformStatistics>>> no_statistics() {
    static const auto none =
        std::make_shared<const std::optional<std::vector<TransformStatistics>>>();
    return none;
}

} // namespace

TransformQuery::TransformQuery(std::shared_ptr<const std::vector<Transform>> transforms)
    : transforms_(std::move(transforms)), statistics_(no_statistics()) {
    if (!transforms_) {
        throw std::invalid_argument("TransformQuery requires a transform list");
    }
    entries_.reserve(transforms_->size());
    for (std::size_t index = 0; index < transforms_->size(); ++index) {
        entries_.push_back(Entry{index, NO_ROW});
    }
}

TransformQuery TransformQuery::WithStatistics(const std::string& property_name,
                                              std::optional<bool> higher_is_better,
                                              std::optional<Aggregation> aggregation,
                                              unsigned int min_count) const {
    std::vector<const Transform*> selected;
    selected.reserve(entries_.size());
    for (const Entry& entry : entries_) {
        selected.push_back(&(*transforms_)[entry.transform]);
    }
    std::vector<TransformStatistics> rows =
        detail::compute_transform_statistics(selected, property_name, min_count);

    // The rows are sorted by SMIRKS, so each transform finds its row by
    // binary search; with duplicate SMIRKS it gets the first, as oemmpa's
    // linear lookup did.
    std::vector<Entry> entries = entries_;
    for (Entry& entry : entries) {
        const std::string& smirks = (*transforms_)[entry.transform].GetTransformSmiles();
        const auto row =
            std::lower_bound(rows.begin(), rows.end(), smirks,
                             [](const TransformStatistics& lhs, const std::string& rhs) {
                                 return lhs.transform < rhs;
                             });
        entry.statistics_row = row != rows.end() && row->transform == smirks
                                   ? static_cast<std::size_t>(row - rows.begin())
                                   : NO_ROW;
    }

    TransformQuery query = WithEntries(std::move(entries));
    // The row indices are positions in `rows`, so they stay valid once it is moved here.
    query.statistics_ = std::make_shared<const Statistics>(std::move(rows));
    query.property_name_ = property_name;
    query.higher_is_better_ = higher_is_better.value_or(higher_is_better_);
    query.aggregation_ = aggregation.value_or(aggregation_);
    return query;
}

TransformQuery TransformQuery::Improves(const std::optional<std::string>& property_name,
                                        std::optional<bool> higher_is_better) const {
    return FilterByPrediction(property_name, higher_is_better.value_or(higher_is_better_));
}

TransformQuery TransformQuery::Decreases(const std::optional<std::string>& property_name,
                                         std::optional<bool> higher_is_better) const {
    return FilterByPrediction(property_name, !higher_is_better.value_or(higher_is_better_));
}

TransformQuery TransformQuery::Unchanged(const std::optional<std::string>& property_name) const {
    const TransformQuery query = EnsureStatistics(property_name);
    std::vector<Entry> entries;
    for (const Entry& entry : query.entries_) {
        if (entry.statistics_row != NO_ROW && query.PredictedDelta(entry) == 0.0) {
            entries.push_back(entry);
        }
    }
    return query.WithEntries(std::move(entries));
}

TransformQuery TransformQuery::Top(std::size_t n) const {
    const auto count = static_cast<std::ptrdiff_t>(std::min(n, entries_.size()));
    return WithEntries(std::vector<Entry>(entries_.begin(), entries_.begin() + count));
}

std::size_t TransformQuery::Size() const { return entries_.size(); }

const Transform& TransformQuery::Get(std::size_t index) const {
    return (*transforms_)[entries_.at(index).transform];
}

std::vector<Transform> TransformQuery::GetTransforms() const {
    std::vector<Transform> transforms;
    transforms.reserve(entries_.size());
    for (const Entry& entry : entries_) {
        transforms.push_back((*transforms_)[entry.transform]);
    }
    return transforms;
}

const std::optional<std::vector<TransformStatistics>>& TransformQuery::GetStatistics() const {
    return *statistics_;
}

const TransformStatistics* TransformQuery::FindStatistics(std::size_t index) const {
    const Entry& entry = entries_.at(index);
    const Statistics& statistics = *statistics_;
    if (entry.statistics_row == NO_ROW || !statistics.has_value()) {
        return nullptr;
    }
    return &(*statistics)[entry.statistics_row];
}

const std::optional<std::string>& TransformQuery::GetPropertyName() const { return property_name_; }

bool TransformQuery::GetHigherIsBetter() const { return higher_is_better_; }

Aggregation TransformQuery::GetAggregation() const { return aggregation_; }

TransformQuery TransformQuery::WithEntries(std::vector<Entry> entries) const {
    TransformQuery query;
    query.transforms_ = transforms_;
    query.entries_ = std::move(entries);
    query.statistics_ = statistics_;
    query.property_name_ = property_name_;
    query.higher_is_better_ = higher_is_better_;
    query.aggregation_ = aggregation_;
    return query;
}

TransformQuery TransformQuery::EnsureStatistics(
    const std::optional<std::string>& property_name) const {
    const bool attached = statistics_->has_value() && property_name_.has_value();
    if (!property_name.has_value()) {
        if (!attached) {
            throw std::invalid_argument("property_name is required");
        }
        return *this;
    }
    if (attached && *property_name == *property_name_) {
        return *this;
    }
    return WithStatistics(*property_name);
}

TransformQuery TransformQuery::FilterByPrediction(const std::optional<std::string>& property_name,
                                                  bool positive) const {
    const TransformQuery query = EnsureStatistics(property_name);
    std::vector<std::pair<double, Entry>> ranked;
    for (const Entry& entry : query.entries_) {
        if (entry.statistics_row == NO_ROW) {
            continue;
        }
        const double predicted = query.PredictedDelta(entry);
        // Plain comparisons, as oemmpa's: a NaN prediction passes neither.
        if (positive ? predicted > 0.0 : predicted < 0.0) {
            ranked.emplace_back(predicted, entry);
        }
    }
    // Python's stable sort, reverse=True for the positive side: equal
    // predictions keep their order either way. NaN never reaches it.
    std::stable_sort(ranked.begin(), ranked.end(), [positive](const auto& lhs, const auto& rhs) {
        return positive ? lhs.first > rhs.first : lhs.first < rhs.first;
    });

    std::vector<Entry> entries;
    entries.reserve(ranked.size());
    for (const auto& [predicted, entry] : ranked) {
        entries.push_back(entry);
    }
    return query.WithEntries(std::move(entries));
}

double TransformQuery::PredictedDelta(const Entry& entry) const {
    const Statistics& statistics = *statistics_;
    if (!statistics.has_value()) {
        // Callers rank only queries that carry statistics.
        throw std::logic_error("transform query has no statistics");
    }
    return (*statistics)[entry.statistics_row].PredictedDelta(aggregation_);
}

} // namespace vallis::chem::mmpa
