#ifndef VALLIS_MMPA_TRANSFORM_QUERY_H
#define VALLIS_MMPA_TRANSFORM_QUERY_H

#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "vallis/chem/io/arrow_stream.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/transform.h"

namespace vallis::chem::mmpa {

/// \brief Chainable filter and ranking over a shared, immutable transform list.
///
/// A query holds the positions it selected in the shared list, optional
/// property statistics, the property they are of, a direction and an
/// aggregation. Every method returns a new query over the same list, so no
/// Transform is copied; the statistics are shared too.
///
/// The semantics are oemmpa's TransformQuery: statistics are computed over
/// the query's own transforms; Improves and Decreases keep the transforms
/// with a statistics row whose predicted delta is on the chosen side of zero
/// and rank them away from zero (largest first above it, smallest first
/// below), equal predictions keeping their order; a NaN prediction passes no
/// filter.
class TransformQuery {
public:
    /// \brief Query every transform of a list, without statistics, ranking
    /// higher values as better by the average.
    ///
    /// \param transforms The list; shared by every query derived from this one.
    /// \throws std::invalid_argument When ``transforms`` is null.
    explicit TransformQuery(std::shared_ptr<const std::vector<Transform>> transforms);

    /// \brief The same transforms with statistics of one property attached.
    ///
    /// The direction and aggregation default to this query's, as oemmpa's
    /// ``None`` did, so attaching statistics for another property keeps them.
    ///
    /// \param property_name Property to aggregate.
    /// \param higher_is_better Direction to keep, or unset for this query's.
    /// \param aggregation Statistic a prediction reads, or unset for this query's.
    /// \param min_count Fewest deltas a transform needs to get a row.
    /// \throws std::invalid_argument When ``min_count`` is zero.
    TransformQuery WithStatistics(const std::string& property_name,
                                  std::optional<bool> higher_is_better = std::nullopt,
                                  std::optional<Aggregation> aggregation = std::nullopt,
                                  unsigned int min_count = 1) const;

    /// \brief Transforms whose predicted delta improves the objective, best first.
    ///
    /// \param property_name Property to predict; unset uses the attached
    ///     statistics. A property other than the attached one gets statistics
    ///     computed with a min_count of 1, keeping the direction and aggregation.
    /// \param higher_is_better Direction for this call, or unset for the
    ///     query's; the result keeps the query's own direction either way.
    /// \throws std::invalid_argument When ``property_name`` is unset and no
    ///     statistics are attached (``property_name is required``).
    TransformQuery Improves(const std::optional<std::string>& property_name = std::nullopt,
                            std::optional<bool> higher_is_better = std::nullopt) const;

    /// \brief Transforms whose predicted delta worsens the objective, worst first.
    ///
    /// The other side of zero from Improves; the same arguments and errors.
    TransformQuery Decreases(const std::optional<std::string>& property_name = std::nullopt,
                             std::optional<bool> higher_is_better = std::nullopt) const;

    /// \brief Transforms whose predicted delta is exactly zero, in query order.
    ///
    /// \throws std::invalid_argument When ``property_name`` is unset and no
    ///     statistics are attached.
    TransformQuery Unchanged(const std::optional<std::string>& property_name = std::nullopt) const;

    /// \brief The first ``n`` transforms in the current order (all when fewer).
    TransformQuery Top(std::size_t n) const;

    /// \brief Number of selected transforms.
    std::size_t Size() const;

    /// \brief A selected transform, by position in this query.
    ///
    /// \returns A reference into the shared list, valid while any query over
    ///     it is alive.
    /// \throws std::out_of_range When ``index`` is not below Size().
    const Transform& Get(std::size_t index) const;

    /// \brief Copies of the selected transforms, in order.
    std::vector<Transform> GetTransforms() const;

    /// \brief The attached statistics rows, sorted by transform SMIRKS, or
    /// std::nullopt when none are attached.
    ///
    /// They cover the transforms the query held when they were computed,
    /// which may be more than it holds now.
    const std::optional<std::vector<TransformStatistics>>& GetStatistics() const;

    /// \brief The statistics row of a selected transform.
    ///
    /// \returns The row with the transform's SMIRKS, or null when no
    ///     statistics are attached or the transform has no row.
    /// \throws std::out_of_range When ``index`` is not below Size().
    const TransformStatistics* FindStatistics(std::size_t index) const;

    /// \brief Property of the attached statistics, unset when none are attached.
    const std::optional<std::string>& GetPropertyName() const;

    /// \brief Direction Improves and Decreases use when not given one.
    bool GetHigherIsBetter() const;

    /// \brief Statistic a predicted delta is read from.
    Aggregation GetAggregation() const;

    /// \brief Export the selected transforms as an Arrow C stream of one record batch.
    ///
    /// The columns are the keys of ``to_dicts()``: ``transform`` and
    /// ``evidence_count``, then, when any selected transform has a statistics
    /// row, ``property``, ``predicted_delta`` (under GetAggregation()),
    /// ``count``, ``std`` and ``p_value``, null for a transform without one.
    ///
    /// \returns The stream, which owns copies of the values.
    io::ArrowStream ToArrow() const;

private:
    friend class Analyzer;

    using Statistics = std::optional<std::vector<TransformStatistics>>;

    /// A selected transform and its statistics row, NO_ROW when it has none.
    struct Entry {
        std::size_t transform;
        std::size_t statistics_row;
    };
    static constexpr std::size_t NO_ROW = std::numeric_limits<std::size_t>::max();

    TransformQuery() = default;

    /// This query's state with other entries.
    TransformQuery WithEntries(std::vector<Entry> entries) const;

    /// The selected transforms ``keep`` accepts, in order, with this query's
    /// statistics. oemmpa's private ``_filter``: Analyzer::FindOpportunities
    /// keeps the rules that generated a product.
    template <typename Predicate>
    TransformQuery Filter(Predicate keep) const {
        std::vector<Entry> entries;
        for (const Entry& entry : entries_) {
            if (keep((*transforms_)[entry.transform])) {
                entries.push_back(entry);
            }
        }
        return WithEntries(std::move(entries));
    }

    /// This query when it already has statistics of ``property_name`` (or
    /// any, when it is unset), else this query with them computed.
    TransformQuery EnsureStatistics(const std::optional<std::string>& property_name) const;

    /// The entries with a row whose prediction is above zero (``positive``)
    /// or below it, ranked by prediction away from zero.
    TransformQuery FilterByPrediction(const std::optional<std::string>& property_name,
                                      bool positive) const;

    double PredictedDelta(const Entry& entry) const;

    std::shared_ptr<const std::vector<Transform>> transforms_;
    std::vector<Entry> entries_;
    // Never null; transforms without statistics share one empty optional.
    std::shared_ptr<const Statistics> statistics_;
    std::optional<std::string> property_name_;
    bool higher_is_better_ = true;
    Aggregation aggregation_ = Aggregation::AVG;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_TRANSFORM_QUERY_H
