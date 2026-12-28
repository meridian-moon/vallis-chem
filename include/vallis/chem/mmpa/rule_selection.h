#ifndef VALLIS_MMPA_RULE_SELECTION_H
#define VALLIS_MMPA_RULE_SELECTION_H

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "vallis/chem/mmpa/query_environment.h"
#include "vallis/chem/mmpa/rule_environment_statistics.h"
#include "vallis/chem/mmpa/statistics.h"

namespace vallis::chem::mmpa {

/// \brief How the best of several matching rule environments is chosen.
///
/// Each score ranks rows by a key and keeps the largest: radius then count,
/// negated radius then count, count then radius, or negated count then
/// radius. The smaller rule-environment id breaks a full tie. oemmpa's score
/// strings (``"largest-radius"`` and so on, with the ``"-min-radius"`` alias
/// of ``"smallest-radius"``) are Python's to convert.
enum class RuleScore {
    LARGEST_RADIUS,
    SMALLEST_RADIUS,
    LARGEST_COUNT,
    SMALLEST_COUNT,
};

/// \brief Which rows a rule identity is read from.
enum class RuleView {
    /// One row per reversible rule and environment: of a stored row and its
    /// reverse, the one with the smaller (from, to, id), as MMPDB's
    /// non-symmetric index keeps one direction.
    MMPDB_COMPATIBLE,
    /// Every stored row.
    OPENEYE_NATIVE,
};

/// \brief Filters and scoring for rule-environment selection and prediction.
///
/// oemmpa's ``Selection`` and ``RuleSelectionOptions`` merged into one
/// struct, without their aliases (``substructure`` and
/// ``substructure_smarts`` are ``variable_smarts``). The defaults are
/// oemmpa's. Radii and the pair floor are ``int`` so that a negative value
/// reaches Validate and gets oemmpa's message.
struct RuleSelection {
    /// Property whose rows are kept; every property when unset.
    std::optional<std::string> property_name;
    /// Smallest environment radius kept, inclusive, in 0..5.
    int min_radius = 0;
    /// Largest environment radius kept, inclusive, in 0..5.
    int max_radius = 5;
    /// Fewest supporting pairs a row needs.
    int min_pairs = 1;
    /// SMARTS the source or the target variable fragment must match.
    std::optional<std::string> variable_smarts;
    /// One comparison over ``count`` or ``radius``, such as ``"count >= 3"``.
    std::optional<std::string> where;
    RuleScore score = RuleScore::LARGEST_RADIUS;
    /// Statistic a prediction reads.
    Aggregation aggregation = Aggregation::AVG;
    RuleView rule_view = RuleView::MMPDB_COMPATIBLE;

    /// \brief Check the fields in oemmpa's order, with its messages.
    ///
    /// The ranges come first (min_radius, max_radius, their order,
    /// min_pairs), then the enumerators (score, aggregation, rule_view). An
    /// unknown enumerator is one cast from an out-of-range integer; its
    /// message carries the integer where oemmpa's carried the string.
    ///
    /// \throws std::invalid_argument On the first field that fails.
    void Validate() const;
};

/// \brief A property delta predicted from a selected rule environment.
struct RuleEnvironmentPrediction {
    std::uint64_t rule_environment_id = 0;
    /// Transform SMILES of the selected row, ``from>>to``.
    std::string transform;
    std::string property_name;
    Aggregation aggregation = Aggregation::AVG;
    double predicted_delta = 0.0;
    /// The starting value plus the delta, when a starting value was given.
    std::optional<double> predicted_value;
    std::uint32_t count = 0;
    unsigned int radius = 0;
    std::string smarts;
    std::string pseudosmiles;
    std::optional<double> std;
    std::optional<double> p_value;
    /// The query molecule's environment, set by DuckDBStore::PredictQueryPropertyDelta.
    std::optional<QueryEnvironment> query_environment;
    /// The reference molecule's environment, set by DuckDBStore::PredictQueryPropertyDelta.
    std::optional<QueryEnvironment> reference_environment;
};

/// \brief A stored rule environment that applies to a query molecule.
///
/// oemmpa's ``QueryEnvironmentMatch``, returned by
/// DuckDBStore::FindQueryEnvironments.
struct QueryEnvironmentMatch {
    /// The query molecule's environment the row matched: the row's implicit
    /// ``[*:1][H]`` environment when the query has no fragmentable cut.
    QueryEnvironment query_environment;
    RuleEnvironmentStatistics statistics;
};

/// \brief The rows of a rule view.
///
/// \param rows Rule-environment statistics, in any order.
/// \param rule_view View to read.
/// \returns Every row for OPENEYE_NATIVE. For MMPDB_COMPATIBLE, one row per
///     (property, radius, SMARTS, pseudo-SMILES, parent SMARTS, unordered
///     variable pair) with the smallest (from, to, id), in the order each
///     group first appears, as oemmpa's dict-based grouping returned them.
/// \throws std::invalid_argument On an unknown view.
std::vector<RuleEnvironmentStatistics> select_rule_view(
    const std::vector<RuleEnvironmentStatistics>& rows,
    RuleView rule_view = RuleView::MMPDB_COMPATIBLE);

/// \brief The rows a selection keeps, in their view's order.
///
/// The selection's rule view is applied first, so a group's representative
/// is chosen before any other filter looks at it; then the property, the
/// transform, the radius range, the pair floor, the variable SMARTS and the
/// where expression. This is oemmpa's
/// ``RuleEnvironmentStatisticsCollection.filter``.
///
/// The where grammar is oemmpa's: optional whitespace, an identifier, one of
/// ``>= <= == > <``, ASCII decimal digits and optional whitespace, where
/// whitespace is Python's (Unicode spaces included). The identifier must be
/// ``count`` or ``radius``. The expression and the SMARTS are parsed once per
/// call, before any row is read, so a bad one is reported for empty input
/// too; the SMARTS is checked first.
///
/// \param rows Rule-environment statistics, in any order.
/// \param selection Filters to apply.
/// \param transform Transform SMILES the rows must have, when set.
/// \returns Copies of the kept rows.
/// \throws std::invalid_argument When ``selection`` is invalid (Validate).
/// \throws InvalidQueryError ``invalid SMARTS: <smarts>``, or
///     ``unsupported where variable: <name>`` for a well-formed comparison
///     over another identifier (or an unmatched expression that starts with
///     one), or ``unsupported where expression: <where>`` otherwise.
std::vector<RuleEnvironmentStatistics> filter_rule_environments(
    const std::vector<RuleEnvironmentStatistics>& rows, const RuleSelection& selection,
    const std::optional<std::string>& transform = std::nullopt);

/// \brief The best rule environment of each (property, transform).
///
/// filter_rule_environments, then the best row of each (property,
/// transform) under the selection's score, sorted by property, transform and
/// id. This is the selection oemmpa's ``find_transform_environments`` made.
///
/// \param rows Rule-environment statistics, in any order.
/// \param selection Filters and score.
/// \param transform Transform SMILES the rows must have, when set.
/// \returns Copies of the selected rows.
/// \throws As filter_rule_environments.
std::vector<RuleEnvironmentStatistics> select_rule_environments(
    const std::vector<RuleEnvironmentStatistics>& rows, const RuleSelection& selection,
    const std::optional<std::string>& transform = std::nullopt);

/// \brief Predict a property delta from the best matching rule environment.
///
/// The rows filter_rule_environments keeps for ``transform``; the best of
/// them under the selection's score, over every property when the selection
/// names none.
///
/// \param rows Rule-environment statistics, in any order.
/// \param transform Transform SMILES to predict, ``from>>to``.
/// \param selection Filters, score and aggregation.
/// \param value Starting property value, for ``predicted_value``.
/// \returns The prediction, without query or reference environments.
/// \throws std::out_of_range When no row matches; the message is ``transform``,
///     oemmpa's KeyError key.
/// \throws As filter_rule_environments.
RuleEnvironmentPrediction predict_rule_environment_delta(
    const std::vector<RuleEnvironmentStatistics>& rows, const std::string& transform,
    const RuleSelection& selection = {}, std::optional<double> value = std::nullopt);

namespace detail {

/// \brief filter_rule_environments without the copies.
///
/// The one selection pass behind the public functions and
/// DuckDBStore::PredictQueryPropertyDelta, which index the kept rows rather
/// than copy them.
///
/// \returns Pointers into ``rows``, in the order filter_rule_environments
///     returns its copies.
/// \throws As filter_rule_environments.
std::vector<const RuleEnvironmentStatistics*> filter_rule_environment_rows(
    const std::vector<RuleEnvironmentStatistics>& rows, const RuleSelection& selection,
    const std::optional<std::string>& transform);

/// \brief Whether ``candidate`` outranks ``current`` under ``score``.
///
/// Strict, so a caller that keeps the first best row on a full tie matches
/// Python's ``max``.
bool outranks(const RuleEnvironmentStatistics& candidate, const RuleEnvironmentStatistics& current,
              RuleScore score);

/// \brief The prediction a selected row gives.
RuleEnvironmentPrediction predict_from_row(const RuleEnvironmentStatistics& row,
                                           Aggregation aggregation, std::optional<double> value);

} // namespace detail

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_RULE_SELECTION_H
