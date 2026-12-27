#ifndef VALLIS_MMPA_OPPORTUNITY_H
#define VALLIS_MMPA_OPPORTUNITY_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "vallis/chem/mmpa/objective.h"
#include "vallis/chem/mmpa/pair_query.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/transform_application.h"
#include "vallis/chem/mmpa/transform_query.h"

namespace vallis::chem::mmpa {

/// \brief Keyword arguments of Analyzer::Generate, oemmpa's ``generate``.
///
/// The objective may be given whole or by the ``property_name``,
/// ``higher_is_better`` and ``aggregation`` shorthand, as oemmpa's
/// ``coerce_objective`` took it; given both, the shorthand must agree with
/// the objective. ``min_evidence`` is an ``int`` so that a negative value
/// reaches Validate and gets oemmpa's message.
struct GenerateOptions {
    /// Keeps the improving transforms and attaches their statistics.
    std::optional<Objective> objective;
    /// Shorthand for an objective of this property.
    std::optional<std::string> property_name;
    /// The shorthand objective's direction; true when unset.
    std::optional<bool> higher_is_better;
    /// The shorthand objective's aggregation.
    Aggregation aggregation = Aggregation::AVG;
    /// Fewest pairs a transform needs to be applied; 0 applies every one.
    int min_evidence = 1;
    /// Skip a malformed or unsupported transform instead of throwing.
    bool skip_unsupported = true;
    /// Transforms to apply instead of the analysed ones. Without an
    /// objective the products carry this query's statistics.
    std::optional<TransformQuery> transforms;

    /// \brief Check the options in oemmpa's order, with its messages.
    ///
    /// \throws std::invalid_argument On a negative ``min_evidence``, an
    ///     invalid objective, or shorthand that disagrees with the objective.
    void Validate() const;

    /// \brief The objective the options describe, validated.
    ///
    /// \returns ``objective``, or one built from ``property_name`` with
    ///     ``higher_is_better`` and ``aggregation``, or unset when neither is given.
    /// \throws std::invalid_argument As Validate.
    std::optional<Objective> ResolveObjective() const;
};

/// \brief Keyword arguments of Analyzer::FindOpportunities, oemmpa's ``opportunities``.
///
/// The objective rules as GenerateOptions'; here it is required.
struct OpportunityOptions {
    std::optional<Objective> objective;
    std::optional<std::string> property_name;
    std::optional<bool> higher_is_better;
    Aggregation aggregation = Aggregation::AVG;
    /// Fewest pairs a transform needs to be applied; 0 applies every one.
    int min_evidence = 1;
    /// Skip a malformed or unsupported transform instead of throwing.
    bool skip_unsupported = true;
    /// Label of a source that is not an analysed molecule's ID; the source
    /// itself when unset.
    std::optional<std::string> source_id;

    /// \brief Check the options in oemmpa's order, with its messages.
    ///
    /// \throws std::invalid_argument As GenerateOptions::Validate, or
    ///     ``objective or property_name is required`` when neither is given.
    void Validate() const;

    /// \brief The objective the options describe, validated.
    ///
    /// \throws std::invalid_argument As Validate.
    Objective ResolveObjective() const;
};

/// \brief One molecule's improvement opportunities, oemmpa's ``OpportunityResult``.
///
/// ``rules`` are the improving transforms that generated a product,
/// ``products`` those products, and ``pairs`` the improving observed pairs of
/// those transforms that start from the molecule (from any molecule when the
/// source is not an analysed one).
///
/// A default Opportunity's queries are over empty lists, so Python's keyword
/// constructor, which starts from one as for every result struct, can leave
/// them unset. Analyzer::FindOpportunities sets every field, so it builds no
/// empty list.
struct Opportunity {
    std::string molecule_id;
    std::string source_smiles;
    PairQuery pairs{std::make_shared<const std::vector<MatchedPair>>()};
    std::vector<GeneratedProduct> products;
    TransformQuery rules{std::make_shared<const std::vector<Transform>>()};
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_OPPORTUNITY_H
