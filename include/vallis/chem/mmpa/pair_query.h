#ifndef VALLIS_MMPA_PAIR_QUERY_H
#define VALLIS_MMPA_PAIR_QUERY_H

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "vallis/chem/io/arrow_stream.h"
#include "vallis/chem/mmpa/matched_pair.h"

namespace vallis::chem::mmpa {

/// \brief Chainable filter over a shared, immutable list of matched pairs.
///
/// Every filter returns a new query over the same list that holds only the
/// positions it selected, so chaining copies indices and never a
/// MatchedPair; Get returns a reference into the shared list. The order of
/// the list is kept. The delta properties are the property columns a Python
/// export adds; a delta filter appends its property to them.
class PairQuery {
public:
    /// \brief Query every pair of a list.
    ///
    /// \param pairs The list; shared by every query derived from this one.
    /// \throws std::invalid_argument When ``pairs`` is null.
    explicit PairQuery(std::shared_ptr<const std::vector<MatchedPair>> pairs);

    /// \brief The same pairs, with ``property_name`` added to the delta
    /// properties unless it is there already.
    PairQuery WithDelta(const std::string& property_name) const;

    /// \brief Pairs whose property delta improves the objective.
    ///
    /// A delta compares as a Python float does, so a NaN delta passes no
    /// direction filter.
    ///
    /// \param property_name Property whose delta is compared.
    /// \param higher_is_better True to keep deltas above zero, false below.
    /// \throws MissingPropertyError When a selected pair lacks the property.
    PairQuery Improves(const std::string& property_name, bool higher_is_better = true) const;

    /// \brief Pairs whose property delta worsens the objective; the opposite
    /// side of zero from Improves.
    ///
    /// \throws MissingPropertyError When a selected pair lacks the property.
    PairQuery Decreases(const std::string& property_name, bool higher_is_better = true) const;

    /// \brief Pairs whose property delta is exactly zero.
    ///
    /// \throws MissingPropertyError When a selected pair lacks the property.
    PairQuery Unchanged(const std::string& property_name) const;

    /// \brief Pairs whose constant region matches a SMARTS.
    ///
    /// A region SMILES that does not parse matches nothing. The SMARTS is
    /// compiled before any pair is read, so an invalid one throws even for an
    /// empty query.
    ///
    /// \throws InvalidQueryError When the SMARTS is invalid; the message is
    ///     ``invalid SMARTS: <smarts>``, as oemmpa's.
    PairQuery WhereConstantMatches(const std::string& smarts) const;

    /// \brief Pairs whose source variable matches a SMARTS.
    ///
    /// \throws InvalidQueryError When the SMARTS is invalid.
    PairQuery WhereFromMatches(const std::string& smarts) const;

    /// \brief Pairs whose target variable matches a SMARTS.
    ///
    /// \throws InvalidQueryError When the SMARTS is invalid.
    PairQuery WhereToMatches(const std::string& smarts) const;

    /// \brief Pairs whose source and target variables match the given SMARTS;
    /// an unset side is not filtered.
    ///
    /// \throws InvalidQueryError When a given SMARTS is invalid.
    PairQuery WhereVariablesMatch(const std::optional<std::string>& from_smarts,
                                  const std::optional<std::string>& to_smarts) const;

    /// \brief Number of selected pairs.
    std::size_t Size() const;

    /// \brief A selected pair, by position in this query.
    ///
    /// \returns A reference into the shared list, valid while any query over
    ///     it is alive.
    /// \throws std::out_of_range When ``index`` is not below Size().
    const MatchedPair& Get(std::size_t index) const;

    /// \brief Copies of the selected pairs, in order.
    std::vector<MatchedPair> GetPairs() const;

    /// \brief Properties whose deltas an export adds, in the order added.
    const std::vector<std::string>& GetDeltaProperties() const;

    /// \brief Export the selected pairs as an Arrow C stream of one record batch.
    ///
    /// The columns are those of ``to_arrow`` over the pairs, with a
    /// ``<property>_delta`` column for each of GetDeltaProperties(), which
    /// replaces a pair column of the same name in its place. The pairs are
    /// read in place, not copied first.
    ///
    /// \returns The stream, which owns copies of the values.
    /// \throws std::invalid_argument When a delta property name is not valid UTF-8.
    /// \throws MissingPropertyError When a pair lacks a delta property.
    io::ArrowStream ToArrow() const;

private:
    friend class Analyzer;

    PairQuery(std::shared_ptr<const std::vector<MatchedPair>> pairs,
              std::vector<std::size_t> indices, std::vector<std::string> delta_properties);

    /// The selected pairs ``keep`` accepts, in order. oemmpa's private
    /// ``_filter``: Analyzer::FindOpportunities narrows the pairs to a
    /// molecule's and to the transforms that generated a product, which no
    /// public filter expresses.
    template <typename Predicate>
    PairQuery Filter(Predicate keep) const {
        std::vector<std::size_t> selected;
        for (const std::size_t index : indices_) {
            if (keep((*pairs_)[index])) {
                selected.push_back(index);
            }
        }
        return PairQuery(pairs_, std::move(selected), delta_properties_);
    }

    /// The selected pairs whose delta is on one side of zero (sign 1 or -1)
    /// or exactly zero (sign 0).
    PairQuery FilterByDelta(const std::string& property_name, int sign) const;

    // SWIG cannot parse a const member-function-pointer parameter; the method
    // is private, so the binding loses nothing.
#ifndef SWIG
    /// The selected pairs whose region, read by ``region``, matches ``smarts``.
    PairQuery FilterBySmarts(const std::string& smarts,
                             const std::string& (MatchedPair::*region)() const) const;
#endif

    std::vector<std::string> DeltaPropertiesWith(const std::string& property_name) const;

    std::shared_ptr<const std::vector<MatchedPair>> pairs_;
    // Positions in *pairs_, ascending.
    std::vector<std::size_t> indices_;
    std::vector<std::string> delta_properties_;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_PAIR_QUERY_H
