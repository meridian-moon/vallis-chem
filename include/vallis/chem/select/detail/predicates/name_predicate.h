/**
 * @file name_predicate.h
 * @brief Atom name matching predicate.
 *
 * Matches atoms by their PDB atom name with optional glob-style wildcards.
 */

#ifndef VALLIS_SELECT_DETAIL_PREDICATES_NAME_PREDICATE_H
#define VALLIS_SELECT_DETAIL_PREDICATES_NAME_PREDICATE_H

#include "vallis/chem/select/predicate.h"
#include <string>

namespace vallis::chem::select::detail {

/**
 * @brief Matches atoms by name with optional glob patterns.
 *
 * Supports exact matching or glob-style wildcards:
 * - `*` matches zero or more characters
 * - `?` matches exactly one character
 *
 * @code
 * // Exact match
 * NamePredicate("CA")   // Matches alpha carbons
 *
 * // Wildcard patterns
 * NamePredicate("C*")   // Matches CA, CB, CG, etc.
 * NamePredicate("?G")   // Matches CG, OG, etc.
 * @endcode
 */
class NamePredicate : public Predicate {
public:
    /**
     * @brief Construct name predicate.
     * @param pattern Atom name or glob pattern to match.
     */
    explicit NamePredicate(std::string pattern);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::NAME; }

private:
    std::string pattern_;    ///< Name pattern (may contain wildcards)
    bool has_wildcard_;      ///< True if pattern contains * or ?
};

}  // namespace vallis::chem::select::detail

#endif  // VALLIS_SELECT_DETAIL_PREDICATES_NAME_PREDICATE_H
