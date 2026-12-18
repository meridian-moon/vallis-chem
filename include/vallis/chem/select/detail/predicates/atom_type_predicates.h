/**
 * @file atom_type_predicates.h
 * @brief Atom type predicates based on element and bonding.
 *
 * These predicates classify atoms by their element type and bonding
 * environment (heavy atoms, hydrogens, polar/nonpolar).
 */

#ifndef VALLIS_SELECT_DETAIL_PREDICATES_ATOM_TYPE_PREDICATES_H
#define VALLIS_SELECT_DETAIL_PREDICATES_ATOM_TYPE_PREDICATES_H

#include "vallis/chem/select/predicate.h"

namespace vallis::chem::select::detail {

/**
 * @brief Matches non-hydrogen atoms (heavy atoms).
 *
 * Returns true for any atom with atomic number > 1.
 */
class HeavyPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "heavy"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::HEAVY; }
};

/**
 * @brief Matches hydrogen atoms.
 *
 * Returns true for atoms with atomic number == 1.
 */
class HydrogenPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "hydrogen"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::HYDROGEN; }
};

/**
 * @brief Matches polar hydrogens (bonded to N, O, or S).
 *
 * Polar hydrogens participate in hydrogen bonding. This predicate
 * checks if the hydrogen is directly bonded to nitrogen (7),
 * oxygen (8), or sulfur (16).
 */
class PolarHydrogenPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "polar_hydrogen"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::POLAR_HYDROGEN; }
};

/**
 * @brief Matches nonpolar hydrogens (bonded to carbon).
 *
 * Nonpolar hydrogens are hydrogens directly bonded to carbon. Isolated
 * hydrogens or hydrogens bonded to heteroatoms are not considered nonpolar.
 */
class NonpolarHydrogenPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "nonpolar_hydrogen"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::NONPOLAR_HYDROGEN; }
};

}  // namespace vallis::chem::select::detail

#endif  // VALLIS_SELECT_DETAIL_PREDICATES_ATOM_TYPE_PREDICATES_H
