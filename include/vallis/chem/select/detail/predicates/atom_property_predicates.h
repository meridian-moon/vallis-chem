/**
 * @file atom_property_predicates.h
 * @brief Atom property predicates (residue name, number, chain, element, index).
 *
 * These predicates match atoms based on their structural properties
 * from the PDB hierarchy (residue, chain) or intrinsic properties (element).
 */

#ifndef VALLIS_SELECT_DETAIL_PREDICATES_ATOM_PROPERTY_PREDICATES_H
#define VALLIS_SELECT_DETAIL_PREDICATES_ATOM_PROPERTY_PREDICATES_H

#include <string>
#include "vallis/chem/select/predicate.h"

namespace vallis::chem::select::detail {

/**
 * @brief Matches atoms by residue name.
 *
 * Supports exact matching or glob-style wildcards (* and ?).
 *
 * @code
 * // Selection: resn ALA
 * // Selection: resn AL*  (matches ALA, ALX, etc.)
 * @endcode
 */
class ResnPredicate : public Predicate {
public:
    /**
     * @brief Construct residue name predicate.
     * @param pattern Residue name or glob pattern.
     */
    explicit ResnPredicate(std::string pattern);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::RESN; }

private:
    std::string pattern_;
    bool has_wildcard_;
};

/**
 * @brief Matches atoms by residue number.
 *
 * Supports exact match, comparisons (<, <=, >, >=), and ranges.
 *
 * @code
 * // Selection: resi 42      (exact match)
 * // Selection: resi 1-100   (range)
 * // Selection: resi > 50    (comparison)
 * @endcode
 */
class ResiPredicate : public Predicate {
public:
    /// Comparison operators for residue number matching
    enum class Op { EQ, LT, LE, GT, GE, RANGE };

    /**
     * @brief Construct with single value and operator.
     * @param value Residue number to compare against.
     * @param op Comparison operator (default: exact match).
     */
    explicit ResiPredicate(int value, Op op = Op::EQ);

    /**
     * @brief Construct with range.
     * @param start Start of range (inclusive).
     * @param end End of range (inclusive).
     */
    ResiPredicate(int start, int end);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::RESI; }

private:
    int value_;
    int end_value_;
    Op op_;
};

/**
 * @brief Matches atoms by chain identifier.
 *
 * Compares the whole chain ID, OEResidue::GetExtChainID(), without the spaces
 * around it and with its case. A blank ID is the empty string.
 *
 * The canonical text puts the ID in double quotes unless it is a letter or digit
 * followed by letters, digits, "_" and "-". The selection language has no escape
 * for a double quote, so the canonical text of an ID that contains one does not
 * parse.
 *
 * @code
 * // Selection: chain A
 * // Selection: chain A-2
 * // Selection: chain "my chain"
 * // Selection: chain ""          (atoms without a chain ID)
 * @endcode
 */
class ChainPredicate : public Predicate {
public:
    /**
     * @brief Construct chain predicate.
     * @param chain_id Whole chain identifier, without quotes.
     */
    explicit ChainPredicate(const std::string& chain_id);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::CHAIN; }

private:
    std::string chain_id_;
};

/**
 * @brief Matches atoms by element symbol.
 *
 * Element symbols are case-insensitive and converted to atomic numbers
 * internally for efficient comparison.
 *
 * @code
 * // Selection: elem C   (carbon)
 * // Selection: elem Fe  (iron)
 * @endcode
 */
class ElemPredicate : public Predicate {
public:
    /**
     * @brief Construct element predicate.
     * @param element Element symbol (e.g., "C", "Fe").
     */
    explicit ElemPredicate(const std::string& element);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::ELEM; }

private:
    unsigned int atomic_num_; ///< Precomputed atomic number
    std::string element_;     ///< Normalized element symbol
};

/**
 * @brief Matches atoms by atom index.
 *
 * Supports exact match, comparisons, and ranges. Atom indices are
 * zero-based and molecule-specific.
 *
 * @code
 * // Selection: index 0       (first atom)
 * // Selection: index 0-99    (first 100 atoms)
 * // Selection: index >= 100  (atoms after first 100)
 * @endcode
 */
class IndexPredicate : public Predicate {
public:
    /// Comparison operators for index matching
    enum class Op { EQ, LT, LE, GT, GE, RANGE };

    /**
     * @brief Construct with single value and operator.
     * @param value Atom index to compare against.
     * @param op Comparison operator (default: exact match).
     */
    explicit IndexPredicate(unsigned int value, Op op = Op::EQ);

    /**
     * @brief Construct with range.
     * @param start Start of range (inclusive).
     * @param end End of range (inclusive).
     */
    IndexPredicate(unsigned int start, unsigned int end);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::INDEX; }

private:
    unsigned int value_;
    unsigned int end_value_;
    Op op_;
};

/**
 * @brief Matches atoms by serial number (PDB atom ID).
 *
 * Supports exact match, comparisons (<, <=, >, >=), and ranges.
 *
 * @code
 * // Selection: id 42       (exact match)
 * // Selection: serial 42   (alias)
 * // Selection: id 1-100    (range)
 * // Selection: id > 50     (comparison)
 * @endcode
 */
class IdPredicate : public Predicate {
public:
    /// Comparison operators for serial number matching
    enum class Op { EQ, LT, LE, GT, GE, RANGE };

    /**
     * @brief Construct with single value and operator.
     * @param value Serial number to compare against.
     * @param op Comparison operator (default: exact match).
     */
    explicit IdPredicate(int value, Op op = Op::EQ);

    /**
     * @brief Construct with range.
     * @param start Start of range (inclusive).
     * @param end End of range (inclusive).
     */
    IdPredicate(int start, int end);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::ID; }

private:
    int value_;
    int end_value_;
    Op op_;
};

/**
 * @brief Matches atoms by alternate location identifier.
 *
 * Alternate location is a single character from the PDB hierarchy.
 *
 * @code
 * // Selection: alt A
 * @endcode
 */
class AltPredicate : public Predicate {
public:
    /**
     * @brief Construct alternate location predicate.
     * @param alt_id Single-character alternate location identifier.
     */
    explicit AltPredicate(std::string alt_id);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::ALT; }

private:
    std::string alt_id_;
};

/**
 * @brief Matches atoms by B-factor (temperature factor).
 *
 * Supports exact match, comparisons (<, <=, >, >=), and ranges
 * with floating-point values.
 *
 * @code
 * // Selection: b 30.5       (exact match)
 * // Selection: bfactor 30.5 (alias)
 * // Selection: b 20.0-50.0  (range)
 * // Selection: b > 30.0     (comparison)
 * @endcode
 */
class BFactorPredicate : public Predicate {
public:
    /// Comparison operators for B-factor matching
    enum class Op { EQ, LT, LE, GT, GE, RANGE };

    /**
     * @brief Construct with single value and operator.
     * @param value B-factor to compare against.
     * @param op Comparison operator (default: exact match).
     */
    explicit BFactorPredicate(float value, Op op = Op::EQ);

    /**
     * @brief Construct with range.
     * @param start Start of range (inclusive).
     * @param end End of range (inclusive).
     */
    BFactorPredicate(float start, float end);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::B_FACTOR; }

private:
    float value_;
    float end_value_;
    Op op_;
};

/**
 * @brief Matches atoms by fragment number.
 *
 * Supports exact match, comparisons (<, <=, >, >=), and ranges.
 *
 * @code
 * // Selection: frag 1        (exact match)
 * // Selection: fragment 1    (alias)
 * // Selection: frag 1-3      (range)
 * // Selection: frag > 2      (comparison)
 * @endcode
 */
class FragmentPredicate : public Predicate {
public:
    /// Comparison operators for fragment number matching
    enum class Op { EQ, LT, LE, GT, GE, RANGE };

    /**
     * @brief Construct with single value and operator.
     * @param value Fragment number to compare against.
     * @param op Comparison operator (default: exact match).
     */
    explicit FragmentPredicate(unsigned int value, Op op = Op::EQ);

    /**
     * @brief Construct with range.
     * @param start Start of range (inclusive).
     * @param end End of range (inclusive).
     */
    FragmentPredicate(unsigned int start, unsigned int end);

    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override;
    [[nodiscard]] PredicateType Type() const override { return PredicateType::FRAGMENT; }

private:
    unsigned int value_;
    unsigned int end_value_;
    Op op_;
};

} // namespace vallis::chem::select::detail

#endif // VALLIS_SELECT_DETAIL_PREDICATES_ATOM_PROPERTY_PREDICATES_H
