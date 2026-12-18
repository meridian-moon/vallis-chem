/**
 * @file selection.h
 * @brief Immutable, parsed selection representation.
 *
 * Selection represents a parsed selection expression that can be applied
 * to multiple molecules. The selection is immutable and thread-safe once
 * constructed.
 */

#ifndef VALLIS_SELECT_SELECTION_H
#define VALLIS_SELECT_SELECTION_H

#include <memory>
#include <string>

#include "vallis/chem/select/predicate.h"

namespace vallis::chem::select {

/**
 * @brief Immutable, thread-safe parsed selection.
 *
 * Selection holds a parsed predicate tree that can be used with Select
 * to filter atoms. Once created, the selection is immutable and can be
 * safely shared across threads.
 *
 * @code
 * // Parse a selection string
 * auto sele = Selection::Parse("protein and chain A");
 *
 * // Check what predicates are used
 * if (sele.ContainsPredicate(PredicateType::AROUND)) {
 *     // Spatial index will be needed
 * }
 *
 * // Get canonical form for comparison
 * std::cout << sele.ToCanonical() << std::endl;
 * @endcode
 */
class Selection {
public:
    /**
     * @brief Parse a selection string into an Selection.
     *
     * @param sele PyMOL-style selection string.
     * @return Parsed selection object.
     * @throws SelectionError if parsing fails.
     *
     * @see detail/parser.h for supported selection syntax.
     */
    static Selection Parse(const std::string& sele);

    /**
     * @brief Default constructor creates an empty selection.
     *
     * An empty selection matches all atoms (equivalent to "all" keyword).
     */
    Selection();

    /// @brief Copy constructor.
    Selection(const Selection& other);

    /// @brief Move constructor.
    Selection(Selection&& other) noexcept;

    /// @brief Copy assignment operator.
    Selection& operator=(const Selection& other);

    /// @brief Move assignment operator.
    Selection& operator=(Selection&& other) noexcept;

    /// @brief Destructor.
    ~Selection();

    /**
     * @brief Get canonical string representation.
     *
     * Returns a normalized form of the selection suitable for comparison
     * and display. AND/OR children are sorted alphabetically.
     *
     * @return Canonical selection string.
     */
    [[nodiscard]] std::string ToCanonical() const;

    /**
     * @brief Check if selection contains a predicate of given type.
     *
     * Useful for determining what resources may be needed for evaluation.
     * For example, distance predicates require a spatial index.
     *
     * @param type The predicate type to search for.
     * @return true if the selection tree contains this predicate type.
     */
    [[nodiscard]] bool ContainsPredicate(PredicateType type) const;

    /**
     * @brief Access the root predicate for direct evaluation.
     *
     * @return Reference to the root predicate.
     * @note Prefer using Select for atom evaluation.
     */
    [[nodiscard]] const Predicate& Root() const;

    /**
     * @brief Check if this is an empty selection.
     *
     * An empty selection (created by default constructor or Parse(""))
     * matches all atoms.
     *
     * @return true if this selection matches all atoms.
     */
    [[nodiscard]] bool IsEmpty() const;

private:
    /// @brief Private constructor from root predicate.
    explicit Selection(Predicate::Ptr root);

    struct Impl;
    std::unique_ptr<Impl> pimpl_;  ///< PIMPL for binary compatibility
};

}  // namespace vallis::chem::select

#endif  // VALLIS_SELECT_SELECTION_H
