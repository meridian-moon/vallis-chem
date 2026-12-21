/**
 * @file select.h
 * @brief Molecule-bound selector compatible with OpenEye predicates.
 *
 * Select binds a selection to a molecule and provides an OpenEye-compatible
 * predicate interface for filtering atoms.
 */

#ifndef VALLIS_SELECT_SELECT_H
#define VALLIS_SELECT_SELECT_H

#include <memory>
#include <string>

#include <oechem.h>

#include "vallis/chem/select/selection.h"

namespace vallis::chem::select {

/**
 * @brief Molecule-bound selection evaluator.
 *
 * Select combines an Selection with a molecule to create an evaluator
 * that can be used directly with OpenEye's GetAtoms() method. It inherits
 * from OEUnaryPredicate to provide full compatibility.
 *
 * @code
 * // Using with parsed selection
 * auto sele = Selection::Parse("protein and chain A");
 * Select sel(mol, sele);
 * for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(sel); atom; ++atom) {
 *     // Process matching atoms
 * }
 *
 * // Direct string construction
 * Select sel2(mol, "name CA");
 * unsigned int count = 0;
 * for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(sel2); atom; ++atom) {
 *     count++;
 * }
 * @endcode
 *
 * @note The selector maintains internal caches for efficient repeated
 *       evaluation. For best performance, reuse the same Select instance.
 */
class Select : public OESystem::OEUnaryPredicate<OEChem::OEAtomBase> {
public:
    /**
     * @brief Construct from molecule and parsed selection.
     *
     * @param mol The molecule to select from (must outlive this selector).
     * @param sele The parsed selection to apply.
     */
    Select(OEChem::OEMolBase& mol, const Selection& sele);

    /**
     * @brief Construct from molecule and selection string.
     *
     * Convenience constructor that parses the string internally.
     *
     * @param mol The molecule to select from (must outlive this selector).
     * @param sele PyMOL-style selection string.
     * @throws SelectionError if parsing fails.
     */
    Select(OEChem::OEMolBase& mol, const std::string& sele);

    /// @brief Copy constructor (creates new evaluation context).
    Select(const Select& other);

    /// @brief Copy assignment operator.
    Select& operator=(const Select& other);

    /// @brief Destructor.
    ~Select() override;

    /**
     * @brief Evaluate predicate for an atom.
     *
     * Implements the OEUnaryPredicate interface. Returns true if the
     * atom matches the selection criteria.
     *
     * @param atom The atom to evaluate.
     * @return true if the atom matches the selection.
     */
    bool operator()(const OEChem::OEAtomBase& atom) const override;

    /**
     * @brief Create a copy for OpenEye compatibility.
     *
     * Required by OEUnaryFunction interface. Returns a dynamically
     * allocated copy that the caller must delete.
     *
     * @return New Select instance (caller takes ownership).
     */
    [[nodiscard]] OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>* CreateCopy() const override;

    /**
     * @brief Access the underlying selection.
     *
     * @return Reference to the Selection used by this selector.
     */
    [[nodiscard]] const Selection& GetSelection() const;

    /**
     * @brief Access the molecule bound to this selector.
     *
     * @return Reference to the molecule used by this selector.
     */
    [[nodiscard]] const OEChem::OEMolBase& GetMol() const;

private:
    struct Impl;
    std::unique_ptr<Impl> pimpl_; ///< PIMPL for binary compatibility
};

} // namespace vallis::chem::select

#endif // VALLIS_SELECT_SELECT_H
