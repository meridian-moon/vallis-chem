/**
 * @file residue_selector.h
 * @brief Residue selector types and utility functions.
 *
 * Provides a Selector struct for identifying unique residue positions,
 * an ResidueSelector predicate for matching atoms by residue, and
 * utility functions for extracting and parsing selector sets.
 */

#ifndef VALLIS_SELECT_RESIDUE_SELECTOR_H
#define VALLIS_SELECT_RESIDUE_SELECTOR_H

#include <set>
#include <string>
#include <utility>
#include <vector>

#include <oechem.h>

namespace vallis::chem::select {

class Selection;
class Select;

/**
 * @brief Identifies a residue, or every residue that fits a pattern.
 *
 * A Selector combines residue name, number, chain ID, and insert code. The
 * string format is "NAME:NUMBER:ICODE:CHAIN", e.g., "ALA:123: :A".
 *
 * An empty field is a wildcard in Matches(): ":300::" matches residue 300 of
 * every chain, and ":::A" every residue of chain A. One space in NAME means that
 * the residue has no name, one space in ICODE no insertion code, and one space in
 * CHAIN a blank chain ID. The same holds for a Selector built in code: one whose
 * name, chain, or insert_code is empty, such as the chain and name of a
 * default-constructed Selector, matches any value of that field.
 *
 * Equality, order, and hashing compare the fields as they are, so ":300::"
 * equals only ":300::".
 *
 * @code
 * auto sel = Selector::FromString("ALA:123: :A");
 * std::cout << sel.ToString() << "\n";  // "ALA:123: :A"
 *
 * // Every residue numbered 123
 * Selector::FromString(":123::").Matches(sel);  // true
 *
 * // Extract from an atom
 * auto sel2 = Selector::FromAtom(atom);
 * @endcode
 */
struct Selector {
    std::string name;                ///< Residue name (e.g., "ALA", "GLY"; " " when blank)
    int residue_number;              ///< Residue sequence number
    std::string chain;               ///< Chain identifier (e.g., "A", "AB"; " " when blank)
    std::string insert_code;         ///< PDB insertion code (default " ")
    bool any_residue_number = false; ///< Match any number; residue_number is then ignored

    Selector() : residue_number(0), insert_code(" ") {}

    Selector(std::string name, int residue_number, std::string chain, std::string insert_code = " ")
        : name(std::move(name)),
          residue_number(residue_number),
          chain(std::move(chain)),
          insert_code(std::move(insert_code)) {}

    /**
     * @brief Create a Selector from an atom's residue information.
     * @param atom The atom to extract residue info from.
     * @return Selector for the atom's residue.
     */
    static Selector FromAtom(const OEChem::OEAtomBase& atom);

    /**
     * @brief Create a Selector from an OEResidue.
     *
     * The chain is OEChem's extended chain ID, trimmed, or one space when it is
     * blank. A blank name is one space too; any other name and the insertion code
     * are kept as read.
     *
     * @param res The residue to extract info from.
     * @return Selector for the residue.
     */
    static Selector FromResidue(const OEChem::OEResidue& res);

    /**
     * @brief Parse a Selector from string format "NAME:NUMBER:ICODE:CHAIN".
     *
     * The text must have exactly four fields; each is trimmed of spaces and tabs.
     * An empty field is a wildcard, and an empty NUMBER sets any_residue_number.
     * A NAME, ICODE, or CHAIN of nothing but spaces and tabs is not empty: it
     * becomes one space, for a residue without a name, no insertion code, or a
     * blank chain.
     *
     * @param selector_str The selector string to parse.
     * @return Parsed Selector.
     * @throws SelectionError if the format is invalid.
     */
    static Selector FromString(const std::string& selector_str);

    /**
     * @brief Convert to string format "NAME:NUMBER:ICODE:CHAIN".
     * @return String representation, with an empty field for each wildcard.
     */
    [[nodiscard]] std::string ToString() const;

    /**
     * @brief Test whether a residue fits this Selector, wildcards applied.
     *
     * An empty name, insert_code, or chain of this Selector matches any value,
     * and any_residue_number matches any number. Names are compared trimmed, so a
     * name of one space matches a blank name and nothing else. The other fields,
     * and the case of every field, must agree exactly.
     *
     * @param residue An exact residue, as FromAtom() gives. Its empty fields and
     *     its any_residue_number have no special meaning.
     * @return true if the residue matches.
     */
    [[nodiscard]] bool Matches(const Selector& residue) const;

    /// @brief Comparison by (chain, residue_number, any_residue_number, insert_code, name).
    bool operator<(const Selector& other) const;
    bool operator>(const Selector& other) const;
    bool operator<=(const Selector& other) const;
    bool operator>=(const Selector& other) const;
    bool operator==(const Selector& other) const;
    bool operator!=(const Selector& other) const;
};

/**
 * @brief Predicate that matches atoms belonging to specific residues.
 *
 * Accepts a selector string (comma/semicolon/newline-separated) or a set
 * of Selector objects. An atom matches when any of them Matches() its residue,
 * so wildcards apply. Compatible with OpenEye's predicate interface.
 *
 * @code
 * ResidueSelector sel("ALA:123: :A,GLY:124: :A");
 * for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(sel); atom; ++atom) {
 *     // Process matching atoms
 * }
 * @endcode
 */
class ResidueSelector : public OESystem::OEUnaryPredicate<OEChem::OEAtomBase> {
public:
    /**
     * @brief Construct from a selector string.
     * @param selector_str Comma/semicolon/tab/newline-separated selector strings.
     */
    explicit ResidueSelector(const std::string& selector_str);

    /**
     * @brief Construct from a set of Selector objects.
     * @param selectors Set of selectors to match against.
     */
    explicit ResidueSelector(const std::set<Selector>& selectors);

    /// @brief Copy constructor.
    ResidueSelector(const ResidueSelector& other);

    /// @brief Destructor.
    ~ResidueSelector() override;

    /**
     * @brief Test if an atom belongs to one of the specified residues.
     * @param atom The atom to test.
     * @return true if the atom's residue matches any selector.
     */
    bool operator()(const OEChem::OEAtomBase& atom) const override;

    /**
     * @brief Create a copy for OpenEye compatibility.
     * @return New instance (caller takes ownership).
     */
    [[nodiscard]] OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>* CreateCopy() const override;

private:
    std::set<Selector> exact_;        ///< Selectors without a wildcard, names trimmed or " ".
    std::vector<Selector> wildcards_; ///< Selectors with a wildcard.
};

// ============================================================================
// Utility functions
// ============================================================================

/**
 * @brief Parse a selector string into a set of Selector objects.
 *
 * Splits on comma, semicolon, ampersand, tab, and newline delimiters. Whitespace
 * before a selector and carriage returns after it are dropped. Spaces after it
 * belong to its CHAIN field, so "ALA:1: : ,GLY:2: :A" keeps the blank chain. A
 * blank name cannot be written here: " :300::" is read as ":300::", whose name is
 * a wildcard. Build the set from Selector objects to select residues without a
 * name.
 *
 * @param selector_str String containing one or more selectors.
 * @return Set of parsed Selector objects.
 * @throws SelectionError if any selector has invalid format.
 */
std::set<Selector> parse_selector_set(const std::string& selector_str);

/**
 * @brief Extract unique Selector objects from a molecule.
 *
 * Iterates all atoms (or atoms matching an optional predicate) and
 * collects their unique residue selectors.
 *
 * @param mol The molecule to extract selectors from.
 * @return Set of unique Selector objects.
 */
std::set<Selector> mol_to_selector_set(const OEChem::OEMolBase& mol);

/**
 * @brief Extract unique Selector objects for atoms matching a parsed selection.
 *
 * Applies the selection to the molecule and collects unique residue
 * selectors in "NAME:NUMBER:ICODE:CHAIN" format.
 *
 * @param mol The molecule to evaluate.
 * @param selection Parsed PyMOL-style selection.
 * @return Set of unique Selector objects.
 */
std::set<Selector> selector_set(OEChem::OEMolBase& mol, const Selection& selection);

/**
 * @brief Extract unique Selector objects for atoms matching a selection string.
 *
 * Parses and applies the selection to the molecule, then collects unique
 * residue selectors.
 *
 * @param mol The molecule to evaluate.
 * @param selection_str PyMOL-style selection string.
 * @return Set of unique Selector objects.
 * @throws SelectionError if the selection string cannot be parsed.
 */
std::set<Selector> selector_set(OEChem::OEMolBase& mol, const std::string& selection_str);

/**
 * @brief Extract unique Selector objects for atoms matching an Select.
 *
 * Uses the molecule and parsed selection already bound to the selector.
 *
 * @param selector Molecule-bound selector to evaluate.
 * @return Set of unique Selector objects.
 */
std::set<Selector> selector_set(const Select& selector);

/**
 * @brief Extract unique selector strings for atoms matching a selection.
 *
 * Applies the selection to the molecule and collects unique selector
 * strings in "NAME:NUMBER:ICODE:CHAIN" format.
 *
 * @param mol The molecule to evaluate.
 * @param selection_str PyMOL-style selection string.
 * @return Set of unique selector strings.
 */
std::set<std::string> str_selector_set(OEChem::OEMolBase& mol, const std::string& selection_str);

/**
 * @brief Get the selector string for a single atom.
 *
 * @param atom The atom to extract selector from.
 * @return Selector string in "NAME:NUMBER:ICODE:CHAIN" format.
 */
std::string get_selector_string(const OEChem::OEAtomBase& atom);

} // namespace vallis::chem::select

#endif // VALLIS_SELECT_RESIDUE_SELECTOR_H
