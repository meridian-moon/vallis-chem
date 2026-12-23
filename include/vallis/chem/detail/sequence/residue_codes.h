/// \file residue_codes.h
/// \brief Residue names and their one-letter codes.
#pragma once

#include <map>
#include <optional>
#include <string>

namespace vallis::chem::detail::sequence {

/// \brief Parent standard residues of common modified residues.
///
/// OEBio's residue data has no parent lookup, so this fixed table backs MODRES records.
///
/// \returns The table, from modified residue name to parent name.
const std::map<std::string, std::string>& modified_residue_parents();

/// \brief The standard name of a force-field or protonation variant of a residue.
///
/// HID, HIE, HIP, HSD, HSE and HSP give HIS; CYX and CYM give CYS; ASH and AS4 give ASP; GLH
/// and GL4 give GLU; LYN gives LYS; TYM gives TYR. Names are compared exactly, so `hid` is not
/// a variant. The mapping goes by name alone: a chemical component that happens to share one of
/// these names is read as the variant.
///
/// \param name A residue name; leading and trailing spaces are ignored.
/// \returns The standard name, or any other name unchanged apart from the trimming.
std::string standard_residue_name(const std::string& name);

/// \brief The one-letter code of a residue name.
///
/// The name is first passed through standard_residue_name. A standard residue then gives its
/// own code. Otherwise the parent is looked up in `modres_parents` (from the structure's
/// MODRES records), then in modified_residue_parents(). A residue with no known parent gives
/// `'X'`.
char one_letter_code(const std::string& residue_name,
                     const std::map<std::string, std::string>& modres_parents);

/// \brief The three-letter name of a standard amino acid.
///
/// \param letter One of the 20 standard one-letter codes, upper or lower case.
/// \returns The upper-case name, or no value for any other character.
std::optional<std::string> three_letter_code(char letter);

/// \brief The one-letter code of a nucleotide residue name.
///
/// DNA `DA`, `DC`, `DG`, `DT` give `A`, `C`, `G`, `T` and RNA `A`, `C`, `G`, `U` give
/// themselves. Otherwise the parent from `modres_parents` gives the code. Anything else gives
/// `'X'`.
char nucleotide_code(const std::string& residue_name,
                     const std::map<std::string, std::string>& modres_parents);

} // namespace vallis::chem::detail::sequence
