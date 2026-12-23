/// \file residue_codes.h
/// \brief One-letter codes of residue names, for building construct sequences.
#pragma once

#include <map>
#include <string>

namespace vallis::chem::detail::sequence {

/// \brief Parent standard residues of common modified residues.
///
/// OEBio's residue data has no parent lookup, so this fixed table backs MODRES records.
extern const std::map<std::string, std::string> MODIFIED_RESIDUE_PARENTS;

/// \brief The one-letter code of a residue name.
///
/// A standard residue gives its own code. Otherwise the parent is looked up in
/// `modres_parents` (from the structure's MODRES records), then in
/// MODIFIED_RESIDUE_PARENTS. A residue with no known parent gives `'X'`.
char one_letter_code(const std::string& residue_name,
                     const std::map<std::string, std::string>& modres_parents);

/// \brief The one-letter code of a nucleotide residue name.
///
/// DNA `DA`, `DC`, `DG`, `DT` give `A`, `C`, `G`, `T` and RNA `A`, `C`, `G`, `U` give
/// themselves. Otherwise the parent from `modres_parents` gives the code. Anything else gives
/// `'X'`.
char nucleotide_code(const std::string& residue_name,
                     const std::map<std::string, std::string>& modres_parents);

} // namespace vallis::chem::detail::sequence
