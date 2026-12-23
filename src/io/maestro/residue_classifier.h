#pragma once

/// \file residue_classifier.h
/// \brief PDB solvent and cofactor residue codes for design-unit splitting (not installed).

#include <string>
#include <unordered_set>

namespace vallis::chem::io::maestro::detail {

/// Returns the set of PDB solvent residue codes.
///
/// Excludes metal cations and simple anions (these stay in the protein component).
/// Includes: water, organic solvents, cryoprotectants, buffers, detergents.
///
/// :returns: Const reference to the solvent code set.
const std::unordered_set<std::string>& solvent_codes();

/// Returns the set of PDB cofactor residue codes.
///
/// Includes: nucleotide cofactors, coenzymes, hemes, iron-sulfur clusters,
/// sugar cofactors, lipid cofactors, and other common cofactors.
///
/// :returns: Const reference to the cofactor code set.
const std::unordered_set<std::string>& cofactor_codes();

/// Returns true if the residue name (after whitespace stripping) is a known solvent.
///
/// :param resname: PDB residue name (leading/trailing whitespace is stripped).
/// :returns: True if the residue is a known solvent.
bool is_solvent_residue(const std::string& resname);

/// Returns true if the residue name (after whitespace stripping) is a known cofactor.
///
/// :param resname: PDB residue name (leading/trailing whitespace is stripped).
/// :returns: True if the residue is a known cofactor.
bool is_cofactor_residue(const std::string& resname);

} // namespace vallis::chem::io::maestro::detail
