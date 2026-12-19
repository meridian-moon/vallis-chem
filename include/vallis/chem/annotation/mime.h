/// \file mime.h
/// \brief Molecule formats and their MIME types.
#pragma once

namespace vallis::chem::annotation {

/// \brief The formats a molecule value can be stored in.
enum class MoleculeFormat { OEB, SMILES, SDF, MMCIF, PDB };

constexpr const char* MIME_OEB = "chemical/x-openeye-oeb";
constexpr const char* MIME_SMILES = "chemical/x-daylight-smiles";
constexpr const char* MIME_SDF = "chemical/x-mdl-sdfile";
constexpr const char* MIME_MMCIF = "chemical/x-mmcif";
constexpr const char* MIME_PDB = "chemical/x-pdb";

/// \brief The MIME type of a molecule format.
const char* mime_type_of(MoleculeFormat format);

} // namespace vallis::chem::annotation
