/// \file codec.h
/// \brief Base64 and molecule codecs used by the JSON reader and writer.
#pragma once

#include "vallis/chem/annotation/mime.h"

#include <oechem.h>

#include <string>
#include <string_view>

namespace vallis::chem::annotation {

/// \brief Encode bytes as standard base64 with `=` padding.
std::string base64_encode(std::string_view bytes);

/// \brief Decode standard base64 with `=` padding.
/// \throws std::invalid_argument("invalid base64") on any other character, bad
///         padding or a length that is not a multiple of 4.
std::string base64_decode(std::string_view text);

/// \brief Encode a molecule as OEB bytes or as text in the given format.
/// \throws std::invalid_argument("molecule could not be written as <mime type>") when
///         the format rejects the molecule (for example a molecule without conformers).
std::string encode_molecule(const OEChem::OEMolBase& mol, MoleculeFormat format);

/// \brief Decode molecule data of a MIME type into `out`.
///
/// `out` is cleared first and holds no partial result when this throws.
/// \throws std::invalid_argument for an unknown MIME type or data that cannot be read.
void decode_molecule(std::string_view data, const std::string& mime_type, OEChem::OEMol& out);

/// \brief True when the format's bytes are binary and need base64 in JSON.
bool encoding_is_base64(MoleculeFormat format);

} // namespace vallis::chem::annotation
