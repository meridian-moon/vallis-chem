#include "codec.h"

#include <array>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string_view>

namespace vallis::chem::annotation {

namespace {

constexpr std::string_view BASE64_ALPHABET =
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
constexpr std::int8_t BASE64_INVALID = -1;

/// Maps every byte value to its 6-bit group, or BASE64_INVALID.
constexpr std::array<std::int8_t, 256> make_base64_table() {
    std::array<std::int8_t, 256> table{};
    for (auto& entry : table) entry = BASE64_INVALID;
    for (int i = 0; i < 64; ++i) {
        table[static_cast<unsigned char>(BASE64_ALPHABET[i])] = static_cast<std::int8_t>(i);
    }
    return table;
}

constexpr std::array<std::int8_t, 256> BASE64_TABLE = make_base64_table();

/// Stream format and flavors for a molecule format.
struct StreamSpec {
    unsigned int format;
    unsigned int input_flavor;
    unsigned int output_flavor;
};

StreamSpec stream_spec(MoleculeFormat format) {
    // The flavors are the library defaults for each format, set explicitly so a
    // changed process-wide default cannot alter what a document holds.
    unsigned int id = OEChem::OEFormat::OEB;
    switch (format) {
        case MoleculeFormat::OEB:
            id = OEChem::OEFormat::OEB;
            break;
        case MoleculeFormat::SMILES:
            id = OEChem::OEFormat::ISM;
            break;
        case MoleculeFormat::SDF:
            id = OEChem::OEFormat::SDF;
            break;
        case MoleculeFormat::MMCIF:
            id = OEChem::OEFormat::MMCIF;
            break;
        case MoleculeFormat::PDB:
            id = OEChem::OEFormat::PDB;
            break;
    }
    return {id, OEChem::OEGetDefaultIFlavor(id), OEChem::OEGetDefaultOFlavor(id)};
}

bool format_for_mime(const std::string& mime_type, MoleculeFormat& format) {
    for (MoleculeFormat candidate :
         {MoleculeFormat::OEB, MoleculeFormat::SMILES, MoleculeFormat::SDF, MoleculeFormat::MMCIF,
          MoleculeFormat::PDB}) {
        if (mime_type == mime_type_of(candidate)) {
            format = candidate;
            return true;
        }
    }
    return false;
}

} // namespace

const char* mime_type_of(MoleculeFormat format) {
    switch (format) {
        case MoleculeFormat::OEB:
            return MIME_OEB;
        case MoleculeFormat::SMILES:
            return MIME_SMILES;
        case MoleculeFormat::SDF:
            return MIME_SDF;
        case MoleculeFormat::MMCIF:
            return MIME_MMCIF;
        case MoleculeFormat::PDB:
            return MIME_PDB;
    }
    throw std::invalid_argument("unknown molecule format");
}

bool encoding_is_base64(MoleculeFormat format) { return format == MoleculeFormat::OEB; }

std::string base64_encode(std::string_view bytes) {
    std::string out;
    out.reserve((bytes.size() + 2) / 3 * 4);
    std::size_t i = 0;
    for (; i + 3 <= bytes.size(); i += 3) {
        const std::uint32_t n =
            (static_cast<std::uint32_t>(static_cast<unsigned char>(bytes[i])) << 16U) |
            (static_cast<std::uint32_t>(static_cast<unsigned char>(bytes[i + 1])) << 8U) |
            static_cast<unsigned char>(bytes[i + 2]);
        out.push_back(BASE64_ALPHABET[(n >> 18U) & 63U]);
        out.push_back(BASE64_ALPHABET[(n >> 12U) & 63U]);
        out.push_back(BASE64_ALPHABET[(n >> 6U) & 63U]);
        out.push_back(BASE64_ALPHABET[n & 63U]);
    }
    const std::size_t rest = bytes.size() - i;
    if (rest == 1) {
        const std::uint32_t n = static_cast<std::uint32_t>(static_cast<unsigned char>(bytes[i]))
                                << 16U;
        out.push_back(BASE64_ALPHABET[(n >> 18U) & 63U]);
        out.push_back(BASE64_ALPHABET[(n >> 12U) & 63U]);
        out += "==";
    } else if (rest == 2) {
        const std::uint32_t n =
            (static_cast<std::uint32_t>(static_cast<unsigned char>(bytes[i])) << 16U) |
            (static_cast<std::uint32_t>(static_cast<unsigned char>(bytes[i + 1])) << 8U);
        out.push_back(BASE64_ALPHABET[(n >> 18U) & 63U]);
        out.push_back(BASE64_ALPHABET[(n >> 12U) & 63U]);
        out.push_back(BASE64_ALPHABET[(n >> 6U) & 63U]);
        out.push_back('=');
    }
    return out;
}

std::string base64_decode(std::string_view text) {
    if (text.size() % 4 != 0) throw std::invalid_argument("invalid base64");
    std::string out;
    out.reserve(text.size() / 4 * 3);
    for (std::size_t i = 0; i < text.size(); i += 4) {
        const bool last = i + 4 == text.size();
        std::uint32_t n = 0;
        std::size_t padding = 0;
        for (std::size_t k = 0; k < 4; ++k) {
            const char c = text[i + k];
            if (c == '=') {
                // Padding is allowed only as the last one or two characters of
                // the whole text.
                if (!last || k < 2) throw std::invalid_argument("invalid base64");
                ++padding;
                n <<= 6U;
                continue;
            }
            if (padding > 0) throw std::invalid_argument("invalid base64");
            const std::int8_t group = BASE64_TABLE[static_cast<unsigned char>(c)];
            if (group == BASE64_INVALID) throw std::invalid_argument("invalid base64");
            n = (n << 6U) | static_cast<std::uint32_t>(group);
        }
        // Unused trailing bits must be zero, so every byte string has exactly
        // one encoding.
        if ((padding == 2 && (n & 0xFFFFU) != 0) || (padding == 1 && (n & 0xFFU) != 0)) {
            throw std::invalid_argument("invalid base64");
        }
        out.push_back(static_cast<char>((n >> 16U) & 0xFFU));
        if (padding < 2) out.push_back(static_cast<char>((n >> 8U) & 0xFFU));
        if (padding < 1) out.push_back(static_cast<char>(n & 0xFFU));
    }
    return out;
}

std::string encode_molecule(const OEChem::OEMolBase& mol, MoleculeFormat format) {
    const StreamSpec spec = stream_spec(format);
    OEChem::oemolostream out;
    out.SetFormat(spec.format);
    out.SetFlavor(spec.format, spec.output_flavor);
    if (!out.openstring()) throw std::runtime_error("could not open a molecule output string");
    // OEWriteMolecule takes a mutable molecule but does not modify it. The
    // multi-conformer overload keeps every conformer.
    auto& writable = const_cast<OEChem::OEMolBase&>(mol);
    unsigned int code = OEChem::OEWriteMolReturnCode::Success;
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&writable)) {
        code = OEChem::OEWriteMolecule(out, *mc);
    } else {
        code = OEChem::OEWriteMolecule(out, writable);
    }
    // A rejected molecule (for example NoConformer) leaves empty or partial
    // bytes that a caller would otherwise store as a valid value.
    if (code != OEChem::OEWriteMolReturnCode::Success) {
        throw std::invalid_argument(std::string("molecule could not be written as ") +
                                    mime_type_of(format));
    }
    return out.GetString();
}

void decode_molecule(std::string_view data, const std::string& mime_type, OEChem::OEMol& out) {
    // Cleared before any check so no failure leaves the caller's old molecule.
    out.Clear();
    MoleculeFormat format = MoleculeFormat::OEB;
    if (!format_for_mime(mime_type, format)) {
        throw std::invalid_argument("unknown molecule MIME type '" + mime_type + "'");
    }
    const std::string failure = "molecule data could not be read as " + mime_type;
    if (data.empty()) throw std::invalid_argument(failure);

    const StreamSpec spec = stream_spec(format);
    OEChem::oemolistream in;
    in.SetFormat(spec.format);
    in.SetFlavor(spec.format, spec.input_flavor);

    // Garbage input makes OEChem warn; the exception below is the report. The
    // override is thread-local and restored on scope exit.
    OESystem::OEScopedErrorLevelOverride quiet(OESystem::OEErrorLevel::Fatal);

    // Read into a scratch molecule so a failure never leaves a partial result.
    OEChem::OEMol scratch;
    bool read = false;
    try {
        read = in.openstring(reinterpret_cast<const unsigned char*>(data.data()),
                             static_cast<oesize_t>(data.size())) &&
               OEChem::OEReadMolecule(in, scratch) && scratch.NumAtoms() > 0;
    } catch (const std::exception&) {
        read = false;
    }
    if (!read) throw std::invalid_argument(failure);
    out = scratch;
}

} // namespace vallis::chem::annotation
