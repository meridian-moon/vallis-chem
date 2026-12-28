#include "vallis/chem/fingerprint/openeye_generator.h"

#include "vallis/chem/fingerprint/openeye.h"

#include <oegraphsim.h>

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint {
namespace {

constexpr std::uint32_t BITS_PER_WORD = 64u;

/// The type's name, as the messages and the Python layer spell it.
const char* type_name(OpenEyeType type) {
    switch (type) {
        case OpenEyeType::CIRCULAR:
            return "circular";
        case OpenEyeType::TREE:
            return "tree";
        case OpenEyeType::PATH:
            return "path";
        case OpenEyeType::MACCS:
            return "maccs";
    }
    throw std::invalid_argument("Unknown OpenEye fingerprint type.");
}

unsigned int openeye_type_code(OpenEyeType type) {
    switch (type) {
        case OpenEyeType::CIRCULAR:
            return OEGraphSim::OEFPType::Circular;
        case OpenEyeType::TREE:
            return OEGraphSim::OEFPType::Tree;
        case OpenEyeType::PATH:
            return OEGraphSim::OEFPType::Path;
        case OpenEyeType::MACCS:
            return OEGraphSim::OEFPType::MACCS166;
    }
    throw std::invalid_argument("Unknown OpenEye fingerprint type.");
}

void require_positive_or_default(const std::string& type, const char* option, int value) {
    if (value == 0 || value < -1) {
        throw std::invalid_argument("OpenEye '" + type + "' fingerprint " + option +
                                    " must be positive, or -1 for OpenEye's default; got " +
                                    std::to_string(value));
    }
}

void require_non_negative_or_default(const std::string& type, const char* option, int value) {
    if (value < -1) {
        throw std::invalid_argument("OpenEye '" + type + "' fingerprint " + option +
                                    " must be non-negative, or -1 for OpenEye's default; got " +
                                    std::to_string(value));
    }
}

unsigned int parse_atom_type(const std::string& expression) {
    const unsigned int mask = OEGraphSim::OEGetFPAtomType(expression);
    if (mask == 0u) {
        throw std::invalid_argument("atom_type '" + expression +
                                    "' is not an OpenEye atom type expression. Join OpenEye's "
                                    "atom type names with '|', for example 'AtmNum|Arom|Chiral', "
                                    "or use a preset such as 'DefaultCircularAtom'");
    }
    return mask;
}

unsigned int parse_bond_type(const std::string& expression) {
    const unsigned int mask = OEGraphSim::OEGetFPBondType(expression);
    if (mask == 0u) {
        throw std::invalid_argument("bond_type '" + expression +
                                    "' is not an OpenEye bond type expression. Join OpenEye's "
                                    "bond type names with '|', for example 'Order|Chiral', or use "
                                    "a preset such as 'DefaultPathBond'");
    }
    return mask;
}

void require_unset(const char* option, bool is_unset) {
    if (!is_unset) {
        const std::string name = option;
        throw std::invalid_argument(name +
                                    " does not apply to type='maccs': maccs is a fixed 166-key "
                                    "fingerprint and takes no parameters. Drop " +
                                    name + ", or select another type.");
    }
}

/// Return \p options with OpenEye's defaults filled in and its own spelling of the masks.
OpenEyeOptions resolve_options(const OpenEyeOptions& options) {
    if (options.type == OpenEyeType::MACCS) {
        require_unset("num_bits", options.num_bits == -1);
        require_unset("min_distance", options.min_distance == -1);
        require_unset("max_distance", options.max_distance == -1);
        require_unset("atom_type", options.atom_type.empty());
        require_unset("bond_type", options.bond_type.empty());
        return options;
    }

    const std::string type = type_name(options.type);
    require_positive_or_default(type, "num_bits", options.num_bits);
    require_non_negative_or_default(type, "min_distance", options.min_distance);
    require_non_negative_or_default(type, "max_distance", options.max_distance);

    // Read from the installed toolkit, so the defaults follow its version.
    const OEGraphSim::OEFPTypeParams defaults(
        OEGraphSim::OEGetFPType(openeye_type_code(options.type)));
    OpenEyeOptions resolved = options;
    if (resolved.num_bits == -1) {
        resolved.num_bits = static_cast<int>(defaults.GetNumBits());
    }
    if (resolved.min_distance == -1) {
        resolved.min_distance = static_cast<int>(defaults.GetMinDistance());
    }
    if (resolved.max_distance == -1) {
        resolved.max_distance = static_cast<int>(defaults.GetMaxDistance());
    }
    // Checked on resolved values: OEGraphSim would otherwise quietly raise the minimum to
    // the maximum.
    if (resolved.min_distance > resolved.max_distance) {
        throw std::invalid_argument("OpenEye '" + type + "' fingerprint min_distance (" +
                                    std::to_string(resolved.min_distance) +
                                    ") is greater than max_distance (" +
                                    std::to_string(resolved.max_distance) + ")");
    }

    const unsigned int atom_mask =
        options.atom_type.empty() ? defaults.GetAtomTypes() : parse_atom_type(options.atom_type);
    const unsigned int bond_mask =
        options.bond_type.empty() ? defaults.GetBondTypes() : parse_bond_type(options.bond_type);
    resolved.atom_type = OEGraphSim::OEGetFPAtomType(atom_mask);
    resolved.bond_type = OEGraphSim::OEGetFPBondType(bond_mask);
    return resolved;
}

/// Make the fingerprint of \p mol from resolved options. \returns What OEGraphSim returns,
/// which is false for an empty molecule.
bool make_fingerprint(OEGraphSim::OEFingerPrint& fp, const OEChem::OEMolBase& mol,
                      const OpenEyeOptions& options, unsigned int atom_mask,
                      unsigned int bond_mask) {
    const auto num_bits = static_cast<unsigned int>(options.num_bits);
    const auto min_distance = static_cast<unsigned int>(options.min_distance);
    const auto max_distance = static_cast<unsigned int>(options.max_distance);
    switch (options.type) {
        case OpenEyeType::CIRCULAR:
            return OEGraphSim::OEMakeCircularFP(fp, mol, num_bits, min_distance, max_distance,
                                                atom_mask, bond_mask);
        case OpenEyeType::TREE:
            return OEGraphSim::OEMakeTreeFP(fp, mol, num_bits, min_distance, max_distance,
                                            atom_mask, bond_mask);
        case OpenEyeType::PATH:
            return OEGraphSim::OEMakePathFP(fp, mol, num_bits, min_distance, max_distance,
                                            atom_mask, bond_mask);
        case OpenEyeType::MACCS:
            return OEGraphSim::OEMakeMACCS166FP(fp, mol);
    }
    return false;
}

void require_honoured(const std::string& type, const char* option, const std::string& requested,
                      const std::string& used) {
    if (requested != used) {
        throw std::invalid_argument("OEGraphSim built the '" + type + "' fingerprint with " +
                                    option + "=" + used + " instead of the requested " + requested +
                                    ". OEGraphSim replaces a value outside the range it supports "
                                    "for this type; choose one it accepts");
    }
}

/// Refuse \p options when \p fp was made with other values.
///
/// Reading back what OEGraphSim used catches every value it replaces without copying its
/// limits for each type here.
void require_options_used(const OEGraphSim::OEFingerPrint& fp, const OpenEyeOptions& options) {
    const std::string type = type_name(options.type);
    const OEGraphSim::OEFPTypeParams used(fp.GetFPTypeBase());
    require_honoured(type, "num_bits", std::to_string(options.num_bits),
                     std::to_string(used.GetNumBits()));
    require_honoured(type, "min_distance", std::to_string(options.min_distance),
                     std::to_string(used.GetMinDistance()));
    require_honoured(type, "max_distance", std::to_string(options.max_distance),
                     std::to_string(used.GetMaxDistance()));
    require_honoured(type, "atom_type", options.atom_type,
                     OEGraphSim::OEGetFPAtomType(used.GetAtomTypes()));
    require_honoured(type, "bond_type", options.bond_type,
                     OEGraphSim::OEGetFPBondType(used.GetBondTypes()));
}

[[noreturn]] void throw_no_count_form(const fingerprint::Spec& spec) {
    throw std::logic_error(spec.source_type + " has no count form");
}

} // namespace

OpenEyeGenerator::OpenEyeGenerator(const OpenEyeOptions& options)
    : options_(resolve_options(options)) {
    const bool has_parameters = options_.type != OpenEyeType::MACCS;
    if (has_parameters) {
        atom_mask_ = OEGraphSim::OEGetFPAtomType(options_.atom_type);
        bond_mask_ = OEGraphSim::OEGetFPBondType(options_.bond_type);
    }

    // The type and the values OEGraphSim uses do not depend on the molecule, so one
    // fingerprint of methane shows what every later one will carry.
    OEChem::OEGraphMol methane;
    OEChem::OESmilesToMol(methane, "C");
    OEGraphSim::OEFingerPrint fp;
    if (!make_fingerprint(fp, methane, options_, atom_mask_, bond_mask_)) {
        throw std::runtime_error(std::string("OEGraphSim returned no '") +
                                 type_name(options_.type) +
                                 "' fingerprint of methane; check the OEGraphSim license");
    }
    if (has_parameters) {
        require_options_used(fp, options_);
    }
    binary_spec_ = from_openeye(fp).Spec();
}

fingerprint::Fingerprint OpenEyeGenerator::Fingerprint(const OEChem::OEMolBase& mol) const {
    OEGraphSim::OEFingerPrint fp;
    if (!make_fingerprint(fp, mol, options_, atom_mask_, bond_mask_)) {
        throw std::invalid_argument(std::string("OEGraphSim returned no '") +
                                    type_name(options_.type) +
                                    "' fingerprint, which it does for an empty molecule");
    }
    return from_openeye(fp);
}

SparseFingerprint OpenEyeGenerator::Sparse(const OEChem::OEMolBase& mol) const {
    const auto dense = Fingerprint(mol);
    std::vector<std::uint32_t> indices;
    indices.reserve(static_cast<std::size_t>(dense.CountOnBits()));
    std::uint32_t first_bit = 0;
    for (const std::uint64_t word : dense.Words()) {
        for (std::uint32_t bit = 0; bit < BITS_PER_WORD; ++bit) {
            if (((word >> bit) & 1u) != 0u) {
                indices.push_back(first_bit + bit);
            }
        }
        first_bit += BITS_PER_WORD;
    }
    return {SparseSpec(), std::move(indices)};
}

CountFingerprint OpenEyeGenerator::Count(const OEChem::OEMolBase& /*mol*/) const {
    throw_no_count_form(binary_spec_);
}

fingerprint::Spec OpenEyeGenerator::BinarySpec() const { return binary_spec_; }

fingerprint::Spec OpenEyeGenerator::SparseSpec() const {
    fingerprint::Spec spec = binary_spec_;
    spec.parameters += ";output=sparse_binary";
    return spec;
}

fingerprint::Spec OpenEyeGenerator::CountSpec() const { throw_no_count_form(binary_spec_); }

bool OpenEyeGenerator::RunsOpenEyeCode() const { return true; }

const OpenEyeOptions& OpenEyeGenerator::Options() const { return options_; }

} // namespace vallis::chem::fingerprint
