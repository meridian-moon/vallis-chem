#include "vallis/chem/detail/sequence/residue_codes.h"

#include <oechem.h>

#include <cstddef>

namespace vallis::chem::detail::sequence {

const std::map<std::string, std::string>& modified_residue_parents() {
    static const std::map<std::string, std::string> PARENTS = {
        {"MSE", "MET"}, {"SEP", "SER"}, {"TPO", "THR"}, {"PTR", "TYR"}, {"CSO", "CYS"},
        {"CME", "CYS"}, {"CSD", "CYS"}, {"HYP", "PRO"}, {"MLY", "LYS"}, {"M3L", "LYS"},
        {"KCX", "LYS"}, {"LLP", "LYS"}, {"PCA", "GLU"}, {"SAC", "SER"}, {"NEP", "HIS"},
    };
    return PARENTS;
}

namespace {

/// The code OEChem gives a standard amino acid, or 'X' for anything else (OEChem returns
/// NUL for a residue that is not an amino acid, such as water).
char standard_code(const std::string& residue_name) {
    const char code = OEChem::OEGetAminoAcidCode(OEChem::OEGetResidueIndex(residue_name.c_str()));
    return (code >= 'A' && code <= 'Z') ? code : 'X';
}

char standard_nucleotide_code(const std::string& residue_name) {
    static const std::map<std::string, char> CODES = {
        {"DA", 'A'}, {"DC", 'C'}, {"DG", 'G'}, {"DT", 'T'},
        {"A", 'A'},  {"C", 'C'},  {"G", 'G'},  {"U", 'U'},
    };
    const auto found = CODES.find(residue_name);
    return found == CODES.end() ? 'X' : found->second;
}

std::string trimmed_name(const std::string& name) {
    const std::size_t first = name.find_first_not_of(' ');
    if (first == std::string::npos) {
        return "";
    }
    return name.substr(first, name.find_last_not_of(' ') - first + 1);
}

} // namespace

std::string standard_residue_name(const std::string& name) {
    static const std::map<std::string, std::string> VARIANTS = {
        {"HID", "HIS"}, {"HIE", "HIS"}, {"HIP", "HIS"}, {"HSD", "HIS"}, {"HSE", "HIS"},
        {"HSP", "HIS"}, {"CYX", "CYS"}, {"CYM", "CYS"}, {"ASH", "ASP"}, {"AS4", "ASP"},
        {"GLH", "GLU"}, {"GL4", "GLU"}, {"LYN", "LYS"}, {"TYM", "TYR"},
    };
    const std::string trimmed = trimmed_name(name);
    const auto found = VARIANTS.find(trimmed);
    return found == VARIANTS.end() ? trimmed : found->second;
}

char one_letter_code(const std::string& residue_name,
                     const std::map<std::string, std::string>& modres_parents) {
    const std::string name = trimmed_name(residue_name);
    if (const char code = standard_code(name); code != 'X') {
        return code;
    }
    // A parent is a standard residue; do not follow chains of parents. The file's own MODRES
    // record comes before the variant names, some of which are also component codes.
    if (const auto found = modres_parents.find(name); found != modres_parents.end()) {
        return standard_code(found->second);
    }
    if (const std::string standard = standard_residue_name(name); standard != name) {
        return standard_code(standard);
    }
    const auto found = modified_residue_parents().find(name);
    return found == modified_residue_parents().end() ? 'X' : standard_code(found->second);
}

std::optional<std::string> three_letter_code(char letter) {
    static const std::map<char, std::string> NAMES = {
        {'A', "ALA"}, {'C', "CYS"}, {'D', "ASP"}, {'E', "GLU"}, {'F', "PHE"},
        {'G', "GLY"}, {'H', "HIS"}, {'I', "ILE"}, {'K', "LYS"}, {'L', "LEU"},
        {'M', "MET"}, {'N', "ASN"}, {'P', "PRO"}, {'Q', "GLN"}, {'R', "ARG"},
        {'S', "SER"}, {'T', "THR"}, {'V', "VAL"}, {'W', "TRP"}, {'Y', "TYR"},
    };
    const char upper =
        (letter >= 'a' && letter <= 'z') ? static_cast<char>(letter - 'a' + 'A') : letter;
    const auto found = NAMES.find(upper);
    if (found == NAMES.end()) {
        return std::nullopt;
    }
    return found->second;
}

char nucleotide_code(const std::string& residue_name,
                     const std::map<std::string, std::string>& modres_parents) {
    if (const char code = standard_nucleotide_code(residue_name); code != 'X') {
        return code;
    }
    const auto found = modres_parents.find(residue_name);
    return found == modres_parents.end() ? 'X' : standard_nucleotide_code(found->second);
}

} // namespace vallis::chem::detail::sequence
