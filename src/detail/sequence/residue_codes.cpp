#include "vallis/chem/detail/sequence/residue_codes.h"

#include <oechem.h>

namespace vallis::chem::detail::sequence {

// The table is small and fixed; an allocation failure here would end the process either way.
// NOLINTNEXTLINE(bugprone-throwing-static-initialization)
const std::map<std::string, std::string> MODIFIED_RESIDUE_PARENTS = {
    {"MSE", "MET"}, {"SEP", "SER"}, {"TPO", "THR"}, {"PTR", "TYR"}, {"CSO", "CYS"},
    {"CME", "CYS"}, {"CSD", "CYS"}, {"HYP", "PRO"}, {"MLY", "LYS"}, {"M3L", "LYS"},
    {"KCX", "LYS"}, {"LLP", "LYS"}, {"PCA", "GLU"}, {"SAC", "SER"}, {"NEP", "HIS"},
};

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

} // namespace

char one_letter_code(const std::string& residue_name,
                     const std::map<std::string, std::string>& modres_parents) {
    if (const char code = standard_code(residue_name); code != 'X') {
        return code;
    }
    for (const auto* parents : {&modres_parents, &MODIFIED_RESIDUE_PARENTS}) {
        const auto found = parents->find(residue_name);
        if (found != parents->end()) {
            // A parent is a standard residue; do not follow chains of parents.
            return standard_code(found->second);
        }
    }
    return 'X';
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
