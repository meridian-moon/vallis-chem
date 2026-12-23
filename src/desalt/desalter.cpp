#include "vallis/chem/desalt/desalter.h"

#include "vallis/chem/desalt/error.h"

#include "bundled_patterns.h"

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <istream>
#include <set>
#include <sstream>
#include <system_error>
#include <utility>

namespace vallis::chem::desalt {
namespace {

// Trim leading/trailing ASCII whitespace.
std::string trim(const std::string& value) {
    const auto begin = value.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) {
        return "";
    }
    const auto end = value.find_last_not_of(" \t\r\n");
    return value.substr(begin, end - begin + 1);
}

bool is_comment_or_blank(const std::string& line) {
    const std::string trimmed = trim(line);
    return trimmed.empty() || trimmed.starts_with("//") || trimmed[0] == '#';
}

// Count heavy (non-hydrogen) atoms of a molecule.
unsigned int heavy_atom_count(const OEChem::OEMolBase& mol) {
    return OEChem::OECount(mol, OEChem::OEIsHeavy());
}

// Remove every molecule-level generic data entry, SD data included.
void delete_molecule_data(OEChem::OEMolBase& mol) {
    // Collected before deleting, so the iterator never walks data being removed.
    std::set<unsigned int> tags;
    for (OESystem::OEIter<OESystem::OEBaseData> data = mol.GetDataIter(); data; ++data) {
        tags.insert(data->GetTag());
    }
    for (const unsigned int tag : tags) {
        mol.DeleteData(tag);
    }
}

// Append the active conformer's generic data, SD data included, to `result`.
//
// A multi-conformer molecule keeps data on the molecule and on each conformer,
// and OEChem puts the SD data of a record it reads on the conformer. OEAddMols
// and OESubsetMol copy the molecule's data only. Other molecules have one level,
// which they have already copied.
void append_active_conformer_data(OEChem::OEGraphMol& result, const OEChem::OEMolBase& mol) {
    const auto* multi = dynamic_cast<const OEChem::OEMCMolBase*>(&mol);
    if (multi == nullptr) {
        return;
    }
    const OEChem::OEConfBase* active = multi->GetActive();
    if (active == nullptr) {
        return;
    }
    for (OESystem::OEIter<OESystem::OEBaseData> data = active->GetDataIter(); data; ++data) {
        result.AddBaseData(&*data);
    }
}

// Parse compiled patterns from any input stream. `source_label` names the
// origin (file path or embedded label) in error messages.
std::vector<SaltPattern> parse_salt_patterns(std::istream& input, const std::string& source_label) {
    std::vector<SaltPattern> patterns;
    std::string line;
    unsigned int line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        if (is_comment_or_blank(line)) {
            continue;
        }
        const std::string trimmed = trim(line);
        std::istringstream stream(trimmed);
        std::string smarts;
        stream >> smarts;
        std::string remainder;
        std::getline(stream, remainder);
        const std::string name = trim(remainder);

        SaltPattern pattern;
        pattern.name = name;
        if (!pattern.search.Init(smarts.c_str())) {
            std::string message = "invalid salt SMARTS in ";
            message += source_label;
            message += ':';
            message += std::to_string(line_number);
            message += ": ";
            message += trimmed;
            throw InvalidPatternError(message);
        }
        patterns.push_back(std::move(pattern));
    }
    return patterns;
}

// Parse compiled patterns from an in-memory SMARTS string.
std::vector<SaltPattern> parse_salt_patterns_string(const std::string& text,
                                                    const std::string& source_label) {
    std::istringstream input(text);
    return parse_salt_patterns(input, source_label);
}

// Refuse a path carrying an embedded NUL, before anything opens it.
//
// std::ifstream takes the path as a NUL-terminated name, so "a.smarts\0-x"
// would load a.smarts, a file the caller never named. The message gives only
// the part before the NUL, because what() would end at the NUL.
void reject_embedded_nul(const std::string& path) {
    const std::size_t nul = path.find('\0');
    if (nul == std::string::npos) {
        return;
    }
    throw PatternFileError("failed to open salt pattern file: '" + path.substr(0, nul) +
                           "...': the path contains an embedded NUL, so the name given here and "
                           "the name the operating system would open are not the same name");
}

} // namespace

std::vector<SaltPattern> load_salt_patterns(const std::string& path) {
    reject_embedded_nul(path);
    // std::ifstream opens a directory on some platforms and reads no lines from
    // it, which would load no patterns and strip nothing.
    std::error_code error;
    if (std::filesystem::is_directory(path, error)) {
        throw PatternFileError("failed to open salt pattern file: " + path + " is a directory");
    }
    std::ifstream input(path);
    if (!input) {
        throw PatternFileError("failed to open salt pattern file: " + path);
    }
    return parse_salt_patterns(input, path);
}

std::vector<SaltPattern> bundled_salt_patterns() {
    return parse_salt_patterns_string(std::string(detail::bundled_salts_text()), "<bundled salts>");
}

std::vector<SaltPattern> bundled_solvent_patterns() {
    return parse_salt_patterns_string(std::string(detail::bundled_solvents_text()),
                                      "<bundled solvents>");
}

Desalter::Desalter(std::vector<SaltPattern> patterns, bool aggressive)
    : patterns_(std::move(patterns)), aggressive_(aggressive) {}

Desalter Desalter::FromFiles(const std::string& salt_path, const std::string& solvent_path,
                             bool aggressive) {
    std::vector<SaltPattern> patterns = load_salt_patterns(salt_path);
    if (!solvent_path.empty()) {
        std::vector<SaltPattern> solvents = load_salt_patterns(solvent_path);
        for (SaltPattern& solvent : solvents) {
            patterns.push_back(std::move(solvent));
        }
    }
    return Desalter(std::move(patterns), aggressive);
}

Desalter Desalter::WithBundledPatterns(bool strip_solvents, bool aggressive) {
    std::vector<SaltPattern> patterns = bundled_salt_patterns();
    if (strip_solvents) {
        std::vector<SaltPattern> solvents = bundled_solvent_patterns();
        for (SaltPattern& solvent : solvents) {
            patterns.push_back(std::move(solvent));
        }
    }
    return Desalter(std::move(patterns), aggressive);
}

std::size_t Desalter::PatternCount() const { return patterns_.size(); }

bool Desalter::IsAggressive() const { return aggressive_; }

DesaltResult Desalter::Desalt(const OEChem::OEMolBase& mol) const {
    DesaltResult result;

    std::vector<unsigned int> parts(mol.GetMaxAtomIdx(), 0);
    const unsigned int part_count = OEChem::OEDetermineComponents(mol, parts.data());
    OEChem::OEPartPred part_pred(parts.data(), static_cast<unsigned int>(parts.size()));

    // Functional desalting requires something to strip alongside the compound
    // of interest. A single-component molecule IS the compound — even when it
    // happens to match a salt-former pattern (pyridine, tosylic acid, a fatty
    // acid) — so leave it untouched unless aggressive desalting is requested.
    if (part_count <= 1 && !aggressive_) {
        OEChem::OEAddMols(result.mol, mol);
        append_active_conformer_data(result.mol, mol);
        result.mol.SetTitle(mol.GetTitle());
        return result;
    }

    // Build the surviving molecule from the components that no pattern matches
    // as a whole fragment. An empty result molecule when everything matched.
    bool has_survivor = false;
    for (unsigned int part = 1; part <= part_count; ++part) {
        OEChem::OEGraphMol component;
        part_pred.SelectPart(part);
        if (!OEChem::OESubsetMol(component, mol, part_pred)) {
            continue;
        }

        const unsigned int component_heavies = heavy_atom_count(component);
        const std::string* matched_name = nullptr;
        for (const SaltPattern& pattern : patterns_) {
            // A match whose atom count covers all heavy atoms of the component
            // means the pattern matches the ENTIRE fragment.
            for (OESystem::OEIter<OEChem::OEMatchBase> match =
                     pattern.search.Match(component, true);
                 match; ++match) {
                unsigned int matched_heavies = 0;
                for (OESystem::OEIter<OEChem::OEMatchPair<OEChem::OEAtomBase>> pair =
                         match->GetAtoms();
                     pair; ++pair) {
                    if (pair->target != nullptr && pair->target->GetAtomicNum() > 1) {
                        ++matched_heavies;
                    }
                }
                if (matched_heavies == component_heavies && component_heavies > 0) {
                    matched_name = &pattern.name;
                    break;
                }
            }
            if (matched_name != nullptr) {
                break;
            }
        }

        if (matched_name != nullptr) {
            result.stripped_names.push_back(*matched_name);
        } else {
            // OESubsetMol gives every component a copy of the input's data and
            // OEAddMols appends it again, so only the first survivor keeps it.
            if (has_survivor) {
                delete_molecule_data(component);
            }
            OEChem::OEAddMols(result.mol, component);
            has_survivor = true;
        }
    }
    if (has_survivor) {
        append_active_conformer_data(result.mol, mol);
    }

    result.mol.SetTitle(mol.GetTitle());
    return result;
}

} // namespace vallis::chem::desalt
