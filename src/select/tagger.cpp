/**
 * @file tagger.cpp
 * @brief Molecular component tagging implementation.
 *
 * Classifies atoms into molecular components based on residue names.
 * Uses OEChem generic data tags for efficient storage and retrieval.
 */

#include "vallis/chem/select/tagger.h"

#include <oechem.h>

#include <mutex>
#include <set>
#include <string>

namespace vallis::chem::select {

namespace {
// Both OEGetTag calls run inside one std::call_once, so the tag IDs are written
// exactly once and vallis-chem does not rely on OpenEye's tag registry being
// thread-safe when concurrent selections on distinct molecules first tag.
std::once_flag tag_init_flag;
unsigned int component_tag = 0;
unsigned int tagged_tag = 0;

void init_tags() {
    std::call_once(tag_init_flag, [] {
        component_tag = OESystem::OEGetTag("vallis_select_Component");
        tagged_tag = OESystem::OEGetTag("vallis_select_Tagged");
    });
}

unsigned int get_component_tag() {
    init_tags();
    return component_tag;
}

unsigned int get_tagged_tag() {
    init_tags();
    return tagged_tag;
}

// Standard residue name sets for classification. These are built once at load time;
// an allocation failure that early is unrecoverable, so the throw cannot be handled anyway.
// NOLINTBEGIN(bugprone-throwing-static-initialization)
const std::set<std::string> WATER_RESNAMES = {"HOH", "WAT", "H2O", "DOD", "TIP", "TIP3", "SPC"};

const std::set<std::string> AMINO_ACIDS = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY",
                                           "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER",
                                           "THR", "TRP", "TYR", "VAL",
                                           // Common protonation states and modifications
                                           "HID", "HIE", "HIP", "CYX", "ASH", "GLH",
                                           // CHARMM histidine naming
                                           "HSD", "HSE", "HSP",
                                           // Additional protonation states
                                           "CYM", "LYN",
                                           // Non-standard amino acids
                                           "MSE", "SEC", "PYL",
                                           // Ambiguous codes
                                           "ASX", "GLX",
                                           // Terminal capping groups
                                           "ACE", "NME"};

const std::set<std::string> NUCLEOTIDES = {"A",   "G",  "C",  "U",   "T",   "DA",  "DG",
                                           "DC",  "DT", "DU", "ADE", "GUA", "CYT", "URA",
                                           "THY", "RA", "RG", "RC",  "RU"};

const std::set<std::string> COFACTORS = {
    "NAD", "NAP", "NAI", "NDP",            // NAD variants
    "FAD", "FMN", "FNR",                   // Flavin cofactors
    "HEM", "HEC", "HEA",                   // Heme variants
    "ATP", "ADP", "AMP",                   // Adenine nucleotides
    "GTP", "GDP", "GMP",                   // Guanine nucleotides
    "COA", "ACO",                          // Coenzyme A
    "PLP",                                 // Pyridoxal phosphate
    "BTN",                                 // Biotin
    "B12", "CBY",                          // Vitamin B12
    "SF4", "FES", "F3S",                   // Iron-sulfur clusters
    "MG",  "CA",  "ZN",  "FE",  "MN", "CU" // Common metal cofactors
};

const std::set<std::string> SOLVENTS = {"DMS", "DMF", "ACN", "MOH", "EOH",
                                        "IPA", "GOL", "PEG", "EDO"};
// NOLINTEND(bugprone-throwing-static-initialization)

/**
 * @brief Remove leading and trailing whitespace from a string.
 */
std::string trim_whitespace(const std::string& str) {
    std::string result = str;
    while (!result.empty() && std::isspace(static_cast<unsigned char>(result.back()))) {
        result.pop_back();
    }
    size_t start = 0;
    while (start < result.size() && std::isspace(static_cast<unsigned char>(result[start]))) {
        ++start;
    }
    return result.substr(start);
}

/**
 * @brief Classify a residue by its name.
 *
 * @param resname The residue name to classify.
 * @return Component flag indicating the residue type.
 */
ComponentFlag classify_residue(const std::string& resname) {
    const std::string name = trim_whitespace(resname);

    if (WATER_RESNAMES.count(name)) return ComponentFlag::WATER;
    if (AMINO_ACIDS.count(name)) return ComponentFlag::PROTEIN;
    if (NUCLEOTIDES.count(name)) return ComponentFlag::NUCLEIC;
    if (COFACTORS.count(name)) return ComponentFlag::COFACTOR;
    if (SOLVENTS.count(name)) return ComponentFlag::SOLVENT;

    // Unknown residues default to ligand
    return ComponentFlag::LIGAND;
}
} // namespace

void Tagger::TagMolecule(OEChem::OEMolBase& mol) {
    if (IsTagged(mol)) {
        return; // Idempotent - skip if already tagged
    }

    // Iterate all atoms and assign component flags based on residue name
    for (OESystem::OEIter atom = mol.GetAtoms(); atom; ++atom) {
        const OEChem::OEResidue& res = OEChem::OEAtomGetResidue(&*atom);
        const std::string resname = res.GetName();

        ComponentFlag flag = classify_residue(resname);
        atom->SetData<unsigned int>(get_component_tag(), static_cast<uint32_t>(flag));
    }

    // Mark molecule as tagged to prevent redundant processing
    mol.SetData<unsigned int>(get_tagged_tag(), 1);
}

bool Tagger::HasComponent(const OEChem::OEAtomBase& atom, ComponentFlag flag) {
    const uint32_t flags = GetFlags(atom);
    return (flags & static_cast<uint32_t>(flag)) != 0;
}

uint32_t Tagger::GetFlags(const OEChem::OEAtomBase& atom) {
    if (!atom.HasData(get_component_tag())) {
        return 0;
    }
    return atom.GetData<unsigned int>(get_component_tag());
}

bool Tagger::IsTagged(const OEChem::OEMolBase& mol) { return mol.HasData(get_tagged_tag()); }

} // namespace vallis::chem::select
