#include "ligand/small_molecules.h"

#include <oebio.h>
#include <oechem.h>

#include <string>

namespace vallis::chem::health::ligand {

namespace {

/// Built once: FoundInDB is const, so the shared object is safe to use after
/// C++11's thread-safe initialization of the static.
const OEBio::OEResidueCategoryData& residue_categories() {
    static const OEBio::OEResidueCategoryData CATEGORIES;
    return CATEGORIES;
}

bool is_polymer_residue_name(const std::string& name) {
    const OEBio::OEResidueCategoryData& categories = residue_categories();
    return categories.FoundInDB(OEBio::OEResidueDatabaseCategory::AminoAcid, name) ||
           categories.FoundInDB(OEBio::OEResidueDatabaseCategory::NucleicAcid, name);
}

} // namespace

bool is_small_molecule(const ResidueInfo& residue) {
    if (residue.is_standard_amino_acid || is_polymer_residue_name(residue.name)) {
        return false;
    }
    int heavy_non_metal = 0;
    for (const OEChem::OEAtomBase* atom : residue.atoms) {
        if (atom->GetAtomicNum() > OEChem::OEElemNo::H && !atom->IsMetal() &&
            ++heavy_non_metal == 2) {
            return true;
        }
    }
    return false;
}

std::vector<std::size_t> small_molecule_residues(const StructureContext& context) {
    std::vector<std::size_t> indices;
    const std::vector<ResidueInfo>& residues = context.GetResidues();
    for (std::size_t i = 0; i < residues.size(); ++i) {
        if (is_small_molecule(residues[i])) {
            indices.push_back(i);
        }
    }
    return indices;
}

} // namespace vallis::chem::health::ligand
