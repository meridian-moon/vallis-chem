#ifndef VALLIS_MMPA_MOLECULE_RECORD_H
#define VALLIS_MMPA_MOLECULE_RECORD_H

#include <memory>
#include <string>
#include <vector>

#include <oechem.h>

#include "vallis/chem/desalt/desalter.h"

namespace vallis::chem::mmpa {

class MoleculeRecord {
public:
    MoleculeRecord() = default;

    static MoleculeRecord FromSmiles(unsigned int internal_id, const std::string& smiles,
                                     const std::string& external_id = "",
                                     const desalt::Desalter* desalter = nullptr);

    static MoleculeRecord FromMol(unsigned int internal_id, const OEChem::OEMolBase& mol,
                                  const std::string& external_id = "",
                                  const desalt::Desalter* desalter = nullptr);

    unsigned int GetInternalId() const;
    const std::string& GetExternalId() const;
    bool HasExternalId() const;
    const std::string& GetCanonicalSmiles() const;
    const std::string& GetTitle() const;
    unsigned int GetHeavyAtomCount() const;
    unsigned int GetHeavyBondCount() const;
    const OEChem::OEGraphMol& GetMol() const;
    const std::vector<std::string>& GetStrippedNames() const;

private:
    unsigned int internal_id_ = 0;
    std::string external_id_;
    std::string canonical_smiles_;
    std::string title_;
    unsigned int heavy_atom_count_ = 0;
    unsigned int heavy_bond_count_ = 0;
    std::shared_ptr<OEChem::OEGraphMol> mol_;
    std::vector<std::string> stripped_names_;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_MOLECULE_RECORD_H
