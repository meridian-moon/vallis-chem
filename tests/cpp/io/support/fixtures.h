#pragma once

/// \file fixtures.h
/// \brief Test support: fixture paths, gzip reading, the lossless PDB
/// comparator and the molecule comparisons shared by the mmCIF test suites.

#include <gtest/gtest.h>
#include <oechem.h>

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::io::test {

/// \brief The `loop_ _atom_site` table of a minimal three-atom block (two GLY
/// atoms of chain A, one water), shared by the mmCIF test suites; prepend a
/// `data_` line and any metadata categories.
extern const char* const MINIMAL_ATOMS;

/// \brief A disulfide between two CYS residues whose `_atom_site` label atom
/// ids (`SG1`) differ from their author atom ids (`SG`); the `_struct_conn`
/// partners name the label ids, as the dictionary defines them. Prepend a
/// `data_` line.
extern const char* const LABEL_ATOM_DISULFIDE;

/// \brief Path of a fixture under `<data>/mmcif/`.
std::string fixture_path(const std::string& name);

/// \brief Whole text of a file, decompressed when it is gzip data (detected
/// by its magic number, every member's CRC-32 and length verified).
std::string read_text_gz(const std::string& path);

/// \brief Number of (possibly overlapping) occurrences of \p needle in \p text.
std::size_t count_of(const std::string& text, const std::string& needle);

/// \brief Captures OEThrow output for the lifetime of the object.
class CapturedWarnings {
public:
    CapturedWarnings() { OESystem::OEThrow.SetOutputStream(text_); }
    ~CapturedWarnings() { OESystem::OEThrow.SetOutputStream(OEPlatform::oeerr); }
    CapturedWarnings(const CapturedWarnings&) = delete;
    CapturedWarnings& operator=(const CapturedWarnings&) = delete;
    std::string Str() { return text_.str(); }

private:
    OEPlatform::oeosstream text_;
};

/// \brief Normalized records of PDB text for logical comparison: the text
/// split into records, then vallis::chem::io::structure::logical_pdb_records.
std::vector<std::string> logical_records(const std::string& pdb_text);

/// \brief Compare two PDB texts record by record under logical_records.
::testing::AssertionResult pdb_logically_equal(const std::string& expected,
                                               const std::string& actual);

/// \brief A molecule of the test data with its header: "2rh1" from mmCIF through to_oemol, so with
/// PDB pairs and an MMCIF block, any other id from `<data>/<id>.pdb` through OEChem.
void load_molecule(const std::string& id, OEChem::OEMolBase& mol);

/// \brief The first molecule OEChem itself reads from `<data>/mmcif/<id>.cif.gz`: an MMCIF block
/// with the atom table of the file, and no PDB pairs.
void load_with_oechem(const std::string& id, OEChem::OEMolBase& mol);

/// \brief The text OEChem writes for a copy of \p mol, since OEWriteMolecule may change it.
std::string oechem_text(const OEChem::OEMolBase& mol, unsigned int format);

/// \brief The PDB data pairs of \p mol, COMPND split as in a file.
std::vector<std::pair<std::string, std::string>> pdb_pairs(const OEChem::OEMolBase& mol);

/// \brief The values of the PDB data pairs of \p mol tagged \p tag.
std::vector<std::string> pdb_pairs_tagged(const OEChem::OEMolBase& mol, const std::string& tag);

/// \brief Atoms of \p mol in iteration order.
std::vector<const OEChem::OEAtomBase*> atoms_of(const OEChem::OEMolBase& mol);

/// \brief Per-atom fields (element, name, coordinates, residue data,
/// secondary structure) of two equally long atom lists, position by position.
::testing::AssertionResult atoms_match(const std::vector<const OEChem::OEAtomBase*>& ours,
                                       const std::vector<const OEChem::OEAtomBase*>& theirs,
                                       const OEChem::OEMolBase& our_mol,
                                       const OEChem::OEMolBase& their_mol);

/// \brief Formal charges of two equally long atom lists, position by position.
::testing::AssertionResult charges_match(const std::vector<const OEChem::OEAtomBase*>& ours,
                                         const std::vector<const OEChem::OEAtomBase*>& theirs);

/// \brief Bond sets and orders, with atoms identified by list position.
::testing::AssertionResult bonds_match(const OEChem::OEMolBase& our_mol,
                                       const std::vector<const OEChem::OEAtomBase*>& ours,
                                       const OEChem::OEMolBase& their_mol,
                                       const std::vector<const OEChem::OEAtomBase*>& theirs);

} // namespace vallis::chem::io::test
