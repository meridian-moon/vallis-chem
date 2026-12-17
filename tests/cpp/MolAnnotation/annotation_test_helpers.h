/// \file annotation_test_helpers.h
/// \brief Helpers shared by the MolAnnotation tests.
#pragma once

#include <oechem.h>

#include <stdexcept>
#include <string>

namespace Vallis::MolAnnotation::test {

/// Read a file from tests/data; OEChem picks the format from the extension.
inline void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_MOLANNOTATION_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

} // namespace Vallis::MolAnnotation::test
