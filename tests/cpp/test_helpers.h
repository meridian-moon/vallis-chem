#ifndef VALLIS_MOLHEALTH_TESTS_TEST_HELPERS_H
#define VALLIS_MOLHEALTH_TESTS_TEST_HELPERS_H

#include "vallis/chem/MolHealth/result.h"

#include <oechem.h>

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Vallis::MolHealth::test {

/// Read tests/data/1crn.pdb (crambin) with OpenEye's default PDB reader.
inline void read_crambin(OEChem::OEMolBase& mol) {
    const std::string path = std::string(VALLIS_MOLHEALTH_TEST_DATA_DIR) + "/1crn.pdb";
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

/// Read a file from tests/data; OEChem picks the format from the extension.
inline void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_MOLHEALTH_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

/// Build a molecule from SMILES and put all its atoms in one residue, chain A, number 1.
inline void make_residue(OEChem::OEGraphMol& mol, const std::string& smiles,
                         const std::string& name) {
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("cannot parse " + smiles);
    }
    OEChem::OEResidue residue;
    residue.SetName(name.c_str());
    residue.SetChainID('A');
    residue.SetResidueNumber(1);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEAtomSetResidue(atom, residue);
    }
}

inline std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

/// Find an atom by residue number and trimmed atom name, or return nullptr.
inline OEChem::OEAtomBase* find_atom(const OEChem::OEMolBase& mol, int residue_number,
                                     const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() == residue_number &&
            trimmed(atom->GetName()) == name) {
            return atom;
        }
    }
    return nullptr;
}

/// Add an atom with PDB-style residue information and coordinates.
inline OEChem::OEAtomBase* add_atom(OEChem::OEMolBase& mol, unsigned int element,
                                    const std::string& name, const std::string& residue_name,
                                    int residue_number, double x, double y, double z) {
    OEChem::OEAtomBase* atom = mol.NewAtom(element);
    atom->SetName(name.c_str());
    OEChem::OEResidue residue;
    residue.SetName(residue_name.c_str());
    residue.SetChainID('A');
    residue.SetResidueNumber(residue_number);
    OEChem::OEAtomSetResidue(atom, residue);
    const std::array<double, 3> xyz{x, y, z};
    mol.SetCoords(atom, xyz.data());
    mol.SetDimension(3);
    return atom;
}

inline std::array<double, 3> coords(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* atom) {
    std::array<double, 3> xyz{0.0, 0.0, 0.0};
    mol.GetCoords(atom, xyz.data());
    return xyz;
}

inline void set_coords(OEChem::OEMolBase& mol, OEChem::OEAtomBase* atom,
                       const std::array<double, 3>& xyz) {
    mol.SetCoords(atom, xyz.data());
}

/// Set an atom's x coordinate to NaN, keeping y and z.
inline void set_x_nan(OEChem::OEMolBase& mol, OEChem::OEAtomBase* atom) {
    std::array<double, 3> xyz = coords(mol, atom);
    xyz[0] = std::nan("");
    set_coords(mol, atom, xyz);
}

/// Set every atom's x coordinate to NaN, so that no measurement is defined.
inline void set_all_x_nan(OEChem::OEMolBase& mol) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        set_x_nan(mol, atom);
    }
}

/// Delete an atom found by residue number and trimmed name; throws if there is none.
inline void delete_atom(OEChem::OEMolBase& mol, int residue_number, const std::string& name) {
    OEChem::OEAtomBase* atom = find_atom(mol, residue_number, name);
    if (atom == nullptr) {
        throw std::runtime_error("no atom " + name + " in residue " +
                                 std::to_string(residue_number));
    }
    mol.DeleteAtom(atom);
}

/// Give every atom of one residue a new residue name, e.g. MSE to make it non-standard.
inline void rename_residue(OEChem::OEMolBase& mol, int residue_number, const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        if (residue.GetResidueNumber() == residue_number) {
            residue.SetName(name.c_str());
            OEChem::OEAtomSetResidue(atom, residue);
        }
    }
}

/// Return CB of a residue reflected through the plane of its N, CA, and C atoms.
///
/// The reflection inverts the CA chirality, turning an L residue into a D one.
inline std::array<double, 3> mirrored_cbeta(const OEChem::OEMolBase& mol, int residue_number) {
    const auto n = coords(mol, find_atom(mol, residue_number, "N"));
    const auto ca = coords(mol, find_atom(mol, residue_number, "CA"));
    const auto c = coords(mol, find_atom(mol, residue_number, "C"));
    const auto cb = coords(mol, find_atom(mol, residue_number, "CB"));
    const std::array<double, 3> u{n[0] - ca[0], n[1] - ca[1], n[2] - ca[2]};
    const std::array<double, 3> v{c[0] - ca[0], c[1] - ca[1], c[2] - ca[2]};
    std::array<double, 3> normal{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                                 u[0] * v[1] - u[1] * v[0]};
    const double length =
        std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);
    for (double& component : normal) {
        component /= length;
    }
    const double height =
        (cb[0] - ca[0]) * normal[0] + (cb[1] - ca[1]) * normal[1] + (cb[2] - ca[2]) * normal[2];
    return {cb[0] - 2.0 * height * normal[0], cb[1] - 2.0 * height * normal[1],
            cb[2] - 2.0 * height * normal[2]};
}

/// Add a second CB to a residue, after its atoms, as alternate location B at xyz.
///
/// The first CB becomes alternate location A, as a PDB reader would leave it.
inline OEChem::OEAtomBase* add_alternate_cbeta(OEChem::OEMolBase& mol, int residue_number,
                                               const std::array<double, 3>& xyz) {
    OEChem::OEAtomBase* first = find_atom(mol, residue_number, "CB");
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(first);
    residue.SetAlternateLocation('A');
    OEChem::OEAtomSetResidue(first, residue);
    OEChem::OEAtomBase* second = mol.NewAtom(OEChem::OEElemNo::C);
    second->SetName(first->GetName());
    residue.SetAlternateLocation('B');
    OEChem::OEAtomSetResidue(second, residue);
    set_coords(mol, second, xyz);
    return second;
}

/// Return a metric's value; throws if the result has no such metric.
inline double metric(const AssessmentResult& result, const std::string& name) {
    for (const Metric& m : result.metrics) {
        if (m.name == name) {
            return m.value;
        }
    }
    throw std::runtime_error("no metric named " + name);
}

/// Return whether any of a finding's atoms has the given atom index.
inline bool mentions_atom(const Finding& finding, const OEChem::OEAtomBase* atom) {
    for (const AtomRef& ref : finding.atoms) {
        if (ref.atom_idx == atom->GetIdx()) {
            return true;
        }
    }
    return false;
}

/// Return the roles of a finding's atoms, in order.
inline std::vector<AtomRole> roles_of(const Finding& finding) {
    std::vector<AtomRole> roles;
    roles.reserve(finding.atoms.size());
    for (const AtomRef& ref : finding.atoms) {
        roles.push_back(ref.role);
    }
    return roles;
}

} // namespace Vallis::MolHealth::test

#endif // VALLIS_MOLHEALTH_TESTS_TEST_HELPERS_H
