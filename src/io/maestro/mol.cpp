#include "mol.h"

#include <cstddef>
#include <sstream>
#include <string>

namespace vallis::chem::io::maestro::detail {

void Mol::Clear() {
    title.clear();
    atoms.clear();
    bonds.clear();
    ct_properties.clear();
}

std::size_t Mol::NumAtoms() const { return atoms.size(); }

std::size_t Mol::NumBonds() const { return bonds.size(); }

std::string Mol::ToString() const {
    std::ostringstream oss;
    oss << "MaestroMol(title=\"" << title << "\", atoms=" << atoms.size()
        << ", bonds=" << bonds.size() << ", ct_properties=" << ct_properties.size() << ")";
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        const auto& a = atoms[i];
        oss << "\n  Atom " << i << ": Z=" << a.atomic_number << " (" << a.x << ", " << a.y << ", "
            << a.z << ")"
            << " name=\"" << a.atom_name << "\""
            << " res=" << a.residue_name << ":" << a.residue_number << ":" << a.chain_id;
        if (a.isotope != 0) oss << " isotope=" << a.isotope;
        if (a.partial_charge != 0.0) oss << " partial_charge=" << a.partial_charge;
        if (!a.properties.empty()) oss << " [" << a.properties.size() << " props]";
    }
    for (std::size_t i = 0; i < bonds.size(); ++i) {
        const auto& b = bonds[i];
        oss << "\n  Bond " << i << ": " << b.atom1_index << "-" << b.atom2_index
            << " order=" << b.order;
    }
    return oss.str();
}

} // namespace vallis::chem::io::maestro::detail
