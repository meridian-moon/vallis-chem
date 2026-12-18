/**
 * @file atom_bond_set.cpp
 * @brief atom_bond_set implementation.
 */

#include "vallis/chem/select/atom_bond_set.h"

#include <vector>

#include "vallis/chem/select/selection.h"
#include "vallis/chem/select/select.h"

#include <oechem.h>

namespace vallis::chem::select {

OEChem::OEAtomBondSet atom_bond_set(const Select& selector) {
    // OEAtomBondSet stores mutable pointers, so iterate the molecule mutably.
    OEChem::OEMolBase& mol = const_cast<OEChem::OEMolBase&>(selector.GetMol());

    OEChem::OEAtomBondSet result;

    // Pass 1: record selected atoms in an index-keyed mask and add them.
    // GetMaxAtomIdx() bounds GetIdx() and tolerates gaps from deleted atoms.
    std::vector<bool> selected(mol.GetMaxAtomIdx(), false);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (selector(*atom)) {
            selected[atom->GetIdx()] = true;
            result.AddAtom(&*atom);
        }
    }

    // Pass 2: add bonds whose begin and end atoms are both selected.
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
        const unsigned int bgn = bond->GetBgn()->GetIdx();
        const unsigned int end = bond->GetEnd()->GetIdx();
        // Bounds check is defensive: indices from this molecule are always in
        // range; the guard protects against malformed graphs.
        if (bgn < selected.size() && end < selected.size() &&
            selected[bgn] && selected[end]) {
            result.AddBond(&*bond);
        }
    }

    return result;
}

OEChem::OEAtomBondSet atom_bond_set(
        OEChem::OEMolBase& mol, const Selection& selection) {
    const Select selector(mol, selection);
    return atom_bond_set(selector);
}

OEChem::OEAtomBondSet atom_bond_set(
        OEChem::OEMolBase& mol, const std::string& selection_str) {
    const Selection selection = Selection::Parse(selection_str);
    return atom_bond_set(mol, selection);
}

}  // namespace vallis::chem::select
