#ifndef VALLIS_MOLHEALTH_SRC_LIGAND_WORKING_COPY_H
#define VALLIS_MOLHEALTH_SRC_LIGAND_WORKING_COPY_H

#include "vallis/chem/MolHealth/context.h"

#include <oechem.h>

#include <cstddef>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace Vallis::MolHealth::ligand {

/// \brief Draw a molecule as the Allen patterns expect it.
///
/// QuacPac's OEHypervalentNormalization redraws charge-separated groups in
/// their hypervalent form (decision 14), then OEChem's OpenEye model
/// replaces the aromaticity (decision 1).
void prepare_for_matching(OEChem::OEMolBase& mol);

/// \brief The small molecules and their surroundings, copied with QuacPac hypervalent normalization
/// and OpenEye aromaticity.
///
/// Atoms whose name repeats an earlier atom's name in the same residue (alternate
/// locations the reader kept) are left out, with their bonds, in every residue
/// the copy reaches, so SMARTS sees only the first-listed alternate's chemistry.
///
/// Holds every atom of a small-molecule residue, every atom within four bonds
/// of one, every atom of a ring system reached that way, every atom bonded to
/// a ring atom of the copy, and the hydrogens bonded to any of these. An Allen
/// pattern reaches at most two bonds past a bond that may have one atom
/// outside the small molecules, so every atom a pattern can touch keeps all
/// its neighbours. Whole ring systems with their substituents make the copy's
/// aromaticity equal the full molecule's. Ring membership is read from the
/// original molecule's ring flags, which OEChem's readers set, so the
/// constructor never visits the rest of the molecule.
///
/// The copy is drawn with QuacPac's OEHypervalentNormalization before aromaticity
/// is reassigned (decision 14), so its formal charges and bond orders are the
/// normalized ones. It holds element, formal charge, implicit hydrogen count,
/// isotope and bond order, and no coordinates: measurements use the original atoms
/// through the maps. The context's molecule must outlive the copy.
class WorkingCopy {
public:
    explicit WorkingCopy(const StructureContext& context);
    WorkingCopy(const WorkingCopy&) = delete;
    WorkingCopy& operator=(const WorkingCopy&) = delete;
    WorkingCopy(WorkingCopy&&) = delete;
    WorkingCopy& operator=(WorkingCopy&&) = delete;
    ~WorkingCopy() = default;

    const OEChem::OEMolBase& GetMolecule() const;

    /// \brief Indices into StructureContext::GetResidues() of the small-molecule residues.
    const std::vector<std::size_t>& GetSmallMoleculeResidues() const;

    /// \brief The original atom of an atom of the copy.
    const OEChem::OEAtomBase* GetOriginalAtom(const OEChem::OEAtomBase* copy_atom) const;

    /// \brief The original bond of a bond of the copy.
    const OEChem::OEBondBase* GetOriginalBond(const OEChem::OEBondBase* copy_bond) const;

    /// \brief The copy of an original atom, or nullptr when the copy does not hold it.
    /// Duplicate-name atoms are never held.
    const OEChem::OEAtomBase* GetCopyAtom(const OEChem::OEAtomBase* original) const;

    /// \brief Whether an original atom belongs to a small-molecule residue.
    bool IsSmallMoleculeAtom(const OEChem::OEAtomBase* original) const;

    /// \brief Whether an original atom repeats the name of an earlier atom of its
    /// residue (an alternate location the reader kept). Such atoms are left out of
    /// the copy so that SMARTS sees only the first-listed alternate's chemistry.
    /// Reported for every residue the copy reached, not the whole structure.
    /// Unnamed atoms, as SDF and SMILES input gives, never repeat a name.
    bool IsDuplicateName(const OEChem::OEAtomBase* original) const;

private:
    OEChem::OEGraphMol mol_;
    std::vector<std::size_t> residues_;
    /// Original atoms, indexed by copy atom index.
    std::vector<const OEChem::OEAtomBase*> original_atoms_;
    /// Original bonds, indexed by copy bond index.
    std::vector<const OEChem::OEBondBase*> original_bonds_;
    /// Copy atoms, keyed by original atom index. Non-const so the constructor can bond them.
    std::unordered_map<unsigned int, OEChem::OEAtomBase*> copy_atoms_;
    /// Original indices of small-molecule atoms.
    std::unordered_set<unsigned int> small_molecule_atoms_;
    /// Original indices of atoms that repeat an earlier name in a reached residue.
    std::unordered_set<unsigned int> duplicate_names_;
};

} // namespace Vallis::MolHealth::ligand

#endif // VALLIS_MOLHEALTH_SRC_LIGAND_WORKING_COPY_H
