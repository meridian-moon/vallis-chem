#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include "annotation_test_helpers.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <string>
#include <vector>

using namespace Vallis::MolAnnotation;
using Vallis::MolAnnotation::test::read_test_molecule;

namespace {

ResidueKey rkey(int number, const std::string& chain = "A") {
    return ResidueKey{chain, number, ' ', "", ""};
}

/// Remove every atom of the residues numbered first..last.
void delete_residues(OEChem::OEMolBase& mol, int first, int last) {
    std::vector<OEChem::OEAtomBase*> doomed;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const int number = OEChem::OEAtomGetResidue(&*atom).GetResidueNumber();
        if (number >= first && number <= last) {
            doomed.push_back(&*atom);
        }
    }
    for (OEChem::OEAtomBase* atom : doomed) {
        mol.DeleteAtom(atom);
    }
}

/// Move residues numbered from ``first`` on to chain B and cut the bond into ``first``.
void split_chain(OEChem::OEMolBase& mol, int first) {
    OEChem::OEAtomBase* c_before = nullptr;
    OEChem::OEAtomBase* n_after = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&*atom);
        const std::string name = atom->GetName();
        if (residue.GetResidueNumber() == first - 1 && name == " C  ") {
            c_before = &*atom;
        }
        if (residue.GetResidueNumber() >= first) {
            if (residue.GetResidueNumber() == first && name == " N  ") {
                n_after = &*atom;
            }
            residue.SetExtChainID("B");
            OEChem::OEAtomSetResidue(&*atom, residue);
        }
    }
    ASSERT_NE(c_before, nullptr);
    ASSERT_NE(n_after, nullptr);
    ASSERT_NE(mol.GetBond(c_before, n_after), nullptr);
    mol.DeleteBond(mol.GetBond(c_before, n_after));
}

} // namespace

TEST(ChainBreaks, RemovedLoopIsFound) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    delete_residues(mol, 20, 23);
    AnnotationSet set;
    const std::vector<std::string> ids = annotate_chain_breaks(set, mol);
    ASSERT_EQ(ids.size(), 1u);
    const auto missing = set.Get<MissingAnnotation>(ids[0]);
    EXPECT_EQ(missing.GetMissingType(), MISSING_RESIDUES);
    EXPECT_EQ(missing.GetSegmentPosition(), SEGMENT_INTERNAL);
    EXPECT_EQ(missing.GetLength(), -1);
    const std::vector<Target> anchors = missing.Anchors();
    ASSERT_EQ(anchors.size(), 2u);
    EXPECT_EQ(anchors[0].atom.atom_name, "C");
    EXPECT_EQ(anchors[0].atom.residue, rkey(19));
    EXPECT_EQ(anchors[1].atom.atom_name, "N");
    EXPECT_EQ(anchors[1].atom.residue, rkey(24));
}

TEST(ChainBreaks, IntactChainHasNone) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set;
    EXPECT_TRUE(annotate_chain_breaks(set, mol).empty());
    EXPECT_EQ(set.Size(), 0u);
}

TEST(ChainBreaks, ExistingMissingAnnotationIsNotDuplicated) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    delete_residues(mol, 20, 23);
    AnnotationSet set;
    set.Add(MissingAnnotation::ResiduesBetween(SEGMENT_INTERNAL, 4, rkey(19), rkey(24)));
    EXPECT_TRUE(annotate_chain_breaks(set, mol).empty());
    EXPECT_EQ(set.Size(), 1u);
}

TEST(ChainBreaks, AnnotationOfOtherResiduesDoesNotCoverTheBreak) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    delete_residues(mol, 20, 23);
    AnnotationSet set;
    set.Add(MissingAnnotation::ResiduesBetween(SEGMENT_INTERNAL, 4, rkey(19), rkey(25)));
    Provenance provenance;
    provenance.source = "test";
    const std::vector<std::string> ids = annotate_chain_breaks(set, mol, provenance);
    ASSERT_EQ(ids.size(), 1u);
    EXPECT_EQ(set.Get(ids[0]).GetProvenance().source, "test");
    EXPECT_EQ(set.Size(), 2u);
}

TEST(ChainBreaks, ChainsAreSeparate) {
    OEChem::OEGraphMol joined;
    read_test_molecule(joined, "1crn.pdb");
    split_chain(joined, 24);
    AnnotationSet set;
    EXPECT_TRUE(annotate_chain_breaks(set, joined).empty());

    // Control: the same cut inside one chain is a break between residues 23 and 24.
    OEChem::OEGraphMol one_chain;
    read_test_molecule(one_chain, "1crn.pdb");
    split_chain(one_chain, 24);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = one_chain.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&*atom);
        residue.SetExtChainID("A");
        OEChem::OEAtomSetResidue(&*atom, residue);
    }
    AnnotationSet control;
    EXPECT_EQ(annotate_chain_breaks(control, one_chain).size(), 1u);
}

TEST(ChainBreaks, AlternateLocationAtomsShareOneResidue) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    AnnotationSet set;
    // A residue with A and B atoms must not look like two residues with a gap between them.
    for (const std::string& id : annotate_chain_breaks(set, mol)) {
        const auto missing = set.Get<MissingAnnotation>(id);
        const std::vector<Target> anchors = missing.Anchors();
        ASSERT_EQ(anchors.size(), 2u);
        EXPECT_FALSE(anchors[0].atom.residue == anchors[1].atom.residue);
    }
}
