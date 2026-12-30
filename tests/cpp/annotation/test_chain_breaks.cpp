#include "vallis/chem/annotation.h"

#include "annotation_test_helpers.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <algorithm>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

using namespace vallis::chem::annotation;
using vallis::chem::annotation::test::chain_a_pdb;
using vallis::chem::annotation::test::read_pdb_text;
using vallis::chem::annotation::test::read_test_molecule;
using vallis::chem::annotation::test::read_with_alternate_locations;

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

/// Copy the atoms of residue ``number`` (and the bonds among them) into ``mol`` with the
/// residue fields ``edit`` sets. Returns the copies keyed by trimmed atom name.
template <typename Edit>
std::map<std::string, OEChem::OEAtomBase*> copy_residue(OEChem::OEMolBase& mol, int number,
                                                        Edit edit) {
    std::map<const OEChem::OEAtomBase*, OEChem::OEAtomBase*> copies;
    std::vector<OEChem::OEAtomBase*> originals;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(&*atom).GetResidueNumber() == number) {
            originals.push_back(&*atom);
        }
    }
    std::map<std::string, OEChem::OEAtomBase*> by_name;
    for (OEChem::OEAtomBase* original : originals) {
        OEChem::OEAtomBase* copy = mol.NewAtom(*original);
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(original);
        edit(residue);
        OEChem::OEAtomSetResidue(copy, residue);
        copies[original] = copy;
        std::string name = original->GetName();
        name.erase(std::remove(name.begin(), name.end(), ' '), name.end());
        by_name[name] = copy;
    }
    for (OEChem::OEAtomBase* original : originals) {
        for (OESystem::OEIter<OEChem::OEBondBase> bond = original->GetBonds(); bond; ++bond) {
            const OEChem::OEAtomBase* other = bond->GetNbr(original);
            const auto found = copies.find(other);
            if (found != copies.end() && original->GetIdx() < other->GetIdx()) {
                mol.NewBond(copies[original], found->second, bond->GetOrder());
            }
        }
    }
    return by_name;
}

/// The backbone atom ``name`` of residue ``number`` among the atoms read from the file.
OEChem::OEAtomBase* backbone_atom(OEChem::OEMolBase& mol, int number, const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(&*atom).GetResidueNumber() == number &&
            atom->GetName() == " " + name + std::string(3 - name.size(), ' ')) {
            return &*atom;
        }
    }
    return nullptr;
}

/// True when ``ids`` hold a break anchored on C of ``before`` and N of ``after``.
bool has_break(const AnnotationSet& set, const std::vector<std::string>& ids,
               const ResidueKey& before, const ResidueKey& after) {
    return std::any_of(ids.begin(), ids.end(), [&](const std::string& id) {
        const std::vector<Target> anchors = set.Get<MissingAnnotation>(id).Anchors();
        return anchors.size() == 2 && anchors[0].atom.residue == before &&
               anchors[1].atom.residue == after;
    });
}

/// Append a copy of every atom and bond of ``mol`` as model 2 (the originals become model 1),
/// so the molecule holds the same structure twice.
void add_second_model(OEChem::OEMolBase& mol) {
    std::vector<OEChem::OEAtomBase*> originals;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&*atom);
        residue.SetModelNumber(1);
        OEChem::OEAtomSetResidue(&*atom, residue);
        originals.push_back(&*atom);
    }
    std::map<const OEChem::OEAtomBase*, OEChem::OEAtomBase*> copies;
    for (OEChem::OEAtomBase* original : originals) {
        OEChem::OEAtomBase* copy = mol.NewAtom(*original);
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(original);
        residue.SetModelNumber(2);
        OEChem::OEAtomSetResidue(copy, residue);
        copies[original] = copy;
    }
    std::vector<OEChem::OEBondBase*> bonds;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
        bonds.push_back(&*bond);
    }
    for (OEChem::OEBondBase* bond : bonds) {
        const auto begin = copies.find(bond->GetBgn());
        const auto end = copies.find(bond->GetEnd());
        if (begin != copies.end() && end != copies.end()) {
            mol.NewBond(begin->second, end->second, bond->GetOrder());
        }
    }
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
    // CYS 12 and CYS 63 of 1AHO have their backbone in alternate locations A and B. Without
    // residues 13 and 62, each is one side of a break.
    OEChem::OEGraphMol mol;
    read_with_alternate_locations(mol, "mmcif/1aho.pdb.gz");
    delete_residues(mol, 13, 13);
    delete_residues(mol, 62, 62);
    AnnotationSet set;
    const std::vector<std::string> ids = annotate_chain_breaks(set, mol);
    // Were A and B two residues, there would also be a break between them.
    ASSERT_EQ(ids.size(), 2u);
    EXPECT_TRUE(has_break(set, ids, rkey(12), rkey(14)));
    EXPECT_TRUE(has_break(set, ids, rkey(61), rkey(63)));

    // The anchor names the one residue the C atoms of both locations map to.
    const ResidueKey anchor = set.Get<MissingAnnotation>(ids[0]).Anchors()[0].atom.residue;
    std::string alternate_locations;
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const AtomKey key = atom_key_of(*atom);
        if (key.residue.number == 12 && key.atom_name == "C") {
            alternate_locations += key.alt_loc;
            EXPECT_EQ(key.residue, anchor);
        }
    }
    EXPECT_EQ(alternate_locations, "AB");
}

TEST(ChainBreaks, FragmentsOfOneChainAcrossATerAreABreak) {
    // Two residues of chain A, not bonded, with a TER record between them.
    std::string text = chain_a_pdb({}, {{"ALA", 1}, {"GLY", 2}});
    const std::size_t second = text.find("ATOM      5");
    ASSERT_NE(second, std::string::npos);
    text.insert(second, "TER\n");
    OEChem::OEGraphMol mol;
    read_pdb_text(mol, text);
    const OEChem::OEAtomBase* c_1 = backbone_atom(mol, 1, "C");
    const OEChem::OEAtomBase* n_2 = backbone_atom(mol, 2, "N");
    ASSERT_NE(c_1, nullptr);
    ASSERT_NE(n_2, nullptr);
    ASSERT_NE(OEChem::OEAtomGetResidue(c_1).GetFragmentNumber(),
              OEChem::OEAtomGetResidue(n_2).GetFragmentNumber());

    AnnotationSet set;
    const std::vector<std::string> ids = annotate_chain_breaks(set, mol);
    ASSERT_EQ(ids.size(), 1u);
    EXPECT_TRUE(has_break(set, ids, rkey(1), rkey(2)));
}

TEST(ChainBreaks, MicroheterogeneityVariantsAreOnePosition) {
    // Residue 10 modelled twice, as ARG (alternate location A) and LYS (B), both bonded to 9
    // and 11. The copies come after residue 46 in atom order.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEAtomBase* c_9 = backbone_atom(mol, 9, "C");
    OEChem::OEAtomBase* c_10 = backbone_atom(mol, 10, "C");
    OEChem::OEAtomBase* n_11 = backbone_atom(mol, 11, "N");
    const auto variant = copy_residue(mol, 10, [](OEChem::OEResidue& residue) {
        residue.SetName("LYS");
        residue.SetAlternateLocation('B');
    });
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&*atom);
        if (residue.GetResidueNumber() == 10 && std::string(residue.GetName()) == "ARG") {
            residue.SetAlternateLocation('A');
            OEChem::OEAtomSetResidue(&*atom, residue);
        }
    }
    ASSERT_NE(mol.NewBond(c_9, variant.at("N"), 1), nullptr);
    ASSERT_NE(mol.NewBond(variant.at("C"), n_11, 1), nullptr);

    AnnotationSet set;
    EXPECT_TRUE(annotate_chain_breaks(set, mol).empty());

    // The variants still take part in break detection: cut both into residue 11.
    ASSERT_TRUE(mol.DeleteBond(mol.GetBond(c_10, n_11)));
    ASSERT_TRUE(mol.DeleteBond(mol.GetBond(variant.at("C"), n_11)));
    const std::vector<std::string> ids = annotate_chain_breaks(set, mol);
    ASSERT_EQ(ids.size(), 1u);
    EXPECT_TRUE(has_break(set, ids, rkey(10), rkey(11)));
    // The position's key is the first variant's in atom order.
    EXPECT_EQ(set.Get<MissingAnnotation>(ids[0]).Anchors()[0].atom.residue.name, "ARG");
}

TEST(ChainBreaks, ResiduesSharingAnAddressInOtherFragmentsAreNotPooled) {
    // A second TER fragment repeats chain A residues 19 and 24, bonded to each other. Its
    // residue 24 is a relabelled copy of residue 20. The real 19 and 24 are not bonded.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    const auto second_fragment = [](OEChem::OEResidue& residue) { residue.SetFragmentNumber(2); };
    const auto copy_19 = copy_residue(mol, 19, second_fragment);
    const auto copy_24 = copy_residue(mol, 20, [&](OEChem::OEResidue& residue) {
        second_fragment(residue);
        residue.SetName("ALA");
        residue.SetResidueNumber(24);
    });
    ASSERT_NE(mol.NewBond(copy_19.at("C"), copy_24.at("N"), 1), nullptr);
    delete_residues(mol, 20, 23);

    AnnotationSet set;
    const std::vector<std::string> ids = annotate_chain_breaks(set, mol);
    // The real gap must not borrow the bond between the copies.
    EXPECT_TRUE(has_break(set, ids, rkey(19), rkey(24)));
}

TEST(ChainBreaks, AnchorsStoredNFirstStillCoverTheBreak) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    delete_residues(mol, 20, 23);
    MissingAnnotation existing;
    existing.SetMissingType(MISSING_RESIDUES);
    existing.SetSegmentPosition(SEGMENT_INTERNAL);
    existing.AddTarget(Target::Atom(AtomKey{rkey(24), "N", ' '}, ROLE_ANCHOR));
    existing.AddTarget(Target::Atom(AtomKey{rkey(19), "C", ' '}, ROLE_ANCHOR));
    existing.Validate();
    AnnotationSet set;
    set.Add(existing);
    EXPECT_TRUE(annotate_chain_breaks(set, mol).empty());
    EXPECT_EQ(set.Size(), 1u);
}

TEST(ChainBreaks, ResiduesOfDifferentModelsAreNotPaired) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    add_second_model(mol);
    AnnotationSet set;
    EXPECT_TRUE(annotate_chain_breaks(set, mol).empty());
    EXPECT_EQ(set.Size(), 0u);
}

TEST(ChainBreaks, SameBreakInSeveralModelsIsAnnotatedOnce) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    delete_residues(mol, 20, 23);
    add_second_model(mol);
    AnnotationSet set;
    const std::vector<std::string> ids = annotate_chain_breaks(set, mol);
    ASSERT_EQ(ids.size(), 1u);
    EXPECT_TRUE(has_break(set, ids, rkey(19), rkey(24)));
    EXPECT_EQ(set.Size(), 1u);
}
