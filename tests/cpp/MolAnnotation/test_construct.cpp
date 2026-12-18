#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include "annotation_test_helpers.h"
#include "construct.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::MolAnnotation {

using test::read_test_molecule;

namespace {

std::size_t count_observed(const Construct& construct) {
    return static_cast<std::size_t>(
        std::count_if(construct.residues.begin(), construct.residues.end(),
                      [](const ConstructResidue& r) { return r.observed; }));
}

/// Remove the REMARK 465 (missing residues) lines from a molecule's PDB header data, keeping
/// every other pair in order.
void remove_missing_residue_records(OEChem::OEMolBase& mol) {
    std::vector<std::pair<std::string, std::string>> kept;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> pair = OEChem::OEGetPDBDataPairs(mol); pair;
         ++pair) {
        const std::string tag = pair->GetTag();
        const std::string value = pair->GetValue();
        if (tag.rfind("REMARK", 0) == 0 && value.rfind(" 465", 0) == 0) {
            continue;
        }
        kept.emplace_back(tag, value);
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : kept) {
        OEChem::OEAddPDBData(mol, tag, value);
    }
}

/// Give every atom of one residue of a chain a new residue name.
void rename_residue(OEChem::OEMolBase& mol, const std::string& chain, int number,
                    const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        if (residue.GetExtChainID() == chain && residue.GetResidueNumber() == number) {
            residue.SetName(name.c_str());
            OEChem::OEAtomSetResidue(atom, residue);
        }
    }
}

std::vector<bool> observed_flags(const Construct& construct) {
    std::vector<bool> flags;
    flags.reserve(construct.residues.size());
    for (const ConstructResidue& r : construct.residues) {
        flags.push_back(r.observed);
    }
    return flags;
}

std::string construct_codes(const Construct& construct) {
    std::string codes;
    codes.reserve(construct.residues.size());
    for (const ConstructResidue& r : construct.residues) {
        codes.push_back(r.code);
    }
    return codes;
}

} // namespace

TEST(Construct, EntitySequenceGivesUnobservedPositions) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.cif.gz");
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(c.residues.size(), 500u);
    EXPECT_GT(c.residues.size(), count_observed(c));
    // 2RH1 chain A: the seven N-terminal tag residues (author -6..0) are not observed, and the
    // first observed residue is author 29 at construct position 36.
    for (int i = 0; i < 7; ++i) {
        EXPECT_FALSE(c.residues[static_cast<std::size_t>(i)].observed);
        EXPECT_TRUE(c.residues[static_cast<std::size_t>(i)].expression_tag) << "position " << i + 1;
    }
    EXPECT_EQ(c.residues[0].code, 'D');
    EXPECT_EQ(c.residues[7].code, 'M');
    EXPECT_FALSE(c.residues[7].expression_tag);
    EXPECT_FALSE(c.residues[20].expression_tag);
    EXPECT_TRUE(c.residues[35].observed);
    EXPECT_EQ(c.residues[35].key.number, 29);
    EXPECT_EQ(c.residues[35].key.chain, "A");
    EXPECT_FALSE(c.residues[35].expression_tag);
}

// A PDB-format record's label ids are derived from its observed residues, so the observed
// residues are placed on the SEQRES entity by sequence and REMARK 465 author numbers instead.
TEST(Construct, PdbFormatPlacesObservedResiduesOnTheEntity) {
    OEChem::OEGraphMol cif_mol;
    read_test_molecule(cif_mol, "mmcif/2rh1.cif.gz");
    const Construct expected = build_construct(cif_mol, "A");
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.pdb.gz");
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    ASSERT_EQ(c.residues.size(), expected.residues.size());
    EXPECT_EQ(count_observed(c), 442u);
    for (std::size_t i = 0; i < 7; ++i) {
        EXPECT_FALSE(c.residues[i].observed);
        EXPECT_TRUE(c.residues[i].expression_tag) << "position " << i + 1;
    }
    for (std::size_t i = 0; i < c.residues.size(); ++i) {
        EXPECT_EQ(c.residues[i].code, expected.residues[i].code) << "position " << i + 1;
        EXPECT_EQ(c.residues[i].observed, expected.residues[i].observed) << "position " << i + 1;
        EXPECT_EQ(c.residues[i].expression_tag, expected.residues[i].expression_tag)
            << "position " << i + 1;
        if (c.residues[i].observed) {
            EXPECT_EQ(c.residues[i].key.number, expected.residues[i].key.number) << i + 1;
            EXPECT_EQ(c.residues[i].key.insertion_code, expected.residues[i].key.insertion_code)
                << i + 1;
            EXPECT_EQ(c.residues[i].key.name, expected.residues[i].key.name) << i + 1;
        }
    }
}

// Without REMARK 465 the gaps come from the alignment of the observed residues to SEQRES.
TEST(Construct, PdbFormatWithoutMissingResidueRecordsKeepsTheEntity) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.pdb.gz");
    remove_missing_residue_records(mol);
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(c.residues.size(), 500u);
    EXPECT_EQ(count_observed(c), 442u);
}

// Chain A of the fixture: SEQRES MGGGKWAAAFYD, observed 1-5 and 101-105, REMARK 465 names
// GLY 3A (an insertion code) and ALA 100 (after the numbering jump from 5). Both gaps sit in
// runs of repeated letters, so only the records say which positions are unobserved.
TEST(Construct, MissingResidueRecordsPinInsertionCodedAndRenumberedGaps) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "MGGGKWAAAFYD");
    const std::vector<bool> expected_observed = {true,  true, true, false, true, true,
                                                 false, true, true, true,  true, true};
    EXPECT_EQ(observed_flags(c), expected_observed);
    const std::vector<int> expected_numbers = {1, 2, 3, 0, 4, 5, 0, 101, 102, 103, 104, 105};
    for (std::size_t i = 0; i < c.residues.size(); ++i) {
        if (c.residues[i].observed) {
            EXPECT_EQ(c.residues[i].key.number, expected_numbers[i]) << "position " << i + 1;
        }
    }

    // Without the records the aligner's tie breaking decides, and it puts the GLY gap first.
    OEChem::OEGraphMol stripped;
    read_test_molecule(stripped, "construct_placement.pdb");
    remove_missing_residue_records(stripped);
    const Construct aligned = build_construct(stripped, "A");
    EXPECT_TRUE(aligned.from_entity);
    EXPECT_EQ(count_observed(aligned), 10u);
    EXPECT_NE(observed_flags(aligned), expected_observed);
}

// Chain B: SEQRES SATAS, observed SER 1, THR 3, SER 5, no REMARK 465. The aligner prefers a
// gapless mismatch with free reference end gaps, but the residues still fit on identical
// letters.
TEST(Construct, ResiduesArePlacedOnIdenticalLettersWhenTheAlignmentMismatches) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "B");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "SATAS");
    EXPECT_EQ(observed_flags(c), (std::vector<bool>{true, false, true, false, true}));
    EXPECT_EQ(c.residues[2].key.number, 3);
}

// Chain C: SEQRES MKL, observed MET TRP LEU.
TEST(Construct, ResiduesThatDoNotMatchTheEntityThrow) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    try {
        build_construct(mol, "C");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "chain 'C' residues do not match its entity sequence");
    }
}

TEST(Construct, LabelledResidueThatDisagreesWithTheEntityThrows) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.cif.gz");
    const Construct original = build_construct(mol, "A");
    // Author 29 sits at construct position 36; give it a residue of another letter.
    const char code = original.residues[35].code;
    rename_residue(mol, "A", 29, code == 'W' ? "ALA" : "TRP");
    try {
        build_construct(mol, "A");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "chain 'A' residues do not match its entity sequence");
    }
}

// Chain D: SEQRES ALA ZZZ GLY, with ZZZ observed as a HETATM residue with a backbone.
TEST(Construct, UnknownResidueNamedBySeqresIsPlacedAsX) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "D");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "AXG");
    EXPECT_EQ(count_observed(c), 3u);
    EXPECT_EQ(c.residues[1].key.name, "ZZZ");
}

TEST(Construct, UnknownPolymerResidueIsKeptAsX) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    rename_residue(mol, "A", 10, "ZZZ");
    const Construct c = build_construct(mol, "A");
    EXPECT_EQ(c.residues.size(), 46u);
    EXPECT_EQ(count_observed(c), 46u);
    EXPECT_EQ(c.residues[9].code, 'X');
    EXPECT_EQ(c.residues[9].key.number, 10);
    EXPECT_EQ(c.residues[9].key.name, "ZZZ");
}

// Chain E: SEQRES ALA GLY SER, plus a SAH ligand (HETATM 201, atoms named N, CA and C) under
// the same chain id that SEQRES does not list.
TEST(Construct, LigandWithBackboneAtomNamesIsLeftOffTheEntity) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "E");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "AGS");
    EXPECT_EQ(count_observed(c), 3u);
    EXPECT_EQ(c.residues.back().key.name, "SER");
}

TEST(Construct, LigandWithBackboneAtomNamesIsLeftOutWithoutHeader) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "E");
    EXPECT_FALSE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "AGS");
    EXPECT_EQ(c.residues.back().key.number, 3);
}

// Microheterogeneity: two residue names at one label position. The variant listed first
// disagrees with the entity; the other matches and takes the position.
TEST(Construct, LabelledVariantThatDisagreesYieldsToAMatchingVariant) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.cif.gz");
    const Construct original = build_construct(mol, "A");
    const ConstructResidue& expected = original.residues[35];
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        if (residue.GetExtChainID() == std::string("A") && residue.GetResidueNumber() == 29) {
            residue.SetName(expected.code == 'W' ? "ALA" : "TRP");
            OEChem::OEAtomSetResidue(atom, residue);
            break;
        }
    }
    const Construct c = build_construct(mol, "A");
    ASSERT_EQ(c.residues.size(), original.residues.size());
    EXPECT_EQ(count_observed(c), count_observed(original));
    EXPECT_TRUE(c.residues[35].observed);
    EXPECT_EQ(c.residues[35].key.number, 29);
    EXPECT_EQ(c.residues[35].key.name, expected.key.name);
}

// Chain F: SEQRES MET SER LEU, with ALA and SER both at author number 2 and ALA listed first.
// The reader's default flavor keeps only the first alternate location, so the variants are two
// residues sharing a number rather than altloc records.
TEST(Construct, PdbVariantThatDisagreesYieldsToAMatchingVariant) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "F");
    EXPECT_TRUE(c.from_entity);
    ASSERT_EQ(c.residues.size(), 3u);
    EXPECT_EQ(construct_codes(c), "MSL");
    EXPECT_EQ(count_observed(c), 3u);
    EXPECT_EQ(c.residues[1].key.number, 2);
    EXPECT_EQ(c.residues[1].key.name, "SER");
    EXPECT_EQ(c.residues[2].key.number, 3);
}

// Chain G: SEQRES MET SER LEU, with ALA and TRP at author number 2; neither matches SER.
TEST(Construct, PdbVariantsThatAllDisagreeThrow) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    try {
        build_construct(mol, "G");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "chain 'G' residues do not match its entity sequence");
    }
}

// Without a header the first variant at an author number stands for it.
TEST(Construct, VariantsWithoutHeaderKeepTheFirst) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "F");
    EXPECT_FALSE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "MAL");
    EXPECT_EQ(c.residues[1].key.name, "ALA");
}

TEST(Construct, WithoutHeaderUsesObservedResidues) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "A");
    EXPECT_FALSE(c.from_entity);
    EXPECT_EQ(c.residues.size(), 46u);
    EXPECT_EQ(count_observed(c), 46u);
    EXPECT_EQ(c.residues.front().code, 'T');
    EXPECT_EQ(c.residues.front().key.number, 1);
}

TEST(Construct, KeysCarryTheComponent) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "A", "protein");
    EXPECT_EQ(c.residues.front().key.component, "protein");
}

TEST(Construct, LigandOnlyMoleculeThrows) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    try {
        build_construct(mol, "");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("has no protein residues"), std::string::npos);
    }
}

} // namespace Vallis::MolAnnotation
