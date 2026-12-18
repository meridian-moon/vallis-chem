#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include "annotation_test_helpers.h"
#include "construct.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <stdexcept>
#include <string>

namespace Vallis::MolAnnotation {

using test::read_test_molecule;

namespace {

std::size_t count_observed(const Construct& construct) {
    return static_cast<std::size_t>(
        std::count_if(construct.residues.begin(), construct.residues.end(),
                      [](const ConstructResidue& r) { return r.observed; }));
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
        if (c.residues[i].observed) {
            EXPECT_EQ(c.residues[i].key.number, expected.residues[i].key.number) << i + 1;
            EXPECT_EQ(c.residues[i].key.insertion_code, expected.residues[i].key.insertion_code)
                << i + 1;
            EXPECT_EQ(c.residues[i].key.name, expected.residues[i].key.name) << i + 1;
        }
    }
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
