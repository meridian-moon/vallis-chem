#include "vallis/chem/annotation.h"

#include "annotation_test_helpers.h"
#include "construct.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <fstream>
#include <stdexcept>
#include <string>

namespace vallis::chem::annotation {

using test::read_test_molecule;

namespace {

std::string read_fasta_sequence(const std::string& file_name) {
    std::ifstream in(std::string(VALLIS_ANNOTATION_TEST_DATA_DIR) + "/sequences/" + file_name);
    if (!in) {
        throw std::runtime_error("cannot read " + file_name);
    }
    std::string line;
    std::string sequence;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] != '>') {
            sequence += line;
        }
    }
    return sequence;
}

ReferenceSequence reference(const std::string& id, const std::string& sequence) {
    ReferenceSequence r;
    r.id = id;
    r.sequence = sequence;
    return r;
}

AnnotationSet set_with_polyprotein() {
    AnnotationSet set;
    set.AddReference(reference("UniProtKB:P0DTD1", read_fasta_sequence("P0DTD1.fasta")));
    return set;
}

OEChem::OEGraphMol headerless_crambin() {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    return mol;
}

std::string crambin_sequence() {
    std::string codes;
    OEChem::OEGraphMol mol = headerless_crambin();
    for (const ConstructResidue& residue : build_construct(mol, "A").residues) {
        codes.push_back(residue.code);
    }
    return codes;
}

} // namespace

TEST(AlignToReference, MproChainMapsInsideThePolyprotein) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    AnnotationSet set = set_with_polyprotein();
    const SequenceMap m = align_to_reference(set, "UniProtKB:P0DTD1", mol, "A");
    EXPECT_EQ(m.ConstructToReference(1), 3264);
    EXPECT_EQ(m.ConstructToReference(306), 3569);
    EXPECT_DOUBLE_EQ(m.GetIdentity(), 1.0);
    EXPECT_TRUE(set.HasSequenceMap("UniProtKB:P0DTD1", "A"));
}

TEST(AlignToReference, ShortHighIdentityFragmentFailsOnCoverage) {
    const std::string crambin = crambin_sequence();
    ASSERT_EQ(crambin.size(), 46u);
    AnnotationSet set;
    set.AddReference(reference("fragment", crambin.substr(0, 20)));
    OEChem::OEGraphMol mol = headerless_crambin();
    try {
        align_to_reference(set, "fragment", mol, "A");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        const std::string message = e.what();
        EXPECT_NE(message.find("coverage 0.435"), std::string::npos) << message;
        EXPECT_NE(message.find("identity 1.000"), std::string::npos) << message;
        EXPECT_NE(message.find("below 0.900 / 0.500"), std::string::npos) << message;
    }
    EXPECT_FALSE(set.HasSequenceMap("fragment", "A"));
}

TEST(AlignToReference, WrongReferenceFailsOnIdentity) {
    AnnotationSet set = set_with_polyprotein();
    OEChem::OEGraphMol mol = headerless_crambin();
    try {
        align_to_reference(set, "UniProtKB:P0DTD1", mol, "A");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        const std::string message = e.what();
        EXPECT_NE(message.find("identity"), std::string::npos) << message;
        EXPECT_NE(message.find("chain A to UniProtKB:P0DTD1"), std::string::npos) << message;
    }
}

TEST(AlignToReference, UnknownReferenceThrows) {
    AnnotationSet set;
    OEChem::OEGraphMol mol = headerless_crambin();
    EXPECT_THROW(align_to_reference(set, "nope", mol, "A"), std::invalid_argument);
}

TEST(AlignToReference, LigandOnlyMoleculeNamesTheChain) {
    AnnotationSet set = set_with_polyprotein();
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    try {
        align_to_reference(set, "UniProtKB:P0DTD1", mol, "");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("has no protein residues"), std::string::npos);
    }
}

TEST(AlignToReference, DesignUnitComponentChain) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    OEChem::OEGraphMol ligand;
    OEChem::OEGraphMol protein;
    OEChem::OEGraphMol water;
    OEChem::OEGraphMol other;
    ASSERT_TRUE(OEBio::OESplitMolComplex(ligand, protein, water, other, mol));
    const OEBio::OEDesignUnit du(protein, ligand);

    AnnotationSet set = set_with_polyprotein();
    const SequenceMap m = align_to_reference(set, "UniProtKB:P0DTD1", du, "protein", "A");
    EXPECT_EQ(m.GetComponent(), "protein");
    EXPECT_EQ(m.ConstructToReference(1), 3264);
    EXPECT_TRUE(set.HasSequenceMap("UniProtKB:P0DTD1", "A", "protein"));
    EXPECT_TRUE(m.GetResidues().front().key.component == "protein");

    EXPECT_THROW(align_to_reference(set, "UniProtKB:P0DTD1", du, "nothing", "A"),
                 std::invalid_argument);
}

TEST(AlignSequences, BothModesAlignAConstructInsideAReference) {
    EXPECT_EQ(align_sequences("AAAAMKVLAT", "MKVLAT", AlignmentMode::GLOBAL).size(), 2u);
    EXPECT_EQ(align_sequences("AAAAMKVLAT", "MKVLAT").size(), 2u);
}

} // namespace vallis::chem::annotation
