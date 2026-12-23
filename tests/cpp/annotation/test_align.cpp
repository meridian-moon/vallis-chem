#include "vallis/chem/annotation.h"

#include "annotation_test_helpers.h"
#include "construct.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <array>
#include <fstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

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

constexpr std::array<AlignmentMode, 2> BOTH_MODES = {AlignmentMode::SEMI_GLOBAL,
                                                     AlignmentMode::GLOBAL};

/// A run's type, reference_begin, construct_begin and length, which compare and print.
using RunFields = std::tuple<RunType, int, int, int>;

std::vector<RunFields> fields(const std::vector<Run>& runs) {
    std::vector<RunFields> result;
    result.reserve(runs.size());
    for (const Run& run : runs) {
        result.emplace_back(run.type, run.reference_begin, run.construct_begin, run.length);
    }
    return result;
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
    const std::vector<RunFields> expected = {{RunType::REFERENCE_ONLY, 1, -1, 4},
                                             {RunType::MATCH, 5, 1, 6}};
    for (const AlignmentMode mode : BOTH_MODES) {
        EXPECT_EQ(fields(align_sequences("AAAAMKVLAT", "MKVLAT", mode)), expected);
    }
    EXPECT_EQ(fields(align_sequences("AAAAMKVLAT", "MKVLAT")), expected);
}

TEST(AlignSequences, ConstructOverhangsAreConstructOnlyRuns) {
    const std::vector<RunFields> expected = {{RunType::CONSTRUCT_ONLY, -1, 1, 2},
                                             {RunType::MATCH, 1, 3, 6},
                                             {RunType::CONSTRUCT_ONLY, -1, 9, 2}};
    for (const AlignmentMode mode : BOTH_MODES) {
        EXPECT_EQ(fields(align_sequences("MKVLAT", "HHMKVLATHH", mode)), expected);
    }
}

TEST(AlignSequences, InsertedConstructResiduesAreAConstructOnlyRun) {
    const std::vector<RunFields> expected = {
        {RunType::MATCH, 1, 1, 4}, {RunType::CONSTRUCT_ONLY, -1, 5, 3}, {RunType::MATCH, 5, 8, 4}};
    for (const AlignmentMode mode : BOTH_MODES) {
        EXPECT_EQ(fields(align_sequences("MKVLGHEW", "MKVLPPPGHEW", mode)), expected);
    }
}

TEST(AlignSequences, EmptyConstructIsOneReferenceRun) {
    const std::vector<RunFields> expected = {{RunType::REFERENCE_ONLY, 1, -1, 3}};
    for (const AlignmentMode mode : BOTH_MODES) {
        EXPECT_EQ(fields(align_sequences("MKV", "", mode)), expected);
    }
}

TEST(AlignSequences, EmptyReferenceIsOneConstructRun) {
    const std::vector<RunFields> expected = {{RunType::CONSTRUCT_ONLY, -1, 1, 3}};
    for (const AlignmentMode mode : BOTH_MODES) {
        EXPECT_EQ(fields(align_sequences("", "MKV", mode)), expected);
    }
}

TEST(AlignSequences, TwoEmptySequencesHaveNoRuns) {
    for (const AlignmentMode mode : BOTH_MODES) {
        EXPECT_TRUE(align_sequences("", "", mode).empty());
    }
}

TEST(AlignSequences, GapsThatCostNothingKeepTheTieOrder) {
    const auto semi_global = AlignmentMode::SEMI_GLOBAL;
    const std::vector<RunFields> last_construct_residue = {{RunType::CONSTRUCT_ONLY, -1, 1, 1},
                                                           {RunType::MATCH, 1, 2, 1}};
    EXPECT_EQ(fields(align_sequences("A", "AA", semi_global, 0, 0)), last_construct_residue);
    EXPECT_EQ(fields(align_sequences("A", "AA", AlignmentMode::GLOBAL, 0, 0)),
              last_construct_residue);
    EXPECT_EQ(
        fields(align_sequences("AA", "A", semi_global, 0, 0)),
        (std::vector<RunFields>{{RunType::MATCH, 1, 1, 1}, {RunType::REFERENCE_ONLY, 2, -1, 1}}));
    EXPECT_EQ(
        fields(align_sequences("AA", "A", AlignmentMode::GLOBAL, 0, 0)),
        (std::vector<RunFields>{{RunType::REFERENCE_ONLY, 1, -1, 1}, {RunType::MATCH, 2, 1, 1}}));
}

TEST(AlignSequences, NegativeGapCostThrows) {
    for (const AlignmentMode mode : BOTH_MODES) {
        EXPECT_THROW(align_sequences("MKV", "MKV", mode, -1, 1), std::invalid_argument);
        EXPECT_THROW(align_sequences("MKV", "MKV", mode, 10, -1), std::invalid_argument);
        EXPECT_THROW(align_sequences("MKV", "", mode, -1, 1), std::invalid_argument);
    }
}

TEST(AlignToReference, NegativeGapCostThrows) {
    AnnotationSet set;
    set.AddReference(reference("crambin", crambin_sequence()));
    OEChem::OEGraphMol mol = headerless_crambin();
    AlignmentOptions options;
    options.gap_extend = -1;
    EXPECT_THROW(align_to_reference(set, "crambin", mol, "A", options), std::invalid_argument);
    EXPECT_FALSE(set.HasSequenceMap("crambin", "A"));
}

} // namespace vallis::chem::annotation
