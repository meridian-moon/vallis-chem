#include <gtest/gtest.h>

#include "aligner.h"
#include "annotation_test_helpers.h"
#include "blosum62_fixture.h"
#include "residue_codes.h"
#include "vallis/chem/annotation/sequence.h"

#include <oechem.h>

#include <array>
#include <fstream>
#include <sstream>
#include <string>

using namespace vallis::chem::annotation;

namespace {

/// The sequence of a FASTA file with a single record.
std::string read_fasta_sequence(const std::string& file_name) {
    std::ifstream in(std::string(VALLIS_ANNOTATION_TEST_DATA_DIR) + "/" + file_name);
    std::string line;
    std::string sequence;
    int records = 0;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] == '>') {
            ++records;
        } else {
            sequence += line;
        }
    }
    EXPECT_EQ(records, 1);
    return sequence;
}

/// The one-letter sequence of the polymer residues of one chain.
std::string chain_sequence(OEChem::OEMolBase& mol, const std::string& chain_id) {
    std::string sequence;
    int last_number = 0;
    char last_insertion_code = '\0';
    bool first = true;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
        if (residue.IsHetAtom() || residue.GetChainID() != chain_id[0]) {
            continue;
        }
        if (first || residue.GetResidueNumber() != last_number ||
            residue.GetInsertCode() != last_insertion_code) {
            sequence += one_letter_code(residue.GetName(), {});
            last_number = static_cast<int>(residue.GetResidueNumber());
            last_insertion_code = residue.GetInsertCode();
            first = false;
        }
    }
    return sequence;
}

} // namespace

TEST(Aligner, IdenticalSequencesGiveOneMatchRun) {
    auto r = align_semi_global("MKVLAT", "MKVLAT", 10, 1);
    ASSERT_EQ(r.runs.size(), 1u);
    EXPECT_EQ(r.runs[0].type, RunType::MATCH);
    EXPECT_EQ(r.runs[0].length, 6);
}

TEST(Aligner, ConstructInsideALongReferenceCostsNoEndGaps) {
    auto r = align_semi_global("AAAAAAAAAAMKVLATWWWWWWWW", "MKVLAT", 10, 1);
    ASSERT_EQ(r.runs.size(), 3u);
    EXPECT_EQ(r.runs[0].type, RunType::REFERENCE_ONLY);
    EXPECT_EQ(r.runs[0].length, 10);
    EXPECT_EQ(r.runs[0].reference_begin, 1);
    EXPECT_EQ(r.runs[0].construct_begin, -1);
    EXPECT_EQ(r.runs[1].type, RunType::MATCH);
    EXPECT_EQ(r.runs[1].reference_begin, 11);
    EXPECT_EQ(r.runs[1].construct_begin, 1);
    EXPECT_EQ(r.runs[1].length, 6);
    EXPECT_EQ(r.runs[2].type, RunType::REFERENCE_ONLY);
    EXPECT_EQ(r.runs[2].reference_begin, 17);
    EXPECT_EQ(r.runs[2].length, 8);
}

TEST(Aligner, InternalDeletionAndInsertion) {
    auto deletion = align_semi_global("MKVLATGHEW", "MKVLGHEW", 10, 1);
    ASSERT_EQ(deletion.runs.size(), 3u);
    EXPECT_EQ(deletion.runs[0].type, RunType::MATCH);
    EXPECT_EQ(deletion.runs[0].length, 4);
    EXPECT_EQ(deletion.runs[1].type, RunType::REFERENCE_ONLY);
    EXPECT_EQ(deletion.runs[1].reference_begin, 5);
    EXPECT_EQ(deletion.runs[1].length, 2);
    EXPECT_EQ(deletion.runs[2].type, RunType::MATCH);
    EXPECT_EQ(deletion.runs[2].reference_begin, 7);
    EXPECT_EQ(deletion.runs[2].construct_begin, 5);
    EXPECT_EQ(deletion.runs[2].length, 4);

    auto insertion = align_semi_global("MKVLGHEW", "MKVLPPPGHEW", 10, 1);
    ASSERT_EQ(insertion.runs.size(), 3u);
    EXPECT_EQ(insertion.runs[1].type, RunType::CONSTRUCT_ONLY);
    EXPECT_EQ(insertion.runs[1].construct_begin, 5);
    EXPECT_EQ(insertion.runs[1].reference_begin, -1);
    EXPECT_EQ(insertion.runs[1].length, 3);
    EXPECT_EQ(insertion.runs[2].reference_begin, 5);
    EXPECT_EQ(insertion.runs[2].construct_begin, 8);
}

TEST(Aligner, AffineGapScoreIsOpenPlusExtend) {
    const std::string construct = "MKVLGHEW";
    int matches = 0;
    for (const char c : construct) {
        matches += blosum62_score(c, c);
    }
    auto r = align_semi_global("MKVLATGHEW", construct, 10, 1);
    EXPECT_EQ(r.score, matches - (10 + 1));
}

TEST(Aligner, TiesBreakDeterministically) {
    auto r = align_semi_global("AA", "A", 10, 1);
    ASSERT_EQ(r.runs.size(), 2u);
    EXPECT_EQ(r.runs[0].type, RunType::MATCH);
    EXPECT_EQ(r.runs[0].reference_begin, 1);
    EXPECT_EQ(r.runs[0].construct_begin, 1);
    EXPECT_EQ(r.runs[1].type, RunType::REFERENCE_ONLY);
    EXPECT_EQ(r.runs[1].reference_begin, 2);
}

TEST(Aligner, ConstructGapTiesPreferReferenceGapPredecessor) {
    // Gap open 1 is cheaper than extend 2, so at the last cell a construct gap reached
    // from a reference gap (score 5) ties with one extended from a construct gap (5).
    // The stated tie order takes the reference gap before the construct gap.
    auto r = align_semi_global("CW", "WCAA", 1, 2, false);
    EXPECT_EQ(r.score, 5);
    ASSERT_EQ(r.runs.size(), 5u);
    const std::array<vallis::chem::annotation::Run, 5> expected = {
        {{RunType::CONSTRUCT_ONLY, -1, 1, 1},
         {RunType::MATCH, 1, 2, 1},
         {RunType::CONSTRUCT_ONLY, -1, 3, 1},
         {RunType::REFERENCE_ONLY, 2, -1, 1},
         {RunType::CONSTRUCT_ONLY, -1, 4, 1}}};
    for (std::size_t k = 0; k < r.runs.size(); ++k) {
        EXPECT_EQ(r.runs[k].type, expected[k].type) << k;
        EXPECT_EQ(r.runs[k].reference_begin, expected[k].reference_begin) << k;
        EXPECT_EQ(r.runs[k].construct_begin, expected[k].construct_begin) << k;
        EXPECT_EQ(r.runs[k].length, expected[k].length) << k;
    }
}

TEST(Aligner, GlobalModeChargesReferenceEndGaps) {
    auto semi = align_semi_global("AAAAMKVLAT", "MKVLAT", 10, 1, true);
    auto global = align_semi_global("AAAAMKVLAT", "MKVLAT", 10, 1, false);
    EXPECT_EQ(semi.score - global.score, 10 + 3 * 1);
    // Both modes report the four leading reference residues as one run; only the score differs.
    for (const auto* result : {&semi, &global}) {
        ASSERT_EQ(result->runs.size(), 2u);
        EXPECT_EQ(result->runs[0].type, RunType::REFERENCE_ONLY);
        EXPECT_EQ(result->runs[0].reference_begin, 1);
        EXPECT_EQ(result->runs[0].construct_begin, -1);
        EXPECT_EQ(result->runs[0].length, 4);
        EXPECT_EQ(result->runs[1].type, RunType::MATCH);
        EXPECT_EQ(result->runs[1].reference_begin, 5);
        EXPECT_EQ(result->runs[1].construct_begin, 1);
        EXPECT_EQ(result->runs[1].length, 6);
    }
    EXPECT_EQ(align_sequences("AAAAMKVLAT", "MKVLAT", AlignmentMode::GLOBAL).size(), 2u);
    EXPECT_EQ(align_sequences("AAAAMKVLAT", "MKVLAT").size(), 2u);
}

TEST(Aligner, LeadingAndTrailingConstructGapsAreReported) {
    // End gaps on the construct cost as internal gaps in both modes.
    for (const bool free_ends : {true, false}) {
        const auto r = align_semi_global("MKVLAT", "HHMKVLATHH", 10, 1, free_ends);
        ASSERT_EQ(r.runs.size(), 3u) << free_ends;
        EXPECT_EQ(r.runs[0].type, RunType::CONSTRUCT_ONLY);
        EXPECT_EQ(r.runs[0].reference_begin, -1);
        EXPECT_EQ(r.runs[0].construct_begin, 1);
        EXPECT_EQ(r.runs[0].length, 2);
        EXPECT_EQ(r.runs[1].type, RunType::MATCH);
        EXPECT_EQ(r.runs[1].reference_begin, 1);
        EXPECT_EQ(r.runs[1].construct_begin, 3);
        EXPECT_EQ(r.runs[1].length, 6);
        EXPECT_EQ(r.runs[2].type, RunType::CONSTRUCT_ONLY);
        EXPECT_EQ(r.runs[2].reference_begin, -1);
        EXPECT_EQ(r.runs[2].construct_begin, 9);
        EXPECT_EQ(r.runs[2].length, 2);
    }
}

TEST(Aligner, Blosum62MatchesTheNcbiMatrix) {
    const std::string_view symbols = blosum62_fixture::SYMBOLS;
    ASSERT_EQ(symbols.size(), 24u);
    for (std::size_t i = 0; i < symbols.size(); ++i) {
        for (std::size_t j = 0; j < symbols.size(); ++j) {
            EXPECT_EQ(blosum62_score(symbols[i], symbols[j]), blosum62_fixture::MATRIX[i][j])
                << symbols[i] << symbols[j];
        }
    }
}

TEST(Aligner, UnknownLettersScoreAsX) {
    EXPECT_EQ(blosum62_score('J', 'X'), blosum62_score('X', 'X'));
    EXPECT_EQ(blosum62_score('W', 'W'), 11);
    auto r = align_semi_global("MKX", "MKJ", 10, 1);
    ASSERT_EQ(r.runs.size(), 1u);
    EXPECT_EQ(r.runs[0].type, RunType::MATCH);
    EXPECT_EQ(r.runs[0].length, 3);
}

TEST(Aligner, MatrixIsSymmetric) {
    const std::string symbols = "ARNDCQEGHILKMFPSTWYVBZX*";
    for (const char a : symbols) {
        for (const char b : symbols) {
            EXPECT_EQ(blosum62_score(a, b), blosum62_score(b, a)) << a << b;
        }
    }
}

TEST(Aligner, EmptyConstructIsOneReferenceRun) {
    auto r = align_semi_global("MKV", "", 10, 1);
    ASSERT_EQ(r.runs.size(), 1u);
    EXPECT_EQ(r.runs[0].type, RunType::REFERENCE_ONLY);
    EXPECT_EQ(r.runs[0].length, 3);
    EXPECT_EQ(r.score, 0);
}

TEST(Aligner, MproChainInsideP0DTD1) {
    const std::string reference = read_fasta_sequence("sequences/P0DTD1.fasta");
    OEChem::OEGraphMol mol;
    vallis::chem::annotation::test::read_test_molecule(mol, "6LU7.pdb");
    const std::string construct = chain_sequence(mol, "A");
    ASSERT_EQ(construct.size(), 306u);
    auto r = align_semi_global(reference, construct, 10, 1);
    int match_runs = 0;
    for (const vallis::chem::annotation::Run& run : r.runs) {
        if (run.type == RunType::MATCH) {
            ++match_runs;
            EXPECT_EQ(run.length, 306);
            EXPECT_EQ(run.reference_begin, 3264);
            EXPECT_EQ(run.construct_begin, 1);
        }
    }
    EXPECT_EQ(match_runs, 1);
}
