#include <gtest/gtest.h>

#include "vallis/chem/detail/sequence/align.h"
#include "vallis/chem/detail/sequence/matrices.h"
#include "vallis/chem/detail/sequence/residue_codes.h"

#include <oechem.h>

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using namespace vallis::chem::detail::sequence;

namespace {

/// The sequence of a FASTA file with a single record.
std::string read_fasta_sequence(const std::string& file_name) {
    std::ifstream in(std::string(VALLIS_SEQUENCE_TEST_DATA_DIR) + "/" + file_name);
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

/// Read a file from tests/data; OEChem picks the format from the extension.
void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_SEQUENCE_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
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

/// Named here because testing::Test::Run hides Run inside a test's body.
using Runs = std::vector<Run>;

/// The settings of annotation's semi-global mode: the ends of `a` are free.
AlignOptions free_a_ends() {
    AlignOptions options;
    options.end_gaps = EndGapCosts{{0, 0}, {0, 0}, {10, 1}, {10, 1}};
    return options;
}

/// Identity scoring of 1 and -1 with one internal gap cost.
AlignOptions identity_scoring(GapCost internal) {
    AlignOptions options;
    options.matrix = Matrix::MATCH_MISMATCH;
    options.internal = internal;
    return options;
}

char run_letter(RunKind kind) {
    switch (kind) {
        case RunKind::MATCH:
            return 'M';
        case RunKind::A_ONLY:
            return 'A';
        default:
            return 'B';
    }
}

/// An alignment as `a_begin:a_end:b_begin:b_end:runs`, the form of the reference table.
std::string text(const Alignment& alignment) {
    std::ostringstream out;
    out << alignment.a_begin << ':' << alignment.a_end << ':' << alignment.b_begin << ':'
        << alignment.b_end << ':';
    for (const Run& run : alignment.runs) {
        out << run_letter(run.kind) << run.length;
    }
    return out.str();
}

std::vector<std::string> texts(const std::vector<Alignment>& alignments) {
    std::vector<std::string> result;
    result.reserve(alignments.size());
    for (const Alignment& alignment : alignments) {
        result.push_back(text(alignment));
    }
    return result;
}

/// A run's kind, its first positions in `a` and `b` (1-based, -1 for none) and its length.
using PlacedRun = std::tuple<RunKind, int, int, int>;

std::vector<PlacedRun> placed_runs(const Alignment& alignment) {
    std::vector<PlacedRun> placed;
    int a = static_cast<int>(alignment.a_begin) + 1;
    int b = static_cast<int>(alignment.b_begin) + 1;
    for (const Run& run : alignment.runs) {
        const int length = static_cast<int>(run.length);
        const bool in_a = run.kind != RunKind::B_ONLY;
        const bool in_b = run.kind != RunKind::A_ONLY;
        placed.emplace_back(run.kind, in_a ? a : -1, in_b ? b : -1, length);
        a += in_a ? length : 0;
        b += in_b ? length : 0;
    }
    return placed;
}

std::vector<std::string> split(const std::string& line, char separator) {
    std::vector<std::string> fields;
    std::istringstream in(line);
    for (std::string field; std::getline(in, field, separator);) {
        fields.push_back(field);
    }
    return fields;
}

std::vector<std::string> sorted(std::vector<std::string> values) {
    std::sort(values.begin(), values.end());
    return values;
}

/// One row of alignment_reference.tsv.
struct ReferenceRow {
    std::string case_id;
    AlignOptions options;
    std::string a;
    std::string b;
    double score = 0.0;
    std::size_t n_optimal = 0;
    std::vector<std::string> alignments;
};

ReferenceRow parse_reference_row(const std::map<std::string, std::string>& fields) {
    const std::map<std::string, Matrix> matrices = {{"BLOSUM62", Matrix::BLOSUM62},
                                                    {"BLOSUM80", Matrix::BLOSUM80},
                                                    {"PAM30", Matrix::PAM30},
                                                    {"PAM70", Matrix::PAM70},
                                                    {"MATCH_MISMATCH", Matrix::MATCH_MISMATCH}};
    const std::map<std::string, AlignMode> modes = {{"GLOBAL", AlignMode::GLOBAL},
                                                    {"LOCAL", AlignMode::LOCAL}};
    ReferenceRow row;
    row.case_id = fields.at("case_id");
    row.options.mode = modes.at(fields.at("mode"));
    row.options.matrix = matrices.at(fields.at("matrix"));
    row.options.match = std::stod(fields.at("match"));
    row.options.mismatch = std::stod(fields.at("mismatch"));
    row.options.internal = {std::stod(fields.at("open")), std::stod(fields.at("extend"))};
    if (fields.at("end_gaps") != "none") {
        std::vector<double> costs;
        for (const std::string& cost : split(fields.at("end_gaps"), ',')) {
            costs.push_back(std::stod(cost));
        }
        row.options.end_gaps = EndGapCosts{{costs.at(0), costs.at(1)},
                                           {costs.at(2), costs.at(3)},
                                           {costs.at(4), costs.at(5)},
                                           {costs.at(6), costs.at(7)}};
    }
    if (fields.at("wildcard") != "none") {
        row.options.wildcard = fields.at("wildcard").at(0);
    }
    row.a = fields.at("a");
    row.b = fields.at("b");
    row.score = std::stod(fields.at("score"));
    row.n_optimal = std::stoul(fields.at("n_optimal"));
    if (fields.at("alignments") != "none") {
        row.alignments = split(fields.at("alignments"), '|');
    }
    return row;
}

std::vector<ReferenceRow> read_reference() {
    std::ifstream in(std::string(VALLIS_SEQUENCE_TEST_DATA_DIR) +
                     "/sequence/alignment_reference.tsv");
    std::vector<std::string> columns;
    std::vector<ReferenceRow> rows;
    for (std::string line; std::getline(in, line);) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        const std::vector<std::string> cells = split(line, '\t');
        if (columns.empty()) {
            columns = cells;
            continue;
        }
        std::map<std::string, std::string> fields;
        for (std::size_t k = 0; k < columns.size(); ++k) {
            fields[columns[k]] = cells.at(k);
        }
        rows.push_back(parse_reference_row(fields));
    }
    return rows;
}

} // namespace

TEST(Align, MatchesBiopythonReference) {
    const std::vector<ReferenceRow> rows = read_reference();
    ASSERT_EQ(rows.size(), 216u);
    for (const ReferenceRow& row : rows) {
        SCOPED_TRACE(row.case_id);
        AlignOptions options = row.options;
        const std::vector<Alignment> first = align(row.a, row.b, options);
        if (row.n_optimal == 0) {
            EXPECT_TRUE(first.empty());
            continue;
        }
        ASSERT_EQ(first.size(), 1u);
        EXPECT_DOUBLE_EQ(first.front().score, row.score);
        EXPECT_NE(std::find(row.alignments.begin(), row.alignments.end(), text(first.front())),
                  row.alignments.end())
            << text(first.front());
        if (row.n_optimal <= 50) {
            options.max_alignments = 1000;
            const std::vector<Alignment> all = align(row.a, row.b, options);
            // Sorted lists rather than sets, so that a repeated alignment is a failure.
            EXPECT_EQ(sorted(texts(all)), sorted(row.alignments));
            ASSERT_FALSE(all.empty());
            EXPECT_EQ(all.front(), first.front());
            for (const Alignment& alignment : all) {
                EXPECT_DOUBLE_EQ(alignment.score, row.score);
            }
        }
    }
}

TEST(Align, SemiGlobalSettingKeepsAnnotationResults) {
    const Alignment r = align("AAAAMKVLAT", "MKVLAT", free_a_ends()).front();
    EXPECT_EQ(r.runs, (Runs{{RunKind::A_ONLY, 4}, {RunKind::MATCH, 6}}));
}

TEST(Align, TiesPreferGapInB) {
    const Alignment r = align("AA", "A", free_a_ends()).front();
    EXPECT_EQ(r.runs, (Runs{{RunKind::MATCH, 1}, {RunKind::A_ONLY, 1}}));
}

TEST(Align, AffineGapCost) {
    // BLOSUM62 diagonal M5 K5 V4 L4 G6 H8 E5 W11 = 48, minus 10 + 1 for the 2-residue gap.
    EXPECT_DOUBLE_EQ(align("MKVLATGHEW", "MKVLGHEW", AlignOptions{}).front().score, 37.0);
    AlignOptions halves;
    halves.internal = {2.5, 0.5};
    EXPECT_DOUBLE_EQ(align("MKVLATGHEW", "MKVLGHEW", halves).front().score, 45.0);
}

TEST(Align, EachEndGapCostAppliesToItsOwnEnd) {
    // M5 K5 = 10, minus open + 1 * extend of the end the two extra residues hang over.
    AlignOptions options;
    options.end_gaps = EndGapCosts{{2, 0.5}, {3, 0.5}, {4, 0.5}, {5, 0.5}};
    EXPECT_DOUBLE_EQ(align("AAMK", "MK", options).front().score, 7.5);
    EXPECT_DOUBLE_EQ(align("MKAA", "MK", options).front().score, 6.5);
    EXPECT_DOUBLE_EQ(align("MK", "AAMK", options).front().score, 5.5);
    EXPECT_DOUBLE_EQ(align("MK", "MKAA", options).front().score, 4.5);
}

TEST(Align, CoOptimalEnumeration) {
    // "AA" against "A" has two alignments of score 0.
    AlignOptions options = identity_scoring({1, 1});
    options.max_alignments = 5;
    const std::vector<Alignment> r = align("AA", "A", options);
    ASSERT_EQ(r.size(), 2u);
    // A match is preferred at the last step.
    EXPECT_EQ(r[0].runs, (Runs{{RunKind::A_ONLY, 1}, {RunKind::MATCH, 1}}));
    EXPECT_EQ(r[1].runs, (Runs{{RunKind::MATCH, 1}, {RunKind::A_ONLY, 1}}));
    EXPECT_DOUBLE_EQ(r[0].score, 0.0);
    EXPECT_DOUBLE_EQ(r[1].score, 0.0);
}

TEST(Align, CoOptimalAlignmentsFollowTheStepOrder) {
    // The three last steps tie: a mismatch of -2 costs as much as two gaps of 1.
    AlignOptions options = identity_scoring({1, 1});
    options.mismatch = -2.0;
    options.max_alignments = 100;
    EXPECT_EQ(texts(align("A", "C", options)),
              (std::vector<std::string>{"0:1:0:1:M1", "0:1:0:1:B1A1", "0:1:0:1:A1B1"}));
    options.max_alignments = 2;
    EXPECT_EQ(texts(align("A", "C", options)),
              (std::vector<std::string>{"0:1:0:1:M1", "0:1:0:1:B1A1"}));
}

TEST(Align, FreeTrailingEndsStartAtTheFirstBestEndCell) {
    AlignOptions options = free_a_ends();
    options.max_alignments = 5;
    EXPECT_EQ(texts(align("AAA", "A", options)),
              (std::vector<std::string>{"0:3:0:1:M1A2", "0:3:0:1:A1M1A1", "0:3:0:1:A2M1"}));

    // The end cells are (1, 2) and (2, 1): the smaller end in `a` comes first.
    options = identity_scoring({10, 1});
    options.end_gaps = EndGapCosts{{0, 0}, {0, 0}, {0, 0}, {0, 0}};
    options.max_alignments = 5;
    EXPECT_EQ(texts(align("MK", "KM", options)),
              (std::vector<std::string>{"0:2:0:2:B1M1A1", "0:2:0:2:A1M1B1"}));

    // Without end settings the ends are ordinary gaps, even where gaps cost nothing, and only
    // the step order applies.
    options = AlignOptions{};
    options.internal = {0, 0};
    EXPECT_EQ(text(align("AA", "A", options).front()), "0:2:0:1:A1M1");
}

TEST(Align, LocalEndCellsAreOrderedByAThenB) {
    AlignOptions options = identity_scoring({10, 1});
    options.mode = AlignMode::LOCAL;
    options.max_alignments = 10;
    EXPECT_EQ(texts(align("MKCD", "CDMK", options)),
              (std::vector<std::string>{"0:2:2:4:M2", "2:4:0:2:M2"}));
    EXPECT_EQ(texts(align("MK", "MKMK", options)),
              (std::vector<std::string>{"0:2:0:2:M2", "0:2:2:4:M2"}));
}

TEST(Align, LocalAlignmentsHaveNoZeroScoringEnds) {
    AlignOptions options = identity_scoring({10, 1});
    options.mode = AlignMode::LOCAL;
    options.max_alignments = 10;
    // M/M then W/A sums to 0, so the alignment starts after them.
    EXPECT_EQ(texts(align("MWMKV", "MAMKV", options)), (std::vector<std::string>{"2:5:2:5:M3"}));
    // The best score 2 is reached before D/E and C/C bring the sum back to 2.
    EXPECT_EQ(texts(align("MKDC", "MKEC", options)), (std::vector<std::string>{"0:2:0:2:M2"}));
    options.wildcard = 'X';
    EXPECT_EQ(texts(align("XMKX", "XMKX", options)), (std::vector<std::string>{"1:3:1:3:M2"}));
}

TEST(Align, EnumerationStopsAtMaxAlignments) {
    // Far more co-optimal alignments than could ever be listed, each 3,000 columns long.
    AlignOptions options = identity_scoring({1, 1});
    options.max_alignments = 3;
    const std::vector<Alignment> r = align(std::string(3000, 'A'), std::string(1500, 'A'), options);
    EXPECT_EQ(texts(r),
              (std::vector<std::string>{"0:3000:0:1500:A1500M1500", "0:3000:0:1500:A1499M1A1M1499",
                                        "0:3000:0:1500:A1498M1A2M1499"}));
}

TEST(Align, WildcardScoresZero) {
    AlignOptions options = identity_scoring({10, 1});
    options.wildcard = 'X';
    EXPECT_DOUBLE_EQ(align("MKX", "MKV", options).front().score, 2.0);
    EXPECT_DOUBLE_EQ(align("MKV", "MKX", options).front().score, 2.0);
    EXPECT_DOUBLE_EQ(align("MKX", "MKX", options).front().score, 2.0);
    // The rule holds for the NCBI matrices too: M5 K5, and W/W no longer scores 11.
    options.matrix = Matrix::BLOSUM62;
    options.wildcard = 'W';
    EXPECT_DOUBLE_EQ(align("MKW", "MKW", options).front().score, 10.0);
}

TEST(Align, LocalWithNoPositiveScoreIsEmpty) {
    AlignOptions options = identity_scoring({10, 1});
    options.mode = AlignMode::LOCAL;
    EXPECT_TRUE(align("AAAA", "WWWW", options).empty());
}

TEST(Align, EmptyInputIsEmpty) {
    EXPECT_TRUE(align("", "MK", {}).empty());
    EXPECT_TRUE(align("MK", "", {}).empty());
    EXPECT_TRUE(align("", "", {}).empty());
}

TEST(Align, InvalidOptionsThrow) {
    constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();
    constexpr double INFINITE = std::numeric_limits<double>::infinity();
    const EndGapCosts free_ends{{0, 0}, {0, 0}, {0, 0}, {0, 0}};
    const std::vector<std::function<void(AlignOptions&)>> edits = {
        [](AlignOptions& o) { o.max_alignments = 0; },
        [](AlignOptions& o) { o.internal.open = -1; },
        [](AlignOptions& o) { o.internal.extend = NOT_A_NUMBER; },
        [](AlignOptions& o) { o.match = INFINITE; },
        [](AlignOptions& o) { o.mismatch = NOT_A_NUMBER; },
        [&](AlignOptions& o) { o.end_gaps.emplace(free_ends).a_leading.open = -1; },
        [&](AlignOptions& o) { o.end_gaps.emplace(free_ends).a_trailing.extend = -1; },
        [&](AlignOptions& o) { o.end_gaps.emplace(free_ends).b_leading.open = INFINITE; },
        [&](AlignOptions& o) { o.end_gaps.emplace(free_ends).b_trailing.extend = -1; },
    };
    for (std::size_t k = 0; k < edits.size(); ++k) {
        for (const AlignMode mode : {AlignMode::GLOBAL, AlignMode::LOCAL}) {
            AlignOptions options;
            options.mode = mode;
            edits[k](options);
            EXPECT_THROW(align("MK", "MK", options), std::invalid_argument) << k;
            // Options are checked before the sequences.
            EXPECT_THROW(align("", "", options), std::invalid_argument) << k;
        }
    }
}

TEST(Align, ScoresBeyondTheRangeOfADoubleThrow) {
    AlignOptions options = identity_scoring({10, 1});
    options.match = std::numeric_limits<double>::max();
    EXPECT_THROW(align("MK", "MK", options), std::invalid_argument);
}

TEST(Align, LongSequencesComplete) {
    // Every letter scores highest against itself, so `a` against itself is the sum of the
    // BLOSUM62 diagonal: A4 R5 N6 D6 C9 Q5 E5 G6 H8 I4 L4 K5 M5 F6 P7 S4 T5 W11 Y7 V4 = 116
    // per repeat, 250 repeats = 29,000. `b` has X for 50 of the A's. A/X scores 0, the most
    // that X scores against any residue, so each costs exactly 4 and no gapped alignment does
    // better: 29,000 - 50 * 4 = 28,800.
    std::string a;
    for (int k = 0; k < 250; ++k) {
        a += "ARNDCQEGHILKMFPSTWYV";
    }
    std::string b = a;
    for (std::size_t position = 0; position < b.size(); position += 100) {
        ASSERT_EQ(b[position], 'A');
        b[position] = 'X';
    }
    const std::vector<Alignment> r = align(a, b, AlignOptions{});
    ASSERT_EQ(r.size(), 1u);
    EXPECT_DOUBLE_EQ(r.front().score, 28800.0);
    EXPECT_EQ(text(r.front()), "0:5000:0:5000:M5000");
}

TEST(Align, IdenticalSequencesGiveOneMatchRun) {
    const std::vector<Alignment> r = align("MKVLAT", "MKVLAT", free_a_ends());
    ASSERT_EQ(r.size(), 1u);
    EXPECT_EQ(r[0].runs, (Runs{{RunKind::MATCH, 6}}));
}

TEST(Align, FragmentInsideALongSequenceCostsNoEndGaps) {
    const Alignment r = align("AAAAAAAAAAMKVLATWWWWWWWW", "MKVLAT", free_a_ends()).front();
    EXPECT_EQ(placed_runs(r), (std::vector<PlacedRun>{{RunKind::A_ONLY, 1, -1, 10},
                                                      {RunKind::MATCH, 11, 1, 6},
                                                      {RunKind::A_ONLY, 17, -1, 8}}));
}

TEST(Align, InternalDeletionAndInsertion) {
    const Alignment deletion = align("MKVLATGHEW", "MKVLGHEW", free_a_ends()).front();
    EXPECT_EQ(placed_runs(deletion), (std::vector<PlacedRun>{{RunKind::MATCH, 1, 1, 4},
                                                             {RunKind::A_ONLY, 5, -1, 2},
                                                             {RunKind::MATCH, 7, 5, 4}}));
    const Alignment insertion = align("MKVLGHEW", "MKVLPPPGHEW", free_a_ends()).front();
    EXPECT_EQ(placed_runs(insertion), (std::vector<PlacedRun>{{RunKind::MATCH, 1, 1, 4},
                                                              {RunKind::B_ONLY, -1, 5, 3},
                                                              {RunKind::MATCH, 5, 8, 4}}));
}

TEST(Align, AffineGapScoreIsOpenPlusExtend) {
    const std::string b = "MKVLGHEW";
    int matches = 0;
    for (const char letter : b) {
        matches += matrix_score(Matrix::BLOSUM62, letter, letter);
    }
    EXPECT_DOUBLE_EQ(align("MKVLATGHEW", b, free_a_ends()).front().score, matches - (10 + 1));
}

TEST(Align, TiesBreakDeterministically) {
    const Alignment r = align("AA", "A", free_a_ends()).front();
    EXPECT_EQ(placed_runs(r),
              (std::vector<PlacedRun>{{RunKind::MATCH, 1, 1, 1}, {RunKind::A_ONLY, 2, -1, 1}}));
}

TEST(Align, GapTiesPreferAnAOnlyPredecessor) {
    // Gap open 1 is cheaper than extend 2, so at the last cell a B_ONLY step after an A_ONLY
    // step (score 5) ties with one after a B_ONLY step (5). The step order takes A_ONLY first.
    AlignOptions options;
    options.internal = {1, 2};
    const Alignment r = align("CW", "WCAA", options).front();
    EXPECT_DOUBLE_EQ(r.score, 5.0);
    EXPECT_EQ(placed_runs(r), (std::vector<PlacedRun>{{RunKind::B_ONLY, -1, 1, 1},
                                                      {RunKind::MATCH, 1, 2, 1},
                                                      {RunKind::B_ONLY, -1, 3, 1},
                                                      {RunKind::A_ONLY, 2, -1, 1},
                                                      {RunKind::B_ONLY, -1, 4, 1}}));
}

TEST(Align, UnsetEndGapsCostAsInternalGaps) {
    const Alignment semi = align("AAAAMKVLAT", "MKVLAT", free_a_ends()).front();
    const Alignment global = align("AAAAMKVLAT", "MKVLAT", AlignOptions{}).front();
    EXPECT_DOUBLE_EQ(semi.score - global.score, 10 + 3 * 1);
    EXPECT_EQ(text(semi), "0:10:0:6:A4M6");
    EXPECT_EQ(text(global), "0:10:0:6:A4M6");
}

TEST(Align, UnknownLettersScoreAsX) {
    const std::vector<Alignment> r = align("MKX", "MKJ", free_a_ends());
    ASSERT_EQ(r.size(), 1u);
    EXPECT_EQ(r[0].runs, (Runs{{RunKind::MATCH, 3}}));
}

TEST(Align, MproChainInsideP0DTD1) {
    const std::string reference = read_fasta_sequence("sequences/P0DTD1.fasta");
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const std::string construct = chain_sequence(mol, "A");
    ASSERT_EQ(construct.size(), 306u);
    const Alignment r = align(reference, construct, free_a_ends()).front();
    std::vector<PlacedRun> matches;
    for (const PlacedRun& run : placed_runs(r)) {
        if (std::get<0>(run) == RunKind::MATCH) {
            matches.push_back(run);
        }
    }
    EXPECT_EQ(matches, (std::vector<PlacedRun>{{RunKind::MATCH, 3264, 1, 306}}));
}

TEST(Align, OptionAndResultTypesCompareByValue) {
    EXPECT_EQ(AlignOptions{}, AlignOptions{});
    EXPECT_FALSE(free_a_ends() == AlignOptions{});
    AlignOptions wildcard;
    wildcard.wildcard = 'X';
    EXPECT_FALSE(wildcard == AlignOptions{});
    const Alignment alignment = align("MK", "MK", {}).front();
    Alignment other = alignment;
    EXPECT_EQ(alignment, other);
    other.runs.front().length = 1;
    EXPECT_FALSE(alignment == other);
}
