#include <gtest/gtest.h>

#include "allen_1987_examples.h"
#include "allen_1987_other_drawings.h"
#include "data/allen_1987.h"
#include "ligand/allen_matcher.h"
#include "ligand/working_copy.h"
#include "test_helpers.h"
#include "vallis/chem/health/context.h"

#include <oechem.h>

#include <array>
#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::health::test {

namespace {

// PrintToString stops after 32 container elements, which would hide most of a
// long failure list.
std::string join_lines(const std::vector<std::string>& lines) {
    std::string joined;
    for (const std::string& line : lines) {
        joined += line;
        joined += '\n';
    }
    return joined;
}

// Hand-written rows that exercise the matcher before any curated row exists.
// clang-format off
constexpr std::array<data::AllenRow, 4> TEST_ROWS{{
    {1, "test", "methyl ester C-O", "[CH3X4:1]-[OX2:2]-[CX3]=O", 1.448, 0.010, 200},
    {2, "test", "any C-O single bond", "[#6:1]-[#8:2]", 1.400, 0.020, 100},
    {3, "test", "aromatic C-C", "[c:1]:[c:2]", 1.384, 0.013, 3264},
    {4, "test", "sp3 C-C", "[#6X4:1]-[#6X4:2]", 1.530, 0.015, 1000},
}};
// clang-format on

data::RowSpan<data::AllenRow> test_rows() { return {TEST_ROWS.data(), TEST_ROWS.size()}; }

/// Parse SMILES and draw it as the working copy is drawn.
void smiles_molecule(OEChem::OEGraphMol& mol, const std::string& smiles) {
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, smiles)) << smiles;
    ligand::prepare_for_matching(mol);
}

const OEChem::OEBondBase* bond_between(const OEChem::OEMolBase& mol, unsigned int first,
                                       unsigned int second) {
    const OEChem::OEAtomBase* a = mol.GetAtom(OEChem::OEHasAtomIdx(first));
    const OEChem::OEAtomBase* b = mol.GetAtom(OEChem::OEHasAtomIdx(second));
    return a->GetBond(b);
}

/// The bond between the atoms mapped 1 and 2, or nullptr.
const OEChem::OEBondBase* mapped_bond(const OEChem::OEMolBase& mol) {
    const OEChem::OEAtomBase* first = nullptr;
    const OEChem::OEAtomBase* second = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atom->GetMapIdx() == 1) {
            first = atom;
        } else if (atom->GetMapIdx() == 2) {
            second = atom;
        }
    }
    return first != nullptr && second != nullptr ? first->GetBond(second) : nullptr;
}

int winning_row(const OEChem::OEMolBase& mol, const OEChem::OEBondBase* bond) {
    const auto rows = ligand::first_matching_rows(mol, {bond}, data::allen_rows());
    return rows.front() == nullptr ? 0 : rows.front()->row;
}

/// The row that wins for the mapped bond of a SMILES, with or without explicit hydrogens.
int winning_row_for(const std::string& smiles, bool explicit_hydrogens) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, smiles);
    if (explicit_hydrogens) {
        OEChem::OEAddExplicitHydrogens(mol);
    }
    const OEChem::OEBondBase* bond = mapped_bond(mol);
    if (bond == nullptr) {
        ADD_FAILURE() << smiles << " has no bond between atoms mapped 1 and 2";
        return -1;
    }
    return winning_row(mol, bond);
}

std::vector<int> row_numbers(const std::vector<ligand::BondMatch>& matches) {
    std::vector<int> numbers;
    numbers.reserve(matches.size());
    for (const ligand::BondMatch& match : matches) {
        numbers.push_back(match.row == nullptr ? 0 : match.row->row);
    }
    return numbers;
}

struct FixtureBonds {
    const char* file;
    std::size_t eligible;
    std::size_t attachment;
};

constexpr std::array<FixtureBonds, 5> FIXTURE_BONDS{{
    {"1A6M.pdb", 55, 0},
    {"1IEP.pdb", 82, 0},
    {"6LU7.pdb", 33, 3},
    {"1IGT.pdb", 238, 2},
    {"STI_ideal.sdf", 41, 0},
}};

} // namespace

TEST(FirstMatchingRows, FirstRowInFileOrderWins) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "COC(C)=O"); // methyl acetate: atoms 0 C, 1 O, 2 C, 3 C, 4 O
    const std::vector<const OEChem::OEBondBase*> bonds{
        bond_between(mol, 0, 1), bond_between(mol, 1, 2), bond_between(mol, 2, 3)};
    const auto rows = ligand::first_matching_rows(mol, bonds, test_rows());
    ASSERT_EQ(rows.size(), 3U);
    ASSERT_NE(rows[0], nullptr);
    EXPECT_EQ(rows[0]->row, 1); // CH3-O of the ester
    ASSERT_NE(rows[1], nullptr);
    EXPECT_EQ(rows[1]->row, 2);  // O-C(=O): row 1 needs CH3 on atom 1
    EXPECT_EQ(rows[2], nullptr); // C(sp3)-C(sp2): no row
}

TEST(FirstMatchingRows, EitherAtomOrderMatches) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "OC"); // the pattern names C first, the molecule O first
    const auto rows = ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, test_rows());
    ASSERT_NE(rows.front(), nullptr);
    EXPECT_EQ(rows.front()->row, 2);
}

TEST(FirstMatchingRows, ExplicitHydrogensDoNotChangeTheResult) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "COC(C)=O");
    OEChem::OEAddExplicitHydrogens(mol);
    const auto rows = ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, test_rows());
    ASSERT_NE(rows.front(), nullptr);
    EXPECT_EQ(rows.front()->row, 1);
}

TEST(FirstMatchingRows, LargeMoleculesAreNotCutOffByTheMatchLimit) {
    // OESubSearch stops at 1024 matches by default; a 1200-carbon chain has
    // 2398 ordered matches of the sp3 C-C row.
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, std::string(1200, 'C'));
    std::vector<const OEChem::OEBondBase*> bonds;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
        bonds.push_back(bond);
    }
    const auto rows = ligand::first_matching_rows(mol, bonds, test_rows());
    std::size_t matched = 0;
    for (const data::AllenRow* row : rows) {
        matched += row != nullptr && row->row == 4 ? 1U : 0U;
    }
    EXPECT_EQ(matched, 1199U);
}

TEST(FirstMatchingRows, InvalidSmartsThrows) {
    constexpr std::array<data::AllenRow, 1> BAD{{{9, "test", "broken", "[C:1", 1.5, 0.01, 1}}};
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "CC");
    EXPECT_THROW(ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, {BAD.data(), 1}),
                 std::logic_error);
}

TEST(FirstMatchingRows, InvalidSmartsThrowsEvenAfterEveryBondMatched) {
    // Every row is compiled before matching, so a broken row after the one
    // that matches still fails the call.
    constexpr std::array<data::AllenRow, 2> ROWS{{
        {1, "test", "any C-C", "[#6:1]-[#6:2]", 1.5, 0.01, 1},
        {9, "test", "broken", "[C:1", 1.5, 0.01, 1},
    }};
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "CC");
    EXPECT_THROW(
        ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, {ROWS.data(), ROWS.size()}),
        std::logic_error);
}

TEST(AllenMatcher, EligibleBondCountsOnFixtures) {
    for (const FixtureBonds& fixture : FIXTURE_BONDS) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        const auto matches = ligand::match_allen_rows(copy, test_rows());
        EXPECT_EQ(matches.size(), fixture.eligible);
        std::size_t attachment = 0;
        std::set<unsigned int> seen;
        unsigned int previous = 0;
        for (const ligand::BondMatch& match : matches) {
            const OEChem::OEAtomBase* a = match.bond->GetBgn();
            const OEChem::OEAtomBase* b = match.bond->GetEnd();
            EXPECT_FALSE(a->IsHydrogen() || b->IsHydrogen());
            EXPECT_FALSE(a->IsMetal() || b->IsMetal());
            EXPECT_TRUE(copy.IsSmallMoleculeAtom(a) || copy.IsSmallMoleculeAtom(b));
            attachment += copy.IsSmallMoleculeAtom(a) && copy.IsSmallMoleculeAtom(b) ? 0U : 1U;
            EXPECT_TRUE(seen.insert(match.bond->GetIdx()).second) << "bond listed twice";
            EXPECT_GE(match.bond->GetIdx(), previous) << "bonds out of index order";
            previous = match.bond->GetIdx();
        }
        EXPECT_EQ(attachment, fixture.attachment);
    }
}

TEST(AllenMatcher, DuplicateNamedAtomsAreNotEligible) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    const std::array<const char*, 3> names{"C1", "C1", "O1"};
    std::size_t i = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atom->SetName(names.at(i++));
    }
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_TRUE(ligand::match_allen_rows(copy, test_rows()).empty());
}

TEST(AllenMatcher, UnnamedAtomsAreEligible) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(row_numbers(ligand::match_allen_rows(copy, test_rows())), (std::vector<int>{4, 2}));
}

TEST(AllenMatcher, WorkingCopyMatchesTheFullMolecule) {
    const std::array<data::RowSpan<data::AllenRow>, 2> row_sets{test_rows(), data::allen_rows()};
    for (const FixtureBonds& fixture : FIXTURE_BONDS) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);

        // Copying a molecule renumbers its bonds when the input has index gaps
        // (1IGT does), so pair each original bond with its copy by order.
        OEChem::OEGraphMol full(mol);
        ASSERT_EQ(full.NumBonds(), mol.NumBonds());
        ligand::prepare_for_matching(full);
        std::vector<const OEChem::OEBondBase*> full_bonds(mol.GetMaxBondIdx(), nullptr);
        OESystem::OEIter<OEChem::OEBondBase> full_bond = full.GetBonds();
        for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond;
             ++bond, ++full_bond) {
            full_bonds[bond->GetIdx()] = full_bond;
        }
        for (const data::RowSpan<data::AllenRow>& rows : row_sets) {
            const auto matches = ligand::match_allen_rows(copy, rows);
            std::vector<const OEChem::OEBondBase*> same_bonds;
            same_bonds.reserve(matches.size());
            for (const ligand::BondMatch& match : matches) {
                same_bonds.push_back(full_bonds[match.bond->GetIdx()]);
            }
            const auto expected = ligand::first_matching_rows(full, same_bonds, rows);
            std::vector<int> expected_numbers;
            expected_numbers.reserve(expected.size());
            for (const data::AllenRow* row : expected) {
                expected_numbers.push_back(row == nullptr ? 0 : row->row);
            }
            EXPECT_EQ(row_numbers(matches), expected_numbers);
        }
    }
}

TEST(AllenRows, EveryUsableRowHasAnExampleInTableOrder) {
    const auto rows = data::allen_rows();
    ASSERT_EQ(rows.size(), ALLEN_EXAMPLES.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        EXPECT_EQ(rows.begin()[i].row, ALLEN_EXAMPLES.at(i).row);
    }
}

TEST(AllenRows, EveryUsableRowWinsForItsExample) {
    std::vector<std::string> failures;
    for (const AllenExample& example : ALLEN_EXAMPLES) {
        for (const bool explicit_hydrogens : {false, true}) {
            const int winner = winning_row_for(example.example_smiles, explicit_hydrogens);
            if (winner != example.row) {
                failures.push_back("row " + std::to_string(example.row) + " example " +
                                   example.example_smiles +
                                   (explicit_hydrogens ? " (explicit H)" : "") + ": won by row " +
                                   std::to_string(winner));
            }
        }
    }
    EXPECT_TRUE(failures.empty()) << join_lines(failures);
}

TEST(AllenRows, NegativeExamplesDoNotWin) {
    std::vector<std::string> failures;
    for (const AllenExample& example : ALLEN_EXAMPLES) {
        if (std::string(example.negative_smiles).empty()) {
            continue;
        }
        for (const bool explicit_hydrogens : {false, true}) {
            if (winning_row_for(example.negative_smiles, explicit_hydrogens) == example.row) {
                failures.push_back("row " + std::to_string(example.row) +
                                   " wins for its negative " + example.negative_smiles);
            }
        }
    }
    EXPECT_TRUE(failures.empty()) << join_lines(failures);
}

TEST(AllenRows, ChargeSeparatedDrawingsNameUsableRowsInTableOrder) {
    std::size_t next = 0;
    for (const AllenOtherDrawing& drawing : ALLEN_CHARGE_SEPARATED_EXAMPLES) {
        while (next < ALLEN_EXAMPLES.size() && ALLEN_EXAMPLES.at(next).row != drawing.row) {
            ++next;
        }
        ASSERT_LT(next, ALLEN_EXAMPLES.size())
            << "row " << drawing.row << " out of order or unusable";
        EXPECT_NE(std::string(drawing.smiles), ALLEN_EXAMPLES.at(next).example_smiles);
        ++next;
    }
}

TEST(AllenRows, EveryRedrawnRowWinsForTheOtherDrawing) {
    // Decision 14: a group drawn charge-separated or hypervalent gives the same
    // row. Examples the normalization redraws are tried in their normalized
    // drawing; examples drawn hypervalent are tried charge-separated.
    std::vector<std::pair<int, std::string>> drawings;
    for (const AllenExample& example : ALLEN_EXAMPLES) {
        OEChem::OEGraphMol as_written;
        ASSERT_TRUE(OEChem::OESmilesToMol(as_written, example.example_smiles));
        OEChem::OEGraphMol normalized(as_written);
        ligand::prepare_for_matching(normalized);
        OEChem::OEAssignAromaticFlags(as_written, OEChem::OEAroModel::OpenEye);
        const std::string redrawn = OEChem::OEMolToSmiles(normalized);
        if (redrawn != OEChem::OEMolToSmiles(as_written)) {
            drawings.emplace_back(example.row, redrawn);
        }
    }
    for (const AllenOtherDrawing& drawing : ALLEN_CHARGE_SEPARATED_EXAMPLES) {
        drawings.emplace_back(drawing.row, drawing.smiles);
    }
    std::vector<std::string> failures;
    for (const auto& [row, smiles] : drawings) {
        for (const bool explicit_hydrogens : {false, true}) {
            const int winner = winning_row_for(smiles, explicit_hydrogens);
            if (winner != row) {
                failures.push_back("row " + std::to_string(row) + " drawn " + smiles +
                                   (explicit_hydrogens ? " (explicit H)" : "") + ": won by row " +
                                   std::to_string(winner));
            }
        }
    }
    EXPECT_EQ(drawings.size(), 107U);
    EXPECT_TRUE(failures.empty()) << join_lines(failures);
}

TEST(AllenMatcher, FixtureMatchCountsWithTheCuratedTable) {
    // Counts measured when the table was finished; the commit that set them
    // lists every unmatched environment and why no row covers it.
    const std::array<std::size_t, FIXTURE_BONDS.size()> matched_counts{32, 38, 22, 142, 19};
    for (std::size_t i = 0; i < FIXTURE_BONDS.size(); ++i) {
        SCOPED_TRACE(FIXTURE_BONDS.at(i).file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, FIXTURE_BONDS.at(i).file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        std::size_t matched = 0;
        for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
            matched += match.row != nullptr ? 1U : 0U;
        }
        EXPECT_EQ(matched, matched_counts.at(i));
    }
}

} // namespace vallis::chem::health::test
