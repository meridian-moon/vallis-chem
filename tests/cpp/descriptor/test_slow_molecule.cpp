#include "vallis/chem/descriptor/column_request.h"
#include "vallis/chem/descriptor/compute_context.h"
#include "vallis/chem/descriptor/source.h"

#include <gtest/gtest.h>
#include <oechem.h>

#include <chrono>
#include <cstddef>
#include <fstream>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {

namespace {

// The Mordred row takes 6 to 7 s in a Debug build, most of it in the Chi subgraph
// search, so a Debug build gets room for a loaded machine.
#ifdef NDEBUG
constexpr std::chrono::seconds TIME_LIMIT{10};
#else
constexpr std::chrono::seconds TIME_LIMIT{30};
#endif

// CHEMBL439119, a fullerene fused to two pyrrolidinium rings: 66 of its 84 heavy
// atoms form one ring system.
void read_slow_molecule(OEChem::OEGraphMol& mol) {
    std::ifstream input(VALLIS_DESCRIPTOR_TEST_DATA_DIR "/chembl439119.smi");
    std::string smiles;
    ASSERT_TRUE(input >> smiles);
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, smiles));
    ASSERT_EQ(OEChem::OECount(mol, OEChem::OEIsHeavy()), 84u);
}

// The limit is checked only after Compute returns. The ctest TIMEOUT of this
// executable stops a computation that does not return.
void expect_ring_count_within_limit(const Source& source, const std::string& ring_count_column) {
    OEChem::OEGraphMol mol;
    ASSERT_NO_FATAL_FAILURE(read_slow_molecule(mol));
    ComputeContext context(mol);

    const auto start = std::chrono::steady_clock::now();
    const auto row = source.Compute(mol, context, ColumnRequest::All());
    const auto elapsed = std::chrono::steady_clock::now() - start;

    EXPECT_EQ(row.Schema().Size(), source.Schema()->Size());
    EXPECT_LT(elapsed, TIME_LIMIT);
    EXPECT_EQ(row.Int(ring_count_column), 34); // 14 five-membered and 20 six-membered rings
}

// [n]Cycloparaphenylene, a macrocycle of n para-linked benzene rings. Each benzene offers
// two equal ways around it, so the ring set has 2^n macrocycles besides the n benzenes.
std::string cycloparaphenylene_smiles(int benzenes) {
    std::string smiles = "c1%90ccc(cc1)";
    for (int index = 2; index < benzenes; ++index) {
        smiles += "-c1ccc(cc1)";
    }
    return smiles + "-c1ccc%90cc1";
}

Row columns_within_limit(const Source& source, const std::vector<std::string>& columns) {
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(OEChem::OESmilesToMol(mol, cycloparaphenylene_smiles(14)));
    ComputeContext context(mol);
    std::vector<std::size_t> indices;
    indices.reserve(columns.size());
    for (const auto& column : columns) {
        indices.push_back(source.Schema()->IndexOf(column));
    }

    const auto start = std::chrono::steady_clock::now();
    auto row = source.Compute(mol, context, ColumnRequest::Subset(indices));
    EXPECT_LT(std::chrono::steady_clock::now() - start, TIME_LIMIT);
    return row;
}

} // namespace

TEST(SlowMolecule, RDKitSourceFinishes) {
    expect_ring_count_within_limit(RDKitSource(), "RingCount");
}

TEST(SlowMolecule, MordredSourceFinishes) {
    expect_ring_count_within_limit(MordredSource(), "nRing");
}

TEST(SlowMolecule, RDKitCountsManyEqualRings) {
    const auto row = columns_within_limit(RDKitSource(), {"RingCount"});
    EXPECT_EQ(row.Int("RingCount"), 16'398); // 14 benzenes and 2^14 macrocycles
}

TEST(SlowMolecule, MordredCountsManyEqualRings) {
    const auto row = columns_within_limit(MordredSource(), {"nRing", "nFRing", "nG12FRing"});
    EXPECT_EQ(row.Int("nRing"), 16'398);
    EXPECT_EQ(row.Int("nFRing"), 1); // All of them form one fused system.
    EXPECT_EQ(row.Int("nG12FRing"), 1);
}

// Every heavy atom is in a ring, so the framework is the 6 carbon atoms of each C6H4 unit.
TEST(SlowMolecule, MordredFindsTheFrameworkOfManyEqualRings) {
    const auto row = columns_within_limit(MordredSource(), {"fMF"});
    EXPECT_DOUBLE_EQ(row.Float("fMF"), 0.6);
}

} // namespace vallis::chem::descriptor::test
