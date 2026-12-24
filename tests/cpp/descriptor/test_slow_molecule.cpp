#include "vallis/chem/descriptor/column_request.h"
#include "vallis/chem/descriptor/compute_context.h"
#include "vallis/chem/descriptor/source.h"

#include <gtest/gtest.h>
#include <oechem.h>

#include <chrono>
#include <fstream>
#include <string>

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

} // namespace

TEST(SlowMolecule, RDKitSourceFinishes) {
    expect_ring_count_within_limit(RDKitSource(), "RingCount");
}

TEST(SlowMolecule, MordredSourceFinishes) {
    expect_ring_count_within_limit(MordredSource(), "nRing");
}

} // namespace vallis::chem::descriptor::test
