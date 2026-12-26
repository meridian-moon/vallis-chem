#include <gtest/gtest.h>

#include "vallis/chem/build.h"
#include "vallis/chem/fingerprint/count_batch64.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/topological_torsion.h"
#include "vallis/chem/io/mol_range.h"
#include "vallis/chem/io/read.h"

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint::test {
namespace {

constexpr std::array<const char*, 5> SMILES{"CC(=O)Nc1ccc(O)cc1", "CCO", "c1ccc2ccccc2c1",
                                            "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O",
                                            "OC(=O)CCC(N)C(=O)O"};

OEChem::OEGraphMol molecule(const std::string& smiles) {
    OEChem::OEGraphMol mol;
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("cannot parse " + smiles);
    }
    return mol;
}

fingerprint::Spec counted_spec(
    std::uint64_t size_bits = std::numeric_limits<std::uint64_t>::max()) {
    fingerprint::Spec spec;
    spec.size_bits = size_bits;
    spec.value_type = ValueType::COUNTED;
    spec.source_name = "unit-test";
    spec.source_type = "count64";
    spec.source_version = "1";
    spec.parameters = "size=" + std::to_string(size_bits);
    return spec;
}

CountFingerprint64 count_fp(std::vector<std::uint64_t> indices, std::vector<std::uint32_t> counts) {
    return {counted_spec(), std::move(indices), std::move(counts)};
}

// An index that a 32-bit column would truncate to 5.
constexpr std::uint64_t WIDE_INDEX = (std::uint64_t{1} << 32) + 5;

/// Option sets covering every option that changes the spec or that the unfolded form
/// ignores. Count simulation is on by default.
std::vector<TopologicalTorsionOptions> option_sets() {
    std::vector<TopologicalTorsionOptions> sets(5);
    sets[1].count_simulation = false;
    sets[2].torsion_atom_count = 3;
    sets[2].use_chirality = true;
    sets[3].num_bits = 512;
    sets[3].count_bounds = {1u, 3u};
    sets[4].torsion_atom_count = 7;
    return sets;
}

} // namespace

TEST(CountBatch64Test, BuildsRowsFromTopologicalTorsionCounts) {
    std::vector<CountFingerprint64> fingerprints;
    fingerprints.reserve(SMILES.size());
    for (const char* smiles : SMILES) {
        fingerprints.push_back(topological_torsion_sparse_count(molecule(smiles)));
    }

    const auto batch = CountBatch64::FromFingerprints(fingerprints);

    ASSERT_EQ(batch.Size(), fingerprints.size());
    EXPECT_EQ(batch.Spec(), fingerprints.front().Spec());
    EXPECT_EQ(batch.SizeBits(), fingerprints.front().SizeBits());
    std::uint64_t offset = 0;
    for (std::size_t row = 0; row < fingerprints.size(); ++row) {
        const auto& fp = fingerprints[row];
        ASSERT_EQ(batch.RowEntryCount(row), fp.NonzeroCount());
        EXPECT_EQ(batch.RowOffset(row), offset);
        EXPECT_TRUE(std::equal(fp.Indices().begin(), fp.Indices().end(), batch.RowIndices(row)));
        EXPECT_TRUE(std::equal(fp.Counts().begin(), fp.Counts().end(), batch.RowCounts(row)));
        offset += fp.NonzeroCount();
    }
    EXPECT_EQ(batch.RowOffset(batch.Size()), offset);
    EXPECT_EQ(batch.EntryCount(), offset);
    EXPECT_EQ(batch.IndexData(), batch.Indices().data());
    EXPECT_EQ(batch.CountData(), batch.Counts().data());
    // The identifiers need the 64-bit type: a default torsion code uses 36 bits.
    EXPECT_GT(*std::max_element(batch.Indices().begin(), batch.Indices().end()),
              std::numeric_limits<std::uint32_t>::max());
}

TEST(CountBatch64Test, EmptyBatchKeepsSpecAndSingleZeroOffset) {
    const CountBatch64 batch(counted_spec(256));

    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.SizeBits(), 256u);
    EXPECT_EQ(batch.EntryCount(), 0u);
    EXPECT_EQ(batch.RowOffset(0), 0u);
    EXPECT_EQ(batch.RowOffsets(), std::vector<std::uint64_t>({0u}));
    EXPECT_TRUE(batch.Indices().empty());
    EXPECT_TRUE(batch.Counts().empty());
    EXPECT_EQ(batch.IndexData(), nullptr);
    EXPECT_EQ(batch.CountData(), nullptr);
    EXPECT_EQ(batch.IndexDataAddress(), 0u);
    EXPECT_NE(batch.RowOffsetData(), nullptr);
    EXPECT_NE(batch.RowOffsetDataAddress(), 0u);
}

TEST(CountBatch64Test, EmptyFromFingerprintsReturnsDefaultBatch) {
    const auto batch = CountBatch64::FromFingerprints({});

    EXPECT_EQ(batch, CountBatch64());
    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.SizeBits(), 0u);
    EXPECT_EQ(batch.RowOffset(0), 0u);
}

TEST(CountBatch64Test, RejectsInvalidOrMismatchedCountFingerprints) {
    CountBatch64 batch(counted_spec());
    batch.Append(count_fp({WIDE_INDEX}, {2u}));

    EXPECT_THROW(batch.Append(CountFingerprint64(counted_spec(64), {1u}, {2u}), "bad", 9),
                 std::invalid_argument);
    EXPECT_EQ(batch.Size(), 1u);
    EXPECT_EQ(batch.RecordIndices(), std::vector<std::uint64_t>({0u}));

    CountBatch64 zero_width(counted_spec(0));
    EXPECT_THROW(zero_width.Append(CountFingerprint64(counted_spec(0))), std::invalid_argument);

    auto binary = counted_spec();
    binary.value_type = ValueType::BINARY;
    EXPECT_THROW(static_cast<void>(CountBatch64{binary}), std::invalid_argument);
}

TEST(CountBatch64Test, RowAccessRejectsOutOfRangeRows) {
    const auto batch = CountBatch64::FromFingerprints({count_fp({1u}, {2u})});

    EXPECT_THROW(static_cast<void>(batch.RowOffset(2)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(batch.RowEntryCount(1)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(batch.RowIndices(1)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(batch.RowCounts(1)), std::out_of_range);
}

TEST(CountBatch64Test, CopiesShareStorageUntilOneIsModified) {
    CountBatch64 original(counted_spec());
    original.Append(count_fp({WIDE_INDEX}, {2u}), "first", 3);
    CountBatch64 copy = original;
    EXPECT_EQ(copy.IndexData(), original.IndexData());
    EXPECT_EQ(copy, original);

    copy.Append(count_fp({}, {}), "copy only", 4);
    EXPECT_NE(copy.RowOffsetData(), original.RowOffsetData());
    EXPECT_NE(copy, original);
    EXPECT_EQ(original.Size(), 1u);
    EXPECT_EQ(original.Titles(), std::vector<std::string>({"first"}));
    EXPECT_EQ(copy.Titles(), std::vector<std::string>({"first", "copy only"}));
    EXPECT_EQ(copy.RecordIndices(), std::vector<std::uint64_t>({3u, 4u}));

    CountBatch64 target = std::move(copy);
    EXPECT_EQ(target.Size(), 2u);
    // A moved-from batch reads as empty.
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_EQ(copy.Size(), 0u);
    EXPECT_THROW((void)copy.RowEntryCount(0), std::out_of_range);
    EXPECT_THROW((void)copy.RowIndices(0), std::out_of_range);
}

TEST(CountBatch64Test, EqualityComparesEveryColumn) {
    const auto build = [](std::uint64_t index, std::uint32_t count, const char* title,
                          std::uint64_t record) {
        CountBatch64 batch(counted_spec());
        batch.Append(count_fp({index}, {count}), title, record);
        return batch;
    };
    const auto reference = build(WIDE_INDEX, 2, "a", 0);
    EXPECT_EQ(build(WIDE_INDEX, 2, "a", 0), reference);
    EXPECT_NE(build(5, 2, "a", 0), reference);
    EXPECT_NE(build(WIDE_INDEX, 3, "a", 0), reference);
    EXPECT_NE(build(WIDE_INDEX, 2, "b", 0), reference);
    EXPECT_NE(build(WIDE_INDEX, 2, "a", 1), reference);
}

TEST(CountBatch64Test, ArrowRoundTripKeepsSixtyFourBitIndices) {
    constexpr std::uint64_t largest = std::numeric_limits<std::uint64_t>::max() - 1;
    CountBatch64 batch(counted_spec());
    batch.Append(count_fp({5u, WIDE_INDEX, largest}, {1u, 2u, 4000000000u}), "wide", 10);
    batch.Append(count_fp({}, {}), "", 12);
    batch.Append(count_fp({WIDE_INDEX}, {7u}), "last", 13);

    const auto back = CountBatch64::FromArrow(batch.ToArrow());

    EXPECT_EQ(back, batch);
    EXPECT_EQ(back.Indices(), std::vector<std::uint64_t>({5u, WIDE_INDEX, largest, WIDE_INDEX}));
    EXPECT_EQ(back.Counts(), std::vector<std::uint32_t>({1u, 2u, 4000000000u, 7u}));
}

TEST(CountBatch64Test, SpecMatchesTheFreeFunctionForEveryOptionSet) {
    for (const auto& options : option_sets()) {
        const TopologicalTorsionGenerator generator{options};
        SCOPED_TRACE(generator.SparseCount64Spec().parameters);
        for (const char* smiles : SMILES) {
            const auto mol = molecule(smiles);
            const auto fp = topological_torsion_sparse_count(mol, options);
            EXPECT_EQ(generator.SparseCount64Spec(), fp.Spec());
            EXPECT_EQ(generator.SparseCount64(mol), fp);
        }
    }
}

TEST(CountBatch64Test, FromReaderMatchesFromFingerprints) {
    const std::string path = ::testing::TempDir() + "vallis_count_batch64_from_reader.smi";
    constexpr std::size_t records = 40;
    {
        std::ofstream out(path);
        for (std::size_t i = 0; i < records; ++i) {
            out << SMILES[i % SMILES.size()] << " mol" << i << '\n';
        }
    }
    BuildOptions build;
    build.threads = 4;
    build.chunk_size = 7;

    for (const auto& options : option_sets()) {
        const TopologicalTorsionGenerator generator{options};
        SCOPED_TRACE(generator.SparseCount64Spec().parameters);
        std::vector<CountFingerprint64> fingerprints;
        std::vector<std::string> titles;
        for (auto& mol : io::read(path)) {
            fingerprints.push_back(topological_torsion_sparse_count(mol, options));
            titles.emplace_back(mol.GetTitle());
        }
        ASSERT_EQ(fingerprints.size(), records);
        const auto expected = CountBatch64::FromFingerprints(fingerprints);

        const auto batch = CountBatch64::FromReader(io::read(path), generator, build);

        EXPECT_EQ(batch.Spec(), expected.Spec());
        EXPECT_EQ(batch.Indices(), expected.Indices());
        EXPECT_EQ(batch.Counts(), expected.Counts());
        EXPECT_EQ(batch.RowOffsets(), expected.RowOffsets());
        EXPECT_EQ(batch.Titles(), titles);
        EXPECT_EQ(batch.RecordIndices(), expected.RecordIndices());
    }
}

} // namespace vallis::chem::fingerprint::test
