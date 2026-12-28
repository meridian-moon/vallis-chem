#include <gtest/gtest.h>

#include "vallis/chem/fingerprint/batch.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::fingerprint::test {
namespace {

fingerprint::Spec binary_spec(std::uint64_t size_bits) {
    fingerprint::Spec spec;
    spec.size_bits = size_bits;
    spec.value_type = ValueType::BINARY;
    spec.source_name = "unit-test";
    spec.source_type = "dense";
    spec.source_version = "1";
    spec.parameters = "size=" + std::to_string(size_bits);
    return spec;
}
} // namespace

TEST(BatchTest, BuildsContiguousRowsFromFingerprints) {
    auto spec = binary_spec(128);
    auto a = fingerprint::Fingerprint(spec);
    a.SetBit(0);
    a.SetBit(64);
    auto b = fingerprint::Fingerprint(spec);
    b.SetBit(1);
    b.SetBit(65);
    b.SetBit(127);

    Batch batch = Batch::FromFingerprints({a, b});

    EXPECT_EQ(batch.Spec(), spec);
    EXPECT_EQ(batch.Size(), 2u);
    EXPECT_EQ(batch.SizeBits(), 128u);
    EXPECT_EQ(batch.WordsPerFingerprint(), 2u);
    EXPECT_EQ(batch.WordCount(), 4u);
    EXPECT_EQ(batch.PopCount(0), 2u);
    EXPECT_EQ(batch.PopCount(1), 3u);
    EXPECT_EQ(batch.RowWords(0)[0], a.Words()[0]);
    EXPECT_EQ(batch.RowWords(0)[1], a.Words()[1]);
    EXPECT_EQ(batch.RowWords(1)[0], b.Words()[0]);
    EXPECT_EQ(batch.RowWords(1)[1], b.Words()[1]);
    EXPECT_EQ(batch.RowWords(1), batch.WordData() + 2);
    EXPECT_EQ(batch.PopCounts(), (std::vector<std::uint32_t>{2u, 3u}));
}

TEST(BatchTest, AppendsToExplicitSpecEmptyBatch) {
    auto spec = binary_spec(128);
    fingerprint::Fingerprint fp(spec);
    fp.SetBit(7);
    fp.SetBit(70);
    Batch batch(spec);

    batch.Append(fp);

    EXPECT_EQ(batch.Size(), 1u);
    EXPECT_EQ(batch.WordsPerFingerprint(), 2u);
    EXPECT_EQ(batch.WordCount(), 2u);
    EXPECT_EQ(batch.PopCount(0), 2u);
    EXPECT_EQ(batch.RowWords(0)[0], fp.Words()[0]);
    EXPECT_EQ(batch.RowWords(0)[1], fp.Words()[1]);
}

TEST(BatchTest, EmptyBatchKeepsSpecAndHasNoRows) {
    auto spec = binary_spec(256);

    Batch batch(spec);

    EXPECT_EQ(batch.Spec(), spec);
    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.SizeBits(), 256u);
    EXPECT_EQ(batch.WordsPerFingerprint(), 4u);
    EXPECT_EQ(batch.WordCount(), 0u);
    EXPECT_TRUE(batch.Words().empty());
    EXPECT_TRUE(batch.PopCounts().empty());
}

TEST(BatchTest, ExplicitZeroBitEmptyBatchIsAllowed) {
    auto spec = binary_spec(0);

    Batch batch(spec);

    EXPECT_EQ(batch.Spec(), spec);
    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.SizeBits(), 0u);
    EXPECT_EQ(batch.WordsPerFingerprint(), 0u);
    EXPECT_EQ(batch.WordCount(), 0u);
}

TEST(BatchTest, EmptyFromFingerprintsReturnsDefaultBatch) {
    Batch batch = Batch::FromFingerprints({});

    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.SizeBits(), 0u);
    EXPECT_EQ(batch.WordsPerFingerprint(), 0u);
    EXPECT_EQ(batch.WordCount(), 0u);
    EXPECT_TRUE(batch.Words().empty());
    EXPECT_TRUE(batch.PopCounts().empty());
}

TEST(BatchTest, AppendRejectsZeroWidthFingerprints) {
    auto spec = binary_spec(0);
    fingerprint::Fingerprint fp(spec);
    Batch batch(spec);

    EXPECT_THROW(batch.Append(fp), std::invalid_argument);
    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.WordCount(), 0u);
    EXPECT_TRUE(batch.PopCounts().empty());
}

TEST(BatchTest, FromFingerprintsRejectsZeroWidthFingerprints) {
    fingerprint::Fingerprint fp(binary_spec(0));

    EXPECT_THROW(Batch::FromFingerprints({fp}), std::invalid_argument);
}

TEST(BatchTest, AppendRejectsMismatchedSpecs) {
    Batch batch(binary_spec(64));
    fingerprint::Fingerprint mismatched(binary_spec(128));

    EXPECT_THROW(batch.Append(mismatched), std::invalid_argument);
}

TEST(BatchTest, AppendRejectsMetadataMismatchWithSameBitSize) {
    auto spec = binary_spec(64);
    auto mismatched_spec = spec;
    mismatched_spec.source_version = "2";
    Batch batch(spec);
    fingerprint::Fingerprint mismatched(mismatched_spec);

    EXPECT_THROW(batch.Append(mismatched), std::invalid_argument);
}

TEST(BatchTest, FromFingerprintsRejectsMismatchedSpecs) {
    auto a = fingerprint::Fingerprint(binary_spec(64));
    auto b = fingerprint::Fingerprint(binary_spec(128));

    EXPECT_THROW(Batch::FromFingerprints({a, b}), std::invalid_argument);
}

TEST(BatchTest, FromFingerprintsRejectsMetadataMismatchWithSameBitSize) {
    auto spec = binary_spec(64);
    auto mismatched_spec = spec;
    mismatched_spec.parameters = "different";
    auto a = fingerprint::Fingerprint(spec);
    auto b = fingerprint::Fingerprint(mismatched_spec);

    EXPECT_THROW(Batch::FromFingerprints({a, b}), std::invalid_argument);
}

TEST(BatchTest, RowAccessRejectsOutOfRangeRows) {
    Batch empty(binary_spec(64));
    Batch batch = Batch::FromFingerprints({fingerprint::Fingerprint(binary_spec(64))});

    EXPECT_THROW(static_cast<void>(empty.RowWords(0)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(empty.PopCount(0)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(batch.RowWords(1)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(batch.PopCount(1)), std::out_of_range);
}

TEST(BatchTest, PointerHelpersExposeEmptyAndNonEmptyStorage) {
    Batch empty(binary_spec(64));

    EXPECT_EQ(empty.WordData(), nullptr);
    EXPECT_EQ(empty.PopCountData(), nullptr);
    EXPECT_EQ(empty.WordDataAddress(), 0u);
    EXPECT_EQ(empty.PopCountDataAddress(), 0u);

    fingerprint::Fingerprint fp(binary_spec(64));
    fp.SetBit(3);
    Batch batch = Batch::FromFingerprints({fp});

    EXPECT_EQ(batch.WordData(), batch.Words().data());
    EXPECT_EQ(batch.PopCountData(), batch.PopCounts().data());
    EXPECT_EQ(batch.WordDataAddress(), reinterpret_cast<std::uintptr_t>(batch.WordData()));
    EXPECT_EQ(batch.PopCountDataAddress(), reinterpret_cast<std::uintptr_t>(batch.PopCountData()));
}

TEST(BatchTest, TakeKeepsIdentityOrderAndRepeats) {
    const auto spec = binary_spec(128);
    std::vector<fingerprint::Fingerprint> rows;
    Batch batch(spec);
    const std::vector<std::string> titles{"first", "", "third"};
    const std::vector<std::uint64_t> records{4u, 7u, 9u};
    for (std::size_t row = 0; row < titles.size(); ++row) {
        fingerprint::Fingerprint fp(spec);
        fp.SetBit(row);
        fp.SetBit(64 + 2 * row);
        if (row == 1) {
            fp.SetBit(127);
        }
        rows.push_back(fp);
        batch.Append(fp, titles[row], records[row]);
    }
    const Batch before = batch;

    const Batch taken = batch.Take({2, 0, 2, 1});

    Batch expected(spec);
    for (const std::size_t row : {2u, 0u, 2u, 1u}) {
        expected.Append(rows[row], titles[row], records[row]);
    }
    EXPECT_EQ(taken, expected);
    EXPECT_EQ(taken.PopCounts(), (std::vector<std::uint32_t>{2u, 2u, 2u, 3u}));
    EXPECT_EQ(taken.Titles(), (std::vector<std::string>{"third", "first", "third", ""}));
    EXPECT_EQ(taken.RecordIndices(), (std::vector<std::uint64_t>{9u, 4u, 9u, 7u}));
    EXPECT_EQ(batch, before);
}

TEST(BatchTest, TakeOfNoRowsKeepsTheSpec) {
    const auto spec = binary_spec(128);
    const Batch empty(spec);
    EXPECT_EQ(empty.Take({}), empty);
    EXPECT_EQ(Batch::FromFingerprints({fingerprint::Fingerprint(spec)}).Take({}), empty);
    EXPECT_EQ(Batch().Take({}), Batch());

    // The result is a batch like any other: it takes further rows.
    Batch taken = empty.Take({});
    taken.Append(fingerprint::Fingerprint(spec), "added", 3);
    EXPECT_EQ(taken.Titles(), std::vector<std::string>{"added"});
    EXPECT_TRUE(empty.Titles().empty());
}

TEST(BatchTest, TakeRefusesAnIndexOutOfRange) {
    const auto message = [](const Batch& batch, const std::vector<std::size_t>& indices) {
        try {
            static_cast<void>(batch.Take(indices));
        } catch (const std::out_of_range& error) {
            return std::string(error.what());
        }
        return std::string("no exception");
    };
    const auto spec = binary_spec(64);
    const Batch batch =
        Batch::FromFingerprints({fingerprint::Fingerprint(spec), fingerprint::Fingerprint(spec)});

    EXPECT_EQ(message(batch, {1, 5, 9}), "Batch index 5 is out of range for 2 rows.");
    EXPECT_EQ(message(batch, {2}), "Batch index 2 is out of range for 2 rows.");
    EXPECT_EQ(message(Batch(spec), {0}), "Batch index 0 is out of range for 0 rows.");
    const std::size_t largest = std::numeric_limits<std::size_t>::max();
    EXPECT_EQ(message(batch, {largest}),
              "Batch index " + std::to_string(largest) + " is out of range for 2 rows.");
}

} // namespace vallis::chem::fingerprint::test
