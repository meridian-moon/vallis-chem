#include <gtest/gtest.h>

#include "vallis/chem/fingerprint/batch.h"

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::fingerprint::test {
namespace {

fingerprint::Spec binary_spec(std::uint64_t size_bits) {
    fingerprint::Spec spec;
    spec.size_bits = size_bits;
    spec.value_type = ValueType::Binary;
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

} // namespace vallis::chem::fingerprint::test
