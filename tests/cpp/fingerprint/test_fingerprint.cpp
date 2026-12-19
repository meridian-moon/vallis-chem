#include <gtest/gtest.h>

#include "vallis/chem/fingerprint/fingerprint.h"

#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint::test {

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

fingerprint::Spec counted_spec(std::uint64_t size_bits) {
    auto spec = binary_spec(size_bits);
    spec.value_type = ValueType::COUNTED;
    return spec;
}

TEST(FingerprintTest, DenseWordCountReturnsExpectedStorageWidth) {
    EXPECT_EQ(dense_word_count(0), 0u);
    EXPECT_EQ(dense_word_count(1), 1u);
    EXPECT_EQ(dense_word_count(64), 1u);
    EXPECT_EQ(dense_word_count(65), 2u);
    EXPECT_EQ(dense_word_count(128), 2u);
}

TEST(FingerprintTest, InitializesZeroWordsForBoundarySizes) {
    const std::vector<std::pair<std::uint64_t, std::size_t>> cases = {
        {0, 0}, {1, 1}, {64, 1}, {65, 2}, {128, 2},
    };

    for (const auto& [size_bits, word_count] : cases) {
        fingerprint::Fingerprint fingerprint(binary_spec(size_bits));

        EXPECT_EQ(fingerprint.SizeBits(), size_bits);
        EXPECT_EQ(fingerprint.WordCount(), word_count);
        EXPECT_EQ(fingerprint.Words().size(), word_count);
        for (const auto word : fingerprint.Words()) {
            EXPECT_EQ(word, 0ULL);
        }
    }
}

TEST(FingerprintTest, DefaultConstructsAsEmptyBinaryFingerprint) {
    const fingerprint::Fingerprint fingerprint;

    EXPECT_EQ(fingerprint.SizeBits(), 0u);
    EXPECT_EQ(fingerprint.WordCount(), 0u);
    EXPECT_EQ(fingerprint.CountOnBits(), 0u);
    EXPECT_EQ(fingerprint.WordData(), nullptr);
}

TEST(FingerprintTest, SetsTestsAndClearsBitsAcrossWordBoundaries) {
    fingerprint::Fingerprint fingerprint(binary_spec(130));

    fingerprint.SetBit(0);
    fingerprint.SetBit(63);
    fingerprint.SetBit(64);
    fingerprint.SetBit(129);

    EXPECT_TRUE(fingerprint.TestBit(0));
    EXPECT_TRUE(fingerprint.TestBit(63));
    EXPECT_TRUE(fingerprint.TestBit(64));
    EXPECT_TRUE(fingerprint.TestBit(129));
    EXPECT_FALSE(fingerprint.TestBit(1));
    EXPECT_FALSE(fingerprint.TestBit(128));

    EXPECT_EQ(fingerprint.Words()[0], (1ULL << 0) | (1ULL << 63));
    EXPECT_EQ(fingerprint.Words()[1], 1ULL);
    EXPECT_EQ(fingerprint.Words()[2], 1ULL << 1);

    fingerprint.ClearBit(63);
    fingerprint.ClearBit(64);

    EXPECT_TRUE(fingerprint.TestBit(0));
    EXPECT_FALSE(fingerprint.TestBit(63));
    EXPECT_FALSE(fingerprint.TestBit(64));
    EXPECT_TRUE(fingerprint.TestBit(129));
}

TEST(FingerprintTest, BitOperationsRejectOutOfRangeIndexes) {
    fingerprint::Fingerprint empty(binary_spec(0));
    fingerprint::Fingerprint fingerprint(binary_spec(3));

    EXPECT_THROW(empty.SetBit(0), std::out_of_range);
    EXPECT_THROW(empty.ClearBit(0), std::out_of_range);
    EXPECT_THROW(empty.TestBit(0), std::out_of_range);
    EXPECT_THROW(fingerprint.SetBit(3), std::out_of_range);
    EXPECT_THROW(fingerprint.ClearBit(3), std::out_of_range);
    EXPECT_THROW(fingerprint.TestBit(3), std::out_of_range);
}

TEST(FingerprintTest, WordAccessRejectsOutOfRangeIndexes) {
    fingerprint::Fingerprint fingerprint(binary_spec(65));

    EXPECT_THROW(static_cast<void>(fingerprint.Word(2)), std::out_of_range);
    EXPECT_THROW(fingerprint.SetWord(2, 0ULL), std::out_of_range);
}

TEST(FingerprintTest, ConstructorValidatesWordCount) {
    EXPECT_THROW(fingerprint::Fingerprint(binary_spec(65), std::vector<std::uint64_t>{0ULL}),
                 std::invalid_argument);
    EXPECT_THROW(
        fingerprint::Fingerprint(binary_spec(65), std::vector<std::uint64_t>{0ULL, 0ULL, 0ULL}),
        std::invalid_argument);

    EXPECT_NO_THROW(
        fingerprint::Fingerprint(binary_spec(65), std::vector<std::uint64_t>{0ULL, 0ULL}));
}

TEST(FingerprintTest, ConstructorsRejectCountedSpecs) {
    EXPECT_THROW(fingerprint::Fingerprint(counted_spec(64)), std::invalid_argument);
    EXPECT_THROW(fingerprint::Fingerprint(counted_spec(64), std::vector<std::uint64_t>{0ULL}),
                 std::invalid_argument);
}

TEST(FingerprintTest, MasksUnusedHighBitsInFinalWord) {
    fingerprint::Fingerprint fingerprint(binary_spec(65), std::vector<std::uint64_t>{~0ULL, ~0ULL});

    EXPECT_EQ(fingerprint.Word(0), ~0ULL);
    EXPECT_EQ(fingerprint.Word(1), 1ULL);

    fingerprint.SetWord(1, ~0ULL);

    EXPECT_EQ(fingerprint.Word(1), 1ULL);
    EXPECT_EQ(fingerprint.Words()[1], 1ULL);
}

TEST(FingerprintTest, SetsAndReadsWordsWithFinalWordMasking) {
    fingerprint::Fingerprint fingerprint(binary_spec(130));

    fingerprint.SetWord(0, ~0ULL);
    fingerprint.SetWord(1, 0x1234ULL);
    fingerprint.SetWord(2, ~0ULL);

    EXPECT_EQ(fingerprint.Word(0), ~0ULL);
    EXPECT_EQ(fingerprint.Word(1), 0x1234ULL);
    EXPECT_EQ(fingerprint.Word(2), 0x3ULL);
}

TEST(FingerprintTest, CountsOnBits) {
    fingerprint::Fingerprint fingerprint(binary_spec(130));

    EXPECT_EQ(fingerprint.CountOnBits(), 0U);

    fingerprint.SetBit(0);
    fingerprint.SetBit(63);
    fingerprint.SetBit(64);
    fingerprint.SetBit(129);

    EXPECT_EQ(fingerprint.CountOnBits(), 4U);

    fingerprint.ClearBit(64);

    EXPECT_EQ(fingerprint.CountOnBits(), 3U);
}

TEST(FingerprintTest, CountOnBitsStaysStableForRepeatedBitMutations) {
    fingerprint::Fingerprint fingerprint(binary_spec(130));

    fingerprint.SetBit(64);
    fingerprint.SetBit(64);
    EXPECT_EQ(fingerprint.CountOnBits(), 1U);

    fingerprint.ClearBit(64);
    fingerprint.ClearBit(64);
    EXPECT_EQ(fingerprint.CountOnBits(), 0U);
}

TEST(FingerprintTest, SetWordUpdatesCachedPopcount) {
    fingerprint::Fingerprint fingerprint(binary_spec(130));

    fingerprint.SetWord(0, ~0ULL);
    EXPECT_EQ(fingerprint.CountOnBits(), 64U);

    fingerprint.SetWord(2, ~0ULL);
    EXPECT_EQ(fingerprint.Word(2), 0x3ULL);
    EXPECT_EQ(fingerprint.CountOnBits(), 66U);

    fingerprint.SetWord(0, 0ULL);
    EXPECT_EQ(fingerprint.CountOnBits(), 2U);
}

TEST(FingerprintTest, ComparesSpecsAndWordsForEquality) {
    fingerprint::Fingerprint first(binary_spec(65));
    fingerprint::Fingerprint same(binary_spec(65));
    fingerprint::Fingerprint different_size(binary_spec(64));

    auto different_metadata_spec = binary_spec(65);
    different_metadata_spec.source_version = "2";
    fingerprint::Fingerprint different_metadata(different_metadata_spec);

    first.SetBit(64);
    same.SetBit(64);

    EXPECT_EQ(first, same);
    EXPECT_NE(first, different_size);
    EXPECT_NE(first, different_metadata);

    same.ClearBit(64);
    EXPECT_NE(first, same);
}

TEST(FingerprintTest, IgnoresSourceTypeIdWhenMetadataIsAbsent) {
    auto first = binary_spec(65);
    auto second = binary_spec(65);

    first.has_source_type_id = false;
    second.has_source_type_id = false;
    first.source_type_id = 1;
    second.source_type_id = 2;

    EXPECT_EQ(first, second);

    first.has_source_type_id = true;
    second.has_source_type_id = true;

    EXPECT_NE(first, second);
}

} // namespace vallis::chem::fingerprint::test
