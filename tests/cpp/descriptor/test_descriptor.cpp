#include <gtest/gtest.h>

#include "vallis/chem/descriptor/row.h"

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {
namespace {

descriptor::Spec string_spec() {
    descriptor::Spec spec;
    spec.value_type = descriptor::ValueType::STRING;
    spec.source_name = "unit-test";
    spec.source_type = "descriptor";
    spec.source_version = "1";
    spec.parameters = "kind=string";
    return spec;
}

descriptor::Spec integer_spec() {
    auto spec = string_spec();
    spec.value_type = descriptor::ValueType::INTEGER;
    spec.parameters = "kind=integer";
    return spec;
}

descriptor::Spec float_spec() {
    auto spec = string_spec();
    spec.value_type = descriptor::ValueType::FLOAT;
    spec.parameters = "kind=float";
    return spec;
}

} // namespace

TEST(RowTest, AggregatesStringKeysIntoCanonicalCounts) {
    const auto descriptors =
        Row::FromStrings(string_spec(), {"beta", "alpha", "beta", "gamma", "alpha"});

    EXPECT_EQ(descriptors.ValueType(), descriptor::ValueType::STRING);
    EXPECT_EQ(descriptors.Size(), 3u);
    EXPECT_EQ(descriptors.TotalCount(), 5u);
    EXPECT_EQ(descriptors.StringKeys(), std::vector<std::string>({"alpha", "beta", "gamma"}));
    EXPECT_EQ(descriptors.Counts(), std::vector<std::uint32_t>({2u, 2u, 1u}));
    EXPECT_TRUE(descriptors.IntegerKeys().empty());
    EXPECT_TRUE(descriptors.FloatKeys().empty());
    EXPECT_NE(descriptors.CountData(), nullptr);
    EXPECT_NE(descriptors.CountDataAddress(), 0u);

    const auto empty = Row::FromStrings(string_spec(), {});
    EXPECT_EQ(empty.Size(), 0u);
    EXPECT_EQ(empty.TotalCount(), 0u);
    EXPECT_EQ(empty.CountData(), nullptr);
    EXPECT_EQ(empty.CountDataAddress(), 0u);
}

TEST(RowTest, StoresIntegerAndFloatKeys) {
    const Row integers(integer_spec(), std::vector<std::int64_t>{-2, 7, 11},
                       std::vector<std::uint32_t>{1u, 4u, 2u});
    EXPECT_EQ(integers.ValueType(), descriptor::ValueType::INTEGER);
    EXPECT_EQ(integers.IntegerKeys(), std::vector<std::int64_t>({-2, 7, 11}));
    EXPECT_EQ(integers.Counts(), std::vector<std::uint32_t>({1u, 4u, 2u}));
    EXPECT_EQ(integers.TotalCount(), 7u);
    ASSERT_NE(integers.IntegerKeyData(), nullptr);
    EXPECT_EQ(integers.IntegerKeyData()[0], -2);
    EXPECT_NE(integers.IntegerKeyDataAddress(), 0u);
    EXPECT_EQ(integers.FloatKeyData(), nullptr);
    EXPECT_EQ(integers.FloatKeyDataAddress(), 0u);

    const auto floats = Row::FromFloats(float_spec(), {2.5, 1.0, 2.5});
    EXPECT_EQ(floats.ValueType(), descriptor::ValueType::FLOAT);
    EXPECT_EQ(floats.FloatKeys(), std::vector<double>({1.0, 2.5}));
    EXPECT_EQ(floats.Counts(), std::vector<std::uint32_t>({1u, 2u}));
    EXPECT_EQ(floats.TotalCount(), 3u);
    ASSERT_NE(floats.FloatKeyData(), nullptr);
    EXPECT_EQ(floats.FloatKeyData()[0], 1.0);
    EXPECT_NE(floats.FloatKeyDataAddress(), 0u);
    EXPECT_EQ(floats.IntegerKeyData(), nullptr);
    EXPECT_EQ(floats.IntegerKeyDataAddress(), 0u);
}

TEST(RowTest, RejectsInvalidCanonicalStorage) {
    EXPECT_THROW(Row(string_spec(), std::vector<std::string>{"beta", "alpha"},
                     std::vector<std::uint32_t>{1u, 1u}),
                 std::invalid_argument);
    EXPECT_THROW(Row(string_spec(), std::vector<std::string>{"alpha", "alpha"},
                     std::vector<std::uint32_t>{1u, 2u}),
                 std::invalid_argument);
    EXPECT_THROW(
        Row(string_spec(), std::vector<std::string>{"alpha"}, std::vector<std::uint32_t>{0u}),
        std::invalid_argument);
    EXPECT_THROW(
        Row(string_spec(), std::vector<std::string>{"alpha"}, std::vector<std::uint32_t>{1u, 2u}),
        std::invalid_argument);
    EXPECT_THROW(
        Row(integer_spec(), std::vector<std::string>{"alpha"}, std::vector<std::uint32_t>{1u}),
        std::invalid_argument);
    EXPECT_THROW(Row(float_spec(), std::vector<std::int64_t>{1}, std::vector<std::uint32_t>{1u}),
                 std::invalid_argument);
    EXPECT_THROW(Row(string_spec(), std::vector<double>{1.0}, std::vector<std::uint32_t>{1u}),
                 std::invalid_argument);
}

TEST(RowTest, RejectsNonFiniteFloatKeys) {
    EXPECT_THROW(Row(float_spec(), std::vector<double>{std::numeric_limits<double>::infinity()},
                     std::vector<std::uint32_t>{1u}),
                 std::invalid_argument);
    EXPECT_THROW(Row::FromFloats(float_spec(), {std::numeric_limits<double>::quiet_NaN()}),
                 std::invalid_argument);
}

TEST(RowTest, EqualityIncludesSpecKeysAndCounts) {
    const auto first = Row::FromStrings(string_spec(), {"alpha", "beta", "alpha"});
    const auto same = Row::FromStrings(string_spec(), {"beta", "alpha", "alpha"});

    auto different_spec = string_spec();
    different_spec.source_version = "2";
    const auto with_different_spec = Row::FromStrings(different_spec, {"alpha", "beta", "alpha"});
    const auto with_different_keys = Row::FromStrings(string_spec(), {"alpha", "gamma", "alpha"});
    const Row with_different_counts(string_spec(), std::vector<std::string>{"alpha", "beta"},
                                    std::vector<std::uint32_t>{1u, 2u});

    EXPECT_EQ(first.Spec(), string_spec());
    EXPECT_EQ(first, same);
    EXPECT_NE(first, with_different_spec);
    EXPECT_NE(first, with_different_keys);
    EXPECT_NE(first, with_different_counts);
}

} // namespace vallis::chem::descriptor::test
