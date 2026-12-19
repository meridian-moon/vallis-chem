#include <gtest/gtest.h>

#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/similarity/compare.h"

#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::similarity::test {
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

std::shared_ptr<const descriptor::Schema> counted_string_schema() {
    descriptor::SchemaBuilder builder;
    builder.Add(descriptor::Definition{"raw", descriptor::ValueKind::COUNTED_STRING_KEYS, "test",
                                       "unit-test", "descriptor", "1", "kind=string"});
    return builder.Build();
}

} // namespace

TEST(DescriptorCompareTest, CountOverlapTanimotoUsesMinMaxCounts) {
    const auto a = descriptor::Row::FromStrings(string_spec(), {"alpha", "alpha", "alpha", "beta"});
    const auto b = descriptor::Row::FromStrings(string_spec(), {"alpha", "gamma", "gamma"});

    EXPECT_NEAR(compare(a, b, Metric::Tanimoto()), 1.0 / 6.0, 1.0e-12);
}

TEST(DescriptorCompareTest, ComparesOneColumnCountedRowsThroughLegacyView) {
    const auto schema = counted_string_schema();

    descriptor::RowBuilder first(schema);
    first.Set("raw", descriptor::Value::CountedStringKeys({"alpha", "beta"}, {2u, 1u}));

    descriptor::RowBuilder second(schema);
    second.Set("raw", descriptor::Value::CountedStringKeys({"alpha", "gamma"}, {1u, 2u}));

    EXPECT_NEAR(compare(first.Build(), second.Build(), Metric::Tanimoto()), 1.0 / 5.0, 1.0e-12);
}

TEST(DescriptorCompareTest, CountOverlapBooleanDimensionsUseWeightedUnion) {
    const auto a = descriptor::Row::FromStrings(string_spec(), {"alpha", "alpha", "beta"});
    const auto b = descriptor::Row::FromStrings(string_spec(), {"alpha", "beta", "beta", "gamma"});

    EXPECT_NEAR(compare(a, b, Metric::Matching()), 3.0 / 5.0, 1.0e-12);
}

TEST(DescriptorCompareTest, PresenceTanimotoIgnoresCounts) {
    const auto a = descriptor::Row::FromStrings(string_spec(), {"alpha", "alpha", "alpha", "beta"});
    const auto b = descriptor::Row::FromStrings(string_spec(), {"alpha", "gamma", "gamma"});

    EXPECT_NEAR(compare(a, b, Metric::Tanimoto(), descriptor::ComparisonMode::PRESENCE), 1.0 / 3.0,
                1.0e-12);
}

TEST(DescriptorCompareTest, ExactCountTanimotoRequiresSameKeyAndCount) {
    const descriptor::Row a(string_spec(), std::vector<std::string>{"alpha", "beta"},
                            std::vector<std::uint32_t>{2u, 1u});
    const descriptor::Row b(string_spec(), std::vector<std::string>{"alpha", "beta"},
                            std::vector<std::uint32_t>{3u, 1u});

    EXPECT_NEAR(compare(a, b, Metric::Tanimoto(), descriptor::ComparisonMode::EXACT_COUNT),
                1.0 / 3.0, 1.0e-12);
}

TEST(DescriptorCompareTest, CountOverlapNumericDistancesUseCountVectors) {
    const descriptor::Row a(string_spec(), std::vector<std::string>{"alpha", "beta"},
                            std::vector<std::uint32_t>{3u, 1u});
    const descriptor::Row b(string_spec(), std::vector<std::string>{"alpha", "gamma"},
                            std::vector<std::uint32_t>{1u, 2u});

    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 5.0);
    EXPECT_NEAR(compare(a, b, Metric::Euclidean()), 3.0, 1.0e-12);
}

TEST(DescriptorCompareTest, RejectsUnsupportedDensePositionalMetrics) {
    const auto a = descriptor::Row::FromStrings(string_spec(), {"alpha"});
    const auto b = descriptor::Row::FromStrings(string_spec(), {"beta"});

    EXPECT_THROW(compare(a, b, Metric::StandardizedEuclidean({1.0, 1.0})), std::invalid_argument);
    EXPECT_THROW(compare(a, b, Metric::Mahalanobis({1.0, 0.0, 0.0, 1.0})), std::invalid_argument);
    EXPECT_THROW(compare(a, b, Metric::Haversine()), std::invalid_argument);
}

TEST(DescriptorCompareTest, SupportsIntegerAndFloatKeys) {
    const auto integers_a = descriptor::Row::FromIntegers(integer_spec(), {-3, -3, 7});
    const auto integers_b = descriptor::Row::FromIntegers(integer_spec(), {-3, 11});
    const auto floats_a = descriptor::Row::FromFloats(float_spec(), {1.5, 2.5, 2.5});
    const auto floats_b = descriptor::Row::FromFloats(float_spec(), {2.5, 3.5});

    EXPECT_NEAR(compare(integers_a, integers_b, Metric::Tanimoto()), 1.0 / 4.0, 1.0e-12);
    EXPECT_NEAR(compare(floats_a, floats_b, Metric::Tanimoto()), 1.0 / 4.0, 1.0e-12);
}

TEST(DescriptorCompareTest, QueryToBatchComparisonUsesDescriptorMode) {
    const auto query = descriptor::Row::FromStrings(string_spec(), {"alpha", "alpha", "beta"});
    const auto first = descriptor::Row::FromStrings(string_spec(), {"alpha", "alpha", "beta"});
    const auto second =
        descriptor::Row::FromStrings(string_spec(), {"alpha", "beta", "beta", "gamma"});
    const auto batch = descriptor::Batch::FromDescriptorSets({first, second});

    const auto values =
        compare(query, batch, Metric::Tanimoto(), descriptor::ComparisonMode::PRESENCE);

    ASSERT_EQ(values.size(), 2u);
    EXPECT_DOUBLE_EQ(values[0], 1.0);
    EXPECT_NEAR(values[1], 2.0 / 3.0, 1.0e-12);
}

TEST(DescriptorCompareTest, CDistAndPDistSupportDescriptorBatches) {
    const auto first = descriptor::Row::FromStrings(string_spec(), {"alpha"});
    const auto second = descriptor::Row::FromStrings(string_spec(), {"beta"});
    const auto mixed = descriptor::Row::FromStrings(string_spec(), {"alpha", "beta"});
    const auto a = descriptor::Batch::FromDescriptorSets({first, second});
    const auto b = descriptor::Batch::FromDescriptorSets({first, mixed});

    const auto cdist_values = cdist(a, b, Metric::Jaccard(), descriptor::ComparisonMode::PRESENCE);
    const auto pdist_values = pdist(b, Metric::Jaccard(), descriptor::ComparisonMode::PRESENCE);

    ASSERT_EQ(cdist_values.size(), 4u);
    EXPECT_DOUBLE_EQ(cdist_values[0], 0.0);
    EXPECT_DOUBLE_EQ(cdist_values[1], 0.5);
    EXPECT_DOUBLE_EQ(cdist_values[2], 1.0);
    EXPECT_DOUBLE_EQ(cdist_values[3], 0.5);
    ASSERT_EQ(pdist_values.size(), 1u);
    EXPECT_DOUBLE_EQ(pdist_values[0], 0.5);
}

TEST(DescriptorCompareTest, PDistRejectsAsymmetricMetric) {
    const auto batch = descriptor::Batch::FromDescriptorSets({
        descriptor::Row::FromStrings(string_spec(), {"alpha"}),
        descriptor::Row::FromStrings(string_spec(), {"beta"}),
    });

    EXPECT_THROW(pdist(batch, Metric::Tversky(0.2, 0.8)), std::invalid_argument);
}

TEST(DescriptorCompareTest, IntoFunctionsRejectIncorrectOutputLengths) {
    const auto query = descriptor::Row::FromStrings(string_spec(), {"alpha"});
    const auto batch = descriptor::Batch::FromDescriptorSets({
        descriptor::Row::FromStrings(string_spec(), {"alpha"}),
        descriptor::Row::FromStrings(string_spec(), {"beta"}),
    });
    std::vector<double> output(1, 0.0);

    EXPECT_THROW(
        detail::compare_into(query, batch, Metric::Tanimoto(), descriptor::ComparisonMode::PRESENCE,
                             output.data(), output.size()),
        std::invalid_argument);
    EXPECT_THROW(
        detail::cdist_into(batch, batch, Metric::Tanimoto(), descriptor::ComparisonMode::PRESENCE,
                           output.data(), output.size()),
        std::invalid_argument);
    EXPECT_THROW(detail::pdist_into(batch, Metric::Tanimoto(), descriptor::ComparisonMode::PRESENCE,
                                    nullptr, 0),
                 std::invalid_argument);
}

} // namespace vallis::chem::similarity::test
