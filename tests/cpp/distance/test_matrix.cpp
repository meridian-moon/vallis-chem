#include <gtest/gtest.h>

#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "vallis/chem/distance/cross_matrix.h"
#include "vallis/chem/distance/matrix.h"
#include "vallis/chem/distance/storage.h"

using namespace vallis::chem::distance;

namespace {

/// Values 0, 1, 2, ... in memory order.
std::shared_ptr<std::vector<double>> counting_values(std::size_t count) {
    auto values = std::make_shared<std::vector<double>>(count);
    for (std::size_t k = 0; k < count; ++k) {
        (*values)[k] = static_cast<double>(k);
    }
    return values;
}

/// Returns the message of the exception of type ``Error`` that ``call`` throws.
template <typename Error, typename Call>
std::string error_message(Call call) {
    try {
        call();
    } catch (const Error& error) {
        return error.what();
    }
    return "<threw nothing>";
}

MatrixFacts distinct_facts() {
    MatrixFacts facts;
    facts.is_distance = Capability::YES;
    facts.zero_self = Capability::NO;
    facts.triangle = Capability::YES;
    facts.data_integrity = DataIntegrity::NAN_PRESENT;
    facts.metric_probe = MetricProbe::VIOLATIONS_FOUND;
    facts.probe_violations = 3;
    facts.probe_sampled = 1000;
    return facts;
}

void expect_default_facts(const MatrixFacts& facts) {
    EXPECT_EQ(facts.is_distance, Capability::UNKNOWN);
    EXPECT_EQ(facts.zero_self, Capability::UNKNOWN);
    EXPECT_EQ(facts.triangle, Capability::UNKNOWN);
    EXPECT_EQ(facts.data_integrity, DataIntegrity::COMPLETE);
    EXPECT_EQ(facts.metric_probe, MetricProbe::NOT_RUN);
    EXPECT_EQ(facts.probe_violations, 0u);
    EXPECT_EQ(facts.probe_sampled, 0u);
}

void expect_distinct_facts(const MatrixFacts& facts) {
    EXPECT_EQ(facts.is_distance, Capability::YES);
    EXPECT_EQ(facts.zero_self, Capability::NO);
    EXPECT_EQ(facts.triangle, Capability::YES);
    EXPECT_EQ(facts.data_integrity, DataIntegrity::NAN_PRESENT);
    EXPECT_EQ(facts.metric_probe, MetricProbe::VIOLATIONS_FOUND);
    EXPECT_EQ(facts.probe_violations, 3u);
    EXPECT_EQ(facts.probe_sampled, 1000u);
}

} // namespace

TEST(MatrixTest, HoldsWhatItWasGiven) {
    const Matrix matrix(std::make_shared<DenseStorage>(3), "tanimoto", {"a", "b", "c"},
                        R"({"radius": 2})");
    EXPECT_EQ(matrix.ComparisonName(), "tanimoto");
    EXPECT_EQ(matrix.Labels(), (std::vector<std::string>{"a", "b", "c"}));
    EXPECT_EQ(matrix.ParamsJson(), R"({"radius": 2})");
    EXPECT_EQ(matrix.NumSamples(), 3u);
    EXPECT_EQ(matrix.NumPairs(), 3u);

    const Matrix plain(std::make_shared<DenseStorage>(2), "tanimoto");
    EXPECT_TRUE(plain.Labels().empty());
    EXPECT_EQ(plain.ParamsJson(), "{}");
}

TEST(MatrixTest, StorageOutlivesTheMatrix) {
    std::shared_ptr<StorageBackend> held;
    {
        Matrix matrix(std::make_shared<DenseStorage>(3), "tanimoto");
        matrix.Storage().Set(0, 2, 0.25);
        held = matrix.SharedStorage();
        EXPECT_EQ(held.get(), &matrix.Storage());
    }
    EXPECT_EQ(held.use_count(), 1);
    EXPECT_DOUBLE_EQ(held->Get(0, 2), 0.25);
}

TEST(MatrixTest, RefusesANullStorage) {
    EXPECT_THROW(Matrix(nullptr, "tanimoto"), std::invalid_argument);
}

TEST(MatrixTest, FactsRoundTrip) {
    Matrix matrix(std::make_shared<DenseStorage>(2), "tanimoto");
    expect_default_facts(matrix.Facts());
    matrix.SetFacts(distinct_facts());
    expect_distinct_facts(matrix.Facts());

    const Matrix constructed(std::make_shared<DenseStorage>(2), "tanimoto", {}, "{}",
                             distinct_facts());
    expect_distinct_facts(constructed.Facts());
}

TEST(CrossMatrixTest, CrossMatrixReadsRowMajor) {
    const CrossMatrix matrix(counting_values(6), 2, 3, "tanimoto", {"a", "b"}, {"x", "y", "z"},
                             R"({"radius": 2})");
    EXPECT_EQ(matrix.NumRows(), 2u);
    EXPECT_EQ(matrix.NumColumns(), 3u);
    EXPECT_DOUBLE_EQ(matrix.Get(0, 0), 0.0);
    EXPECT_DOUBLE_EQ(matrix.Get(0, 2), 2.0);
    EXPECT_DOUBLE_EQ(matrix.Get(1, 0), 3.0);
    EXPECT_DOUBLE_EQ(matrix.Get(1, 2), 5.0);
    EXPECT_DOUBLE_EQ(matrix.Data()[4], 4.0);
    EXPECT_EQ(matrix.ComparisonName(), "tanimoto");
    EXPECT_EQ(matrix.LabelsA(), (std::vector<std::string>{"a", "b"}));
    EXPECT_EQ(matrix.LabelsB(), (std::vector<std::string>{"x", "y", "z"}));
    EXPECT_EQ(matrix.ParamsJson(), R"({"radius": 2})");
}

TEST(CrossMatrixTest, CrossMatrixRefusesAWrongSize) {
    for (const std::size_t count : {0, 3, 5, 7, 12}) {
        SCOPED_TRACE("count = " + std::to_string(count));
        EXPECT_THROW(CrossMatrix(counting_values(count), 2, 3, "tanimoto"), std::invalid_argument);
    }
    EXPECT_EQ(error_message<std::invalid_argument>(
                  [] { CrossMatrix(counting_values(5), 2, 3, "tanimoto"); }),
              "CrossMatrix of 2 x 3 cannot hold 5 values");
    EXPECT_THROW(CrossMatrix(nullptr, 0, 0, "tanimoto"), std::invalid_argument);
}

TEST(CrossMatrixTest, CrossMatrixRefusesAShapeWhoseProductWraps) {
    // The products wrap to 0, 4 and 1, which is how many values are given: a
    // check that multiplied would accept them, and Get would then read far
    // outside the vector.
    const std::size_t half = std::size_t{1} << 32;
    const std::size_t largest = std::numeric_limits<std::size_t>::max();
    EXPECT_THROW(CrossMatrix(counting_values(0), half, half, "tanimoto"), std::invalid_argument);
    EXPECT_THROW(CrossMatrix(counting_values(4), largest / 4 + 2, 4, "tanimoto"),
                 std::invalid_argument);
    EXPECT_THROW(CrossMatrix(counting_values(1), largest, largest, "tanimoto"),
                 std::invalid_argument);
}

TEST(CrossMatrixTest, CrossMatrixMayHaveNoRowsOrNoColumns) {
    const CrossMatrix no_rows(counting_values(0), 0, 3, "tanimoto", {}, {"x", "y", "z"});
    EXPECT_EQ(no_rows.NumRows(), 0u);
    EXPECT_EQ(no_rows.NumColumns(), 3u);
    EXPECT_THROW(no_rows.Get(0, 0), std::out_of_range);

    const CrossMatrix no_columns(counting_values(0), 2, 0, "tanimoto", {"a", "b"});
    EXPECT_EQ(no_columns.NumRows(), 2u);
    EXPECT_EQ(no_columns.NumColumns(), 0u);
    EXPECT_THROW(no_columns.Get(0, 0), std::out_of_range);

    EXPECT_NO_THROW(CrossMatrix(counting_values(0), 0, 0, "tanimoto"));
    EXPECT_THROW(CrossMatrix(counting_values(3), 0, 3, "tanimoto"), std::invalid_argument);
    EXPECT_THROW(CrossMatrix(counting_values(0), 0, 3, "tanimoto", {"a"}), std::invalid_argument);
}

TEST(CrossMatrixTest, CrossMatrixRefusesAWrongLabelCount) {
    EXPECT_EQ(error_message<std::invalid_argument>(
                  [] { CrossMatrix(counting_values(6), 2, 3, "tanimoto", {"a", "b", "c"}); }),
              "CrossMatrix has 2 rows but labels_a holds 3 labels");
    EXPECT_EQ(error_message<std::invalid_argument>(
                  [] { CrossMatrix(counting_values(6), 2, 3, "tanimoto", {}, {"x", "y"}); }),
              "CrossMatrix has 3 columns but labels_b holds 2 labels");
    EXPECT_NO_THROW(CrossMatrix(counting_values(6), 2, 3, "tanimoto", {"a", "b"}));
}

TEST(CrossMatrixTest, CrossMatrixGetRefusesAnIndexOutOfRange) {
    const CrossMatrix matrix(counting_values(6), 2, 3, "tanimoto");
    // (0, 3) is the memory of (1, 0), so nothing else would notice it.
    EXPECT_EQ(error_message<std::out_of_range>([&] { matrix.Get(0, 3); }),
              "CrossMatrix column index 3 is out of range for 3 columns");
    EXPECT_EQ(error_message<std::out_of_range>([&] { matrix.Get(2, 0); }),
              "CrossMatrix row index 2 is out of range for 2 rows");
}

TEST(CrossMatrixTest, CrossMatrixSharedValuesOutliveIt) {
    std::shared_ptr<std::vector<double>> held;
    {
        CrossMatrix matrix(counting_values(6), 2, 3, "tanimoto");
        matrix.Data()[3] = 30.0;
        held = matrix.SharedValues();
        EXPECT_EQ(held->data(), matrix.Data());
    }
    EXPECT_EQ(held.use_count(), 1);
    EXPECT_EQ(*held, (std::vector<double>{0.0, 1.0, 2.0, 30.0, 4.0, 5.0}));
}

TEST(CrossMatrixTest, FactsRoundTrip) {
    CrossMatrix matrix(counting_values(6), 2, 3, "tanimoto");
    expect_default_facts(matrix.Facts());
    matrix.SetFacts(distinct_facts());
    expect_distinct_facts(matrix.Facts());

    const CrossMatrix constructed(counting_values(6), 2, 3, "tanimoto", {}, {}, "{}",
                                  distinct_facts());
    expect_distinct_facts(constructed.Facts());
}
