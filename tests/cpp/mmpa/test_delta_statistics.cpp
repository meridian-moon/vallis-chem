#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "vallis/chem/mmpa/analyzer.h"
#include "vallis/chem/mmpa/delta_statistics.h"
#include "vallis/chem/mmpa/statistics.h"

namespace mmpa = vallis::chem::mmpa;

namespace {

// One row of tests/data/mmpa/delta_statistics_reference.tsv: a delta list and
// the statistics oemmpa 6.0.0's Python _aggregate_values gave for it.
struct ReferenceRow {
    std::string source;
    std::string values_text;
    std::vector<double> values;
    std::uint32_t count = 0;
    std::vector<std::optional<double>> fields;
};

// The reference's field columns after count, in file order.
const std::vector<std::string>& reference_field_names() {
    static const std::vector<std::string> names = {
        "avg",    "std", "kurtosis", "skewness", "min",     "q1",
        "median", "q3",  "max",      "paired_t", "p_value",
    };
    return names;
}

std::vector<std::string> split(const std::string& text, char separator) {
    std::vector<std::string> parts;
    std::stringstream stream(text);
    std::string part;
    while (std::getline(stream, part, separator)) {
        parts.push_back(part);
    }
    return parts;
}

std::optional<double> parse_optional(const std::string& text) {
    if (text == "None") {
        return std::nullopt;
    }
    return std::strtod(text.c_str(), nullptr);
}

std::vector<ReferenceRow> read_reference() {
    std::ifstream input(std::string(VALLIS_MMPA_TEST_DATA_DIR) + "/delta_statistics_reference.tsv");
    EXPECT_TRUE(input.is_open());
    std::vector<ReferenceRow> rows;
    std::string line;
    std::getline(input, line); // header
    while (std::getline(input, line)) {
        const std::vector<std::string> cells = split(line, '\t');
        EXPECT_EQ(cells.size(), 3 + reference_field_names().size()) << line;
        if (cells.size() != 3 + reference_field_names().size()) {
            continue;
        }
        ReferenceRow row;
        row.source = cells[0];
        row.values_text = cells[1];
        for (const std::string& value : split(cells[1], ',')) {
            row.values.push_back(std::strtod(value.c_str(), nullptr));
        }
        row.count = static_cast<std::uint32_t>(std::stoul(cells[2]));
        for (std::size_t index = 3; index < cells.size(); ++index) {
            row.fields.push_back(parse_optional(cells[index]));
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<std::optional<double>> fields_of(const mmpa::DeltaStatistics& statistics) {
    return {statistics.avg, statistics.std,      statistics.kurtosis, statistics.skewness,
            statistics.min, statistics.q1,       statistics.median,   statistics.q3,
            statistics.max, statistics.paired_t, statistics.p_value};
}

double relative_difference(double actual, double expected) {
    if (actual == expected) {
        return 0.0;
    }
    return std::fabs(actual - expected) / std::max(std::fabs(actual), std::fabs(expected));
}

// The molecule set oemmpa's test_analytics.py analyzes.
mmpa::Analyzer analyzed_transform_set() {
    mmpa::Analyzer analyzer;
    const std::vector<std::tuple<std::string, std::string, double>> rows = {
        {"Cc1ccccc1", "tol", 6.0},
        {"Oc1ccccc1", "phenol", 7.0},
        {"Cc1ccccn1", "methyl_pyridine", 5.0},
        {"Oc1ccccn1", "hydroxy_pyridine", 8.0},
        {"Nc1ccccc1", "aniline", 6.5},
    };
    for (const auto& [smiles, molecule_id, pic50] : rows) {
        analyzer.AddMolecule(smiles, molecule_id);
        analyzer.AddProperty(molecule_id, "pIC50", pic50);
    }
    analyzer.Analyze();
    return analyzer;
}

const mmpa::TransformStatistics& find_row(const std::vector<mmpa::TransformStatistics>& rows,
                                          const std::string& transform) {
    const auto iter = std::find_if(rows.begin(), rows.end(),
                                   [&](const auto& row) { return row.transform == transform; });
    if (iter == rows.end()) {
        throw std::out_of_range(transform);
    }
    return *iter;
}

} // namespace

TEST(DeltaStatistics, MatchesOemmpaPythonReference) {
    const std::vector<ReferenceRow> rows = read_reference();
    ASSERT_FALSE(rows.empty());

    double worst = 0.0;
    std::size_t rows_with_spread = 0;
    std::size_t rows_with_shape = 0;
    std::size_t rows_interpolating_quartiles = 0;
    for (const ReferenceRow& row : rows) {
        SCOPED_TRACE(row.source + " [" + row.values_text + "]");
        const mmpa::DeltaStatistics statistics = mmpa::summarize_deltas(row.values);
        EXPECT_EQ(statistics.count, row.count);
        const std::vector<std::optional<double>> actual = fields_of(statistics);
        for (std::size_t index = 0; index < actual.size(); ++index) {
            const std::string& name = reference_field_names()[index];
            const std::optional<double>& expected = row.fields[index];
            if (!expected.has_value()) {
                EXPECT_FALSE(actual[index].has_value()) << name;
                continue;
            }
            ASSERT_TRUE(actual[index].has_value()) << name;
            // Python's sum() is compensated and its ** is pow(), so the last
            // bit may differ from the store's arithmetic; the spec allows that
            // much and no more.
            const double difference = relative_difference(*actual[index], *expected);
            EXPECT_LE(difference, 1e-12)
                << name << ": " << *actual[index] << " vs Python " << *expected;
            worst = std::max(worst, difference);
        }
        rows_with_spread += statistics.std.has_value() ? 1 : 0;
        rows_with_shape += statistics.kurtosis.has_value() ? 1 : 0;
        rows_interpolating_quartiles += row.count > 1 && row.count % 4 == 1 ? 1 : 0;
    }
    // The reference must reach the moments, not just single-delta rows.
    EXPECT_GT(rows_with_spread, 0U);
    EXPECT_GT(rows_with_shape, 0U);
    // Nor skip the quartiles' n % 4 == 1 branch, which needs 5, 9, ... deltas.
    EXPECT_GT(rows_interpolating_quartiles, 0U);
    RecordProperty("max_relative_difference", std::to_string(worst));
    std::cout << "[ reference ] " << rows.size() << " rows, max relative difference " << worst
              << '\n';
}

TEST(DeltaStatistics, EmptyThrows) {
    try {
        (void)mmpa::summarize_deltas({});
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "cannot compute statistics for an empty value set");
    }
}

TEST(DeltaStatistics, SingleValueHasNoSpread) {
    const mmpa::DeltaStatistics statistics = mmpa::summarize_deltas({2.5});
    EXPECT_EQ(statistics.count, 1U);
    EXPECT_EQ(statistics.avg, 2.5);
    EXPECT_FALSE(statistics.std.has_value());
    EXPECT_FALSE(statistics.kurtosis.has_value());
    EXPECT_FALSE(statistics.skewness.has_value());
    EXPECT_EQ(statistics.min, 2.5);
    EXPECT_EQ(statistics.q1, 2.5);
    EXPECT_EQ(statistics.median, 2.5);
    EXPECT_EQ(statistics.q3, 2.5);
    EXPECT_EQ(statistics.max, 2.5);
    EXPECT_FALSE(statistics.paired_t.has_value());
    EXPECT_FALSE(statistics.p_value.has_value());
}

TEST(DeltaStatistics, ZeroSpreadSaturatesPairedTWithoutAPValue) {
    const mmpa::DeltaStatistics statistics = mmpa::summarize_deltas({1.5, 1.5, 1.5});
    ASSERT_TRUE(statistics.std.has_value());
    EXPECT_EQ(*statistics.std, 0.0);
    ASSERT_TRUE(statistics.paired_t.has_value());
    EXPECT_EQ(*statistics.paired_t, 100000000.0);
    EXPECT_FALSE(statistics.p_value.has_value());
}

TEST(DeltaStatistics, UnsortedInputIsSortedFirst) {
    const mmpa::DeltaStatistics statistics = mmpa::summarize_deltas({4.0, 1.0, 2.0});
    EXPECT_EQ(statistics.min, 1.0);
    EXPECT_EQ(statistics.median, 2.0);
    EXPECT_EQ(statistics.max, 4.0);
}

// Port of oemmpa's
// test_analytics.py::test_compute_transform_statistics_uses_mmpdb_aggregate_conventions.
TEST(TransformStatistics, ComputeUsesMmpdbAggregateConventions) {
    const mmpa::Analyzer analyzer = analyzed_transform_set();
    const std::vector<mmpa::TransformStatistics> rows =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50");
    const mmpa::TransformStatistics& row = find_row(rows, "[*:1]C>>[*:1]O");

    EXPECT_EQ(row.property_name, "pIC50");
    EXPECT_EQ(row.transform, "[*:1]C>>[*:1]O");
    EXPECT_EQ(row.count, 2U);
    EXPECT_DOUBLE_EQ(row.avg, 2.0);
    ASSERT_TRUE(row.std.has_value());
    EXPECT_DOUBLE_EQ(*row.std, std::sqrt(2.0));
    EXPECT_DOUBLE_EQ(row.min, 1.0);
    EXPECT_DOUBLE_EQ(row.q1, 1.0);
    EXPECT_DOUBLE_EQ(row.median, 2.0);
    EXPECT_DOUBLE_EQ(row.q3, 3.0);
    EXPECT_DOUBLE_EQ(row.max, 3.0);
    ASSERT_TRUE(row.paired_t.has_value());
    EXPECT_DOUBLE_EQ(*row.paired_t, 2.0);
}

TEST(TransformStatistics, RowsAreSortedByTransformAndCarrySharedStatistics) {
    const mmpa::Analyzer analyzer = analyzed_transform_set();
    const std::vector<mmpa::Transform> transforms = analyzer.GetTransforms();
    std::vector<mmpa::Transform> reversed(transforms.rbegin(), transforms.rend());
    const std::vector<mmpa::TransformStatistics> rows =
        mmpa::compute_transform_statistics(reversed, "pIC50");

    ASSERT_EQ(rows.size(), transforms.size());
    EXPECT_TRUE(std::is_sorted(rows.begin(), rows.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.transform < rhs.transform;
    }));
    for (const mmpa::TransformStatistics& row : rows) {
        SCOPED_TRACE(row.transform);
        std::vector<double> deltas;
        for (const mmpa::MatchedPair& pair :
             std::find_if(transforms.begin(), transforms.end(), [&](const auto& transform) {
                 return transform.GetTransformSmiles() == row.transform;
             })->GetPairs()) {
            deltas.push_back(pair.GetPropertyDelta("pIC50"));
        }
        const mmpa::DeltaStatistics expected = mmpa::summarize_deltas(deltas);
        EXPECT_EQ(row.count, expected.count);
        EXPECT_EQ(row.avg, expected.avg);
        EXPECT_EQ(row.std, expected.std);
        EXPECT_EQ(row.kurtosis, expected.kurtosis);
        EXPECT_EQ(row.skewness, expected.skewness);
        EXPECT_EQ(row.min, expected.min);
        EXPECT_EQ(row.q1, expected.q1);
        EXPECT_EQ(row.median, expected.median);
        EXPECT_EQ(row.q3, expected.q3);
        EXPECT_EQ(row.max, expected.max);
        EXPECT_EQ(row.paired_t, expected.paired_t);
        EXPECT_EQ(row.p_value, expected.p_value);
    }
}

TEST(TransformStatistics, PairsWithoutThePropertyAreSkipped) {
    mmpa::Analyzer analyzer;
    analyzer.AddMolecule("Cc1ccccc1", "tol");
    analyzer.AddMolecule("Oc1ccccc1", "phenol");
    analyzer.AddMolecule("Nc1ccccc1", "aniline");
    analyzer.AddProperty("tol", "logD", 2.7);
    analyzer.AddProperty("phenol", "logD", 1.5);
    analyzer.Analyze();

    const std::vector<mmpa::TransformStatistics> rows =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "logD");
    ASSERT_FALSE(rows.empty());
    for (const mmpa::TransformStatistics& row : rows) {
        EXPECT_EQ(row.transform.find('N'), std::string::npos) << row.transform;
        EXPECT_EQ(row.count, 1U);
    }
    EXPECT_TRUE(mmpa::compute_transform_statistics(analyzer.GetTransforms(), "absent").empty());
}

TEST(TransformStatistics, MinCountDropsSmallerTransforms) {
    const mmpa::Analyzer analyzer = analyzed_transform_set();
    const std::vector<mmpa::TransformStatistics> rows =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50", 2);
    ASSERT_FALSE(rows.empty());
    for (const mmpa::TransformStatistics& row : rows) {
        EXPECT_GE(row.count, 2U) << row.transform;
    }
    EXPECT_NO_THROW((void)find_row(rows, "[*:1]C>>[*:1]O"));
}

TEST(TransformStatistics, MinCountZeroThrows) {
    const mmpa::Analyzer analyzer = analyzed_transform_set();
    try {
        (void)mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50", 0);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "min_count must be greater than or equal to one");
    }
}

TEST(TransformStatistics, PredictedDeltaReadsTheRequestedAggregation) {
    mmpa::TransformStatistics row;
    row.avg = 1.25;
    row.median = 2.0;
    EXPECT_EQ(row.PredictedDelta(), 1.25);
    EXPECT_EQ(row.PredictedDelta(mmpa::Aggregation::AVG), 1.25);
    EXPECT_EQ(row.PredictedDelta(mmpa::Aggregation::MEDIAN), 2.0);
}

// Port of oemmpa's
// test_analytics.py::test_predict_transform_delta_uses_requested_aggregation,
// without its to_dict assertion, which is Python surface.
TEST(Prediction, UsesRequestedAggregation) {
    const mmpa::Analyzer analyzer = analyzed_transform_set();
    const std::vector<mmpa::TransformStatistics> statistics =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50");

    const mmpa::Prediction prediction =
        mmpa::predict_transform_delta(statistics, "[*:1]C>>[*:1]O", mmpa::Aggregation::MEDIAN);

    EXPECT_EQ(prediction.transform, "[*:1]C>>[*:1]O");
    EXPECT_EQ(prediction.property_name, "pIC50");
    EXPECT_DOUBLE_EQ(prediction.predicted_delta, 2.0);
    EXPECT_EQ(prediction.count, 2U);
    EXPECT_EQ(prediction.aggregation, mmpa::Aggregation::MEDIAN);
    ASSERT_TRUE(prediction.std.has_value());
    EXPECT_DOUBLE_EQ(*prediction.std, std::sqrt(2.0));
    EXPECT_EQ(prediction.p_value, find_row(statistics, "[*:1]C>>[*:1]O").p_value);
}

TEST(Prediction, DefaultsToTheAverage) {
    mmpa::TransformStatistics row;
    row.transform = "[*:1]C>>[*:1]O";
    row.property_name = "pIC50";
    row.avg = 1.25;
    row.median = 2.0;
    const mmpa::Prediction prediction = mmpa::predict_transform_delta({row}, row.transform);
    EXPECT_EQ(prediction.aggregation, mmpa::Aggregation::AVG);
    EXPECT_EQ(prediction.predicted_delta, 1.25);
}

TEST(Prediction, UnknownTransformThrowsOutOfRange) {
    const mmpa::Analyzer analyzer = analyzed_transform_set();
    const std::vector<mmpa::TransformStatistics> statistics =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50");
    try {
        (void)mmpa::predict_transform_delta(statistics, "[*:1]F>>[*:1]Cl");
        FAIL() << "expected std::out_of_range";
    } catch (const std::out_of_range& error) {
        EXPECT_STREQ(error.what(), "[*:1]F>>[*:1]Cl");
    }
}
