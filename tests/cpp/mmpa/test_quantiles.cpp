#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vallis/chem/mmpa/statistics.h"

namespace mmpa = vallis::chem::mmpa;

namespace {

// One row of tests/data/mmpa/quantile_reference.tsv, which
// tests/python/mmpa/generate_quantile_reference.py writes from SciPy, and
// from mpmath for the extreme tails where SciPy overflows.
struct ReferenceRow {
    std::string line;
    std::string function;
    double degrees_of_freedom = 0.0;
    double argument = 0.0;
    double value = 0.0;
};

std::vector<ReferenceRow> read_reference() {
    std::ifstream input(std::string(VALLIS_MMPA_TEST_DATA_DIR) + "/quantile_reference.tsv");
    EXPECT_TRUE(input.is_open());
    std::vector<ReferenceRow> rows;
    std::string line;
    std::getline(input, line); // header
    while (std::getline(input, line)) {
        std::stringstream stream(line);
        ReferenceRow row;
        row.line = line;
        std::string degrees_of_freedom;
        std::string argument;
        std::string value;
        std::getline(stream, row.function, '\t');
        std::getline(stream, degrees_of_freedom, '\t');
        std::getline(stream, argument, '\t');
        std::getline(stream, value, '\t');
        row.degrees_of_freedom =
            degrees_of_freedom == "None" ? 0.0 : std::strtod(degrees_of_freedom.c_str(), nullptr);
        row.argument = std::strtod(argument.c_str(), nullptr);
        row.value = std::strtod(value.c_str(), nullptr);
        rows.push_back(row);
    }
    return rows;
}

double evaluate(const ReferenceRow& row) {
    if (row.function == "t_ppf") {
        return mmpa::student_t_quantile(row.argument, row.degrees_of_freedom);
    }
    if (row.function == "t_cdf") {
        return mmpa::student_t_cdf(row.argument, row.degrees_of_freedom);
    }
    if (row.function == "norm_ppf") {
        return mmpa::normal_quantile(row.argument);
    }
    if (row.function == "norm_cdf") {
        return mmpa::normal_cdf(row.argument);
    }
    throw std::invalid_argument("unknown reference function: " + row.function);
}

double relative_difference(double actual, double expected) {
    if (actual == expected) {
        return 0.0;
    }
    return std::fabs(actual - expected) / std::max(std::fabs(actual), std::fabs(expected));
}

template <typename Call>
void expect_invalid_argument(const Call& call, const std::string& message) {
    try {
        (void)call();
        ADD_FAILURE() << "expected std::invalid_argument: " << message;
    } catch (const std::invalid_argument& error) {
        EXPECT_EQ(error.what(), message);
    }
}

} // namespace

TEST(Quantiles, MatchSciPy) {
    const std::vector<ReferenceRow> rows = read_reference();
    // 14 probabilities, each with 8 degrees of freedom for t's two functions
    // and one row for each normal function; then the far-lower-tail block:
    // 7 quantiles, a distribution-function row at the 6 finite ones, and the
    // distribution function at 2 arguments for 3 degrees of freedom.
    ASSERT_EQ(rows.size(), 14U * (8U * 2U + 2U) + 7U + 6U + 2U * 3U);

    double worst = 0.0;
    for (const ReferenceRow& row : rows) {
        SCOPED_TRACE(row.line);
        const double actual = evaluate(row);
        const double difference = relative_difference(actual, row.value);
        EXPECT_LE(difference, 1e-10) << actual << " vs reference " << row.value;
        worst = std::max(worst, difference);
    }
    RecordProperty("max_relative_difference", std::to_string(worst));
    std::cout << "[ reference ] " << rows.size() << " values, max relative difference " << worst
              << '\n';
}

TEST(Quantiles, RejectOutOfRange) {
    const std::string bad_p = "p must be in (0, 1)";
    const std::string bad_df = "degrees_of_freedom must be positive";
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const double p : {0.0, 1.0, -0.1, nan}) {
        SCOPED_TRACE(p);
        expect_invalid_argument([&] { return mmpa::normal_quantile(p); }, bad_p);
        expect_invalid_argument([&] { return mmpa::student_t_quantile(p, 5.0); }, bad_p);
    }
    expect_invalid_argument([] { return mmpa::student_t_quantile(0.5, 0.0); }, bad_df);
    expect_invalid_argument([] { return mmpa::student_t_quantile(0.5, -1.0); }, bad_df);
    expect_invalid_argument([&] { return mmpa::student_t_quantile(0.5, nan); }, bad_df);
    expect_invalid_argument([] { return mmpa::student_t_cdf(1.0, 0.0); }, bad_df);
}

TEST(Quantiles, InfiniteDegreesOfFreedomAreNormal) {
    const double infinity = std::numeric_limits<double>::infinity();
    EXPECT_EQ(mmpa::student_t_quantile(0.975, infinity), mmpa::normal_quantile(0.975));
    EXPECT_EQ(mmpa::student_t_cdf(1.5, infinity), mmpa::normal_cdf(1.5));
}

TEST(Quantiles, InfiniteArgumentsGiveTheEndpoints) {
    // scipy.stats.t.cdf and norm.cdf give 1 at +inf and 0 at -inf.
    const double infinity = std::numeric_limits<double>::infinity();
    for (const double degrees_of_freedom : {1.0, 10.0, 1000.0}) {
        EXPECT_EQ(mmpa::student_t_cdf(infinity, degrees_of_freedom), 1.0) << degrees_of_freedom;
        EXPECT_EQ(mmpa::student_t_cdf(-infinity, degrees_of_freedom), 0.0) << degrees_of_freedom;
    }
    EXPECT_EQ(mmpa::normal_cdf(infinity), 1.0);
    EXPECT_EQ(mmpa::normal_cdf(-infinity), 0.0);
}

TEST(Quantiles, CentreIsExactlyZero) {
    EXPECT_EQ(mmpa::normal_quantile(0.5), 0.0);
    EXPECT_EQ(mmpa::student_t_quantile(0.5, 3.0), 0.0);
    EXPECT_EQ(mmpa::normal_cdf(0.0), 0.5);
    EXPECT_EQ(mmpa::student_t_cdf(0.0, 3.0), 0.5);
}
