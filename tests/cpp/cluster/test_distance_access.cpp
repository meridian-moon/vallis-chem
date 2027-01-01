/**
 * @file test_distance_access.cpp
 * @brief Tests for reading one distance out of a condensed matrix.
 */

#include <gtest/gtest.h>

#include <cstddef>
#include <numeric>
#include <vector>

#include "cluster/distance_access.h"

namespace {

using vallis::chem::cluster::detail::condensed_index;
using vallis::chem::cluster::detail::dense_distance;

// dense_distance forms the offset by its own formula, so it is held to the
// shared one. Every stored value is its own offset plus one, which no two pairs
// and not the diagonal share.
TEST(DenseDistanceTest, ReadsTheOffsetOfEveryPairInEitherOrder) {
    for (const std::size_t n : {2U, 3U, 4U, 5U, 64U, 201U}) {
        std::vector<double> data(n * (n - 1) / 2);
        std::iota(data.begin(), data.end(), 1.0);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                const double expected =
                    i == j ? 0.0 : static_cast<double>(condensed_index(n, i, j)) + 1.0;
                ASSERT_EQ(dense_distance(data.data(), n, i, j), expected)
                    << "n=" << n << " i=" << i << " j=" << j;
            }
        }
    }
}

} // namespace
