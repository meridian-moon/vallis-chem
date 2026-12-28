/**
 * @file test_unordered_seam.cpp
 * @brief pdist reads the unordered-pair seam, and cdist does not.
 *
 * ROCS is the only comparison in the library that overrides
 * ``Comparison::CompareUnordered``, and the ROCS tests elsewhere assert to
 * 1e-6 rather than to the bit, because OEShape promises no
 * bit-reproducibility. The double below stands in for it: a directional
 * ``Compare`` over an asymmetric table, and an override that keeps the
 * smaller of the two orientations, exactly as ROCS keeps the better overlay.
 * Routing a reader through the seam is then visible as a different number
 * rather than as a different call, which is what these tests assert, to the
 * bit.
 *
 * Every test here is non-vacuous only because the two matrices disagree, and
 * ``TheTwoMatricesDisagree`` is what establishes that for all of them.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "distance/compare_unordered.h"
#include "vallis/chem/distance/cdist.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/storage.h"

using namespace vallis::chem::distance;

namespace {

constexpr std::size_t N = 10;

/// An asymmetric table of distances in (0, 1). Both triangles are needed, so
/// this is the full n-by-n square; the diagonal is zero.
double Directed(std::size_t i, std::size_t j) {
    if (i == j) {
        return 0.0;
    }
    return static_cast<double>((i * 37 + j * 11 + i * j * 3) % 97 + 1) / 100.0;
}

/// What a caller reading Compare(min, max) sees: the upper triangle only.
double UpperTriangle(std::size_t i, std::size_t j) {
    return Directed(std::min(i, j), std::max(i, j));
}

/// What the seam reports: the better -- here the smaller -- of the two
/// orientations, as ROCS keeps the better overlay.
double Unordered(std::size_t i, std::size_t j) { return std::min(Directed(i, j), Directed(j, i)); }

/// Directional, without an override of the seam.
class DirectionalComparison : public Comparison {
public:
    double Compare(std::size_t i, std::size_t j) override { return Directed(i, j); }

    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<DirectionalComparison>(*this);
    }

    std::size_t Size() const override { return N; }
    std::string ComparisonName() const override { return "directional"; }
};

/// Directional, and symmetrizing only through the seam.
class SymmetrizingComparison : public DirectionalComparison {
public:
    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<SymmetrizingComparison>(*this);
    }

protected:
    double CompareUnordered(std::size_t i, std::size_t j) override { return Unordered(i, j); }
};

TEST(UnorderedSeam, TheTwoMatricesDisagree) {
    // Without this the tests below would pass on a build that routed nothing.
    std::size_t differing = 0;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            if (UpperTriangle(i, j) != Unordered(i, j)) {
                ++differing;
            }
        }
    }
    // 21 of the 45 pairs, counted on this table rather than designed into it.
    EXPECT_EQ(differing, 21u) << "the fixture's two matrices no longer differ "
                                 "on the pairs the tests below rely on";
}

TEST(UnorderedSeam, PDistReadsTheSeam) {
    SymmetrizingComparison comparison;
    DenseStorage storage(N);
    pdist(comparison, storage);
    std::size_t differing = 0;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            EXPECT_EQ(storage.Get(i, j), Unordered(i, j)) << "pair (" << i << ", " << j << ")";
            differing += storage.Get(i, j) != UpperTriangle(i, j) ? 1 : 0;
        }
    }
    EXPECT_EQ(differing, 21u);
}

TEST(UnorderedSeam, CDistKeepsTheDirection) {
    // Rows are references and columns fits, so the direction is the question.
    SymmetrizingComparison comparison;
    constexpr std::size_t N_A = 4;
    std::vector<double> output(N_A * (N - N_A));
    cdist(comparison, N_A, output.data());
    std::size_t differing = 0;
    for (std::size_t k = 0; k < output.size(); ++k) {
        const std::size_t i = k / (N - N_A);
        const std::size_t j = N_A + k % (N - N_A);
        EXPECT_EQ(output[k], Directed(i, j)) << "pair (" << i << ", " << j << ")";
        differing += output[k] != Unordered(i, j) ? 1 : 0;
    }
    EXPECT_GT(differing, 0u);
}

TEST(UnorderedSeam, TheAccessorOrdersThePairOfAComparisonWithoutAnOverride) {
    // The base seam forwards to Compare as it is called, so the accessor's
    // order is all that makes a directional comparison answer (i, j) and
    // (j, i) alike.
    DirectionalComparison comparison;
    ASSERT_NE(Directed(2, 7), Directed(7, 2));
    EXPECT_EQ(detail::compare_unordered(comparison, 2, 7), Directed(2, 7));
    EXPECT_EQ(detail::compare_unordered(comparison, 7, 2), Directed(2, 7));
}

} // namespace
