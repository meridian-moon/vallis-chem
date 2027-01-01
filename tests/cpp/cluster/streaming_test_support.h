/**
 * @file streaming_test_support.h
 * @brief Fixtures shared by the comparison-built threshold graph tests.
 */

#ifndef VALLIS_CLUSTER_TESTS_STREAMING_TEST_SUPPORT_H
#define VALLIS_CLUSTER_TESTS_STREAMING_TEST_SUPPORT_H

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

#include "cluster/threshold_graph.h"

namespace streaming_test {

// Every row of a graph, so two graphs compare with one EXPECT_EQ.
inline std::vector<std::vector<std::size_t>> Rows(
    const vallis::chem::cluster::ThresholdNeighborGraph& graph) {
    std::vector<std::vector<std::size_t>> rows;
    for (std::size_t i = 0; i < graph.Size(); ++i) {
        const vallis::chem::cluster::NeighborRange range = graph.Neighbors(i);
        rows.emplace_back(range.begin(), range.end());
    }
    return rows;
}

// The matrix the comparison path must reproduce: every pair read once
// through Compare(i, j) on a clone, as the spec defines exactness.
inline vallis::chem::distance::DenseStorage CompareFilled(
    const vallis::chem::distance::Comparison& comparison) {
    std::unique_ptr<vallis::chem::distance::Comparison> local = comparison.Clone();
    const std::size_t n = comparison.Size();
    vallis::chem::distance::DenseStorage storage(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            storage.Set(i, j, local->Compare(i, j));
        }
    }
    return storage;
}

/**
 * @brief The same distance for every pair, and no bookkeeping.
 *
 * The default-limit tests score up to 1.4e8 pairs; a shared counter such as
 * CountingComparison's would cost more than the scoring.
 */
class ConstantComparison : public vallis::chem::distance::Comparison {
public:
    ConstantComparison(std::size_t n, double value) : n_(n), value_(value) {}

    double Compare(std::size_t, std::size_t) override { return value_; }
    std::unique_ptr<vallis::chem::distance::Comparison> Clone() const override {
        return std::make_unique<ConstantComparison>(*this);
    }
    std::size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "constant"; }
    bool IsRepeatable() const override { return true; }

private:
    std::size_t n_;
    double value_;
};

/**
 * @brief A condensed table, except that one pair answers from a script.
 *
 * Evaluation k of the scripted pair (counting from 1, across every clone)
 * returns script[k - 1], and every later evaluation repeats the last entry.
 * The builder scores each pair once per pass, so whatever the thread
 * schedule, entry 1 is what the degree pass sees and entry 2 what the fill
 * pass sees. That makes a deliberately non-repeatable comparison
 * deterministic enough to test.
 */
class ScriptedPairComparison : public vallis::chem::distance::Comparison {
public:
    ScriptedPairComparison(std::size_t n, std::vector<double> condensed, std::size_t i,
                           std::size_t j, std::vector<double> script)
        : n_(n),
          condensed_(std::make_shared<const std::vector<double>>(std::move(condensed))),
          i_(i),
          j_(j),
          script_(std::make_shared<const std::vector<double>>(std::move(script))),
          evaluations_(std::make_shared<std::atomic<std::size_t>>(0)) {}

    double Compare(std::size_t i, std::size_t j) override {
        if (i == i_ && j == j_) {
            const std::size_t k = evaluations_->fetch_add(1);
            return (*script_)[std::min(k, script_->size() - 1)];
        }
        return (*condensed_)[n_ * i - i * (i + 1) / 2 + j - i - 1];
    }
    std::unique_ptr<vallis::chem::distance::Comparison> Clone() const override {
        return std::make_unique<ScriptedPairComparison>(*this);
    }
    std::size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "scripted"; }
    // A deliberate lie: the declaration lets the comparison past the
    // up-front refusal to the builder's own checks, which are the backstop
    // for a comparison that declares repeatability and breaks it, and are
    // what these tests exercise.
    bool IsRepeatable() const override { return true; }

    std::size_t Evaluations() const { return evaluations_->load(); }

private:
    std::size_t n_;
    std::shared_ptr<const std::vector<double>> condensed_;
    std::size_t i_;
    std::size_t j_;
    std::shared_ptr<const std::vector<double>> script_;
    std::shared_ptr<std::atomic<std::size_t>> evaluations_;
};

} // namespace streaming_test

#endif // VALLIS_CLUSTER_TESTS_STREAMING_TEST_SUPPORT_H
