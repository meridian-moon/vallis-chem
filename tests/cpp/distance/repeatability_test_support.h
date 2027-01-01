/**
 * @file repeatability_test_support.h
 * @brief Fixtures shared by the two halves of oecluster's repeatability tests.
 *
 * tests/cpp/distance/test_comparison_repeatability.cpp checks clone histories
 * and a pdist fill; tests/cpp/cluster/test_comparison_repeatability.cpp builds
 * threshold graphs, which need the cluster module. Both score the same
 * comparisons over the same molecules, so the molecules, the pair bookkeeping
 * and the deliberately history-dependent comparison live here.
 */

#ifndef VALLIS_DISTANCE_TESTS_REPEATABILITY_TEST_SUPPORT_H
#define VALLIS_DISTANCE_TESTS_REPEATABILITY_TEST_SUPPORT_H

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <span>
#include <string>
#include <vector>

#include <oechem.h>
#include <oeomega2.h>

#include "vallis/chem/distance/comparison.h"

namespace repeatability_test {

struct Pair {
    std::size_t i;
    std::size_t j;
};

inline uint64_t Bits(double value) {
    uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof bits);
    return bits;
}

inline std::vector<Pair> AllPairs(std::size_t n) {
    std::vector<Pair> pairs;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            pairs.push_back({i, j});
        }
    }
    return pairs;
}

inline std::vector<Pair> Shuffled(std::vector<Pair> pairs, unsigned seed) {
    std::mt19937 generator(seed);
    std::shuffle(pairs.begin(), pairs.end(), generator);
    return pairs;
}

// Every pair scored on `clone` in `order`; the values come back in condensed
// order whatever the order of scoring.
inline std::vector<double> Score(vallis::chem::distance::Comparison& clone, std::size_t n,
                                 const std::vector<Pair>& order) {
    std::vector<double> values(n * (n - 1) / 2);
    for (const Pair& pair : order) {
        values[n * pair.i - pair.i * (pair.i + 1) / 2 + pair.j - pair.i - 1] =
            clone.Compare(pair.i, pair.j);
    }
    return values;
}

inline void ExpectSameBits(const std::vector<double>& actual, const std::vector<double>& expected) {
    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t k = 0; k < actual.size(); ++k) {
        EXPECT_EQ(Bits(actual[k]), Bits(expected[k]))
            << "pair " << k << ": " << actual[k] << " vs " << expected[k];
    }
}

constexpr std::array<std::size_t, 3> THREADS{1, 2, 4};
constexpr std::array<std::size_t, 3> CHUNKS{1, 3, 4096};

inline std::vector<OEChem::OEMolBase*> Pointers(std::vector<OEChem::OEGraphMol>& mols) {
    std::vector<OEChem::OEMolBase*> pointers;
    pointers.reserve(mols.size());
    for (auto& mol : mols) {
        pointers.push_back(&static_cast<OEChem::OEMolBase&>(mol));
    }
    return pointers;
}

inline std::vector<OEChem::OEGraphMol> GraphMols(std::span<const char* const> smiles) {
    std::vector<OEChem::OEGraphMol> mols;
    for (const char* smi : smiles) {
        mols.emplace_back();
        EXPECT_TRUE(OEChem::OESmilesToMol(mols.back(), smi)) << smi;
    }
    return mols;
}

// Several poses of one molecule, each its own single-conformer item, so RMSD
// has a shared topology and genuinely different coordinates.
inline std::vector<std::shared_ptr<OEChem::OEMol>> Poses(const char* smiles, unsigned int count) {
    OEConfGen::OEOmega omega;
    omega.SetMaxConfs(count);
    omega.SetStrictStereo(false);
    OEChem::OEMol ensemble;
    EXPECT_TRUE(OEChem::OESmilesToMol(ensemble, smiles)) << smiles;
    EXPECT_TRUE(omega(ensemble)) << smiles;
    std::vector<std::shared_ptr<OEChem::OEMol>> poses;
    for (OESystem::OEIter<OEChem::OEConfBase> conf = ensemble.GetConfs(); conf; ++conf) {
        poses.push_back(std::make_shared<OEChem::OEMol>(*conf));
    }
    return poses;
}

inline std::vector<std::shared_ptr<OEChem::OEMol>> Topological(
    std::span<const char* const> smiles) {
    std::vector<std::shared_ptr<OEChem::OEMol>> mols;
    for (const char* smi : smiles) {
        auto mol = std::make_shared<OEChem::OEMol>();
        EXPECT_TRUE(OEChem::OESmilesToMol(*mol, smi)) << smi;
        mols.push_back(mol);
    }
    return mols;
}

constexpr std::array FINGERPRINT_SMILES{"CCO",       "CCCO",       "CCCCO",    "c1ccccc1",
                                        "Cc1ccccc1", "CCc1ccccc1", "CC(=O)O",  "CC(=O)OC",
                                        "CCN",       "CCCN",       "C1CCCCC1", "c1ccncc1"};

constexpr std::array MCS_SMILES{"c1ccccc1",
                                "Cc1ccccc1",
                                "C1CCCCC1",
                                "Oc1ccccc1",
                                "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
                                "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O"};

// Drifts with its own clone's history: the defect the checks exist to catch.
class HistoryComparison : public vallis::chem::distance::Comparison {
public:
    explicit HistoryComparison(std::size_t n) : n_(n) {}

    double Compare(std::size_t, std::size_t) override {
        return 1.0 + 1e-9 * static_cast<double>(calls_++);
    }
    std::unique_ptr<vallis::chem::distance::Comparison> Clone() const override {
        return std::make_unique<HistoryComparison>(n_);
    }
    std::size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "history"; }

private:
    std::size_t n_;
    std::size_t calls_ = 0;
};

} // namespace repeatability_test

#endif // VALLIS_DISTANCE_TESTS_REPEATABILITY_TEST_SUPPORT_H
