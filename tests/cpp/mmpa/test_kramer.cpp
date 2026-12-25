#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "vallis/chem/mmpa/analyzer.h"
#include "vallis/chem/mmpa/delta_statistics.h"
#include "vallis/chem/mmpa/kramer.h"
#include "vallis/chem/mmpa/rule_environment_statistics.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/uncertainty.h"

namespace mmpa = vallis::chem::mmpa;

namespace {

// SciPy values the oemmpa tests computed inline, from the worktree .venv's
// SciPy 1.18.1.
const double NORM_PPF_0975 = 1.959963984540054;       // norm.ppf(1 - 0.05 / 2)
const double T7_PPF_0975 = 2.364624251592784;         // t(7).ppf(1 - 0.05 / 2)
const double T4_PPF_0975 = 2.7764451051977934;        // t(4).ppf(1 - 0.05 / 2)
const double TWO_SIDED_NORM_P = 0.016395071849192262; // 2 * norm.sf(0.6 / sqrt(2 * 0.25 / 8))
const double TWO_SIDED_T4_P = 0.07667814018767839;    // 2 * t(4).sf(1.5 / sqrt(2 / 5))

// The 1e-10 the quantiles are held to against SciPy; the oemmpa tests used
// pytest.approx's 1e-6.
void expect_close(double actual, double expected, double tolerance = 1e-10) {
    EXPECT_NEAR(actual, expected, tolerance * std::max(std::fabs(expected), 1e-300))
        << actual << " vs " << expected;
}

// oemmpa's _Row: the moments the overlay reads.
mmpa::TransformStatistics row(const std::string& property_name, std::uint32_t count, double avg,
                              std::optional<double> std_value) {
    mmpa::TransformStatistics statistics;
    statistics.property_name = property_name;
    statistics.count = count;
    statistics.avg = avg;
    statistics.std = std_value;
    return statistics;
}

mmpa::KramerResult annotate_one(const mmpa::TransformStatistics& statistics,
                                const mmpa::ExperimentalUncertainty& uncertainty,
                                const mmpa::KramerConfig& config = {}) {
    const std::vector<mmpa::TransformStatistics> rows =
        mmpa::annotate_kramer_statistics({statistics}, uncertainty, config);
    EXPECT_EQ(rows.size(), 1U);
    EXPECT_TRUE(rows.front().kramer.has_value());
    return rows.front().kramer.value_or(mmpa::KramerResult{});
}

mmpa::KramerConfig with_alternative(mmpa::KramerAlternative alternative) {
    mmpa::KramerConfig config;
    config.alternative = alternative;
    return config;
}

mmpa::KramerConfig with_fdr(const std::string& scope) {
    mmpa::KramerConfig config;
    config.fdr = "bh";
    config.fdr_scope = scope;
    return config;
}

mmpa::ReplicateSettings minimum_signal(int min_groups, int min_df) {
    mmpa::ReplicateSettings settings;
    settings.min_groups = min_groups;
    settings.min_df = min_df;
    return settings;
}

// test_kramer_gating.py's _analyzer.
mmpa::Analyzer gating_analyzer() {
    mmpa::Analyzer analyzer;
    const std::vector<std::tuple<std::string, std::string, double>> rows = {
        {"Cc1ccccc1", "tol", 6.0},
        {"Oc1ccccc1", "phenol", 7.0},
        {"Cc1ccccn1", "methyl_pyridine", 5.0},
        {"Oc1ccccn1", "hydroxy_pyridine", 8.0},
    };
    for (const auto& [smiles, molecule_id, value] : rows) {
        analyzer.AddMolecule(smiles, molecule_id);
        analyzer.AddProperty(molecule_id, "pIC50", value);
    }
    analyzer.Analyze();
    return analyzer;
}

template <typename Call>
void expect_invalid_argument_containing(const Call& call, const std::string& fragment) {
    try {
        (void)call();
        ADD_FAILURE() << "expected std::invalid_argument containing: " << fragment;
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find(fragment), std::string::npos) << error.what();
    }
}

} // namespace

// ---------------------------------------------------------------------------
// test_uncertainty.py
// ---------------------------------------------------------------------------

TEST(ExperimentalUncertainty, FromReplicateGroupsPooledSdAndDf) {
    // Two groups: variances 1.0 (df 2) and 0.5 (df 1). Pooled var = (2*1 + 1*0.5)/3.
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromReplicateGroups(
            {{"pIC50", {{1.0, 2.0, 3.0}, {5.0, 6.0}}}});

    const double ss = (1.0 + 0.0 + 1.0) + (0.25 + 0.25);
    expect_close(uncertainty.Sigma("pIC50"), std::sqrt(ss / 3.0));
    EXPECT_EQ(uncertainty.DegreesOfFreedom("pIC50"), 3U);
    EXPECT_EQ(uncertainty.NGroups("pIC50"), 2U);
    EXPECT_TRUE(uncertainty.IsEstimated("pIC50"));
    EXPECT_EQ(uncertainty.Properties(), std::vector<std::string>{"pIC50"});
    EXPECT_EQ(uncertainty.GetMethod(), "pooled-replicate-sd");
}

TEST(ExperimentalUncertainty, FromMeasurementsLongTableGroupsByCompound) {
    const std::vector<mmpa::Measurement> rows = {
        {"A", "pIC50", 7.0, std::nullopt}, {"A", "pIC50", 7.4, std::nullopt},
        {"B", "pIC50", 5.0, std::nullopt}, {"B", "pIC50", 5.2, std::nullopt},
        {"C", "pIC50", 6.0, std::nullopt}, // singleton -> ignored
    };
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromMeasurements(rows, mmpa::ReplicateStratification::POOLED,
                                                        minimum_signal(2, 2));
    const double ss = (0.2 * 0.2 + 0.2 * 0.2) + (0.1 * 0.1 + 0.1 * 0.1);
    expect_close(uncertainty.Sigma("pIC50"), std::sqrt(ss / 2.0), 1e-6);
    EXPECT_EQ(uncertainty.DegreesOfFreedom("pIC50"), 2U);
    EXPECT_EQ(uncertainty.NGroups("pIC50"), 2U);
}

TEST(ExperimentalUncertainty, WithinSourceGroupsMissingSourcesTogether) {
    // oemmpa 6.0.0's from_measurements(source_key="lab", stratify="within_source",
    // min_groups=2, min_df=2) on this table, with None for a missing lab, groups
    // (A, lab1), (A, None), (A, ""), (B, None) and two singletons: sigma
    // 0.4609772228646444, df 4, 4 groups. Merging None with "" would make A's
    // groups [4.0, 4.5, 3.0, 3.6] and change sigma.
    const std::vector<mmpa::Measurement> rows = {
        {"A", "p", 1.0, "lab1"},       {"A", "p", 2.0, "lab1"},       {"A", "p", 4.0, std::nullopt},
        {"A", "p", 4.5, std::nullopt}, {"A", "p", 3.0, ""},           {"A", "p", 3.6, ""},
        {"B", "p", 5.0, std::nullopt}, {"B", "p", 5.3, std::nullopt}, {"B", "p", 6.1, "lab1"},
        {"C", "p", 7.0, std::nullopt},
    };
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromMeasurements(
            rows, mmpa::ReplicateStratification::WITHIN_SOURCE, minimum_signal(2, 2));
    expect_close(uncertainty.Sigma("p"), 0.4609772228646444);
    EXPECT_EQ(uncertainty.DegreesOfFreedom("p"), 4U);
    EXPECT_EQ(uncertainty.NGroups("p"), 4U);
}

TEST(ExperimentalUncertainty, ReplicateSettingsCarryTheScaleLabel) {
    mmpa::ReplicateSettings settings = minimum_signal(1, 2);
    settings.scale = "log10";
    EXPECT_NO_THROW(settings.Validate());
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromReplicateGroups({{1.0, 2.0, 3.0}}, "p", settings);
    EXPECT_EQ(uncertainty.GetScale(), std::optional<std::string>("log10"));
    const mmpa::ReplicateSettings defaults;
    EXPECT_EQ(defaults.min_groups, 2);
    EXPECT_EQ(defaults.min_df, 3);
    EXPECT_FALSE(defaults.scale.has_value());
}

TEST(ExperimentalUncertainty, NegativeMinimumsMeanNoMinimum) {
    // oemmpa compared ``usable < min_groups or df < min_df``, so -1 accepts a
    // single group whose df of 2 the defaults reject. Expected values from
    // oemmpa 6.0.0's from_replicate_groups(..., min_groups=-1, min_df=-1).
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromReplicateGroups({{1.0, 1.5, 2.25}}, "pIC50",
                                                           minimum_signal(-1, -1));
    expect_close(uncertainty.Sigma("pIC50"), 0.6291528696058958);
    EXPECT_EQ(uncertainty.DegreesOfFreedom("pIC50"), 2U);
    EXPECT_EQ(uncertainty.NGroups("pIC50"), 1U);
    EXPECT_TRUE(uncertainty.IsEstimated("pIC50"));
}

TEST(ExperimentalUncertainty, WithinSourceStratificationSplitsGroupsBySource) {
    // Pooled, A's four values are one group; within source they are two.
    const std::vector<mmpa::Measurement> rows = {
        {"A", "p", 1.0, "lab1"},
        {"A", "p", 2.0, "lab1"},
        {"A", "p", 5.0, "lab2"},
        {"A", "p", 6.0, "lab2"},
    };
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromMeasurements(
            rows, mmpa::ReplicateStratification::WITHIN_SOURCE, minimum_signal(2, 2));
    EXPECT_EQ(uncertainty.NGroups("p"), 2U);
    EXPECT_EQ(uncertainty.DegreesOfFreedom("p"), 2U);
    expect_close(uncertainty.Sigma("p"), std::sqrt(1.0 / 2.0));
}

TEST(ExperimentalUncertainty, MinGuardRaisesWithHelpfulMessage) {
    expect_invalid_argument_containing(
        [] {
            return mmpa::ExperimentalUncertainty::FromReplicateGroups({{"p", {{1.0, 2.0}}}},
                                                                      minimum_signal(2, 3));
        },
        "insufficient replicate signal");
}

TEST(ExperimentalUncertainty, FromSigmaIsKnownNotEstimated) {
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromSigma({{"pIC50", 0.55}, {"logD", 0.3}});
    expect_close(uncertainty.Sigma("pIC50"), 0.55);
    EXPECT_EQ(uncertainty.DegreesOfFreedom("pIC50"), std::nullopt);
    EXPECT_FALSE(uncertainty.IsEstimated("pIC50"));
    EXPECT_TRUE(uncertainty.Has("logD"));
    EXPECT_FALSE(uncertainty.Has("missing"));
    EXPECT_EQ(uncertainty.GetMethod(), "direct");
}

TEST(ExperimentalUncertainty, WithSigmaOverrideTakesPrecedenceAndMarksKnown) {
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromReplicateGroups({{1.0, 2.0, 3.0}}, "pIC50",
                                                           minimum_signal(1, 2));
    const mmpa::ExperimentalUncertainty overridden = uncertainty.WithSigma({{"pIC50", 0.5}});
    expect_close(overridden.Sigma("pIC50"), 0.5);
    EXPECT_FALSE(overridden.IsEstimated("pIC50"));
    // The original is unchanged (WithSigma returns a copy).
    EXPECT_TRUE(uncertainty.IsEstimated("pIC50"));
}

TEST(ExperimentalUncertainty, RejectsNegativeOrNonFiniteSigma) {
    expect_invalid_argument_containing(
        [] { return mmpa::ExperimentalUncertainty::FromSigma(-0.1, "p"); },
        "must be finite and non-negative");
    expect_invalid_argument_containing(
        [] {
            return mmpa::ExperimentalUncertainty::FromSigma(std::numeric_limits<double>::infinity(),
                                                            "p");
        },
        "must be finite and non-negative");
}

TEST(ExperimentalUncertainty, RejectsNonFinitePooledSigma) {
    // oemmpa's constructor rejected the NaN a missing or infinite replicate
    // value pools to, with the message it gave a non-finite direct sigma.
    const double infinity = std::numeric_limits<double>::infinity();
    for (const double bad : {std::numeric_limits<double>::quiet_NaN(), infinity, -infinity}) {
        expect_invalid_argument_containing(
            [bad] {
                return mmpa::ExperimentalUncertainty::FromReplicateGroups(
                    {{"p", {{1.0, bad}, {2.0, 2.5}}}}, minimum_signal(2, 2));
            },
            "sigma_exp for 'p' must be finite and non-negative");
        const std::vector<mmpa::Measurement> rows = {
            {"A", "p", 1.0, std::nullopt},
            {"A", "p", bad, std::nullopt},
            {"B", "p", 2.0, std::nullopt},
            {"B", "p", 2.5, std::nullopt},
        };
        expect_invalid_argument_containing(
            [&rows] {
                return mmpa::ExperimentalUncertainty::FromMeasurements(
                    rows, mmpa::ReplicateStratification::POOLED, minimum_signal(2, 2));
            },
            "sigma_exp for 'p' must be finite and non-negative");
    }
}

TEST(ExperimentalUncertainty, NoDegreesOfFreedomThrowsUnderNegativeMinimums) {
    // With no minimum, single-value groups pool to df 0, where oemmpa divided
    // by zero; a NaN sigma must not be stored.
    EXPECT_THROW((void)mmpa::ExperimentalUncertainty::FromReplicateGroups({{1.0}, {2.0}}, "p",
                                                                          minimum_signal(-1, -1)),
                 std::invalid_argument);
    const std::vector<mmpa::Measurement> rows = {{"A", "p", 1.0, std::nullopt},
                                                 {"B", "p", 2.0, std::nullopt}};
    EXPECT_THROW((void)mmpa::ExperimentalUncertainty::FromMeasurements(
                     rows, mmpa::ReplicateStratification::POOLED, minimum_signal(-1, -1)),
                 std::invalid_argument);
}

TEST(ExperimentalUncertainty, UncoveredPropertyLookups) {
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromSigma(0.5, "p", "log10");
    EXPECT_EQ(uncertainty.GetScale(), "log10");
    EXPECT_THROW((void)uncertainty.Sigma("q"), std::out_of_range);
    EXPECT_EQ(uncertainty.DegreesOfFreedom("q"), std::nullopt);
    EXPECT_FALSE(uncertainty.IsEstimated("q"));
    EXPECT_EQ(uncertainty.NGroups("q"), 0U);
}

// ---------------------------------------------------------------------------
// test_kramer_overlay.py
// ---------------------------------------------------------------------------

TEST(Kramer, TwoSidedQuantitiesMatchScipyKnownSigma) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}});
    const mmpa::KramerResult result = annotate_one(row("p", 8, 0.6, 0.7), uncertainty);

    const double se = std::sqrt(2.0 * 0.5 * 0.5 / 8.0);
    expect_close(result.sigma_exp, 0.5);
    expect_close(result.experimental_se, se);
    expect_close(result.minimum_significant_difference, NORM_PPF_0975 * se);
    EXPECT_EQ(result.significant, std::fabs(0.6) >= NORM_PPF_0975 * se);
    expect_close(result.noise_p_value, TWO_SIDED_NORM_P);
    // Variance decomposition.
    ASSERT_TRUE(result.sigma_true.has_value());
    expect_close(*result.sigma_true, std::sqrt(std::max(0.0, 0.7 * 0.7 - 2.0 * 0.5 * 0.5)));
    EXPECT_EQ(result.variance_clamped, 0.7 * 0.7 < 2.0 * 0.5 * 0.5);
    ASSERT_TRUE(result.experimental_variance_fraction.has_value());
    expect_close(*result.experimental_variance_fraction,
                 std::min(1.0, 2.0 * 0.5 * 0.5 / (0.7 * 0.7)));
    const double half = T7_PPF_0975 * 0.7 / std::sqrt(8.0);
    ASSERT_TRUE(result.mean_ci_low.has_value());
    ASSERT_TRUE(result.mean_ci_high.has_value());
    expect_close(*result.mean_ci_low, 0.6 - half);
    expect_close(*result.mean_ci_high, 0.6 + half);
    EXPECT_FALSE(result.q_value.has_value());
}

TEST(Kramer, EstimatedSigmaUsesStudentT) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromReplicateGroups(
        {{"p", {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}}}}, minimum_signal(2, 3));
    const mmpa::KramerResult result = annotate_one(row("p", 5, 1.5, 2.0), uncertainty);

    ASSERT_EQ(uncertainty.DegreesOfFreedom("p"), 4U);
    const double sigma = uncertainty.Sigma("p");
    const double se = std::sqrt(2.0 * sigma * sigma / 5.0);
    expect_close(result.minimum_significant_difference, T4_PPF_0975 * se);
    expect_close(result.noise_p_value, TWO_SIDED_T4_P);
}

TEST(Kramer, VarianceClampedWhenNoiseExceedsObserved) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 1.0}});
    // Observed variance 0.25 < 2 * 1 = 2.
    const mmpa::KramerResult result = annotate_one(row("p", 4, 0.1, 0.5), uncertainty);
    EXPECT_TRUE(result.variance_clamped);
    EXPECT_EQ(result.sigma_true, 0.0);
}

TEST(Kramer, N1HasNoiseAnchoredButNoEmpirical) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}});
    const mmpa::KramerResult result = annotate_one(row("p", 1, 1.0, std::nullopt), uncertainty);
    expect_close(result.experimental_se, std::sqrt(2.0 * 0.5 * 0.5 / 1.0));
    expect_close(result.minimum_significant_difference, NORM_PPF_0975 * std::sqrt(2.0 * 0.5 * 0.5));
    EXPECT_FALSE(result.sigma_true.has_value());
    EXPECT_FALSE(result.mean_ci_low.has_value());
    EXPECT_FALSE(result.mean_ci_high.has_value());
    EXPECT_FALSE(result.experimental_variance_fraction.has_value());
}

TEST(Kramer, OneSidedGreaterRejectsLargeNegative) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.2}});
    const mmpa::TransformStatistics negative = row("p", 10, -5.0, 0.3);
    const mmpa::TransformStatistics positive = row("p", 10, 5.0, 0.3);
    const mmpa::KramerConfig greater = with_alternative(mmpa::KramerAlternative::GREATER);
    const mmpa::KramerConfig less = with_alternative(mmpa::KramerAlternative::LESS);
    EXPECT_FALSE(annotate_one(negative, uncertainty, greater).significant);
    EXPECT_TRUE(annotate_one(positive, uncertainty, greater).significant);
    EXPECT_FALSE(annotate_one(positive, uncertainty, less).significant);
    EXPECT_TRUE(annotate_one(negative, uncertainty, less).significant);
}

TEST(Kramer, BhFdrPerPropertyExcludesPassthrough) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}});
    const std::vector<mmpa::TransformStatistics> results = mmpa::annotate_kramer_statistics(
        {
            row("p", 8, 0.9, 0.7),
            row("p", 8, 0.1, 0.7),
            row("other", 8, 0.9, 0.7), // no sigma -> pass-through
        },
        uncertainty, with_fdr("property"));
    ASSERT_EQ(results.size(), 3U);
    EXPECT_FALSE(results[2].kramer.has_value()); // uncovered property passes through
    ASSERT_TRUE(results[0].kramer.has_value());
    ASSERT_TRUE(results[1].kramer.has_value());
    const std::vector<double> q_values = {results[0].kramer->q_value.value(),
                                          results[1].kramer->q_value.value()};
    for (const double q_value : q_values) {
        EXPECT_GE(q_value, 0.0);
        EXPECT_LE(q_value, 1.0);
    }
    // BH q for the smallest p-value equals raw_p * m / 1 (m = 2 in the family).
    const double smallest_p =
        std::min(results[0].kramer->noise_p_value, results[1].kramer->noise_p_value);
    expect_close(std::min(q_values[0], q_values[1]), smallest_p * 2.0 / 1.0);
}

TEST(Kramer, N1WithStdPresentNoVarianceDecomposition) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}});
    const mmpa::KramerResult result = annotate_one(row("p", 1, 1.0, 0.7), uncertainty);
    EXPECT_GT(result.experimental_se, 0.0);
    EXPECT_GT(result.minimum_significant_difference, 0.0);
    EXPECT_FALSE(result.sigma_true.has_value());
    EXPECT_FALSE(result.variance_clamped);
    EXPECT_FALSE(result.experimental_variance_fraction.has_value());
    EXPECT_FALSE(result.mean_ci_low.has_value());
    EXPECT_FALSE(result.mean_ci_high.has_value());
}

// oemmpa checked that an all-uncovered input needs no SciPy; the C++ overlay
// needs none at all, so what is left is that every row passes through.
TEST(Kramer, AllUncoveredInputWithoutScipy) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"other", 0.5}});
    const std::vector<mmpa::TransformStatistics> results = mmpa::annotate_kramer_statistics(
        {row("p", 5, 1.0, 0.5), row("p", 3, 0.5, 0.3)}, uncertainty);
    ASSERT_EQ(results.size(), 2U);
    EXPECT_FALSE(results[0].kramer.has_value());
    EXPECT_FALSE(results[1].kramer.has_value());
}

TEST(Kramer, BhFdrGlobalScopePoolsAllProperties) {
    // Global scope pools every annotated row into one BH family (m = total
    // rows), whereas per-property forms one family per property. The
    // most-significant row (rank 1 in both groupings, monotonicity not
    // binding) therefore scales with family size: global q == 2 x
    // per-property q here (family 4 vs 2).
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}, {"q", 0.5}});
    const std::vector<mmpa::TransformStatistics> rows = {
        row("p", 8, 0.9, 0.7), // smallest noise_p_value overall
        row("p", 8, 0.1, 0.7),
        row("q", 8, 0.8, 0.7),
        row("q", 8, 0.2, 0.7),
    };
    const auto per = mmpa::annotate_kramer_statistics(rows, uncertainty, with_fdr("property"));
    const auto global = mmpa::annotate_kramer_statistics(rows, uncertainty, with_fdr("global"));
    for (const auto* results : {&per, &global}) {
        for (const mmpa::TransformStatistics& result : *results) {
            ASSERT_TRUE(result.kramer.has_value());
            ASSERT_TRUE(result.kramer->q_value.has_value());
            EXPECT_GE(*result.kramer->q_value, 0.0);
            EXPECT_LE(*result.kramer->q_value, 1.0);
        }
    }
    // Row 0 is the rank-1 minimum in both its property family and the global family.
    expect_close(*per[0].kramer->q_value, per[0].kramer->noise_p_value * 2.0);
    expect_close(*global[0].kramer->q_value, global[0].kramer->noise_p_value * 4.0);
    expect_close(*global[0].kramer->q_value, 2.0 * *per[0].kramer->q_value);
}

// ---------------------------------------------------------------------------
// test_kramer_gating.py
// ---------------------------------------------------------------------------

TEST(Kramer, MissingPropertyRaises) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"logD", 0.3}});
    try {
        (void)mmpa::compute_transform_statistics(gating_analyzer().GetTransforms(), "pIC50", 1,
                                                 uncertainty);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "no experimental uncertainty supplied for property 'pIC50'");
    }
}

TEST(Kramer, PredictionCarriesReliabilityWhenUncertaintyAware) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"pIC50", 0.4}});
    const std::vector<mmpa::TransformStatistics> statistics = mmpa::compute_transform_statistics(
        gating_analyzer().GetTransforms(), "pIC50", 1, uncertainty);
    const mmpa::Prediction prediction = mmpa::predict_transform_delta(statistics, "[*:1]C>>[*:1]O");
    const auto row = std::find_if(statistics.begin(), statistics.end(), [](const auto& entry) {
        return entry.transform == "[*:1]C>>[*:1]O";
    });
    ASSERT_NE(row, statistics.end());
    ASSERT_TRUE(prediction.kramer.has_value());
    EXPECT_EQ(prediction.kramer->significant, row->kramer->significant);
    EXPECT_EQ(prediction.kramer->minimum_significant_difference,
              row->kramer->minimum_significant_difference);
    // predicted_delta unchanged (avg)
    EXPECT_EQ(prediction.predicted_delta, row->avg);
}

// ---------------------------------------------------------------------------
// The C++ overlay's own behaviour
// ---------------------------------------------------------------------------

TEST(Kramer, ComputeWithUncertaintyAnnotatesEveryRowAndKeepsTheStatistics) {
    const mmpa::Analyzer analyzer = gating_analyzer();
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"pIC50", 0.4}});
    const std::vector<mmpa::TransformStatistics> plain =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50");
    const std::vector<mmpa::TransformStatistics> annotated =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50", 1, uncertainty);
    ASSERT_EQ(annotated.size(), plain.size());
    for (std::size_t index = 0; index < plain.size(); ++index) {
        SCOPED_TRACE(plain[index].transform);
        EXPECT_FALSE(plain[index].kramer.has_value());
        ASSERT_TRUE(annotated[index].kramer.has_value());
        EXPECT_EQ(annotated[index].kramer->sigma_exp, 0.4);
        EXPECT_EQ(annotated[index].transform, plain[index].transform);
        EXPECT_EQ(annotated[index].avg, plain[index].avg);
        EXPECT_EQ(annotated[index].std, plain[index].std);
        EXPECT_EQ(annotated[index].p_value, plain[index].p_value);
    }
}

TEST(Kramer, AnnotatesRuleEnvironmentStatistics) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}});
    const mmpa::DeltaStatistics deltas = mmpa::summarize_deltas({0.5, 0.7, 1.1, 0.9});
    const std::vector<mmpa::RuleEnvironmentStatistics> rows = mmpa::annotate_kramer_statistics(
        std::vector<mmpa::RuleEnvironmentStatistics>{
            {1, "p", "[*:1]C", "[*:1]O", 0, "", "", "", deltas, ""},
            {2, "other", "[*:1]C", "[*:1]N", 0, "", "", "", deltas, ""},
        },
        uncertainty, with_fdr("property"));
    ASSERT_EQ(rows.size(), 2U);
    ASSERT_TRUE(rows[0].kramer.has_value());
    EXPECT_FALSE(rows[1].kramer.has_value());

    // The same moments as a transform row give the same result.
    mmpa::TransformStatistics transform_row;
    static_cast<mmpa::DeltaStatistics&>(transform_row) = deltas;
    transform_row.property_name = "p";
    const mmpa::KramerResult expected =
        annotate_one(transform_row, uncertainty, with_fdr("property"));
    EXPECT_EQ(rows[0].kramer->minimum_significant_difference,
              expected.minimum_significant_difference);
    EXPECT_EQ(rows[0].kramer->noise_p_value, expected.noise_p_value);
    EXPECT_EQ(rows[0].kramer->sigma_true, expected.sigma_true);
    EXPECT_EQ(rows[0].kramer->mean_ci_low, expected.mean_ci_low);
    EXPECT_EQ(rows[0].kramer->mean_ci_high, expected.mean_ci_high);
    EXPECT_EQ(rows[0].kramer->q_value, expected.q_value);
    // Annotation leaves the row's own statistics alone.
    EXPECT_EQ(rows[0].GetAvg(), deltas.avg);
    EXPECT_EQ(rows[0].GetTransformSmiles(), "[*:1]C>>[*:1]O");
}

TEST(Kramer, ZeroSigmaMakesAnyNonzeroMeanSignificant) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.0}});
    const mmpa::KramerResult moved = annotate_one(row("p", 3, 0.2, 0.1), uncertainty);
    EXPECT_TRUE(moved.significant);
    EXPECT_EQ(moved.noise_p_value, 0.0);
    const mmpa::KramerResult still = annotate_one(row("p", 3, 0.0, 0.1), uncertainty);
    EXPECT_FALSE(still.significant);
    EXPECT_EQ(still.noise_p_value, 1.0);
    const mmpa::KramerResult wrong_way = annotate_one(
        row("p", 3, -0.2, 0.1), uncertainty, with_alternative(mmpa::KramerAlternative::GREATER));
    EXPECT_FALSE(wrong_way.significant);
    EXPECT_EQ(wrong_way.noise_p_value, 1.0);
}

TEST(Kramer, ZeroCountCoveredRowThrows) {
    // oemmpa divided by the count (ZeroDivisionError); an infinite or NaN
    // standard error would otherwise reach the FDR sort.
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}});
    expect_invalid_argument_containing(
        [&uncertainty] {
            return mmpa::annotate_kramer_statistics(
                std::vector<mmpa::TransformStatistics>{row("p", 0, 0.2, std::nullopt)}, uncertainty,
                with_fdr("property"));
        },
        "count of zero");
    mmpa::DeltaStatistics empty;
    empty.count = 0;
    expect_invalid_argument_containing(
        [&uncertainty, &empty] {
            return mmpa::annotate_kramer_statistics(
                std::vector<mmpa::RuleEnvironmentStatistics>{
                    {1, "p", "[*:1]C", "[*:1]O", 0, "", "", "", empty, ""}},
                uncertainty, with_fdr("property"));
        },
        "count of zero");
    // An uncovered row is passed through whatever its count.
    const std::vector<mmpa::TransformStatistics> passed = mmpa::annotate_kramer_statistics(
        std::vector<mmpa::TransformStatistics>{row("other", 0, 0.2, std::nullopt)}, uncertainty);
    ASSERT_EQ(passed.size(), 1U);
    EXPECT_FALSE(passed.front().kramer.has_value());
}

TEST(Kramer, ConfigValidateRejectsUnsupportedSettings) {
    const auto uncertainty = mmpa::ExperimentalUncertainty::FromSigma({{"p", 0.5}});
    mmpa::KramerConfig confidence;
    confidence.confidence = 1.0;
    mmpa::KramerConfig fdr;
    fdr.fdr = "holm";
    mmpa::KramerConfig scope;
    scope.fdr_scope = "transform";
    const std::vector<std::pair<mmpa::KramerConfig, std::string>> cases = {
        {confidence, "confidence must be in (0, 1)"},
        {fdr, "unsupported fdr: 'holm'"},
        {scope, "unsupported fdr_scope: 'transform'"},
    };
    for (const auto& [config, message] : cases) {
        SCOPED_TRACE(message);
        try {
            config.Validate();
            ADD_FAILURE() << "expected std::invalid_argument";
        } catch (const std::invalid_argument& error) {
            EXPECT_EQ(error.what(), message);
        }
        EXPECT_THROW(
            (void)mmpa::annotate_kramer_statistics({row("p", 2, 1.0, 0.5)}, uncertainty, config),
            std::invalid_argument);
    }
    EXPECT_NO_THROW(mmpa::KramerConfig{}.Validate());
}

// ---------------------------------------------------------------------------
// test_kramer_reproduction.py
// ---------------------------------------------------------------------------

// The published values of oemmpa 6.0.0's Kramer reproduction harness
// (benchmarks/reproduction.py, run_reproduction) on test_kramer_reproduction.py's
// measurements: sigma_exp estimated from the replicates (min_groups 2,
// min_df 2), each compound's mean as its property value, then
// compute_transform_statistics with the uncertainty.
TEST(Kramer, ReproducesPublishedValues) {
    const std::vector<std::tuple<std::string, std::string, double>> measurements = {
        {"tol", "Cc1ccccc1", 6.0},    {"tol", "Cc1ccccc1", 6.2}, {"phenol", "Oc1ccccc1", 7.0},
        {"phenol", "Oc1ccccc1", 7.3}, {"mpy", "Cc1ccccn1", 5.0}, {"hpy", "Oc1ccccn1", 8.0},
    };
    std::vector<mmpa::Measurement> rows;
    std::vector<std::string> compound_order;
    std::map<std::string, std::pair<std::string, std::vector<double>>> compounds;
    for (const auto& [compound_id, smiles, value] : measurements) {
        rows.push_back({compound_id, "pIC50", value, std::nullopt});
        auto [entry, inserted] = compounds.try_emplace(compound_id, smiles, std::vector<double>{});
        if (inserted) {
            compound_order.push_back(compound_id);
        }
        entry->second.second.push_back(value);
    }
    const mmpa::ExperimentalUncertainty uncertainty =
        mmpa::ExperimentalUncertainty::FromMeasurements(rows, mmpa::ReplicateStratification::POOLED,
                                                        minimum_signal(2, 2));
    expect_close(uncertainty.Sigma("pIC50"), 0.18027756377319942);
    EXPECT_EQ(uncertainty.DegreesOfFreedom("pIC50"), 2U);
    EXPECT_EQ(uncertainty.NGroups("pIC50"), 2U);

    mmpa::Analyzer analyzer;
    for (const std::string& compound_id : compound_order) {
        analyzer.AddMolecule(compounds.at(compound_id).first, compound_id);
    }
    for (const std::string& compound_id : compound_order) {
        const std::vector<double>& values = compounds.at(compound_id).second;
        double sum = 0.0;
        for (const double value : values) {
            sum += value;
        }
        analyzer.AddProperty(compound_id, "pIC50", sum / static_cast<double>(values.size()));
    }
    analyzer.Analyze();
    const std::vector<mmpa::TransformStatistics> statistics =
        mmpa::compute_transform_statistics(analyzer.GetTransforms(), "pIC50", 1, uncertainty);

    struct Published {
        std::string transform;
        double avg;
        bool significant;
        double noise_p_value;
        double mean_ci_low;
        double mean_ci_high;
    };
    const std::vector<Published> published = {
        {"[*:1]C>>[*:1]O", 2.0250000000000004, true, 0.007832625498723525, -10.363549617770321,
         14.413549617770322},
        {"[*:1]O>>[*:1]C", -2.0250000000000004, true, 0.007832625498723525, -14.413549617770322,
         10.363549617770321},
        {"[*:1]c1ccccc1>>[*:1]c1ccccn1", -0.125, false, 0.559774546837188, -12.513549617770321,
         12.263549617770321},
        {"[*:1]c1ccccn1>>[*:1]c1ccccc1", 0.125, false, 0.559774546837188, -12.263549617770321,
         12.513549617770321},
    };
    // Every row shares these: equal counts and spreads.
    const double sigma_exp = 0.18027756377319942;
    const double minimum_significant_difference = 0.7756717518813392;
    const double sigma_true = 1.3550830232867648;
    const double experimental_variance_fraction = 0.0341880341880342;

    ASSERT_EQ(statistics.size(), published.size()); // n_transforms
    std::size_t reclassified = 0;
    std::size_t clamped = 0;
    double fraction_sum = 0.0;
    for (std::size_t index = 0; index < published.size(); ++index) {
        const Published& expected = published[index];
        const mmpa::TransformStatistics& actual = statistics[index];
        SCOPED_TRACE(expected.transform);
        EXPECT_EQ(actual.transform, expected.transform);
        EXPECT_EQ(actual.count, 2U);
        expect_close(actual.avg, expected.avg);
        ASSERT_TRUE(actual.kramer.has_value());
        const mmpa::KramerResult& kramer = *actual.kramer;
        expect_close(kramer.sigma_exp, sigma_exp);
        expect_close(kramer.experimental_se, sigma_exp);
        expect_close(kramer.minimum_significant_difference, minimum_significant_difference);
        EXPECT_EQ(kramer.significant, expected.significant);
        expect_close(kramer.noise_p_value, expected.noise_p_value);
        ASSERT_TRUE(kramer.sigma_true.has_value());
        expect_close(*kramer.sigma_true, sigma_true);
        EXPECT_FALSE(kramer.variance_clamped);
        ASSERT_TRUE(kramer.experimental_variance_fraction.has_value());
        expect_close(*kramer.experimental_variance_fraction, experimental_variance_fraction);
        ASSERT_TRUE(kramer.mean_ci_low.has_value());
        ASSERT_TRUE(kramer.mean_ci_high.has_value());
        expect_close(*kramer.mean_ci_low, expected.mean_ci_low);
        expect_close(*kramer.mean_ci_high, expected.mean_ci_high);
        EXPECT_FALSE(kramer.q_value.has_value());

        reclassified += actual.p_value.has_value() && *actual.p_value < 0.05 && !kramer.significant;
        clamped += kramer.variance_clamped ? 1 : 0;
        fraction_sum += *kramer.experimental_variance_fraction;
    }
    // The harness's summary.
    EXPECT_EQ(reclassified, 0U); // n_reclassified
    EXPECT_EQ(clamped, 0U);      // variance_clamped_fraction 0.0
    expect_close(fraction_sum / static_cast<double>(published.size()),
                 experimental_variance_fraction); // mean_experimental_variance_fraction
}
