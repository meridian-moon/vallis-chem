#include <gtest/gtest.h>

#include "vallis/chem/mmpa/analyzer.h"
#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/objective.h"
#include "vallis/chem/mmpa/pair_query.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/transform.h"
#include "vallis/chem/mmpa/transform_query.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// Expected values come from oemmpa 6.0.0 run on the same inputs (the export's
// python package, script task14-scratch/query_reference.py), unless a comment
// says otherwise.

namespace vallis::chem::mmpa::test {
namespace {

struct Row {
    const char* smiles;
    const char* id;
    double value;
};

const std::vector<Row>& PotencyRows() {
    static const std::vector<Row> rows = {
        {"Cc1ccccc1", "toluene", 6.0},         {"Oc1ccccc1", "phenol", 7.0},
        {"Cc1ccccn1", "methyl_pyridine", 5.0}, {"Oc1ccccn1", "hydroxy_pyridine", 8.0},
        {"Nc1ccccc1", "aniline", 6.5},
    };
    return rows;
}

const std::vector<Row>& NeutralRows() {
    static const std::vector<Row> rows = {
        {"Cc1ccccc1", "toluene", 7.0},
        {"Oc1ccccc1", "phenol", 7.0},
    };
    return rows;
}

Analyzer AnalyzeRows(const std::vector<Row>& rows) {
    Analyzer analyzer;
    for (const Row& row : rows) {
        analyzer.AddMolecule(row.smiles, row.id);
        analyzer.AddProperty(row.id, "pIC50", row.value);
    }
    analyzer.Analyze();
    return analyzer;
}

using PairRow = std::tuple<std::string, std::string, double>;

std::vector<PairRow> PairRows(const PairQuery& query) {
    std::vector<PairRow> rows;
    for (std::size_t index = 0; index < query.Size(); ++index) {
        const MatchedPair& pair = query.Get(index);
        rows.emplace_back(pair.GetSourceExternalId(), pair.GetTargetExternalId(),
                          pair.GetPropertyDelta("pIC50"));
    }
    return rows;
}

std::vector<std::pair<std::string, std::string>> PairIds(const PairQuery& query) {
    std::vector<std::pair<std::string, std::string>> ids;
    for (std::size_t index = 0; index < query.Size(); ++index) {
        ids.emplace_back(query.Get(index).GetSourceExternalId(),
                         query.Get(index).GetTargetExternalId());
    }
    return ids;
}

std::vector<std::string> TransformNames(const TransformQuery& query) {
    std::vector<std::string> names;
    for (std::size_t index = 0; index < query.Size(); ++index) {
        names.push_back(query.Get(index).GetTransformSmiles());
    }
    return names;
}

using PredictionRow = std::pair<std::string, double>;

std::vector<PredictionRow> Predictions(const TransformQuery& query) {
    std::vector<PredictionRow> rows;
    for (std::size_t index = 0; index < query.Size(); ++index) {
        const TransformStatistics* statistics = query.FindStatistics(index);
        rows.emplace_back(query.Get(index).GetTransformSmiles(),
                          statistics == nullptr
                              ? std::numeric_limits<double>::quiet_NaN()
                              : statistics->PredictedDelta(query.GetAggregation()));
    }
    return rows;
}

/// One pair per transform, ``[*:1]C>>[*:1]<target>``, whose property delta is
/// ``delta``; a NaN delta comes from a NaN target value.
MatchedPair PairWithDelta(const std::string& target_variable, double delta) {
    MatchedPair pair(1, 2, "a", "b", "Cc1ccccc1", "Xc1ccccc1", "[*:1]c1ccccc1", "[*:1]C",
                     target_variable, 1, 0, 0);
    pair.SetProperty("p", 0.0, delta);
    return pair;
}

/// Transforms in the given order, the i-th with a single pair of delta
/// ``deltas[i]``, so each one's predicted delta is that delta.
std::shared_ptr<const std::vector<Transform>> TransformsWithDeltas(
    const std::vector<double>& deltas) {
    // Target variables chosen so the SMIRKS sort in list order; the ranking
    // must not depend on it, but readable names make failures easier to read.
    const std::vector<std::string> targets = {"[*:1]F", "[*:1]I",  "[*:1]N",  "[*:1]O",
                                              "[*:1]S", "[*:1]Br", "[*:1]Cl", "[*:1]P"};
    auto transforms = std::make_shared<std::vector<Transform>>();
    for (std::size_t index = 0; index < deltas.size(); ++index) {
        Transform transform;
        transform.AddPair(PairWithDelta(targets.at(index), deltas[index]));
        transforms->push_back(std::move(transform));
    }
    return transforms;
}

std::vector<std::size_t> Positions(const TransformQuery& query,
                                   const std::shared_ptr<const std::vector<Transform>>& all) {
    std::vector<std::size_t> positions;
    for (std::size_t index = 0; index < query.Size(); ++index) {
        positions.push_back(static_cast<std::size_t>(&query.Get(index) - all->data()));
    }
    return positions;
}

constexpr double NAN_VALUE = std::numeric_limits<double>::quiet_NaN();
constexpr double INF_VALUE = std::numeric_limits<double>::infinity();

// Ported from
// test_query_layer.py::test_analyze_dataframe_returns_queryable_pairs_with_explicit_potency_direction.
TEST(PairQuery, ImprovesAndDecreasesFollowPotencyDirection) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    const PairQuery pairs = analyzer.QueryPairs();

    const PairQuery improving = pairs.WithDelta("pIC50").Improves("pIC50");
    const PairQuery decreasing = pairs.WithDelta("pIC50").Decreases("pIC50");
    const PairQuery lower_is_better = pairs.WithDelta("pIC50").Improves("pIC50", false);

    const std::vector<PairRow> expected_improving = {
        {"methyl_pyridine", "toluene", 1.0}, {"phenol", "hydroxy_pyridine", 1.0},
        {"toluene", "phenol", 1.0},          {"toluene", "aniline", 0.5},
        {"aniline", "phenol", 0.5},          {"methyl_pyridine", "hydroxy_pyridine", 3.0},
    };
    const std::vector<PairRow> expected_decreasing = {
        {"toluene", "methyl_pyridine", -1.0}, {"hydroxy_pyridine", "phenol", -1.0},
        {"phenol", "toluene", -1.0},          {"phenol", "aniline", -0.5},
        {"aniline", "toluene", -0.5},         {"hydroxy_pyridine", "methyl_pyridine", -3.0},
    };
    EXPECT_EQ(pairs.Size(), 12U);
    EXPECT_EQ(PairRows(improving), expected_improving);
    EXPECT_EQ(PairRows(decreasing), expected_decreasing);
    EXPECT_EQ(PairRows(lower_is_better), expected_decreasing);
    EXPECT_EQ(PairRows(pairs.Decreases("pIC50", false)), expected_improving);

    // The exported delta columns: the filter's property, once.
    EXPECT_TRUE(pairs.GetDeltaProperties().empty());
    EXPECT_EQ(improving.GetDeltaProperties(), std::vector<std::string>{"pIC50"});
    EXPECT_EQ(pairs.Improves("pIC50").GetDeltaProperties(), std::vector<std::string>{"pIC50"});
}

// Ported from test_query_layer.py::test_pair_query_filters_unchanged_property_delta.
TEST(PairQuery, UnchangedKeepsZeroDeltas) {
    const Analyzer analyzer = AnalyzeRows(NeutralRows());
    const PairQuery pairs = analyzer.QueryPairs();

    const PairQuery unchanged = pairs.Unchanged("pIC50");

    const std::vector<PairRow> expected = {{"toluene", "phenol", 0.0}, {"phenol", "toluene", 0.0}};
    EXPECT_EQ(PairRows(unchanged), expected);
    EXPECT_EQ(unchanged.GetDeltaProperties(), std::vector<std::string>{"pIC50"});
    EXPECT_EQ(pairs.Improves("pIC50").Size(), 0U);
    EXPECT_EQ(pairs.Decreases("pIC50").Size(), 0U);
}

// Ported from
// test_query_layer.py::test_pair_query_filters_constant_and_r_group_regions_with_smarts.
TEST(PairQuery, SmartsFiltersMatchConstantAndVariableRegions) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    const PairQuery pairs = analyzer.QueryPairs();

    const PairQuery phenyl_constant = pairs.WhereConstantMatches("c1ccccc1");
    const PairQuery methyl_to_hydroxyl =
        pairs.WhereFromMatches("[#6]").WhereToMatches("[#8]").Improves("pIC50");
    const PairQuery explicit_variables = pairs.WhereVariablesMatch("[#6]", "[#8]");

    using Ids = std::vector<std::pair<std::string, std::string>>;
    EXPECT_EQ(PairIds(phenyl_constant), (Ids{{"toluene", "phenol"},
                                             {"toluene", "aniline"},
                                             {"phenol", "toluene"},
                                             {"phenol", "aniline"},
                                             {"aniline", "toluene"},
                                             {"aniline", "phenol"}}));
    for (std::size_t index = 0; index < phenyl_constant.Size(); ++index) {
        EXPECT_EQ(phenyl_constant.Get(index).GetConstantSmiles(), "[*:1]c1ccccc1");
    }
    EXPECT_EQ(PairRows(methyl_to_hydroxyl),
              (std::vector<PairRow>{{"toluene", "phenol", 1.0},
                                    {"methyl_pyridine", "hydroxy_pyridine", 3.0}}));
    EXPECT_EQ(PairIds(explicit_variables),
              (Ids{{"toluene", "phenol"}, {"methyl_pyridine", "hydroxy_pyridine"}}));
    // A SMARTS filter adds no delta column.
    EXPECT_TRUE(explicit_variables.GetDeltaProperties().empty());

    // One side unset filters on the other side alone.
    EXPECT_EQ(PairIds(pairs.WhereVariablesMatch("[#8]", std::nullopt)),
              (Ids{{"phenol", "toluene"},
                   {"phenol", "aniline"},
                   {"hydroxy_pyridine", "methyl_pyridine"}}));
    EXPECT_EQ(PairIds(pairs.WhereVariablesMatch(std::nullopt, "[#7]")),
              (Ids{{"toluene", "methyl_pyridine"},
                   {"phenol", "hydroxy_pyridine"},
                   {"toluene", "aniline"},
                   {"phenol", "aniline"}}));
    EXPECT_EQ(pairs.WhereVariablesMatch(std::nullopt, std::nullopt).Size(), pairs.Size());
}

// Ported from
// test_query_layer.py::test_pair_query_smarts_filters_report_invalid_smarts_as_value_error.
TEST(PairQuery, InvalidSmartsThrows) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    const PairQuery pairs = analyzer.QueryPairs();

    try {
        static_cast<void>(pairs.WhereConstantMatches("["));
        FAIL() << "expected InvalidQueryError";
    } catch (const InvalidQueryError& error) {
        EXPECT_STREQ(error.what(), "invalid SMARTS: [");
    }
    EXPECT_THROW(static_cast<void>(pairs.WhereToMatches("[")), InvalidQueryError);
    EXPECT_THROW(static_cast<void>(pairs.WhereVariablesMatch(std::nullopt, "[")),
                 InvalidQueryError);
}

TEST(PairQuery, NonAsciiSmartsThrowsLikeOemmpa) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    const PairQuery pairs = analyzer.QueryPairs();

    // oemmpa 6.0.0's where_from_matches("[Ö]") raised ValueError with this
    // message (task14-scratch/non_ascii_smarts.py); the SMARTS is UTF-8.
    try {
        static_cast<void>(pairs.WhereFromMatches("[\xc3\x96]"));
        FAIL() << "expected InvalidQueryError";
    } catch (const InvalidQueryError& error) {
        EXPECT_EQ(std::string(error.what()), "invalid SMARTS: [\xc3\x96]");
    }
}

TEST(PairQuery, ChainingSharesPairs) {
    auto list = std::make_shared<std::vector<MatchedPair>>();
    list->reserve(1000);
    for (std::size_t index = 0; index < 1000; ++index) {
        // Sources alternate methyl and hydroxyl; deltas alternate sign in
        // runs of three, so both filters drop pairs the other keeps.
        const bool hydroxyl = index % 2 == 1;
        MatchedPair pair(static_cast<unsigned int>(index), static_cast<unsigned int>(index + 1),
                         "s" + std::to_string(index), "t" + std::to_string(index),
                         hydroxyl ? "Oc1ccccc1" : "Cc1ccccc1", "Nc1ccccc1", "[*:1]c1ccccc1",
                         hydroxyl ? "[*:1]O" : "[*:1]C", "[*:1]N", 1, 0, 0);
        pair.SetProperty("p", 0.0, (index / 3) % 2 == 0 ? 1.0 : -1.0);
        list->push_back(std::move(pair));
    }
    const PairQuery q(list);

    const auto r = q.Improves("p").WhereFromMatches("[OH]");

    std::vector<const MatchedPair*> expected;
    for (const MatchedPair& pair : *list) {
        if (pair.GetSourceVariableSmiles() == "[*:1]O" && pair.GetPropertyDelta("p") > 0) {
            expected.push_back(&pair);
        }
    }
    ASSERT_EQ(r.Size(), expected.size());
    ASSERT_GT(r.Size(), 0U);
    EXPECT_EQ(&r.Get(0), &(*list)[1]);
    for (std::size_t index = 0; index < r.Size(); ++index) {
        EXPECT_EQ(&r.Get(index), expected[index]);
    }
    EXPECT_EQ(r.GetPairs().size(), expected.size());
}

TEST(PairQuery, EmptyListFiltersToEmpty) {
    const PairQuery empty(std::make_shared<const std::vector<MatchedPair>>());

    EXPECT_EQ(empty.Size(), 0U);
    EXPECT_TRUE(empty.GetPairs().empty());
    EXPECT_EQ(empty.WithDelta("p").Size(), 0U);
    EXPECT_EQ(empty.Improves("p").Size(), 0U);
    EXPECT_EQ(empty.Decreases("p", false).Size(), 0U);
    EXPECT_EQ(empty.Unchanged("p").Size(), 0U);
    EXPECT_EQ(empty.WhereConstantMatches("c1ccccc1").Size(), 0U);
    EXPECT_EQ(empty.WhereFromMatches("[#6]").Size(), 0U);
    EXPECT_EQ(empty.WhereToMatches("[#8]").Size(), 0U);
    EXPECT_EQ(empty.WhereVariablesMatch("[#6]", "[#8]").Size(), 0U);
    // The SMARTS is compiled before any pair is read, as oemmpa did.
    EXPECT_THROW(static_cast<void>(empty.WhereFromMatches("[")), InvalidQueryError);
    EXPECT_THROW(static_cast<void>(empty.Get(0)), std::out_of_range);
}

// Pinned from oemmpa's rules, not a test of its own: a delta compares as a
// Python float does, so NaN is neither above, below nor equal to zero, and a
// pair without the property raises.
TEST(PairQuery, NanDeltaMatchesNoDirectionFilter) {
    auto list = std::make_shared<std::vector<MatchedPair>>();
    list->push_back(PairWithDelta("[*:1]N", NAN_VALUE));
    list->push_back(PairWithDelta("[*:1]O", 1.0));
    list->push_back(PairWithDelta("[*:1]F", -1.0));
    list->push_back(PairWithDelta("[*:1]Cl", 0.0));
    const PairQuery pairs(list);

    ASSERT_EQ(pairs.Improves("p").Size(), 1U);
    EXPECT_EQ(&pairs.Improves("p").Get(0), &(*list)[1]);
    ASSERT_EQ(pairs.Decreases("p").Size(), 1U);
    EXPECT_EQ(&pairs.Decreases("p").Get(0), &(*list)[2]);
    ASSERT_EQ(pairs.Unchanged("p").Size(), 1U);
    EXPECT_EQ(&pairs.Unchanged("p").Get(0), &(*list)[3]);

    EXPECT_THROW(static_cast<void>(pairs.Improves("missing")), MissingPropertyError);
}

TEST(PairQuery, WithDeltaAddsEachPropertyOnce) {
    const PairQuery pairs(std::make_shared<const std::vector<MatchedPair>>());

    const PairQuery both = pairs.WithDelta("a").WithDelta("b").WithDelta("a").Improves("b");

    EXPECT_EQ(both.GetDeltaProperties(), (std::vector<std::string>{"a", "b"}));
}

TEST(PairQuery, NullListThrows) {
    EXPECT_THROW(PairQuery(std::shared_ptr<const std::vector<MatchedPair>>()),
                 std::invalid_argument);
}

// Ported from test_query_layer.py::test_transform_query_ranks_improving_transforms_with_statistics.
TEST(TransformQuery, RanksImprovingTransformsWithStatistics) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const TransformQuery improving =
        analyzer.QueryTransforms().WithStatistics("pIC50").Improves("pIC50");
    const TransformQuery top_transform = improving.Top(1);

    ASSERT_EQ(top_transform.Size(), 1U);
    EXPECT_EQ(top_transform.Get(0).GetTransformSmiles(), "[*:1]C>>[*:1]O");
    EXPECT_EQ(top_transform.Get(0).GetEvidenceCount(), 2U);
    const TransformStatistics* row = top_transform.FindStatistics(0);
    ASSERT_NE(row, nullptr);
    EXPECT_EQ(row->property_name, "pIC50");
    EXPECT_DOUBLE_EQ(row->PredictedDelta(), 2.0);
    EXPECT_EQ(row->count, 2U);
    ASSERT_TRUE(row->std.has_value());
    EXPECT_DOUBLE_EQ(*row->std, std::sqrt(2.0));
    ASSERT_TRUE(row->p_value.has_value());
    EXPECT_NEAR(*row->p_value, 0.29516723530086664, 1e-10);

    EXPECT_EQ(Predictions(improving),
              (std::vector<PredictionRow>{
                  {"[*:1]C>>[*:1]O", 2.0}, {"[*:1]C>>[*:1]N", 0.5}, {"[*:1]N>>[*:1]O", 0.5}}));
    EXPECT_EQ(Predictions(analyzer.QueryTransforms().WithStatistics("pIC50").Decreases("pIC50")),
              (std::vector<PredictionRow>{
                  {"[*:1]O>>[*:1]C", -2.0}, {"[*:1]N>>[*:1]C", -0.5}, {"[*:1]O>>[*:1]N", -0.5}}));
}

// Ported from test_query_layer.py::test_transform_query_filters_unchanged_predicted_delta.
TEST(TransformQuery, UnchangedKeepsZeroPredictedDeltas) {
    const Analyzer analyzer = AnalyzeRows(NeutralRows());
    const TransformQuery with_statistics = analyzer.QueryTransforms().WithStatistics("pIC50");

    EXPECT_EQ(Predictions(with_statistics.Unchanged("pIC50")),
              (std::vector<PredictionRow>{{"[*:1]C>>[*:1]O", 0.0}, {"[*:1]O>>[*:1]C", 0.0}}));
    EXPECT_EQ(with_statistics.Improves("pIC50").Size(), 0U);
    EXPECT_EQ(with_statistics.Decreases("pIC50").Size(), 0U);
}

// Ported from test_query_layer.py::test_objective_aggregation_propagates_to_transform_predictions,
// whose analysis.objective(...).transforms is QueryTransforms(objective).
TEST(TransformQuery, ObjectiveAggregationSelectsPredictedDelta) {
    // Three C->O pairs with deltas {4.0, 1.0, 1.5}, so the average (2.167)
    // differs from the median (1.5).
    const Analyzer analyzer = AnalyzeRows({
        {"Cc1ccccc1", "a", 5.0},
        {"Oc1ccccc1", "b", 9.0},
        {"Cc1ccccc1F", "c", 5.0},
        {"Oc1ccccc1F", "d", 6.0},
        {"Cc1ccc(F)cc1", "e", 5.0},
        {"Oc1ccc(F)cc1", "f", 6.5},
    });

    const TransformQuery by_average =
        analyzer.QueryTransforms(Objective{"pIC50", Direction::INCREASE, Aggregation::AVG})
            .Improves();
    const TransformQuery by_median =
        analyzer.QueryTransforms(Objective{"pIC50", Direction::INCREASE, Aggregation::MEDIAN})
            .Improves();

    // The whole ranking, ties included: equal predictions keep the
    // transforms' SMIRKS order.
    EXPECT_EQ(Predictions(by_average), (std::vector<PredictionRow>{
                                           {"[*:1]C>>[*:1]O", 2.1666666666666665},
                                           {"[*:1]c1ccc(cc1)C>>[*:1]c1ccc(cc1)O", 1.5},
                                           {"[*:1]c1ccccc1C>>[*:1]c1ccc(cc1)O", 1.5},
                                           {"[*:1]c1ccccc1F>>[*:1]c1ccccc1", 1.5},
                                           {"[*:1]F>>[*:1][H]", 1.375},
                                           {"[*:1]c1ccc(cc1)F>>[*:1]c1ccccc1", 1.25},
                                           {"[*:1]c1ccc(cc1)C>>[*:1]c1ccccc1O", 1.0},
                                           {"[*:1]c1ccccc1C>>[*:1]c1ccccc1O", 1.0},
                                           {"[*:1]c1ccccc1O>>[*:1]c1ccc(cc1)O", 0.5},
                                           {"[*:1]c1ccccc1F>>[*:1]c1ccc(cc1)F", 0.25},
                                           {"[*:1]c1ccccc1[*:2]>>[*:1]c1ccc(cc1)[*:2]", 0.25},
                                       }));
    EXPECT_EQ(Predictions(by_median), (std::vector<PredictionRow>{
                                          {"[*:1]C>>[*:1]O", 1.5},
                                          {"[*:1]c1ccc(cc1)C>>[*:1]c1ccc(cc1)O", 1.5},
                                          {"[*:1]c1ccccc1C>>[*:1]c1ccc(cc1)O", 1.5},
                                          {"[*:1]c1ccccc1F>>[*:1]c1ccccc1", 1.5},
                                          {"[*:1]F>>[*:1][H]", 1.25},
                                          {"[*:1]c1ccc(cc1)F>>[*:1]c1ccccc1", 1.25},
                                          {"[*:1]c1ccc(cc1)C>>[*:1]c1ccccc1O", 1.0},
                                          {"[*:1]c1ccccc1C>>[*:1]c1ccccc1O", 1.0},
                                          {"[*:1]c1ccccc1O>>[*:1]c1ccc(cc1)O", 0.5},
                                          {"[*:1]c1ccccc1F>>[*:1]c1ccc(cc1)F", 0.25},
                                          {"[*:1]c1ccccc1[*:2]>>[*:1]c1ccc(cc1)[*:2]", 0.25},
                                      }));
    EXPECT_EQ(by_median.GetAggregation(), Aggregation::MEDIAN);
}

// oemmpa sorts with Python's stable list.sort, reverse=True for improves:
// equal predictions keep their input order in both directions, and NaN
// passes no filter. Expected orders from oemmpa's TransformQuery over
// stand-in transforms with the same predictions (query_reference.py).
TEST(TransformQuery, RankingTiesKeepInputOrderAndDropNan) {
    const auto improving_list =
        TransformsWithDeltas({1.0, 2.0, 1.0, 2.0, NAN_VALUE, 0.0, INF_VALUE});
    const auto decreasing_list =
        TransformsWithDeltas({-1.0, -2.0, -1.0, -2.0, NAN_VALUE, 0.0, -INF_VALUE});
    const auto unchanged_list = TransformsWithDeltas({0.0, NAN_VALUE, 1.0, 0.0});

    EXPECT_EQ(Positions(TransformQuery(improving_list).Improves("p"), improving_list),
              (std::vector<std::size_t>{6, 1, 3, 0, 2}));
    EXPECT_EQ(Positions(TransformQuery(decreasing_list).Decreases("p"), decreasing_list),
              (std::vector<std::size_t>{6, 1, 3, 0, 2}));
    EXPECT_EQ(Positions(TransformQuery(unchanged_list).Unchanged("p"), unchanged_list),
              (std::vector<std::size_t>{0, 3}));
    // Lower-is-better improves ranks as decreases does.
    EXPECT_EQ(Positions(TransformQuery(decreasing_list).Improves("p", false), decreasing_list),
              (std::vector<std::size_t>{6, 1, 3, 0, 2}));
}

// oemmpa's with_statistics keeps the query's direction and aggregation when
// they are not given, and improves() without a property reads the attached
// statistics.
TEST(TransformQuery, WithStatisticsKeepsUnsetDirectionAndAggregation) {
    const auto list = TransformsWithDeltas({-1.0, 2.0, -3.0});
    const TransformQuery lower =
        TransformQuery(list).WithStatistics("p", false, Aggregation::MEDIAN);

    const TransformQuery again = lower.WithStatistics("p");

    EXPECT_FALSE(again.GetHigherIsBetter());
    EXPECT_EQ(again.GetAggregation(), Aggregation::MEDIAN);
    EXPECT_EQ(again.GetPropertyName(), std::optional<std::string>("p"));
    EXPECT_EQ(Positions(again.Improves(), list), (std::vector<std::size_t>{2, 0}));
    EXPECT_EQ(Positions(again.Improves(std::nullopt, true), list), (std::vector<std::size_t>{1}));
    // The result keeps the query's own direction, not the one passed in.
    EXPECT_FALSE(again.Improves(std::nullopt, true).GetHigherIsBetter());
}

TEST(TransformQuery, PropertyIsRequiredWithoutStatistics) {
    const TransformQuery query(TransformsWithDeltas({1.0}));

    EXPECT_FALSE(query.GetStatistics().has_value());
    EXPECT_FALSE(query.GetPropertyName().has_value());
    try {
        static_cast<void>(query.Improves());
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "property_name is required");
    }
    EXPECT_THROW(static_cast<void>(query.Unchanged()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(query.Decreases()), std::invalid_argument);

    // Naming the property computes the statistics on the fly.
    const TransformQuery improving = query.Improves("p");
    ASSERT_TRUE(improving.GetStatistics().has_value());
    EXPECT_EQ(improving.GetStatistics()->size(), 1U);
    EXPECT_EQ(improving.Size(), 1U);
}

// The statistics cover the query's own transforms, as oemmpa computed them
// over self._transforms.
TEST(TransformQuery, StatisticsCoverOnlySelectedTransforms) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const TransformQuery top_two = analyzer.QueryTransforms().Top(2);
    const TransformQuery with_statistics = top_two.WithStatistics("pIC50");

    EXPECT_EQ(TransformNames(top_two),
              (std::vector<std::string>{"[*:1]C>>[*:1]N", "[*:1]C>>[*:1]O"}));
    ASSERT_TRUE(with_statistics.GetStatistics().has_value());
    std::vector<std::string> rows;
    for (const TransformStatistics& row : *with_statistics.GetStatistics()) {
        rows.push_back(row.transform);
    }
    EXPECT_EQ(rows, (std::vector<std::string>{"[*:1]C>>[*:1]N", "[*:1]C>>[*:1]O"}));
    EXPECT_EQ(analyzer.QueryTransforms().Size(), 8U);
    EXPECT_EQ(analyzer.QueryTransforms().Top(100).Size(), 8U);
    EXPECT_EQ(analyzer.QueryTransforms().Top(0).Size(), 0U);
}

TEST(TransformQuery, MinCountDropsSparseTransforms) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const TransformQuery query =
        analyzer.QueryTransforms().WithStatistics("pIC50", true, Aggregation::AVG, 2);

    ASSERT_TRUE(query.GetStatistics().has_value());
    EXPECT_EQ(query.GetStatistics()->size(), 4U);
    // A transform without a row is kept by WithStatistics but passes no filter.
    EXPECT_EQ(query.Size(), 8U);
    EXPECT_EQ(query.FindStatistics(0), nullptr);
    EXPECT_EQ(Predictions(query.Improves()), (std::vector<PredictionRow>{{"[*:1]C>>[*:1]O", 2.0}}));
    EXPECT_EQ(Predictions(query.Unchanged()),
              (std::vector<PredictionRow>{{"[*:1]c1ccccc1>>[*:1]c1ccccn1", 0.0},
                                          {"[*:1]c1ccccn1>>[*:1]c1ccccc1", 0.0}}));
    EXPECT_THROW(static_cast<void>(
                     analyzer.QueryTransforms().WithStatistics("pIC50", true, Aggregation::AVG, 0)),
                 std::invalid_argument);
}

TEST(TransformQuery, EmptyAnalyzerIsEmpty) {
    Analyzer analyzer;
    analyzer.Analyze();

    EXPECT_EQ(analyzer.QueryPairs().Size(), 0U);
    const TransformQuery transforms = analyzer.QueryTransforms();
    EXPECT_EQ(transforms.Size(), 0U);
    EXPECT_TRUE(transforms.GetTransforms().empty());
    EXPECT_EQ(transforms.Improves("p").Size(), 0U);
    EXPECT_EQ(transforms.Top(3).Size(), 0U);

    const TransformQuery with_objective = analyzer.QueryTransforms(Objective{"p"});
    EXPECT_EQ(with_objective.Size(), 0U);
    ASSERT_TRUE(with_objective.GetStatistics().has_value());
    EXPECT_TRUE(with_objective.GetStatistics()->empty());
    EXPECT_EQ(with_objective.Improves().Size(), 0U);
    EXPECT_EQ(with_objective.Unchanged().Size(), 0U);
}

TEST(TransformQuery, QueriesRequireAnalysis) {
    Analyzer analyzer;
    analyzer.AddMolecule("Cc1ccccc1", "toluene");

    EXPECT_THROW(static_cast<void>(analyzer.QueryPairs()), AnalysisStateError);
    EXPECT_THROW(static_cast<void>(analyzer.QueryTransforms()), AnalysisStateError);
}

TEST(TransformQuery, ObjectiveDirectionSetsRanking) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const TransformQuery lower = analyzer.QueryTransforms(Objective{"pIC50", Direction::DECREASE});

    EXPECT_FALSE(lower.GetHigherIsBetter());
    EXPECT_EQ(Predictions(lower.Improves()),
              (std::vector<PredictionRow>{
                  {"[*:1]O>>[*:1]C", -2.0}, {"[*:1]N>>[*:1]C", -0.5}, {"[*:1]O>>[*:1]N", -0.5}}));
    EXPECT_THROW(
        static_cast<void>(analyzer.QueryTransforms(Objective{"pIC50", static_cast<Direction>(7)})),
        std::invalid_argument);
}

TEST(Objective, ValidateRejectsUnknownEnumerators) {
    EXPECT_NO_THROW(Objective{"p"}.Validate());
    EXPECT_TRUE(Objective{"p"}.HigherIsBetter());
    EXPECT_FALSE((Objective{"p", Direction::DECREASE}.HigherIsBetter()));

    try {
        Objective{"p", static_cast<Direction>(7)}.Validate();
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "unsupported objective direction: 7");
    }
    try {
        Objective{"p", Direction::INCREASE, static_cast<Aggregation>(9)}.Validate();
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "unsupported aggregation: 9");
    }
}

} // namespace
} // namespace vallis::chem::mmpa::test
