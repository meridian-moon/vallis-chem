#include <gtest/gtest.h>

#include "vallis/chem/mmpa/delta_statistics.h"
#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/rule_environment_statistics.h"
#include "vallis/chem/mmpa/rule_selection.h"
#include "vallis/chem/mmpa/statistics.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// Expected values come from oemmpa 6.0.0 run on the same inputs: the stored
// rows and the ported tests from task15-scratch/reference.py, the ties, NaN and
// rule-view cases from task15-scratch/synthetic.py (rows built directly as
// RuleEnvironmentStatisticsResult). The stored rows below are the rows those
// oemmpa stores returned, copied field by field.

namespace vallis::chem::mmpa::test {
namespace {

// The environments oemmpa stored for a methyl or hydroxyl on benzene, by radius.
const char* const SMARTS[] = {
    "A{0:[#0;X1;H0;+0;!R:1]};B{}",
    "A{0:[#0;X1;H0;+0;!R:1],1:[c;X3;H0;+0;R]};B{0-1}",
    "A{0:[#0;X1;H0;+0;!R:1],1:[c;X3;H0;+0;R],2:[c;X3;H1;+0;R],3:[c;X3;H1;+0;R]};B{0-1,1:2,1:3}",
    "A{0:[#0;X1;H0;+0;!R:1],1:[c;X3;H0;+0;R],2:[c;X3;H1;+0;R],3:[c;X3;H1;+0;R],4:[c;X3;H1;+0;R],"
    "5:[c;X3;H1;+0;R]};B{0-1,1:2,1:3,2:4,3:5}",
    "A{0:[#0;X1;H0;+0;!R:1],1:[c;X3;H0;+0;R],2:[c;X3;H1;+0;R],3:[c;X3;H1;+0;R],4:[c;X3;H1;+0;R],"
    "5:[c;X3;H1;+0;R],6:[c;X3;H1;+0;R]};B{0-1,1:2,1:3,2:4,3:5,4:6,5:6}",
    "A{0:[#0;X1;H0;+0;!R:1],1:[c;X3;H0;+0;R],2:[c;X3;H1;+0;R],3:[c;X3;H1;+0;R],4:[c;X3;H1;+0;R],"
    "5:[c;X3;H1;+0;R],6:[c;X3;H1;+0;R]};B{0-1,1:2,1:3,2:4,3:5,4:6,5:6}",
};
const char* const PSEUDO_SMILES[] = {
    "A{0:[*:1]};B{}",
    "A{0:[*:1],1:c};B{0-1}",
    "A{0:[*:1],1:c,2:c,3:c};B{0-1,1:2,1:3}",
    "A{0:[*:1],1:c,2:c,3:c,4:c,5:c};B{0-1,1:2,1:3,2:4,3:5}",
    "A{0:[*:1],1:c,2:c,3:c,4:c,5:c,6:c};B{0-1,1:2,1:3,2:4,3:5,4:6,5:6}",
    "A{0:[*:1],1:c,2:c,3:c,4:c,5:c,6:c};B{0-1,1:2,1:3,2:4,3:5,4:6,5:6}",
};
// Radius r's parent is radius r - 1's SMARTS, except at radius 5, whose
// environment equals radius 4's and is its own parent.
const char* const PARENT_SMARTS[] = {"", SMARTS[0], SMARTS[1], SMARTS[2], SMARTS[3], SMARTS[5]};

const char* const C1 = "[*:1]C";
const char* const O1 = "[*:1]O";
const char* const N1 = "[*:1]N";
const char* const C_TO_O = "[*:1]C>>[*:1]O";
const char* const O_TO_C = "[*:1]O>>[*:1]C";

RuleEnvironmentStatistics Row(std::uint64_t id, const std::string& property_name,
                              const std::string& from_smiles, const std::string& to_smiles,
                              unsigned int radius, std::string smarts, std::string pseudo_smiles,
                              std::string parent_smarts, std::uint32_t count, double avg,
                              double median) {
    DeltaStatistics statistics;
    statistics.count = count;
    statistics.avg = avg;
    statistics.median = median;
    return RuleEnvironmentStatistics(id, property_name, from_smiles, to_smiles, radius,
                                     std::move(smarts), std::move(pseudo_smiles),
                                     std::move(parent_smarts), statistics, "");
}

// A stored benzene row: rule environment `id` at `radius`, one pair.
RuleEnvironmentStatistics BenzeneRow(std::uint64_t id, const std::string& from_smiles,
                                     const std::string& to_smiles, unsigned int radius,
                                     double delta) {
    return Row(id, "pIC50", from_smiles, to_smiles, radius, SMARTS[radius], PSEUDO_SMILES[radius],
               PARENT_SMARTS[radius], 1, delta, delta);
}

// oemmpa's _store_with_toluene_phenol_statistics (mmpdb index mode).
std::vector<RuleEnvironmentStatistics> ToluenePhenolRows() {
    std::vector<RuleEnvironmentStatistics> rows;
    for (unsigned int radius = 0; radius <= 5; ++radius) {
        rows.push_back(BenzeneRow(radius + 1, C1, O1, radius, 1.5));
    }
    return rows;
}

// oemmpa's _store_with_openeye_native_toluene_phenol_statistics.
std::vector<RuleEnvironmentStatistics> NativeToluenePhenolRows() {
    std::vector<RuleEnvironmentStatistics> rows = ToluenePhenolRows();
    for (unsigned int radius = 0; radius <= 5; ++radius) {
        rows.push_back(BenzeneRow(radius + 7, O1, C1, radius, -1.5));
    }
    return rows;
}

// oemmpa's _store_with_toluene_aniline_statistics.
std::vector<RuleEnvironmentStatistics> TolueneAnilineRows() {
    std::vector<RuleEnvironmentStatistics> rows;
    for (unsigned int radius = 0; radius <= 5; ++radius) {
        rows.push_back(BenzeneRow(radius + 1, C1, N1, radius, 1.0));
    }
    return rows;
}

// A synthetic row: only id, property, transform, radius, count and the
// environment matter to selection.
RuleEnvironmentStatistics Synthetic(std::uint64_t id, const std::string& from_smiles,
                                    const std::string& to_smiles, unsigned int radius,
                                    std::uint32_t count, const std::string& environment = "e",
                                    const std::string& property_name = "p", double avg = 1.0,
                                    double median = 2.0) {
    return Row(id, property_name, from_smiles, to_smiles, radius, environment, environment + "ps",
               "", count, avg, median);
}

using IdRow = std::tuple<std::uint64_t, std::string, unsigned int>;

std::vector<IdRow> Ids(const std::vector<RuleEnvironmentStatistics>& rows) {
    std::vector<IdRow> ids;
    for (const RuleEnvironmentStatistics& row : rows) {
        ids.emplace_back(row.GetRuleEnvironmentId(), row.GetTransformSmiles(), row.GetRadius());
    }
    return ids;
}

std::vector<std::uint64_t> IdList(const std::vector<RuleEnvironmentStatistics>& rows) {
    std::vector<std::uint64_t> ids;
    for (const RuleEnvironmentStatistics& row : rows) {
        ids.push_back(row.GetRuleEnvironmentId());
    }
    return ids;
}

std::vector<unsigned int> Radii(const std::vector<RuleEnvironmentStatistics>& rows) {
    std::vector<unsigned int> radii;
    for (const RuleEnvironmentStatistics& row : rows) {
        radii.push_back(row.GetRadius());
    }
    return radii;
}

RuleSelection Native() {
    RuleSelection selection;
    selection.rule_view = RuleView::OPENEYE_NATIVE;
    return selection;
}

template <typename Error, typename Callable>
void ExpectMessage(Callable&& callable, const std::string& message) {
    try {
        callable();
        ADD_FAILURE() << "expected an exception with message: " << message;
    } catch (const Error& error) {
        EXPECT_EQ(std::string(error.what()), message);
    }
}

// test_rule_environment_statistics_collection_filters_rows
TEST(RuleSelection, FiltersRowsByRadiusTransformPairsAndSmarts) {
    const std::vector<RuleEnvironmentStatistics> rows = ToluenePhenolRows();

    RuleSelection radius_zero;
    radius_zero.min_radius = 0;
    radius_zero.max_radius = 0;
    EXPECT_EQ(Ids(filter_rule_environments(rows, radius_zero)),
              (std::vector<IdRow>{{1, C_TO_O, 0}}));

    EXPECT_EQ(IdList(filter_rule_environments(rows, {}, rows[0].GetTransformSmiles())),
              (std::vector<std::uint64_t>{1, 2, 3, 4, 5, 6}));

    RuleSelection two_pairs;
    two_pairs.min_pairs = 2;
    EXPECT_TRUE(filter_rule_environments(rows, two_pairs).empty());

    RuleSelection oxygen;
    oxygen.variable_smarts = "O";
    EXPECT_EQ(IdList(filter_rule_environments(rows, oxygen)),
              (std::vector<std::uint64_t>{1, 2, 3, 4, 5, 6}));

    RuleSelection nitrogen;
    nitrogen.variable_smarts = "N";
    EXPECT_TRUE(filter_rule_environments(rows, nitrogen).empty());
}

// test_rule_environment_statistics_collection_uses_smarts_substructure_matching
TEST(RuleSelection, VariableSmartsMatchesSmartsSemantics) {
    const std::vector<RuleEnvironmentStatistics> rows = TolueneAnilineRows();
    const std::vector<std::uint64_t> all = {1, 2, 3, 4, 5, 6};

    RuleSelection symbol;
    symbol.variable_smarts = "[*:1][N]";
    RuleSelection atomic_number;
    atomic_number.variable_smarts = "[*:1][#7]";
    RuleSelection oxygen;
    oxygen.variable_smarts = "[*:1][#8]";

    EXPECT_EQ(IdList(filter_rule_environments(rows, symbol)), all);
    EXPECT_EQ(IdList(filter_rule_environments(rows, atomic_number)), all);
    EXPECT_TRUE(filter_rule_environments(rows, oxygen).empty());
}

// test_rule_environment_statistics_collection_reports_invalid_smarts_filter
TEST(RuleSelection, InvalidVariableSmartsThrows) {
    RuleSelection selection;
    selection.variable_smarts = "[";
    ExpectMessage<InvalidQueryError>(
        [&] { filter_rule_environments(ToluenePhenolRows(), selection); }, "invalid SMARTS: [");
    // oemmpa compiled the SMARTS before looking at any row, and before the
    // where expression.
    ExpectMessage<InvalidQueryError>([&] { filter_rule_environments({}, selection); },
                                     "invalid SMARTS: [");
    selection.where = "avg > 1";
    ExpectMessage<InvalidQueryError>(
        [&] { filter_rule_environments(ToluenePhenolRows(), selection); }, "invalid SMARTS: [");
}

// test_rule_selection_options_compose_with_filtering_and_prediction
TEST(RuleSelection, SelectionComposesWithFilteringAndPrediction) {
    const std::vector<RuleEnvironmentStatistics> rows = ToluenePhenolRows();
    RuleSelection selection;
    selection.property_name = "pIC50";
    selection.min_radius = 2;
    selection.max_radius = 4;
    selection.min_pairs = 0;
    selection.score = RuleScore::SMALLEST_RADIUS; // oemmpa's " -min-radius"

    EXPECT_EQ(Radii(filter_rule_environments(rows, selection, C_TO_O)),
              (std::vector<unsigned int>{2, 3, 4}));

    const RuleEnvironmentPrediction low_level =
        predict_rule_environment_delta(rows, C_TO_O, selection);
    EXPECT_EQ(low_level.rule_environment_id, 3U);
    EXPECT_EQ(low_level.radius, 2U);
    EXPECT_FALSE(low_level.predicted_value.has_value());

    // oemmpa's predict_property_delta(store, ..., value=6.0) read the same
    // rows from the store; Python composes it from these two calls.
    const RuleEnvironmentPrediction with_value =
        predict_rule_environment_delta(rows, C_TO_O, selection, 6.0);
    EXPECT_EQ(with_value.radius, 2U);
    EXPECT_DOUBLE_EQ(with_value.predicted_delta, 1.5);
    ASSERT_TRUE(with_value.predicted_value.has_value());
    EXPECT_DOUBLE_EQ(*with_value.predicted_value, 7.5);
    EXPECT_EQ(with_value.smarts, SMARTS[2]);
    EXPECT_EQ(with_value.pseudosmiles, PSEUDO_SMILES[2]);
}

// test_selection_alias_compose_with_rule_environment_queries
TEST(RuleSelection, SelectsBestEnvironmentPerTransform) {
    RuleSelection selection;
    selection.property_name = "pIC50";
    selection.min_radius = 2;
    selection.max_radius = 4;
    selection.min_pairs = 0;
    selection.variable_smarts = "[*:1][#8]";
    selection.score = RuleScore::SMALLEST_RADIUS;

    const std::vector<RuleEnvironmentStatistics> matches =
        select_rule_environments(ToluenePhenolRows(), selection, C_TO_O);
    EXPECT_EQ(Ids(matches), (std::vector<IdRow>{{3, C_TO_O, 2}}));
}

// test_rule_selection_options_validate_user_facing_filters, plus the order in
// which oemmpa checked the fields.
TEST(RuleSelection, ValidateRejectsUserFacingFilters) {
    EXPECT_NO_THROW(RuleSelection{}.Validate());
    const auto expect = [](RuleSelection selection, const std::string& message) {
        ExpectMessage<std::invalid_argument>([&] { selection.Validate(); }, message);
    };
    RuleSelection selection;
    selection.min_radius = -1;
    expect(selection, "min_radius must be in 0..5");
    selection = {};
    selection.max_radius = 6;
    expect(selection, "max_radius must be in 0..5");
    selection = {};
    selection.min_radius = 3;
    selection.max_radius = 2;
    expect(selection, "min_radius must be less than or equal to max_radius");
    selection = {};
    selection.min_pairs = -1;
    expect(selection, "min_pairs must be greater than or equal to zero");

    selection = {};
    selection.min_radius = -1;
    selection.max_radius = 6;
    expect(selection, "min_radius must be in 0..5");
    selection = {};
    selection.max_radius = 6;
    selection.min_pairs = -1;
    expect(selection, "max_radius must be in 0..5");
    selection = {};
    selection.min_radius = 6;
    selection.max_radius = 2;
    expect(selection, "min_radius must be in 0..5");
    selection = {};
    selection.min_pairs = -1;
    selection.score = static_cast<RuleScore>(99);
    expect(selection, "min_pairs must be greater than or equal to zero");

    // Every selection function validates before it reads a row.
    selection = {};
    selection.min_pairs = -1;
    ExpectMessage<std::invalid_argument>([&] { filter_rule_environments({}, selection); },
                                         "min_pairs must be greater than or equal to zero");
    ExpectMessage<std::invalid_argument>([&] { select_rule_environments({}, selection); },
                                         "min_pairs must be greater than or equal to zero");
    ExpectMessage<std::invalid_argument>(
        [&] { predict_rule_environment_delta({}, C_TO_O, selection); },
        "min_pairs must be greater than or equal to zero");
}

// oemmpa refused an unknown score, aggregation or rule_view string; the C++
// equivalent is an enumerator cast from an out-of-range integer. The checks
// run in oemmpa's order: score, aggregation, rule_view.
TEST(RuleSelection, ValidateRejectsUnknownEnumerators) {
    const auto expect = [](RuleSelection selection, const std::string& message) {
        ExpectMessage<std::invalid_argument>([&] { selection.Validate(); }, message);
    };
    RuleSelection selection;
    selection.score = static_cast<RuleScore>(99);
    expect(selection, "unsupported score: 99");
    selection = {};
    selection.aggregation = static_cast<Aggregation>(98);
    expect(selection, "unsupported aggregation: 98");
    selection = {};
    selection.rule_view = static_cast<RuleView>(97);
    expect(selection, "unsupported rule_view: 97");

    selection = {};
    selection.score = static_cast<RuleScore>(99);
    selection.aggregation = static_cast<Aggregation>(98);
    expect(selection, "unsupported score: 99");
    selection = {};
    selection.aggregation = static_cast<Aggregation>(98);
    selection.rule_view = static_cast<RuleView>(97);
    expect(selection, "unsupported aggregation: 98");

    ExpectMessage<std::invalid_argument>([] { select_rule_view({}, static_cast<RuleView>(97)); },
                                         "unsupported rule_view: 97");
}

// test_rule_environment_statistics_collection_has_explicit_rule_views
TEST(RuleSelection, RuleViewsCollapseOrKeepReverseRows) {
    const std::vector<RuleEnvironmentStatistics> rows = NativeToluenePhenolRows();
    const std::vector<std::uint64_t> forward = {1, 2, 3, 4, 5, 6};

    EXPECT_EQ(IdList(select_rule_view(rows)), forward);
    EXPECT_EQ(IdList(select_rule_view(rows, RuleView::MMPDB_COMPATIBLE)), forward);

    const std::vector<RuleEnvironmentStatistics> default_rows = filter_rule_environments(rows, {});
    EXPECT_EQ(IdList(default_rows), forward);
    EXPECT_EQ(Radii(default_rows), (std::vector<unsigned int>{0, 1, 2, 3, 4, 5}));
    for (const RuleEnvironmentStatistics& row : default_rows) {
        EXPECT_EQ(row.GetTransformSmiles(), C_TO_O);
    }

    EXPECT_EQ(IdList(select_rule_view(rows, RuleView::OPENEYE_NATIVE)),
              (std::vector<std::uint64_t>{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}));
    EXPECT_EQ(IdList(filter_rule_environments(rows, Native())),
              (std::vector<std::uint64_t>{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}));
}

// The mmpdb-compatible view keeps one row per (property, radius, environment,
// unordered variable pair): the smallest (from, to, id), at the position of
// the group's first row. The filters apply after the collapse.
TEST(RuleSelection, MmpdbViewKeepsFirstSeenGroupOrder) {
    const std::vector<RuleEnvironmentStatistics> rows = {
        Synthetic(10, O1, C1, 1, 3, "g2"),      Synthetic(12, C1, N1, 0, 1, "g1"),
        Synthetic(4, C1, O1, 1, 1, "g2"),       Synthetic(1, O1, C1, 0, 1, "g3"),
        Synthetic(20, O1, C1, 0, 1, "g3", "q"), Synthetic(2, O1, C1, 0, 1, "g3"),
    };
    EXPECT_EQ(IdList(select_rule_view(rows)), (std::vector<std::uint64_t>{4, 12, 1, 20}));

    RuleSelection two_pairs;
    two_pairs.min_pairs = 2;
    EXPECT_TRUE(filter_rule_environments(rows, two_pairs).empty());
    two_pairs.rule_view = RuleView::OPENEYE_NATIVE;
    EXPECT_EQ(IdList(filter_rule_environments(rows, two_pairs)), (std::vector<std::uint64_t>{10}));

    RuleSelection property_q;
    property_q.property_name = "q";
    EXPECT_EQ(IdList(filter_rule_environments(rows, property_q)), (std::vector<std::uint64_t>{20}));

    RuleSelection any_pairs;
    any_pairs.min_pairs = 0;
    EXPECT_EQ(IdList(select_rule_environments(rows, any_pairs)),
              (std::vector<std::uint64_t>{12, 4, 1, 20}));
}

// test_rule_environment_statistics_collection_supports_safe_where_filters
TEST(RuleSelection, WhereFiltersCountAndRadius) {
    const std::vector<RuleEnvironmentStatistics> rows = ToluenePhenolRows();
    const auto radii = [&](const std::string& where) {
        RuleSelection selection;
        selection.where = where;
        return Radii(filter_rule_environments(rows, selection));
    };
    const auto rejects = [&](const std::string& where, const std::string& message) {
        RuleSelection selection;
        selection.where = where;
        ExpectMessage<InvalidQueryError>([&] { filter_rule_environments(rows, selection); },
                                         message);
    };

    EXPECT_EQ(radii("count >= 1"), (std::vector<unsigned int>{0, 1, 2, 3, 4, 5}));
    EXPECT_TRUE(radii("count > 1").empty());
    EXPECT_EQ(radii("radius == 5"), (std::vector<unsigned int>{5}));
    EXPECT_EQ(radii("radius >= 4"), (std::vector<unsigned int>{4, 5}));
    EXPECT_EQ(radii("radius <= 1"), (std::vector<unsigned int>{0, 1}));

    rejects("BAD_VARIABLE > 1", "unsupported where variable: BAD_VARIABLE");
    rejects("avg > 0", "unsupported where variable: avg");
    rejects("count != 1", "unsupported where expression: count != 1");
    rejects("count + radius > 1", "unsupported where expression: count + radius > 1");
}

// oemmpa's where grammar: one identifier, one of >= <= == > <, and decimal
// digits, with Python whitespace (Unicode included) allowed around each.
TEST(RuleSelection, WhereGrammarMatchesOemmpa) {
    const std::vector<RuleEnvironmentStatistics> rows = ToluenePhenolRows();
    const auto radii = [&](const std::string& where) {
        RuleSelection selection;
        selection.where = where;
        return Radii(filter_rule_environments(rows, selection));
    };
    const auto rejects = [&](const std::string& where, const std::string& message) {
        RuleSelection selection;
        selection.where = where;
        ExpectMessage<InvalidQueryError>([&] { filter_rule_environments(rows, selection); },
                                         message);
    };
    const std::vector<unsigned int> all = {0, 1, 2, 3, 4, 5};
    const std::vector<unsigned int> below_three = {0, 1, 2};

    EXPECT_TRUE(radii("count>1").empty());
    EXPECT_EQ(radii("  radius<3  "), below_three);
    EXPECT_EQ(radii("radius\t<\t3\n"), below_three);
    EXPECT_EQ(radii("radius < 3\n\n"), below_three);
    EXPECT_EQ(radii("radius\v<\f3"), below_three);
    EXPECT_EQ(radii("radius\x1c<3"), below_three);
    EXPECT_EQ(radii("radius\xc2\xa0<3"), below_three);     // U+00A0
    EXPECT_EQ(radii("radius\xe3\x80\x80<3"), below_three); // U+3000
    EXPECT_EQ(radii("radius<03"), below_three);
    EXPECT_TRUE(radii("count < 1 ").empty());
    // Python's int() has no upper bound, so a huge literal still compares.
    EXPECT_EQ(radii("radius < 99999999999999999999999"), all);
    EXPECT_TRUE(radii("radius > 99999999999999999999999").empty());

    rejects("", "unsupported where expression: ");
    rejects("   ", "unsupported where expression:    ");
    rejects("count", "unsupported where expression: count");
    rejects("count > -1", "unsupported where expression: count > -1");
    rejects("count > 1.0", "unsupported where expression: count > 1.0");
    rejects("count => 1", "unsupported where expression: count => 1");
    rejects("count = 1", "unsupported where expression: count = 1");
    rejects("radius > 0x1", "unsupported where expression: radius > 0x1");
    rejects("1x > 1", "unsupported where expression: 1x > 1");
    rejects("count>=1 extra", "unsupported where expression: count>=1 extra");
    // A full-width digit is not one of [0-9].
    rejects("radius < \xef\xbc\x93", "unsupported where expression: radius < \xef\xbc\x93");
    rejects("_x > 1", "unsupported where variable: _x");
    rejects("x1 > 1", "unsupported where variable: x1");
    rejects("avg>0", "unsupported where variable: avg");
    rejects("avg >", "unsupported where variable: avg");
    rejects("Count > 1", "unsupported where variable: Count");
    rejects("\xc3\xa9 > 1", "unsupported where variable: \xc3\xa9"); // é

    // The expression is parsed even when no row is left to filter.
    RuleSelection selection;
    selection.where = "avg > 1";
    ExpectMessage<InvalidQueryError>([&] { filter_rule_environments({}, selection); },
                                     "unsupported where variable: avg");
    selection.where = "nope";
    ExpectMessage<InvalidQueryError>([&] { predict_rule_environment_delta({}, C_TO_O, selection); },
                                     "unsupported where variable: nope");
}

// test_predict_rule_environment_delta_selects_environment_row; its supporting
// pairs half is DuckDBStore.PredictedRuleEnvironmentHasItsSupportingPair.
TEST(RuleSelection, PredictRuleEnvironmentDeltaSelectsEnvironmentRow) {
    const std::vector<RuleEnvironmentStatistics> rows = ToluenePhenolRows();

    RuleSelection pic50;
    pic50.property_name = "pIC50";
    const RuleEnvironmentPrediction prediction =
        predict_rule_environment_delta(rows, C_TO_O, pic50, 6.0);
    EXPECT_EQ(prediction.transform, C_TO_O);
    EXPECT_EQ(prediction.property_name, "pIC50");
    EXPECT_EQ(prediction.aggregation, Aggregation::AVG);
    EXPECT_EQ(prediction.radius, 5U);
    EXPECT_DOUBLE_EQ(prediction.predicted_delta, 1.5);
    ASSERT_TRUE(prediction.predicted_value.has_value());
    EXPECT_DOUBLE_EQ(*prediction.predicted_value, 7.5);
    EXPECT_EQ(prediction.count, 1U);
    EXPECT_EQ(prediction.rule_environment_id, 6U);
    EXPECT_FALSE(prediction.std.has_value());
    EXPECT_FALSE(prediction.p_value.has_value());
    EXPECT_FALSE(prediction.query_environment.has_value());
    EXPECT_FALSE(prediction.reference_environment.has_value());

    RuleSelection smallest;
    smallest.score = RuleScore::SMALLEST_RADIUS;
    EXPECT_EQ(predict_rule_environment_delta(rows, C_TO_O, smallest).radius, 0U);
    smallest.min_radius = 2;
    EXPECT_EQ(predict_rule_environment_delta(rows, C_TO_O, smallest).radius, 2U);

    RuleSelection selection;
    selection.property_name = "pIC50";
    selection.min_radius = 1;
    selection.max_radius = 3;
    selection.score = RuleScore::SMALLEST_RADIUS;
    selection.aggregation = Aggregation::AVG; // oemmpa's "mean"
    const RuleEnvironmentPrediction selected =
        predict_rule_environment_delta(rows, C_TO_O, selection);
    EXPECT_EQ(selected.radius, 1U);
    EXPECT_EQ(selected.rule_environment_id, 2U);
    EXPECT_EQ(selected.aggregation, Aggregation::AVG);

    RuleSelection several_pairs;
    several_pairs.where = "count > 1";
    ExpectMessage<std::out_of_range>(
        [&] { predict_rule_environment_delta(rows, C_TO_O, several_pairs); }, C_TO_O);
    ExpectMessage<std::out_of_range>(
        [&] { predict_rule_environment_delta(rows, "[*:1]C>>[*:1]N"); }, "[*:1]C>>[*:1]N");
    ExpectMessage<std::out_of_range>([&] { predict_rule_environment_delta({}, C_TO_O); }, C_TO_O);

    RuleSelection median;
    median.aggregation = Aggregation::MEDIAN;
    const RuleEnvironmentPrediction median_prediction =
        predict_rule_environment_delta(rows, C_TO_O, median);
    EXPECT_EQ(median_prediction.aggregation, Aggregation::MEDIAN);
    EXPECT_EQ(median_prediction.rule_environment_id, 6U);
    EXPECT_DOUBLE_EQ(median_prediction.predicted_delta, 1.5);
}

// test_predict_rule_environment_delta_uses_mmpdb_compatible_rule_view_by_default
TEST(RuleSelection, PredictUsesMmpdbCompatibleViewByDefault) {
    const std::vector<RuleEnvironmentStatistics> rows = NativeToluenePhenolRows();

    const RuleEnvironmentPrediction prediction = predict_rule_environment_delta(rows, C_TO_O);
    EXPECT_DOUBLE_EQ(prediction.predicted_delta, 1.5);
    EXPECT_EQ(prediction.radius, 5U);
    EXPECT_EQ(prediction.rule_environment_id, 6U);

    ExpectMessage<std::out_of_range>([&] { predict_rule_environment_delta(rows, O_TO_C); }, O_TO_C);

    const RuleEnvironmentPrediction native = predict_rule_environment_delta(rows, O_TO_C, Native());
    EXPECT_DOUBLE_EQ(native.predicted_delta, -1.5);
    EXPECT_EQ(native.rule_environment_id, 12U);
}

// The score keys of _score_key on rows that differ in radius and count, in
// both input orders; the output is sorted by (property, transform, id).
TEST(RuleSelection, ScoresOrderByRadiusCountThenId) {
    std::vector<RuleEnvironmentStatistics> rows = {
        Synthetic(7, C1, O1, 1, 2, "e1"),      Synthetic(3, C1, O1, 1, 2, "e2"),
        Synthetic(5, C1, O1, 2, 1, "e3"),      Synthetic(9, C1, O1, 0, 4, "e4"),
        Synthetic(8, C1, N1, 1, 3, "e1"),      Synthetic(2, C1, N1, 1, 1, "e2"),
        Synthetic(4, C1, N1, 3, 1, "e3", "q"),
    };
    const std::vector<std::pair<RuleScore, std::vector<std::uint64_t>>> expected = {
        {RuleScore::LARGEST_RADIUS, {8, 5, 4}},
        {RuleScore::SMALLEST_RADIUS, {8, 9, 4}},
        {RuleScore::LARGEST_COUNT, {8, 9, 4}},
        {RuleScore::SMALLEST_COUNT, {2, 5, 4}},
    };
    const std::vector<std::pair<RuleScore, std::uint64_t>> predicted = {
        {RuleScore::LARGEST_RADIUS, 5},
        {RuleScore::SMALLEST_RADIUS, 9},
        {RuleScore::LARGEST_COUNT, 9},
        {RuleScore::SMALLEST_COUNT, 5},
    };
    for (int pass = 0; pass < 2; ++pass) {
        for (const auto& [score, ids] : expected) {
            RuleSelection selection = Native();
            selection.min_pairs = 0;
            selection.score = score;
            EXPECT_EQ(IdList(select_rule_environments(rows, selection)), ids)
                << "score " << static_cast<int>(score) << " pass " << pass;
        }
        for (const auto& [score, id] : predicted) {
            RuleSelection selection = Native();
            selection.score = score;
            EXPECT_EQ(predict_rule_environment_delta(rows, C_TO_O, selection).rule_environment_id,
                      id);
        }
        std::reverse(rows.begin(), rows.end());
    }

    RuleSelection native = Native();
    EXPECT_EQ(IdList(select_rule_environments(rows, native, C_TO_O)),
              (std::vector<std::uint64_t>{5}));
}

// Rows tied on radius and count: the smaller id wins under every score, in
// either input order.
TEST(RuleSelection, TiesKeepTheSmallestId) {
    std::vector<RuleEnvironmentStatistics> rows = {Synthetic(7, C1, O1, 1, 2, "e1"),
                                                   Synthetic(3, C1, O1, 1, 2, "e2")};
    for (int pass = 0; pass < 2; ++pass) {
        for (const RuleScore score : {RuleScore::LARGEST_RADIUS, RuleScore::SMALLEST_RADIUS,
                                      RuleScore::LARGEST_COUNT, RuleScore::SMALLEST_COUNT}) {
            RuleSelection selection = Native();
            selection.score = score;
            EXPECT_EQ(IdList(select_rule_environments(rows, selection)),
                      (std::vector<std::uint64_t>{3}));
            EXPECT_EQ(predict_rule_environment_delta(rows, C_TO_O, selection).rule_environment_id,
                      3U);
        }
        std::reverse(rows.begin(), rows.end());
    }
}

// Without a property name a prediction takes the best row over every
// property, while selection keeps one row per property.
TEST(RuleSelection, PropertiesAreSelectedApartButPredictedTogether) {
    const std::vector<RuleEnvironmentStatistics> rows = {Synthetic(11, C1, O1, 2, 1, "e1", "p"),
                                                         Synthetic(6, C1, O1, 2, 1, "e2", "q")};
    const RuleEnvironmentPrediction prediction =
        predict_rule_environment_delta(rows, C_TO_O, Native());
    EXPECT_EQ(prediction.rule_environment_id, 6U);
    EXPECT_EQ(prediction.property_name, "q");
    EXPECT_EQ(IdList(select_rule_environments(rows, Native())),
              (std::vector<std::uint64_t>{11, 6}));
}

// Selection never reads the statistics values, so a NaN passes through to
// the prediction unchanged.
TEST(RuleSelection, NanStatisticsPassThrough) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<RuleEnvironmentStatistics> rows = {
        Synthetic(1, C1, O1, 0, 1, "e", "p", nan, nan)};
    const RuleEnvironmentPrediction avg = predict_rule_environment_delta(rows, C_TO_O, {}, 6.0);
    EXPECT_TRUE(std::isnan(avg.predicted_delta));
    ASSERT_TRUE(avg.predicted_value.has_value());
    EXPECT_TRUE(std::isnan(*avg.predicted_value));

    RuleSelection median;
    median.aggregation = Aggregation::MEDIAN;
    const RuleEnvironmentPrediction from_median =
        predict_rule_environment_delta(rows, C_TO_O, median, 6.0);
    EXPECT_TRUE(std::isnan(from_median.predicted_delta));
    EXPECT_EQ(from_median.aggregation, Aggregation::MEDIAN);
    EXPECT_EQ(IdList(select_rule_environments(rows, {})), (std::vector<std::uint64_t>{1}));
}

TEST(RuleSelection, EmptyInputSelectsNothing) {
    EXPECT_TRUE(select_rule_view({}).empty());
    EXPECT_TRUE(filter_rule_environments({}, {}).empty());
    EXPECT_TRUE(select_rule_environments({}, {}).empty());
    EXPECT_TRUE(select_rule_environments({}, Native(), C_TO_O).empty());
}

// RuleEnvironmentStatisticsResult.predicted_delta: avg or median.
TEST(RuleSelection, PredictedDeltaReadsTheAggregation) {
    const RuleEnvironmentStatistics row = Synthetic(1, C1, O1, 0, 1, "e", "p", 1.25, 2.5);
    EXPECT_DOUBLE_EQ(row.PredictedDelta(), 1.25);
    EXPECT_DOUBLE_EQ(row.PredictedDelta(Aggregation::AVG), 1.25);
    EXPECT_DOUBLE_EQ(row.PredictedDelta(Aggregation::MEDIAN), 2.5);
    ExpectMessage<std::invalid_argument>([&] { row.PredictedDelta(static_cast<Aggregation>(98)); },
                                         "unsupported aggregation: 98");
}

} // namespace
} // namespace vallis::chem::mmpa::test
