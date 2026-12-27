#include <gtest/gtest.h>

#include "vallis/chem/mmpa/analysis_summary.h"
#include "vallis/chem/mmpa/analyzer.h"
#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/objective.h"
#include "vallis/chem/mmpa/opportunity.h"
#include "vallis/chem/mmpa/pair_query.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/transform_application.h"
#include "vallis/chem/mmpa/transform_query.h"

#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

// Expected values come from oemmpa 6.0.0 (the export's python package) run on
// the same inputs: AnalysisResult.summary, generate and opportunities, as the
// test_query_layer.py or test_desalt.py test named above each test calls them.

namespace vallis::chem::mmpa::test {
namespace {

struct Row {
    const char* smiles;
    const char* id;
    double value;
};

// test_query_layer.py's _potency_frame.
const std::vector<Row>& PotencyRows() {
    static const std::vector<Row> rows = {
        {"Cc1ccccc1", "toluene", 6.0},         {"Oc1ccccc1", "phenol", 7.0},
        {"Cc1ccccn1", "methyl_pyridine", 5.0}, {"Oc1ccccn1", "hydroxy_pyridine", 8.0},
        {"Nc1ccccc1", "aniline", 6.5},
    };
    return rows;
}

// test_query_layer.py's _ic50_frame, where lower is better.
const std::vector<Row>& Ic50Rows() {
    static const std::vector<Row> rows = {
        {"Cc1ccccc1", "toluene", 10.0},
        {"Oc1ccccc1", "phenol", 5.0},
        {"Cc1ccccn1", "methyl_pyridine", 12.0},
        {"Oc1ccccn1", "hydroxy_pyridine", 4.0},
    };
    return rows;
}

// test_objective_aggregation_propagates_to_transform_predictions's frame
// (C>>O deltas 4.0, 1.0 and 1.5: average 2.1667, median 1.5) with three
// anilines added, so C>>N has deltas 1.8, 1.8 and 1.8. The two aggregations
// then rank the two transforms in opposite orders.
const std::vector<Row>& AggregationRows() {
    static const std::vector<Row> rows = {
        {"Cc1ccccc1", "a", 5.0},  {"Oc1ccccc1", "b", 9.0},    {"Cc1ccccc1F", "c", 5.0},
        {"Oc1ccccc1F", "d", 6.0}, {"Cc1ccc(F)cc1", "e", 5.0}, {"Oc1ccc(F)cc1", "f", 6.5},
        {"Nc1ccccc1", "g", 6.8},  {"Nc1ccccc1F", "h", 6.8},   {"Nc1ccc(F)cc1", "i", 6.8},
    };
    return rows;
}

Analyzer AnalyzeRows(const std::vector<Row>& rows, const std::string& property = "pIC50") {
    Analyzer analyzer;
    for (const Row& row : rows) {
        analyzer.AddMolecule(row.smiles, row.id);
        analyzer.AddProperty(row.id, property, row.value);
    }
    analyzer.Analyze();
    return analyzer;
}

GenerateOptions GenerateFor(const std::string& property, int min_evidence) {
    GenerateOptions options;
    options.property_name = property;
    options.min_evidence = min_evidence;
    return options;
}

OpportunityOptions OpportunitiesFor(const Objective& objective, int min_evidence) {
    OpportunityOptions options;
    options.objective = objective;
    options.min_evidence = min_evidence;
    return options;
}

using ProductRow = std::tuple<std::string, std::string, unsigned int>;

std::vector<ProductRow> ProductRows(const std::vector<GeneratedProduct>& products) {
    std::vector<ProductRow> rows;
    rows.reserve(products.size());
    for (const GeneratedProduct& product : products) {
        rows.emplace_back(product.GetSmiles(), product.GetTransformSmiles(),
                          product.GetEvidenceCount());
    }
    return rows;
}

std::vector<std::pair<std::string, double>> ProductPredictions(
    const std::vector<GeneratedProduct>& products) {
    std::vector<std::pair<std::string, double>> rows;
    rows.reserve(products.size());
    for (const GeneratedProduct& product : products) {
        const std::optional<double> delta = product.PredictedDelta();
        rows.emplace_back(product.GetTransformSmiles(), delta.value_or(std::nan("")));
    }
    return rows;
}

std::vector<std::pair<std::string, std::string>> PairIds(const PairQuery& query) {
    std::vector<std::pair<std::string, std::string>> ids;
    ids.reserve(query.Size());
    for (std::size_t index = 0; index < query.Size(); ++index) {
        ids.emplace_back(query.Get(index).GetSourceExternalId(),
                         query.Get(index).GetTargetExternalId());
    }
    return ids;
}

std::vector<std::pair<std::string, double>> RulePredictions(const TransformQuery& query) {
    std::vector<std::pair<std::string, double>> rows;
    rows.reserve(query.Size());
    for (std::size_t index = 0; index < query.Size(); ++index) {
        const TransformStatistics* row = query.FindStatistics(index);
        rows.emplace_back(
            query.Get(index).GetTransformSmiles(),
            row == nullptr ? std::nan("") : row->PredictedDelta(query.GetAggregation()));
    }
    return rows;
}

using Strings = std::vector<std::string>;

// oemmpa: AnalysisResult.summary() on _potency_frame.
TEST(AnalysisWorkflow, SummaryCountsMoleculesPairsAndProperties) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const AnalysisSummary summary = analyzer.GetSummary();

    EXPECT_EQ(summary.method, "fragmentation");
    EXPECT_EQ(summary.molecules, 5U);
    EXPECT_EQ(summary.pairs, 12U);
    EXPECT_EQ(summary.transforms, 8U);
    EXPECT_EQ(summary.series, 4U);
    EXPECT_EQ(summary.properties, Strings{"pIC50"});
    // Counted once from the pairs, so it must agree with the transforms built later.
    EXPECT_EQ(analyzer.QueryTransforms().Size(), 8U);
    EXPECT_EQ(analyzer.GetSummary().transforms, 8U);
}

// oemmpa listed the property columns analyze_dataframe was asked for, so its
// summary of an empty frame with a pIC50 column gave ["pIC50"]; GetSummary
// lists the properties that have values (GetPropertyNames), so it gives none.
TEST(AnalysisWorkflow, SummaryOfEmptyAnalysisListsNoProperties) {
    Analyzer analyzer;
    analyzer.Analyze();

    const AnalysisSummary summary = analyzer.GetSummary();

    EXPECT_EQ(summary.method, "fragmentation");
    EXPECT_EQ(summary.molecules, 0U);
    EXPECT_EQ(summary.pairs, 0U);
    EXPECT_EQ(summary.transforms, 0U);
    EXPECT_EQ(summary.series, 0U);
    EXPECT_TRUE(summary.properties.empty());
}

TEST(AnalysisWorkflow, SummaryRequiresAnalysis) {
    Analyzer analyzer;
    analyzer.AddMolecule("Cc1ccccc1", "toluene");

    EXPECT_THROW(static_cast<void>(analyzer.GetSummary()), AnalysisStateError);
    EXPECT_THROW(static_cast<void>(analyzer.Generate("Cc1ccccc1")), AnalysisStateError);
}

// test_query_layer.py::test_analysis_generate_filters_to_improving_products_by_default
TEST(AnalysisWorkflow, GenerateAttachesPredictedDelta) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const std::vector<GeneratedProduct> products =
        analyzer.Generate("Cc1ccccc1", GenerateFor("pIC50", 2));

    ASSERT_EQ(ProductRows(products),
              (std::vector<ProductRow>{{"c1ccc(cc1)O", "[*:1]C>>[*:1]O", 2U}}));
    const GeneratedProduct& product = products.front();
    ASSERT_TRUE(product.GetStatistics().has_value());
    const TransformStatistics& statistics = *product.GetStatistics();
    EXPECT_EQ(statistics.property_name, "pIC50");
    EXPECT_EQ(statistics.count, 2U);
    ASSERT_TRUE(statistics.std.has_value());
    EXPECT_DOUBLE_EQ(*statistics.std, std::sqrt(2.0));
    ASSERT_TRUE(statistics.p_value.has_value());
    EXPECT_NEAR(*statistics.p_value, 0.29516723530086664, 1e-10);
    EXPECT_EQ(product.GetAggregation(), Aggregation::AVG);
    ASSERT_TRUE(product.PredictedDelta().has_value());
    EXPECT_DOUBLE_EQ(*product.PredictedDelta(), 2.0);
    // The deltas are 1.0 and 3.0, so the median is 2.0 too.
    EXPECT_DOUBLE_EQ(product.PredictedDelta(Aggregation::MEDIAN).value_or(0.0), 2.0);
}

// oemmpa: generate("Cc1ccccc1") with no objective keeps every transform with
// enough evidence and attaches no statistics, so predicted_delta() is None.
TEST(AnalysisWorkflow, GenerateWithoutObjectiveAttachesNoStatistics) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const std::vector<GeneratedProduct> products = analyzer.Generate("Cc1ccccc1");

    EXPECT_EQ(ProductRows(products), (std::vector<ProductRow>{
                                         {"c1ccc(cc1)N", "[*:1]C>>[*:1]N", 1U},
                                         {"c1ccc(cc1)O", "[*:1]C>>[*:1]O", 2U},
                                         {"Cc1ccccn1", "[*:1]c1ccccc1>>[*:1]c1ccccn1", 2U},
                                     }));
    const std::vector<Strings> known = {{"aniline"}, {"phenol"}, {"methyl_pyridine"}};
    for (std::size_t index = 0; index < products.size(); ++index) {
        EXPECT_FALSE(products[index].GetStatistics().has_value());
        EXPECT_FALSE(products[index].PredictedDelta().has_value());
        EXPECT_EQ(products[index].GetKnownProductIds(), known[index]);
    }
}

// test_query_layer.py::test_analysis_generate_marks_known_and_novel_products
TEST(AnalysisWorkflow, GenerateMarksKnownProducts) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());

    const std::vector<GeneratedProduct> known =
        analyzer.Generate("Cc1ccccc1", GenerateFor("pIC50", 2));
    const std::vector<GeneratedProduct> novel =
        analyzer.Generate("Cc1ccc(F)cc1", GenerateFor("pIC50", 2));

    ASSERT_FALSE(known.empty());
    EXPECT_EQ(known.front().GetSmiles(), "c1ccc(cc1)O");
    EXPECT_TRUE(known.front().IsKnownProduct());
    EXPECT_EQ(known.front().GetKnownProductIds(), Strings{"phenol"});
    ASSERT_FALSE(novel.empty());
    EXPECT_EQ(novel.front().GetSmiles(), "c1cc(ccc1O)F");
    EXPECT_FALSE(novel.front().IsKnownProduct());
    // Set but empty: Generate looked the product up and found nothing, where
    // TransformApplicator::GenerateProducts leaves the IDs unset.
    ASSERT_TRUE(novel.front().GetKnownProductIds().has_value());
    EXPECT_TRUE(novel.front().GetKnownProductIds()->empty());
    EXPECT_DOUBLE_EQ(novel.front().PredictedDelta().value_or(0.0), 2.0);
}

// oemmpa keyed known products by the canonical SMILES of each molecule's
// input, before desalting, and listed their IDs in the order the molecules
// were added. So the kekulé phenol counts, after zeta although alpha sorts
// first, and the phenol hydrochloride does not.
TEST(AnalysisWorkflow, GenerateListsKnownProductsInMoleculeOrder) {
    Analyzer analyzer;
    const std::vector<Row> rows = {
        {"Cc1ccccc1", "toluene", 6.0},         {"Oc1ccccc1", "zeta", 7.0},
        {"Cc1ccccn1", "methyl_pyridine", 5.0}, {"Oc1ccccn1", "hydroxy_pyridine", 8.0},
        {"OC1=CC=CC=C1", "alpha", 7.5},        {"Oc1ccccc1.Cl", "salted", 7.0},
    };
    for (const Row& row : rows) {
        analyzer.AddMolecule(row.smiles, row.id);
    }
    analyzer.Analyze();

    const std::vector<GeneratedProduct> products = analyzer.Generate("Cc1ccccc1");

    std::optional<Strings> phenol_ids;
    for (const GeneratedProduct& product : products) {
        if (product.GetSmiles() == "c1ccc(cc1)O") {
            phenol_ids = product.GetKnownProductIds();
        }
    }
    ASSERT_TRUE(phenol_ids.has_value());
    EXPECT_EQ(*phenol_ids, (Strings{"zeta", "alpha"}));
}

// test_desalt.py::test_analysis_generate_desalts_salted_source
TEST(AnalysisWorkflow, GenerateDesaltsSaltedSource) {
    Analyzer analyzer;
    analyzer.AddMolecule("c1ccccc1CC", "a");
    analyzer.AddMolecule("c1ccccc1CCC", "b");
    analyzer.Analyze();
    GenerateOptions options;
    options.min_evidence = 0;

    const std::vector<GeneratedProduct> salted = analyzer.Generate("c1ccccc1CC.Cl", options);
    const std::vector<GeneratedProduct> clean = analyzer.Generate("c1ccccc1CC", options);

    EXPECT_EQ(ProductRows(salted),
              (std::vector<ProductRow>{{"CCCc1ccccc1", "[*:1]CC>>[*:1]CCC", 1U}}));
    EXPECT_EQ(ProductRows(salted), ProductRows(clean));
    ASSERT_EQ(salted.size(), 1U);
    EXPECT_EQ(salted.front().GetKnownProductIds(), Strings{"b"});
}

// oemmpa: generate on an analysis of an empty frame returns [], with and
// without an objective.
TEST(AnalysisWorkflow, GenerateFromEmptyAnalyzerIsEmpty) {
    Analyzer analyzer;
    analyzer.Analyze();

    EXPECT_TRUE(analyzer.Generate("Cc1ccccc1").empty());
    EXPECT_TRUE(analyzer.Generate("Cc1ccccc1", GenerateFor("pIC50", 1)).empty());
}

// oemmpa: generate(transforms=...) applies the given query. Without an
// objective the products carry that query's statistics; with one, its
// statistics are recomputed and the improving transforms kept.
TEST(AnalysisWorkflow, GenerateAppliesTheGivenTransforms) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    const TransformQuery all = analyzer.QueryTransforms();

    GenerateOptions first;
    first.transforms = all.WithStatistics("pIC50").Top(1);
    GenerateOptions improving = GenerateFor("pIC50", 1);
    improving.transforms = all.Top(3);

    EXPECT_EQ(ProductPredictions(analyzer.Generate("Cc1ccccc1", first)),
              (std::vector<std::pair<std::string, double>>{{"[*:1]C>>[*:1]N", 0.5}}));
    EXPECT_EQ(ProductPredictions(analyzer.Generate("Cc1ccccc1", improving)),
              (std::vector<std::pair<std::string, double>>{{"[*:1]C>>[*:1]O", 2.0},
                                                           {"[*:1]C>>[*:1]N", 0.5}}));
}

// The pairs, transforms and known-product lookup are kept per analysis, so a
// molecule added and analysed after a first call must show in the next one,
// exactly as in an analyzer that had it from the start.
TEST(AnalysisWorkflow, ResultsFollowTheLatestAnalysis) {
    const std::vector<Row> without_aniline(PotencyRows().begin(), PotencyRows().end() - 1);
    Analyzer analyzer = AnalyzeRows(without_aniline);
    const Analyzer fresh_before = AnalyzeRows(without_aniline);
    const Analyzer fresh_after = AnalyzeRows(PotencyRows());

    const AnalysisSummary summary_before = analyzer.GetSummary();
    EXPECT_EQ(summary_before.pairs, fresh_before.GetSummary().pairs);
    // The transform count is cached by the summary, so it must differ here to
    // show that the next analysis recounts it.
    EXPECT_EQ(summary_before.transforms, fresh_before.GetSummary().transforms);
    EXPECT_NE(summary_before.transforms, fresh_after.GetSummary().transforms);
    EXPECT_EQ(ProductRows(analyzer.Generate("Cc1ccccc1")),
              ProductRows(fresh_before.Generate("Cc1ccccc1")));

    analyzer.AddMolecule("Nc1ccccc1", "aniline");
    analyzer.AddProperty("aniline", "pIC50", 6.5);
    EXPECT_THROW(static_cast<void>(analyzer.QueryPairs()), AnalysisStateError);
    analyzer.Analyze();

    const AnalysisSummary summary = analyzer.GetSummary();
    EXPECT_EQ(summary.pairs, 12U);
    EXPECT_EQ(summary.transforms, 8U);
    EXPECT_EQ(analyzer.QueryPairs().Size(), fresh_after.QueryPairs().Size());
    const std::vector<GeneratedProduct> products = analyzer.Generate("Cc1ccccc1");
    EXPECT_EQ(ProductRows(products), ProductRows(fresh_after.Generate("Cc1ccccc1")));
    ASSERT_FALSE(products.empty());
    EXPECT_EQ(products.front().GetKnownProductIds(), Strings{"aniline"});
}

// Generate and FindOpportunities are const and build the shared lists on
// first use under a lock, so concurrent first calls agree with a serial one.
TEST(AnalysisWorkflow, ConcurrentCallsAgree) {
    const Analyzer serial = AnalyzeRows(PotencyRows());
    const Analyzer shared = AnalyzeRows(PotencyRows());
    const OpportunityOptions options = OpportunitiesFor(Objective{"pIC50"}, 1);
    const Opportunity expected = serial.FindOpportunities("toluene", options);

    constexpr std::size_t THREADS = 4;
    std::vector<std::vector<std::pair<std::string, double>>> rankings(THREADS);
    std::vector<std::thread> threads;
    threads.reserve(THREADS);
    for (std::size_t index = 0; index < THREADS; ++index) {
        threads.emplace_back([&shared, &options, &rankings, index] {
            rankings[index] =
                ProductPredictions(shared.FindOpportunities("toluene", options).products);
        });
    }
    for (std::thread& thread : threads) {
        thread.join();
    }

    for (const auto& ranking : rankings) {
        EXPECT_EQ(ranking, ProductPredictions(expected.products));
    }
}

// oemmpa's _validate_min_evidence and coerce_objective, in their order and
// with their messages.
TEST(AnalysisWorkflow, OptionsValidateWithOemmpaMessages) {
    const auto message = [](const auto& options) {
        try {
            options.Validate();
        } catch (const std::invalid_argument& error) {
            return std::string(error.what());
        }
        return std::string("no error");
    };
    const Objective objective{.property_name = "pIC50"};

    GenerateOptions generate;
    EXPECT_EQ(message(generate), "no error");
    generate.min_evidence = -1;
    generate.objective = objective;
    generate.property_name = "other";
    EXPECT_EQ(message(generate), "min_evidence must be greater than or equal to zero");
    generate.min_evidence = 0;
    EXPECT_EQ(message(generate), "property_name must match objective");
    generate.property_name = "pIC50";
    generate.higher_is_better = false;
    EXPECT_EQ(message(generate), "higher_is_better must match objective");
    generate.higher_is_better = true;
    generate.aggregation = Aggregation::MEDIAN;
    EXPECT_EQ(message(generate), "aggregation must match objective");
    generate.aggregation = static_cast<Aggregation>(7);
    EXPECT_EQ(message(generate), "unsupported aggregation: 7");
    generate.objective.reset();
    EXPECT_EQ(message(generate), "unsupported aggregation: 7");

    OpportunityOptions opportunities;
    opportunities.min_evidence = -1;
    EXPECT_EQ(message(opportunities), "min_evidence must be greater than or equal to zero");
    opportunities.min_evidence = 1;
    EXPECT_EQ(message(opportunities), "objective or property_name is required");
    opportunities.property_name = "pIC50";
    EXPECT_EQ(message(opportunities), "no error");

    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    EXPECT_THROW(static_cast<void>(analyzer.FindOpportunities("toluene")), std::invalid_argument);
    GenerateOptions negative;
    negative.min_evidence = -1;
    EXPECT_THROW(static_cast<void>(analyzer.Generate("Cc1ccccc1", negative)),
                 std::invalid_argument);
}

// test_query_layer.py::test_analysis_opportunities_explains_molecule_level_improvements
TEST(AnalysisWorkflow, OpportunitiesExplainMoleculeLevelImprovements) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    OpportunityOptions options;
    options.property_name = "pIC50";
    options.min_evidence = 2;

    const Opportunity opportunity = analyzer.FindOpportunities("toluene", options);

    EXPECT_EQ(opportunity.molecule_id, "toluene");
    EXPECT_EQ(opportunity.source_smiles, "Cc1ccccc1");
    EXPECT_EQ(PairIds(opportunity.pairs),
              (std::vector<std::pair<std::string, std::string>>{{"toluene", "phenol"}}));
    EXPECT_DOUBLE_EQ(opportunity.pairs.Get(0).GetPropertyDelta("pIC50"), 1.0);
    EXPECT_EQ(opportunity.pairs.GetDeltaProperties(), Strings{"pIC50"});
    ASSERT_EQ(ProductRows(opportunity.products),
              (std::vector<ProductRow>{{"c1ccc(cc1)O", "[*:1]C>>[*:1]O", 2U}}));
    const GeneratedProduct& product = opportunity.products.front();
    EXPECT_EQ(product.GetKnownProductIds(), Strings{"phenol"});
    ASSERT_TRUE(product.GetStatistics().has_value());
    EXPECT_EQ(product.GetStatistics()->count, 2U);
    EXPECT_DOUBLE_EQ(product.PredictedDelta().value_or(0.0), 2.0);
    EXPECT_EQ(RulePredictions(opportunity.rules),
              (std::vector<std::pair<std::string, double>>{{"[*:1]C>>[*:1]O", 2.0}}));
}

// Python's keyword constructor starts from a default Opportunity, as it does
// for every result struct, so its queries must be valid and empty.
TEST(AnalysisWorkflow, DefaultOpportunityHoldsEmptyQueries) {
    const Opportunity opportunity;

    EXPECT_TRUE(opportunity.molecule_id.empty());
    EXPECT_EQ(opportunity.pairs.Size(), 0U);
    EXPECT_TRUE(opportunity.products.empty());
    EXPECT_EQ(opportunity.rules.Size(), 0U);
}

// oemmpa: opportunities("toluene", min_evidence=1) for pIC50, and for IC50
// with Objective("IC50", direction="decrease"). Rules and products run best
// first for the objective's direction; pairs keep the analysis's order.
TEST(AnalysisWorkflow, OpportunitiesRankByObjective) {
    const Analyzer potency = AnalyzeRows(PotencyRows());
    const Analyzer ic50 = AnalyzeRows(Ic50Rows(), "IC50");

    const Opportunity higher =
        potency.FindOpportunities("toluene", OpportunitiesFor(Objective{"pIC50"}, 1));
    const Opportunity lower = ic50.FindOpportunities(
        "toluene", OpportunitiesFor(Objective{"IC50", Direction::DECREASE}, 1));

    const std::vector<std::pair<std::string, double>> higher_ranking = {{"[*:1]C>>[*:1]O", 2.0},
                                                                        {"[*:1]C>>[*:1]N", 0.5}};
    EXPECT_EQ(RulePredictions(higher.rules), higher_ranking);
    EXPECT_EQ(ProductPredictions(higher.products), higher_ranking);
    EXPECT_EQ(PairIds(higher.pairs), (std::vector<std::pair<std::string, std::string>>{
                                         {"toluene", "phenol"}, {"toluene", "aniline"}}));
    EXPECT_EQ(higher.products[1].GetKnownProductIds(), Strings{"aniline"});
    EXPECT_FALSE(higher.products[1].GetStatistics()->std.has_value());

    const std::vector<std::pair<std::string, double>> lower_ranking = {{"[*:1]C>>[*:1]O", -6.5}};
    EXPECT_EQ(RulePredictions(lower.rules), lower_ranking);
    EXPECT_EQ(ProductPredictions(lower.products), lower_ranking);
    EXPECT_EQ(PairIds(lower.pairs),
              (std::vector<std::pair<std::string, std::string>>{{"toluene", "phenol"}}));
}

// oemmpa's opportunities built its rules with with_statistics(property,
// higher_is_better=...) and no aggregation, so they read the average whatever
// the objective said; the products came from generate(objective=...), which
// read the objective's aggregation. With a median objective the two orders
// differ.
TEST(AnalysisWorkflow, OpportunitiesRankRulesByAverageAndProductsByObjective) {
    const Analyzer analyzer = AnalyzeRows(AggregationRows());

    const Opportunity median = analyzer.FindOpportunities(
        "a", OpportunitiesFor(Objective{"pIC50", Direction::INCREASE, Aggregation::MEDIAN}, 1));
    const Opportunity average =
        analyzer.FindOpportunities("a", OpportunitiesFor(Objective{"pIC50"}, 1));

    const std::vector<std::pair<std::string, double>> by_average = {
        {"[*:1]C>>[*:1]O", 2.1666666666666665}, {"[*:1]C>>[*:1]N", 1.7999999999999998}};
    EXPECT_EQ(median.rules.GetAggregation(), Aggregation::AVG);
    ASSERT_EQ(RulePredictions(median.rules).size(), 2U);
    for (std::size_t index = 0; index < 2; ++index) {
        EXPECT_EQ(RulePredictions(median.rules)[index].first, by_average[index].first);
        EXPECT_NEAR(RulePredictions(median.rules)[index].second, by_average[index].second, 1e-12);
    }
    const std::vector<std::pair<std::string, double>> products =
        ProductPredictions(median.products);
    ASSERT_EQ(products.size(), 2U);
    EXPECT_EQ(products[0].first, "[*:1]C>>[*:1]N");
    EXPECT_NEAR(products[0].second, 1.7999999999999998, 1e-12);
    EXPECT_EQ(products[1].first, "[*:1]C>>[*:1]O");
    EXPECT_DOUBLE_EQ(products[1].second, 1.5);
    EXPECT_EQ(median.products[0].GetAggregation(), Aggregation::MEDIAN);
    EXPECT_EQ(PairIds(median.pairs),
              (std::vector<std::pair<std::string, std::string>>{{"a", "b"}, {"a", "g"}}));

    ASSERT_EQ(ProductPredictions(average.products).size(), 2U);
    EXPECT_EQ(ProductPredictions(average.products)[0].first, "[*:1]C>>[*:1]O");
    EXPECT_EQ(average.products[0].GetAggregation(), Aggregation::AVG);
}

// test_query_layer.py::test_analysis_opportunities_accepts_new_molecule_sources
TEST(AnalysisWorkflow, OpportunitiesAcceptNewMoleculeSources) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    OpportunityOptions options;
    options.property_name = "pIC50";
    options.min_evidence = 2;
    options.source_id = "new_toluene";

    const Opportunity named = analyzer.FindOpportunities("Cc1ccccc1", options);
    options.source_id.reset();
    const Opportunity unnamed = analyzer.FindOpportunities("Cc1ccccc1", options);

    EXPECT_EQ(named.molecule_id, "new_toluene");
    EXPECT_EQ(named.source_smiles, "Cc1ccccc1");
    EXPECT_EQ(RulePredictions(named.rules),
              (std::vector<std::pair<std::string, double>>{{"[*:1]C>>[*:1]O", 2.0}}));
    EXPECT_EQ(PairIds(named.pairs),
              (std::vector<std::pair<std::string, std::string>>{
                  {"toluene", "phenol"}, {"methyl_pyridine", "hydroxy_pyridine"}}));
    EXPECT_EQ(ProductRows(named.products),
              (std::vector<ProductRow>{{"c1ccc(cc1)O", "[*:1]C>>[*:1]O", 2U}}));
    // Without a source_id oemmpa labelled the result with the source itself.
    EXPECT_EQ(unnamed.molecule_id, "Cc1ccccc1");
}

// test_query_layer.py::test_analysis_opportunities_rejects_invalid_new_molecule_sources
TEST(AnalysisWorkflow, OpportunitiesRejectInvalidNewMoleculeSources) {
    const Analyzer analyzer = AnalyzeRows(PotencyRows());
    OpportunityOptions options;
    options.property_name = "pIC50";

    try {
        static_cast<void>(analyzer.FindOpportunities("missing", options));
        FAIL() << "expected InvalidMoleculeError";
    } catch (const InvalidMoleculeError& error) {
        EXPECT_STREQ(error.what(), "invalid SMILES: missing");
    }
}

} // namespace
} // namespace vallis::chem::mmpa::test
