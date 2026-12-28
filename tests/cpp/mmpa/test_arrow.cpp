#include <gtest/gtest.h>

#include "arrow_export.h"
#include "vallis/chem/mmpa/analyzer.h"
#include "vallis/chem/mmpa/kramer.h"
#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/pair_query.h"
#include "vallis/chem/mmpa/series.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/transform.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::mmpa::test {
namespace {

using chem::detail::ArrowArrayHolder;
using chem::detail::ArrowStreamReader;

// The keys of a pair's to_dicts() row, in matched_pair_dicts' order
// (swig/mmpa.i), which are oemmpa's PairResult.to_dict() keys.
const std::vector<std::string>& PairColumns() {
    static const std::vector<std::string> columns = {
        "source_id", "target_id", "constant",         "source_variable",  "target_variable",
        "transform", "cut_count", "heavy_atom_delta", "heavy_bond_delta", "environment_smirks",
    };
    return columns;
}

/// One exported table, read back whole.
struct Table {
    std::vector<std::string> names;
    std::vector<std::string> formats;
    std::int64_t rows = 0;
    std::int64_t batches = 0;
};

Table ReadTable(io::ArrowStream stream) {
    ArrowStreamReader reader(std::move(stream));
    Table table;
    const ArrowSchema& schema = reader.Schema();
    for (std::int64_t i = 0; i < schema.n_children; ++i) {
        table.names.emplace_back(schema.children[i]->name);
        table.formats.emplace_back(schema.children[i]->format);
    }
    ArrowArrayHolder batch;
    while (reader.Next(batch)) {
        table.rows += batch.array.length;
        ++table.batches;
    }
    return table;
}

Analyzer AnalyzedPhenyls() {
    Analyzer analyzer;
    const std::vector<std::pair<const char*, const char*>> molecules = {
        {"Cc1ccccc1", "toluene"}, {"Oc1ccccc1", "phenol"}, {"Nc1ccccc1", "aniline"}};
    double value = 6.0;
    for (const auto& [smiles, id] : molecules) {
        analyzer.AddMolecule(smiles, id);
        analyzer.AddProperty(id, "pIC50", value);
        value += 0.5;
    }
    analyzer.Analyze();
    return analyzer;
}

TEST(Arrow, PairColumnsMatchToDicts) {
    const Analyzer analyzer = AnalyzedPhenyls();
    const std::vector<MatchedPair> pairs = analyzer.GetPairs();
    ASSERT_FALSE(pairs.empty());

    const Table table = ReadTable(to_arrow(pairs));

    EXPECT_EQ(table.names, PairColumns());
    EXPECT_EQ(table.formats,
              (std::vector<std::string>{"U", "U", "U", "U", "U", "U", "l", "l", "l", "+L"}));
    EXPECT_EQ(table.rows, static_cast<std::int64_t>(pairs.size()));
    EXPECT_EQ(table.batches, 1);
}

TEST(Arrow, PairValuesAreThePairs) {
    const Analyzer analyzer = AnalyzedPhenyls();
    const std::vector<MatchedPair> pairs = analyzer.GetPairs();
    ArrowStreamReader reader(to_arrow(pairs, {"pIC50"}));
    ArrowArrayHolder batch;
    ASSERT_TRUE(reader.Next(batch));
    // Columns by position: source_id is 0, cut_count 6, pIC50_delta 10.
    const ArrowArray& array = batch.array;
    const auto* offsets = static_cast<const std::int64_t*>(array.children[0]->buffers[1]);
    const auto* chars = static_cast<const char*>(array.children[0]->buffers[2]);
    const auto* cut_counts = static_cast<const std::int64_t*>(array.children[6]->buffers[1]);
    const auto* deltas = static_cast<const double*>(array.children[10]->buffers[1]);
    for (std::size_t row = 0; row < pairs.size(); ++row) {
        const std::string source_id(chars + offsets[row],
                                    static_cast<std::size_t>(offsets[row + 1] - offsets[row]));
        EXPECT_EQ(source_id, pairs[row].GetSourceExternalId());
        EXPECT_EQ(cut_counts[row], pairs[row].GetCutCount());
        EXPECT_DOUBLE_EQ(deltas[row], pairs[row].GetPropertyDelta("pIC50"));
    }
}

TEST(Arrow, PairQueryAddsItsDeltaColumns) {
    const Analyzer analyzer = AnalyzedPhenyls();
    const PairQuery query = analyzer.QueryPairs().WithDelta("pIC50");

    const Table table = ReadTable(query.ToArrow());

    std::vector<std::string> expected = PairColumns();
    expected.emplace_back("pIC50_delta");
    EXPECT_EQ(table.names, expected);
    EXPECT_EQ(table.formats.back(), "g");
    EXPECT_EQ(table.rows, static_cast<std::int64_t>(query.Size()));
}

// to_dicts() sets "<property>_delta" on the pair's dict, so a property named
// heavy_atom or heavy_bond replaces that pair column's value in its place, as
// in oemmpa; the stream must have the same single column.
TEST(Arrow, PairDeltaNamedAsAPairColumnReplacesIt) {
    for (const std::string property : {"heavy_atom", "heavy_bond"}) {
        SCOPED_TRACE(property);
        Analyzer analyzer;
        const std::vector<std::pair<const char*, const char*>> molecules = {
            {"Cc1ccccc1", "toluene"}, {"Oc1ccccc1", "phenol"}, {"Nc1ccccc1", "aniline"}};
        double value = 1.0;
        for (const auto& [smiles, id] : molecules) {
            analyzer.AddMolecule(smiles, id);
            analyzer.AddProperty(id, property, value);
            value += 0.5;
        }
        analyzer.Analyze();
        const PairQuery query = analyzer.QueryPairs().WithDelta(property);
        ASSERT_GT(query.Size(), 0U);

        ArrowStreamReader reader(query.ToArrow());
        const ArrowSchema& schema = reader.Schema();
        std::vector<std::string> names;
        for (std::int64_t i = 0; i < schema.n_children; ++i) {
            names.emplace_back(schema.children[i]->name);
        }
        EXPECT_EQ(names, PairColumns());
        const std::size_t column = property == "heavy_atom" ? 7 : 8;
        EXPECT_STREQ(schema.children[column]->format, "g");

        ArrowArrayHolder batch;
        ASSERT_TRUE(reader.Next(batch));
        ASSERT_EQ(batch.array.n_children, static_cast<std::int64_t>(PairColumns().size()));
        const auto* deltas = static_cast<const double*>(batch.array.children[column]->buffers[1]);
        for (std::size_t row = 0; row < query.Size(); ++row) {
            EXPECT_DOUBLE_EQ(deltas[row], query.Get(row).GetPropertyDelta(property));
        }
    }
}

TEST(Arrow, EmptyListsExportTheirColumns) {
    const Table pairs = ReadTable(to_arrow(std::vector<MatchedPair>{}));
    EXPECT_EQ(pairs.names, PairColumns());
    EXPECT_EQ(pairs.rows, 0);

    const Table series = ReadTable(to_arrow(std::vector<Series>{}));
    EXPECT_EQ(series.names, (std::vector<std::string>{"series_id", "constant", "cut_count",
                                                      "constant_num_heavies", "num_members",
                                                      "rgroup", "rgroup_num_heavies", "molecule_id",
                                                      "compound_id", "enumeration_label"}));
    EXPECT_EQ(series.rows, 0);
}

TEST(Arrow, SeriesRowsAreOnePerCompoundOfEachMember) {
    const std::vector<Series> series = {
        Series(
            7, "[*:1]c1ccccc1", 1, 6,
            {SeriesMember("[*:1]C", 1, {1, 2}, {"a", "b"}), SeriesMember("[*:1]O", 1, {3}, {"c"})}),
    };

    const Table table = ReadTable(to_arrow(series));

    EXPECT_EQ(table.rows, 3);
    EXPECT_EQ(table.formats.front(), "L");
}

TEST(Arrow, StatisticsHaveKramerColumnsOnlyWhenARowHasThem) {
    TransformStatistics plain;
    plain.transform = "[*:1]C>>[*:1]O";
    plain.property_name = "pIC50";
    plain.count = 2;

    const Table without = ReadTable(to_arrow(std::vector<TransformStatistics>{plain}));
    EXPECT_EQ(without.names.size(), 14U);
    EXPECT_EQ(without.names.back(), "p_value");

    TransformStatistics annotated = plain;
    annotated.kramer = KramerResult{};
    const Table with = ReadTable(to_arrow(std::vector<TransformStatistics>{plain, annotated}));
    ASSERT_EQ(with.names.size(), 14U + KRAMER_FIELDS.size());
    for (std::size_t i = 0; i < KRAMER_FIELDS.size(); ++i) {
        EXPECT_EQ(with.names[14 + i], KRAMER_FIELDS[i]);
    }
    EXPECT_EQ(with.rows, 2);
}

} // namespace
} // namespace vallis::chem::mmpa::test
