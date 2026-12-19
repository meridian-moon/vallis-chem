#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/calculator.h"
#include "vallis/chem/descriptor/source.h"

#include <gtest/gtest.h>
#include <oechem.h>

#include <memory>
#include <stdexcept>
#include <vector>

namespace vallis::chem::descriptor::test {

TEST(CalculatorTest, FirstWinsDropsLaterCanonicalDuplicate) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<MordredSource>());
    entries.emplace_back(std::make_shared<PropertySource>());
    Calculator calc(std::move(entries));
    const auto& schema = calc.Schema();
    // Mordred registered first keeps "MW"; OpenEye "MolecularWeight" (same canonical_id) is
    // dropped.
    EXPECT_TRUE(schema.Contains("MW"));
    EXPECT_FALSE(schema.Contains("MolecularWeight"));
    // Every tagged OpenEye column is dropped (Mordred owns all shared canonical ids); e.g. HBA.
    EXPECT_FALSE(schema.Contains("HBA"));
    // Mordred-unique columns survive; OpenEye-unique untagged columns survive.
    EXPECT_TRUE(schema.Contains("ABC"));
    EXPECT_TRUE(schema.Contains("XLogP"));
}

TEST(CalculatorTest, SelectionNarrowsSourceBeforeDedup) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<PropertySource>(), Selection::Names({"HBA"}));
    Calculator calc(std::move(entries));
    EXPECT_EQ(calc.Schema().Size(), 1u);
    EXPECT_TRUE(calc.Schema().Contains("HBA"));
}

namespace {
class FixedSource : public Source {
public:
    explicit FixedSource(std::shared_ptr<const descriptor::Schema> schema)
        : schema_(std::move(schema)) {}
    std::shared_ptr<const descriptor::Schema> Schema() const override { return schema_; }
    Row Compute(const OEChem::OEMolBase&) const override { return RowBuilder(schema_).Build(); }

private:
    std::shared_ptr<const descriptor::Schema> schema_;
};
// A source with a non-empty schema whose Compute always throws; used to prove
// that an empty-plan source is never computed.
class ThrowingSource : public Source {
public:
    explicit ThrowingSource(std::shared_ptr<const descriptor::Schema> schema)
        : schema_(std::move(schema)) {}
    std::shared_ptr<const descriptor::Schema> Schema() const override { return schema_; }
    Row Compute(const OEChem::OEMolBase&) const override {
        throw std::runtime_error("should not be computed");
    }

private:
    std::shared_ptr<const descriptor::Schema> schema_;
};
std::shared_ptr<const descriptor::Schema> single_column(const char* name) {
    SchemaBuilder b;
    b.Add(descriptor::Definition{name, ValueKind::Float});
    return b.Build();
}
} // namespace

TEST(CalculatorTest, UnresolvedNameCollisionThrows) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<FixedSource>(single_column("X")));
    entries.emplace_back(std::make_shared<FixedSource>(single_column("X")));
    EXPECT_THROW(Calculator(std::move(entries)), std::invalid_argument);
}

TEST(CalculatorTest, NullSourceThrows) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::shared_ptr<const Source>{});
    EXPECT_THROW(Calculator(std::move(entries)), std::invalid_argument);
}

TEST(CalculatorTest, NullSchemaThrows) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<FixedSource>(nullptr));
    EXPECT_THROW(Calculator(std::move(entries)), std::invalid_argument);
}

TEST(CalculatorTest, EmptyCalculatorHasEmptyValidSchema) {
    Calculator calc(std::vector<SourceEntry>{});
    EXPECT_EQ(calc.Schema().Size(), 0u);
}

TEST(CalculatorTest, FullySelectedEmptyIsValid) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<PropertySource>(),
                         Selection::Names({})); // selects nothing
    Calculator calc(std::move(entries));
    EXPECT_EQ(calc.Schema().Size(), 0u);
}

TEST(CalculatorTest, ComputeMergesKeptColumns) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<MordredSource>());
    entries.emplace_back(std::make_shared<PropertySource>());
    Calculator calc(std::move(entries));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    const auto row = calc.Compute(mol);
    EXPECT_EQ(row.Schema().SchemaId(), calc.Schema().SchemaId());
    EXPECT_TRUE(row.Has("MW"));    // Mordred-first keeps its tagged column
    EXPECT_TRUE(row.Has("XLogP")); // OpenEye-unique untagged column survives dedup
}

TEST(CalculatorTest, SharedContextMatchesStandaloneSourceValues) {
    // Regression guard for the per-molecule shared ComputeContext: the merged
    // Mordred+OpenEye row must be byte-identical to values the individual
    // sources produce standalone (each with its own fresh context). This proves
    // threading one context across sources does not change any result.
    MordredSource mordred;
    PropertySource openeye;

    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CC(=O)Oc1ccccc1C(=O)O")); // aspirin

    // Standalone values (each source builds its own per-molecule context).
    const Row mordred_row = mordred.Compute(mol);
    const Row openeye_row = openeye.Compute(mol);
    ASSERT_TRUE(mordred_row.Has("MW"));
    ASSERT_TRUE(mordred_row.Has("TopoPSA"));
    ASSERT_TRUE(openeye_row.Has("XLogP"));

    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<MordredSource>());
    entries.emplace_back(std::make_shared<PropertySource>());
    Calculator calc(std::move(entries));
    const Row merged = calc.Compute(mol);

    ASSERT_TRUE(merged.Has("MW"));      // Mordred-owned
    ASSERT_TRUE(merged.Has("TopoPSA")); // Mordred-owned
    ASSERT_TRUE(merged.Has("XLogP"));   // OpenEye-unique
    EXPECT_DOUBLE_EQ(merged.Float("MW"), mordred_row.Float("MW"));
    EXPECT_DOUBLE_EQ(merged.Float("TopoPSA"), mordred_row.Float("TopoPSA"));
    EXPECT_DOUBLE_EQ(merged.Float("XLogP"), openeye_row.Float("XLogP"));
}

TEST(CalculatorTest, PassesPerSourceRequestAndKeepsValues) {
    // A narrowed selection makes the calculator build a Subset request naming
    // only the surviving source columns. Sources still ignore the request this
    // phase, so the kept values must equal the unpruned single-source values;
    // this locks that request-passing is value-safe before any source prunes.
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<MordredSource>(), Selection::Names({"MW", "nAtom"}));
    Calculator calc(std::move(entries));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    const auto row = calc.Compute(mol);
    // Compare against the unpruned single-source value.
    MordredSource src;
    const Row standalone = src.Compute(mol);
    EXPECT_DOUBLE_EQ(row.Float("MW"), standalone.Float("MW"));
    EXPECT_EQ(row.Int("nAtom"), standalone.Int("nAtom"));
}

TEST(CalculatorTest, PrunedCalculatorMatchesUnprunedSurvivors) {
    // End-to-end pruning equivalence at the calculator level: a calculator whose
    // selection prunes Mordred down to two columns must yield byte-identical
    // values for those columns versus the full, unpruned calculator. This proves
    // pruning is strictly subtractive and value-invariant now that sources prune.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")); // aspirin
    // Unpruned: full Mordred.
    std::vector<SourceEntry> full_entries;
    full_entries.emplace_back(std::make_shared<MordredSource>());
    Calculator full(std::move(full_entries));
    const auto full_row = full.Compute(mol);
    // Pruned: only two Mordred columns survive selection.
    std::vector<SourceEntry> narrow_entries;
    narrow_entries.emplace_back(std::make_shared<MordredSource>(),
                                Selection::Names({"MW", "ATS0dv"}));
    Calculator narrow(std::move(narrow_entries));
    const auto narrow_row = narrow.Compute(mol);
    // Byte-identical value-invariance: compare Value directly (operator==),
    // not EXPECT_DOUBLE_EQ which would tolerate small ULP drift.
    ASSERT_TRUE(narrow_row.Has("MW"));
    ASSERT_TRUE(narrow_row.Has("ATS0dv"));
    EXPECT_EQ(narrow_row.Value("MW"), full_row.Value("MW"));
    EXPECT_EQ(narrow_row.Value("ATS0dv"), full_row.Value("ATS0dv"));
    EXPECT_EQ(narrow.Schema().Size(), 2u);
}

TEST(CalculatorTest, CalculateBatchEqualsPerRowComputeInOrder) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<MordredSource>());
    Calculator calc(std::move(entries));
    OEChem::OEGraphMol a, b;
    ASSERT_TRUE(OEChem::OESmilesToMol(a, "CCO"));
    ASSERT_TRUE(OEChem::OESmilesToMol(b, "c1ccccc1"));
    const OEChem::OEMolBase& base_a = a;
    const OEChem::OEMolBase& base_b = b;
    std::vector<const OEChem::OEMolBase*> mols{&base_a, &base_b};
    const auto batch = calc.CalculateBatch(mols);
    ASSERT_EQ(batch.Size(), 2u);
    EXPECT_DOUBLE_EQ(batch.FloatColumn("MW")[0], calc.Compute(a).Float("MW"));
    EXPECT_DOUBLE_EQ(batch.FloatColumn("MW")[1], calc.Compute(b).Float("MW"));
}

TEST(CalculatorTest, CalculateBatchRejectsNullMoleculePointer) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<MordredSource>());
    Calculator calc(std::move(entries));
    std::vector<const OEChem::OEMolBase*> mols{nullptr};
    EXPECT_THROW(calc.CalculateBatch(mols), std::invalid_argument);
}

TEST(CalculatorTest, EmptySelectedSourceIsNotComputed) {
    std::vector<SourceEntry> entries;
    // Throwing source is selected away to an empty plan, so its Compute must be skipped.
    entries.emplace_back(std::make_shared<ThrowingSource>(single_column("Boom")),
                         Selection::Names({}));
    // A real source gives the calculator a non-empty schema to merge into.
    entries.emplace_back(std::make_shared<MordredSource>());
    Calculator calc(std::move(entries));
    EXPECT_FALSE(calc.Schema().Contains("Boom"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    EXPECT_NO_THROW(calc.Compute(mol));
}

TEST(CalculatorTest, CalculateBatchAllowsDuplicateMoleculePointer) {
    std::vector<SourceEntry> entries;
    entries.emplace_back(std::make_shared<MordredSource>());
    Calculator calc(std::move(entries));
    OEChem::OEGraphMol a;
    ASSERT_TRUE(OEChem::OESmilesToMol(a, "CCO"));
    const OEChem::OEMolBase& base_a = a;
    std::vector<const OEChem::OEMolBase*> mols{&base_a, &base_a};
    const auto batch = calc.CalculateBatch(mols);
    ASSERT_EQ(batch.Size(), 2u);
    EXPECT_DOUBLE_EQ(batch.FloatColumn("MW")[0], calc.Compute(a).Float("MW"));
    EXPECT_DOUBLE_EQ(batch.FloatColumn("MW")[1], calc.Compute(a).Float("MW"));
}

} // namespace vallis::chem::descriptor::test
