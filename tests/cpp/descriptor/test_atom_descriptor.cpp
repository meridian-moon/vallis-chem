#include <gtest/gtest.h>

#include "vallis/chem/descriptor/atom_batch.h"

#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {
namespace {

std::shared_ptr<const descriptor::Schema> test_schema() {
    SchemaBuilder builder;
    descriptor::Definition col_a;
    col_a.name = "col_a";
    col_a.value_kind = ValueKind::FLOAT;
    builder.Add(col_a);

    descriptor::Definition col_b;
    col_b.name = "col_b";
    col_b.value_kind = ValueKind::FLOAT;
    builder.Add(col_b);

    return builder.Build();
}

} // namespace

TEST(AtomRowTest, StoresAtomIndicesAndValuesWithMissing) {
    auto schema = test_schema();
    std::vector<std::uint32_t> atom_indices = {0u, 1u, 2u};
    std::vector<std::vector<std::optional<double>>> columns = {
        {1.0, 2.0, std::nullopt}, // col_a
        {3.5, std::nullopt, 4.5}  // col_b
    };

    AtomRow set(schema, atom_indices, columns);

    EXPECT_EQ(set.AtomCount(), 3u);
    EXPECT_EQ(&set.Schema(), schema.get());
    EXPECT_EQ(set.AtomIndices(), atom_indices);

    // col_a present values
    EXPECT_EQ(set.Value(0, "col_a"), std::optional<double>(1.0));
    EXPECT_EQ(set.Value(1, "col_a"), std::optional<double>(2.0));
    EXPECT_EQ(set.Value(2, "col_a"), std::nullopt);

    // col_b present and missing
    EXPECT_EQ(set.Value(0, "col_b"), std::optional<double>(3.5));
    EXPECT_EQ(set.Value(1, "col_b"), std::nullopt);
    EXPECT_EQ(set.Value(2, "col_b"), std::optional<double>(4.5));

    // By column index
    EXPECT_EQ(set.Value(0, 0), std::optional<double>(1.0));
    EXPECT_EQ(set.Value(1, 1), std::nullopt);
}

TEST(AtomRowTest, EmptySetHasZeroAtoms) {
    auto schema = test_schema();
    auto empty = AtomRow::Empty(schema);

    EXPECT_EQ(empty.AtomCount(), 0u);
    EXPECT_EQ(&empty.Schema(), schema.get());
    EXPECT_TRUE(empty.AtomIndices().empty());
}

TEST(AtomRowTest, RejectsColumnCountMismatch) {
    auto schema = test_schema(); // expects 2 columns
    std::vector<std::uint32_t> atom_indices = {0u};
    std::vector<std::vector<std::optional<double>>> wrong_columns = {
        {1.0} // only 1 column
    };

    EXPECT_THROW(AtomRow(schema, atom_indices, wrong_columns), std::invalid_argument);
}

TEST(AtomRowTest, RejectsShorterColumn) {
    auto schema = test_schema();
    std::vector<std::uint32_t> atom_indices = {0u, 1u, 2u};
    std::vector<std::vector<std::optional<double>>> ragged_columns = {
        {1.0, 2.0},     // too short: only 2 values for 3 atoms
        {3.0, 4.0, 5.0} // correct length
    };

    EXPECT_THROW(AtomRow(schema, atom_indices, ragged_columns), std::invalid_argument);
}

TEST(AtomRowTest, RejectsLongerColumn) {
    auto schema = test_schema();
    std::vector<std::uint32_t> atom_indices = {0u, 1u};
    std::vector<std::vector<std::optional<double>>> ragged_columns = {
        {1.0, 2.0},          // correct length
        {3.0, 4.0, 5.0, 6.0} // too long: 4 values for 2 atoms
    };

    EXPECT_THROW(AtomRow(schema, atom_indices, ragged_columns), std::invalid_argument);
}

TEST(BondRowTest, StoresBondEndpointsAndValues) {
    auto schema = test_schema();
    std::vector<std::pair<std::uint32_t, std::uint32_t>> bond_endpoints = {{0u, 1u}, {1u, 2u}};
    std::vector<std::vector<std::optional<double>>> columns = {
        {0.5, 1.5}, // col_a
        {2.0, 3.0}  // col_b
    };

    BondRow set(schema, bond_endpoints, columns);

    EXPECT_EQ(set.BondCount(), 2u);
    EXPECT_EQ(&set.Schema(), schema.get());
    EXPECT_EQ(set.BondEndpoints(), bond_endpoints);

    EXPECT_EQ(set.Value(0, "col_a"), std::optional<double>(0.5));
    EXPECT_EQ(set.Value(1, "col_b"), std::optional<double>(3.0));
    EXPECT_EQ(set.Value(0, 1), std::optional<double>(2.0));
}

TEST(BondRowTest, EmptySetHasZeroBonds) {
    auto schema = test_schema();
    auto empty = BondRow::Empty(schema);

    EXPECT_EQ(empty.BondCount(), 0u);
    EXPECT_EQ(&empty.Schema(), schema.get());
    EXPECT_TRUE(empty.BondEndpoints().empty());
}

TEST(BondRowTest, RejectsShorterColumn) {
    auto schema = test_schema();
    std::vector<std::pair<std::uint32_t, std::uint32_t>> bond_endpoints = {
        {0u, 1u}, {1u, 2u}, {2u, 3u}};
    std::vector<std::vector<std::optional<double>>> ragged_columns = {
        {1.0, 2.0},     // too short: only 2 values for 3 bonds
        {3.0, 4.0, 5.0} // correct length
    };

    EXPECT_THROW(BondRow(schema, bond_endpoints, ragged_columns), std::invalid_argument);
}

TEST(BondRowTest, RejectsLongerColumn) {
    auto schema = test_schema();
    std::vector<std::pair<std::uint32_t, std::uint32_t>> bond_endpoints = {{0u, 1u}, {1u, 2u}};
    std::vector<std::vector<std::optional<double>>> ragged_columns = {
        {1.0, 2.0},          // correct length
        {3.0, 4.0, 5.0, 6.0} // too long: 4 values for 2 bonds
    };

    EXPECT_THROW(BondRow(schema, bond_endpoints, ragged_columns), std::invalid_argument);
}

TEST(AtomBatchTest, BatchesMultipleSetsIncludingEmpty) {
    auto schema = test_schema();

    // First set: 2 atoms
    std::vector<std::uint32_t> atoms1 = {0u, 1u};
    std::vector<std::vector<std::optional<double>>> cols1 = {{1.0, 2.0}, {3.0, 4.0}};
    AtomRow set1(schema, atoms1, cols1);

    // Second set: Empty (skipped molecule)
    AtomRow set2 = AtomRow::Empty(schema);

    // Third set: 1 atom
    std::vector<std::uint32_t> atoms3 = {0u};
    std::vector<std::vector<std::optional<double>>> cols3 = {{5.0}, {6.0}};
    AtomRow set3(schema, atoms3, cols3);

    AtomBatch batch = AtomBatch::Empty(schema);
    batch.Append(set1);
    batch.Append(set2);
    batch.Append(set3);

    // Three molecule segments
    EXPECT_EQ(batch.Size(), 3u);
    EXPECT_EQ(batch.AtomCount(), 3u); // 2 + 0 + 1

    // Segment atom counts
    EXPECT_EQ(batch.SegmentAtomCount(0), 2u);
    EXPECT_EQ(batch.SegmentAtomCount(1), 0u); // empty segment preserved
    EXPECT_EQ(batch.SegmentAtomCount(2), 1u);

    // CSR offsets
    EXPECT_NE(batch.RowOffsetDataAddress(), 0u);
}

TEST(BondBatchTest, BatchesMultipleSetsIncludingEmpty) {
    auto schema = test_schema();

    // First set: 2 bonds
    std::vector<std::pair<std::uint32_t, std::uint32_t>> bonds1 = {{0u, 1u}, {1u, 2u}};
    std::vector<std::vector<std::optional<double>>> cols1 = {{1.0, 2.0}, {3.0, 4.0}};
    BondRow set1(schema, bonds1, cols1);

    // Second set: Empty
    BondRow set2 = BondRow::Empty(schema);

    // Third set: 1 bond
    std::vector<std::pair<std::uint32_t, std::uint32_t>> bonds3 = {{0u, 1u}};
    std::vector<std::vector<std::optional<double>>> cols3 = {{5.0}, {6.0}};
    BondRow set3(schema, bonds3, cols3);

    BondBatch batch = BondBatch::Empty(schema);
    batch.Append(set1);
    batch.Append(set2);
    batch.Append(set3);

    EXPECT_EQ(batch.Size(), 3u);
    EXPECT_EQ(batch.BondCount(), 3u);

    EXPECT_EQ(batch.SegmentBondCount(0), 2u);
    EXPECT_EQ(batch.SegmentBondCount(1), 0u);
    EXPECT_EQ(batch.SegmentBondCount(2), 1u);
}

// The Empty factories are public and SWIG-exposed, so a null schema must raise an
// argument error (ValueError in Python) instead of being dereferenced.
TEST(EmptyFactoryTest, RejectsNullSchema) {
    const std::shared_ptr<const descriptor::Schema> null_schema;
    EXPECT_THROW(AtomRow::Empty(null_schema), std::invalid_argument);
    EXPECT_THROW(BondRow::Empty(null_schema), std::invalid_argument);
    EXPECT_THROW(AtomBatch::Empty(null_schema), std::invalid_argument);
    EXPECT_THROW(BondBatch::Empty(null_schema), std::invalid_argument);
}

TEST(AtomBatchTest, RejectsDifferentColumnCount) {
    auto schema = test_schema(); // 2 columns

    // Build a different schema with 3 columns
    SchemaBuilder builder;
    descriptor::Definition col_a;
    col_a.name = "col_a";
    builder.Add(col_a);
    descriptor::Definition col_b;
    col_b.name = "col_b";
    builder.Add(col_b);
    descriptor::Definition col_c;
    col_c.name = "col_c";
    builder.Add(col_c);
    auto different_schema = builder.Build();

    std::vector<std::uint32_t> atoms = {0u};
    std::vector<std::vector<std::optional<double>>> cols = {{1.0}, {2.0}, {3.0}};
    AtomRow set(different_schema, atoms, cols);

    AtomBatch batch = AtomBatch::Empty(schema);
    EXPECT_THROW(batch.Append(set), std::invalid_argument);
}

TEST(AtomBatchTest, RejectsReorderedSchema) {
    // Build schema with col_a, col_b
    auto schema = test_schema();

    // Build reversed schema with col_b, col_a
    SchemaBuilder builder;
    descriptor::Definition col_b;
    col_b.name = "col_b";
    builder.Add(col_b);
    descriptor::Definition col_a;
    col_a.name = "col_a";
    builder.Add(col_a);
    auto reordered_schema = builder.Build();

    std::vector<std::uint32_t> atoms = {0u};
    std::vector<std::vector<std::optional<double>>> cols = {{1.0}, {2.0}};
    AtomRow set(reordered_schema, atoms, cols);

    AtomBatch batch = AtomBatch::Empty(schema);
    EXPECT_THROW(batch.Append(set), std::invalid_argument);
}

TEST(AtomBatchTest, RejectsSameNameDifferentMetadata) {
    // Build schema with col_a, col_b (default metadata)
    auto schema = test_schema();

    // Build schema with same names but different metadata
    SchemaBuilder builder;
    descriptor::Definition col_a;
    col_a.name = "col_a";
    col_a.value_kind = ValueKind::FLOAT;
    col_a.units = "kcal/mol"; // different metadata
    builder.Add(col_a);

    descriptor::Definition col_b;
    col_b.name = "col_b";
    col_b.value_kind = ValueKind::FLOAT;
    col_b.description = "Test description"; // different metadata
    builder.Add(col_b);

    auto different_metadata_schema = builder.Build();

    // Verify the schemas actually have different SchemaIds
    EXPECT_NE(schema->SchemaId(), different_metadata_schema->SchemaId());

    std::vector<std::uint32_t> atoms = {0u};
    std::vector<std::vector<std::optional<double>>> cols = {{1.0}, {2.0}};
    AtomRow set(different_metadata_schema, atoms, cols);

    AtomBatch batch = AtomBatch::Empty(schema);
    EXPECT_THROW(batch.Append(set), std::invalid_argument);
}

TEST(AtomBatchTest, RejectedAppendLeavesStateUnchanged) {
    auto schema = test_schema();

    // Create a valid set and append it
    std::vector<std::uint32_t> atoms1 = {0u, 1u};
    std::vector<std::vector<std::optional<double>>> cols1 = {{1.0, 2.0}, {3.0, 4.0}};
    AtomRow set1(schema, atoms1, cols1);

    AtomBatch batch = AtomBatch::Empty(schema);
    batch.Append(set1);

    const auto initial_size = batch.Size();
    const auto initial_atom_count = batch.AtomCount();

    // Build a mismatched schema set
    SchemaBuilder builder;
    descriptor::Definition col_x;
    col_x.name = "col_x";
    builder.Add(col_x);
    descriptor::Definition col_y;
    col_y.name = "col_y";
    builder.Add(col_y);
    auto bad_schema = builder.Build();

    std::vector<std::uint32_t> atoms2 = {0u};
    std::vector<std::vector<std::optional<double>>> cols2 = {{5.0}, {6.0}};
    AtomRow bad_set(bad_schema, atoms2, cols2);

    // Append should fail
    EXPECT_THROW(batch.Append(bad_set), std::invalid_argument);

    // Batch state should be unchanged
    EXPECT_EQ(batch.Size(), initial_size);
    EXPECT_EQ(batch.AtomCount(), initial_atom_count);
    EXPECT_EQ(batch.SegmentAtomCount(0), 2u);
}

TEST(BondBatchTest, RejectsDifferentColumnCount) {
    auto schema = test_schema(); // 2 columns

    SchemaBuilder builder;
    descriptor::Definition col_a;
    col_a.name = "col_a";
    builder.Add(col_a);
    descriptor::Definition col_b;
    col_b.name = "col_b";
    builder.Add(col_b);
    descriptor::Definition col_c;
    col_c.name = "col_c";
    builder.Add(col_c);
    auto different_schema = builder.Build();

    std::vector<std::pair<std::uint32_t, std::uint32_t>> bonds = {{0u, 1u}};
    std::vector<std::vector<std::optional<double>>> cols = {{1.0}, {2.0}, {3.0}};
    BondRow set(different_schema, bonds, cols);

    BondBatch batch = BondBatch::Empty(schema);
    EXPECT_THROW(batch.Append(set), std::invalid_argument);
}

TEST(BondBatchTest, RejectsReorderedSchema) {
    auto schema = test_schema();

    SchemaBuilder builder;
    descriptor::Definition col_b;
    col_b.name = "col_b";
    builder.Add(col_b);
    descriptor::Definition col_a;
    col_a.name = "col_a";
    builder.Add(col_a);
    auto reordered_schema = builder.Build();

    std::vector<std::pair<std::uint32_t, std::uint32_t>> bonds = {{0u, 1u}};
    std::vector<std::vector<std::optional<double>>> cols = {{1.0}, {2.0}};
    BondRow set(reordered_schema, bonds, cols);

    BondBatch batch = BondBatch::Empty(schema);
    EXPECT_THROW(batch.Append(set), std::invalid_argument);
}

TEST(BondBatchTest, RejectsSameNameDifferentMetadata) {
    // Build schema with col_a, col_b (default metadata)
    auto schema = test_schema();

    // Build schema with same names but different metadata
    SchemaBuilder builder;
    descriptor::Definition col_a;
    col_a.name = "col_a";
    col_a.value_kind = ValueKind::FLOAT;
    col_a.units = "Angstroms"; // different metadata
    builder.Add(col_a);

    descriptor::Definition col_b;
    col_b.name = "col_b";
    col_b.value_kind = ValueKind::FLOAT;
    col_b.description = "Bond descriptor"; // different metadata
    builder.Add(col_b);

    auto different_metadata_schema = builder.Build();

    // Verify the schemas actually have different SchemaIds
    EXPECT_NE(schema->SchemaId(), different_metadata_schema->SchemaId());

    std::vector<std::pair<std::uint32_t, std::uint32_t>> bonds = {{0u, 1u}};
    std::vector<std::vector<std::optional<double>>> cols = {{1.0}, {2.0}};
    BondRow set(different_metadata_schema, bonds, cols);

    BondBatch batch = BondBatch::Empty(schema);
    EXPECT_THROW(batch.Append(set), std::invalid_argument);
}

TEST(BondBatchTest, RejectedAppendLeavesStateUnchanged) {
    auto schema = test_schema();

    std::vector<std::pair<std::uint32_t, std::uint32_t>> bonds1 = {{0u, 1u}, {1u, 2u}};
    std::vector<std::vector<std::optional<double>>> cols1 = {{1.0, 2.0}, {3.0, 4.0}};
    BondRow set1(schema, bonds1, cols1);

    BondBatch batch = BondBatch::Empty(schema);
    batch.Append(set1);

    const auto initial_size = batch.Size();
    const auto initial_bond_count = batch.BondCount();

    SchemaBuilder builder;
    descriptor::Definition col_x;
    col_x.name = "col_x";
    builder.Add(col_x);
    descriptor::Definition col_y;
    col_y.name = "col_y";
    builder.Add(col_y);
    auto bad_schema = builder.Build();

    std::vector<std::pair<std::uint32_t, std::uint32_t>> bonds2 = {{0u, 1u}};
    std::vector<std::vector<std::optional<double>>> cols2 = {{5.0}, {6.0}};
    BondRow bad_set(bad_schema, bonds2, cols2);

    EXPECT_THROW(batch.Append(bad_set), std::invalid_argument);

    EXPECT_EQ(batch.Size(), initial_size);
    EXPECT_EQ(batch.BondCount(), initial_bond_count);
    EXPECT_EQ(batch.SegmentBondCount(0), 2u);
}

} // namespace vallis::chem::descriptor::test
