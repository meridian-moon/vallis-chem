#include <gtest/gtest.h>

#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/detail/batch_addresses.h"
#include "vallis/chem/descriptor/selection.h"

#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {
namespace {

descriptor::Spec string_spec() {
    descriptor::Spec spec;
    spec.value_type = descriptor::ValueType::STRING;
    spec.source_name = "unit-test";
    spec.source_type = "descriptor";
    spec.source_version = "1";
    spec.parameters = "kind=string";
    return spec;
}

descriptor::Spec integer_spec() {
    auto spec = string_spec();
    spec.value_type = descriptor::ValueType::INTEGER;
    spec.parameters = "kind=integer";
    return spec;
}

descriptor::Spec float_spec() {
    auto spec = string_spec();
    spec.value_type = descriptor::ValueType::FLOAT;
    spec.parameters = "kind=float";
    return spec;
}

std::shared_ptr<const descriptor::Schema> scalar_schema() {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "mordred:constitutional"});
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:atom_count"});
    builder.Add(descriptor::Definition{"Lipinski", ValueKind::BOOL, "mordred:filter"});
    builder.Add(descriptor::Definition{"Class", ValueKind::STRING, "manual:category"});
    return builder.Build();
}

std::shared_ptr<const descriptor::Schema> counted_integer_schema() {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"raw", ValueKind::COUNTED_INTEGER_KEYS, "test", "unit-test",
                                       "descriptor", "1", "kind=integer"});
    return builder.Build();
}

} // namespace

TEST(DescriptorBatchTest, BuildsColumnarBatchFromTypedRows) {
    const auto schema = scalar_schema();

    RowBuilder first(schema);
    first.Set("MW", descriptor::Value::Float(46.069));
    first.Set("nAtom", descriptor::Value::Int(9));
    first.Set("Lipinski", descriptor::Value::Bool(true));
    first.Set("Class", descriptor::Value::String("alcohol"));

    RowBuilder second(schema);
    second.Set("MW", descriptor::Value::Float(78.114));
    second.Set("nAtom", descriptor::Value::Int(12));
    second.Set("Lipinski", descriptor::Value::Bool(false));
    second.Set("Class", descriptor::Value::String("aromatic"));

    const auto batch = Batch::FromDescriptorSets({first.Build("ethanol"), second.Build("benzene")});

    EXPECT_EQ(batch.Size(), 2u);
    EXPECT_EQ(batch.Schema().SchemaId(), schema->SchemaId());
    EXPECT_DOUBLE_EQ(batch.FloatColumn("MW")[0], 46.069);
    EXPECT_DOUBLE_EQ(batch.FloatColumn("MW")[1], 78.114);
    EXPECT_EQ(batch.IntColumn("nAtom"), std::vector<std::int64_t>({9, 12}));
    EXPECT_EQ(batch.BoolColumn("Lipinski"), std::vector<std::uint8_t>({1u, 0u}));
    EXPECT_EQ(batch.StringColumn("Class"), std::vector<std::string>({"alcohol", "aromatic"}));
    EXPECT_EQ(batch.RowIds(), std::vector<std::string>({"ethanol", "benzene"}));
}

TEST(DescriptorBatchTest, SubsetsColumnsBySelection) {
    const auto schema = scalar_schema();

    RowBuilder row(schema);
    row.Set("MW", descriptor::Value::Float(46.069));
    row.Set("nAtom", descriptor::Value::Int(9));
    row.Set("Lipinski", descriptor::Value::Bool(true));
    row.Set("Class", descriptor::Value::String("alcohol"));

    const auto batch = Batch::FromDescriptorSets({row.Build("ethanol")});
    const auto subset = batch.Subset(Selection::Names({"nAtom", "MW"}));

    EXPECT_EQ(subset.Size(), 1u);
    EXPECT_EQ(subset.Schema().Size(), 2u);
    EXPECT_EQ(subset.Schema().Definition(0).name, "nAtom");
    EXPECT_EQ(subset.Schema().Definition(1).name, "MW");
    EXPECT_EQ(subset.IntColumn("nAtom")[0], 9);
    EXPECT_DOUBLE_EQ(subset.FloatColumn("MW")[0], 46.069);
    EXPECT_EQ(subset.RowIds(), std::vector<std::string>({"ethanol"}));
}

TEST(DescriptorBatchTest, ColumnarBatchPreservesMissingScalarDefaults) {
    const auto schema = scalar_schema();

    RowBuilder row(schema);
    row.Set("Class", descriptor::Value::String("partial"));

    const auto batch = Batch::FromDescriptorSets({row.Build("partial")});

    EXPECT_EQ(batch.FloatColumn("MW"), std::vector<double>({0.0}));
    EXPECT_EQ(batch.IntColumn("nAtom"), std::vector<std::int64_t>({0}));
    EXPECT_EQ(batch.BoolColumn("Lipinski"), std::vector<std::uint8_t>({0u}));
    EXPECT_EQ(batch.StringColumn("Class"), std::vector<std::string>({"partial"}));
}

TEST(DescriptorBatchTest, BuildsCsrStorageFromRows) {
    const auto first = Row::FromStrings(string_spec(), {"beta", "alpha", "beta"});
    const auto second = Row::FromStrings(string_spec(), {"gamma", "beta"});
    const auto empty = Row::FromStrings(string_spec(), {});

    const auto batch = Batch::FromDescriptorSets({first, second, empty});

    EXPECT_EQ(batch.Spec(), string_spec());
    EXPECT_EQ(batch.ValueType(), descriptor::ValueType::STRING);
    EXPECT_EQ(batch.Size(), 3u);
    EXPECT_EQ(batch.EntryCount(), 4u);
    EXPECT_EQ(batch.RowEntryCount(0), 2u);
    EXPECT_EQ(batch.RowEntryCount(1), 2u);
    EXPECT_EQ(batch.RowEntryCount(2), 0u);
    EXPECT_EQ(batch.RowOffset(0), 0u);
    EXPECT_EQ(batch.RowOffset(1), 2u);
    EXPECT_EQ(batch.RowOffset(2), 4u);
    EXPECT_EQ(batch.RowOffset(3), 4u);
    EXPECT_EQ(batch.StringKeys(), std::vector<std::string>({"alpha", "beta", "beta", "gamma"}));
    EXPECT_TRUE(batch.IntegerKeys().empty());
    EXPECT_TRUE(batch.FloatKeys().empty());
    EXPECT_EQ(batch.Counts(), std::vector<std::uint32_t>({1u, 2u, 1u, 1u}));
    EXPECT_EQ(batch.RowOffsets(), std::vector<std::uint64_t>({0u, 2u, 4u, 4u}));
    ASSERT_NE(batch.CountData(), nullptr);
    EXPECT_EQ(batch.CountData()[1], 2u);
    EXPECT_NE(batch.CountDataAddress(), 0u);
    ASSERT_NE(batch.RowOffsetData(), nullptr);
    EXPECT_EQ(batch.RowOffsetData()[2], 4u);
    EXPECT_NE(batch.RowOffsetDataAddress(), 0u);

    auto appended = Batch(string_spec());
    appended.Append(first);
    appended.Append(second);
    appended.Append(empty);
    EXPECT_EQ(appended, batch);
}

TEST(DescriptorBatchTest, BuildsCsrStorageFromOneColumnCountedRows) {
    const auto schema = counted_integer_schema();

    RowBuilder first(schema);
    first.Set("raw", descriptor::Value::CountedIntegerKeys({1, 3}, {2u, 1u}));

    RowBuilder second(schema);
    second.Set("raw", descriptor::Value::CountedIntegerKeys({2}, {4u}));

    const auto batch = Batch::FromDescriptorSets({first.Build(), second.Build()});

    EXPECT_EQ(batch.Spec(), integer_spec());
    EXPECT_EQ(batch.ValueType(), descriptor::ValueType::INTEGER);
    EXPECT_EQ(batch.Size(), 2u);
    EXPECT_EQ(batch.EntryCount(), 3u);
    EXPECT_EQ(batch.RowOffsets(), std::vector<std::uint64_t>({0u, 2u, 3u}));
    EXPECT_EQ(batch.IntegerKeys(), std::vector<std::int64_t>({1, 3, 2}));
    EXPECT_EQ(batch.Counts(), std::vector<std::uint32_t>({2u, 1u, 4u}));
}

TEST(DescriptorBatchTest, StoresOnlyActiveKeyVector) {
    const auto integers =
        Batch::FromDescriptorSets({Row::FromIntegers(integer_spec(), {7, -2, 7})});
    EXPECT_EQ(integers.ValueType(), descriptor::ValueType::INTEGER);
    EXPECT_EQ(integers.EntryCount(), 2u);
    EXPECT_TRUE(integers.StringKeys().empty());
    EXPECT_EQ(integers.IntegerKeys(), std::vector<std::int64_t>({-2, 7}));
    EXPECT_TRUE(integers.FloatKeys().empty());
    EXPECT_EQ(integers.Counts(), std::vector<std::uint32_t>({1u, 2u}));
    ASSERT_NE(integers.IntegerKeyData(), nullptr);
    EXPECT_EQ(integers.IntegerKeyData()[0], -2);
    EXPECT_NE(integers.IntegerKeyDataAddress(), 0u);
    EXPECT_EQ(integers.FloatKeyData(), nullptr);
    EXPECT_EQ(integers.FloatKeyDataAddress(), 0u);

    const auto floats = Batch::FromDescriptorSets({Row::FromFloats(float_spec(), {2.5, 1.0})});
    EXPECT_EQ(floats.ValueType(), descriptor::ValueType::FLOAT);
    EXPECT_EQ(floats.EntryCount(), 2u);
    EXPECT_TRUE(floats.StringKeys().empty());
    EXPECT_TRUE(floats.IntegerKeys().empty());
    EXPECT_EQ(floats.FloatKeys(), std::vector<double>({1.0, 2.5}));
    EXPECT_EQ(floats.Counts(), std::vector<std::uint32_t>({1u, 1u}));
    ASSERT_NE(floats.FloatKeyData(), nullptr);
    EXPECT_EQ(floats.FloatKeyData()[0], 1.0);
    EXPECT_NE(floats.FloatKeyDataAddress(), 0u);
    EXPECT_EQ(floats.IntegerKeyData(), nullptr);
    EXPECT_EQ(floats.IntegerKeyDataAddress(), 0u);
}

TEST(DescriptorBatchTest, EmptyBatchKeepsSpecAndSingleZeroOffset) {
    const Batch batch(integer_spec());

    EXPECT_EQ(batch.Spec(), integer_spec());
    EXPECT_EQ(batch.ValueType(), descriptor::ValueType::INTEGER);
    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.EntryCount(), 0u);
    EXPECT_EQ(batch.RowOffset(0), 0u);
    EXPECT_TRUE(batch.StringKeys().empty());
    EXPECT_TRUE(batch.IntegerKeys().empty());
    EXPECT_TRUE(batch.FloatKeys().empty());
    EXPECT_TRUE(batch.Counts().empty());
    EXPECT_EQ(batch.RowOffsets(), std::vector<std::uint64_t>({0u}));
    EXPECT_EQ(batch.CountData(), nullptr);
    EXPECT_EQ(batch.CountDataAddress(), 0u);
    ASSERT_NE(batch.RowOffsetData(), nullptr);
    EXPECT_EQ(batch.RowOffsetData()[0], 0u);
    EXPECT_NE(batch.RowOffsetDataAddress(), 0u);
}

TEST(DescriptorBatchTest, EmptyFromRowsReturnsDefaultBatch) {
    const auto batch = Batch::FromDescriptorSets({});

    EXPECT_EQ(batch.Spec(), descriptor::Spec());
    EXPECT_EQ(batch.ValueType(), descriptor::ValueType::STRING);
    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(batch.EntryCount(), 0u);
    EXPECT_EQ(batch.RowOffset(0), 0u);
    EXPECT_EQ(batch.RowOffsets(), std::vector<std::uint64_t>({0u}));
}

TEST(DescriptorBatchTest, EqualityIncludesWhetherSpecIsBound) {
    Batch unbound;
    Batch bound{descriptor::Spec()};

    EXPECT_NE(unbound, bound);

    unbound.Append(Row::FromIntegers(integer_spec(), {1}));
    EXPECT_THROW(bound.Append(Row::FromIntegers(integer_spec(), {1})), std::invalid_argument);
}

TEST(DescriptorBatchTest, RejectsMismatchedSpecs) {
    Batch batch(string_spec());
    batch.Append(Row::FromStrings(string_spec(), {"alpha"}));

    auto metadata_spec = string_spec();
    metadata_spec.source_version = "2";
    EXPECT_THROW(batch.Append(Row::FromStrings(metadata_spec, {"beta"})), std::invalid_argument);

    EXPECT_THROW(batch.Append(Row::FromIntegers(integer_spec(), {1})), std::invalid_argument);
}

TEST(DescriptorBatchTest, DefaultBatchTakesFirstRowSpec) {
    Batch batch;
    batch.Append(Row::FromIntegers(integer_spec(), {1, 2, 1}));

    EXPECT_EQ(batch.Spec(), integer_spec());
    EXPECT_EQ(batch.ValueType(), descriptor::ValueType::INTEGER);
    EXPECT_EQ(batch.Size(), 1u);
    EXPECT_EQ(batch.IntegerKeys(), std::vector<std::int64_t>({1, 2}));
    EXPECT_EQ(batch.Counts(), std::vector<std::uint32_t>({2u, 1u}));
}

TEST(DescriptorBatchTest, RowAccessRejectsOutOfRangeRows) {
    const auto batch = Batch::FromDescriptorSets({Row::FromStrings(string_spec(), {"alpha"})});

    EXPECT_EQ(batch.RowOffset(1), 1u);
    EXPECT_THROW(batch.RowOffset(2), std::out_of_range);
    EXPECT_THROW(batch.RowEntryCount(1), std::out_of_range);
}

TEST(DescriptorBatchTest, EqualityIncludesSpecKeysCountsAndOffsets) {
    const auto first =
        Batch::FromDescriptorSets({Row::FromStrings(string_spec(), {"alpha", "beta"})});
    const auto same =
        Batch::FromDescriptorSets({Row::FromStrings(string_spec(), {"beta", "alpha"})});
    const auto different_counts =
        Batch::FromDescriptorSets({Row::FromStrings(string_spec(), {"alpha"})});

    auto different_spec = string_spec();
    different_spec.source_version = "2";
    const auto with_different_spec =
        Batch::FromDescriptorSets({Row::FromStrings(different_spec, {"alpha"})});
    const auto different_offsets = Batch::FromDescriptorSets(
        {Row::FromStrings(string_spec(), {"alpha"}), Row::FromStrings(string_spec(), {"beta"})});

    EXPECT_EQ(first, same);
    EXPECT_NE(first, different_counts);
    EXPECT_NE(first, with_different_spec);
    EXPECT_NE(first, different_offsets);
}

TEST(DescriptorBatchTest, ToNumericMatrixWidensAndOrdersBySelection) {
    const auto schema = scalar_schema();

    RowBuilder first(schema);
    first.Set("MW", descriptor::Value::Float(46.069));
    first.Set("nAtom", descriptor::Value::Int(9));
    first.Set("Lipinski", descriptor::Value::Bool(true));

    RowBuilder second(schema);
    second.Set("MW", descriptor::Value::Float(78.114));
    second.Set("nAtom", descriptor::Value::Int(12));
    second.Set("Lipinski", descriptor::Value::Bool(false));

    const auto batch = Batch::FromDescriptorSets({first.Build("ethanol"), second.Build("benzene")});
    const auto matrix = batch.ToNumericMatrix(Selection::Names({"nAtom", "Lipinski", "MW"}));

    EXPECT_EQ(matrix.rows, 2u);
    EXPECT_EQ(matrix.columns, 3u);
    EXPECT_EQ(matrix.names, std::vector<std::string>({"nAtom", "Lipinski", "MW"}));
    EXPECT_DOUBLE_EQ(matrix.values[0], 9.0);
    EXPECT_DOUBLE_EQ(matrix.values[1], 1.0);
    EXPECT_DOUBLE_EQ(matrix.values[2], 46.069);
    EXPECT_DOUBLE_EQ(matrix.values[3], 12.0);
    EXPECT_DOUBLE_EQ(matrix.values[4], 0.0);
    EXPECT_DOUBLE_EQ(matrix.values[5], 78.114);
    EXPECT_EQ(matrix.validity, std::vector<std::uint8_t>({1u, 1u, 1u, 1u, 1u, 1u}));
}

TEST(DescriptorBatchTest, ToNumericMatrixReportsMissingValuesInValidity) {
    const auto schema = scalar_schema();

    RowBuilder row(schema);
    row.Set("nAtom", descriptor::Value::Int(9));

    const auto batch = Batch::FromDescriptorSets({row.Build("partial")});
    const auto matrix = batch.ToNumericMatrix(Selection::Names({"MW", "nAtom", "Lipinski"}));

    EXPECT_EQ(matrix.validity, std::vector<std::uint8_t>({0u, 1u, 0u}));
    EXPECT_DOUBLE_EQ(matrix.values[0], 0.0); // missing Float (MW)
    EXPECT_DOUBLE_EQ(matrix.values[1], 9.0); // present Int (nAtom)
    EXPECT_DOUBLE_EQ(matrix.values[2], 0.0); // missing Bool (Lipinski)
}

TEST(DescriptorBatchTest, ToNumericMatrixRejectsNonNumericColumns) {
    const auto schema = scalar_schema();

    RowBuilder row(schema);
    row.Set("Class", descriptor::Value::String("alcohol"));

    const auto batch = Batch::FromDescriptorSets({row.Build("alcohol")});

    EXPECT_THROW(batch.ToNumericMatrix(Selection::Names({"Class"})), std::invalid_argument);
}

TEST(DescriptorBatchTest, ToNumericMatrixRejectsNonNumericColumnsInAnEmptyBatch) {
    const auto batch = Batch::Empty(scalar_schema());

    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_THROW(batch.ToNumericMatrix(Selection::Names({"Class"})), std::invalid_argument);
}

TEST(DescriptorBatchTest, ToNumericMatrixRejectsLegacyStorage) {
    Batch batch;
    EXPECT_THROW(batch.ToNumericMatrix(Selection::Names({"MW"})), std::invalid_argument);
}

TEST(DescriptorBatchTest, ToNumericMatrixAcceptsAnEmptySelection) {
    const auto schema = scalar_schema();

    RowBuilder row(schema);
    row.Set("MW", descriptor::Value::Float(46.069));

    const auto batch = Batch::FromDescriptorSets({row.Build("ethanol")});
    const auto matrix = batch.ToNumericMatrix(Selection::Names({}));

    EXPECT_EQ(matrix.rows, 1u);
    EXPECT_EQ(matrix.columns, 0u);
    EXPECT_TRUE(matrix.values.empty());
    EXPECT_TRUE(matrix.validity.empty());
}

TEST(DescriptorBatchTest, ToNumericMatrixRejectsUnresolvableColumnName) {
    const auto schema = scalar_schema();

    RowBuilder row(schema);
    row.Set("MW", descriptor::Value::Float(46.069));

    const auto batch = Batch::FromDescriptorSets({row.Build("ethanol")});

    EXPECT_THROW(batch.ToNumericMatrix(Selection::Names({"NotAColumn"})), std::out_of_range);
}

TEST(DescriptorBatchTest, ToNumericMatrixRejectsOutOfRangeIndex) {
    const auto schema = scalar_schema();

    RowBuilder row(schema);
    row.Set("MW", descriptor::Value::Float(46.069));

    const auto batch = Batch::FromDescriptorSets({row.Build("ethanol")});

    EXPECT_THROW(batch.ToNumericMatrix(Selection::Indices({999})), std::out_of_range);
}

TEST(DescriptorBatchTest, ToNumericMatrixAfterFailedAppendWithNonScalarSchema) {
    // A failed Append must leave the batch exactly as it was (schema_ uncommitted, Size() zero),
    // so that ToNumericMatrix reports the absent schema instead of indexing columns_ against a
    // schema that advertises more columns than the vector holds.
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"raw", ValueKind::COUNTED_INTEGER_KEYS, "test:nonscalar"});
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "test:scalar"});
    const auto schema = builder.Build();

    RowBuilder row_builder(schema);
    row_builder.Set("MW", descriptor::Value::Float(46.069));

    Batch batch;
    EXPECT_THROW({ batch.Append(row_builder.Build("test")); }, std::invalid_argument);

    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_THROW(static_cast<void>(batch.Schema()), std::invalid_argument);
    EXPECT_THROW(batch.ToNumericMatrix(Selection::Names({"MW"})), std::invalid_argument);
}

TEST(DescriptorBatchTest, ToNumericMatrixAcceptsIntAtExactlyTwoToThe53) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"LargeInt", ValueKind::INT, "test:int"});
    const auto schema = builder.Build();

    RowBuilder row(schema);
    constexpr auto exactly_2_53 = static_cast<std::int64_t>(std::uint64_t{1} << 53U);
    row.Set("LargeInt", descriptor::Value::Int(exactly_2_53));

    const auto batch = Batch::FromDescriptorSets({row.Build("test")});
    const auto matrix = batch.ToNumericMatrix(Selection::Names({"LargeInt"}));

    EXPECT_EQ(matrix.rows, 1u);
    EXPECT_EQ(matrix.columns, 1u);
    EXPECT_DOUBLE_EQ(matrix.values[0], 9007199254740992.0);
}

TEST(DescriptorBatchTest, ToNumericMatrixRejectsIntBeyondTwoToThe53) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"LargeInt", ValueKind::INT, "test:int"});
    const auto schema = builder.Build();

    RowBuilder row(schema);
    constexpr auto beyond_2_53 = static_cast<std::int64_t>(std::uint64_t{1} << 53U) + 1;
    row.Set("LargeInt", descriptor::Value::Int(beyond_2_53));

    const auto batch = Batch::FromDescriptorSets({row.Build("test")});

    EXPECT_THROW(batch.ToNumericMatrix(Selection::Names({"LargeInt"})), std::invalid_argument);
}

TEST(DescriptorBatchTest, ToNumericMatrixRejectsNegativeIntBeyondTwoToThe53) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"LargeInt", ValueKind::INT, "test:int"});
    const auto schema = builder.Build();

    RowBuilder row(schema);
    constexpr auto beyond_neg_2_53 = -(static_cast<std::int64_t>(std::uint64_t{1} << 53U) + 1);
    row.Set("LargeInt", descriptor::Value::Int(beyond_neg_2_53));

    const auto batch = Batch::FromDescriptorSets({row.Build("test")});

    EXPECT_THROW(batch.ToNumericMatrix(Selection::Names({"LargeInt"})), std::invalid_argument);
}

TEST(DescriptorBatchTest, MatchesThePythonToNumericMatrixFixture) {
    // Mirrors tests/python/test_descriptor_numeric.py::_mixed_batch. Both sides must
    // agree on values, validity, and column order; Python reimplements this in pure
    // Python rather than binding it.
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, ""});
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, ""});
    builder.Add(descriptor::Definition{"Lipinski", ValueKind::BOOL, ""});
    builder.Add(descriptor::Definition{"Source", ValueKind::STRING, ""});
    const auto schema = builder.Build();

    RowBuilder first(schema);
    first.Set("MW", descriptor::Value::Float(1.0));
    first.Set("nAtom", descriptor::Value::Int(2));
    first.Set("Lipinski", descriptor::Value::Bool(true));
    first.Set("Source", descriptor::Value::String("x"));

    RowBuilder second(schema);
    second.Set("MW", descriptor::Value::Float(4.0));
    second.Set("nAtom", descriptor::Value::Int(6));
    second.Set("Lipinski", descriptor::Value::Bool(false));
    second.Set("Source", descriptor::Value::String("y"));

    RowBuilder third(schema);
    third.Set("nAtom", descriptor::Value::Int(6));
    third.Set("Lipinski", descriptor::Value::Bool(false));
    third.Set("Source", descriptor::Value::String("z"));

    const auto batch =
        Batch::FromDescriptorSets({first.Build("r0"), second.Build("r1"), third.Build("r2")});
    const auto matrix = batch.ToNumericMatrix(Selection::Names({"MW", "nAtom", "Lipinski"}));

    ASSERT_EQ(matrix.rows, 3u);
    ASSERT_EQ(matrix.columns, 3u);
    EXPECT_EQ(matrix.names, (std::vector<std::string>{"MW", "nAtom", "Lipinski"}));

    const std::vector<double> expected{1.0, 2.0, 1.0, 4.0, 6.0, 0.0, 0.0, 6.0, 0.0};
    for (std::size_t index = 0u; index < expected.size(); ++index) {
        if (index == 6u) {
            EXPECT_EQ(matrix.validity[index], 0u);
            continue; // The missing slot's value is unspecified; only validity is contractual.
        }
        EXPECT_EQ(matrix.validity[index], 1u);
        EXPECT_DOUBLE_EQ(matrix.values[index], expected[index]);
    }
}

TEST(DescriptorBatchTest, DetailColumnAddressesPointAtTheStoredColumn) {
    const auto schema = scalar_schema();

    RowBuilder first(schema);
    first.Set("MW", descriptor::Value::Float(46.069));
    first.Set("nAtom", descriptor::Value::Int(9));
    RowBuilder second(schema);
    second.Set("Class", descriptor::Value::String("partial"));
    RowBuilder third(schema);
    third.Set("MW", descriptor::Value::Float(78.114));

    const auto batch = Batch::FromDescriptorSets(
        {first.Build("ethanol"), second.Build("partial"), third.Build("benzene")});

    const auto* values =
        reinterpret_cast<const double*>(detail::float_column_data_address(batch, "MW"));
    ASSERT_NE(values, nullptr);
    EXPECT_DOUBLE_EQ(values[0], 46.069);
    EXPECT_DOUBLE_EQ(values[2], 78.114);
    // The address reads the column in place, so it agrees with the copy.
    EXPECT_EQ(std::vector<double>(values, values + 3), batch.FloatColumn("MW"));

    // Validity bytes are exactly 0 or 1 for every scalar kind, so Python can view them as bool.
    const auto* mw_validity =
        reinterpret_cast<const std::uint8_t*>(detail::column_validity_address(batch, "MW"));
    EXPECT_EQ(std::vector<std::uint8_t>(mw_validity, mw_validity + 3),
              std::vector<std::uint8_t>({1u, 0u, 1u}));
    for (const auto* name : {"nAtom", "Lipinski", "Class"}) {
        const auto* validity =
            reinterpret_cast<const std::uint8_t*>(detail::column_validity_address(batch, name));
        EXPECT_EQ(std::vector<std::uint8_t>(validity, validity + 3), batch.ColumnValidity(name))
            << name;
    }
}

TEST(DescriptorBatchTest, DetailColumnAddressesRejectInvalidColumns) {
    const auto batch = Batch::Empty(scalar_schema());
    EXPECT_EQ(detail::float_column_data_address(batch, "MW"), 0u);
    EXPECT_EQ(detail::column_validity_address(batch, "MW"), 0u);
    EXPECT_THROW(detail::float_column_data_address(batch, "nAtom"), std::invalid_argument);
    EXPECT_THROW(detail::float_column_data_address(batch, "missing"), std::out_of_range);
    EXPECT_THROW(detail::column_validity_address(batch, "missing"), std::out_of_range);

    const auto legacy = Batch::FromDescriptorSets({Row::FromStrings(string_spec(), {"alpha"})});
    EXPECT_THROW(detail::float_column_data_address(legacy, "MW"), std::invalid_argument);
    EXPECT_THROW(detail::column_validity_address(legacy, "MW"), std::invalid_argument);
}

TEST(DescriptorBatchTest, RowValuesReturnsOneRowWithMissingValuesEmpty) {
    const auto schema = scalar_schema();

    RowBuilder first(schema);
    first.Set("MW", descriptor::Value::Float(46.069));
    first.Set("nAtom", descriptor::Value::Int(9));
    first.Set("Lipinski", descriptor::Value::Bool(true));
    first.Set("Class", descriptor::Value::String("alcohol"));
    RowBuilder second(schema);
    second.Set("Lipinski", descriptor::Value::Bool(false));

    const auto batch = Batch::FromDescriptorSets({first.Build("ethanol"), second.Build("partial")});

    const auto row = batch.RowValues(0);
    ASSERT_EQ(row.size(), 4u);
    EXPECT_EQ(row[0], std::optional(descriptor::Value::Float(46.069)));
    EXPECT_EQ(row[1], std::optional(descriptor::Value::Int(9)));
    EXPECT_EQ(row[2], std::optional(descriptor::Value::Bool(true)));
    EXPECT_EQ(row[3], std::optional(descriptor::Value::String("alcohol")));

    const auto partial = batch.RowValues(1);
    ASSERT_EQ(partial.size(), 4u);
    EXPECT_FALSE(partial[0].has_value());
    EXPECT_FALSE(partial[1].has_value());
    EXPECT_EQ(partial[2], std::optional(descriptor::Value::Bool(false)));
    EXPECT_FALSE(partial[3].has_value());

    EXPECT_THROW(batch.RowValues(2), std::out_of_range);
    const auto legacy = Batch::FromDescriptorSets({Row::FromStrings(string_spec(), {"alpha"})});
    EXPECT_THROW(legacy.RowValues(0), std::invalid_argument);
}

} // namespace vallis::chem::descriptor::test
