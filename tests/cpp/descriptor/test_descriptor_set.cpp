#include "vallis/chem/descriptor/row.h"

#include <gtest/gtest.h>

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {

namespace {

std::shared_ptr<const descriptor::Schema> mixed_schema() {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "mordred:constitutional"});
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:atom_count"});
    descriptor::Definition lipinski{"Lipinski", ValueKind::BOOL, "mordred:filter"};
    lipinski.prerequisites = PREREQUISITE_COORDINATES_3D;
    builder.Add(lipinski);
    builder.Add(descriptor::Definition{"Class", ValueKind::STRING, "manual:category"});
    return builder.Build();
}

std::shared_ptr<const descriptor::Schema> shaped_schema() {
    descriptor::Definition matrix{"jacobian", ValueKind::FLOAT_MATRIX};
    matrix.shape = descriptor::Shape{{2u, 2u}};

    SchemaBuilder builder;
    builder.Add(matrix);
    return builder.Build();
}

std::shared_ptr<const descriptor::Schema> counted_string_schema() {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"raw", ValueKind::COUNTED_STRING_KEYS, "test", "unit-test",
                                       "descriptor", "1", "kind=string"});
    return builder.Build();
}

} // namespace

TEST(TypedRowTest, StoresTypedValuesAgainstSharedSchema) {
    RowBuilder builder(mixed_schema());
    builder.Set("MW", descriptor::Value::Float(46.069));
    builder.Set("nAtom", descriptor::Value::Int(9));
    builder.Set("Lipinski", descriptor::Value::Bool(true));
    builder.Set("Class", descriptor::Value::String("alcohol"));

    const auto row = builder.Build();

    EXPECT_DOUBLE_EQ(row.Float("MW"), 46.069);
    EXPECT_EQ(row.Int("nAtom"), 9);
    EXPECT_TRUE(row.Bool("Lipinski"));
    EXPECT_EQ(row.String("Class"), "alcohol");
    EXPECT_TRUE(row.Has("MW"));
}

TEST(TypedRowTest, PreservesMissingValues) {
    RowBuilder builder(mixed_schema());
    builder.Set("MW", descriptor::Value::Float(46.069));

    const auto row = builder.Build();

    EXPECT_TRUE(row.Has("MW"));
    EXPECT_FALSE(row.Has("nAtom"));
    EXPECT_THROW(static_cast<void>(row.Int("nAtom")), std::invalid_argument);
}

TEST(TypedRowTest, LeavesValuesMissingWhenPrerequisitesAreUnavailable) {
    RowBuilder builder(mixed_schema(), PREREQUISITE_GRAPH);
    builder.Set("MW", descriptor::Value::Float(46.069));
    builder.Set("Lipinski", descriptor::Value::Bool(true));

    const auto row = builder.Build();

    EXPECT_EQ(builder.AvailablePrerequisites(), PREREQUISITE_GRAPH);
    EXPECT_TRUE(row.Has("MW"));
    EXPECT_FALSE(row.Has("Lipinski"));
    EXPECT_EQ(missing_prerequisites(
                  row.Schema().Definition(row.Schema().IndexOf("Lipinski")).prerequisites,
                  builder.AvailablePrerequisites()),
              PREREQUISITE_COORDINATES_3D);
    EXPECT_FALSE(
        prerequisites_satisfied(PREREQUISITE_COORDINATES_3D, builder.AvailablePrerequisites()));
}

TEST(TypedRowTest, RejectsWrongValueKind) {
    RowBuilder builder(mixed_schema());
    EXPECT_THROW(builder.Set("MW", descriptor::Value::String("wrong")), std::invalid_argument);
    EXPECT_THROW(Row(mixed_schema(), {descriptor::Value::String("wrong")}), std::invalid_argument);
    EXPECT_THROW(Row(mixed_schema(), {descriptor::Value::Float(46.069), descriptor::Value::Int(9)}),
                 std::invalid_argument);
}

TEST(TypedRowTest, RejectsWrongShape) {
    RowBuilder builder(shaped_schema());
    EXPECT_THROW(
        builder.Set("jacobian", descriptor::Value::FloatMatrix({4u}, {1.0, 2.0, 3.0, 4.0})),
        std::invalid_argument);
    EXPECT_THROW(
        Row(shaped_schema(), {descriptor::Value::FloatMatrix({1u, 4u}, {1.0, 2.0, 3.0, 4.0})}),
        std::invalid_argument);
}

TEST(TypedRowTest, RejectsLegacyCountedKeyAccessors) {
    RowBuilder builder(mixed_schema());
    builder.Set("MW", descriptor::Value::Float(46.069));

    const auto row = builder.Build();

    EXPECT_THROW(static_cast<void>(row.Spec()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.ValueType()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.TotalCount()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.StringKeys()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.IntegerKeys()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.FloatKeys()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.Counts()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.CountData()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.CountDataAddress()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.IntegerKeyData()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.IntegerKeyDataAddress()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.FloatKeyData()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(row.FloatKeyDataAddress()), std::invalid_argument);
}

TEST(TypedRowTest, OneColumnCountedRowExposesLegacyStorage) {
    RowBuilder builder(counted_string_schema());
    builder.Set("raw", descriptor::Value::CountedStringKeys({"alpha", "beta"}, {2u, 1u}));

    const auto row = builder.Build("row-1");

    EXPECT_EQ(row.ValueType(), descriptor::ValueType::STRING);
    EXPECT_EQ(row.Size(), 2u);
    EXPECT_EQ(row.TotalCount(), 3u);
    EXPECT_EQ(row.StringKeys(), std::vector<std::string>({"alpha", "beta"}));
    EXPECT_EQ(row.Counts(), std::vector<std::uint32_t>({2u, 1u}));
    EXPECT_EQ(row.Spec().source_name, "unit-test");
    EXPECT_EQ(row.Spec().source_type, "descriptor");
    EXPECT_EQ(row.Spec().source_version, "1");
    EXPECT_EQ(row.Spec().parameters, "kind=string");
    EXPECT_EQ(row.CountData(), row.Counts().data());
}

TEST(TypedRowTest, ProjectsNamedSubsets) {
    RowBuilder builder(mixed_schema());
    builder.Set("MW", descriptor::Value::Float(46.069));
    builder.Set("Class", descriptor::Value::String("alcohol"));

    const auto row = builder.Build("ethanol");
    const auto subset = row.Subset({"Class", "MW"});

    EXPECT_EQ(subset.RowId(), "ethanol");
    ASSERT_EQ(subset.Schema().Size(), 2u);
    EXPECT_EQ(subset.Schema().Definition(0).name, "Class");
    EXPECT_EQ(subset.Schema().Definition(1).name, "MW");
    EXPECT_EQ(subset.String("Class"), "alcohol");
    EXPECT_DOUBLE_EQ(subset.Float("MW"), 46.069);
}

} // namespace vallis::chem::descriptor::test
