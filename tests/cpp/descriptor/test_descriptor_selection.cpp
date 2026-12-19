#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/selection.h"

#include <gtest/gtest.h>

#include <cstddef>
#include <vector>

namespace vallis::chem::descriptor::test {

TEST(SelectionTest, SelectsByNamesGroupAndIndices) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "mordred:constitutional"});
    builder.Add(descriptor::Definition{"TopoPSA", ValueKind::FLOAT, "mordred:surface"});
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:constitutional"});
    const auto schema = builder.Build();

    const auto by_names = Selection::Names({"TopoPSA", "MW"}).Resolve(*schema);
    EXPECT_EQ(by_names, std::vector<std::size_t>({1u, 0u}));

    const auto by_group = Selection::Group("mordred:constitutional").Resolve(*schema);
    EXPECT_EQ(by_group, std::vector<std::size_t>({0u, 2u}));

    const auto by_indices = Selection::Indices({2u, 0u}).Resolve(*schema);
    EXPECT_EQ(by_indices, std::vector<std::size_t>({2u, 0u}));
}

TEST(SelectionTest, RowSubsetUsesProjectionOrder) {
    SchemaBuilder schema_builder;
    schema_builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "mordred:constitutional"});
    schema_builder.Add(descriptor::Definition{"TopoPSA", ValueKind::FLOAT, "mordred:surface"});
    schema_builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:constitutional"});
    const auto schema = schema_builder.Build();

    RowBuilder row_builder(schema);
    row_builder.Set("MW", descriptor::Value::Float(46.0));
    row_builder.Set("TopoPSA", descriptor::Value::Float(20.2));
    row_builder.Set("nAtom", descriptor::Value::Int(9));

    const auto subset = row_builder.Build("ethanol").Subset(Selection::Names({"nAtom", "MW"}));

    EXPECT_EQ(subset.RowId(), "ethanol");
    EXPECT_EQ(subset.Schema().Size(), 2u);
    EXPECT_EQ(subset.Schema().Definition(0).name, "nAtom");
    EXPECT_EQ(subset.Int("nAtom"), 9);
    EXPECT_DOUBLE_EQ(subset.Float("MW"), 46.0);
}

TEST(SelectionTest, RejectsOutOfRangeExplicitIndex) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT});
    const auto schema = builder.Build();

    EXPECT_THROW(static_cast<void>(Selection::Indices({1u}).Resolve(*schema)), std::out_of_range);
}

} // namespace vallis::chem::descriptor::test
