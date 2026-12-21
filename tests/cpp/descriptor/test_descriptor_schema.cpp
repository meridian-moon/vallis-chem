#include "vallis/chem/descriptor/schema.h"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {

TEST(SchemaTest, BuildsStableSchemaWithNameAndGroupLookup) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW",
                                       ValueKind::FLOAT,
                                       "mordred:constitutional",
                                       "Mordred",
                                       "Weight",
                                       "1.2.0",
                                       "",
                                       "Da",
                                       "molecular weight",
                                       {}});
    builder.Add(descriptor::Definition{"nAtom",
                                       ValueKind::INT,
                                       "mordred:atom_count",
                                       "Mordred",
                                       "AtomCount",
                                       "1.2.0",
                                       "type=Atom",
                                       "",
                                       "number of atoms",
                                       {}});

    const auto schema = builder.Build();

    EXPECT_EQ(schema->Size(), 2u);
    EXPECT_EQ(schema->IndexOf("MW"), 0u);
    EXPECT_EQ(schema->IndexOf("nAtom"), 1u);
    EXPECT_EQ(schema->Definition(0).name, "MW");
    EXPECT_EQ(schema->IndicesForGroup("mordred:constitutional"), std::vector<std::size_t>({0u}));
    EXPECT_EQ(schema->SchemaId(), "6b27dc54a9dde179");
}

TEST(SchemaTest, RejectsDuplicateNames) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT});
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT});

    EXPECT_THROW(static_cast<void>(builder.Build()), std::invalid_argument);
}

TEST(SchemaTest, RejectsInvalidValueKinds) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"bad", static_cast<ValueKind>(999)});

    EXPECT_THROW(static_cast<void>(builder.Build()), std::invalid_argument);
}

TEST(SchemaTest, RejectsInvalidShapes) {
    descriptor::Definition empty_shape{"bad", ValueKind::FLOAT_MATRIX};
    empty_shape.shape = descriptor::Shape{};

    SchemaBuilder empty_builder;
    empty_builder.Add(empty_shape);
    EXPECT_THROW(static_cast<void>(empty_builder.Build()), std::invalid_argument);

    descriptor::Definition zero_dimension{"bad", ValueKind::FLOAT_MATRIX};
    zero_dimension.shape = descriptor::Shape{{2u, 0u}};

    SchemaBuilder zero_builder;
    zero_builder.Add(zero_dimension);
    EXPECT_THROW(static_cast<void>(zero_builder.Build()), std::invalid_argument);
}

TEST(SchemaTest, ProjectsNamedSubsets) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "mordred:constitutional"});
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:atom_count"});
    builder.Add(descriptor::Definition{"TopoPSA", ValueKind::FLOAT, "mordred:surface"});

    const auto schema = builder.Build();
    const auto projected = schema->Project({"TopoPSA", "MW"});

    EXPECT_EQ(projected->Size(), 2u);
    EXPECT_EQ(projected->Definition(0).name, "TopoPSA");
    EXPECT_EQ(projected->Definition(1).name, "MW");
    EXPECT_NE(projected->SchemaId(), schema->SchemaId());
}

} // namespace vallis::chem::descriptor::test
