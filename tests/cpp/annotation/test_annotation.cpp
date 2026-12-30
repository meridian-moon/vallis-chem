#include <gtest/gtest.h>

#include "vallis/chem/annotation/annotation.h"

#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::annotation {

TEST(Annotation, PropertiesAndTagsAreSortedByName) {
    Annotation a("note");
    a.SetProperty("pKa", Value::FromReal(8.3));
    a.SetProperty("count", Value::FromInt(2));
    EXPECT_EQ(a.PropertyNames(), (std::vector<std::string>{"count", "pKa"}));
    a.AddTag("b");
    a.AddTag("a");
    a.AddTag("a");
    EXPECT_EQ(a.GetTags(), (std::vector<std::string>{"a", "b"}));
    a.RemoveTag("a");
    EXPECT_FALSE(a.HasTag("a"));
    EXPECT_TRUE(a.HasTag("b"));
}

TEST(Annotation, MissingPropertyThrowsOutOfRange) {
    try {
        Annotation("note").GetProperty("x");
        FAIL() << "expected std::out_of_range";
    } catch (const std::out_of_range& e) {
        EXPECT_STREQ(e.what(), "no property 'x'");
    }
}

TEST(Annotation, PropertyRoundTripAndRemoval) {
    Annotation a("note");
    a.SetProperty("n", Value::FromInt(1));
    EXPECT_TRUE(a.HasProperty("n"));
    EXPECT_EQ(a.GetProperty("n").AsInt(), 1);
    a.RemoveProperty("n");
    EXPECT_FALSE(a.HasProperty("n"));
}

TEST(Annotation, AddTargetChecksTheTarget) {
    EXPECT_THROW(Annotation("note").AddTarget(Target::ReferenceRange("", 1, 2, ROLE_SUBJECT)),
                 std::invalid_argument);
}

TEST(Annotation, TargetsWithRoleFilters) {
    Annotation a("note");
    a.AddTarget(Target::ReferenceRange("P1", 1, 2, ROLE_SUBJECT));
    a.AddTarget(Target::ReferenceRange("P1", 3, 4, ROLE_ANCHOR));
    a.AddTarget(Target::ReferenceRange("P1", 5, 6, ROLE_ANCHOR));
    const std::vector<Target> anchors = a.TargetsWithRole(ROLE_ANCHOR);
    ASSERT_EQ(anchors.size(), 2u);
    EXPECT_EQ(anchors[0].begin, 3);
    EXPECT_EQ(anchors[1].begin, 5);
}

TEST(Annotation, RemoveTargetChecksTheIndex) {
    Annotation a("note");
    a.AddTarget(Target::ReferenceRange("P1", 1, 2, ROLE_SUBJECT));
    EXPECT_THROW(a.RemoveTarget(1), std::out_of_range);
    a.RemoveTarget(0);
    EXPECT_TRUE(a.GetTargets().empty());
    a.AddTarget(Target::ReferenceRange("P1", 1, 2, ROLE_SUBJECT));
    a.ClearTargets();
    EXPECT_TRUE(a.GetTargets().empty());
}

TEST(Annotation, CopiesAreIndependent) {
    Annotation a("note");
    Annotation b = a;
    b.SetLabel("x");
    EXPECT_EQ(a.GetLabel(), "");
    EXPECT_FALSE(a == b);
    a.SetLabel("x");
    EXPECT_TRUE(a == b);
}

TEST(Annotation, EqualityComparesEveryField) {
    Annotation base("note");
    base.SetId("a1");
    base.SetType("t");
    base.SetLabel("l");
    base.AddTag("x");
    Provenance provenance;
    provenance.source = "s";
    base.SetProvenance(provenance);
    base.SetProperty("k", Value::FromInt(1));
    ResidueKey key;
    key.chain = "A";
    key.number = 1;
    base.AddTarget(Target::Residue(key));
    ASSERT_TRUE(base == Annotation(base));

    Annotation changed = base;
    changed.SetId("a2");
    EXPECT_NE(base, changed);
    EXPECT_NE(base, [&] {
        Annotation a("region");
        a.SetId("a1");
        a.SetType("t");
        a.SetLabel("l");
        a.AddTag("x");
        a.SetProvenance(provenance);
        a.SetProperty("k", Value::FromInt(1));
        a.AddTarget(Target::Residue(key));
        return a;
    }());
    changed = base;
    changed.SetType("u");
    EXPECT_NE(base, changed);
    changed = base;
    changed.SetLabel("m");
    EXPECT_NE(base, changed);
    changed = base;
    changed.AddTag("y");
    EXPECT_NE(base, changed);
    changed = base;
    provenance.source = "other";
    changed.SetProvenance(provenance);
    EXPECT_NE(base, changed);
    changed = base;
    changed.SetProperty("k", Value::FromInt(2));
    EXPECT_NE(base, changed);
    changed = base;
    changed.ClearTargets();
    EXPECT_NE(base, changed);
}

TEST(Annotation, ValidateChecksTargets) {
    Annotation a("note");
    a.AddTarget(Target::ReferenceRange("P1", 1, 2, ROLE_SUBJECT));
    EXPECT_NO_THROW(a.Validate());
}

} // namespace vallis::chem::annotation
