#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

using namespace Vallis::MolAnnotation;

TEST(KindRegistry, BuiltInKindsAreRegistered) {
    EXPECT_EQ(KindRegistry::Instance().Kinds(),
              (std::vector<std::string>{"connection", "interaction", "missing", "region", "segment",
                                        "site", "variant"}));
}

TEST(KindRegistry, RegisteringAKindTwiceThrows) {
    EXPECT_THROW(KindRegistry::Instance().Register("region", [](const Annotation&) {}),
                 std::logic_error);
}

TEST(KindRegistry, UnregisteredKindValidatesWithoutRules) {
    EXPECT_NO_THROW(KindRegistry::Instance().Validate(Annotation("note")));
}

TEST(KindRegistry, ValidateRunsTheKindsRules) {
    Annotation region(KIND_REGION);
    EXPECT_THROW(KindRegistry::Instance().Validate(region), std::invalid_argument);
    region.AddTarget(Target::ReferenceRange("UniProtKB:P1", 1, 10));
    EXPECT_NO_THROW(KindRegistry::Instance().Validate(region));
}
