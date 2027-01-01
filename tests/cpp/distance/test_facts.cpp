#include <gtest/gtest.h>

#include <cstddef>
#include <memory>
#include <string>

#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/facts.h"

namespace distance = vallis::chem::distance;
using namespace distance;

namespace {

/// Minimal comparison that does not override Facts(), exercising the base default.
class SilentComparison : public Comparison {
public:
    double Compare(std::size_t, std::size_t) override { return 0.0; }
    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<SilentComparison>();
    }
    std::size_t Size() const override { return 0; }
    std::string ComparisonName() const override { return "silent"; }
};

/// Comparison that stamps concrete facts, exercising the override path.
class StampedComparison : public SilentComparison {
public:
    distance::Facts Facts() const override {
        distance::Facts facts;
        facts.is_distance = Capability::NO;
        facts.zero_self = Capability::YES;
        facts.triangle = Capability::NO;
        facts.data_integrity = DataIntegrity::SUBSET_SCORED;
        return facts;
    }
};

} // namespace

TEST(FactsTest, DefaultsAreUnknownAndComplete) {
    Facts facts;
    EXPECT_EQ(facts.is_distance, Capability::UNKNOWN);
    EXPECT_EQ(facts.zero_self, Capability::UNKNOWN);
    EXPECT_EQ(facts.triangle, Capability::UNKNOWN);
    EXPECT_EQ(facts.data_integrity, DataIntegrity::COMPLETE);
}

TEST(FactsTest, BaseComparisonReportsUnknown) {
    SilentComparison comparison;
    const Facts facts = comparison.Facts();
    EXPECT_EQ(facts.is_distance, Capability::UNKNOWN);
    EXPECT_EQ(facts.zero_self, Capability::UNKNOWN);
    EXPECT_EQ(facts.triangle, Capability::UNKNOWN);
    EXPECT_EQ(facts.data_integrity, DataIntegrity::COMPLETE);
}

TEST(FactsTest, OverrideIsVisibleThroughBasePointer) {
    StampedComparison stamped;
    const Comparison* base = &stamped;
    const Facts facts = base->Facts();
    EXPECT_EQ(facts.is_distance, Capability::NO);
    EXPECT_EQ(facts.zero_self, Capability::YES);
    EXPECT_EQ(facts.triangle, Capability::NO);
    EXPECT_EQ(facts.data_integrity, DataIntegrity::SUBSET_SCORED);
}
