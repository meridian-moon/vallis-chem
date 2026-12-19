#include "vallis/chem/descriptor/value.h"

#include <gtest/gtest.h>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {

TEST(ValueTest, StoresScalarKinds) {
    EXPECT_TRUE(descriptor::Value::Bool(true).AsBool());
    EXPECT_EQ(descriptor::Value::Int(42).AsInt(), 42);
    EXPECT_DOUBLE_EQ(descriptor::Value::Float(3.5).AsFloat(), 3.5);
    EXPECT_EQ(descriptor::Value::String("acid").AsString(), "acid");
}

TEST(ValueTest, StoresVectorAndMatrixKinds) {
    const auto vector = descriptor::Value::FloatVector({1.0, 2.0, 3.0});
    EXPECT_EQ(vector.AsFloatVector(), std::vector<double>({1.0, 2.0, 3.0}));

    const auto matrix = descriptor::Value::FloatMatrix({2, 2}, {1.0, 2.0, 3.0, 4.0});
    EXPECT_EQ(matrix.Shape(), std::vector<std::uint64_t>({2u, 2u}));
    EXPECT_EQ(matrix.AsFloatVector(), std::vector<double>({1.0, 2.0, 3.0, 4.0}));
}

TEST(ValueTest, StoresCountedKeyKinds) {
    const auto strings = descriptor::Value::CountedStringKeys({"alpha", "beta"}, {2u, 1u});
    EXPECT_EQ(strings.Kind(), ValueKind::COUNTED_STRING_KEYS);
    EXPECT_EQ(strings.CountedStringKeys().keys, std::vector<std::string>({"alpha", "beta"}));
    EXPECT_EQ(strings.CountedStringKeys().counts, std::vector<std::uint32_t>({2u, 1u}));

    const auto integers = descriptor::Value::CountedIntegerKeys({7, 11}, {1u, 3u});
    EXPECT_EQ(integers.Kind(), ValueKind::COUNTED_INTEGER_KEYS);
    EXPECT_EQ(integers.CountedIntegerKeys().keys, std::vector<std::int64_t>({7, 11}));
    EXPECT_EQ(integers.CountedIntegerKeys().counts, std::vector<std::uint32_t>({1u, 3u}));
}

TEST(ValueTest, RejectsInvalidCountedKeyStorage) {
    EXPECT_THROW(descriptor::Value::CountedStringKeys({"alpha"}, {1u, 2u}), std::invalid_argument);
    EXPECT_THROW(descriptor::Value::CountedIntegerKeys({1, 2}, {1u}), std::invalid_argument);
    EXPECT_THROW(descriptor::Value::CountedStringKeys({"alpha"}, {0u}), std::invalid_argument);
    EXPECT_THROW(descriptor::Value::CountedIntegerKeys({1}, {0u}), std::invalid_argument);
    EXPECT_THROW(descriptor::Value::CountedStringKeys({"beta", "alpha"}, {1u, 1u}),
                 std::invalid_argument);
    EXPECT_THROW(descriptor::Value::CountedIntegerKeys({7, 7}, {1u, 1u}), std::invalid_argument);
}

TEST(ValueTest, RejectsWrongAccessorsAndInvalidMatrixShapes) {
    EXPECT_THROW(static_cast<void>(descriptor::Value::Float(3.5).AsInt()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(
                     descriptor::Value::CountedStringKeys({"alpha"}, {1u}).CountedIntegerKeys()),
                 std::invalid_argument);
    EXPECT_THROW(
        static_cast<void>(descriptor::Value::CountedIntegerKeys({1}, {1u}).CountedStringKeys()),
        std::invalid_argument);
    EXPECT_THROW(descriptor::Value::FloatMatrix({2, 2}, {1.0, 2.0, 3.0}), std::invalid_argument);
    EXPECT_THROW(descriptor::Value::IntMatrix({2, 0}, {1, 2}), std::invalid_argument);
}

} // namespace vallis::chem::descriptor::test
