#include <gtest/gtest.h>

#include "vallis/chem/detail/sequence/residue_codes.h"

using namespace vallis::chem::detail::sequence;

TEST(ResidueCodes, StandardModresAndTableParents) {
    EXPECT_EQ(one_letter_code("CYS", {}), 'C');
    EXPECT_EQ(one_letter_code("MSE", {}), 'M');
    EXPECT_EQ(one_letter_code("XYZ", {{"XYZ", "TRP"}}), 'W');
    EXPECT_EQ(one_letter_code("UNK", {}), 'X');
}

TEST(ResidueCodes, ModresOverridesTableAndUnknownParentIsX) {
    EXPECT_EQ(one_letter_code("MSE", {{"MSE", "LEU"}}), 'L');
    EXPECT_EQ(one_letter_code("XYZ", {{"XYZ", "HOH"}}), 'X');
    EXPECT_EQ(one_letter_code("HOH", {}), 'X');
}
