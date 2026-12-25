#include <gtest/gtest.h>

#include "vallis/chem/mmpa.h"

namespace vallis::chem::mmpa::test {

TEST(VersionTest, MacrosDefined) {
    EXPECT_GE(VALLIS_CHEM_VERSION_MAJOR, 0);
    EXPECT_GE(VALLIS_CHEM_VERSION_MINOR, 0);
    EXPECT_GE(VALLIS_CHEM_VERSION_PATCH, 0);
}

} // namespace vallis::chem::mmpa::test
