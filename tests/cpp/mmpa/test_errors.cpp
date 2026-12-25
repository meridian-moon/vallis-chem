#include <gtest/gtest.h>

#include "vallis/chem/mmpa/error.h"

namespace vallis::chem::mmpa::test {

TEST(ErrorTest, DomainErrorsCarryMessages) {
    InvalidMoleculeError error("invalid molecule: row 3");
    EXPECT_STREQ(error.what(), "invalid molecule: row 3");
}

TEST(ErrorTest, SpecificErrorsDeriveFromMMPAError) {
    try {
        throw DuplicateIdError("duplicate external id: cmpd-1");
    } catch (const MMPAError& error) {
        EXPECT_STREQ(error.what(), "duplicate external id: cmpd-1");
        return;
    }
    FAIL() << "DuplicateIdError did not derive from MMPAError";
}

} // namespace vallis::chem::mmpa::test
