#include <gtest/gtest.h>

#include <type_traits>

#include "vallis/chem/mmpa.h"

namespace vallis::chem::mmpa::test {

TEST(VersionTest, MacrosDefined) {
    EXPECT_GE(VALLIS_CHEM_VERSION_MAJOR, 0);
    EXPECT_GE(VALLIS_CHEM_VERSION_MINOR, 0);
    EXPECT_GE(VALLIS_CHEM_VERSION_PATCH, 0);
}

// The umbrella header alone must declare every analysis method.
static_assert(std::is_base_of_v<AnalysisMethod, DMCSSMethod>);
static_assert(std::is_base_of_v<AnalysisMethod, FragmentationMethod>);
static_assert(std::is_base_of_v<AnalysisMethod, OEMedChemMethod>);
static_assert(std::is_base_of_v<AnalysisMethod, WizePairZMethod>);

} // namespace vallis::chem::mmpa::test
