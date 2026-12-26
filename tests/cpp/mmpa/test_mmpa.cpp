#include <gtest/gtest.h>

#include <type_traits>
#include <utility>
#include <vector>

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

// And the shared delta statistics with their transform-level callers.
static_assert(std::is_same_v<decltype(summarize_deltas(std::vector<double>{})), DeltaStatistics>);
static_assert(std::is_same_v<decltype(compute_transform_statistics(std::vector<Transform>{}, "")),
                             std::vector<TransformStatistics>>);
static_assert(std::is_same_v<decltype(predict_transform_delta({}, "")), Prediction>);
static_assert(std::is_base_of_v<DeltaStatistics, TransformStatistics>);

// And the Kramer overlay, for both statistics rows.
static_assert(std::is_same_v<decltype(annotate_kramer_statistics(std::vector<TransformStatistics>{},
                                                                 ExperimentalUncertainty{})),
                             std::vector<TransformStatistics>>);
static_assert(
    std::is_same_v<decltype(annotate_kramer_statistics(std::vector<RuleEnvironmentStatistics>{},
                                                       ExperimentalUncertainty{})),
                   std::vector<RuleEnvironmentStatistics>>);

// And the input file readers the store and the Analyzer share.
static_assert(std::is_same_v<decltype(read_smiles_file("", std::declval<LoadReport&>())),
                             std::vector<SmilesRecord>>);
static_assert(std::is_same_v<decltype(read_property_csv("", "", {}, std::declval<LoadReport&>())),
                             PropertyTable>);

} // namespace vallis::chem::mmpa::test
