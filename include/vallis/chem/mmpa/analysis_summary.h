#ifndef VALLIS_MMPA_ANALYSIS_SUMMARY_H
#define VALLIS_MMPA_ANALYSIS_SUMMARY_H

#include <cstddef>
#include <string>
#include <vector>

namespace vallis::chem::mmpa {

/// \brief Counts of an analysis, from Analyzer::GetSummary.
///
/// One field per key of oemmpa's ``AnalysisResult.summary()`` dict, with the
/// same names, so Python's ``to_dict()`` returns the dict oemmpa did.
struct AnalysisSummary {
    /// Analysis method name.
    std::string method;
    /// Molecules added.
    std::size_t molecules = 0;
    /// Matched pairs under the default query options.
    std::size_t pairs = 0;
    /// Transforms those pairs group into.
    std::size_t transforms = 0;
    /// Distinct series in the baseline view.
    std::size_t series = 0;
    /// Properties that have values, sorted. oemmpa listed the property
    /// columns the analysis was asked for, in the caller's order.
    std::vector<std::string> properties;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_ANALYSIS_SUMMARY_H
