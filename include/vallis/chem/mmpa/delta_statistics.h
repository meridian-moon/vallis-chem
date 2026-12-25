#ifndef VALLIS_MMPA_DELTA_STATISTICS_H
#define VALLIS_MMPA_DELTA_STATISTICS_H

#include <cstdint>
#include <optional>
#include <vector>

namespace vallis::chem::mmpa {

/// \brief mmpdb's summary of a list of property deltas.
///
/// The one implementation of these statistics: the DuckDB store's
/// rule-environment statistics and compute_transform_statistics both come
/// from summarize_deltas. A field mmpdb leaves undefined for the input is
/// std::nullopt.
struct DeltaStatistics {
    /// Number of deltas.
    std::uint32_t count = 0;
    /// Arithmetic mean.
    double avg = 0.0;
    /// Sample standard deviation; undefined for one delta.
    std::optional<double> std;
    /// Excess kurtosis; undefined below three deltas or for zero spread.
    std::optional<double> kurtosis;
    /// Sample skewness; undefined below three deltas.
    std::optional<double> skewness;
    double min = 0.0;
    /// First quartile, by mmpdb's interpolation.
    double q1 = 0.0;
    double median = 0.0;
    /// Third quartile, by mmpdb's interpolation.
    double q3 = 0.0;
    double max = 0.0;
    /// Paired t statistic, capped at 1e8; undefined for one delta.
    std::optional<double> paired_t;
    /// Two-sided p-value of paired_t; undefined for one delta or zero spread.
    std::optional<double> p_value;
};

/// \brief Summarize a list of property deltas.
///
/// \param values Deltas in any order; taken by value because they are sorted.
/// \returns The statistics mmpdb reports for the deltas.
/// \throws std::invalid_argument When ``values`` is empty.
DeltaStatistics summarize_deltas(std::vector<double> values);

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_DELTA_STATISTICS_H
