#ifndef VALLIS_MMPA_STATISTICS_H
#define VALLIS_MMPA_STATISTICS_H

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "vallis/chem/mmpa/transform.h"

namespace vallis::chem::mmpa {

/// \brief Regularized incomplete beta function I_x(a, b).
///
/// Continued-fraction evaluation. Used to obtain Student's t tail probability
/// without a SciPy dependency.
///
/// \param a First shape parameter, positive.
/// \param b Second shape parameter, positive.
/// \param x Upper limit, in [0, 1].
/// \returns I_x(a, b).
double regularized_incomplete_beta(double a, double b, double x);

/// \brief Two-sided p-value for a Student's t statistic.
///
/// Equivalent to ``scipy.stats.t.sf(abs(t), df) * 2`` via the identity
/// ``2 * sf(|t|, df) == I_{df/(df+t^2)}(df/2, 1/2)``.
///
/// \param t_statistic The t statistic; the sign is immaterial.
/// \param degrees_of_freedom Degrees of freedom.
/// \returns The two-sided p-value in [0, 1], or NaN when
///     ``degrees_of_freedom`` is not positive.
double two_sided_t_p_value(double t_statistic, double degrees_of_freedom);

/// \brief Statistic a predicted property delta is read from.
///
/// oemmpa's ``"mean"`` is an alias of ``"avg"``; Python accepts it and
/// converts it to AVG.
enum class Aggregation {
    AVG,
    MEDIAN,
};

/// \brief Property-delta statistics of one transform.
///
/// The statistics fields are summarize_deltas' over the transform's pairs that
/// carry the property, under the same names as DeltaStatistics.
struct TransformStatistics {
    /// Transform SMIRKS, ``from>>to``.
    std::string transform;
    /// Property the deltas are of.
    std::string property_name;
    std::uint32_t count = 0;
    double avg = 0.0;
    std::optional<double> std;
    std::optional<double> kurtosis;
    std::optional<double> skewness;
    double min = 0.0;
    double q1 = 0.0;
    double median = 0.0;
    double q3 = 0.0;
    double max = 0.0;
    std::optional<double> paired_t;
    std::optional<double> p_value;

    /// \brief The predicted delta under an aggregation.
    ///
    /// \param aggregation Statistic to read.
    /// \returns ``avg`` or ``median``.
    double PredictedDelta(Aggregation aggregation = Aggregation::AVG) const;
};

/// \brief A property delta predicted from a transform's statistics.
struct Prediction {
    std::string transform;
    std::string property_name;
    Aggregation aggregation = Aggregation::AVG;
    double predicted_delta = 0.0;
    std::uint32_t count = 0;
    std::optional<double> std;
    std::optional<double> p_value;
};

/// \brief Property-delta statistics for each transform.
///
/// A pair whose source or target lacks the property contributes no delta.
///
/// \param transforms Transforms with their pairs, in any order.
/// \param property_name Property to aggregate.
/// \param min_count Fewest deltas a transform needs to get a row.
/// \returns One row per transform with at least ``min_count`` deltas, sorted
///     by transform SMIRKS.
/// \throws std::invalid_argument When ``min_count`` is zero.
std::vector<TransformStatistics> compute_transform_statistics(
    const std::vector<Transform>& transforms, const std::string& property_name,
    unsigned int min_count = 1);

/// \brief Predict a property delta for a transform from its statistics.
///
/// \param statistics Rows from compute_transform_statistics.
/// \param transform_smirks Transform to predict, ``from>>to``.
/// \param aggregation Statistic the prediction reads.
/// \returns The prediction, with the row's count, std and p-value.
/// \throws std::out_of_range When no row has ``transform_smirks``; the
///     message is the SMIRKS.
Prediction predict_transform_delta(const std::vector<TransformStatistics>& statistics,
                                   const std::string& transform_smirks,
                                   Aggregation aggregation = Aggregation::AVG);

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_STATISTICS_H
