#ifndef VALLIS_MMPA_STATISTICS_H
#define VALLIS_MMPA_STATISTICS_H

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "vallis/chem/io/arrow_stream.h"
#include "vallis/chem/mmpa/delta_statistics.h"
#include "vallis/chem/mmpa/kramer.h"
#include "vallis/chem/mmpa/transform.h"
#include "vallis/chem/mmpa/uncertainty.h"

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

/// \brief Student's t cumulative distribution function.
///
/// Equivalent to ``scipy.stats.t.cdf(t, df)``, from regularized_incomplete_beta.
/// Its 1e-10 relative agreement with SciPy holds for degrees of freedom up to
/// about 1e5; beyond that the incomplete beta's 200-iteration continued
/// fraction loses accuracy (see student_t_quantile).
///
/// \param t Point to evaluate at.
/// \param degrees_of_freedom Degrees of freedom, positive; infinity gives
///     normal_cdf.
/// \returns P(T <= t).
/// \throws std::invalid_argument When ``degrees_of_freedom`` is not positive.
double student_t_cdf(double t, double degrees_of_freedom);

/// \brief Student's t quantile function.
///
/// Equivalent to ``scipy.stats.t.ppf(p, df)``: student_t_cdf inverted by
/// safeguarded Newton-bisection to a relative error of 1e-13. The 1e-10
/// relative agreement with SciPy holds for degrees of freedom up to about
/// 1e5 (at p 0.975: 3.1e-12 at 1e5, 2.1e-10 at 1e6, 5.5e-10 at 1e7), the
/// limit of student_t_cdf's continued fraction. It holds out to the largest
/// finite quantiles, about 1e308; SciPy itself is wrong in parts of that far
/// tail, so tests check it there against mpmath.
///
/// \param p Probability, in (0, 1).
/// \param degrees_of_freedom Degrees of freedom, positive; infinity gives
///     normal_quantile.
/// \returns The t with student_t_cdf(t) == p, or -inf or +inf when that t
///     is beyond the largest double (with one degree of freedom, for p below
///     about 1.8e-309; with fewer, sooner).
/// \throws std::invalid_argument When ``p`` is outside (0, 1) or NaN, or
///     ``degrees_of_freedom`` is not positive.
double student_t_quantile(double p, double degrees_of_freedom);

/// \brief Standard normal cumulative distribution function.
///
/// Equivalent to ``scipy.stats.norm.cdf(z)``, from std::erfc.
///
/// \param z Point to evaluate at.
/// \returns P(Z <= z).
double normal_cdf(double z);

/// \brief Standard normal quantile function.
///
/// Equivalent to ``scipy.stats.norm.ppf(p)``: normal_cdf inverted by
/// safeguarded Newton-bisection to a relative error of 1e-13.
///
/// \param p Probability, in (0, 1).
/// \returns The z with normal_cdf(z) == p.
/// \throws std::invalid_argument When ``p`` is outside (0, 1) or NaN.
double normal_quantile(double p);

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
/// carry the property, inherited from DeltaStatistics so the two cannot drift.
struct TransformStatistics : DeltaStatistics {
    /// Transform SMIRKS, ``from>>to``.
    std::string transform;
    /// Property the deltas are of.
    std::string property_name;
    /// Kramer uncertainty statistics; set only by an overlay with an
    /// ExperimentalUncertainty that covers ``property_name``.
    std::optional<KramerResult> kramer;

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
    /// The row's Kramer statistics, when it has them.
    std::optional<KramerResult> kramer;
};

/// \brief Export statistics rows as an Arrow C stream of one record batch.
///
/// The columns are the keys of the rows' ``to_dicts()``: ``transform`` and
/// ``property`` (large_string), ``count`` (int64), then the other statistics
/// (double, null where a row has none) and, when any row has Kramer
/// statistics, the KRAMER_FIELDS columns (double, or bool for ``significant``
/// and ``variance_clamped``; null in a row without them).
///
/// \param rows Rows to export.
/// \returns The stream, which owns copies of the values.
io::ArrowStream to_arrow(const std::vector<TransformStatistics>& rows);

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

namespace detail {

/// \brief compute_transform_statistics over transforms named by pointer.
///
/// The one implementation behind the public overload; TransformQuery calls
/// it for the transforms it selected, so a selection is never copied into a
/// vector of Transform first.
///
/// \param transforms Transforms to summarize, none null, in any order.
/// \param property_name Property to aggregate.
/// \param min_count Fewest deltas a transform needs to get a row.
/// \returns As the public overload.
/// \throws std::invalid_argument When ``min_count`` is zero.
std::vector<TransformStatistics> compute_transform_statistics(
    const std::vector<const Transform*>& transforms, const std::string& property_name,
    unsigned int min_count);

} // namespace detail

/// \brief Property-delta statistics for each transform, with Kramer
/// uncertainty statistics.
///
/// The rows of the overload without an uncertainty, passed through
/// annotate_kramer_statistics.
///
/// \param transforms Transforms with their pairs, in any order.
/// \param property_name Property to aggregate.
/// \param min_count Fewest deltas a transform needs to get a row.
/// \param uncertainty Experimental uncertainty; must cover ``property_name``.
/// \param config Overlay settings.
/// \returns One row per transform with at least ``min_count`` deltas, sorted
///     by transform SMIRKS, each with ``kramer`` set.
/// \throws std::invalid_argument When ``min_count`` is zero, ``config`` is
///     invalid, or ``uncertainty`` does not cover ``property_name``.
std::vector<TransformStatistics> compute_transform_statistics(
    const std::vector<Transform>& transforms, const std::string& property_name,
    unsigned int min_count, const ExperimentalUncertainty& uncertainty,
    const KramerConfig& config = {});

/// \brief Predict a property delta for a transform from its statistics.
///
/// \param statistics Rows from compute_transform_statistics.
/// \param transform_smirks Transform to predict, ``from>>to``.
/// \param aggregation Statistic the prediction reads.
/// \returns The prediction, with the row's count, std, p-value and Kramer
///     statistics.
/// \throws std::out_of_range When no row has ``transform_smirks``; the
///     message is the SMIRKS.
Prediction predict_transform_delta(const std::vector<TransformStatistics>& statistics,
                                   const std::string& transform_smirks,
                                   Aggregation aggregation = Aggregation::AVG);

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_STATISTICS_H
