/**
 * @file metric_table.h
 * @brief Resolution of user-facing metric names to similarity metrics.
 *
 * Private to the comparison implementations: this header is not installed and
 * is not exposed through SWIG.
 */

#ifndef VALLIS_DISTANCE_SRC_METRIC_TABLE_H
#define VALLIS_DISTANCE_SRC_METRIC_TABLE_H

#include <string>
#include <vector>

#include "vallis/chem/similarity/metric.h"

namespace vallis::chem::distance {

/**
 * @brief Which comparison surface a metric name is being resolved for.
 *
 * Bit-set metrics are meaningless over real-valued descriptor columns, and
 * fitted metrics such as Mahalanobis are meaningless over fingerprint bits, so
 * the two surfaces expose disjoint-but-overlapping name sets.
 */
enum class MetricSurface { Fingerprint, Descriptor };

/**
 * @brief Parameters consumed by the parameterized metrics.
 *
 * Unused fields are ignored, so a caller only populates what its chosen metric
 * needs.
 */
struct MetricParams {
    double p = 2.0;                         ///< Minkowski exponent.
    double tversky_alpha = 0.5;             ///< Tversky weight on the reference side.
    double tversky_beta = 0.5;              ///< Tversky weight on the fit side.
    std::vector<double> variances;          ///< Standardized Euclidean per-column variances.
    std::vector<double> inverse_covariance; ///< Row-major Mahalanobis inverse covariance.
};

/**
 * @brief Resolve a user-facing metric name to a concrete similarity metric.
 *
 * The resolved metric is what the capability gate reads its facts from; the
 * user-facing string is never consulted again after this call.
 *
 * :param name: User-facing metric name; ASCII case is folded.
 * :param similarity: When true, resolve the metric's similarity form.
 * :param params: Parameters for the parameterized metrics.
 * :param surface: The comparison surface requesting the metric.
 * :returns: The resolved similarity metric.
 * :raises ComparisonError: When the name is unknown, is not available on the
 *     requested surface, has no similarity form, or carries invalid parameters.
 */
similarity::Metric resolve_metric(const std::string& name, bool similarity,
                                  const MetricParams& params, MetricSurface surface);

/**
 * @brief Apply every ``resolve_metric`` check without building the metric.
 *
 * A caller that only wants the verdict need not hold the variances or inverse
 * covariance a fitted metric is constructed from, and asking ``resolve_metric``
 * would not tell it so: the similarity module builds a StandardizedEuclidean or Mahalanobis
 * from an empty vector without complaint, yielding a metric that is not the
 * one the comparison goes on to score with. This runs the same table lookup
 * and the same parameter checks, raises the same messages, and returns
 * nothing.
 *
 * :param name: User-facing metric name; ASCII case is folded.
 * :param similarity: When true, require the metric to have a similarity form.
 * :param params: Parameters for the parameterized metrics.
 * :param surface: The comparison surface requesting the metric.
 * :raises ComparisonError: When the name is unknown, is not available on the
 *     requested surface, has no similarity form, or carries invalid parameters.
 */
void check_metric_request(const std::string& name, bool similarity, const MetricParams& params,
                          MetricSurface surface);

/**
 * @brief List the metric names available on a surface, for error messages.
 *
 * :param surface: The comparison surface.
 * :returns: A comma-separated list in table order.
 */
std::string supported_metric_names(MetricSurface surface);

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_SRC_METRIC_TABLE_H
