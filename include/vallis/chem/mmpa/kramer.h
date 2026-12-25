#ifndef VALLIS_MMPA_KRAMER_H
#define VALLIS_MMPA_KRAMER_H

#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "vallis/chem/mmpa/uncertainty.h"

namespace vallis::chem::mmpa {

struct TransformStatistics;
class RuleEnvironmentStatistics;

/// \brief Direction of the Kramer significance test.
enum class KramerAlternative {
    /// The mean delta differs from zero.
    TWO_SIDED,
    /// The mean delta is above zero.
    GREATER,
    /// The mean delta is below zero.
    LESS,
};

/// \brief Settings of the Kramer (2014) uncertainty overlay.
struct KramerConfig {
    /// Confidence level, in (0, 1).
    double confidence = 0.95;
    KramerAlternative alternative = KramerAlternative::TWO_SIDED;
    /// False-discovery-rate correction: none, or ``"bh"`` (Benjamini-Hochberg).
    std::optional<std::string> fdr;
    /// FDR family: ``"property"`` (one per property) or ``"global"`` (one).
    std::string fdr_scope = "property";

    /// \brief Check the settings.
    ///
    /// \throws std::invalid_argument On a confidence outside (0, 1) or an
    ///     unsupported alternative, ``fdr`` or ``fdr_scope``.
    void Validate() const;
};

/// \brief Kramer statistics of one row's property deltas.
///
/// The fields an analysis needs at least two deltas for are std::nullopt
/// below that.
struct KramerResult {
    /// The property's experimental uncertainty.
    double sigma_exp = 0.0;
    /// Standard error of a mean of deltas from noise alone,
    /// ``sqrt(2 * sigma_exp^2 / count)``.
    double experimental_se = 0.0;
    /// Smallest mean delta noise explains at the configured confidence.
    double minimum_significant_difference = 0.0;
    /// Whether the mean delta reaches minimum_significant_difference in the
    /// tested direction.
    bool significant = false;
    /// p-value of the mean delta against experimental noise alone.
    double noise_p_value = 0.0;
    /// Spread of the deltas left once experimental noise is removed.
    std::optional<double> sigma_true;
    /// Whether the noise variance exceeded the observed variance, so
    /// sigma_true was clamped to zero.
    bool variance_clamped = false;
    /// Share of the observed variance that experimental noise explains, at
    /// most one; std::nullopt for zero observed spread.
    std::optional<double> experimental_variance_fraction;
    /// Student t confidence interval of the mean delta.
    std::optional<double> mean_ci_low;
    std::optional<double> mean_ci_high;
    /// Benjamini-Hochberg adjusted noise_p_value, when ``fdr`` is ``"bh"``.
    std::optional<double> q_value;
};

/// \brief KramerResult's field names, in oemmpa's column order.
inline constexpr std::array<std::string_view, 11> KRAMER_FIELDS = {
    "sigma_exp",
    "experimental_se",
    "minimum_significant_difference",
    "significant",
    "noise_p_value",
    "sigma_true",
    "variance_clamped",
    "experimental_variance_fraction",
    "mean_ci_low",
    "mean_ci_high",
    "q_value",
};

/// \brief Set each transform row's Kramer statistics.
///
/// A row whose property ``uncertainty`` covers gets a KramerResult computed
/// from its count, avg and std; any other row's ``kramer`` is cleared. With
/// ``config.fdr`` set, q-values are adjusted within each family of covered
/// rows.
///
/// \param rows Statistics rows; taken by value and returned.
/// \param uncertainty Experimental uncertainty per property.
/// \param config Overlay settings.
/// \returns ``rows``, in the same order, with ``kramer`` set.
/// \throws std::invalid_argument When ``config`` is invalid or a covered row
///     has a count of zero.
std::vector<TransformStatistics> annotate_kramer_statistics(
    std::vector<TransformStatistics> rows, const ExperimentalUncertainty& uncertainty,
    const KramerConfig& config = {});

/// \brief Set each rule-environment row's Kramer statistics.
///
/// As the TransformStatistics overload.
std::vector<RuleEnvironmentStatistics> annotate_kramer_statistics(
    std::vector<RuleEnvironmentStatistics> rows, const ExperimentalUncertainty& uncertainty,
    const KramerConfig& config = {});

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_KRAMER_H
