#include "vallis/chem/mmpa/kramer.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "vallis/chem/mmpa/rule_environment_statistics.h"
#include "vallis/chem/mmpa/statistics.h"

namespace vallis::chem::mmpa {
namespace {

// What the overlay reads from a statistics row.
struct RowMoments {
    const std::string& property_name;
    std::uint32_t count;
    double avg;
    std::optional<double> std;
};

RowMoments moments_of(const TransformStatistics& row) {
    return {row.property_name, row.count, row.avg, row.std};
}

RowMoments moments_of(const RuleEnvironmentStatistics& row) {
    return {row.GetPropertyName(), row.GetCount(), row.GetAvg(),
            row.HasStd() ? std::optional<double>(row.GetStd()) : std::nullopt};
}

// The noise distribution of one property: Student's t on the pooled degrees
// of freedom when sigma_exp was estimated, else the standard normal.
class NoiseDistribution {
public:
    explicit NoiseDistribution(std::optional<unsigned int> degrees_of_freedom)
        : degrees_of_freedom_(degrees_of_freedom) {}

    double Quantile(double p) const {
        return degrees_of_freedom_ ? student_t_quantile(p, *degrees_of_freedom_)
                                   : normal_quantile(p);
    }

    double Cdf(double x) const {
        return degrees_of_freedom_ ? student_t_cdf(x, *degrees_of_freedom_) : normal_cdf(x);
    }

    // Both distributions are symmetric, and the lower tail of -x is where
    // the CDF is relatively accurate.
    double UpperTail(double x) const { return Cdf(-x); }

private:
    std::optional<unsigned int> degrees_of_freedom_;
};

// Per-property inputs every covered row of the property shares. The quantile
// is the expensive part of a row, so it is computed once per property rather
// than once per row.
struct PropertyNoise {
    double sigma = 0.0;
    NoiseDistribution distribution{std::nullopt};
    double critical_value = 0.0;
};

struct Significance {
    bool significant = false;
    double noise_p_value = 0.0;
};

// oemmpa's _significance. A zero experimental_se (sigma_exp of zero) makes
// any nonzero mean in the tested direction maximally significant.
Significance significance(double mean, double experimental_se, double msd,
                          const NoiseDistribution& distribution, KramerAlternative alternative) {
    if (experimental_se == 0.0) {
        switch (alternative) {
            case KramerAlternative::TWO_SIDED:
                return {mean != 0.0, mean == 0.0 ? 1.0 : 0.0};
            case KramerAlternative::GREATER:
                return {mean > 0.0, mean > 0.0 ? 0.0 : 1.0};
            case KramerAlternative::LESS:
                return {mean < 0.0, mean < 0.0 ? 0.0 : 1.0};
        }
    }
    const double z = mean / experimental_se;
    switch (alternative) {
        case KramerAlternative::TWO_SIDED:
            return {std::fabs(mean) >= msd, 2.0 * distribution.UpperTail(std::fabs(z))};
        case KramerAlternative::GREATER:
            return {mean >= msd, distribution.UpperTail(z)};
        case KramerAlternative::LESS:
            return {mean <= -msd, distribution.Cdf(z)};
    }
    throw std::invalid_argument("unsupported alternative");
}

class KramerAnnotator {
public:
    KramerAnnotator(const ExperimentalUncertainty& uncertainty, const KramerConfig& config)
        : uncertainty_(uncertainty), config_(config), alpha_(1.0 - config.confidence) {}

    // oemmpa's AnalyticKramerModel._row_result; std::nullopt for a property
    // the uncertainty does not cover.
    std::optional<KramerResult> Annotate(const RowMoments& row) {
        const PropertyNoise* noise = NoiseFor(row.property_name);
        if (noise == nullptr) {
            return std::nullopt;
        }
        // oemmpa divided by the count here and raised ZeroDivisionError; an
        // infinite standard error would give NaN p-values the FDR sort
        // cannot order.
        if (row.count == 0) {
            throw std::invalid_argument("cannot annotate a statistics row of property '" +
                                        row.property_name + "' with a count of zero");
        }
        const auto n = static_cast<double>(row.count);
        KramerResult result;
        result.sigma_exp = noise->sigma;
        result.experimental_se = std::sqrt(2.0 * noise->sigma * noise->sigma / n);
        result.minimum_significant_difference = noise->critical_value * result.experimental_se;
        const Significance tested =
            significance(row.avg, result.experimental_se, result.minimum_significant_difference,
                         noise->distribution, config_.alternative);
        result.significant = tested.significant;
        result.noise_p_value = tested.noise_p_value;

        if (row.count >= 2 && row.std.has_value()) {
            const double observed = *row.std;
            const double observed_variance = observed * observed;
            const double noise_variance = 2.0 * noise->sigma * noise->sigma;
            result.variance_clamped = observed_variance < noise_variance;
            result.sigma_true = std::sqrt(std::max(0.0, observed_variance - noise_variance));
            if (observed > 0.0) {
                result.experimental_variance_fraction =
                    std::min(1.0, noise_variance / observed_variance);
            }
            const double half_width = MeanCriticalValue(row.count) * (observed / std::sqrt(n));
            result.mean_ci_low = row.avg - half_width;
            result.mean_ci_high = row.avg + half_width;
        }
        return result;
    }

private:
    const PropertyNoise* NoiseFor(const std::string& property_name) {
        const auto cached = noise_.find(property_name);
        if (cached != noise_.end()) {
            return cached->second ? &*cached->second : nullptr;
        }
        std::optional<PropertyNoise> noise;
        if (uncertainty_.Has(property_name)) {
            const NoiseDistribution distribution(uncertainty_.DegreesOfFreedom(property_name));
            const double p = config_.alternative == KramerAlternative::TWO_SIDED
                                 ? 1.0 - alpha_ / 2.0
                                 : 1.0 - alpha_;
            noise = PropertyNoise{uncertainty_.Sigma(property_name), distribution,
                                  distribution.Quantile(p)};
        }
        const auto inserted = noise_.emplace(property_name, noise).first;
        return inserted->second ? &*inserted->second : nullptr;
    }

    // Two-sided Student t critical value of a mean of ``count`` deltas, by
    // count: rows with equal counts are common.
    double MeanCriticalValue(std::uint32_t count) {
        const auto [entry, inserted] = mean_critical_values_.try_emplace(count, 0.0);
        if (inserted) {
            entry->second = student_t_quantile(1.0 - alpha_ / 2.0, count - 1.0);
        }
        return entry->second;
    }

    const ExperimentalUncertainty& uncertainty_;
    const KramerConfig& config_;
    double alpha_;
    std::unordered_map<std::string, std::optional<PropertyNoise>> noise_;
    std::unordered_map<std::uint32_t, double> mean_critical_values_;
};

// oemmpa's _apply_bh_fdr: Benjamini-Hochberg q-values within each family of
// annotated rows, keyed by property or one global family.
template <typename Row>
void apply_benjamini_hochberg(std::vector<Row>& rows, const KramerConfig& config) {
    const bool global = config.fdr_scope == "global";
    // Keys view the rows' property names, which outlive the map.
    std::map<std::string_view, std::vector<KramerResult*>> families;
    for (Row& row : rows) {
        if (row.kramer.has_value()) {
            families[global ? std::string_view() : moments_of(row).property_name].push_back(
                &*row.kramer);
        }
    }
    for (auto& [family, results] : families) {
        // Stable, as Python's sorted is, so tied p-values keep row order.
        std::stable_sort(results.begin(), results.end(),
                         [](const KramerResult* lhs, const KramerResult* rhs) {
                             return lhs->noise_p_value < rhs->noise_p_value;
                         });
        const auto family_size = static_cast<double>(results.size());
        double previous = 1.0;
        for (std::size_t rank = results.size(); rank > 0; --rank) {
            KramerResult& result = *results[rank - 1];
            const double q_value =
                std::min(previous, result.noise_p_value * family_size / static_cast<double>(rank));
            result.q_value = q_value;
            previous = q_value;
        }
    }
}

template <typename Row>
std::vector<Row> annotate(std::vector<Row> rows, const ExperimentalUncertainty& uncertainty,
                          const KramerConfig& config) {
    config.Validate();
    KramerAnnotator annotator(uncertainty, config);
    for (Row& row : rows) {
        row.kramer = annotator.Annotate(moments_of(row));
    }
    if (config.fdr.has_value()) {
        apply_benjamini_hochberg(rows, config);
    }
    return rows;
}

std::string quoted(const std::string& text) { return "'" + text + "'"; }

} // namespace

void KramerConfig::Validate() const {
    if (!(confidence > 0.0 && confidence < 1.0)) {
        throw std::invalid_argument("confidence must be in (0, 1)");
    }
    switch (alternative) {
        case KramerAlternative::TWO_SIDED:
        case KramerAlternative::GREATER:
        case KramerAlternative::LESS:
            break;
        default:
            throw std::invalid_argument("unsupported alternative: " +
                                        std::to_string(static_cast<int>(alternative)));
    }
    if (fdr.has_value() && *fdr != "bh") {
        throw std::invalid_argument("unsupported fdr: " + quoted(*fdr));
    }
    if (fdr_scope != "property" && fdr_scope != "global") {
        throw std::invalid_argument("unsupported fdr_scope: " + quoted(fdr_scope));
    }
}

std::vector<TransformStatistics> annotate_kramer_statistics(
    std::vector<TransformStatistics> rows, const ExperimentalUncertainty& uncertainty,
    const KramerConfig& config) {
    return annotate(std::move(rows), uncertainty, config);
}

std::vector<RuleEnvironmentStatistics> annotate_kramer_statistics(
    std::vector<RuleEnvironmentStatistics> rows, const ExperimentalUncertainty& uncertainty,
    const KramerConfig& config) {
    return annotate(std::move(rows), uncertainty, config);
}

} // namespace vallis::chem::mmpa
