/**
 * @file metric_table.cpp
 * @brief Implementation of user-facing metric name resolution.
 */

#include "metric_table.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <sstream>
#include "vallis/chem/distance/error.h"

namespace vallis::chem::distance {

namespace {

std::string to_lower(const std::string& value) {
    std::string result = value;
    std::transform(result.begin(), result.end(), result.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return result;
}

/// One row of the metric table.
///
/// The two form flags are independent, and both are needed. A metric with only
/// one form must refuse the other rather than resolve to the form it has: a
/// silently ignored ``similarity`` flag returns the wrong orientation under a
/// stamp the capability gate then believes.
struct MetricEntry {
    const char* name;
    bool on_fingerprint;
    bool on_descriptor;
    bool has_similarity_form;
    bool has_distance_form;
    similarity::Metric (*make)(bool similarity, const MetricParams& params);
};

// Capture-less lambdas convert to plain function pointers, which keeps the
// table a constant array, built at compile time, with no per-call allocation.
constexpr auto METRIC_TABLE = std::to_array<MetricEntry>({
    {"jaccard", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Jaccard(); }},
    {"tanimoto", true, false, true, true,
     [](bool as_similarity, const MetricParams&) {
         return as_similarity ? similarity::Metric::Tanimoto() : similarity::Metric::Jaccard();
     }},
    {"dice", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Dice(); }},
    {"sokal_sneath", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::SokalSneath(); }},
    {"matching", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Matching(); }},
    {"rogers_tanimoto", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::RogersTanimoto(); }},
    {"russell_rao", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::RussellRao(); }},
    {"kulsinski", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Kulsinski(); }},
    {"sokal_michener", true, false, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::SokalMichener(); }},
    {"euclidean", true, true, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Euclidean(); }},
    {"manhattan", true, true, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Manhattan(); }},
    {"chebyshev", true, true, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Chebyshev(); }},
    {"hamming", true, true, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Hamming(); }},
    {"canberra", true, true, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::Canberra(); }},
    {"bray_curtis", true, true, false, true,
     [](bool, const MetricParams&) { return similarity::Metric::BrayCurtis(); }},
    {"minkowski", true, true, false, true,
     [](bool, const MetricParams& params) { return similarity::Metric::Minkowski(params.p); }},
    // The one similarity-only row. The similarity module hands back a similarity for every
    // alpha and beta, and there is no distance counterpart to resolve to, so
    // the lambda has no ``similarity`` parameter to honor and the flag is
    // checked against the row instead.
    {"tversky", true, false, true, false,
     [](bool, const MetricParams& params) {
         return similarity::Metric::Tversky(params.tversky_alpha, params.tversky_beta);
     }},
    {"standardized_euclidean", false, true, false, true,
     [](bool, const MetricParams& params) {
         return similarity::Metric::StandardizedEuclidean(params.variances);
     }},
    {"seuclidean", false, true, false, true,
     [](bool, const MetricParams& params) {
         return similarity::Metric::StandardizedEuclidean(params.variances);
     }},
    {"mahalanobis", false, true, false, true,
     [](bool, const MetricParams& params) {
         return similarity::Metric::Mahalanobis(params.inverse_covariance);
     }},
});

bool visible_on(const MetricEntry& entry, MetricSurface surface) {
    return surface == MetricSurface::Fingerprint ? entry.on_fingerprint : entry.on_descriptor;
}

/// Reject parameter values the similarity module would either accept silently or fail on obscurely.
void validate_params(const std::string& name, const MetricParams& params) {
    // Minkowski must reject both non-positive and non-finite exponents. For
    // identical fingerprints, the similarity module computes pow(0, 1/p), which closes to
    // pow(0, 0) == 1 when p is infinite. This makes Compare(i, i) return 1.0
    // while Facts() stamps zero_self = Yes, so the capability stamp would be
    // an overstated lie that passes the gate and returns wrong answers.
    if (name == "minkowski" && !(params.p > 0.0 && std::isfinite(params.p))) {
        std::ostringstream message;
        message << "Minkowski exponent p must be a positive finite number (got " << params.p << ")";
        throw ComparisonError(message.str());
    }
    // Mirrors similarity's own bound (metric.cpp validate_tversky_parameter) exactly.
    // Written as a negated range rather than two comparisons so NaN — which
    // compares false against everything — is rejected here instead of leaking
    // out of the similarity module as a std::invalid_argument.
    if (name == "tversky" && (!(params.tversky_alpha >= 0.0 && params.tversky_alpha <= 1.0) ||
                              !(params.tversky_beta >= 0.0 && params.tversky_beta <= 1.0))) {
        throw ComparisonError("Tversky alpha and beta must be in [0.0, 1.0]");
    }
}

/// Look up an entry and apply every rule that does not need the built metric.
/// resolve_metric and check_metric_request share this so the two can never
/// answer differently about the same name.
const MetricEntry& require_metric_entry(const std::string& name, bool similarity,
                                        const MetricParams& params, MetricSurface surface) {
    const std::string key = to_lower(name);

    if (key == "haversine") {
        throw ComparisonError(
            "Metric 'haversine' is a great-circle distance over exactly two columns interpreted "
            "as latitude and longitude in radians; it has no molecular meaning and is not "
            "supported by the distance module");
    }

    const MetricEntry* found = nullptr;
    for (const MetricEntry& entry : METRIC_TABLE) {
        if (key == entry.name) {
            found = &entry;
            break;
        }
    }

    if (found == nullptr) {
        throw ComparisonError("Unknown metric '" + name +
                              "'. Supported metrics: " + supported_metric_names(surface));
    }

    if (!visible_on(*found, surface)) {
        if (surface == MetricSurface::Fingerprint) {
            throw ComparisonError("Metric '" + key +
                                  "' is a descriptor-space metric; use comparison=\"descriptor\"");
        }
        throw ComparisonError("Metric '" + key +
                              "' is a fingerprint bit-set metric; use comparison=\"fingerprint\"");
    }

    // Both directions are refused rather than quietly resolved to the form the
    // metric does have. Naming what each of the two-form and one-form metrics
    // supports is the point: "only 'tanimoto' and 'tversky' support
    // similarity=True" was true of the flag and wrong about tversky, which
    // accepts nothing else.
    if (similarity && !found->has_similarity_form) {
        throw ComparisonError("Metric '" + key +
                              "' has no similarity form; it is scored as a distance. Use "
                              "similarity=False, or select 'tanimoto', which has both forms. "
                              "'tversky' has a similarity form only");
    }

    if (!similarity && !found->has_distance_form) {
        throw ComparisonError("Metric '" + key +
                              "' has no distance form; it is scored as a similarity. Use "
                              "similarity=True, or select 'tanimoto', which has both forms");
    }

    validate_params(key, params);
    return *found;
}

} // namespace

std::string supported_metric_names(MetricSurface surface) {
    std::ostringstream names;
    bool first = true;
    for (const MetricEntry& entry : METRIC_TABLE) {
        if (!visible_on(entry, surface)) {
            continue;
        }
        if (!first) {
            names << ", ";
        }
        names << entry.name;
        first = false;
    }
    return names.str();
}

similarity::Metric resolve_metric(const std::string& name, bool similarity,
                                  const MetricParams& params, MetricSurface surface) {
    return require_metric_entry(name, similarity, params, surface).make(similarity, params);
}

void check_metric_request(const std::string& name, bool similarity, const MetricParams& params,
                          MetricSurface surface) {
    require_metric_entry(name, similarity, params, surface);
}

} // namespace vallis::chem::distance
