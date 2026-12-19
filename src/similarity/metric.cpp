#include "vallis/chem/similarity/metric.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace vallis::chem::similarity {
namespace {

void validate_positive(double value, const char* name) {
    if (!(value > 0.0)) {
        throw std::invalid_argument(std::string(name) + " must be greater than zero.");
    }
}

void validate_non_negative_weights(const std::vector<double>& weights) {
    for (const auto weight : weights) {
        if (!(weight >= 0.0)) {
            throw std::invalid_argument("Minkowski weights cannot be negative.");
        }
    }
}

void validate_tversky_parameter(double value, const char* name) {
    if (!(value >= 0.0 && value <= 1.0)) {
        throw std::invalid_argument(std::string("Tversky ") + name + " must be in [0.0, 1.0].");
    }
}

} // namespace

Metric Metric::Euclidean() {
    return {
        MetricName::EUCLIDEAN, MetricType::DISTANCE, MetricSpace::REAL, 2.0, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Manhattan() {
    return {
        MetricName::MANHATTAN, MetricType::DISTANCE, MetricSpace::REAL, 2.0, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Chebyshev() {
    return {
        MetricName::CHEBYSHEV, MetricType::DISTANCE, MetricSpace::REAL, 2.0, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Minkowski(double p) {
    validate_positive(p, "Minkowski p");
    return {
        MetricName::MINKOWSKI, MetricType::DISTANCE, MetricSpace::REAL, p, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Minkowski(double p, std::vector<double> weights) {
    validate_positive(p, "Minkowski p");
    validate_non_negative_weights(weights);
    return {MetricName::MINKOWSKI,
            MetricType::DISTANCE,
            MetricSpace::REAL,
            p,
            1.0,
            1.0,
            std::move(weights),
            {},
            {}};
}

Metric Metric::StandardizedEuclidean(std::vector<double> variances) {
    return {MetricName::STANDARDIZED_EUCLIDEAN,
            MetricType::DISTANCE,
            MetricSpace::REAL,
            2.0,
            1.0,
            1.0,
            {},
            std::move(variances),
            {}};
}

Metric Metric::Mahalanobis(std::vector<double> inverse_covariance) {
    return {MetricName::MAHALANOBIS,
            MetricType::DISTANCE,
            MetricSpace::REAL,
            2.0,
            1.0,
            1.0,
            {},
            {},
            std::move(inverse_covariance)};
}

Metric Metric::Haversine() {
    return {
        MetricName::HAVERSINE, MetricType::DISTANCE, MetricSpace::REAL, 2.0, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Hamming() {
    return {
        MetricName::HAMMING, MetricType::DISTANCE, MetricSpace::INTEGER, 2.0, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Canberra() {
    return {MetricName::CANBERRA,
            MetricType::DISTANCE,
            MetricSpace::INTEGER,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::BrayCurtis() {
    return {MetricName::BRAY_CURTIS,
            MetricType::DISTANCE,
            MetricSpace::INTEGER,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::Jaccard() {
    return {
        MetricName::JACCARD, MetricType::DISTANCE, MetricSpace::BOOLEAN, 2.0, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Matching() {
    return {MetricName::MATCHING,
            MetricType::DISTANCE,
            MetricSpace::BOOLEAN,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::Dice() {
    return {
        MetricName::DICE, MetricType::DISTANCE, MetricSpace::BOOLEAN, 2.0, 1.0, 1.0, {}, {}, {}};
}

Metric Metric::Kulsinski() {
    return {MetricName::KULSINSKI,
            MetricType::DISTANCE,
            MetricSpace::BOOLEAN,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::RogersTanimoto() {
    return {MetricName::ROGERS_TANIMOTO,
            MetricType::DISTANCE,
            MetricSpace::BOOLEAN,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::RussellRao() {
    return {MetricName::RUSSELL_RAO,
            MetricType::DISTANCE,
            MetricSpace::BOOLEAN,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::SokalMichener() {
    return {MetricName::SOKAL_MICHENER,
            MetricType::DISTANCE,
            MetricSpace::BOOLEAN,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::SokalSneath() {
    return {MetricName::SOKAL_SNEATH,
            MetricType::DISTANCE,
            MetricSpace::BOOLEAN,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::Tanimoto() {
    return {MetricName::TANIMOTO,
            MetricType::SIMILARITY,
            MetricSpace::BOOLEAN,
            2.0,
            1.0,
            1.0,
            {},
            {},
            {}};
}

Metric Metric::Tversky(double alpha, double beta) {
    validate_tversky_parameter(alpha, "alpha");
    validate_tversky_parameter(beta, "beta");
    return {MetricName::TVERSKY,
            MetricType::SIMILARITY,
            MetricSpace::BOOLEAN,
            2.0,
            alpha,
            beta,
            {},
            {},
            {}};
}

MetricName Metric::Name() const { return name_; }

MetricType Metric::Type() const { return type_; }

MetricSpace Metric::Space() const { return space_; }

double Metric::P() const { return p_; }

double Metric::Alpha() const { return alpha_; }

double Metric::Beta() const { return beta_; }

const std::vector<double>& Metric::Weights() const { return weights_; }

const std::vector<double>& Metric::Variances() const { return variances_; }

const std::vector<double>& Metric::InverseCovariance() const { return inverse_covariance_; }

bool Metric::IsSymmetric() const { return name_ != MetricName::TVERSKY || alpha_ == beta_; }

bool Metric::HasZeroSelfDistance() const {
    // Switching without a default makes a new MetricName a compile error here rather than a
    // silently wrong capability answer.
    switch (name_) {
        case MetricName::KULSINSKI:
        case MetricName::RUSSELL_RAO:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return false;
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::MINKOWSKI:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
        case MetricName::HAVERSINE:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::BRAY_CURTIS:
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
            return true;
    }

    return false;
}

bool Metric::SatisfiesTriangleInequality() const {
    switch (name_) {
        case MetricName::MINKOWSKI:
            return p_ >= 1.0;
        case MetricName::DICE:
        case MetricName::BRAY_CURTIS:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return false;
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
        case MetricName::HAVERSINE:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
            return true;
    }

    return false;
}

void Metric::ValidateForPDist() const {
    if (!IsSymmetric()) {
        throw std::invalid_argument("Asymmetric metrics are not valid for pairwise distances.");
    }
}

void Metric::ValidateAsDistanceMetric() const {
    if (type_ != MetricType::DISTANCE) {
        throw std::invalid_argument("Similarity metrics are not valid distance metrics.");
    }
    ValidateForPDist();
    if (!HasZeroSelfDistance()) {
        throw std::invalid_argument(
            "Metrics without zero self-distance are not valid distance metrics.");
    }
    if (!SatisfiesTriangleInequality()) {
        throw std::invalid_argument(
            "Metrics that violate the triangle inequality are not valid distance metrics.");
    }
}

Metric::Metric(MetricName name, MetricType type, MetricSpace space, double p, double alpha,
               double beta, std::vector<double> weights, std::vector<double> variances,
               std::vector<double> inverse_covariance)
    : name_(name),
      type_(type),
      space_(space),
      p_(p),
      alpha_(alpha),
      beta_(beta),
      weights_(std::move(weights)),
      variances_(std::move(variances)),
      inverse_covariance_(std::move(inverse_covariance)) {}

} // namespace vallis::chem::similarity
