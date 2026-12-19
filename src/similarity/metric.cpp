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
    return Metric(Metric::Name::Euclidean, Metric::Type::Distance, Metric::Space::Real, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::Manhattan() {
    return Metric(Metric::Name::Manhattan, Metric::Type::Distance, Metric::Space::Real, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::Chebyshev() {
    return Metric(Metric::Name::Chebyshev, Metric::Type::Distance, Metric::Space::Real, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::Minkowski(double p) {
    validate_positive(p, "Minkowski p");
    return Metric(Metric::Name::Minkowski, Metric::Type::Distance, Metric::Space::Real, p, 1.0, 1.0,
                  {}, {}, {});
}

Metric Metric::Minkowski(double p, std::vector<double> weights) {
    validate_positive(p, "Minkowski p");
    validate_non_negative_weights(weights);
    return Metric(Metric::Name::Minkowski, Metric::Type::Distance, Metric::Space::Real, p, 1.0, 1.0,
                  std::move(weights), {}, {});
}

Metric Metric::StandardizedEuclidean(std::vector<double> variances) {
    return Metric(Metric::Name::StandardizedEuclidean, Metric::Type::Distance, Metric::Space::Real,
                  2.0, 1.0, 1.0, {}, std::move(variances), {});
}

Metric Metric::Mahalanobis(std::vector<double> inverse_covariance) {
    return Metric(Metric::Name::Mahalanobis, Metric::Type::Distance, Metric::Space::Real, 2.0, 1.0,
                  1.0, {}, {}, std::move(inverse_covariance));
}

Metric Metric::Haversine() {
    return Metric(Metric::Name::Haversine, Metric::Type::Distance, Metric::Space::Real, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::Hamming() {
    return Metric(Metric::Name::Hamming, Metric::Type::Distance, Metric::Space::Integer, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::Canberra() {
    return Metric(Metric::Name::Canberra, Metric::Type::Distance, Metric::Space::Integer, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::BrayCurtis() {
    return Metric(Metric::Name::BrayCurtis, Metric::Type::Distance, Metric::Space::Integer, 2.0,
                  1.0, 1.0, {}, {}, {});
}

Metric Metric::Jaccard() {
    return Metric(Metric::Name::Jaccard, Metric::Type::Distance, Metric::Space::Boolean, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::Matching() {
    return Metric(Metric::Name::Matching, Metric::Type::Distance, Metric::Space::Boolean, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::Dice() {
    return Metric(Metric::Name::Dice, Metric::Type::Distance, Metric::Space::Boolean, 2.0, 1.0, 1.0,
                  {}, {}, {});
}

Metric Metric::Kulsinski() {
    return Metric(Metric::Name::Kulsinski, Metric::Type::Distance, Metric::Space::Boolean, 2.0, 1.0,
                  1.0, {}, {}, {});
}

Metric Metric::RogersTanimoto() {
    return Metric(Metric::Name::RogersTanimoto, Metric::Type::Distance, Metric::Space::Boolean, 2.0,
                  1.0, 1.0, {}, {}, {});
}

Metric Metric::RussellRao() {
    return Metric(Metric::Name::RussellRao, Metric::Type::Distance, Metric::Space::Boolean, 2.0,
                  1.0, 1.0, {}, {}, {});
}

Metric Metric::SokalMichener() {
    return Metric(Metric::Name::SokalMichener, Metric::Type::Distance, Metric::Space::Boolean, 2.0,
                  1.0, 1.0, {}, {}, {});
}

Metric Metric::SokalSneath() {
    return Metric(Metric::Name::SokalSneath, Metric::Type::Distance, Metric::Space::Boolean, 2.0,
                  1.0, 1.0, {}, {}, {});
}

Metric Metric::Tanimoto() {
    return Metric(Metric::Name::Tanimoto, Metric::Type::Similarity, Metric::Space::Boolean, 2.0,
                  1.0, 1.0, {}, {}, {});
}

Metric Metric::Tversky(double alpha, double beta) {
    validate_tversky_parameter(alpha, "alpha");
    validate_tversky_parameter(beta, "beta");
    return Metric(Metric::Name::Tversky, Metric::Type::Similarity, Metric::Space::Boolean, 2.0,
                  alpha, beta, {}, {}, {});
}

enum Metric::Name Metric::Name() const { return name_; }

enum Metric::Type Metric::Type() const { return type_; }

enum Metric::Space Metric::Space() const { return space_; }

double Metric::P() const { return p_; }

double Metric::Alpha() const { return alpha_; }

double Metric::Beta() const { return beta_; }

const std::vector<double>& Metric::Weights() const { return weights_; }

const std::vector<double>& Metric::Variances() const { return variances_; }

const std::vector<double>& Metric::InverseCovariance() const { return inverse_covariance_; }

bool Metric::IsSymmetric() const { return name_ != Metric::Name::Tversky || alpha_ == beta_; }

bool Metric::HasZeroSelfDistance() const {
    // Switching without a default makes a new Metric::Name a compile error here rather than a
    // silently wrong capability answer.
    switch (name_) {
        case Metric::Name::Kulsinski:
        case Metric::Name::RussellRao:
        case Metric::Name::Tanimoto:
        case Metric::Name::Tversky:
            return false;
        case Metric::Name::Euclidean:
        case Metric::Name::Manhattan:
        case Metric::Name::Chebyshev:
        case Metric::Name::Minkowski:
        case Metric::Name::StandardizedEuclidean:
        case Metric::Name::Mahalanobis:
        case Metric::Name::Haversine:
        case Metric::Name::Hamming:
        case Metric::Name::Canberra:
        case Metric::Name::BrayCurtis:
        case Metric::Name::Jaccard:
        case Metric::Name::Matching:
        case Metric::Name::Dice:
        case Metric::Name::RogersTanimoto:
        case Metric::Name::SokalMichener:
        case Metric::Name::SokalSneath:
            return true;
    }

    return false;
}

bool Metric::SatisfiesTriangleInequality() const {
    switch (name_) {
        case Metric::Name::Minkowski:
            return p_ >= 1.0;
        case Metric::Name::Dice:
        case Metric::Name::BrayCurtis:
        case Metric::Name::Tanimoto:
        case Metric::Name::Tversky:
            return false;
        case Metric::Name::Euclidean:
        case Metric::Name::Manhattan:
        case Metric::Name::Chebyshev:
        case Metric::Name::StandardizedEuclidean:
        case Metric::Name::Mahalanobis:
        case Metric::Name::Haversine:
        case Metric::Name::Hamming:
        case Metric::Name::Canberra:
        case Metric::Name::Jaccard:
        case Metric::Name::Matching:
        case Metric::Name::Kulsinski:
        case Metric::Name::RogersTanimoto:
        case Metric::Name::RussellRao:
        case Metric::Name::SokalMichener:
        case Metric::Name::SokalSneath:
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
    if (type_ != Metric::Type::Distance) {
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

Metric::Metric(enum Name name, enum Type type, enum Space space, double p, double alpha,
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
