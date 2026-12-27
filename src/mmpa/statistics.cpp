#include "vallis/chem/mmpa/statistics.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

#include "vallis/chem/mmpa/delta_statistics.h"

namespace vallis::chem::mmpa {
namespace {

// Continued-fraction evaluation for the regularized incomplete beta function
// (Numerical Recipes betacf, modified Lentz). Used to compute the Student's t
// two-sided p-value without a third-party dependency, matching scipy's
// stats.t.sf(|t|, df) * 2 to machine precision.
double incomplete_beta_cf(double a, double b, double x) {
    const int MAX_ITERATIONS = 200;
    const double EPSILON = 3.0e-16;
    const double FLOOR = 1.0e-300;
    const double qab = a + b;
    const double qap = a + 1.0;
    const double qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;
    if (std::fabs(d) < FLOOR) {
        d = FLOOR;
    }
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= MAX_ITERATIONS; ++m) {
        const double m2 = 2.0 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < FLOOR) {
            d = FLOOR;
        }
        c = 1.0 + aa / c;
        if (std::fabs(c) < FLOOR) {
            c = FLOOR;
        }
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < FLOOR) {
            d = FLOOR;
        }
        c = 1.0 + aa / c;
        if (std::fabs(c) < FLOOR) {
            c = FLOOR;
        }
        d = 1.0 / d;
        const double delta = d * c;
        h *= delta;
        if (std::fabs(delta - 1.0) < EPSILON) {
            break;
        }
    }
    return h;
}

// x^a (1 - x)^b / B(a, b), the factor in front of the continued fraction.
// It takes log(x) and log(1 - x) rather than x so that a caller whose x
// underflows (the Student t tail far beyond 1e154) can still pass them exactly.
double incomplete_beta_front(double a, double b, double log_x, double log_one_minus_x) {
    return std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * log_x +
                    b * log_one_minus_x);
}

} // namespace

// Regularized incomplete beta function I_x(a, b).
double regularized_incomplete_beta(double a, double b, double x) {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x >= 1.0) {
        return 1.0;
    }
    const double front = incomplete_beta_front(a, b, std::log(x), std::log1p(-x));
    if (x < (a + 1.0) / (a + b + 2.0)) {
        return front * incomplete_beta_cf(a, b, x) / a;
    }
    return 1.0 - front * incomplete_beta_cf(b, a, 1.0 - x) / b;
}

// Two-sided Student's t p-value for a t statistic with the given degrees of
// freedom. Equals scipy.stats.t.sf(|t|, df) * 2 via the identity
// 2 * sf(|t|, df) == I_{df/(df+t^2)}(df/2, 1/2).
double two_sided_t_p_value(double t, double df) {
    if (df <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double x = df / (df + t * t);
    return regularized_incomplete_beta(df / 2.0, 0.5, x);
}

namespace {

void require_probability(double p) {
    if (!(p > 0.0 && p < 1.0)) {
        throw std::invalid_argument("p must be in (0, 1)");
    }
}

void require_degrees_of_freedom(double degrees_of_freedom) {
    if (!(degrees_of_freedom > 0.0)) {
        throw std::invalid_argument("degrees_of_freedom must be positive");
    }
}

// P(T > t) for t >= 0, which is I_x(df/2, 1/2) / 2 with x = df/(df + t^2).
// Near t = 0, x is close to one and 1 - x loses digits, so there the
// complement I_y(1/2, df/2) is evaluated with y = t^2/(df + t^2) formed
// directly; each branch keeps the incomplete beta in its continued-fraction
// region, which keeps the tail relatively accurate for the quantile search.
//
// Both are written in u = t / sqrt(df), never t^2: t^2 overflows for t above
// about 1.34e154, which made x zero and the tail exactly zero there, so the
// quantile search could not get past that point. In the far tail x is formed
// from w = 1/u instead, x = w^2/(1 + w^2), with log(x) and log(1 - x) taken
// from w directly because x itself underflows once w^2 does.
double student_t_upper_tail(double t, double degrees_of_freedom) {
    const double a = degrees_of_freedom / 2.0;
    const double u = t / std::sqrt(degrees_of_freedom);
    // x < (a + 1)/(a + 2.5), the continued-fraction region of I_x(a, 1/2),
    // rewritten in u.
    if (u * u > 1.5 / (a + 1.0)) {
        const double w = 1.0 / u;
        const double w_squared = w * w;
        const double log_one_plus_w_squared = std::log1p(w_squared);
        const double x = w_squared / (1.0 + w_squared);
        const double front = incomplete_beta_front(
            a, 0.5, 2.0 * std::log(w) - log_one_plus_w_squared, -log_one_plus_w_squared);
        return 0.5 * front * incomplete_beta_cf(a, 0.5, x) / a;
    }
    const double u_squared = u * u;
    return 0.5 * (1.0 - regularized_incomplete_beta(0.5, a, u_squared / (1.0 + u_squared)));
}

double student_t_density(double t, double degrees_of_freedom) {
    const double half_shape = (degrees_of_freedom + 1.0) / 2.0;
    return std::exp(std::lgamma(half_shape) - std::lgamma(degrees_of_freedom / 2.0) -
                    0.5 * std::log(degrees_of_freedom * std::numbers::pi) -
                    half_shape * std::log1p(t * t / degrees_of_freedom));
}

// P(Z > z).
double normal_upper_tail(double z) { return 0.5 * std::erfc(z / std::numbers::sqrt2); }

double normal_density(double z) {
    return std::exp(-0.5 * z * z) / std::sqrt(2.0 * std::numbers::pi);
}

// The x >= 0 with upper_tail(x) == q, for q in (0, 0.5) and an upper tail
// that falls from 0.5 at x = 0. Safeguarded Newton-bisection: a bracket is
// found by doubling, then each Newton step that would leave the bracket is
// replaced by bisection, until a step moves x by at most 1e-13 relative.
// Working in the upper tail keeps q exact for p near one (1 - p is exact
// there) and the tail relatively accurate far from the centre.
//
// The bracket may grow to the largest double (Student t with one degree of
// freedom reaches it near q = 1.8e-309); when even that is not far enough the
// answer is infinity. Midpoints are 0.5 * low + 0.5 * high, which equals
// 0.5 * (low + high) wherever that does not overflow.
template <typename UpperTail, typename Density>
double invert_upper_tail(double q, const UpperTail& upper_tail, const Density& density) {
    const double RELATIVE_TOLERANCE = 1e-13;
    const int MAX_ITERATIONS = 500;
    const double LARGEST = std::numeric_limits<double>::max();
    double low = 0.0;
    double high = 1.0;
    while (upper_tail(high) > q) {
        if (high == LARGEST) {
            return std::numeric_limits<double>::infinity();
        }
        low = high;
        high = high > LARGEST / 2.0 ? LARGEST : 2.0 * high;
    }
    double x = 0.5 * low + 0.5 * high;
    for (int iteration = 0; iteration < MAX_ITERATIONS; ++iteration) {
        const double excess = upper_tail(x) - q;
        if (excess == 0.0) {
            return x;
        }
        if (excess > 0.0) {
            low = x;
        } else {
            high = x;
        }
        double next = x + excess / density(x);
        if (!(next > low && next < high)) {
            next = 0.5 * low + 0.5 * high;
        }
        if (std::fabs(next - x) <= RELATIVE_TOLERANCE * std::fabs(next)) {
            return next;
        }
        x = next;
    }
    return x;
}

// A quantile of a distribution symmetric about zero, from its upper tail.
template <typename UpperTail, typename Density>
double symmetric_quantile(double p, const UpperTail& upper_tail, const Density& density) {
    if (p == 0.5) {
        return 0.0;
    }
    if (p < 0.5) {
        return -invert_upper_tail(p, upper_tail, density);
    }
    return invert_upper_tail(1.0 - p, upper_tail, density);
}

} // namespace

double student_t_cdf(double t, double degrees_of_freedom) {
    require_degrees_of_freedom(degrees_of_freedom);
    if (std::isinf(degrees_of_freedom)) {
        return normal_cdf(t);
    }
    if (t < 0.0) {
        return student_t_upper_tail(-t, degrees_of_freedom);
    }
    return 1.0 - student_t_upper_tail(t, degrees_of_freedom);
}

double student_t_quantile(double p, double degrees_of_freedom) {
    require_probability(p);
    require_degrees_of_freedom(degrees_of_freedom);
    if (std::isinf(degrees_of_freedom)) {
        return normal_quantile(p);
    }
    return symmetric_quantile(
        p, [=](double t) { return student_t_upper_tail(t, degrees_of_freedom); },
        [=](double t) { return student_t_density(t, degrees_of_freedom); });
}

double normal_cdf(double z) { return normal_upper_tail(-z); }

double normal_quantile(double p) {
    require_probability(p);
    return symmetric_quantile(p, normal_upper_tail, normal_density);
}

double TransformStatistics::PredictedDelta(Aggregation aggregation) const {
    switch (aggregation) {
        case Aggregation::AVG:
            return avg;
        case Aggregation::MEDIAN:
            return median;
    }
    throw std::invalid_argument("unsupported aggregation");
}

std::vector<TransformStatistics> detail::compute_transform_statistics(
    const std::vector<const Transform*>& transforms, const std::string& property_name,
    unsigned int min_count) {
    if (min_count < 1) {
        throw std::invalid_argument("min_count must be greater than or equal to one");
    }

    std::vector<TransformStatistics> rows;
    for (const Transform* transform : transforms) {
        std::vector<double> deltas;
        deltas.reserve(transform->GetPairs().size());
        for (const MatchedPair& pair : transform->GetPairs()) {
            if (pair.HasProperty(property_name)) {
                deltas.push_back(pair.GetPropertyDelta(property_name));
            }
        }
        if (deltas.size() < min_count) {
            continue;
        }
        rows.push_back(TransformStatistics{
            {summarize_deltas(std::move(deltas))},
            transform->GetTransformSmiles(),
            property_name,
            std::nullopt,
        });
    }

    std::stable_sort(rows.begin(), rows.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.transform < rhs.transform;
    });
    return rows;
}

std::vector<TransformStatistics> compute_transform_statistics(
    const std::vector<Transform>& transforms, const std::string& property_name,
    unsigned int min_count) {
    std::vector<const Transform*> pointers;
    pointers.reserve(transforms.size());
    for (const Transform& transform : transforms) {
        pointers.push_back(&transform);
    }
    return detail::compute_transform_statistics(pointers, property_name, min_count);
}

std::vector<TransformStatistics> compute_transform_statistics(
    const std::vector<Transform>& transforms, const std::string& property_name,
    unsigned int min_count, const ExperimentalUncertainty& uncertainty,
    const KramerConfig& config) {
    config.Validate();
    if (!uncertainty.Has(property_name)) {
        throw std::invalid_argument("no experimental uncertainty supplied for property '" +
                                    property_name + "'");
    }
    return annotate_kramer_statistics(
        compute_transform_statistics(transforms, property_name, min_count), uncertainty, config);
}

Prediction predict_transform_delta(const std::vector<TransformStatistics>& statistics,
                                   const std::string& transform_smirks, Aggregation aggregation) {
    const auto row = std::find_if(statistics.begin(), statistics.end(), [&](const auto& entry) {
        return entry.transform == transform_smirks;
    });
    if (row == statistics.end()) {
        throw std::out_of_range(transform_smirks);
    }
    return Prediction{
        .transform = row->transform,
        .property_name = row->property_name,
        .aggregation = aggregation,
        .predicted_delta = row->PredictedDelta(aggregation),
        .count = row->count,
        .std = row->std,
        .p_value = row->p_value,
        .kramer = row->kramer,
    };
}

} // namespace vallis::chem::mmpa
