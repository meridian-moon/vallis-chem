#include "vallis/chem/mmpa/statistics.h"

#include <algorithm>
#include <cmath>
#include <limits>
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

} // namespace

// Regularized incomplete beta function I_x(a, b).
double regularized_incomplete_beta(double a, double b, double x) {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x >= 1.0) {
        return 1.0;
    }
    const double front = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                                  a * std::log(x) + b * std::log1p(-x));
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

double TransformStatistics::PredictedDelta(Aggregation aggregation) const {
    switch (aggregation) {
        case Aggregation::AVG:
            return avg;
        case Aggregation::MEDIAN:
            return median;
    }
    throw std::invalid_argument("unsupported aggregation");
}

std::vector<TransformStatistics> compute_transform_statistics(
    const std::vector<Transform>& transforms, const std::string& property_name,
    unsigned int min_count) {
    if (min_count < 1) {
        throw std::invalid_argument("min_count must be greater than or equal to one");
    }

    std::vector<TransformStatistics> rows;
    for (const Transform& transform : transforms) {
        std::vector<double> deltas;
        deltas.reserve(transform.GetPairs().size());
        for (const MatchedPair& pair : transform.GetPairs()) {
            if (pair.HasProperty(property_name)) {
                deltas.push_back(pair.GetPropertyDelta(property_name));
            }
        }
        if (deltas.size() < min_count) {
            continue;
        }
        const DeltaStatistics statistics = summarize_deltas(std::move(deltas));
        rows.push_back(TransformStatistics{
            .transform = transform.GetTransformSmiles(),
            .property_name = property_name,
            .count = statistics.count,
            .avg = statistics.avg,
            .std = statistics.std,
            .kurtosis = statistics.kurtosis,
            .skewness = statistics.skewness,
            .min = statistics.min,
            .q1 = statistics.q1,
            .median = statistics.median,
            .q3 = statistics.q3,
            .max = statistics.max,
            .paired_t = statistics.paired_t,
            .p_value = statistics.p_value,
        });
    }

    std::stable_sort(rows.begin(), rows.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.transform < rhs.transform;
    });
    return rows;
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
    };
}

} // namespace vallis::chem::mmpa
