#include "vallis/chem/mmpa/delta_statistics.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "vallis/chem/mmpa/statistics.h"

// This arithmetic was the DuckDB store's, checked against mmpdb, and moved here
// unchanged so the store and compute_transform_statistics share it. Every value
// it produces is persisted in rule_environment_statistics and pinned by
// tests/data/mmpa/duckdb_golden, so a change to the order of any operation
// below is a change to stored data.

namespace vallis::chem::mmpa {
namespace {

// paired_t saturates here, as mmpdb's does, rather than growing without bound
// as the spread approaches zero.
constexpr double PAIRED_T_LIMIT = 100000000.0;

// Callers pass a non-empty, sorted range.
double median(std::span<const double> values) {
    const std::size_t count = values.size();
    const std::size_t half = count / 2;
    if (count % 2 == 1) {
        return values[half];
    }
    return (values[half - 1] + values[half]) / 2.0;
}

std::tuple<double, double, double> quartiles(const std::vector<double>& values) {
    const std::size_t count = values.size();
    if (count == 1) {
        return {values[0], values[0], values[0]};
    }

    const std::span<const double> all(values);
    const double median_value = median(all);
    const std::size_t half = count / 2;
    if (count % 2 == 0) {
        return {
            median(all.first(half)),
            median_value,
            median(all.subspan(half)),
        };
    }

    if (count % 4 == 1) {
        const std::size_t middle = (count - 1) / 4;
        const double q1 = 0.25 * values[middle - 1] + 0.75 * values[middle];
        const double q3 = 0.75 * values[3 * middle] + 0.25 * values[3 * middle + 1];
        return {q1, median_value, q3};
    }

    const std::size_t middle = (count - 3) / 4;
    const double q1 = 0.75 * values[middle] + 0.25 * values[middle + 1];
    const double q3 = 0.25 * values[3 * middle + 1] + 0.75 * values[3 * middle + 2];
    return {q1, median_value, q3};
}

std::optional<double> sample_standard_deviation(const std::vector<double>& values) {
    std::uint32_t count = 0;
    double mean = 0.0;
    double m2 = 0.0;
    for (const double value : values) {
        ++count;
        const double delta = value - mean;
        mean += delta / static_cast<double>(count);
        m2 += delta * (value - mean);
    }
    if (count < 2) {
        return std::nullopt;
    }
    return std::sqrt(m2 / static_cast<double>(count - 1));
}

std::optional<double> kurtosis(const std::vector<double>& values) {
    std::uint32_t count = 0;
    double mean = 0.0;
    double m2 = 0.0;
    double m3 = 0.0;
    double m4 = 0.0;
    for (const double value : values) {
        const std::uint32_t previous_count = count;
        ++count;
        const double delta = value - mean;
        const double delta_n = delta / static_cast<double>(count);
        const double delta_n2 = delta_n * delta_n;
        const double term1 = delta * delta_n * static_cast<double>(previous_count);
        mean += delta_n;
        m4 += term1 * delta_n2 * static_cast<double>(count * count - 3 * count + 3) +
              6.0 * delta_n2 * m2 - 4.0 * delta_n * m3;
        m3 += term1 * delta_n * static_cast<double>(count - 2) - 3.0 * delta_n * m2;
        m2 += term1;
    }
    if (m2 == 0.0) {
        return std::nullopt;
    }
    return (static_cast<double>(count) * m4) / (m2 * m2) - 3.0;
}

std::optional<double> skewness(const std::vector<double>& values, double avg) {
    const std::size_t count = values.size();
    double skew_top = 0.0;
    double squared_delta_sum = 0.0;
    for (const double value : values) {
        const double delta = value - avg;
        // std::fma, not `skew_top += delta * delta * delta`. The plain form is
        // a multiply feeding an add, which the default -ffp-contract=on lets
        // the compiler fuse or not as inlining decisions happen to fall, so its
        // last bit is a codegen artifact: the same inputs yield -0.75 unfused
        // and -0.7499999999999998 fused. This one accumulation is the site
        // whose fusion actually flipped when the refresh was restructured to
        // stream, so it is pinned to the single-rounding result the stored
        // statistics were built from. The pin is narrow: it does not make this
        // function, let alone the aggregate, contraction-independent.
        skew_top = std::fma(delta * delta, delta, skew_top);
        // Still exposed, here and in the siblings: this accumulation has the
        // same multiply-feeding-add shape and reaches skewness through
        // skew_bot, so fusing it would move the result exactly as fusing
        // skew_top did. So can quartiles()' four `0.25 * a + 0.75 * b`
        // interpolations, which set q1 and q3, and the central-moment updates
        // in kurtosis() and sample_standard_deviation(). All of these are
        // byte-identity-relevant against tests/data/mmpa/duckdb_golden.
        //
        // They are deliberately not pinned one by one: forcing fusion at a
        // site the current build does not fuse would itself move the golden
        // values and would need its own verification. The durable fix is to
        // build this translation unit with -ffp-contract=off and regenerate
        // the golden fixture once, which retires the whole class rather than
        // chasing it a site at a time. Left as a follow-up.
        squared_delta_sum += delta * delta;
    }

    skew_top /= static_cast<double>(count);
    if (skew_top == 0.0) {
        return 0.0;
    }

    const double skew_bot = std::pow(squared_delta_sum / static_cast<double>(count - 1), 1.5);
    if (skew_bot == 0.0) {
        return std::nullopt;
    }
    return skew_top / skew_bot;
}

} // namespace

DeltaStatistics summarize_deltas(std::vector<double> values) {
    if (values.empty()) {
        throw std::invalid_argument("cannot compute statistics for an empty value set");
    }

    std::sort(values.begin(), values.end());

    DeltaStatistics statistics;
    statistics.count = static_cast<std::uint32_t>(values.size());
    double sum = 0.0;
    for (const double value : values) {
        sum += value;
    }
    statistics.avg = sum / static_cast<double>(statistics.count);
    statistics.std = sample_standard_deviation(values);
    if (statistics.count > 2) {
        statistics.kurtosis = kurtosis(values);
        statistics.skewness = skewness(values, statistics.avg);
    }
    std::tie(statistics.q1, statistics.median, statistics.q3) = quartiles(values);
    statistics.min = values.front();
    statistics.max = values.back();

    // std is defined exactly when count > 1; the check spells out what the
    // dereference relies on.
    if (statistics.count > 1 && statistics.std.has_value()) {
        const double std_value = *statistics.std;
        if (std_value == 0.0) {
            // Zero variance: paired_t saturates and the p-value is undefined.
            statistics.paired_t = PAIRED_T_LIMIT;
        } else {
            const double paired_t = std::min(
                (statistics.avg / std_value) * std::sqrt(static_cast<double>(statistics.count)),
                PAIRED_T_LIMIT);
            statistics.paired_t = paired_t;
            // Two-sided p-value from the (clamped) t statistic with
            // df = count - 1.
            statistics.p_value =
                two_sided_t_p_value(paired_t, static_cast<double>(statistics.count - 1));
        }
    }

    return statistics;
}

} // namespace vallis::chem::mmpa
