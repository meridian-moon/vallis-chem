#include "vallis/chem/similarity/compare.h"

#include "compare_detail.h"
#include "thread_pool.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef _MSC_VER
#include <intrin.h>
#endif

namespace vallis::chem::similarity {
namespace {

using detail::address_to_output;
using detail::checked_dimension_size;
using detail::checked_product;
using detail::condensed_pair_from_index;
using detail::condensed_size;
using detail::evaluate_numeric_metric;
using detail::NumericStats;
using detail::validate_output;
using detail::validate_parameter_size;
using detail::zero_safe_divide;

std::uint64_t count_bits(std::uint64_t word) {
#if defined(_MSC_VER)
    return static_cast<std::uint64_t>(__popcnt64(word));
#elif defined(__clang__) || defined(__GNUC__)
    return static_cast<std::uint64_t>(__builtin_popcountll(static_cast<unsigned long long>(word)));
#else
    std::uint64_t count = 0;
    while (word != 0) {
        word &= word - 1;
        ++count;
    }
    return count;
#endif
}

struct DenseCounts {
    std::uint64_t a = 0;
    std::uint64_t b = 0;
    std::uint64_t intersection = 0;
    std::uint64_t xor_count = 0;
};

struct BooleanStats {
    std::uint64_t dimensions = 0;
    std::uint64_t true_true = 0;
    std::uint64_t true_false = 0;
    std::uint64_t false_true = 0;

    std::uint64_t Unequal() const { return true_false + false_true; }

    std::uint64_t Nonzero() const { return true_true + true_false + false_true; }
};

struct SparseCountStats {
    double a = 0.0;
    double b = 0.0;
    double overlap = 0.0;
    double union_count = 0.0;
    double dot = 0.0;
    double square_product = 0.0;
    double l1 = 0.0;
    double squared_l2 = 0.0;
    double max_abs = 0.0;
    double unequal = 0.0;
    double canberra = 0.0;
    std::uint64_t bool_intersection = 0;
};

struct Difference {
    std::uint64_t index = 0;
    double value = 0.0;
};

struct DescriptorMetricData {
    BooleanStats boolean_stats;
    detail::NumericStats numeric_stats;
    std::vector<Difference> differences;
};

void validate_square_parameter_size(std::size_t actual, std::uint64_t dimensions,
                                    const char* label) {
    const auto dimension_size = detail::checked_dimension_size(dimensions);
    const auto expected = detail::checked_product(dimension_size, dimension_size, label);
    if (actual != expected) {
        throw std::invalid_argument(label);
    }
}

BooleanStats boolean_stats_from_dense_counts(const DenseCounts& counts, std::uint64_t dimensions) {
    BooleanStats stats;
    stats.dimensions = dimensions;
    stats.true_true = counts.intersection;
    stats.true_false = counts.a - counts.intersection;
    stats.false_true = counts.b - counts.intersection;
    return stats;
}

detail::NumericStats numeric_stats_from_binary_counts(const DenseCounts& counts,
                                                      std::uint64_t dimensions) {
    detail::NumericStats stats;
    stats.dimensions = dimensions;
    stats.l1 = static_cast<double>(counts.xor_count);
    stats.squared_l2 = static_cast<double>(counts.xor_count);
    stats.max_abs = counts.xor_count == 0 ? 0.0 : 1.0;
    stats.unequal = static_cast<double>(counts.xor_count);
    stats.canberra = static_cast<double>(counts.xor_count);
    stats.sum_abs = static_cast<double>(counts.a + counts.b);
    return stats;
}

BooleanStats boolean_stats_from_sparse_count_stats(const SparseCountStats& stats,
                                                   std::size_t a_size, std::size_t b_size,
                                                   std::uint64_t dimensions) {
    BooleanStats output;
    output.dimensions = dimensions;
    output.true_true = stats.bool_intersection;
    output.true_false = static_cast<std::uint64_t>(a_size) - stats.bool_intersection;
    output.false_true = static_cast<std::uint64_t>(b_size) - stats.bool_intersection;
    return output;
}

detail::NumericStats numeric_stats_from_sparse_count_stats(const SparseCountStats& stats,
                                                           std::uint64_t dimensions) {
    detail::NumericStats output;
    output.dimensions = dimensions;
    output.l1 = stats.l1;
    output.squared_l2 = stats.squared_l2;
    output.max_abs = stats.max_abs;
    output.unequal = stats.unequal;
    output.canberra = stats.canberra;
    output.sum_abs = stats.a + stats.b;
    return output;
}

double evaluate_boolean_metric(const BooleanStats& stats, const Metric& metric) {
    const auto n = static_cast<double>(stats.dimensions);
    const auto ntt = static_cast<double>(stats.true_true);
    const auto nne = static_cast<double>(stats.Unequal());
    const auto nnz = static_cast<double>(stats.Nonzero());

    switch (metric.Name()) {
        case MetricName::JACCARD:
            return detail::zero_safe_divide(nne, nnz);
        case MetricName::MATCHING:
            return detail::zero_safe_divide(nne, n);
        case MetricName::DICE:
            return detail::zero_safe_divide(nne, ntt + nnz);
        case MetricName::KULSINSKI:
            return (nne + n - ntt) / (nne + n);
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::SOKAL_MICHENER:
            return 2.0 * nne / (n + nne);
        case MetricName::RUSSELL_RAO:
            return (n - ntt) / n;
        case MetricName::SOKAL_SNEATH:
            return detail::zero_safe_divide(nne, nne + 0.5 * ntt);
        case MetricName::TANIMOTO:
            return detail::zero_safe_divide(ntt, nnz);
        case MetricName::TVERSKY:
            return detail::zero_safe_divide(
                ntt, ntt + metric.Alpha() * static_cast<double>(stats.true_false) +
                         metric.Beta() * static_cast<double>(stats.false_true));
        default:
            break;
    }

    throw std::invalid_argument("Metric is not valid for boolean fingerprint comparison.");
}

double evaluate_minkowski(const std::vector<Difference>& differences,
                          const detail::NumericStats& stats, const Metric& metric) {
    if (metric.Weights().empty()) {
        if (metric.P() == 1.0) {
            return stats.l1;
        }
        if (metric.P() == 2.0) {
            return std::sqrt(stats.squared_l2);
        }

        double sum = 0.0;
        for (const auto& difference : differences) {
            sum += std::pow(std::abs(difference.value), metric.P());
        }
        return std::pow(sum, 1.0 / metric.P());
    }

    detail::validate_parameter_size(
        metric.Weights().size(), stats.dimensions,
        "Minkowski weights length must match fingerprint dimensionality.");
    double sum = 0.0;
    for (const auto& difference : differences) {
        sum += metric.Weights()[detail::checked_dimension_size(difference.index)] *
               std::pow(std::abs(difference.value), metric.P());
    }
    return std::pow(sum, 1.0 / metric.P());
}

double evaluate_standardized_euclidean(const std::vector<Difference>& differences,
                                       std::uint64_t dimensions, const Metric& metric) {
    detail::validate_parameter_size(
        metric.Variances().size(), dimensions,
        "Standardized Euclidean variances length must match fingerprint dimensionality.");

    std::vector<double> dense_differences(metric.Variances().size(), 0.0);
    for (const auto& difference : differences) {
        dense_differences[detail::checked_dimension_size(difference.index)] = difference.value;
    }

    double sum = 0.0;
    for (std::size_t index = 0; index < dense_differences.size(); ++index) {
        sum += dense_differences[index] * dense_differences[index] / metric.Variances()[index];
    }
    return std::sqrt(sum);
}

double evaluate_mahalanobis(const std::vector<Difference>& differences, std::uint64_t dimensions,
                            const Metric& metric) {
    validate_square_parameter_size(metric.InverseCovariance().size(), dimensions,
                                   "Mahalanobis inverse covariance must be a square matrix "
                                   "matching fingerprint dimensionality.");

    const auto dimension_size = detail::checked_dimension_size(dimensions);
    double sum = 0.0;
    for (const auto& left : differences) {
        const auto left_index = detail::checked_dimension_size(left.index);
        for (const auto& right : differences) {
            const auto right_index = detail::checked_dimension_size(right.index);
            sum += left.value *
                   metric.InverseCovariance()[left_index * dimension_size + right_index] *
                   right.value;
        }
    }

    // A negative quadratic form proves the matrix is not positive semidefinite, and taking its
    // square root would report that as a silent NaN. Testing the form rather than the spectrum
    // keeps this O(1) per pair; an eigendecomposition costs seconds at fingerprint widths. The
    // cost is that a non-semidefinite matrix the data never probes still goes unreported.
    // A NaN sum compares false here, so genuine NaN propagation is left intact.
    if (sum < 0.0) {
        throw std::invalid_argument(
            "Mahalanobis inverse covariance must be positive semidefinite.");
    }
    return std::sqrt(sum);
}

double evaluate_haversine(double a_latitude, double a_longitude, double b_latitude,
                          double b_longitude) {
    const auto latitude_delta = 0.5 * (a_latitude - b_latitude);
    const auto longitude_delta = 0.5 * (a_longitude - b_longitude);
    const auto term = std::sin(latitude_delta) * std::sin(latitude_delta) +
                      std::cos(a_latitude) * std::cos(b_latitude) * std::sin(longitude_delta) *
                          std::sin(longitude_delta);
    return 2.0 * std::asin(std::sqrt(term));
}

double evaluate_metric_with_differences(const std::vector<Difference>& differences,
                                        const detail::NumericStats& stats, const Metric& metric) {
    switch (metric.Name()) {
        case MetricName::MINKOWSKI:
            return evaluate_minkowski(differences, stats, metric);
        case MetricName::STANDARDIZED_EUCLIDEAN:
            return evaluate_standardized_euclidean(differences, stats.dimensions, metric);
        case MetricName::MAHALANOBIS:
            return evaluate_mahalanobis(differences, stats.dimensions, metric);
        default:
            break;
    }

    return detail::evaluate_numeric_metric(stats, metric);
}

bool is_descriptor_boolean_metric(const Metric& metric) {
    switch (metric.Name()) {
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return true;
        default:
            break;
    }
    return false;
}

void reject_invalid_descriptor_metric(const Metric& metric) {
    switch (metric.Name()) {
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
        case MetricName::HAVERSINE:
            throw std::invalid_argument("Metric is not valid for descriptor comparison.");
        default:
            break;
    }
}

void add_descriptor_dimension(DescriptorMetricData& data, double a_value, double b_value,
                              std::uint64_t true_true, std::uint64_t true_false,
                              std::uint64_t false_true, std::uint64_t boolean_dimensions) {
    const auto difference = a_value - b_value;
    const auto abs_difference = std::abs(difference);
    const auto dimension = data.numeric_stats.dimensions;

    data.boolean_stats.dimensions += boolean_dimensions;
    data.boolean_stats.true_true += true_true;
    data.boolean_stats.true_false += true_false;
    data.boolean_stats.false_true += false_true;

    ++data.numeric_stats.dimensions;
    data.numeric_stats.l1 += abs_difference;
    data.numeric_stats.squared_l2 += difference * difference;
    data.numeric_stats.max_abs = std::max(data.numeric_stats.max_abs, abs_difference);
    if (difference != 0.0) {
        data.numeric_stats.unequal += 1.0;
        data.differences.push_back({dimension, difference});
    }
    if (a_value != 0.0 || b_value != 0.0) {
        data.numeric_stats.canberra += abs_difference / (std::abs(a_value) + std::abs(b_value));
    }
    data.numeric_stats.sum_abs += std::abs(a_value) + std::abs(b_value);
}

void add_count_overlap_descriptor_dimension(DescriptorMetricData& data, std::uint32_t a_count,
                                            std::uint32_t b_count,
                                            descriptor::ComparisonMode mode) {
    const auto a_value =
        mode == descriptor::ComparisonMode::PRESENCE && a_count != 0u ? 1u : a_count;
    const auto b_value =
        mode == descriptor::ComparisonMode::PRESENCE && b_count != 0u ? 1u : b_count;
    const auto overlap = std::min(a_value, b_value);
    add_descriptor_dimension(data, static_cast<double>(a_value), static_cast<double>(b_value),
                             overlap, a_value - overlap, b_value - overlap,
                             std::max(a_value, b_value));
}

void add_exact_count_descriptor_dimension(DescriptorMetricData& data, double a_value,
                                          double b_value) {
    const auto true_true = a_value != 0.0 && b_value != 0.0 ? 1u : 0u;
    const auto true_false = a_value != 0.0 && b_value == 0.0 ? 1u : 0u;
    const auto false_true = a_value == 0.0 && b_value != 0.0 ? 1u : 0u;
    add_descriptor_dimension(data, a_value, b_value, true_true, true_false, false_true, 1u);
}

template <typename Key>
DescriptorMetricData collect_descriptor_count_overlap_data(
    const std::vector<Key>& a_keys, const std::vector<std::uint32_t>& a_counts, std::size_t a_begin,
    std::size_t a_end, const std::vector<Key>& b_keys, const std::vector<std::uint32_t>& b_counts,
    std::size_t b_begin, std::size_t b_end, descriptor::ComparisonMode mode) {
    DescriptorMetricData data;
    data.differences.reserve((a_end - a_begin) + (b_end - b_begin));

    std::size_t a_row = a_begin;
    std::size_t b_row = b_begin;
    while (a_row < a_end || b_row < b_end) {
        if (b_row == b_end || (a_row < a_end && a_keys[a_row] < b_keys[b_row])) {
            add_count_overlap_descriptor_dimension(data, a_counts[a_row], 0u, mode);
            ++a_row;
        } else if (a_row == a_end || b_keys[b_row] < a_keys[a_row]) {
            add_count_overlap_descriptor_dimension(data, 0u, b_counts[b_row], mode);
            ++b_row;
        } else {
            add_count_overlap_descriptor_dimension(data, a_counts[a_row], b_counts[b_row], mode);
            ++a_row;
            ++b_row;
        }
    }
    return data;
}

template <typename Key>
DescriptorMetricData collect_descriptor_count_overlap_data(
    const std::vector<Key>& a_keys, const std::vector<std::uint32_t>& a_counts,
    const std::vector<Key>& b_keys, const std::vector<std::uint32_t>& b_counts,
    descriptor::ComparisonMode mode) {
    return collect_descriptor_count_overlap_data(a_keys, a_counts, 0, a_keys.size(), b_keys,
                                                 b_counts, 0, b_keys.size(), mode);
}

template <typename Key>
DescriptorMetricData collect_descriptor_exact_count_data(const std::vector<Key>& a_keys,
                                                         const std::vector<std::uint32_t>& a_counts,
                                                         std::size_t a_begin, std::size_t a_end,
                                                         const std::vector<Key>& b_keys,
                                                         const std::vector<std::uint32_t>& b_counts,
                                                         std::size_t b_begin, std::size_t b_end) {
    DescriptorMetricData data;
    data.differences.reserve((a_end - a_begin) + (b_end - b_begin));

    std::size_t a_row = a_begin;
    std::size_t b_row = b_begin;
    while (a_row < a_end || b_row < b_end) {
        if (b_row == b_end || (a_row < a_end && a_keys[a_row] < b_keys[b_row])) {
            add_exact_count_descriptor_dimension(data, 1.0, 0.0);
            ++a_row;
        } else if (a_row == a_end || b_keys[b_row] < a_keys[a_row]) {
            add_exact_count_descriptor_dimension(data, 0.0, 1.0);
            ++b_row;
        } else {
            if (a_counts[a_row] == b_counts[b_row]) {
                add_exact_count_descriptor_dimension(data, 1.0, 1.0);
            } else {
                add_exact_count_descriptor_dimension(data, 1.0, 0.0);
                add_exact_count_descriptor_dimension(data, 0.0, 1.0);
            }
            ++a_row;
            ++b_row;
        }
    }
    return data;
}

template <typename Key>
DescriptorMetricData collect_descriptor_exact_count_data(
    const std::vector<Key>& a_keys, const std::vector<std::uint32_t>& a_counts,
    const std::vector<Key>& b_keys, const std::vector<std::uint32_t>& b_counts) {
    return collect_descriptor_exact_count_data(a_keys, a_counts, 0, a_keys.size(), b_keys, b_counts,
                                               0, b_keys.size());
}

template <typename Key>
DescriptorMetricData collect_descriptor_data(
    const std::vector<Key>& a_keys, const std::vector<std::uint32_t>& a_counts, std::size_t a_begin,
    std::size_t a_end, const std::vector<Key>& b_keys, const std::vector<std::uint32_t>& b_counts,
    std::size_t b_begin, std::size_t b_end, descriptor::ComparisonMode mode) {
    if (mode == descriptor::ComparisonMode::EXACT_COUNT) {
        return collect_descriptor_exact_count_data(a_keys, a_counts, a_begin, a_end, b_keys,
                                                   b_counts, b_begin, b_end);
    }
    return collect_descriptor_count_overlap_data(a_keys, a_counts, a_begin, a_end, b_keys, b_counts,
                                                 b_begin, b_end, mode);
}

template <typename Key>
DescriptorMetricData collect_descriptor_data(const std::vector<Key>& a_keys,
                                             const std::vector<std::uint32_t>& a_counts,
                                             const std::vector<Key>& b_keys,
                                             const std::vector<std::uint32_t>& b_counts,
                                             descriptor::ComparisonMode mode) {
    if (mode == descriptor::ComparisonMode::EXACT_COUNT) {
        return collect_descriptor_exact_count_data(a_keys, a_counts, b_keys, b_counts);
    }
    return collect_descriptor_count_overlap_data(a_keys, a_counts, b_keys, b_counts, mode);
}

DescriptorMetricData collect_descriptor_data(const descriptor::Row& a, const descriptor::Row& b,
                                             descriptor::ComparisonMode mode) {
    switch (a.ValueType()) {
        case descriptor::ValueType::INTEGER:
            return collect_descriptor_data(a.IntegerKeys(), a.Counts(), b.IntegerKeys(), b.Counts(),
                                           mode);
        case descriptor::ValueType::FLOAT:
            return collect_descriptor_data(a.FloatKeys(), a.Counts(), b.FloatKeys(), b.Counts(),
                                           mode);
        case descriptor::ValueType::STRING:
            return collect_descriptor_data(a.StringKeys(), a.Counts(), b.StringKeys(), b.Counts(),
                                           mode);
    }
    throw std::invalid_argument("Unsupported descriptor value type.");
}

std::size_t checked_descriptor_offset(std::uint64_t offset) {
    if (offset > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
        throw std::invalid_argument("Descriptor batch row offset is too large.");
    }
    return static_cast<std::size_t>(offset);
}

struct DescriptorRowBounds {
    std::size_t begin = 0;
    std::size_t end = 0;
};

DescriptorRowBounds descriptor_row_bounds(const descriptor::Batch& batch, std::size_t row) {
    return {
        checked_descriptor_offset(batch.RowOffset(row)),
        checked_descriptor_offset(batch.RowOffset(row + 1)),
    };
}

double evaluate_descriptor_metric(const DescriptorMetricData& data, const Metric& metric) {
    reject_invalid_descriptor_metric(metric);
    if (is_descriptor_boolean_metric(metric)) {
        return evaluate_boolean_metric(data.boolean_stats, metric);
    }
    if (metric.Name() == MetricName::MINKOWSKI) {
        return evaluate_minkowski(data.differences, data.numeric_stats, metric);
    }
    return detail::evaluate_numeric_metric(data.numeric_stats, metric);
}

template <typename Key>
double evaluate_descriptor_row_metric(const std::vector<Key>& a_keys,
                                      const std::vector<std::uint32_t>& a_counts,
                                      DescriptorRowBounds a_bounds, const std::vector<Key>& b_keys,
                                      const std::vector<std::uint32_t>& b_counts,
                                      DescriptorRowBounds b_bounds, const Metric& metric,
                                      descriptor::ComparisonMode mode) {
    return evaluate_descriptor_metric(
        collect_descriptor_data(a_keys, a_counts, a_bounds.begin, a_bounds.end, b_keys, b_counts,
                                b_bounds.begin, b_bounds.end, mode),
        metric);
}

double evaluate_descriptor_batch_row_metric(const descriptor::Row& query,
                                            const descriptor::Batch& library, std::size_t row,
                                            const Metric& metric, descriptor::ComparisonMode mode) {
    const auto row_bounds = descriptor_row_bounds(library, row);
    switch (query.ValueType()) {
        case descriptor::ValueType::INTEGER:
            return evaluate_descriptor_row_metric(query.IntegerKeys(), query.Counts(),
                                                  {0, query.Size()}, library.IntegerKeys(),
                                                  library.Counts(), row_bounds, metric, mode);
        case descriptor::ValueType::FLOAT:
            return evaluate_descriptor_row_metric(query.FloatKeys(), query.Counts(),
                                                  {0, query.Size()}, library.FloatKeys(),
                                                  library.Counts(), row_bounds, metric, mode);
        case descriptor::ValueType::STRING:
            return evaluate_descriptor_row_metric(query.StringKeys(), query.Counts(),
                                                  {0, query.Size()}, library.StringKeys(),
                                                  library.Counts(), row_bounds, metric, mode);
    }
    throw std::invalid_argument("Unsupported descriptor value type.");
}

double evaluate_descriptor_batch_row_metric(const descriptor::Batch& a, std::size_t row_a,
                                            const descriptor::Batch& b, std::size_t row_b,
                                            const Metric& metric, descriptor::ComparisonMode mode) {
    const auto a_bounds = descriptor_row_bounds(a, row_a);
    const auto b_bounds = descriptor_row_bounds(b, row_b);
    switch (a.ValueType()) {
        case descriptor::ValueType::INTEGER:
            return evaluate_descriptor_row_metric(a.IntegerKeys(), a.Counts(), a_bounds,
                                                  b.IntegerKeys(), b.Counts(), b_bounds, metric,
                                                  mode);
        case descriptor::ValueType::FLOAT:
            return evaluate_descriptor_row_metric(a.FloatKeys(), a.Counts(), a_bounds,
                                                  b.FloatKeys(), b.Counts(), b_bounds, metric,
                                                  mode);
        case descriptor::ValueType::STRING:
            return evaluate_descriptor_row_metric(a.StringKeys(), a.Counts(), a_bounds,
                                                  b.StringKeys(), b.Counts(), b_bounds, metric,
                                                  mode);
    }
    throw std::invalid_argument("Unsupported descriptor value type.");
}

DenseCounts count_dense_pair(const std::uint64_t* a_words, const std::uint64_t* b_words,
                             std::size_t word_count, std::uint64_t a_popcount,
                             std::uint64_t b_popcount) {
    DenseCounts counts;
    counts.a = a_popcount;
    counts.b = b_popcount;

    for (std::size_t i = 0; i < word_count; ++i) {
        const auto aw = a_words[i];
        const auto bw = b_words[i];
        counts.intersection += count_bits(aw & bw);
        counts.xor_count += count_bits(aw ^ bw);
    }
    return counts;
}

bool dense_bit_at(const fingerprint::Fingerprint& fingerprint, std::uint64_t index) {
    const auto word_index = detail::checked_dimension_size(index / 64u);
    const auto bit_index = static_cast<unsigned int>(index % 64u);
    return ((fingerprint.Words()[word_index] >> bit_index) & 1u) != 0u;
}

bool dense_row_bit_at(const std::uint64_t* words, std::uint64_t index) {
    const auto word_index = detail::checked_dimension_size(index / 64u);
    const auto bit_index = static_cast<unsigned int>(index % 64u);
    return ((words[word_index] >> bit_index) & 1u) != 0u;
}

std::vector<Difference> collect_dense_binary_row_differences(const std::uint64_t* a_words,
                                                             const std::uint64_t* b_words,
                                                             std::uint64_t dimensions,
                                                             std::uint64_t reserve_size) {
    std::vector<Difference> differences;
    differences.reserve(detail::checked_dimension_size(reserve_size));
    for (std::uint64_t index = 0; index < dimensions; ++index) {
        const auto a_value = dense_row_bit_at(a_words, index) ? 1.0 : 0.0;
        const auto b_value = dense_row_bit_at(b_words, index) ? 1.0 : 0.0;
        if (a_value != b_value) {
            differences.push_back({index, a_value - b_value});
        }
    }
    return differences;
}

std::vector<Difference> collect_dense_binary_differences(const fingerprint::Fingerprint& a,
                                                         const fingerprint::Fingerprint& b) {
    return collect_dense_binary_row_differences(a.WordData(), b.WordData(), a.SizeBits(),
                                                a.CountOnBits() + b.CountOnBits());
}

double dense_binary_value_at(const fingerprint::Fingerprint& fingerprint, std::uint64_t index) {
    return dense_bit_at(fingerprint, index) ? 1.0 : 0.0;
}

double dense_binary_row_value_at(const std::uint64_t* words, std::uint64_t index) {
    return dense_row_bit_at(words, index) ? 1.0 : 0.0;
}

// The count kernels are templates over the index type of the rows, or over the
// fingerprint and batch types, so the 32-bit and 64-bit types share one body. The
// public overloads choose the types.
template <typename Index>
SparseCountStats count_sparse_rows(const Index* a_indices, const std::uint32_t* a_counts,
                                   std::size_t a_size, const Index* b_indices,
                                   const std::uint32_t* b_counts, std::size_t b_size) {
    SparseCountStats stats;
    double a_square = 0.0;
    double b_square = 0.0;
    std::size_t a_row = 0;
    std::size_t b_row = 0;

    while (a_row < a_size || b_row < b_size) {
        if (b_row == b_size || (a_row < a_size && a_indices[a_row] < b_indices[b_row])) {
            const auto a_count = static_cast<double>(a_counts[a_row]);
            stats.a += a_count;
            stats.union_count += a_count;
            stats.l1 += a_count;
            stats.squared_l2 += a_count * a_count;
            stats.max_abs = std::max(stats.max_abs, a_count);
            stats.unequal += 1.0;
            stats.canberra += 1.0;
            a_square += a_count * a_count;
            ++a_row;
        } else if (a_row == a_size || b_indices[b_row] < a_indices[a_row]) {
            const auto b_count = static_cast<double>(b_counts[b_row]);
            stats.b += b_count;
            stats.union_count += b_count;
            stats.l1 += b_count;
            stats.squared_l2 += b_count * b_count;
            stats.max_abs = std::max(stats.max_abs, b_count);
            stats.unequal += 1.0;
            stats.canberra += 1.0;
            b_square += b_count * b_count;
            ++b_row;
        } else {
            const auto a_count = static_cast<double>(a_counts[a_row]);
            const auto b_count = static_cast<double>(b_counts[b_row]);
            const auto difference = a_count > b_count ? a_count - b_count : b_count - a_count;
            stats.a += a_count;
            stats.b += b_count;
            stats.overlap += a_count < b_count ? a_count : b_count;
            stats.union_count += a_count > b_count ? a_count : b_count;
            stats.dot += a_count * b_count;
            stats.l1 += difference;
            stats.squared_l2 += difference * difference;
            stats.max_abs = std::max(stats.max_abs, difference);
            if (difference != 0.0) {
                stats.unequal += 1.0;
            }
            stats.canberra += difference / (a_count + b_count);
            ++stats.bool_intersection;
            a_square += a_count * a_count;
            b_square += b_count * b_count;
            ++a_row;
            ++b_row;
        }
    }

    stats.square_product = a_square * b_square;
    return stats;
}

template <typename CountFingerprint>
SparseCountStats count_sparse_pair(const CountFingerprint& a, const CountFingerprint& b) {
    return count_sparse_rows(a.IndexData(), a.CountData(), a.NonzeroCount(), b.IndexData(),
                             b.CountData(), b.NonzeroCount());
}

DenseCounts count_sparse_binary_rows(const std::uint32_t* a_indices, std::size_t a_size,
                                     const std::uint32_t* b_indices, std::size_t b_size) {
    DenseCounts counts;
    counts.a = static_cast<std::uint64_t>(a_size);
    counts.b = static_cast<std::uint64_t>(b_size);

    std::size_t a_row = 0;
    std::size_t b_row = 0;
    while (a_row < a_size && b_row < b_size) {
        if (a_indices[a_row] < b_indices[b_row]) {
            ++a_row;
        } else if (b_indices[b_row] < a_indices[a_row]) {
            ++b_row;
        } else {
            ++counts.intersection;
            ++a_row;
            ++b_row;
        }
    }

    counts.xor_count = counts.a + counts.b - 2u * counts.intersection;
    return counts;
}

DenseCounts count_sparse_binary_pair(const fingerprint::SparseFingerprint& a,
                                     const fingerprint::SparseFingerprint& b) {
    return count_sparse_binary_rows(a.IndexData(), a.CountOnBits(), b.IndexData(), b.CountOnBits());
}

std::vector<Difference> collect_sparse_binary_row_differences(const std::uint32_t* a_indices,
                                                              std::size_t a_size,
                                                              const std::uint32_t* b_indices,
                                                              std::size_t b_size);

template <typename Index>
std::vector<Difference> collect_sparse_count_row_differences(
    const Index* a_indices, const std::uint32_t* a_counts, std::size_t a_size,
    const Index* b_indices, const std::uint32_t* b_counts, std::size_t b_size);

std::vector<Difference> collect_sparse_binary_differences(const fingerprint::SparseFingerprint& a,
                                                          const fingerprint::SparseFingerprint& b) {
    return collect_sparse_binary_row_differences(a.IndexData(), a.CountOnBits(), b.IndexData(),
                                                 b.CountOnBits());
}

std::vector<Difference> collect_sparse_binary_row_differences(const std::uint32_t* a_indices,
                                                              std::size_t a_size,
                                                              const std::uint32_t* b_indices,
                                                              std::size_t b_size) {
    std::vector<Difference> differences;
    differences.reserve(a_size + b_size);
    std::size_t a_row = 0;
    std::size_t b_row = 0;
    while (a_row < a_size || b_row < b_size) {
        if (b_row == b_size || (a_row < a_size && a_indices[a_row] < b_indices[b_row])) {
            differences.push_back({a_indices[a_row], 1.0});
            ++a_row;
        } else if (a_row == a_size || b_indices[b_row] < a_indices[a_row]) {
            differences.push_back({b_indices[b_row], -1.0});
            ++b_row;
        } else {
            ++a_row;
            ++b_row;
        }
    }
    return differences;
}

template <typename CountFingerprint>
std::vector<Difference> collect_sparse_count_differences(const CountFingerprint& a,
                                                         const CountFingerprint& b) {
    return collect_sparse_count_row_differences(a.IndexData(), a.CountData(), a.NonzeroCount(),
                                                b.IndexData(), b.CountData(), b.NonzeroCount());
}

template <typename Index>
std::vector<Difference> collect_sparse_count_row_differences(
    const Index* a_indices, const std::uint32_t* a_counts, std::size_t a_size,
    const Index* b_indices, const std::uint32_t* b_counts, std::size_t b_size) {
    std::vector<Difference> differences;
    differences.reserve(a_size + b_size);
    std::size_t a_row = 0;
    std::size_t b_row = 0;
    while (a_row < a_size || b_row < b_size) {
        if (b_row == b_size || (a_row < a_size && a_indices[a_row] < b_indices[b_row])) {
            differences.push_back({a_indices[a_row], static_cast<double>(a_counts[a_row])});
            ++a_row;
        } else if (a_row == a_size || b_indices[b_row] < a_indices[a_row]) {
            differences.push_back({b_indices[b_row], -static_cast<double>(b_counts[b_row])});
            ++b_row;
        } else {
            const auto difference =
                static_cast<double>(a_counts[a_row]) - static_cast<double>(b_counts[b_row]);
            if (difference != 0.0) {
                differences.push_back({a_indices[a_row], difference});
            }
            ++a_row;
            ++b_row;
        }
    }
    return differences;
}

double sparse_binary_value_at(const fingerprint::SparseFingerprint& fingerprint,
                              std::uint64_t index) {
    const auto& indices = fingerprint.Indices();
    return std::binary_search(indices.begin(), indices.end(), static_cast<std::uint32_t>(index))
               ? 1.0
               : 0.0;
}

double sparse_binary_row_value_at(const std::uint32_t* indices, std::size_t size,
                                  std::uint64_t index) {
    return std::binary_search(indices, indices + size, static_cast<std::uint32_t>(index)) ? 1.0
                                                                                          : 0.0;
}

template <typename CountFingerprint>
double sparse_count_value_at(const CountFingerprint& fingerprint, std::uint64_t index) {
    const auto& indices = fingerprint.Indices();
    using Index = typename std::decay_t<decltype(indices)>::value_type;
    const auto found = std::lower_bound(indices.begin(), indices.end(), static_cast<Index>(index));
    if (found == indices.end() || *found != index) {
        return 0.0;
    }
    return static_cast<double>(
        fingerprint.Count(static_cast<std::size_t>(found - indices.begin())));
}

template <typename Index>
double sparse_count_row_value_at(const Index* indices, const std::uint32_t* counts,
                                 std::size_t size, std::uint64_t index) {
    const auto found = std::lower_bound(indices, indices + size, static_cast<Index>(index));
    if (found == indices + size || *found != index) {
        return 0.0;
    }
    return static_cast<double>(counts[found - indices]);
}

double evaluate_dense_binary_row_metric(const std::uint64_t* a_words, const std::uint64_t* b_words,
                                        std::size_t word_count, std::uint64_t a_popcount,
                                        std::uint64_t b_popcount, std::uint64_t dimensions,
                                        const Metric& metric) {
    const auto counts = count_dense_pair(a_words, b_words, word_count, a_popcount, b_popcount);
    switch (metric.Name()) {
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return evaluate_boolean_metric(boolean_stats_from_dense_counts(counts, dimensions),
                                           metric);
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::BRAY_CURTIS:
            return detail::evaluate_numeric_metric(
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::MINKOWSKI:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
            return evaluate_metric_with_differences(
                collect_dense_binary_row_differences(a_words, b_words, dimensions,
                                                     a_popcount + b_popcount),
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::HAVERSINE:
            if (dimensions != 2u) {
                throw std::invalid_argument(
                    "Haversine distance requires two-dimensional fingerprints.");
            }
            return evaluate_haversine(
                dense_binary_row_value_at(a_words, 0), dense_binary_row_value_at(a_words, 1),
                dense_binary_row_value_at(b_words, 0), dense_binary_row_value_at(b_words, 1));
    }

    throw std::invalid_argument("Unsupported fingerprint metric.");
}

double evaluate_sparse_binary_row_metric(const std::uint32_t* a_indices, std::size_t a_size,
                                         const std::uint32_t* b_indices, std::size_t b_size,
                                         std::uint64_t dimensions, const Metric& metric) {
    const auto counts = count_sparse_binary_rows(a_indices, a_size, b_indices, b_size);
    switch (metric.Name()) {
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return evaluate_boolean_metric(boolean_stats_from_dense_counts(counts, dimensions),
                                           metric);
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::BRAY_CURTIS:
            return detail::evaluate_numeric_metric(
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::MINKOWSKI:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
            return evaluate_metric_with_differences(
                collect_sparse_binary_row_differences(a_indices, a_size, b_indices, b_size),
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::HAVERSINE:
            if (dimensions != 2u) {
                throw std::invalid_argument(
                    "Haversine distance requires two-dimensional fingerprints.");
            }
            return evaluate_haversine(sparse_binary_row_value_at(a_indices, a_size, 0),
                                      sparse_binary_row_value_at(a_indices, a_size, 1),
                                      sparse_binary_row_value_at(b_indices, b_size, 0),
                                      sparse_binary_row_value_at(b_indices, b_size, 1));
    }

    throw std::invalid_argument("Unsupported fingerprint metric.");
}

template <typename Index>
double evaluate_sparse_count_row_metric(const Index* a_indices, const std::uint32_t* a_counts,
                                        std::size_t a_size, const Index* b_indices,
                                        const std::uint32_t* b_counts, std::size_t b_size,
                                        std::uint64_t dimensions, const Metric& metric) {
    const auto stats = count_sparse_rows(a_indices, a_counts, a_size, b_indices, b_counts, b_size);
    switch (metric.Name()) {
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return evaluate_boolean_metric(
                boolean_stats_from_sparse_count_stats(stats, a_size, b_size, dimensions), metric);
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::BRAY_CURTIS:
            return detail::evaluate_numeric_metric(
                numeric_stats_from_sparse_count_stats(stats, dimensions), metric);
        case MetricName::MINKOWSKI:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
            return evaluate_metric_with_differences(
                collect_sparse_count_row_differences(a_indices, a_counts, a_size, b_indices,
                                                     b_counts, b_size),
                numeric_stats_from_sparse_count_stats(stats, dimensions), metric);
        case MetricName::HAVERSINE:
            if (dimensions != 2u) {
                throw std::invalid_argument(
                    "Haversine distance requires two-dimensional fingerprints.");
            }
            return evaluate_haversine(sparse_count_row_value_at(a_indices, a_counts, a_size, 0),
                                      sparse_count_row_value_at(a_indices, a_counts, a_size, 1),
                                      sparse_count_row_value_at(b_indices, b_counts, b_size, 0),
                                      sparse_count_row_value_at(b_indices, b_counts, b_size, 1));
    }

    throw std::invalid_argument("Unsupported fingerprint metric.");
}

double evaluate_dense_binary_metric(const fingerprint::Fingerprint& a,
                                    const fingerprint::Fingerprint& b, const DenseCounts& counts,
                                    const Metric& metric) {
    const auto dimensions = a.SizeBits();
    switch (metric.Name()) {
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return evaluate_boolean_metric(boolean_stats_from_dense_counts(counts, dimensions),
                                           metric);
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::BRAY_CURTIS:
            return detail::evaluate_numeric_metric(
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::MINKOWSKI:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
            return evaluate_metric_with_differences(
                collect_dense_binary_differences(a, b),
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::HAVERSINE:
            if (dimensions != 2u) {
                throw std::invalid_argument(
                    "Haversine distance requires two-dimensional fingerprints.");
            }
            return evaluate_haversine(dense_binary_value_at(a, 0), dense_binary_value_at(a, 1),
                                      dense_binary_value_at(b, 0), dense_binary_value_at(b, 1));
    }

    throw std::invalid_argument("Unsupported fingerprint metric.");
}

double evaluate_sparse_binary_metric(const fingerprint::SparseFingerprint& a,
                                     const fingerprint::SparseFingerprint& b,
                                     const DenseCounts& counts, const Metric& metric) {
    const auto dimensions = a.SizeBits();
    switch (metric.Name()) {
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return evaluate_boolean_metric(boolean_stats_from_dense_counts(counts, dimensions),
                                           metric);
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::BRAY_CURTIS:
            return detail::evaluate_numeric_metric(
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::MINKOWSKI:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
            return evaluate_metric_with_differences(
                collect_sparse_binary_differences(a, b),
                numeric_stats_from_binary_counts(counts, dimensions), metric);
        case MetricName::HAVERSINE:
            if (dimensions != 2u) {
                throw std::invalid_argument(
                    "Haversine distance requires two-dimensional fingerprints.");
            }
            return evaluate_haversine(sparse_binary_value_at(a, 0), sparse_binary_value_at(a, 1),
                                      sparse_binary_value_at(b, 0), sparse_binary_value_at(b, 1));
    }

    throw std::invalid_argument("Unsupported fingerprint metric.");
}

template <typename CountFingerprint>
double evaluate_sparse_count_metric(const CountFingerprint& a, const CountFingerprint& b,
                                    const SparseCountStats& stats, const Metric& metric) {
    const auto dimensions = a.SizeBits();
    switch (metric.Name()) {
        case MetricName::JACCARD:
        case MetricName::MATCHING:
        case MetricName::DICE:
        case MetricName::KULSINSKI:
        case MetricName::ROGERS_TANIMOTO:
        case MetricName::RUSSELL_RAO:
        case MetricName::SOKAL_MICHENER:
        case MetricName::SOKAL_SNEATH:
        case MetricName::TANIMOTO:
        case MetricName::TVERSKY:
            return evaluate_boolean_metric(
                boolean_stats_from_sparse_count_stats(stats, a.NonzeroCount(), b.NonzeroCount(),
                                                      dimensions),
                metric);
        case MetricName::EUCLIDEAN:
        case MetricName::MANHATTAN:
        case MetricName::CHEBYSHEV:
        case MetricName::HAMMING:
        case MetricName::CANBERRA:
        case MetricName::BRAY_CURTIS:
            return detail::evaluate_numeric_metric(
                numeric_stats_from_sparse_count_stats(stats, dimensions), metric);
        case MetricName::MINKOWSKI:
        case MetricName::STANDARDIZED_EUCLIDEAN:
        case MetricName::MAHALANOBIS:
            return evaluate_metric_with_differences(
                collect_sparse_count_differences(a, b),
                numeric_stats_from_sparse_count_stats(stats, dimensions), metric);
        case MetricName::HAVERSINE:
            if (dimensions != 2u) {
                throw std::invalid_argument(
                    "Haversine distance requires two-dimensional fingerprints.");
            }
            return evaluate_haversine(sparse_count_value_at(a, 0), sparse_count_value_at(a, 1),
                                      sparse_count_value_at(b, 0), sparse_count_value_at(b, 1));
    }

    throw std::invalid_argument("Unsupported fingerprint metric.");
}

void validate_fingerprint_batch_compatibility(const fingerprint::Fingerprint& query,
                                              const fingerprint::Batch& library) {
    if (library.Size() == 0) {
        return;
    }
    if (query.Spec() != library.Spec()) {
        throw std::invalid_argument("Fingerprint specification must match batch specification.");
    }
    if (query.WordCount() != library.WordsPerFingerprint()) {
        throw std::invalid_argument("Fingerprint word count must match batch row width.");
    }
}

void validate_batch_compatibility(const fingerprint::Batch& a, const fingerprint::Batch& b) {
    if (a.Size() == 0 || b.Size() == 0) {
        return;
    }
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Batch fingerprint specifications must match.");
    }
    if (a.WordsPerFingerprint() != b.WordsPerFingerprint()) {
        throw std::invalid_argument("Batch row widths must match.");
    }
}

template <typename CountFingerprint, typename CountBatch>
void validate_count_fingerprint_batch_compatibility(const CountFingerprint& query,
                                                    const CountBatch& library) {
    if (library.Size() == 0) {
        return;
    }
    if (query.Spec() != library.Spec()) {
        throw std::invalid_argument(
            "Count fingerprint specification must match batch specification.");
    }
}

void validate_sparse_fingerprint_batch_compatibility(const fingerprint::SparseFingerprint& query,
                                                     const fingerprint::SparseBatch& library) {
    if (library.Size() == 0) {
        return;
    }
    if (query.Spec() != library.Spec()) {
        throw std::invalid_argument(
            "Sparse fingerprint specification must match batch specification.");
    }
}

template <typename CountBatch>
void validate_count_batch_compatibility(const CountBatch& a, const CountBatch& b) {
    if (a.Size() == 0 || b.Size() == 0) {
        return;
    }
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Count batch fingerprint specifications must match.");
    }
}

void validate_sparse_batch_compatibility(const fingerprint::SparseBatch& a,
                                         const fingerprint::SparseBatch& b) {
    if (a.Size() == 0 || b.Size() == 0) {
        return;
    }
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Sparse batch fingerprint specifications must match.");
    }
}

void validate_descriptor_batch_compatibility(const descriptor::Row& query,
                                             const descriptor::Batch& library) {
    if (library.Size() == 0) {
        return;
    }
    if (query.Spec() != library.Spec()) {
        throw std::invalid_argument("Descriptor specification must match batch specification.");
    }
    if (query.ValueType() != library.ValueType()) {
        throw std::invalid_argument("Descriptor value type must match batch value type.");
    }
}

void validate_descriptor_batch_compatibility(const descriptor::Batch& a,
                                             const descriptor::Batch& b) {
    if (a.Size() == 0 || b.Size() == 0) {
        return;
    }
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Descriptor batch specifications must match.");
    }
    if (a.ValueType() != b.ValueType()) {
        throw std::invalid_argument("Descriptor batch value types must match.");
    }
}

template <typename CountFingerprint>
double compare_counts(const CountFingerprint& a, const CountFingerprint& b, const Metric& metric) {
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Count fingerprint specifications must match for comparison.");
    }

    return evaluate_sparse_count_metric(a, b, count_sparse_pair(a, b), metric);
}

template <typename CountFingerprint, typename CountBatch>
void compare_counts_into(const CountFingerprint& query, const CountBatch& library,
                         const Metric& metric, double* output, std::size_t output_length,
                         const KernelOptions& options) {
    detail::validate_output(output, output_length, library.Size());
    validate_count_fingerprint_batch_compatibility(query, library);

    const auto* query_indices = query.IndexData();
    const auto* query_counts = query.CountData();
    const auto query_size = query.NonzeroCount();
    const auto dimensions = query.SizeBits();
    chem::detail::ParallelFor(0, library.Size(), options.chunk_size, options.num_threads,
                              [&](std::size_t begin, std::size_t end) {
                                  for (std::size_t row = begin; row < end; ++row) {
                                      output[row] = evaluate_sparse_count_row_metric(
                                          query_indices, query_counts, query_size,
                                          library.RowIndices(row), library.RowCounts(row),
                                          library.RowEntryCount(row), dimensions, metric);
                                  }
                              });
}

template <typename CountBatch>
void cdist_counts_into(const CountBatch& a, const CountBatch& b, const Metric& metric,
                       double* output, std::size_t output_length, const KernelOptions& options) {
    const auto expected_length =
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large.");
    detail::validate_output(output, output_length, expected_length);
    validate_count_batch_compatibility(a, b);

    const auto b_size = b.Size();
    const auto dimensions = a.SizeBits();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            auto row_a = begin / b_size;
            auto row_b = begin % b_size;
            std::size_t cached_row_a = std::numeric_limits<std::size_t>::max();
            decltype(a.RowIndices(0)) a_indices = nullptr;
            const std::uint32_t* a_counts = nullptr;
            std::size_t a_count = 0;

            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                if (row_a != cached_row_a) {
                    cached_row_a = row_a;
                    a_indices = a.RowIndices(row_a);
                    a_counts = a.RowCounts(row_a);
                    a_count = a.RowEntryCount(row_a);
                }
                output[output_index] = evaluate_sparse_count_row_metric(
                    a_indices, a_counts, a_count, b.RowIndices(row_b), b.RowCounts(row_b),
                    b.RowEntryCount(row_b), dimensions, metric);

                ++row_b;
                if (row_b == b_size) {
                    row_b = 0;
                    ++row_a;
                }
            }
        });
}

template <typename CountBatch>
void pdist_counts_into(const CountBatch& batch, const Metric& metric, double* output,
                       std::size_t output_length, const KernelOptions& options) {
    metric.ValidateForPDist();
    const auto expected_length = detail::condensed_size(batch.Size());
    detail::validate_output(output, output_length, expected_length);

    const auto batch_size = batch.Size();
    const auto dimensions = batch.SizeBits();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            std::size_t row_a = 0;
            std::size_t row_b = 0;
            detail::condensed_pair_from_index(begin, batch_size, row_a, row_b);

            std::size_t cached_row_a = std::numeric_limits<std::size_t>::max();
            decltype(batch.RowIndices(0)) a_indices = nullptr;
            const std::uint32_t* a_counts = nullptr;
            std::size_t a_count = 0;

            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                if (row_a != cached_row_a) {
                    cached_row_a = row_a;
                    a_indices = batch.RowIndices(row_a);
                    a_counts = batch.RowCounts(row_a);
                    a_count = batch.RowEntryCount(row_a);
                }
                output[output_index] = evaluate_sparse_count_row_metric(
                    a_indices, a_counts, a_count, batch.RowIndices(row_b), batch.RowCounts(row_b),
                    batch.RowEntryCount(row_b), dimensions, metric);

                ++row_b;
                if (row_b == batch_size) {
                    ++row_a;
                    row_b = row_a + 1;
                }
            }
        });
}

} // namespace

double compare(const fingerprint::Fingerprint& a, const fingerprint::Fingerprint& b,
               const Metric& metric) {
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Fingerprint specifications must match for comparison.");
    }

    if (a.WordCount() != b.WordCount()) {
        throw std::invalid_argument("Fingerprint word counts must match for comparison.");
    }

    const auto& a_words = a.Words();
    const auto& b_words = b.Words();
    const auto counts = count_dense_pair(a_words.data(), b_words.data(), a_words.size(),
                                         a.CountOnBits(), b.CountOnBits());
    return evaluate_dense_binary_metric(a, b, counts, metric);
}

double compare(const fingerprint::CountFingerprint& a, const fingerprint::CountFingerprint& b,
               const Metric& metric) {
    return compare_counts(a, b, metric);
}

double compare(const fingerprint::CountFingerprint64& a, const fingerprint::CountFingerprint64& b,
               const Metric& metric) {
    return compare_counts(a, b, metric);
}

double compare(const fingerprint::SparseFingerprint& a, const fingerprint::SparseFingerprint& b,
               const Metric& metric) {
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Sparse fingerprint specifications must match for comparison.");
    }

    return evaluate_sparse_binary_metric(a, b, count_sparse_binary_pair(a, b), metric);
}

double compare(const descriptor::Row& a, const descriptor::Row& b, const Metric& metric,
               descriptor::ComparisonMode mode) {
    if (a.Spec() != b.Spec()) {
        throw std::invalid_argument("Descriptor specifications must match for comparison.");
    }
    if (a.ValueType() != b.ValueType()) {
        throw std::invalid_argument("Descriptor value types must match for comparison.");
    }

    return evaluate_descriptor_metric(collect_descriptor_data(a, b, mode), metric);
}

std::vector<double> compare(const descriptor::Row& query, const descriptor::Batch& library,
                            const Metric& metric, descriptor::ComparisonMode mode,
                            const KernelOptions& options) {
    std::vector<double> output(library.Size(), 0.0);
    detail::compare_into(query, library, metric, mode, output.data(), output.size(), options);
    return output;
}

void detail::compare_into(const descriptor::Row& query, const descriptor::Batch& library,
                          const Metric& metric, descriptor::ComparisonMode mode, double* output,
                          std::size_t output_length, const KernelOptions& options) {
    detail::validate_output(output, output_length, library.Size());
    validate_descriptor_batch_compatibility(query, library);

    chem::detail::ParallelFor(0, library.Size(), options.chunk_size, options.num_threads,
                              [&](std::size_t begin, std::size_t end) {
                                  for (std::size_t row = begin; row < end; ++row) {
                                      output[row] = evaluate_descriptor_batch_row_metric(
                                          query, library, row, metric, mode);
                                  }
                              });
}

std::vector<double> compare(const fingerprint::SparseFingerprint& query,
                            const fingerprint::SparseBatch& library, const Metric& metric,
                            const KernelOptions& options) {
    std::vector<double> output(library.Size(), 0.0);
    detail::compare_into(query, library, metric, output.data(), output.size(), options);
    return output;
}

void detail::compare_into(const fingerprint::SparseFingerprint& query,
                          const fingerprint::SparseBatch& library, const Metric& metric,
                          double* output, std::size_t output_length, const KernelOptions& options) {
    detail::validate_output(output, output_length, library.Size());
    validate_sparse_fingerprint_batch_compatibility(query, library);

    const auto* query_indices = query.IndexData();
    const auto query_size = query.CountOnBits();
    const auto dimensions = query.SizeBits();
    chem::detail::ParallelFor(0, library.Size(), options.chunk_size, options.num_threads,
                              [&](std::size_t begin, std::size_t end) {
                                  for (std::size_t row = begin; row < end; ++row) {
                                      output[row] = evaluate_sparse_binary_row_metric(
                                          query_indices, query_size, library.RowIndices(row),
                                          library.RowEntryCount(row), dimensions, metric);
                                  }
                              });
}

std::vector<double> compare(const fingerprint::CountFingerprint& query,
                            const fingerprint::CountBatch& library, const Metric& metric,
                            const KernelOptions& options) {
    std::vector<double> output(library.Size(), 0.0);
    detail::compare_into(query, library, metric, output.data(), output.size(), options);
    return output;
}

std::vector<double> compare(const fingerprint::CountFingerprint64& query,
                            const fingerprint::CountBatch64& library, const Metric& metric,
                            const KernelOptions& options) {
    std::vector<double> output(library.Size(), 0.0);
    detail::compare_into(query, library, metric, output.data(), output.size(), options);
    return output;
}

void detail::compare_into(const fingerprint::CountFingerprint& query,
                          const fingerprint::CountBatch& library, const Metric& metric,
                          double* output, std::size_t output_length, const KernelOptions& options) {
    compare_counts_into(query, library, metric, output, output_length, options);
}

void detail::compare_into(const fingerprint::CountFingerprint64& query,
                          const fingerprint::CountBatch64& library, const Metric& metric,
                          double* output, std::size_t output_length, const KernelOptions& options) {
    compare_counts_into(query, library, metric, output, output_length, options);
}

std::vector<double> compare(const fingerprint::Fingerprint& query,
                            const fingerprint::Batch& library, const Metric& metric,
                            const KernelOptions& options) {
    std::vector<double> output(library.Size(), 0.0);
    detail::compare_into(query, library, metric, output.data(), output.size(), options);
    return output;
}

void detail::compare_into(const fingerprint::Fingerprint& query, const fingerprint::Batch& library,
                          const Metric& metric, double* output, std::size_t output_length,
                          const KernelOptions& options) {
    detail::validate_output(output, output_length, library.Size());
    validate_fingerprint_batch_compatibility(query, library);

    const auto& query_words = query.Words();
    const auto query_popcount = query.CountOnBits();
    const auto word_count = query.WordCount();
    const auto dimensions = query.SizeBits();
    chem::detail::ParallelFor(0, library.Size(), options.chunk_size, options.num_threads,
                              [&](std::size_t begin, std::size_t end) {
                                  for (std::size_t row = begin; row < end; ++row) {
                                      output[row] = evaluate_dense_binary_row_metric(
                                          query_words.data(), library.RowWords(row), word_count,
                                          query_popcount, library.PopCount(row), dimensions,
                                          metric);
                                  }
                              });
}

std::vector<double> cdist(const fingerprint::Batch& a, const fingerprint::Batch& b,
                          const Metric& metric, const KernelOptions& options) {
    std::vector<double> output(
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large."), 0.0);
    detail::cdist_into(a, b, metric, output.data(), output.size(), options);
    return output;
}

void detail::cdist_into(const fingerprint::Batch& a, const fingerprint::Batch& b,
                        const Metric& metric, double* output, std::size_t output_length,
                        const KernelOptions& options) {
    const auto expected_length =
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large.");
    detail::validate_output(output, output_length, expected_length);
    validate_batch_compatibility(a, b);

    const auto word_count = a.WordsPerFingerprint();
    const auto b_size = b.Size();
    const auto dimensions = a.SizeBits();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            auto row_a = begin / b_size;
            auto row_b = begin % b_size;
            std::size_t cached_row_a = std::numeric_limits<std::size_t>::max();
            const std::uint64_t* a_words = nullptr;
            std::uint32_t a_popcount = 0;

            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                if (row_a != cached_row_a) {
                    cached_row_a = row_a;
                    a_words = a.RowWords(row_a);
                    a_popcount = a.PopCount(row_a);
                }
                output[output_index] = evaluate_dense_binary_row_metric(
                    a_words, b.RowWords(row_b), word_count, a_popcount, b.PopCount(row_b),
                    dimensions, metric);

                ++row_b;
                if (row_b == b_size) {
                    row_b = 0;
                    ++row_a;
                }
            }
        });
}

std::vector<double> cdist(const fingerprint::CountBatch& a, const fingerprint::CountBatch& b,
                          const Metric& metric, const KernelOptions& options) {
    std::vector<double> output(
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large."), 0.0);
    detail::cdist_into(a, b, metric, output.data(), output.size(), options);
    return output;
}

std::vector<double> cdist(const fingerprint::CountBatch64& a, const fingerprint::CountBatch64& b,
                          const Metric& metric, const KernelOptions& options) {
    std::vector<double> output(
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large."), 0.0);
    detail::cdist_into(a, b, metric, output.data(), output.size(), options);
    return output;
}

void detail::cdist_into(const fingerprint::CountBatch& a, const fingerprint::CountBatch& b,
                        const Metric& metric, double* output, std::size_t output_length,
                        const KernelOptions& options) {
    cdist_counts_into(a, b, metric, output, output_length, options);
}

void detail::cdist_into(const fingerprint::CountBatch64& a, const fingerprint::CountBatch64& b,
                        const Metric& metric, double* output, std::size_t output_length,
                        const KernelOptions& options) {
    cdist_counts_into(a, b, metric, output, output_length, options);
}

std::vector<double> cdist(const fingerprint::SparseBatch& a, const fingerprint::SparseBatch& b,
                          const Metric& metric, const KernelOptions& options) {
    std::vector<double> output(
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large."), 0.0);
    detail::cdist_into(a, b, metric, output.data(), output.size(), options);
    return output;
}

void detail::cdist_into(const fingerprint::SparseBatch& a, const fingerprint::SparseBatch& b,
                        const Metric& metric, double* output, std::size_t output_length,
                        const KernelOptions& options) {
    const auto expected_length =
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large.");
    detail::validate_output(output, output_length, expected_length);
    validate_sparse_batch_compatibility(a, b);

    const auto b_size = b.Size();
    const auto dimensions = a.SizeBits();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            auto row_a = begin / b_size;
            auto row_b = begin % b_size;
            std::size_t cached_row_a = std::numeric_limits<std::size_t>::max();
            const std::uint32_t* a_indices = nullptr;
            std::size_t a_count = 0;

            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                if (row_a != cached_row_a) {
                    cached_row_a = row_a;
                    a_indices = a.RowIndices(row_a);
                    a_count = a.RowEntryCount(row_a);
                }
                output[output_index] =
                    evaluate_sparse_binary_row_metric(a_indices, a_count, b.RowIndices(row_b),
                                                      b.RowEntryCount(row_b), dimensions, metric);

                ++row_b;
                if (row_b == b_size) {
                    row_b = 0;
                    ++row_a;
                }
            }
        });
}

std::vector<double> cdist(const descriptor::Batch& a, const descriptor::Batch& b,
                          const Metric& metric, descriptor::ComparisonMode mode,
                          const KernelOptions& options) {
    std::vector<double> output(
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large."), 0.0);
    detail::cdist_into(a, b, metric, mode, output.data(), output.size(), options);
    return output;
}

void detail::cdist_into(const descriptor::Batch& a, const descriptor::Batch& b,
                        const Metric& metric, descriptor::ComparisonMode mode, double* output,
                        std::size_t output_length, const KernelOptions& options) {
    const auto expected_length =
        detail::checked_product(a.Size(), b.Size(), "CDist output size is too large.");
    detail::validate_output(output, output_length, expected_length);
    validate_descriptor_batch_compatibility(a, b);

    const auto b_size = b.Size();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            auto row_a = begin / b_size;
            auto row_b = begin % b_size;
            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                output[output_index] =
                    evaluate_descriptor_batch_row_metric(a, row_a, b, row_b, metric, mode);

                ++row_b;
                if (row_b == b_size) {
                    row_b = 0;
                    ++row_a;
                }
            }
        });
}

std::vector<double> pdist(const fingerprint::Batch& batch, const Metric& metric,
                          const KernelOptions& options) {
    std::vector<double> output(detail::condensed_size(batch.Size()), 0.0);
    detail::pdist_into(batch, metric, output.data(), output.size(), options);
    return output;
}

void detail::pdist_into(const fingerprint::Batch& batch, const Metric& metric, double* output,
                        std::size_t output_length, const KernelOptions& options) {
    metric.ValidateForPDist();
    const auto expected_length = detail::condensed_size(batch.Size());
    detail::validate_output(output, output_length, expected_length);

    const auto batch_size = batch.Size();
    const auto word_count = batch.WordsPerFingerprint();
    const auto dimensions = batch.SizeBits();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            std::size_t row_a = 0;
            std::size_t row_b = 0;
            detail::condensed_pair_from_index(begin, batch_size, row_a, row_b);

            std::size_t cached_row_a = std::numeric_limits<std::size_t>::max();
            const std::uint64_t* a_words = nullptr;
            std::uint32_t a_popcount = 0;

            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                if (row_a != cached_row_a) {
                    cached_row_a = row_a;
                    a_words = batch.RowWords(row_a);
                    a_popcount = batch.PopCount(row_a);
                }
                output[output_index] = evaluate_dense_binary_row_metric(
                    a_words, batch.RowWords(row_b), word_count, a_popcount, batch.PopCount(row_b),
                    dimensions, metric);

                ++row_b;
                if (row_b == batch_size) {
                    ++row_a;
                    row_b = row_a + 1;
                }
            }
        });
}

std::vector<double> pdist(const fingerprint::CountBatch& batch, const Metric& metric,
                          const KernelOptions& options) {
    std::vector<double> output(detail::condensed_size(batch.Size()), 0.0);
    detail::pdist_into(batch, metric, output.data(), output.size(), options);
    return output;
}

std::vector<double> pdist(const fingerprint::CountBatch64& batch, const Metric& metric,
                          const KernelOptions& options) {
    std::vector<double> output(detail::condensed_size(batch.Size()), 0.0);
    detail::pdist_into(batch, metric, output.data(), output.size(), options);
    return output;
}

void detail::pdist_into(const fingerprint::CountBatch& batch, const Metric& metric, double* output,
                        std::size_t output_length, const KernelOptions& options) {
    pdist_counts_into(batch, metric, output, output_length, options);
}

void detail::pdist_into(const fingerprint::CountBatch64& batch, const Metric& metric,
                        double* output, std::size_t output_length, const KernelOptions& options) {
    pdist_counts_into(batch, metric, output, output_length, options);
}

std::vector<double> pdist(const fingerprint::SparseBatch& batch, const Metric& metric,
                          const KernelOptions& options) {
    std::vector<double> output(detail::condensed_size(batch.Size()), 0.0);
    detail::pdist_into(batch, metric, output.data(), output.size(), options);
    return output;
}

void detail::pdist_into(const fingerprint::SparseBatch& batch, const Metric& metric, double* output,
                        std::size_t output_length, const KernelOptions& options) {
    metric.ValidateForPDist();
    const auto expected_length = detail::condensed_size(batch.Size());
    detail::validate_output(output, output_length, expected_length);

    const auto batch_size = batch.Size();
    const auto dimensions = batch.SizeBits();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            std::size_t row_a = 0;
            std::size_t row_b = 0;
            detail::condensed_pair_from_index(begin, batch_size, row_a, row_b);

            std::size_t cached_row_a = std::numeric_limits<std::size_t>::max();
            const std::uint32_t* a_indices = nullptr;
            std::size_t a_count = 0;

            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                if (row_a != cached_row_a) {
                    cached_row_a = row_a;
                    a_indices = batch.RowIndices(row_a);
                    a_count = batch.RowEntryCount(row_a);
                }
                output[output_index] = evaluate_sparse_binary_row_metric(
                    a_indices, a_count, batch.RowIndices(row_b), batch.RowEntryCount(row_b),
                    dimensions, metric);

                ++row_b;
                if (row_b == batch_size) {
                    ++row_a;
                    row_b = row_a + 1;
                }
            }
        });
}

std::vector<double> pdist(const descriptor::Batch& batch, const Metric& metric,
                          descriptor::ComparisonMode mode, const KernelOptions& options) {
    std::vector<double> output(detail::condensed_size(batch.Size()), 0.0);
    detail::pdist_into(batch, metric, mode, output.data(), output.size(), options);
    return output;
}

void detail::pdist_into(const descriptor::Batch& batch, const Metric& metric,
                        descriptor::ComparisonMode mode, double* output, std::size_t output_length,
                        const KernelOptions& options) {
    metric.ValidateForPDist();
    const auto expected_length = detail::condensed_size(batch.Size());
    detail::validate_output(output, output_length, expected_length);

    const auto batch_size = batch.Size();
    chem::detail::ParallelFor(
        0, expected_length, options.chunk_size, options.num_threads,
        [&](std::size_t begin, std::size_t end) {
            std::size_t row_a = 0;
            std::size_t row_b = 0;
            detail::condensed_pair_from_index(begin, batch_size, row_a, row_b);

            for (std::size_t output_index = begin; output_index < end; ++output_index) {
                output[output_index] =
                    evaluate_descriptor_batch_row_metric(batch, row_a, batch, row_b, metric, mode);

                ++row_b;
                if (row_b == batch_size) {
                    ++row_a;
                    row_b = row_a + 1;
                }
            }
        });
}

void detail::compare_into_address(const fingerprint::Fingerprint& query,
                                  const fingerprint::Batch& library, const Metric& metric,
                                  std::uint64_t output_address, std::size_t output_length,
                                  const KernelOptions& options) {
    detail::compare_into(query, library, metric, detail::address_to_output(output_address),
                         output_length, options);
}

void detail::compare_into_address(const fingerprint::CountFingerprint& query,
                                  const fingerprint::CountBatch& library, const Metric& metric,
                                  std::uint64_t output_address, std::size_t output_length,
                                  const KernelOptions& options) {
    detail::compare_into(query, library, metric, detail::address_to_output(output_address),
                         output_length, options);
}

void detail::compare_into_address(const fingerprint::CountFingerprint64& query,
                                  const fingerprint::CountBatch64& library, const Metric& metric,
                                  std::uint64_t output_address, std::size_t output_length,
                                  const KernelOptions& options) {
    detail::compare_into(query, library, metric, detail::address_to_output(output_address),
                         output_length, options);
}

void detail::compare_into_address(const fingerprint::SparseFingerprint& query,
                                  const fingerprint::SparseBatch& library, const Metric& metric,
                                  std::uint64_t output_address, std::size_t output_length,
                                  const KernelOptions& options) {
    detail::compare_into(query, library, metric, detail::address_to_output(output_address),
                         output_length, options);
}

void detail::compare_into_address(const descriptor::Row& query, const descriptor::Batch& library,
                                  const Metric& metric, descriptor::ComparisonMode mode,
                                  std::uint64_t output_address, std::size_t output_length,
                                  const KernelOptions& options) {
    detail::compare_into(query, library, metric, mode, detail::address_to_output(output_address),
                         output_length, options);
}

void detail::cdist_into_address(const fingerprint::Batch& a, const fingerprint::Batch& b,
                                const Metric& metric, std::uint64_t output_address,
                                std::size_t output_length, const KernelOptions& options) {
    detail::cdist_into(a, b, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::cdist_into_address(const fingerprint::CountBatch& a, const fingerprint::CountBatch& b,
                                const Metric& metric, std::uint64_t output_address,
                                std::size_t output_length, const KernelOptions& options) {
    detail::cdist_into(a, b, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::cdist_into_address(const fingerprint::CountBatch64& a,
                                const fingerprint::CountBatch64& b, const Metric& metric,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& options) {
    detail::cdist_into(a, b, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::cdist_into_address(const fingerprint::SparseBatch& a,
                                const fingerprint::SparseBatch& b, const Metric& metric,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& options) {
    detail::cdist_into(a, b, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::cdist_into_address(const descriptor::Batch& a, const descriptor::Batch& b,
                                const Metric& metric, descriptor::ComparisonMode mode,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& options) {
    detail::cdist_into(a, b, metric, mode, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::pdist_into_address(const fingerprint::Batch& batch, const Metric& metric,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& options) {
    detail::pdist_into(batch, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::pdist_into_address(const fingerprint::CountBatch& batch, const Metric& metric,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& options) {
    detail::pdist_into(batch, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::pdist_into_address(const fingerprint::CountBatch64& batch, const Metric& metric,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& options) {
    detail::pdist_into(batch, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::pdist_into_address(const fingerprint::SparseBatch& batch, const Metric& metric,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& options) {
    detail::pdist_into(batch, metric, detail::address_to_output(output_address), output_length,
                       options);
}

void detail::pdist_into_address(const descriptor::Batch& batch, const Metric& metric,
                                descriptor::ComparisonMode mode, std::uint64_t output_address,
                                std::size_t output_length, const KernelOptions& options) {
    detail::pdist_into(batch, metric, mode, detail::address_to_output(output_address),
                       output_length, options);
}

} // namespace vallis::chem::similarity
