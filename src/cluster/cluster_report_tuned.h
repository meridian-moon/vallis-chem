/**
 * @file cluster_report_tuned.h
 * @brief report with its memory budgets exposed for tests.
 */

#ifndef VALLIS_CLUSTER_SRC_CLUSTER_REPORT_TUNED_H
#define VALLIS_CLUSTER_SRC_CLUSTER_REPORT_TUNED_H

#include <cstddef>
#include <functional>

#include "exact_median.h"
#include "report_distance_source.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster::detail {

/**
 * @brief Budgets the report engine normally fixes at 2^20.
 *
 * Both budgets only bite above a million pairs, far beyond what a unit test
 * can afford, so tests shrink them to drive the radix median route and the
 * block cap on small inputs. The public entry points pass the defaults.
 */
struct ReportTuning {
    std::size_t median_direct_budget = MEDIAN_DIRECT_BUDGET;
    std::size_t fill_block_distances = FILL_BLOCK_DISTANCES;
    std::function<void(std::size_t, std::size_t)> on_block;
};

Report cluster_report_tuned(const Result& result, const distance::StorageBackend& storage,
                            const ReportOptions& options, const ReportTuning& tuning);

Report cluster_report_tuned(const Result& result, distance::Comparison& comparison,
                            const ReportOptions& options, const ReportTuning& tuning);

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_CLUSTER_REPORT_TUNED_H
