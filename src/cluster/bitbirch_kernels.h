/**
 * @file bitbirch_kernels.h
 * @brief Internal binary fingerprint kernels for BitBirch.
 */

#ifndef VALLIS_CLUSTER_SRC_BITBIRCH_KERNELS_H
#define VALLIS_CLUSTER_SRC_BITBIRCH_KERNELS_H

#include <cstddef>
#include <cstdint>
#include <vector>

#include "vallis/chem/cluster/bitbirch.h"

namespace vallis::chem::cluster::detail {

using BitBirchLinearSum = std::vector<uint32_t>;

void UpdateLinearSumFromWords(BitBirchLinearSum& linear_sum, const uint64_t* words,
                              std::size_t size_bits);

std::vector<uint64_t> BinaryCentroid(const BitBirchLinearSum& linear_sum, std::size_t n_samples);

double TanimotoWords(const uint64_t* lhs_words, uint32_t lhs_popcount, const uint64_t* rhs_words,
                     uint32_t rhs_popcount, std::size_t words_per_fingerprint);

double TanimotoPackedVectors(const std::vector<uint64_t>& lhs_words, uint32_t lhs_popcount,
                             const std::vector<uint64_t>& rhs_words, uint32_t rhs_popcount);

uint32_t PopCountWords(const std::vector<uint64_t>& words);

double JaccardTanimotoISim(const BitBirchLinearSum& linear_sum, std::size_t n_objects);

bool AcceptBitBirchMerge(BitBirchMergeCriterion criterion, double threshold, double tolerance,
                         const BitBirchLinearSum& new_linear_sum,
                         const std::vector<uint64_t>& new_centroid, std::size_t new_n,
                         const BitBirchLinearSum& old_linear_sum,
                         const BitBirchLinearSum& nominee_linear_sum, std::size_t old_n,
                         std::size_t nominee_n);

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_BITBIRCH_KERNELS_H
