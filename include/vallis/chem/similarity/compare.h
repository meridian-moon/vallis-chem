#ifndef VALLIS_SIMILARITY_COMPARE_H
#define VALLIS_SIMILARITY_COMPARE_H

#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/count_batch64.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/sparse.h"
#include "vallis/chem/fingerprint/sparse_batch.h"
#include "vallis/chem/similarity/descriptor_compare.h"
#include "vallis/chem/similarity/kernel_options.h"
#include "vallis/chem/similarity/metric.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace vallis::chem::similarity {

/// \brief Compare two dense binary fingerprints with the requested metric.
///
/// Fingerprint specifications must compare exactly equal, including provenance
/// metadata. This intentionally matches batch admission rules for dense-binary
/// milestone 1.
///
/// \param a First fingerprint.
/// \param b Second fingerprint.
/// \param metric Metric configuration.
/// \returns Similarity or distance according to metric.Type().
/// \throws std::invalid_argument: When fingerprint specifications or storage
///     widths differ.
double compare(const fingerprint::Fingerprint& a, const fingerprint::Fingerprint& b,
               const Metric& metric);

/// \brief Compare two sparse counted fingerprints with the requested metric.
///
/// Tanimoto, Jaccard, Dice, and Tversky use weighted count overlap semantics
/// compatible with RDKit count fingerprints. Cosine uses weighted dot-product
/// semantics and Manhattan uses L1 count distance.
///
/// \param a First counted fingerprint.
/// \param b Second counted fingerprint.
/// \param metric Metric configuration.
/// \returns Similarity or distance according to metric.Type().
/// \throws std::invalid_argument: When fingerprint specifications differ.
double compare(const fingerprint::CountFingerprint& a, const fingerprint::CountFingerprint& b,
               const Metric& metric);

/// \brief Compare two sparse counted fingerprints with 64-bit indices.
///
/// The metrics and their semantics are those of the \c CountFingerprint overload.
///
/// \throws std::invalid_argument: When fingerprint specifications differ.
double compare(const fingerprint::CountFingerprint64& a, const fingerprint::CountFingerprint64& b,
               const Metric& metric);

/// \brief Compare two sparse binary fingerprints with the requested metric.
///
/// Tanimoto, Jaccard, Dice, Cosine, Tversky, and Manhattan use binary set
/// semantics over sorted sparse on-bit identifiers.
///
/// \param a First sparse binary fingerprint.
/// \param b Second sparse binary fingerprint.
/// \param metric Metric configuration.
/// \returns Similarity or distance according to metric.Type().
/// \throws std::invalid_argument: When fingerprint specifications differ.
double compare(const fingerprint::SparseFingerprint& a, const fingerprint::SparseFingerprint& b,
               const Metric& metric);

/// \brief Compare two scalar descriptor sets with the requested metric.
///
/// Descriptor specifications must compare exactly equal. Count-overlap mode
/// evaluates count-aware descriptor overlap by default, presence mode collapses
/// counts to binary key presence, and exact-count mode treats each key/count
/// pair as its own binary feature.
///
/// \param a First descriptor set.
/// \param b Second descriptor set.
/// \param metric Metric configuration.
/// \param mode Descriptor count interpretation mode.
/// \returns Similarity or distance according to metric.Type().
/// \throws std::invalid_argument: When descriptor specifications differ or the
///     metric is not valid for descriptor comparison.
double compare(const descriptor::Row& a, const descriptor::Row& b, const Metric& metric,
               descriptor::ComparisonMode mode = descriptor::ComparisonMode::COUNT_OVERLAP);

/// \brief Compare one descriptor query against each row in a descriptor batch.
std::vector<double> compare(
    const descriptor::Row& query, const descriptor::Batch& library, const Metric& metric,
    descriptor::ComparisonMode mode = descriptor::ComparisonMode::COUNT_OVERLAP,
    const KernelOptions& options = {});

/// \brief Compare one sparse binary query fingerprint against each row in a sparse batch.
std::vector<double> compare(const fingerprint::SparseFingerprint& query,
                            const fingerprint::SparseBatch& library, const Metric& metric,
                            const KernelOptions& options = {});

/// \brief Compare one counted query fingerprint against each row in a counted batch.
std::vector<double> compare(const fingerprint::CountFingerprint& query,
                            const fingerprint::CountBatch& library, const Metric& metric,
                            const KernelOptions& options = {});

/// \brief Compare one 64-bit counted query fingerprint against each row in a 64-bit counted batch.
std::vector<double> compare(const fingerprint::CountFingerprint64& query,
                            const fingerprint::CountBatch64& library, const Metric& metric,
                            const KernelOptions& options = {});

/// \brief Compare one query fingerprint against each row in a dense batch.
std::vector<double> compare(const fingerprint::Fingerprint& query,
                            const fingerprint::Batch& library, const Metric& metric,
                            const KernelOptions& options = {});

/// \brief Compute row-major cross-distance/comparison values for two batches.
std::vector<double> cdist(const fingerprint::Batch& a, const fingerprint::Batch& b,
                          const Metric& metric, const KernelOptions& options = {});

/// \brief Compute row-major cross-distance/comparison values for counted batches.
std::vector<double> cdist(const fingerprint::CountBatch& a, const fingerprint::CountBatch& b,
                          const Metric& metric, const KernelOptions& options = {});

/// \brief Compute row-major cross-distance/comparison values for 64-bit counted batches.
std::vector<double> cdist(const fingerprint::CountBatch64& a, const fingerprint::CountBatch64& b,
                          const Metric& metric, const KernelOptions& options = {});

/// \brief Compute row-major cross-distance/comparison values for sparse binary batches.
std::vector<double> cdist(const fingerprint::SparseBatch& a, const fingerprint::SparseBatch& b,
                          const Metric& metric, const KernelOptions& options = {});

/// \brief Compute row-major cross-distance/comparison values for descriptor batches.
std::vector<double> cdist(
    const descriptor::Batch& a, const descriptor::Batch& b, const Metric& metric,
    descriptor::ComparisonMode mode = descriptor::ComparisonMode::COUNT_OVERLAP,
    const KernelOptions& options = {});

/// \brief Compute SciPy-compatible condensed pairwise values for one batch.
std::vector<double> pdist(const fingerprint::Batch& batch, const Metric& metric,
                          const KernelOptions& options = {});

/// \brief Compute SciPy-compatible condensed pairwise values for one counted batch.
std::vector<double> pdist(const fingerprint::CountBatch& batch, const Metric& metric,
                          const KernelOptions& options = {});

/// \brief Compute SciPy-compatible condensed pairwise values for one 64-bit counted batch.
std::vector<double> pdist(const fingerprint::CountBatch64& batch, const Metric& metric,
                          const KernelOptions& options = {});

/// \brief Compute SciPy-compatible condensed pairwise values for one sparse binary batch.
std::vector<double> pdist(const fingerprint::SparseBatch& batch, const Metric& metric,
                          const KernelOptions& options = {});

/// \brief Compute SciPy-compatible condensed pairwise values for one descriptor batch.
std::vector<double> pdist(
    const descriptor::Batch& batch, const Metric& metric,
    descriptor::ComparisonMode mode = descriptor::ComparisonMode::COUNT_OVERLAP,
    const KernelOptions& options = {});

namespace detail {

/// \brief Fill output with one descriptor query-to-batch comparison per row.
void compare_into(const descriptor::Row& query, const descriptor::Batch& library,
                  const Metric& metric, descriptor::ComparisonMode mode, double* output,
                  std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with one sparse binary query-to-batch comparison per row.
void compare_into(const fingerprint::SparseFingerprint& query,
                  const fingerprint::SparseBatch& library, const Metric& metric, double* output,
                  std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with one counted query-to-batch comparison per row.
void compare_into(const fingerprint::CountFingerprint& query,
                  const fingerprint::CountBatch& library, const Metric& metric, double* output,
                  std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with one 64-bit counted query-to-batch comparison per row.
void compare_into(const fingerprint::CountFingerprint64& query,
                  const fingerprint::CountBatch64& library, const Metric& metric, double* output,
                  std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with one query-to-batch comparison value per batch row.
///
/// \throws std::invalid_argument: When output_length is not library.Size(), or
///     when output is null for non-empty output.
void compare_into(const fingerprint::Fingerprint& query, const fingerprint::Batch& library,
                  const Metric& metric, double* output, std::size_t output_length,
                  const KernelOptions& options = {});

/// \brief Fill output with row-major cross-distance/comparison values.
void cdist_into(const fingerprint::Batch& a, const fingerprint::Batch& b, const Metric& metric,
                double* output, std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with row-major counted cross-distance/comparison values.
void cdist_into(const fingerprint::CountBatch& a, const fingerprint::CountBatch& b,
                const Metric& metric, double* output, std::size_t output_length,
                const KernelOptions& options = {});

/// \brief Fill output with row-major 64-bit counted cross-distance/comparison values.
void cdist_into(const fingerprint::CountBatch64& a, const fingerprint::CountBatch64& b,
                const Metric& metric, double* output, std::size_t output_length,
                const KernelOptions& options = {});

/// \brief Fill output with row-major sparse binary cross-distance/comparison values.
void cdist_into(const fingerprint::SparseBatch& a, const fingerprint::SparseBatch& b,
                const Metric& metric, double* output, std::size_t output_length,
                const KernelOptions& options = {});

/// \brief Fill output with row-major descriptor cross-distance/comparison values.
void cdist_into(const descriptor::Batch& a, const descriptor::Batch& b, const Metric& metric,
                descriptor::ComparisonMode mode, double* output, std::size_t output_length,
                const KernelOptions& options = {});

/// \brief Fill output with SciPy-compatible condensed pairwise values.
void pdist_into(const fingerprint::Batch& batch, const Metric& metric, double* output,
                std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with SciPy-compatible counted pairwise values.
void pdist_into(const fingerprint::CountBatch& batch, const Metric& metric, double* output,
                std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with SciPy-compatible 64-bit counted pairwise values.
void pdist_into(const fingerprint::CountBatch64& batch, const Metric& metric, double* output,
                std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with SciPy-compatible sparse binary pairwise values.
void pdist_into(const fingerprint::SparseBatch& batch, const Metric& metric, double* output,
                std::size_t output_length, const KernelOptions& options = {});

/// \brief Fill output with SciPy-compatible descriptor pairwise values.
void pdist_into(const descriptor::Batch& batch, const Metric& metric,
                descriptor::ComparisonMode mode, double* output, std::size_t output_length,
                const KernelOptions& options = {});

/// \cond VALLIS_SIMILARITY_BINDING_DETAIL
/// \brief Address-based query-to-batch output helper for Python bindings.
void compare_into_address(const fingerprint::Fingerprint& query, const fingerprint::Batch& library,
                          const Metric& metric, std::uint64_t output_address,
                          std::size_t output_length, const KernelOptions& options = {});

/// \brief Address-based counted query-to-batch output helper for Python bindings.
void compare_into_address(const fingerprint::CountFingerprint& query,
                          const fingerprint::CountBatch& library, const Metric& metric,
                          std::uint64_t output_address, std::size_t output_length,
                          const KernelOptions& options = {});

/// \brief Address-based 64-bit counted query-to-batch output helper for Python bindings.
void compare_into_address(const fingerprint::CountFingerprint64& query,
                          const fingerprint::CountBatch64& library, const Metric& metric,
                          std::uint64_t output_address, std::size_t output_length,
                          const KernelOptions& options = {});

/// \brief Address-based sparse binary query-to-batch output helper for Python bindings.
void compare_into_address(const fingerprint::SparseFingerprint& query,
                          const fingerprint::SparseBatch& library, const Metric& metric,
                          std::uint64_t output_address, std::size_t output_length,
                          const KernelOptions& options = {});

/// \brief Address-based descriptor query-to-batch output helper for Python bindings.
void compare_into_address(const descriptor::Row& query, const descriptor::Batch& library,
                          const Metric& metric, descriptor::ComparisonMode mode,
                          std::uint64_t output_address, std::size_t output_length,
                          const KernelOptions& options = {});

/// \brief Address-based cdist output helper for Python bindings.
void cdist_into_address(const fingerprint::Batch& a, const fingerprint::Batch& b,
                        const Metric& metric, std::uint64_t output_address,
                        std::size_t output_length, const KernelOptions& options = {});

/// \brief Address-based counted cdist output helper for Python bindings.
void cdist_into_address(const fingerprint::CountBatch& a, const fingerprint::CountBatch& b,
                        const Metric& metric, std::uint64_t output_address,
                        std::size_t output_length, const KernelOptions& options = {});

/// \brief Address-based 64-bit counted cdist output helper for Python bindings.
void cdist_into_address(const fingerprint::CountBatch64& a, const fingerprint::CountBatch64& b,
                        const Metric& metric, std::uint64_t output_address,
                        std::size_t output_length, const KernelOptions& options = {});

/// \brief Address-based sparse binary cdist output helper for Python bindings.
void cdist_into_address(const fingerprint::SparseBatch& a, const fingerprint::SparseBatch& b,
                        const Metric& metric, std::uint64_t output_address,
                        std::size_t output_length, const KernelOptions& options = {});

/// \brief Address-based descriptor cdist output helper for Python bindings.
void cdist_into_address(const descriptor::Batch& a, const descriptor::Batch& b,
                        const Metric& metric, descriptor::ComparisonMode mode,
                        std::uint64_t output_address, std::size_t output_length,
                        const KernelOptions& options = {});

/// \brief Address-based pdist output helper for Python bindings.
void pdist_into_address(const fingerprint::Batch& batch, const Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const KernelOptions& options = {});

/// \brief Address-based counted pdist output helper for Python bindings.
void pdist_into_address(const fingerprint::CountBatch& batch, const Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const KernelOptions& options = {});

/// \brief Address-based 64-bit counted pdist output helper for Python bindings.
void pdist_into_address(const fingerprint::CountBatch64& batch, const Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const KernelOptions& options = {});

/// \brief Address-based sparse binary pdist output helper for Python bindings.
void pdist_into_address(const fingerprint::SparseBatch& batch, const Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const KernelOptions& options = {});

/// \brief Address-based descriptor pdist output helper for Python bindings.
void pdist_into_address(const descriptor::Batch& batch, const Metric& metric,
                        descriptor::ComparisonMode mode, std::uint64_t output_address,
                        std::size_t output_length, const KernelOptions& options = {});
/// \endcond

} // namespace detail

} // namespace vallis::chem::similarity

#endif // VALLIS_SIMILARITY_COMPARE_H
