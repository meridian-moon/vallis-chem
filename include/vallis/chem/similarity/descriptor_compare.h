#ifndef VALLIS_SIMILARITY_DESCRIPTOR_COMPARE_H
#define VALLIS_SIMILARITY_DESCRIPTOR_COMPARE_H

#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/selection.h"
#include "vallis/chem/similarity/kernel_options.h"
#include "vallis/chem/similarity/metric.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace vallis::chem::similarity {

/// \brief Policy for descriptor dimensions missing from either compared row.
///
/// A dimension is missing for a pair when either row's validity mask marks it absent. The
/// two policies differ only in what happens then; a pair with nothing missing is computed
/// identically under both.
///
/// Missing is a property of the validity mask, never of the value. A present value that happens
/// to be NaN is not missing under either policy, and neither policy drops it: the distance is
/// NaN, for every metric. This is a real case rather than a defensive one -- RDKit's BCUT2D
/// columns are emitted as NaN whenever an element has no Gasteiger parameters -- so a caller who
/// wants such a value skipped must clear its validity bit. \c descriptor::column_statistics follows
/// the same rule: a present NaN makes that column's mean, variance, minimum, and maximum all NaN.
/// \c Metric::Hamming is the one exception on the comparison side, and only incidentally: it
/// counts inequality, and NaN compares unequal to everything including itself, so a present NaN
/// contributes a mismatch. That matches scipy.
enum class MissingPolicy {
    /// \brief Any dimension missing from either row yields NaN for that pair. Default.
    PROPAGATE,

    /// \brief Drop the missing dimension for that pair, then rescale so the result stays
    ///        comparable with a pair that used every dimension.
    ///
    /// The rescale multiplies the accumulator by the total weight mass over the used weight
    /// mass, where the total weight mass is the sum of weights for all columns and the used
    /// weight mass is the sum of weights for columns present in both rows. For unweighted
    /// metrics, each column has weight 1, so this reduces to the total column count over the
    /// number of dimensions present in both rows. It applies to Euclidean, Manhattan, Canberra,
    /// and Minkowski, whose accumulators grow with the number of dimensions summed. Chebyshev,
    /// Hamming, and BrayCurtis are left alone because none of them varies with how many
    /// dimensions survived: Chebyshev is a maximum, Hamming already divides by the number of
    /// dimensions actually used, and BrayCurtis is a ratio of two sums of the same degree, so
    /// a common factor would cancel out of it anyway.
    ///
    /// The pair is NaN when no dimension is present in both rows, or when at least one
    /// dimension was dropped and the used weight mass is zero, because there is nothing to
    /// rescale from.
    IGNORE_MISSING,
};

/// \brief Column selection and missing-value policy for numeric descriptor comparison.
///
/// This struct has no default constructor: \c descriptor::Selection is only constructible
/// through its static factories, so \c NumericOptions must be aggregate-initialized,
/// for example <tt>{descriptor::Selection::Names({"MW"}), MissingPolicy::IGNORE_MISSING}</tt>.
struct NumericOptions {
    descriptor::Selection columns; ///< Scalar Bool, Int, or Float columns, in selection order.
    MissingPolicy missing = MissingPolicy::PROPAGATE;
};

/// \brief Condensed pairwise distances over a dense numeric descriptor matrix.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param values Row-major \p rows x \p columns buffer of descriptor values.
/// \param validity Row-major \p rows x \p columns presence mask, or \c nullptr when every
///        value in this matrix is present.
/// \param rows Row count.
/// \param columns Column count. Every output entry is NaN when the column count is zero, unless
///        the metric's own parameters are rejected first.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param missing Missing-value policy.
/// \param kernel Threading options.
/// \return \c rows * (rows - 1) / 2 distances in condensed upper-triangular order.
/// \throws std::invalid_argument: When the metric is not valid for numeric comparison; when
///        weighted Minkowski weights length does not match \p columns; when \p missing is
///        \c Ignore for Standardized Euclidean or Mahalanobis; when \p columns is too large to
///        square; when the Standardized Euclidean variance count does not match \p columns or a
///        variance is not finite and strictly positive; when the Mahalanobis inverse covariance
///        is not square in \p columns or has a non-finite entry; or when the Mahalanobis inverse
///        covariance is not positive semidefinite.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
std::vector<double> pdist_numeric(const double* values, const std::uint8_t* validity,
                                  std::size_t rows, std::size_t columns, const Metric& metric,
                                  MissingPolicy missing = MissingPolicy::PROPAGATE,
                                  const KernelOptions& kernel = {});

/// \brief Rectangular distances between two dense numeric descriptor matrices.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param a_values Row-major \p a_rows x \p columns buffer of descriptor values.
/// \param a_validity Row-major \p a_rows x \p columns presence mask, or \c nullptr when every
///        value in this matrix is present. The two validity masks are independent; a mask for
///        one matrix and \c nullptr for the other is ordinary usage, not an error.
/// \param a_rows Row count for the first matrix.
/// \param b_values Row-major \p b_rows x \p columns buffer of descriptor values.
/// \param b_validity Row-major \p b_rows x \p columns presence mask, or \c nullptr when every
///        value in this matrix is present. See \p a_validity for the independence contract.
/// \param b_rows Row count for the second matrix.
/// \param columns Column count. Every output entry is NaN when the column count is zero, unless
///        the metric's own parameters are rejected first.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param missing Missing-value policy.
/// \param kernel Threading options.
/// \return \c a_rows * \c b_rows distances in row-major order.
/// \throws std::invalid_argument: When the metric is not valid for numeric comparison; when
///        weighted Minkowski weights length does not match \p columns; when \p missing is
///        \c Ignore for Standardized Euclidean or Mahalanobis; when \p columns is too large to
///        square; when the Standardized Euclidean variance count does not match \p columns or a
///        variance is not finite and strictly positive; when the Mahalanobis inverse covariance
///        is not square in \p columns or has a non-finite entry; or when the Mahalanobis inverse
///        covariance is not positive semidefinite.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
std::vector<double> cdist_numeric(const double* a_values, const std::uint8_t* a_validity,
                                  std::size_t a_rows, const double* b_values,
                                  const std::uint8_t* b_validity, std::size_t b_rows,
                                  std::size_t columns, const Metric& metric,
                                  MissingPolicy missing = MissingPolicy::PROPAGATE,
                                  const KernelOptions& kernel = {});

/// \brief Condensed pairwise distances over selected numeric columns of a descriptor batch.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param batch Descriptor batch with a schema.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param options Column selection and missing-value policy.
/// \param kernel Threading options.
/// \return \c batch.Size() * (batch.Size() - 1) / 2 distances in condensed upper-triangular order.
///        Every output entry is NaN when the selected column count is zero, unless the metric's
///        own parameters are rejected first.
/// \throws std::invalid_argument: When the batch is not schema-backed; when a selected column is
///        not a numeric scalar; when the metric is not valid for numeric comparison; when
///        weighted Minkowski weights length does not match the selected column count; when the
///        missing-value policy is \c Ignore for Standardized Euclidean or Mahalanobis; when the
///        selected column count is too large to square; when the Standardized Euclidean variance
///        count does not match the selected column count or a variance is not finite and strictly
///        positive; when the Mahalanobis inverse covariance is not square in the selected column
///        count or has a non-finite entry; or when the Mahalanobis inverse covariance is not
///        positive semidefinite.
/// \throws std::out_of_range: When the selection contains an unresolvable column name or an index
///        past the schema's column count.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
std::vector<double> pdist(const descriptor::Batch& batch, const Metric& metric,
                          const NumericOptions& options, const KernelOptions& kernel = {});

/// \brief Row-major cross distances over selected numeric columns of two descriptor batches.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param a First descriptor batch with a schema.
/// \param b Second descriptor batch with a schema.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param options Column selection and missing-value policy.
/// \param kernel Threading options.
/// \return \c a.Size() * \c b.Size() distances in row-major order. Every output entry is NaN when
///        the selected column count is zero, unless the metric's own parameters are rejected first.
/// \throws std::invalid_argument: When the two batches have different schema identifiers; when the
///        selection resolves differently against them; when either batch is not schema-backed; when
///        a selected column is not a numeric scalar; when the metric is not valid for numeric
///        comparison; when weighted Minkowski weights length does not match the selected column
///        count; when the missing-value policy is \c Ignore for Standardized Euclidean or
///        Mahalanobis; when the selected column count is too large to square; when the Standardized
///        Euclidean variance count does not match the selected column count or a variance is not
///        finite and strictly positive; when the Mahalanobis inverse covariance is not square in
///        the selected column count or has a non-finite entry; or when the Mahalanobis inverse
///        covariance is not positive semidefinite.
/// \throws std::out_of_range: When the selection contains an unresolvable column name or an index
///        past the schema's column count.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
std::vector<double> cdist(const descriptor::Batch& a, const descriptor::Batch& b,
                          const Metric& metric, const NumericOptions& options,
                          const KernelOptions& kernel = {});

namespace detail {

/// \brief Condensed pairwise distances written into a caller-supplied buffer.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param values Row-major \p rows x \p columns buffer of descriptor values.
/// \param validity Row-major \p rows x \p columns presence mask, or \c nullptr when every
///        value in this matrix is present.
/// \param rows Row count.
/// \param columns Column count. Every output entry is NaN when the column count is zero, unless
///        the metric's own parameters are rejected first.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param missing Missing-value policy.
/// \param output Destination buffer, caller-owned.
/// \param output_length Destination length; must equal \c rows * (rows - 1) / 2.
/// \param kernel Threading options.
/// \throws std::invalid_argument: When \p output_length is wrong; when the metric is not valid for
///        numeric comparison; when weighted Minkowski weights length does not match \p columns;
///        when \p missing is \c Ignore for Standardized Euclidean or Mahalanobis; when \p columns
///        is too large to square; when the Standardized Euclidean variance count does not match
///        \p columns or a variance is not finite and strictly positive; when the Mahalanobis
///        inverse covariance is not square in \p columns or has a non-finite entry; or when the
///        Mahalanobis inverse covariance is not positive semidefinite.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
void pdist_numeric_into(const double* values, const std::uint8_t* validity, std::size_t rows,
                        std::size_t columns, const Metric& metric, MissingPolicy missing,
                        double* output, std::size_t output_length,
                        const KernelOptions& kernel = {});

/// \brief Rectangular distances written into a caller-supplied buffer.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param a_values Row-major \p a_rows x \p columns buffer of descriptor values.
/// \param a_validity Row-major \p a_rows x \p columns presence mask, or \c nullptr when every
///        value in this matrix is present. The two validity masks are independent; a mask for
///        one matrix and \c nullptr for the other is ordinary usage, not an error.
/// \param a_rows Row count for the first matrix.
/// \param b_values Row-major \p b_rows x \p columns buffer of descriptor values.
/// \param b_validity Row-major \p b_rows x \p columns presence mask, or \c nullptr when every
///        value in this matrix is present. See \p a_validity for the independence contract.
/// \param b_rows Row count for the second matrix.
/// \param columns Column count. Every output entry is NaN when the column count is zero, unless
///        the metric's own parameters are rejected first.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param missing Missing-value policy.
/// \param output Destination buffer, caller-owned.
/// \param output_length Destination length; must equal \c a_rows * \c b_rows.
/// \param kernel Threading options.
/// \throws std::invalid_argument: When \p output_length is wrong; when the metric is not valid for
///        numeric comparison; when weighted Minkowski weights length does not match \p columns;
///        when \p missing is \c Ignore for Standardized Euclidean or Mahalanobis; when \p columns
///        is too large to square; when the Standardized Euclidean variance count does not match
///        \p columns or a variance is not finite and strictly positive; when the Mahalanobis
///        inverse covariance is not square in \p columns or has a non-finite entry; or when the
///        Mahalanobis inverse covariance is not positive semidefinite.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
void cdist_numeric_into(const double* a_values, const std::uint8_t* a_validity, std::size_t a_rows,
                        const double* b_values, const std::uint8_t* b_validity, std::size_t b_rows,
                        std::size_t columns, const Metric& metric, MissingPolicy missing,
                        double* output, std::size_t output_length,
                        const KernelOptions& kernel = {});

/// \brief Condensed pairwise distances written into a caller-supplied buffer.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param batch Descriptor batch with a schema.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param options Column selection and missing-value policy.
/// \param output Destination buffer, caller-owned.
/// \param output_length Destination length; must equal \c batch.Size() * (batch.Size() - 1) / 2.
/// \param kernel Threading options.
/// \throws std::invalid_argument: When \p output_length is wrong; when the batch is not
///        schema-backed; when a selected column is not a numeric scalar; when the metric is not
///        valid for numeric comparison; when weighted Minkowski weights length does not match the
///        selected column count; when the missing-value policy is \c Ignore for Standardized
///        Euclidean or Mahalanobis; when the selected column count is too large to square; when the
///        Standardized Euclidean variance count does not match the selected column count or a
///        variance is not finite and strictly positive; when the Mahalanobis inverse covariance is
///        not square in the selected column count or has a non-finite entry; or when the
///        Mahalanobis inverse covariance is not positive semidefinite.
/// \throws std::out_of_range: When the selection contains an unresolvable column name or an index
///        past the schema's column count.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
void pdist_into(const descriptor::Batch& batch, const Metric& metric, const NumericOptions& options,
                double* output, std::size_t output_length, const KernelOptions& kernel = {});

/// \brief Row-major cross distances written into a caller-supplied buffer.
///
/// Distances are computed without intermediate scaling, so extreme descriptor values or a large
/// Minkowski \c p can cause accumulators to overflow to infinity before the final root or
/// normalization is applied.
///
/// Standardized Euclidean and Mahalanobis whiten every row before comparing, which mixes
/// columns, so a row with any absent value yields NaN for every pair it takes part in. The
/// Mahalanobis inverse covariance is interpreted as (VI + VI^T) / 2 when it is asymmetric.
///
/// \param a First descriptor batch with a schema.
/// \param b Second descriptor batch with a schema.
/// \param metric Comparison metric. Euclidean, Manhattan, Chebyshev, Hamming, Canberra, Minkowski,
///        BrayCurtis, Standardized Euclidean, and Mahalanobis are supported.
/// \param options Column selection and missing-value policy.
/// \param output Destination buffer, caller-owned.
/// \param output_length Destination length; must equal \c a.Size() * \c b.Size().
/// \param kernel Threading options.
/// \throws std::invalid_argument: When \p output_length is wrong; when the two batches have
///        different schema identifiers; when the selection resolves differently against them; when
///        either batch is not schema-backed; when a selected column is not a numeric scalar; when
///        the metric is not valid for numeric comparison; when weighted Minkowski weights length
///        does not match the selected column count; when the missing-value policy is \c Ignore for
///        Standardized Euclidean or Mahalanobis; when the selected column count is too large to
///        square; when the Standardized Euclidean variance count does not match the selected column
///        count or a variance is not finite and strictly positive; when the Mahalanobis inverse
///        covariance is not square in the selected column count or has a non-finite entry; or when
///        the Mahalanobis inverse covariance is not positive semidefinite.
/// \throws std::out_of_range: When the selection contains an unresolvable column name or an index
///        past the schema's column count.
/// \throws std::runtime_error: When the symmetric eigendecomposition for Mahalanobis does not
/// converge.
void cdist_into(const descriptor::Batch& a, const descriptor::Batch& b, const Metric& metric,
                const NumericOptions& options, double* output, std::size_t output_length,
                const KernelOptions& kernel = {});

/// \cond VALLIS_SIMILARITY_BINDING_DETAIL
// Shared contract for the address-based binding helpers below. Every buffer they name is
// caller-owned, C-contiguous and row-major, with double values, std::uint8_t validity, and
// double output.
//
// Every *_address parameter is a raw integer address that is cast back to a pointer. No
// ownership is taken and nothing is copied, so every buffer must stay alive and pinned for the
// whole call. The Python bindings release the GIL around these entry points, so a caller cannot
// rely on holding the GIL to keep a NumPy array from being moved or collected underneath the
// kernel.
//
// rows and columns are trusted. They must describe the actual extents of the buffer at
// values_address, not the extents of the batch those values were taken from. Nothing validates
// them against the buffer, so a mismatch is an unchecked out-of-bounds read. The trap worth
// naming: passing a batch's full column count while supplying only a selected subset of its
// columns yields an output length the checks accept, and the kernel then reads past the end of
// the input.
//
// A validity_address of zero means every value is present. It is a sentinel, not an error.
//
// A zero values_address throws std::invalid_argument -- either side, for the cdist forms -- and
// the *IntoAddress forms additionally throw on a zero output_address. Those rejections are
// unconditional, which is deliberately stricter than the pointer forms of the same name. The
// explicit output check fires even at output length zero, the one length at which
// detail::validate_output would otherwise accept a null. A binding caller who computed a zero
// address has made a mistake worth reporting, and an empty NumPy array still has a non-zero
// ctypes.data.
//
// The vector-returning forms allocate their own output and hand it straight to the shared kernel;
// they never route through an *IntoAddress form. So an empty result -- a one-row pdist, or a
// cdist with a zero-row side -- stays a no-op instead of hitting the zero-output-address
// rejection, and metric and missing-policy validation still runs at every row count.
//
// Those forms also validate the metric before they size and allocate the output, so an invalid
// metric is reported as an invalid metric at every row count. Without that, a row count large
// enough to overflow the output size would surface as "Pairwise output size is too large" or
// std::bad_alloc and hide the real mistake. The kernel validates again; the check is O(columns)
// and idempotent.
//
// Mahalanobis needs one extra step to make that guarantee whole. Its positive-semidefinite verdict
// is read off an eigendecomposition rather than off the parameters, so the parameter validator
// cannot reach it; the allocating forms build the whitening factor up front for the same reason
// they validate up front, and pass it down so the kernel does not decompose twice. A
// non-semidefinite matrix is therefore rejected as a non-semidefinite matrix at every row count.
//
// The trailing names parameter is optional and carries no data the kernel computes with. When it
// is non-empty it must hold exactly columns entries, in the order the buffer's columns appear,
// and a non-empty vector of any other length throws std::invalid_argument rather than silently
// degrading. It is used only to name a column in a rejection message, so that a binding caller
// who knows its column names gets the same diagnostic the batch overloads produce. When it is
// empty -- the default -- those messages fall back to the zero-based column index, which is the
// pointer forms' contract.
//
// Everything else -- metric validity, missing-policy rejections, output-length checks, overflow
// -- matches the pointer form of the same name, whose kernel these share. The \throws lists on
// those pointer declarations apply here too.

/// \brief Address-based numeric pdist helper for Python bindings.
std::vector<double> pdist_numeric_address(std::uint64_t values_address,
                                          std::uint64_t validity_address, std::size_t rows,
                                          std::size_t columns, const Metric& metric,
                                          MissingPolicy missing, const KernelOptions& kernel = {},
                                          const std::vector<std::string>& names = {});

/// \brief Address-based numeric pdist output helper for Python bindings.
void pdist_numeric_into_address(std::uint64_t values_address, std::uint64_t validity_address,
                                std::size_t rows, std::size_t columns, const Metric& metric,
                                MissingPolicy missing, std::uint64_t output_address,
                                std::size_t output_length, const KernelOptions& kernel = {},
                                const std::vector<std::string>& names = {});

/// \brief Address-based numeric cdist helper for Python bindings.
std::vector<double> cdist_numeric_address(std::uint64_t a_values_address,
                                          std::uint64_t a_validity_address, std::size_t a_rows,
                                          std::uint64_t b_values_address,
                                          std::uint64_t b_validity_address, std::size_t b_rows,
                                          std::size_t columns, const Metric& metric,
                                          MissingPolicy missing, const KernelOptions& kernel = {},
                                          const std::vector<std::string>& names = {});

/// \brief Address-based numeric cdist output helper for Python bindings.
void cdist_numeric_into_address(std::uint64_t a_values_address, std::uint64_t a_validity_address,
                                std::size_t a_rows, std::uint64_t b_values_address,
                                std::uint64_t b_validity_address, std::size_t b_rows,
                                std::size_t columns, const Metric& metric, MissingPolicy missing,
                                std::uint64_t output_address, std::size_t output_length,
                                const KernelOptions& kernel = {},
                                const std::vector<std::string>& names = {});
/// \endcond

} // namespace detail

} // namespace vallis::chem::similarity

#endif // VALLIS_SIMILARITY_DESCRIPTOR_COMPARE_H
