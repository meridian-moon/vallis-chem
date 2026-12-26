// swig/similarity.i
// SWIG interface file for the vallis.chem.similarity Python bindings
%module(package="vallis.chem") _similarity

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
#include "vallis/chem/descriptor.h"
#include "vallis/chem/fingerprint.h"
#include "vallis/chem/similarity.h"

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
%}

// ============================================================================
// Library typemaps
// ============================================================================
// These come before the %import lines so their support code is emitted into
// this module (SWIG reads each file once, and a file first read under %import
// contributes no code). No std::vector is wrapped as a class: sequence_in.i
// copies Python iterables in and returns Python lists.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "sequence_in.i"
%include "common_in.i"

// ============================================================================
// fingerprint and descriptor types
// ============================================================================
// The comparison functions take the fingerprint and batch objects that the
// other two extensions build. All the extensions share one SWIG runtime, so a
// fingerprint.Batch is accepted here as it is.
%import "fingerprint.i"
%import "descriptor.i"

// ============================================================================
// Exception handling
// ============================================================================
// std::invalid_argument (mismatched specs, invalid metric parameters) becomes
// ValueError; every other C++ exception becomes RuntimeError. Defined after
// the imports so this module does not pick up their exception handlers.
VALLIS_DEFAULT_EXCEPTION

// The batch kernels read only C++ storage and the caller's output buffer, so
// they run without the GIL and other Python threads keep running.
VALLIS_RELEASE_GIL(vallis::chem::similarity::detail::compare_into_address)
VALLIS_RELEASE_GIL(vallis::chem::similarity::detail::cdist_into_address)
VALLIS_RELEASE_GIL(vallis::chem::similarity::detail::pdist_into_address)
VALLIS_RELEASE_GIL(vallis::chem::similarity::detail::pdist_numeric_into_address)
VALLIS_RELEASE_GIL(vallis::chem::similarity::detail::cdist_numeric_into_address)

// ============================================================================
// Conversions
// ============================================================================
// Metric parameters (weights, variances, inverse covariance) come in from any
// iterable of floats and go back as lists; the column names of the numeric
// forms come in from any iterable of str.
VALLIS_VALUE_VECTOR(double, "float", vallis_double_from(item, value), PyFloat_FromDouble(value))
VALLIS_VALUE_VECTOR(std::string, "str", vallis_string_from(item, value), vallis_str(value))

// ============================================================================
// Python presentation
// ============================================================================
// The Python package presents the accessors as properties, so the methods are
// wrapped under private names. Minkowski's two overloads become one Python
// factory with an optional weights argument.
%rename(_name) vallis::chem::similarity::Metric::Name;
%rename(_type) vallis::chem::similarity::Metric::Type;
%rename(_space) vallis::chem::similarity::Metric::Space;
%rename(_p) vallis::chem::similarity::Metric::P;
%rename(_alpha) vallis::chem::similarity::Metric::Alpha;
%rename(_beta) vallis::chem::similarity::Metric::Beta;
%rename(_weights) vallis::chem::similarity::Metric::Weights;
%rename(_variances) vallis::chem::similarity::Metric::Variances;
%rename(_inverse_covariance) vallis::chem::similarity::Metric::InverseCovariance;
%rename(_is_symmetric) vallis::chem::similarity::Metric::IsSymmetric;
%rename(_has_zero_self_distance) vallis::chem::similarity::Metric::HasZeroSelfDistance;
%rename(_satisfies_triangle_inequality) vallis::chem::similarity::Metric::SatisfiesTriangleInequality;
%rename(_validate_for_pdist) vallis::chem::similarity::Metric::ValidateForPDist;
%rename(_minkowski) vallis::chem::similarity::Metric::Minkowski;

// A metric comes only from its factories, as in C++. It has no default
// constructor, so the wrappers hold returned metrics in a value wrapper.
%nodefaultctor vallis::chem::similarity::Metric;
%feature("valuewrapper") vallis::chem::similarity::Metric;

// The package's compare, cdist and pdist dispatch on the Python types and call
// these. The *_into_address forms write into a numpy array the package
// allocates, so Python owns every result; they stay private, as they are
// under similarity::detail in C++.
%rename(_compare) vallis::chem::similarity::compare;
%rename(_compare_into_address) vallis::chem::similarity::detail::compare_into_address;
%rename(_cdist_into_address) vallis::chem::similarity::detail::cdist_into_address;
%rename(_pdist_into_address) vallis::chem::similarity::detail::pdist_into_address;
%rename(_pdist_numeric_into_address) vallis::chem::similarity::detail::pdist_numeric_into_address;
%rename(_cdist_numeric_into_address) vallis::chem::similarity::detail::cdist_numeric_into_address;

// ============================================================================
// Wrapped API
// ============================================================================
// Declared here rather than %include-d from the headers, which also declare
// the vector-returning and raw-pointer forms that Python must not reach.
namespace vallis {
namespace chem {
namespace similarity {

enum class MetricName {
    EUCLIDEAN,
    MANHATTAN,
    CHEBYSHEV,
    MINKOWSKI,
    STANDARDIZED_EUCLIDEAN,
    MAHALANOBIS,
    HAVERSINE,
    HAMMING,
    CANBERRA,
    BRAY_CURTIS,
    JACCARD,
    MATCHING,
    DICE,
    KULSINSKI,
    ROGERS_TANIMOTO,
    RUSSELL_RAO,
    SOKAL_MICHENER,
    SOKAL_SNEATH,
    TANIMOTO,
    TVERSKY,
};

enum class MetricType {
    DISTANCE,
    SIMILARITY,
};

enum class MetricSpace {
    REAL,
    INTEGER,
    BOOLEAN,
};

/// \brief A metric for ``compare``, ``cdist`` and ``pdist``.
///
/// A metric is made by one of the factory methods. Each returns a distance,
/// except ``tanimoto`` and ``tversky``, which return similarities.
class Metric {
public:
    /// \brief Euclidean distance.
    static vallis::chem::similarity::Metric Euclidean();
    /// \brief Manhattan distance.
    static vallis::chem::similarity::Metric Manhattan();
    /// \brief Chebyshev distance.
    static vallis::chem::similarity::Metric Chebyshev();
    static vallis::chem::similarity::Metric Minkowski(double p);
    static vallis::chem::similarity::Metric Minkowski(double p, std::vector<double> weights);
    /// \brief Standardized Euclidean distance.
    ///
    /// \param variances The variance of each dimension.
    static vallis::chem::similarity::Metric StandardizedEuclidean(std::vector<double> variances);
    /// \brief Mahalanobis distance.
    ///
    /// An asymmetric matrix is used as its symmetric part.
    ///
    /// \param inverse_covariance The inverse covariance matrix, flattened row by
    ///     row.
    static vallis::chem::similarity::Metric Mahalanobis(std::vector<double> inverse_covariance);
    /// \brief Haversine distance between points given as latitude and longitude.
    ///
    /// The coordinates are in radians, and so is the distance.
    static vallis::chem::similarity::Metric Haversine();
    /// \brief Hamming distance.
    static vallis::chem::similarity::Metric Hamming();
    /// \brief Canberra distance.
    static vallis::chem::similarity::Metric Canberra();
    /// \brief Bray-Curtis distance.
    ///
    /// It is ``sum|a - b| / (sum|a| + sum|b|)``, which stays within [0, 1] for
    /// negative values too, unlike the form that scipy uses. It is 0.0 when both
    /// inputs are all zero. It does not satisfy the triangle inequality.
    static vallis::chem::similarity::Metric BrayCurtis();
    /// \brief Jaccard distance.
    static vallis::chem::similarity::Metric Jaccard();
    /// \brief Matching distance.
    static vallis::chem::similarity::Metric Matching();
    /// \brief Dice distance.
    ///
    /// It is 0.0 when both inputs are empty. It does not satisfy the triangle
    /// inequality.
    static vallis::chem::similarity::Metric Dice();
    /// \brief Kulsinski distance.
    static vallis::chem::similarity::Metric Kulsinski();
    /// \brief Rogers-Tanimoto distance.
    static vallis::chem::similarity::Metric RogersTanimoto();
    /// \brief Russell-Rao distance.
    static vallis::chem::similarity::Metric RussellRao();
    /// \brief Sokal-Michener distance.
    static vallis::chem::similarity::Metric SokalMichener();
    /// \brief Sokal-Sneath distance. It is 0.0 when both inputs are empty.
    static vallis::chem::similarity::Metric SokalSneath();
    /// \brief Tanimoto similarity.
    static vallis::chem::similarity::Metric Tanimoto();
    /// \brief Tversky similarity.
    ///
    /// \param alpha Weight of what only the first input has, from 0.0 to 1.0.
    /// \param beta Weight of what only the second input has, from 0.0 to 1.0.
    /// \throws ValueError: When a weight is outside that range.
    static vallis::chem::similarity::Metric Tversky(double alpha, double beta);

    vallis::chem::similarity::MetricName Name() const;
    vallis::chem::similarity::MetricType Type() const;
    vallis::chem::similarity::MetricSpace Space() const;
    double P() const;
    double Alpha() const;
    double Beta() const;
    const std::vector<double>& Weights() const;
    const std::vector<double>& Variances() const;
    const std::vector<double>& InverseCovariance() const;
    bool IsSymmetric() const;
    bool HasZeroSelfDistance() const;
    bool SatisfiesTriangleInequality() const;
    void ValidateForPDist() const;
    /// \brief Check that this metric is a true distance.
    ///
    /// It must return distances, be symmetric, give zero for an input compared
    /// with itself and satisfy the triangle inequality, as ball trees, metric
    /// indexes and some clustering methods require.
    ///
    /// \throws ValueError: When the metric lacks one of these properties.
    void ValidateAsDistanceMetric() const;
};

struct KernelOptions {
    std::size_t num_threads;
    std::size_t chunk_size;
};

enum class MissingPolicy {
    PROPAGATE,
    IGNORE_MISSING,
};

double compare(const vallis::chem::fingerprint::Fingerprint& a,
               const vallis::chem::fingerprint::Fingerprint& b,
               const vallis::chem::similarity::Metric& metric);
double compare(const vallis::chem::fingerprint::CountFingerprint& a,
               const vallis::chem::fingerprint::CountFingerprint& b,
               const vallis::chem::similarity::Metric& metric);
double compare(const vallis::chem::fingerprint::CountFingerprint64& a,
               const vallis::chem::fingerprint::CountFingerprint64& b,
               const vallis::chem::similarity::Metric& metric);
double compare(const vallis::chem::fingerprint::SparseFingerprint& a,
               const vallis::chem::fingerprint::SparseFingerprint& b,
               const vallis::chem::similarity::Metric& metric);
double compare(const vallis::chem::descriptor::Row& a, const vallis::chem::descriptor::Row& b,
               const vallis::chem::similarity::Metric& metric,
               vallis::chem::descriptor::ComparisonMode mode);

namespace detail {

// The fingerprint queries and batches are declared by value, although C++
// takes them by const reference, so the wrapper copies them while it still
// holds the GIL. The kernel then reads only those copies: a Python thread that
// calls set_bit, clear_bit or set_word on the query, or appends to or deletes a
// batch, while the kernel runs changes the original, not what the kernel
// reads. A single fingerprint is small, so its copy is cheap next to the
// kernel; a batch copy shares the batch's copy-on-write storage, so it costs
// two reference counts, and an append on the original copies the storage
// instead of moving it under the kernel. Descriptor rows and batches are
// copied the same way.
void compare_into_address(vallis::chem::fingerprint::Fingerprint query,
                          vallis::chem::fingerprint::Batch library,
                          const vallis::chem::similarity::Metric& metric,
                          std::uint64_t output_address, std::size_t output_length,
                          const vallis::chem::similarity::KernelOptions& options);
void compare_into_address(vallis::chem::fingerprint::CountFingerprint query,
                          vallis::chem::fingerprint::CountBatch library,
                          const vallis::chem::similarity::Metric& metric,
                          std::uint64_t output_address, std::size_t output_length,
                          const vallis::chem::similarity::KernelOptions& options);
void compare_into_address(vallis::chem::fingerprint::CountFingerprint64 query,
                          vallis::chem::fingerprint::CountBatch64 library,
                          const vallis::chem::similarity::Metric& metric,
                          std::uint64_t output_address, std::size_t output_length,
                          const vallis::chem::similarity::KernelOptions& options);
void compare_into_address(vallis::chem::fingerprint::SparseFingerprint query,
                          vallis::chem::fingerprint::SparseBatch library,
                          const vallis::chem::similarity::Metric& metric,
                          std::uint64_t output_address, std::size_t output_length,
                          const vallis::chem::similarity::KernelOptions& options);
void compare_into_address(vallis::chem::descriptor::Row query,
                          vallis::chem::descriptor::Batch library,
                          const vallis::chem::similarity::Metric& metric,
                          vallis::chem::descriptor::ComparisonMode mode,
                          std::uint64_t output_address, std::size_t output_length,
                          const vallis::chem::similarity::KernelOptions& options);

void cdist_into_address(vallis::chem::fingerprint::Batch a,
                        vallis::chem::fingerprint::Batch b,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void cdist_into_address(vallis::chem::fingerprint::CountBatch a,
                        vallis::chem::fingerprint::CountBatch b,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void cdist_into_address(vallis::chem::fingerprint::CountBatch64 a,
                        vallis::chem::fingerprint::CountBatch64 b,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void cdist_into_address(vallis::chem::fingerprint::SparseBatch a,
                        vallis::chem::fingerprint::SparseBatch b,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void cdist_into_address(vallis::chem::descriptor::Batch a,
                        vallis::chem::descriptor::Batch b,
                        const vallis::chem::similarity::Metric& metric,
                        vallis::chem::descriptor::ComparisonMode mode,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);

void pdist_into_address(vallis::chem::fingerprint::Batch batch,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void pdist_into_address(vallis::chem::fingerprint::CountBatch batch,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void pdist_into_address(vallis::chem::fingerprint::CountBatch64 batch,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void pdist_into_address(vallis::chem::fingerprint::SparseBatch batch,
                        const vallis::chem::similarity::Metric& metric,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);
void pdist_into_address(vallis::chem::descriptor::Batch batch,
                        const vallis::chem::similarity::Metric& metric,
                        vallis::chem::descriptor::ComparisonMode mode,
                        std::uint64_t output_address, std::size_t output_length,
                        const vallis::chem::similarity::KernelOptions& options);

void pdist_numeric_into_address(std::uint64_t values_address, std::uint64_t validity_address,
                                std::size_t rows, std::size_t columns,
                                const vallis::chem::similarity::Metric& metric,
                                vallis::chem::similarity::MissingPolicy missing,
                                std::uint64_t output_address, std::size_t output_length,
                                const vallis::chem::similarity::KernelOptions& kernel,
                                const std::vector<std::string>& names);
void cdist_numeric_into_address(std::uint64_t a_values_address, std::uint64_t a_validity_address,
                                std::size_t a_rows, std::uint64_t b_values_address,
                                std::uint64_t b_validity_address, std::size_t b_rows,
                                std::size_t columns,
                                const vallis::chem::similarity::Metric& metric,
                                vallis::chem::similarity::MissingPolicy missing,
                                std::uint64_t output_address, std::size_t output_length,
                                const vallis::chem::similarity::KernelOptions& kernel,
                                const std::vector<std::string>& names);

}  // namespace detail

}  // namespace similarity
}  // namespace chem
}  // namespace vallis

%extend vallis::chem::similarity::KernelOptions {
    KernelOptions(std::size_t num_threads, std::size_t chunk_size) {
        auto* options = new vallis::chem::similarity::KernelOptions();
        options->num_threads = num_threads;
        options->chunk_size = chunk_size;
        return options;
    }
}
