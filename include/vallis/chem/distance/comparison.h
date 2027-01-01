/**
 * @file comparison.h
 * @brief Pairwise comparison interface.
 */

#ifndef VALLIS_DISTANCE_COMPARISON_H
#define VALLIS_DISTANCE_COMPARISON_H

#include <cstddef>
#include <memory>
#include <string>

#include "vallis/chem/distance/facts.h"

namespace vallis::chem::distance {

struct CDistOptions;
struct PDistOptions;
class StorageBackend;
class Comparison;

#ifndef SWIG
namespace detail {
/// Declared here so the class below can name it a friend, and documented in
/// src/distance/compare_unordered.h, which is where its contract is written.
///
/// Hidden from SWIG, and not merely for tidiness: without the guard SWIG
/// flattens the namespace and generates a public Python function
/// ``compare_unordered`` that reaches the protected seam on any comparison.
/// The guard is what keeps the bindings from offering a second way to compare
/// two items.
double compare_unordered(Comparison& comparison, std::size_t i, std::size_t j);
} // namespace detail
#endif

/**
 * @brief Abstract base class for pairwise comparison methods.
 *
 * Implementations own the data and scorer state needed to compare indexed
 * items. They must be cloneable so each worker thread can evaluate pairs
 * without synchronizing scorer internals.
 */
class Comparison {
public:
    virtual ~Comparison() = default;

    /**
     * @brief Compare items i and j.
     *
     * The returned scalar follows the comparison's configured output mode,
     * usually distance or similarity.
     *
     * Both indices must name items the comparison holds. Every concrete
     * comparison in this library refuses an index at or beyond ``Size()`` with
     * ``ComparisonError`` rather than reading past its container.
     *
     * :param i: Index of first item.
     * :param j: Index of second item.
     * :returns: Comparison value between items i and j.
     */
    virtual double Compare(std::size_t i, std::size_t j) = 0;

    /**
     * @brief Report the metric facts the capability gate checks.
     *
     * The base implementation reports ``Capability::UNKNOWN`` for all three
     * capability facts -- ``is_distance``, ``zero_self`` and ``triangle`` --
     * and ``DataIntegrity::COMPLETE``. Subclasses that can prove a
     * property should override this; the gate reads facts off the comparison
     * object rather than off the Python builder so that directly constructed
     * objects cannot bypass it.
     *
     * :returns: The facts describing this comparison's scores.
     */
    virtual distance::Facts Facts() const { return {}; }

    /**
     * @brief Whether any scoring entry point runs OpenEye code: ``Compare``,
     * the protected ``CompareUnordered`` seam, ``TryPDist`` or ``TryCDist``.
     *
     * safe_worker_count() (``distance/detail/pool_mode.h``) reads this to decide
     * whether an unsafe OpenEye memory-pool mode must keep this comparison's
     * scoring on one thread. The default is ``true``, so a comparison that
     * says nothing is treated as unsafe. It describes scoring only: building
     * a comparison can run OpenEye code even when scoring does not.
     *
     * :returns: ``true`` unless the subclass knows none of those entry points
     *     runs OpenEye code.
     */
    virtual bool RunsOpenEyeCode() const { return true; }

    /**
     * @brief Whether ``Compare(i, j)`` returns identical bits whatever the
     * clone has scored before.
     *
     * The clustering paths that score straight from a comparison -- the
     * threshold graph behind Butina, DBSCAN and sphere exclusion, HDBSCAN,
     * single linkage and k-medoids -- read a pair more than once, or in an
     * order unlike a matrix fill, on whichever clone a worker holds. Their
     * results are exact, and match the matrix overloads, only when every
     * read of a pair returns the same value. Those paths refuse a
     * comparison that does not declare this with ``ComparisonError``.
     *
     * The default is ``false`` because the property cannot be inferred, and
     * a comparison that violates it does not fail loudly: it yields a
     * plausible clustering that depends on the thread schedule. A subclass
     * should return ``true`` only once its scores are known not to depend on
     * clone history, as ``test_comparison_repeatability.cpp`` establishes for
     * the comparisons this library certifies.
     *
     * :returns: ``true`` when every call scores a pair the same way.
     */
    virtual bool IsRepeatable() const { return false; }

    /**
     * @brief Optionally compute all pairwise values in bulk.
     *
     * Implementations that own a more efficient batch kernel can override this
     * method. Returning ``false`` asks ``pdist`` to fall back to scoring the
     * pairs one at a time through the unordered seam below, which is
     * ``Compare(min(i, j), max(i, j))`` unless the comparison overrides it.
     *
     * An override must use at most ``options.num_threads`` workers (0
     * meaning hardware concurrency) and must call ``options.progress``, if
     * set, only from the calling thread. pdist and cdist pass a count already
     * capped by safe_worker_count(), and the Python bindings may hold the GIL
     * while the hook runs.
     *
     * :param storage: Storage backend to write results into.
     * :param options: Pairwise computation options.
     * :returns: ``true`` when the implementation handled the computation.
     */
    virtual bool TryPDist(StorageBackend& storage, const PDistOptions& options) {
        (void)storage;
        (void)options;
        return false;
    }

    /**
     * @brief Optionally compute cross-distance values in bulk.
     *
     * Implementations that own a more efficient batch kernel can override this
     * method. Returning ``false`` asks the generic engine to fall back to
     * per-pair ``Compare()`` calls.
     *
     * An override must use at most ``options.num_threads`` workers (0
     * meaning hardware concurrency) and must call ``options.progress``, if
     * set, only from the calling thread. pdist and cdist pass a count already
     * capped by safe_worker_count(), and the Python bindings may hold the GIL
     * while the hook runs.
     *
     * :param n_a: Number of items in the first set.
     * :param output: Row-major output array of length ``n_a * (Size() - n_a)``.
     * :param options: Cross-distance computation options.
     * :returns: ``true`` when the implementation handled the computation.
     */
    virtual bool TryCDist(std::size_t n_a, double* output, const CDistOptions& options) {
        (void)n_a;
        (void)output;
        (void)options;
        return false;
    }

    /**
     * @brief Create a thread-local copy.
     *
     * :returns: A new comparison instance that can be used independently.
     */
    virtual std::unique_ptr<Comparison> Clone() const = 0;

    /**
     * @brief Number of items loaded into this comparison.
     *
     * :returns: Number of items.
     */
    virtual std::size_t Size() const = 0;

    /**
     * @brief Human-readable comparison name.
     *
     * :returns: Name of the comparison.
     */
    virtual std::string ComparisonName() const = 0;

protected:
    /**
     * @brief The value every caller reads for the unordered pair {i, j}.
     *
     * Defaults to ``Compare(i, j)``. A comparison whose ``Compare`` is
     * directional overrides this so that a reader presenting d(i, j) as
     * symmetric does not get a value that depends on which index it happened
     * to pass first. Direction is not the only way that can happen: what an
     * override owes its callers is a value that is a function of the unordered
     * pair, so a comparison carrying scorer state from one call to the next
     * has to deal with that too. ``ROCSComparison`` is both, and does both.
     *
     * ``pdist`` fills its single triangle through here, and so does every
     * other reader of a symmetric distance -- in ``cluster``, ``report``,
     * ``activity_landscape``, ``modelability``, ``maxmin_select``, ``circles``,
     * ``knn_graph``, ``sphere_exclusion`` away from the neighbor order,
     * ``vendi_score`` and ``logdet_diversity`` -- so that the lazy route and a
     * matrix from ``pdist`` answer with the same number. The paths that still
     * read ``Compare(min(i, j), max(i, j))`` instead are the ones that refuse
     * ROCS outright; ``src/cluster/diversity_validation.h`` is where that
     * refusal and the consequence of lifting it are recorded.
     *
     * It is protected because it is not a second public way to compare two
     * items: ``Compare`` keeps its own meaning, which ``cdist`` and direct
     * callers rely on. Callers reach it through
     * ``detail::compare_unordered``, declared above, which passes the pair in
     * ascending index order -- that, and not this default, is what makes the
     * unoverridden forward to ``Compare`` a function of the unordered pair.
     */
    virtual double CompareUnordered(std::size_t i, std::size_t j) { return Compare(i, j); }

#ifndef SWIG
    /// The one friend, and the reason the accessor exists: every caller of
    /// the seam is a free function rather than a member, so without a shared
    /// accessor each would need a friend declaration of its own.
    ///
    /// Guarded for the reason given on the declaration above, and the guard
    /// has to cover this line too: the friend names ``detail::`` and will not
    /// compile where that declaration is hidden.
    friend double detail::compare_unordered(Comparison& comparison, std::size_t i, std::size_t j);
#endif
};

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_COMPARISON_H
