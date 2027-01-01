/**
 * @file facts.h
 * @brief Machine-checkable facts a comparison reports about its own metric behavior.
 */

#ifndef VALLIS_DISTANCE_FACTS_H
#define VALLIS_DISTANCE_FACTS_H

#include <cstddef>

namespace vallis::chem::distance {

/**
 * @brief Tri-state answer to a metric capability question.
 *
 * ``UNKNOWN`` means the comparison cannot prove the property either way; the
 * gate treats it as permissive so that new comparisons are not silently
 * refused before they declare themselves.
 */
enum class Capability { UNKNOWN, NO, YES };

/**
 * @brief How completely the scored values cover the requested pairs.
 *
 * This is a conservative declaration of what the configured policy admits,
 * not a measurement of the data. ``COMPLETE`` means every requested pair
 * was scored on the full data. ``NAN_PRESENT`` is reported when the policy
 * permits non-finite distances, even if this particular input produced none;
 * it also escalates to ``NAN_PRESENT`` whenever a non-finite distance is
 * actually produced, whatever the policy -- including under ``ignore``, where
 * the declared stamp would otherwise be the weaker ``SUBSET_SCORED``.
 * ``SUBSET_SCORED`` means values were computed from a per-pair subset of the
 * available dimensions, which makes them mutually incomparable. ``UNKNOWN``
 * is for a matrix read from a file that records no such stamp; no comparison
 * reports it.
 */
enum class DataIntegrity { COMPLETE, NAN_PRESENT, SUBSET_SCORED, UNKNOWN };

/**
 * @brief The four facts the capability gate reads off a comparison.
 *
 * Defaults are deliberately permissive: a comparison that does not override
 * ``Comparison::Facts`` reports ``UNKNOWN`` capabilities and
 * ``COMPLETE`` integrity, so the gate lets its results through.
 *
 * ``is_distance`` and ``zero_self`` answer different questions and must not be
 * conflated. ``is_distance`` is about orientation -- whether a small value
 * means "close" -- and it is what the gate refuses a similarity matrix on.
 * ``zero_self`` is about the number the comparison actually returns on the
 * diagonal. A comparison can be a similarity whose self-value happens to be
 * zero, and reporting that honestly is the point of keeping the two apart.
 */
struct Facts {
    Capability is_distance = Capability::UNKNOWN; ///< Do small values mean "close"?
    Capability zero_self = Capability::UNKNOWN;   ///< Is d(x, x) == 0?
    Capability triangle = Capability::UNKNOWN;    ///< Does d obey the triangle inequality?
    DataIntegrity data_integrity = DataIntegrity::COMPLETE; ///< Coverage of the scored values.
};

/**
 * @brief Outcome of the triangle-inequality probe over a matrix's values.
 *
 * The probe samples triples, so ``NO_VIOLATIONS_FOUND`` is evidence and not a
 * proof; ``VIOLATIONS_FOUND`` is one.
 */
enum class MetricProbe { NOT_RUN, NO_VIOLATIONS_FOUND, VIOLATIONS_FOUND };

/**
 * @brief What is known about the values of a finished matrix.
 *
 * The facts of the comparison that scored it, and the result of the
 * triangle-inequality probe, which only a matrix can have.
 */
struct MatrixFacts : Facts {
    MetricProbe metric_probe = MetricProbe::NOT_RUN; ///< Outcome of the probe.
    std::size_t probe_violations = 0; ///< Distinct inequalities the probe found violated.
    std::size_t probe_sampled = 0;    ///< Distinct inequalities the probe tested.
};

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_FACTS_H
