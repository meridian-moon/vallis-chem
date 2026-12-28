/**
 * @file descriptor_build.h
 * @brief Shared construction of descriptor calculators and column selections.
 *
 * Private to the descriptor implementations: not installed, not exposed through SWIG.
 */

#ifndef VALLIS_DISTANCE_SRC_DESCRIPTOR_BUILD_H
#define VALLIS_DISTANCE_SRC_DESCRIPTOR_BUILD_H

#include <cstddef>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/calculator.h"
#include "vallis/chem/descriptor/schema.h"

namespace vallis::chem::distance {

/**
 * @brief Build a descriptor calculator over the named sources.
 *
 * :param sources: Source names; an empty list selects ``{"openeye"}``.
 * :returns: A calculator over the merged, deduplicated schema.
 * :raises ComparisonError: When a source name is not recognized or the descriptor module rejects
 *     the merged schema.
 */
std::shared_ptr<const descriptor::Calculator> make_descriptor_calculator(
    const std::vector<std::string>& sources);

/**
 * @brief Resolve explicit column names and group names to schema indices.
 *
 * Names and groups are unioned, then deduplicated and returned in schema order,
 * so a column named both directly and through its group appears once. An empty
 * ``columns`` and empty ``groups`` selects every column in the schema.
 *
 * Column and group names are matched exactly, unlike the source names
 * ``make_descriptor_calculator`` accepts, which are case-insensitive.
 *
 * :param schema: The calculator's merged schema.
 * :param columns: Explicit column names.
 * :param groups: Group names.
 * :returns: Schema indices in ascending order.
 * :raises ComparisonError: When a name or group is not present in the schema.
 */
std::vector<std::size_t> resolve_column_indices(const descriptor::Schema& schema,
                                                const std::vector<std::string>& columns,
                                                const std::vector<std::string>& groups);

/**
 * @brief Report whether a descriptor value kind is a numeric scalar.
 *
 * :param kind: Schema value kind.
 * :returns: ``true`` for Bool, Int, and Float.
 */
bool is_numeric_kind(descriptor::ValueKind kind);

/**
 * @brief Name why a column's variance disqualifies it, or "" if it does not.
 *
 * The three causes need different responses from a caller, and one string
 * for all of them told a caller their column was constant when in truth it
 * had too few values to measure.
 *
 * Order is load-bearing twice over. present_count comes first because a
 * column never measured carries whatever the variance was initialised to,
 * which says nothing about the data. Finiteness comes before the sign test
 * because -inf is both non-finite and negative, and would otherwise be
 * reported as a variance that was computed and came out negative.
 *
 * :param variance: The column variance as descriptor::column_statistics reported it.
 * :param present_count: Rows in which the column had a value.
 * :returns: ``"insufficient-data"``, ``"non-finite-variance"``,
 *     ``"zero-variance"``, or ``""`` when the column is usable.
 */
std::string_view variance_drop_reason(double variance, std::size_t present_count);

/**
 * @brief Join drop reasons into the phrase a refusal reports.
 *
 * Duplicates are removed, keeping each reason's first appearance, and what
 * remains is ordered canonically -- ``insufficient-data``,
 * ``non-finite-variance``, ``zero-variance``, then any reason outside that
 * set, alphabetically among themselves -- so that the order the reasons
 * were collected in never reaches a public message. The ledgers append
 * every non-numeric drop before any variance drop, and a future collector
 * could append in some third order; ordering here means one unusable
 * selection produces one message whichever order that is.
 * A reason outside that set is ranked after the ones in it rather than
 * being dropped from the list: a refusal that claims to say why every
 * column was dropped must carry every cause. The reserved
 * ``"non-numeric"`` -- recorded by the filter that runs before any variance
 * is measured, and unreachable through every source this layer can build --
 * would arrive that way, from a mixed selection.
 *
 * :param reasons: One reason per dropped column, in any order -- the
 *     output is canonically ordered, so the caller's is not a contract.
 *     The ledgers that feed this append all non-numeric drops before
 *     any variance drop, so it is not column order either.
 * :returns: The reasons joined with ``", "``, or ``""`` for no reasons.
 */
std::string join_drop_reasons(const std::vector<std::string>& reasons);

/**
 * @brief Convert a string to lowercase for case-insensitive matching.
 *
 * :param value: Input string.
 * :returns: Lowercase copy of the input.
 */
std::string to_lower(const std::string& value);

/**
 * @brief Validate molecule pointers and convert to const pointers.
 *
 * :param mols: Input molecule pointers.
 * :param caller: Caller name for error messages.
 * :returns: Const-qualified molecule pointers.
 * :raises ComparisonError: When a null pointer is found.
 */
std::vector<const OEChem::OEMolBase*> checked_inputs(const std::vector<OEChem::OEMolBase*>& mols,
                                                     const char* caller);

namespace detail {

/**
 * @brief Compute descriptor rows, serially when the memory-pool mode is unsafe.
 *
 * descriptor::Calculator::CalculateBatch keeps its work on the calling thread
 * only when the process's own memory-pool mode is unsafe; it does not see a
 * mode a caller recorded with CallerPoolModeScope (distance/detail/pool_mode.h).
 * Under an unsafe effective_pool_mode() this computes the rows on the calling
 * thread instead. Either way a molecule that fails is an error, not a row left
 * out, so the batch has one row per input.
 *
 * :param calculator: The calculator to run.
 * :param inputs: Molecules, none null (checked_inputs guarantees it).
 * :returns: One row per molecule, in input order.
 */
descriptor::Batch calculate_descriptor_batch(const descriptor::Calculator& calculator,
                                             const std::vector<const OEChem::OEMolBase*>& inputs);

} // namespace detail

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_SRC_DESCRIPTOR_BUILD_H
