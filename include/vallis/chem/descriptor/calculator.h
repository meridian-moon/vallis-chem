#ifndef VALLIS_DESCRIPTOR_CALCULATOR_H
#define VALLIS_DESCRIPTOR_CALCULATOR_H

#include "vallis/chem/build.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/column_request.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/descriptor/selection.h"
#include "vallis/chem/descriptor/source.h"

#include <oechem.h>

#include <cstddef>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace vallis::chem::io {
class Reader;
} // namespace vallis::chem::io

namespace vallis::chem::descriptor {

/// \brief One descriptor source paired with an optional column selection.
///
/// A selection narrows the source's schema to a subset of columns before
/// deduplication. When absent, every column the source produces participates.
struct SourceEntry {
    std::shared_ptr<const Source> source;
    std::optional<Selection> selection;

    /// \brief Register every column produced by a source.
    ///
    /// \param source Descriptor source contributing columns.
    SourceEntry(std::shared_ptr<const Source> source);

    /// \brief Register a source narrowed to a subset of its columns.
    ///
    /// \param source Descriptor source contributing columns.
    /// \param selection Selection resolved against the source's schema before
    ///     deduplication.
    SourceEntry(std::shared_ptr<const Source> source, Selection selection);
};

/// \brief Resolves several descriptor sources into one deduplicated schema.
///
/// At construction the calculator applies each entry's optional selection,
/// deduplicates columns that share a non-empty ``canonical_id`` on a first-wins
/// basis, and rejects unresolved name collisions. The merged schema and the
/// per-source copy plan are fixed once and reused for every computation.
class Calculator {
public:
    /// \brief Resolve the merged schema and copy plan from source entries.
    ///
    /// Each entry is processed in order. For every surviving column: a
    /// non-empty ``canonical_id`` already claimed by an earlier column is
    /// dropped (first-wins); otherwise a name already present in the merged
    /// schema is an unresolved collision and is rejected. An empty merged
    /// schema (no entries, or every column selected or deduplicated away) is
    /// valid.
    ///
    /// \param entries Descriptor sources with optional selections.
    /// \throws std::invalid_argument: When a source is null, a source returns a
    ///     null schema, or two surviving columns collide on name without a
    ///     shared ``canonical_id``.
    explicit Calculator(const std::vector<SourceEntry>& entries);

    /// \brief Return the merged, deduplicated descriptor schema.
    const descriptor::Schema& Schema() const;

    /// \brief Return a shared handle to the merged, deduplicated schema.
    std::shared_ptr<const descriptor::Schema> SchemaPtr() const;

    /// \brief Compute the merged descriptor row for one molecule.
    ///
    /// \param mol Molecule to describe.
    /// \returns Schema-backed descriptor row over the merged schema.
    Row Compute(const OEChem::OEMolBase& mol) const;

    /// \brief Compute merged descriptor rows for several molecules, in parallel.
    ///
    /// Runs through the same pipeline as the reader overload, with \c OnError::SKIP and
    /// a chunk size and thread count chosen for the list's length: rows are titled with
    /// each molecule's title and indexed 0 to n-1, and a molecule whose computation
    /// throws is left out, leaving a gap in the indices, and reported in one \c OEThrow
    /// warning.
    ///
    /// \param mols Molecules to describe.
    /// \returns Descriptor batch over the merged schema.
    /// \throws std::invalid_argument: When a molecule pointer is null.
    Batch CalculateBatch(const std::vector<const OEChem::OEMolBase*>& mols) const;

    /// \brief Compute merged descriptor rows for several molecules with \p options.
    ///
    /// As the overload without options, with the caller's threads, chunk size and
    /// failure handling.
    ///
    /// \param mols Molecules to describe.
    /// \param options How the batch is built.
    /// \returns Descriptor batch over the merged schema.
    /// \throws BuildError: Under \c OnError::RAISE, for the failing molecule with the
    ///     lowest index.
    /// \throws std::invalid_argument: When a molecule pointer is null or
    ///     \c options.chunk_size is 0.
    Batch CalculateBatch(const std::vector<const OEChem::OEMolBase*>& mols,
                         const BuildOptions& options) const;

    /// \brief Compute merged descriptor rows for every molecule \p reader reads, in
    /// parallel.
    ///
    /// Rows are in input order whatever the thread count, titled with each molecule's
    /// title and indexed with the reader's record index. One \c ComputeContext is made
    /// per molecule, on the worker that computes it. Failures are handled as
    /// \c fingerprint::Batch::FromReader handles them. An empty input gives an empty batch
    /// over the merged schema.
    ///
    /// \throws BuildError: Under \c OnError::RAISE, for the failing record with the lowest
    ///     index.
    /// \throws std::invalid_argument: When \c options.chunk_size is 0.
    Batch CalculateBatch(io::Reader&& reader, const BuildOptions& options = {}) const;

private:
    /// \brief Per-source copy plan mapping source columns to merged slots.
    struct SourcePlan {
        std::shared_ptr<const Source> source;
        /// \brief Pairs of (source column index, merged schema slot) that survive.
        std::vector<std::pair<std::size_t, std::size_t>> kept;
        /// \brief Request naming exactly this source's surviving columns.
        ColumnRequest request = ColumnRequest::All();
    };

    std::vector<SourcePlan> plans_;
    std::shared_ptr<const descriptor::Schema> schema_;
};

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_CALCULATOR_H
