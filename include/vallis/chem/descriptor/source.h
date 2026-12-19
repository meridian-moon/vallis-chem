#ifndef VALLIS_DESCRIPTOR_SOURCE_H
#define VALLIS_DESCRIPTOR_SOURCE_H

#include "vallis/chem/descriptor/column_request.h"
#include "vallis/chem/descriptor/compute_context.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/schema.h"

#include <oechem.h>

#include <memory>

namespace vallis::chem::descriptor {

/// \brief Abstract producer of schema-backed descriptor rows.
///
/// A descriptor source pairs an immutable descriptor schema with a computation
/// that fills a row of that schema for a single molecule. Concrete sources wrap
/// a particular descriptor family (for example Mordred-compatible descriptors).
///
/// \note A subclass that overrides any \c Compute overload hides the base's
///     other \c Compute overloads on the concrete type (C++ name hiding). A
///     subclass that wants direct concrete-type access to all overloads should
///     bring them in with \c using \c Source::Compute;. The calculator
///     invokes sources through a \c Source& reference, so the base
///     overloads are always reachable there regardless of name hiding.
class Source {
public:
    virtual ~Source() = default;

    /// \brief Return the immutable schema describing computed rows.
    ///
    /// \returns Shared immutable descriptor schema produced by this source.
    virtual std::shared_ptr<const descriptor::Schema> Schema() const = 0;

    /// \brief Compute a schema-backed descriptor row for one molecule.
    ///
    /// This method must be safe to call concurrently on distinct molecules with
    /// read-only input; implementations must not mutate the input molecule or
    /// shared state.
    ///
    /// \param mol Molecule to describe.
    /// \returns Schema-backed descriptor row for the molecule.
    virtual Row Compute(const OEChem::OEMolBase& mol) const = 0;

    /// \brief Optional override enabling shared-intermediate memoization and
    ///     column pruning. Base default ignores ctx and request and calls
    ///     Compute(mol) — a correct, unoptimized fallback.
    ///
    /// \param mol Molecule to describe.
    /// \param ctx Per-molecule cache of shared computation intermediates.
    /// \param request Which columns of this source's schema to compute.
    /// \returns Schema-backed descriptor row for the molecule.
    virtual Row Compute(const OEChem::OEMolBase& mol, ComputeContext& ctx,
                        const ColumnRequest& request) const;

    /// \brief Convenience: compute all columns with a caller-provided context.
    ///
    /// \param mol Molecule to describe.
    /// \param ctx Per-molecule cache of shared computation intermediates.
    /// \returns Schema-backed descriptor row for the molecule.
    Row Compute(const OEChem::OEMolBase& mol, ComputeContext& ctx) const;
};

/// \brief Descriptor source producing Mordred-compatible descriptors.
class MordredSource : public Source {
public:
    // Bring the base convenience overloads into scope so overriding the
    // context/request method below does not hide Compute(mol) or Compute(mol, ctx).
    using Source::Compute;

    std::shared_ptr<const descriptor::Schema> Schema() const override;
    Row Compute(const OEChem::OEMolBase& mol) const override;
    Row Compute(const OEChem::OEMolBase& mol, ComputeContext& ctx,
                const ColumnRequest& request) const override;
};

/// \brief Descriptor source producing OpenEye-native molecular properties.
///
/// The schema pairs seven tagged columns that share computation with Mordred
/// (so they carry a curated ``canonical_id`` and deduplicate against the
/// matching Mordred column) with four genuinely OpenEye-unique columns. The
/// unique columns use a distinct method from any Mordred column, carry an empty
/// ``canonical_id``, and are therefore never deduplicated.
class PropertySource : public Source {
public:
    // Bring the base convenience overloads into scope so overriding the
    // context/request method below does not hide Compute(mol) or Compute(mol, ctx).
    using Source::Compute;

    std::shared_ptr<const descriptor::Schema> Schema() const override;
    Row Compute(const OEChem::OEMolBase& mol) const override;
    Row Compute(const OEChem::OEMolBase& mol, ComputeContext& ctx,
                const ColumnRequest& request) const override;
};

/// \brief Descriptor source reproducing RDKit 2D descriptors natively.
///
/// Values reproduce RDKit's numbers within a per-descriptor tolerance tier;
/// computation is native (OpenEye Toolkits), with RDKit used only as a
/// test-time conformance oracle. Most columns carry an empty ``canonical_id``
/// and coexist with conceptually similar Mordred/OpenEye columns; a small
/// curated set shares a ``canonical_id`` where the computation is provably
/// identical.
class RDKitSource : public Source {
public:
    using Source::Compute;

    std::shared_ptr<const descriptor::Schema> Schema() const override;
    Row Compute(const OEChem::OEMolBase& mol) const override;
    Row Compute(const OEChem::OEMolBase& mol, ComputeContext& ctx,
                const ColumnRequest& request) const override;
};

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_SOURCE_H
