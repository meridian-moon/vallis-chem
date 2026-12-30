/// \file pipeline.cpp
/// \brief Implementation of pipeline operators and functional combinators.

#include "vallis/chem/io/pipeline.h"

#include <oesystem.h>

#include <cstddef>
#include <string>

namespace vallis::chem::io {
namespace detail {

// ============================================================================
// FilteredSource — skips molecules that don't match a predicate
// ============================================================================

/// \brief Source adapter that filters molecules by a predicate.
class FilteredSource : public Source {
public:
    /// \brief Construct a filtered source.
    ///
    /// \param upstream The upstream source to read from.
    /// \param pred Predicate that returns true for molecules to keep.
    FilteredSource(std::unique_ptr<Source> upstream,
                   std::function<bool(const OEChem::OEMolBase&)> pred)
        : upstream_(std::move(upstream)), pred_(std::move(pred)) {}

    VALLIS_IO_HOT bool Next(OEChem::OEGraphMol& mol) override {
        while (upstream_->Next(mol)) {
            if (pred_(mol)) return true;
        }
        return false;
    }

    VALLIS_IO_HOT bool Next(OEChem::OEMolBase& mol) override {
        while (upstream_->Next(mol)) {
            if (pred_(mol)) return true;
        }
        return false;
    }

    bool CanResynchronize() const override { return upstream_ && upstream_->CanResynchronize(); }

    std::optional<std::uint64_t> Position() override {
        return upstream_ ? upstream_->Position() : std::nullopt;
    }

    ReadResult TryNext(OEChem::OEMolBase& mol) override {
        // Loop on upstream TryNext(); pass RECORD_ERROR and END_OF_STREAM through
        // UNCHANGED (including message and resynchronized). Apply the predicate
        // only on OK, continuing the loop when the predicate rejects.
        for (;;) {
            ReadResult result = upstream_->TryNext(mol);
            if (result.status != ReadStatus::OK) {
                // Non-OK: pass through unchanged (EOF or error)
                return result;
            }
            if (pred_(mol)) {
                // OK and passes predicate: return it
                return result;
            }
            // OK but rejected by predicate: continue loop
        }
    }

    /// Collapse a second predicate into this filter, returning a new
    /// FilteredSource that combines both predicates.
    std::unique_ptr<Source> CollapseWith(std::function<bool(const OEChem::OEMolBase&)> other_pred) {
        auto combined = [p1 = std::move(pred_), p2 = std::move(other_pred)](
                            const OEChem::OEMolBase& mol) { return p1(mol) && p2(mol); };
        return std::make_unique<FilteredSource>(std::move(upstream_), std::move(combined));
    }

private:
    std::unique_ptr<Source> upstream_;
    std::function<bool(const OEChem::OEMolBase&)> pred_;
};

// ============================================================================
// TransformedSource — applies a function to each molecule
// ============================================================================

/// \brief Source adapter that transforms molecules in-place.
class TransformedSource : public Source {
public:
    /// \brief Construct a transformed source.
    ///
    /// \param upstream The upstream source to read from.
    /// \param fn Transformation function applied to each molecule.
    TransformedSource(std::unique_ptr<Source> upstream, std::function<void(OEChem::OEMolBase&)> fn)
        : upstream_(std::move(upstream)), fn_(std::move(fn)) {}

    VALLIS_IO_HOT bool Next(OEChem::OEGraphMol& mol) override {
        if (!upstream_->Next(mol)) return false;
        fn_(mol);
        return true;
    }

    VALLIS_IO_HOT bool Next(OEChem::OEMolBase& mol) override {
        // Forward the caller's OEMolBase& unchanged so the dynamic type reaches
        // the upstream source and multi-conformer records are preserved.
        if (!upstream_->Next(mol)) return false;
        fn_(mol);
        return true;
    }

    bool CanResynchronize() const override { return upstream_ && upstream_->CanResynchronize(); }

    std::optional<std::uint64_t> Position() override {
        return upstream_ ? upstream_->Position() : std::nullopt;
    }

    ReadResult TryNext(OEChem::OEMolBase& mol) override {
        // Forward upstream TryNext(); apply fn only on OK; pass non-OK through unchanged.
        ReadResult result = upstream_->TryNext(mol);
        if (result.status == ReadStatus::OK) {
            fn_(mol);
        }
        return result;
    }

private:
    std::unique_ptr<Source> upstream_;
    std::function<void(OEChem::OEMolBase&)> fn_;
};

} // namespace detail

// ============================================================================
// Pipe operators
// ============================================================================

namespace {

/// Records a pipe hands its writer, and how many the writer turned down.
struct PipeCounts {
    std::size_t total = 0;
    std::size_t rejected = 0;
};

PipeCounts pipe_into(Reader& range, Writer& writer) {
    PipeCounts counts;
    for (auto& mol : range) {
        ++counts.total;
        if (!writer.Append(mol)) ++counts.rejected;
    }
    return counts;
}

/// A pipe has no return value, so a rejected record would otherwise pass
/// without a trace beyond the sink's own per-record message, if it has one.
/// One summary, rather than a throw, keeps the records that were written.
void warn_rejected(const PipeCounts& counts, const std::string& path) {
    if (counts.rejected == 0) return;
    OESystem::OEThrow.Warning("io: %zu of %zu records were not written to %s", counts.rejected,
                              counts.total, path.c_str());
}

} // namespace

VALLIS_IO_FLATTEN void operator|(Reader&& range, Writer&& writer) {
    const PipeCounts counts = pipe_into(range, writer);
    // Copied first: Close() is where a sink reports a late failure, and the
    // summary should follow those messages.
    const std::string path = writer.Path();
    writer.Close();
    warn_rejected(counts, path);
}

VALLIS_IO_FLATTEN void operator|(Reader&& range, Writer& writer) {
    // Do not close — caller owns the writer.
    warn_rejected(pipe_into(range, writer), writer.Path());
}

// ============================================================================
// Functional combinators
// ============================================================================

Reader filter(Reader&& range, std::function<bool(const OEChem::OEMolBase&)> pred) {
    auto source = range.ReleaseSource();

    // Filter chain collapsing: if the upstream is already a FilteredSource,
    // combine the predicates into a single filter to eliminate one virtual
    // dispatch level per molecule.
    auto* upstream_filter = dynamic_cast<detail::FilteredSource*>(source.get());
    if (upstream_filter) {
        auto combined_source = upstream_filter->CollapseWith(std::move(pred));
        source.reset();
        return Reader(std::move(combined_source));
    }

    return Reader(std::make_unique<detail::FilteredSource>(std::move(source), std::move(pred)));
}

Reader transform(Reader&& range, std::function<void(OEChem::OEMolBase&)> fn) {
    auto source = range.ReleaseSource();
    return Reader(std::make_unique<detail::TransformedSource>(std::move(source), std::move(fn)));
}

} // namespace vallis::chem::io
