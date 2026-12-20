#include "vallis/chem/descriptor/calculator.h"

#include "build_pipeline.h"
#include "vallis/chem/descriptor/column_request.h"
#include "vallis/chem/descriptor/compute_context.h"
#include "vallis/chem/descriptor/detail/build.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/record_producer.h"

#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vallis::chem::descriptor {

namespace {

/// Append a chunk's rows to \p batch row by row. Append keeps its own strong guarantee,
/// and an exception here ends the build and discards the batch, so no caller sees a
/// chunk half appended.
std::function<void(std::vector<Row>&&, const chem::detail::IdentityColumns&)> append_rows(
    Batch& batch) {
    return [&batch](std::vector<Row>&& rows, const chem::detail::IdentityColumns& identity) {
        for (std::size_t row = 0; row < rows.size(); ++row) {
            batch.Append(rows[row], identity.Title(row), identity.record_indices[row]);
        }
    };
}

} // namespace

SourceEntry::SourceEntry(std::shared_ptr<const Source> source) : source(std::move(source)) {}

SourceEntry::SourceEntry(std::shared_ptr<const Source> source, Selection selection)
    : source(std::move(source)), selection(std::move(selection)) {}

Calculator::Calculator(const std::vector<SourceEntry>& entries) {
    std::vector<descriptor::Definition> merged;
    // Canonical ids already claimed by an earlier surviving column (first-wins).
    std::unordered_set<std::string> seen;
    // Merged column name to owning source, used for collision diagnostics.
    std::unordered_map<std::string, std::string> owning_source_by_name;

    plans_.reserve(entries.size());
    for (const auto& entry : entries) {
        if (!entry.source) {
            throw std::invalid_argument("DescriptorCalculator source must not be null.");
        }
        auto source_schema = entry.source->Schema();
        if (!source_schema) {
            throw std::invalid_argument("DescriptorSource returned a null schema.");
        }

        std::vector<std::size_t> indices;
        if (entry.selection) {
            indices = entry.selection->Resolve(*source_schema);
        } else {
            indices.reserve(source_schema->Size());
            for (std::size_t i = 0; i < source_schema->Size(); ++i) {
                indices.push_back(i);
            }
        }

        SourcePlan plan;
        plan.source = entry.source;
        for (const std::size_t i : indices) {
            const descriptor::Definition& def = source_schema->Definition(i);
            if (!def.canonical_id.empty() && seen.count(def.canonical_id) != 0) {
                continue; // Identical column already claimed by an earlier source.
            }
            if (owning_source_by_name.count(def.name) != 0) {
                throw std::invalid_argument("Descriptor name collision: '" + def.name +
                                            "' from source '" + def.source_name +
                                            "' collides with an earlier source; tag them with a "
                                            "shared canonical_id or narrow one out.");
            }
            const std::size_t merged_slot = merged.size();
            merged.push_back(def);
            plan.kept.emplace_back(i, merged_slot);
            owning_source_by_name.emplace(def.name, def.source_name);
            if (!def.canonical_id.empty()) {
                seen.insert(def.canonical_id);
            }
        }
        // Name exactly the surviving source columns so a source can prune the
        // rest. Sources ignore the request until later phases, so this is a
        // value-safe no-op today: everything is still computed and the kept
        // columns copied as before.
        std::vector<std::size_t> kept_source_indices;
        kept_source_indices.reserve(plan.kept.size());
        for (const auto& [src_idx, merged_slot] : plan.kept) {
            kept_source_indices.push_back(src_idx);
        }
        plan.request = ColumnRequest::Subset(std::move(kept_source_indices));
        plans_.push_back(std::move(plan));
    }

    schema_ = std::make_shared<const descriptor::Schema>(std::move(merged));
}

const descriptor::Schema& Calculator::Schema() const { return *schema_; }

std::shared_ptr<const descriptor::Schema> Calculator::SchemaPtr() const { return schema_; }

Row Calculator::Compute(const OEChem::OEMolBase& mol) const {
    RowBuilder builder(schema_);
    // One context per molecule, shared across every source, so cross-source
    // intermediates (ring perception, heavy-atom graph, ...) are computed once
    // and reused across Mordred and OpenEye. The context is a local here and is
    // never shared across molecules or threads: CalculateBatch invokes Compute
    // per row, so each parallel worker builds its own context.
    ComputeContext ctx(mol);
    for (const SourcePlan& plan : plans_) {
        if (plan.kept.empty()) {
            // A source selected or deduplicated down to nothing contributes no
            // columns; skip its Compute so it is a genuine no-op at compute time.
            continue;
        }
        const Row row = plan.source->Compute(ctx.NormalizedMol(), ctx, plan.request);
        for (const auto& [src_idx, merged_slot] : plan.kept) {
            // Copy only present source values; missing values stay missing.
            if (row.Has(src_idx)) {
                builder.Set(schema_->Definition(merged_slot).name, row.Value(src_idx));
            }
        }
    }
    return builder.Build();
}

Batch Calculator::CalculateBatch(const std::vector<const OEChem::OEMolBase*>& mols) const {
    // Reject null molecules up front, with this overload's own message: the reader
    // thread dereferences each pointer.
    for (const auto* mol : mols) {
        if (mol == nullptr) {
            throw std::invalid_argument(
                "DescriptorCalculator::CalculateBatch molecule pointers must not be null.");
        }
    }
    auto batch = Batch::Empty(schema_);
    chem::detail::run_pipeline<Row>(
        mols, [this](const OEChem::OEMolBase& mol) { return Compute(mol); }, append_rows(batch),
        chem::detail::molecule_list_options(mols.size()), {}, "descriptor");
    return batch;
}

Batch Calculator::CalculateBatch(io::Reader&& reader, const BuildOptions& options) const {
    chem::detail::ReaderProducer producer(reader);
    return detail::calculate_from_producer(*this, producer, options, {});
}

namespace detail {

Batch calculate_from_producer(const Calculator& calculator, chem::detail::RecordProducer& producer,
                              const BuildOptions& options,
                              const chem::detail::Checkpoint& checkpoint) {
    auto batch = Batch::Empty(calculator.SchemaPtr());
    // Compute makes the molecule's one ComputeContext on the worker that calls it.
    chem::detail::run_pipeline<Row>(
        producer, [&calculator](const OEChem::OEMolBase& mol) { return calculator.Compute(mol); },
        append_rows(batch), options, checkpoint, "descriptor");
    return batch;
}

} // namespace detail

} // namespace vallis::chem::descriptor
