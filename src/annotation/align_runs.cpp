#include "align_runs.h"

#include "vallis/chem/detail/sequence/align.h"

#include <cstddef>

namespace vallis::chem::annotation {

namespace {

namespace sequence = vallis::chem::detail::sequence;

RunType run_type(sequence::RunKind kind) {
    switch (kind) {
        case sequence::RunKind::MATCH:
            return RunType::MATCH;
        case sequence::RunKind::A_ONLY:
            return RunType::REFERENCE_ONLY;
        default:
            return RunType::CONSTRUCT_ONLY;
    }
}

/// The aligner's runs with the 1-based positions of annotation's run type.
std::vector<Run> placed_runs(const std::vector<sequence::Run>& runs) {
    std::vector<Run> placed;
    placed.reserve(runs.size());
    int reference_position = 1;
    int construct_position = 1;
    for (const sequence::Run& run : runs) {
        const RunType type = run_type(run.kind);
        const int length = static_cast<int>(run.length);
        const bool in_reference = type != RunType::CONSTRUCT_ONLY;
        const bool in_construct = type != RunType::REFERENCE_ONLY;
        placed.push_back(Run{type, in_reference ? reference_position : -1,
                             in_construct ? construct_position : -1, length});
        reference_position += in_reference ? length : 0;
        construct_position += in_construct ? length : 0;
    }
    return placed;
}

} // namespace

std::vector<Run> align_runs(const std::string& reference, const std::string& construct,
                            AlignmentMode mode, int gap_open, int gap_extend) {
    const sequence::GapCost gap{static_cast<double>(gap_open), static_cast<double>(gap_extend)};
    const sequence::GapCost free{0.0, 0.0};
    sequence::AlignOptions options;
    options.internal = gap;
    if (mode == AlignmentMode::SEMI_GLOBAL) {
        options.end_gaps = sequence::EndGapCosts{free, free, gap, gap};
    }
    std::vector<sequence::Alignment> alignments = sequence::align(reference, construct, options);
    if (alignments.empty()) {
        // The aligner has no alignment for an empty sequence; the other one is a single run.
        std::vector<sequence::Run> runs;
        if (!reference.empty()) {
            runs.push_back({sequence::RunKind::A_ONLY, reference.size()});
        } else if (!construct.empty()) {
            runs.push_back({sequence::RunKind::B_ONLY, construct.size()});
        }
        return placed_runs(runs);
    }
    if (options.end_gaps && gap == free &&
        alignments.front().runs.back().kind == sequence::RunKind::B_ONLY) {
        // Gaps that cost nothing free the construct's trailing end too, and the aligner then
        // leaves construct residues over where annotation's rule is to match the last one
        // when it can. With no end settings the tie order alone decides, which does that.
        options.end_gaps.reset();
        alignments = sequence::align(reference, construct, options);
    }
    return placed_runs(alignments.front().runs);
}

} // namespace vallis::chem::annotation
