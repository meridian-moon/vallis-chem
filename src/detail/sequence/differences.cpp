#include "vallis/chem/detail/sequence/differences.h"

#include "check_alignment.h"

#include <cstddef>

namespace vallis::chem::detail::sequence {

namespace {

/// The runs without empty ones and with neighbours of one kind joined.
std::vector<Run> joined_runs(const std::vector<Run>& runs) {
    std::vector<Run> joined;
    for (const Run& run : runs) {
        if (run.length == 0) {
            continue;
        }
        if (!joined.empty() && joined.back().kind == run.kind) {
            joined.back().length += run.length;
        } else {
            joined.push_back(run);
        }
    }
    return joined;
}

} // namespace

std::vector<Difference> differences(const Alignment& alignment, std::string_view a,
                                    std::string_view b) {
    check_alignment(alignment, a, b, "differences");
    const std::vector<Run> runs = joined_runs(alignment.runs);
    // With no MATCH run both stay at runs.size(), which makes every run terminal.
    std::size_t first_match = runs.size();
    std::size_t last_match = runs.size();
    for (std::size_t r = 0; r < runs.size(); ++r) {
        if (runs[r].kind == RunKind::MATCH) {
            first_match = first_match == runs.size() ? r : first_match;
            last_match = r;
        }
    }

    std::vector<Difference> found;
    std::size_t i = alignment.a_begin;
    std::size_t j = alignment.b_begin;
    for (std::size_t r = 0; r < runs.size();) {
        if (runs[r].kind == RunKind::MATCH) {
            for (std::size_t k = 0; k < runs[r].length; ++k, ++i, ++j) {
                if (a[i] != b[j]) {
                    found.push_back({DifferenceKind::SUBSTITUTION, false, i, i + 1, j, j + 1});
                }
            }
            ++r;
            continue;
        }
        const bool terminal = first_match == runs.size() || r < first_match || r > last_match;
        const std::size_t a_begin = i;
        const std::size_t b_begin = j;
        // A terminal run stands alone; inside, every run up to the next MATCH belongs to one
        // difference.
        do {
            i += runs[r].kind == RunKind::A_ONLY ? runs[r].length : 0;
            j += runs[r].kind == RunKind::B_ONLY ? runs[r].length : 0;
            ++r;
        } while (!terminal && runs[r].kind != RunKind::MATCH);
        DifferenceKind kind = DifferenceKind::DELINS;
        if (i == a_begin) {
            kind = DifferenceKind::INSERTION;
        } else if (j == b_begin) {
            kind = DifferenceKind::DELETION;
        }
        found.push_back({kind, terminal, a_begin, i, b_begin, j});
    }
    return found;
}

} // namespace vallis::chem::detail::sequence
