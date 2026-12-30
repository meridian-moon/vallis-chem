#pragma once

#include "vallis/chem/detail/sequence/align.h"

#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>

namespace vallis::chem::detail::sequence {

/// \brief Throw std::invalid_argument unless every column of `alignment` is a position of `a`
/// and `b`, so that walking its runs never reads out of bounds.
inline void check_alignment(const Alignment& alignment, std::string_view a, std::string_view b,
                            const char* caller) {
    const auto reject = [caller](const char* reason) {
        throw std::invalid_argument(std::string(caller) + ": " + reason);
    };
    if (alignment.a_begin > alignment.a_end || alignment.a_end > a.size() ||
        alignment.b_begin > alignment.b_end || alignment.b_end > b.size()) {
        reject("an alignment span does not lie in its sequence");
    }
    // Counted down from the spans, because a sum of run lengths could wrap around.
    std::size_t a_left = alignment.a_end - alignment.a_begin;
    std::size_t b_left = alignment.b_end - alignment.b_begin;
    for (const Run& run : alignment.runs) {
        if (run.kind != RunKind::MATCH && run.kind != RunKind::A_ONLY &&
            run.kind != RunKind::B_ONLY) {
            reject("an alignment run has an unknown kind");
        }
        if ((run.kind != RunKind::B_ONLY && run.length > a_left) ||
            (run.kind != RunKind::A_ONLY && run.length > b_left)) {
            reject("the alignment runs are longer than the spans");
        }
        a_left -= run.kind != RunKind::B_ONLY ? run.length : 0;
        b_left -= run.kind != RunKind::A_ONLY ? run.length : 0;
    }
    if (a_left != 0 || b_left != 0) {
        reject("the alignment runs are shorter than the spans");
    }
}

} // namespace vallis::chem::detail::sequence
