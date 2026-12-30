#include "vallis/chem/detail/sequence/identity.h"

#include "check_alignment.h"

#include <cstddef>

namespace vallis::chem::detail::sequence {

double identity(const Alignment& alignment, std::string_view a, std::string_view b,
                const IdentityOptions& options) {
    check_alignment(alignment, a, b, "identity");
    const auto ignored = [&options](char letter) {
        return options.ignore.find(letter) != std::string::npos;
    };
    const auto wild = [&options](char letter) {
        return options.wildcard && letter == *options.wildcard;
    };
    std::size_t columns = 0;
    std::size_t identical = 0;
    // The counted columns [first, last) from the first identical one to the last.
    std::size_t first = 0;
    std::size_t last = 0;
    std::size_t i = alignment.a_begin;
    std::size_t j = alignment.b_begin;
    for (const Run& run : alignment.runs) {
        const bool in_a = run.kind != RunKind::B_ONLY;
        const bool in_b = run.kind != RunKind::A_ONLY;
        for (std::size_t k = 0; k < run.length; ++k, i += in_a ? 1 : 0, j += in_b ? 1 : 0) {
            if ((in_a && ignored(a[i])) || (in_b && ignored(b[j]))) {
                continue;
            }
            if ((in_a && wild(a[i])) || (in_b && wild(b[j])) || (in_a && in_b && a[i] == b[j])) {
                first = identical == 0 ? columns : first;
                last = columns + 1;
                ++identical;
            }
            ++columns;
        }
    }
    const std::size_t counted = options.include_end_gaps ? columns : last - first;
    return counted == 0 ? 0.0 : static_cast<double>(identical) / static_cast<double>(counted);
}

} // namespace vallis::chem::detail::sequence
