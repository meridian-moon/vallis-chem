/**
 * @file bundled_patterns.h
 * @brief The pattern files compiled into the library; private to desalt.
 */

#ifndef VALLIS_DESALT_BUNDLED_PATTERNS_H
#define VALLIS_DESALT_BUNDLED_PATTERNS_H

#include <string_view>

namespace vallis::chem::desalt::detail {

/// The text of data/salts.smarts, defined in the generated bundled_patterns.cpp.
std::string_view bundled_salts_text();

/// The text of data/solvents.smarts, defined in the generated bundled_patterns.cpp.
std::string_view bundled_solvents_text();

} // namespace vallis::chem::desalt::detail

#endif // VALLIS_DESALT_BUNDLED_PATTERNS_H
