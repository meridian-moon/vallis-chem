/**
 * @file fingerprint_family.h
 * @brief The OpenEye fingerprint type a FingerprintComparison ``fp_type`` names.
 *
 * Private to the comparison implementations: not installed, not exposed through SWIG.
 * Declared here rather than in an anonymous namespace so the spelling rules can be
 * tested on their own, as storage_overflow.h and compare_unordered.h do for theirs.
 */

#ifndef VALLIS_DISTANCE_SRC_FINGERPRINT_FAMILY_H
#define VALLIS_DISTANCE_SRC_FINGERPRINT_FAMILY_H

#include <optional>
#include <string>

#include "vallis/chem/fingerprint/openeye_generator.h"

namespace vallis::chem::distance::detail {

/**
 * @brief Map an ``fp_type`` to the OpenEye fingerprint type it names, if any.
 *
 * ASCII case is folded, so ``"CIRCULAR"`` and ``"Tree"`` are accepted. LINGO is
 * not among the types: its width varies from molecule to molecule, so it is not a
 * fixed-width bit vector.
 *
 * :param fp_type: The ``FingerprintOptions::fp_type`` as the caller spelled it.
 * :returns: The OpenEye type, or ``std::nullopt`` for any other name.
 */
std::optional<fingerprint::OpenEyeType> openeye_type(const std::string& fp_type);

} // namespace vallis::chem::distance::detail

#endif // VALLIS_DISTANCE_SRC_FINGERPRINT_FAMILY_H
