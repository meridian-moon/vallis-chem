#ifndef VALLIS_FINGERPRINT_OPENEYE_H
#define VALLIS_FINGERPRINT_OPENEYE_H

#include "vallis/chem/fingerprint/fingerprint.h"

#include <oegraphsim.h>

namespace vallis::chem::fingerprint {

/// \brief Convert an OpenEye fingerprint into dense binary Fingerprint storage.
fingerprint::Fingerprint from_openeye(const OEGraphSim::OEFingerPrint& fp);

/// \brief Convert a dense binary Fingerprint back to OEFingerPrint.
///
/// \throws std::invalid_argument: When the fingerprint's spec does not carry a
///     resolvable OpenEye fingerprint type.
OEGraphSim::OEFingerPrint to_openeye(const fingerprint::Fingerprint& fp);

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_OPENEYE_H
