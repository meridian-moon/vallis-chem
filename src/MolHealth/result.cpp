#include "vallis/chem/MolHealth/result.h"

namespace Vallis::MolHealth {

Status worst_status(Status a, Status b) {
    return static_cast<int>(a) >= static_cast<int>(b) ? a : b;
}

} // namespace Vallis::MolHealth
