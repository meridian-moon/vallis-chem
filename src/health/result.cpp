#include "vallis/chem/health/result.h"

namespace vallis::chem::health {

Status worst_status(Status a, Status b) {
    return static_cast<int>(a) >= static_cast<int>(b) ? a : b;
}

} // namespace vallis::chem::health
