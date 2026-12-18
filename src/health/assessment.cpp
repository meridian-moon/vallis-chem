#include "vallis/chem/health/assessment.h"

#include <stdexcept>

namespace vallis::chem::health {

Result Assessment::Run(const OEChem::OEMolBase& mol) const {
    if (mol.NumAtoms() > 0 && mol.GetDimension() != 3) {
        throw std::invalid_argument(GetName() + ": the molecule has no 3D coordinates");
    }
    const Context ctx(mol);
    return Assess(ctx);
}

} // namespace vallis::chem::health
