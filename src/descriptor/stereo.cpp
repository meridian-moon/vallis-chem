#include "vallis/chem/descriptor/detail/stereo.h"

namespace vallis::chem::descriptor::detail {

AtomStereoLabel perceive_atom_stereo(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase& atom) {
    const auto cip = OEChem::OEPerceiveCIPStereo(mol, &atom);
    if (cip == OEChem::OECIPAtomStereo::R) {
        return AtomStereoLabel::R;
    }
    if (cip == OEChem::OECIPAtomStereo::S) {
        return AtomStereoLabel::S;
    }
    // OpenEye reports UnspecStereo for stereogenic candidates without a
    // specified stereo label. RDKit leaves those out of chirality-aware
    // fingerprint encoding, so treat them as non-chiral here.
    return AtomStereoLabel::NONE;
}

BondStereoLabel perceive_bond_stereo(const OEChem::OEMolBase& mol, const OEChem::OEBondBase& bond) {
    const auto cip = OEChem::OEPerceiveCIPStereo(mol, &bond);
    if (cip == OEChem::OECIPBondStereo::E) {
        return BondStereoLabel::E;
    }
    if (cip == OEChem::OECIPBondStereo::Z) {
        return BondStereoLabel::Z;
    }
    // Unspecified E/Z candidates are not equivalent to RDKit's explicit
    // stereo annotations and should not perturb Morgan bond invariants.
    return BondStereoLabel::NONE;
}

std::uint32_t atom_pair_chirality_bits(AtomStereoLabel label) {
    if (label == AtomStereoLabel::R) {
        return 1u;
    }
    if (label == AtomStereoLabel::S) {
        return 2u;
    }
    return 0u;
}

std::uint32_t morgan_atom_chirality_value(AtomStereoLabel label) {
    if (label == AtomStereoLabel::R) {
        return 3u;
    }
    if (label == AtomStereoLabel::S) {
        return 2u;
    }
    return 1u;
}

std::int32_t morgan_double_bond_stereo_value(BondStereoLabel label) {
    if (label == BondStereoLabel::E) {
        return 3;
    }
    if (label == BondStereoLabel::Z) {
        return 2;
    }
    if (label == BondStereoLabel::UNKNOWN) {
        return 1;
    }
    return 0;
}

} // namespace vallis::chem::descriptor::detail
