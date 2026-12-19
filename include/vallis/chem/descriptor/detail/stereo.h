#ifndef VALLIS_DESCRIPTOR_DETAIL_STEREO_H
#define VALLIS_DESCRIPTOR_DETAIL_STEREO_H

#include <cstdint>

#include <oechem.h>

namespace vallis::chem::descriptor::detail {

enum class AtomStereoLabel : std::uint8_t {
    NONE,
    S,
    R,
    UNKNOWN,
};

enum class BondStereoLabel : std::uint8_t {
    NONE,
    E,
    Z,
    UNKNOWN,
};

AtomStereoLabel perceive_atom_stereo(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase& atom);

BondStereoLabel perceive_bond_stereo(const OEChem::OEMolBase& mol, const OEChem::OEBondBase& bond);

std::uint32_t atom_pair_chirality_bits(AtomStereoLabel label);

std::uint32_t morgan_atom_chirality_value(AtomStereoLabel label);

std::int32_t morgan_double_bond_stereo_value(BondStereoLabel label);

} // namespace vallis::chem::descriptor::detail

#endif // VALLIS_DESCRIPTOR_DETAIL_STEREO_H
