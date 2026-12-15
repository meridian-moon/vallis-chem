#ifndef OEHEALTH_SRC_GEOMETRY_MEASURE_H
#define OEHEALTH_SRC_GEOMETRY_MEASURE_H

#include "oehealth/context.h"

#include <oechem.h>

#include <array>
#include <cstddef>
#include <optional>

namespace OEHEALTH::geometry {

/// \brief C(i)-N(j) distances at or above this, in angstroms, are chain breaks.
constexpr double PEPTIDE_BOND_CUTOFF = 2.5;

/// \brief Coordinates of an atom in the active conformer, in double precision.
///
/// OEGetDistance and friends compute in single precision; measuring from
/// double coordinates keeps threshold boundaries exact for molecules that
/// store doubles (OEMCMolType::DoubleCartesian).
std::array<double, 3> coordinates(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* atom);

/// \brief Distance between two atoms, in angstroms.
double distance(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* a,
                const OEChem::OEAtomBase* b);

/// \brief Angle a-b-c with b as the vertex, in degrees.
double angle_degrees(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* a,
                     const OEChem::OEAtomBase* b, const OEChem::OEAtomBase* c);

/// \brief Whether the angle a-b-c, with b as the vertex, is defined.
///
/// False when any coordinate is not finite, or when a or c lies within
/// 1e-6 A of b: an arm of zero length has no direction, and atan2(0, 0)
/// would return an arbitrary 0 or 180 degrees depending on signed zeros.
bool angle_defined(const std::array<double, 3>& a, const std::array<double, 3>& b,
                   const std::array<double, 3>& c);

/// \brief Torsion a-b-c-d in degrees, in (-180, 180], IUPAC sign convention.
double torsion_degrees(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* a,
                       const OEChem::OEAtomBase* b, const OEChem::OEAtomBase* c,
                       const OEChem::OEAtomBase* d);

/// \brief Torsion through four points in degrees, in (-180, 180], IUPAC sign convention.
double torsion_degrees(const std::array<double, 3>& a, const std::array<double, 3>& b,
                       const std::array<double, 3>& c, const std::array<double, 3>& d);

/// \brief Whether the torsion through four points is defined.
///
/// False when any coordinate is not finite, or when a, b, c or b, c, d are
/// collinear (coincident points included): there atan2(0, 0) would return an
/// arbitrary 0 degrees.
bool torsion_defined(const std::array<double, 3>& a, const std::array<double, 3>& b,
                     const std::array<double, 3>& c, const std::array<double, 3>& d);

/// \brief Distance between two points, in angstroms.
double point_distance(const std::array<double, 3>& a, const std::array<double, 3>& b);

/// \brief Place a point d from three reference points.
///
/// d is \p bond from c, the angle b-c-d is \p angle, and the torsion a-b-c-d
/// is \p torsion (degrees, the sign convention of torsion_degrees). The
/// construction is the one cctbx's cbetadev.py uses to build an ideal C-beta.
/// It needs b and c apart and a, b, c not collinear; otherwise there is no
/// direction to build in and the result is NaN, which callers skip.
std::array<double, 3> place_atom(const std::array<double, 3>& a, const std::array<double, 3>& b,
                                 const std::array<double, 3>& c, double bond, double angle,
                                 double torsion);

/// \brief Signed volume (a - center) . [(b - center) x (c - center)], in cubic angstroms.
double chiral_volume(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* center,
                     const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b,
                     const OEChem::OEAtomBase* c);

/// \brief The peptide successor of residue i, if it has one.
///
/// Residue j is the successor when it is the next entry in the residue
/// table, both are standard amino acids with the same chain id, C(i) and
/// N(j) are present, and their distance is under PEPTIDE_BOND_CUTOFF.
std::optional<std::size_t> peptide_successor(const StructureContext& ctx, std::size_t i);

/// \brief The peptide predecessor of residue j, if it has one.
std::optional<std::size_t> peptide_predecessor(const StructureContext& ctx, std::size_t j);

} // namespace OEHEALTH::geometry

#endif // OEHEALTH_SRC_GEOMETRY_MEASURE_H
