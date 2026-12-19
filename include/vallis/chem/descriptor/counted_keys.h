#ifndef VALLIS_DESCRIPTOR_COUNTED_KEYS_H
#define VALLIS_DESCRIPTOR_COUNTED_KEYS_H

// The counted-key rows reuse the fingerprint generators' options and feature
// models, so they are declared here, in descriptor, and defined beside the
// generators in src/fingerprint/.

#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/fingerprint/atom_pair.h"
#include "vallis/chem/fingerprint/morgan.h"
#include "vallis/chem/fingerprint/topological_torsion.h"

#include <oechem.h>

namespace vallis::chem::descriptor {

/// \brief Prerequisites for topological Atom Pair descriptors.
inline constexpr Prerequisites ATOM_PAIR_PREREQUISITES = PREREQUISITE_GRAPH;

/// \brief Prerequisites for 3D coordinate-distance Atom Pair descriptors.
inline constexpr Prerequisites kDistanceAtomPairPrerequisites =
    PREREQUISITE_GRAPH | PREREQUISITE_COORDINATES_3D;

/// \brief Prerequisites for graph-only Topological Torsions descriptors.
inline constexpr Prerequisites TOPOLOGICAL_TORSION_PREREQUISITES = PREREQUISITE_GRAPH;

/// \brief Generate raw Morgan descriptors as a schema-backed counted-key row.
///
/// Descriptor keys are the same RDKit-compatible raw Morgan environment
/// identifiers used by sparse count output. Count simulation is only defined
/// for binary fingerprints and is rejected for this API. The descriptor row
/// contains one ``morgan`` column with counted integer keys.
///
/// \param mol Molecule to fingerprint.
/// \param options Morgan generation options. ``num_bits`` and count simulation
///     options do not affect descriptor output.
/// \returns Schema-backed counted integer-key Morgan descriptors.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
Row morgan(const OEChem::OEMolBase& mol, const fingerprint::MorganOptions& options);
#else
Row morgan(const OEChem::OEMolBase& mol,
           const fingerprint::MorganOptions& options = fingerprint::MorganOptions{});
#endif

/// \brief Generate raw topological Atom Pair descriptors as a schema-backed counted-key row.
///
/// The descriptor keys are this library's own unfurled Atom Pair feature identifiers
/// of the form ``smaller_atom_code_distance_larger_atom_code``. They reuse the
/// same atom-code and graph-distance model as the Atom Pair fingerprint
/// generators but do not fold into a fixed-size fingerprint domain. The
/// descriptor row contains one ``atom_pair`` column with counted string keys.
///
/// \param mol Molecule to describe.
/// \param options Atom Pair generation options. ``num_bits`` and count
///     simulation options do not affect descriptor output.
/// \returns Schema-backed counted string-key Atom Pair descriptors.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
Row atom_pair(const OEChem::OEMolBase& mol, const fingerprint::AtomPairOptions& options);
#else
Row atom_pair(const OEChem::OEMolBase& mol,
              const fingerprint::AtomPairOptions& options = fingerprint::AtomPairOptions{});
#endif

/// \brief Generate raw Topological Torsions descriptors as counted path-code keys.
///
/// Descriptor keys are this library's own canonical path-code strings such as
/// ``32_32_32_32``. They reuse the same graph-only atom-code and path model as
/// the fingerprint generators but do not fold into a fixed-size fingerprint
/// domain.
///
/// \param mol Molecule to describe.
/// \param options Topological Torsions generation options. ``num_bits`` and
///     count simulation options do not affect descriptor output.
/// \returns Schema-backed counted string-key Topological Torsions descriptors.
/// \throws std::invalid_argument: When requested options are unsupported
///     or invalid.
#ifdef SWIG
Row topological_torsion(const OEChem::OEMolBase& mol,
                        const fingerprint::TopologicalTorsionOptions& options);
#else
Row topological_torsion(const OEChem::OEMolBase& mol,
                        const fingerprint::TopologicalTorsionOptions& options =
                            fingerprint::TopologicalTorsionOptions{});
#endif

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_COUNTED_KEYS_H
