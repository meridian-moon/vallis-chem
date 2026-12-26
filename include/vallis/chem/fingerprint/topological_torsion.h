#ifndef VALLIS_FINGERPRINT_TOPOLOGICAL_TORSION_H
#define VALLIS_FINGERPRINT_TOPOLOGICAL_TORSION_H

#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/sparse.h"

#include <oechem.h>
#include <cstdint>
#include <vector>

namespace vallis::chem::fingerprint {

/// \brief Public options for RDKit-compatible Topological Torsions fingerprints.
struct TopologicalTorsionOptions {
    /// Number of atoms in each path.
    std::uint32_t torsion_atom_count = 4;
    /// Size of the folded fingerprint in bits.
    std::uint32_t num_bits = 2048;
    /// Whether stereochemistry distinguishes features.
    bool use_chirality = false;
    /// Whether a binary fingerprint also encodes how often a feature occurs.
    bool count_simulation = true;
    /// Counts at which a feature sets one more bit, when count_simulation is on.
    std::vector<std::uint32_t> count_bounds{1u, 2u, 4u, 8u};
};

/// \brief Reusable generator for folded dense binary Topological Torsions fingerprints.
class TopologicalTorsionGenerator : public Generator {
public:
    /// \brief Construct a reusable generator from validated options.
    ///
    /// \param options Topological Torsions generation options.
    /// \throws std::invalid_argument: When requested options are unsupported
    ///     or invalid.
#ifdef SWIG
    explicit TopologicalTorsionGenerator(TopologicalTorsionOptions options);
#else
    explicit TopologicalTorsionGenerator(
        TopologicalTorsionOptions options = TopologicalTorsionOptions{});
#endif

    /// \brief Generate a folded dense binary Topological Torsions fingerprint.
    ///
    /// \param mol Molecule to fingerprint.
    /// \returns Dense binary Topological Torsions fingerprint.
    fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const override;

    /// \brief Generate a sparse binary Topological Torsions fingerprint, as
    /// \c topological_torsion_sparse does.
    SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const override;

    /// \brief Generate a folded count Topological Torsions fingerprint, as
    /// \c topological_torsion_count does.
    CountFingerprint Count(const OEChem::OEMolBase& mol) const override;

    fingerprint::Spec BinarySpec() const override;
    fingerprint::Spec SparseSpec() const override;
    fingerprint::Spec CountSpec() const override;

    /// \brief Generate an unfolded count Topological Torsions fingerprint, as
    /// \c topological_torsion_sparse_count does, which ignores \c num_bits and the
    /// count-simulation options.
    CountFingerprint64 SparseCount64(const OEChem::OEMolBase& mol) const override;

    fingerprint::Spec SparseCount64Spec() const override;

    /// \brief Return the normalized generator options.
    const TopologicalTorsionOptions& Options() const;

private:
    TopologicalTorsionOptions options_;
    fingerprint::Spec binary_spec_;
};

/// \brief Generate an RDKit-compatible folded binary Topological Torsions fingerprint.
///
/// \param mol Molecule to fingerprint.
/// \param options Topological Torsions generation options.
/// \returns Dense binary Topological Torsions fingerprint.
/// \throws std::invalid_argument: When requested options are unsupported
///     or invalid.
#ifdef SWIG
fingerprint::Fingerprint topological_torsion(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options);
#else
fingerprint::Fingerprint topological_torsion(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options = TopologicalTorsionOptions{});
#endif

/// \brief Generate an RDKit-compatible folded count Topological Torsions fingerprint.
///
/// Counts are accumulated from the same torsion path events used by the binary
/// generator, then folded by ``raw_hash % num_bits``. Count simulation is a
/// binary-output concern and is normalized away for counted fingerprints.
///
/// \param mol Molecule to fingerprint.
/// \param options Topological Torsions generation options.
/// \returns Sparse counted Topological Torsions fingerprint.
/// \throws std::invalid_argument: When requested options are unsupported
///     or invalid.
#ifdef SWIG
CountFingerprint topological_torsion_count(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options);
#else
CountFingerprint topological_torsion_count(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options = TopologicalTorsionOptions{});
#endif

/// \brief Generate an RDKit-compatible sparse binary Topological Torsions fingerprint.
///
/// Sparse Topological Torsions fingerprints use RDKit's sparse result-size
/// clipping and keep count simulation enabled by default, matching
/// ``GetTopologicalTorsionGenerator(...).GetSparseFingerprint()``.
///
/// \param mol Molecule to fingerprint.
/// \param options Topological Torsions generation options.
/// \returns Sparse binary Topological Torsions fingerprint.
/// \throws std::invalid_argument: When requested options are unsupported
///     or invalid.
#ifdef SWIG
SparseFingerprint topological_torsion_sparse(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options);
#else
SparseFingerprint topological_torsion_sparse(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options = TopologicalTorsionOptions{});
#endif

/// \brief Generate an RDKit-compatible raw sparse-count Topological Torsions fingerprint.
///
/// Sparse-count Topological Torsions fingerprints use RDKit's unpacked
/// 64-bit path-code identifiers. They are intentionally separate from folded
/// ``CountFingerprint`` fingerprints because default four-atom torsion identifiers can
/// exceed the uint32_t range.
///
/// \param mol Molecule to fingerprint.
/// \param options Topological Torsions generation options. ``num_bits`` and
///     count simulation options do not affect sparse-count output.
/// \returns Sparse counted Topological Torsions fingerprint with uint64_t
///     feature identifiers.
/// \throws std::invalid_argument: When requested options are unsupported
///     or invalid.
#ifdef SWIG
CountFingerprint64 topological_torsion_sparse_count(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options);
#else
CountFingerprint64 topological_torsion_sparse_count(
    const OEChem::OEMolBase& mol,
    const TopologicalTorsionOptions& options = TopologicalTorsionOptions{});
#endif

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_TOPOLOGICAL_TORSION_H
