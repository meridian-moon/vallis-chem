#ifndef VALLIS_FINGERPRINT_ATOM_PAIR_H
#define VALLIS_FINGERPRINT_ATOM_PAIR_H

#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/sparse.h"

#include <oechem.h>
#include <cstdint>
#include <vector>

namespace vallis::chem::fingerprint {

/// \brief Public options for RDKit-compatible topological Atom Pair fingerprints.
struct AtomPairOptions {
    /// Shortest pair distance, in bonds.
    std::uint32_t min_distance = 1;
    /// Longest pair distance, in bonds.
    std::uint32_t max_distance = 30;
    /// Size of the folded fingerprint in bits.
    std::uint32_t num_bits = 2048;
    /// Whether stereochemistry distinguishes features.
    bool use_chirality = false;
    /// \brief RDKit compatibility flag.
    ///
    /// ``true`` selects topological graph distances. ``false`` selects
    /// RDKit's 3D coordinate-distance Atom Pair model, which is represented as
    /// a separate Distance Atom Pair concept and is not implemented yet.
    bool use_2d = true;
    /// Whether a binary fingerprint also encodes how often a feature occurs.
    bool count_simulation = true;
    /// Counts at which a feature sets one more bit, when count_simulation is on.
    std::vector<std::uint32_t> count_bounds{1u, 2u, 4u, 8u};
};

/// \brief Benchmark-only native stage timing summary for Atom Pair generation.
struct AtomPairProfile {
    double molecule_preparation_seconds = 0.0;
    double graph_seconds = 0.0;
    double atom_code_seconds = 0.0;
    double distance_seconds = 0.0;
    double pair_enumeration_seconds = 0.0;
    double bit_folding_seconds = 0.0;
    std::uint32_t atom_count = 0;
    std::uint32_t event_count = 0;
    std::uint32_t on_bit_count = 0;

    /// \brief Return the sum of measured native stage times.
    double TotalSeconds() const;
};

/// \brief Reusable generator for RDKit-compatible dense topological Atom Pair fingerprints.
class AtomPairGenerator : public Generator {
public:
    /// \brief Construct a reusable generator from validated Atom Pair options.
    ///
    /// \param options Atom Pair generation options.
    /// \throws std::invalid_argument: When the requested options are unsupported
    ///     or invalid.
#ifdef SWIG
    explicit AtomPairGenerator(AtomPairOptions options);
#else
    explicit AtomPairGenerator(AtomPairOptions options = AtomPairOptions{});
#endif

    /// \brief Generate a folded dense binary topological Atom Pair fingerprint.
    ///
    /// Count-simulation options are supported because they still produce dense
    /// binary output.
    ///
    /// \param mol Molecule to fingerprint.
    /// \returns Dense binary topological Atom Pair fingerprint.
    fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const override;

    /// \brief Generate a sparse binary Atom Pair fingerprint, as \c atom_pair_sparse does.
    SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const override;

    /// \brief Generate a folded count Atom Pair fingerprint, as \c atom_pair_count does.
    CountFingerprint Count(const OEChem::OEMolBase& mol) const override;

    fingerprint::Spec BinarySpec() const override;
    fingerprint::Spec SparseSpec() const override;
    fingerprint::Spec CountSpec() const override;

    /// \brief Generate an unfolded count Atom Pair fingerprint, as \c atom_pair_sparse_count
    /// does, which ignores the count-simulation options.
    CountFingerprint SparseCount(const OEChem::OEMolBase& mol) const override;

    fingerprint::Spec SparseCountSpec() const override;

    /// \brief Return the normalized generator options.
    const AtomPairOptions& Options() const;

private:
    AtomPairOptions options_;
    fingerprint::Spec binary_spec_;
};

/// \brief Generate an RDKit-compatible folded binary topological Atom Pair fingerprint.
///
/// The production implementation is this library's own; RDKit is used only by
/// conformance tests.
///
/// \param mol Molecule to fingerprint.
/// \param options Atom Pair generation options.
/// \returns Dense binary topological Atom Pair fingerprint.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
fingerprint::Fingerprint atom_pair(
    const OEChem::OEMolBase& mol,
    const AtomPairOptions& options);
#else
fingerprint::Fingerprint atom_pair(const OEChem::OEMolBase& mol,
                                   const AtomPairOptions& options = AtomPairOptions{});
#endif

/// \brief Generate an RDKit-compatible folded count topological Atom Pair fingerprint.
///
/// Counts are accumulated from the same atom-pair events used by the binary
/// generator, then folded by ``raw_id % num_bits``. Count simulation is a
/// binary-output concern and is normalized away for counted fingerprints.
///
/// \param mol Molecule to fingerprint.
/// \param options Atom Pair generation options.
/// \returns Sparse counted Atom Pair fingerprint.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
CountFingerprint atom_pair_count(
    const OEChem::OEMolBase& mol,
    const AtomPairOptions& options);
#else
CountFingerprint atom_pair_count(const OEChem::OEMolBase& mol,
                                 const AtomPairOptions& options = AtomPairOptions{});
#endif

/// \brief Generate an RDKit-compatible sparse binary topological Atom Pair fingerprint.
///
/// Sparse topological Atom Pair fingerprints use RDKit's fixed sparse result size and keep
/// count simulation enabled by default, matching
/// ``GetAtomPairGenerator(...).GetSparseFingerprint()``.
///
/// \param mol Molecule to fingerprint.
/// \param options Atom Pair generation options.
/// \returns Sparse binary Atom Pair fingerprint.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
SparseFingerprint atom_pair_sparse(
    const OEChem::OEMolBase& mol,
    const AtomPairOptions& options);
#else
SparseFingerprint atom_pair_sparse(const OEChem::OEMolBase& mol,
                                   const AtomPairOptions& options = AtomPairOptions{});
#endif

/// \brief Generate an RDKit-compatible sparse count topological Atom Pair fingerprint.
///
/// Sparse count topological Atom Pair fingerprints use RDKit's fixed raw Atom Pair
/// identifier domain. Count simulation is a binary-output concern and is
/// ignored for this counted output, matching
/// ``GetAtomPairGenerator(...).GetSparseCountFingerprint()``.
///
/// \param mol Molecule to fingerprint.
/// \param options Atom Pair generation options.
/// \returns Sparse counted Atom Pair fingerprint.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
CountFingerprint atom_pair_sparse_count(
    const OEChem::OEMolBase& mol,
    const AtomPairOptions& options);
#else
CountFingerprint atom_pair_sparse_count(const OEChem::OEMolBase& mol,
                                        const AtomPairOptions& options = AtomPairOptions{});
#endif

/// \brief Profile native folded binary Atom Pair generation stages.
///
/// This diagnostic helper is intended for benchmark tooling. It follows the
/// same compatibility logic as ``atom_pair`` and reports elapsed
/// native stage times without changing public fingerprint behavior.
#ifdef SWIG
AtomPairProfile profile_atom_pair(
    const OEChem::OEMolBase& mol,
    const AtomPairOptions& options);
#else
AtomPairProfile profile_atom_pair(const OEChem::OEMolBase& mol,
                                  const AtomPairOptions& options = AtomPairOptions{});
#endif

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_ATOM_PAIR_H
