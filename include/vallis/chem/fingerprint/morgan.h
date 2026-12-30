#ifndef VALLIS_FINGERPRINT_MORGAN_H
#define VALLIS_FINGERPRINT_MORGAN_H

#include "vallis/chem/fingerprint/bit_mapping.h"
#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/sparse.h"

#include <oechem.h>
#include <cstdint>
#include <vector>

namespace vallis::chem::fingerprint {

/// \brief Public options for RDKit-compatible Morgan fingerprints.
struct MorganOptions {
    /// Largest environment radius, in bonds.
    std::uint32_t radius = 2;
    /// Size of the folded fingerprint in bits.
    std::uint32_t num_bits = 2048;
    /// Whether stereochemistry distinguishes features.
    bool use_chirality = false;
    /// Whether atoms start from pharmacophore features rather than from their connectivity.
    bool use_features = false;
    /// Whether bond orders distinguish environments.
    bool use_bond_types = true;
    /// Whether to skip environments centred on an atom whose invariant is zero.
    bool only_nonzero_invariants = false;
    /// Whether ring membership is part of an atom's invariant.
    bool include_ring_membership = true;
    /// Whether to keep an environment that covers the same bonds as an earlier one.
    bool include_redundant_environments = false;
    /// Whether a binary fingerprint also encodes how often a feature occurs.
    bool count_simulation = false;
    /// Counts at which a feature sets one more bit, when count_simulation is on.
    std::vector<std::uint32_t> count_bounds{1u, 2u, 4u, 8u};
};

/// \cond VALLIS_FINGERPRINT_BINDING_DETAIL
/// \brief Benchmark-only native stage timing summary for Morgan generation.
struct MorganProfile {
    double graph_seconds = 0.0;
    double invariant_seconds = 0.0;
    double radius_zero_seconds = 0.0;
    double neighborhood_seconds = 0.0;
    double duplicate_seconds = 0.0;
    double bit_folding_seconds = 0.0;
    std::uint32_t atom_count = 0;
    std::uint32_t bond_count = 0;
    std::uint32_t event_count = 0;
    std::uint32_t on_bit_count = 0;

    /// \brief Return the sum of measured native stage times.
    double TotalSeconds() const;
};
/// \endcond

/// \brief Dense binary Morgan fingerprint plus separate environment mappings.
class MappedFingerprint {
public:
    MappedFingerprint() = default;
    MappedFingerprint(fingerprint::Fingerprint fingerprint, BitMapping mapping);

    /// \brief Return the generated fingerprint by value.
    fingerprint::Fingerprint Fingerprint() const;

    /// \brief Return the generated bit environment mappings by value.
    BitMapping Mapping() const;

private:
    fingerprint::Fingerprint fingerprint_;
    BitMapping mapping_;
};

/// \brief Sparse binary Morgan fingerprint plus separate environment mappings.
class MappedSparseFingerprint {
public:
    MappedSparseFingerprint() = default;
    MappedSparseFingerprint(SparseFingerprint fingerprint, BitMapping mapping);

    /// \brief Return the generated sparse fingerprint by value.
    SparseFingerprint Fingerprint() const;

    /// \brief Return the generated bit environment mappings by value.
    BitMapping Mapping() const;

private:
    SparseFingerprint fingerprint_;
    BitMapping mapping_;
};

/// \brief Folded count Morgan fingerprint plus separate environment mappings.
class MappedCountFingerprint {
public:
    MappedCountFingerprint() = default;
    MappedCountFingerprint(CountFingerprint fingerprint, BitMapping mapping);

    /// \brief Return the generated counted fingerprint by value.
    CountFingerprint Fingerprint() const;

    /// \brief Return the generated bit environment mappings by value.
    BitMapping Mapping() const;

private:
    CountFingerprint fingerprint_;
    BitMapping mapping_;
};

/// \brief Sparse count Morgan fingerprint plus separate environment mappings.
class MappedSparseCountFingerprint {
public:
    MappedSparseCountFingerprint() = default;
    MappedSparseCountFingerprint(CountFingerprint fingerprint, BitMapping mapping);

    /// \brief Return the generated sparse counted fingerprint by value.
    CountFingerprint Fingerprint() const;

    /// \brief Return the generated bit environment mappings by value.
    BitMapping Mapping() const;

private:
    CountFingerprint fingerprint_;
    BitMapping mapping_;
};

/// \brief Reusable generator for RDKit-compatible dense Morgan fingerprints.
class MorganGenerator : public Generator {
public:
    /// \brief Construct a reusable generator from validated Morgan options.
    ///
    /// \param options Morgan generation options.
    /// \throws std::invalid_argument: When the requested options are unsupported
    ///     or invalid.
#ifdef SWIG
    explicit MorganGenerator(MorganOptions options);
#else
    explicit MorganGenerator(MorganOptions options = MorganOptions{});
#endif

    /// \brief Generate a folded dense binary Morgan fingerprint.
    ///
    /// Count-simulation options are supported because they still produce dense
    /// binary output. Mapping output remains on the free-function APIs.
    ///
    /// \param mol Molecule to fingerprint.
    /// \returns Dense binary Morgan fingerprint.
    fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const override;

    /// \brief Generate a sparse binary Morgan fingerprint, as \c morgan_sparse does.
    ///
    /// \throws std::invalid_argument: When the options ask for count simulation.
    SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const override;

    /// \brief Generate a folded count Morgan fingerprint, as \c morgan_count does.
    ///
    /// \throws std::invalid_argument: When the options ask for count simulation.
    CountFingerprint Count(const OEChem::OEMolBase& mol) const override;

    fingerprint::Spec BinarySpec() const override;

    /// \brief Return the sparse binary spec.
    ///
    /// \throws std::invalid_argument: When the options ask for count simulation, so a sparse
    ///     batch build fails before it reads a record.
    fingerprint::Spec SparseSpec() const override;

    /// \brief Return the count spec.
    ///
    /// \throws std::invalid_argument: When the options ask for count simulation, so a count
    ///     batch build fails before it reads a record.
    fingerprint::Spec CountSpec() const override;

    /// \brief Generate an unfolded count Morgan fingerprint, as \c morgan_sparse_count does.
    ///
    /// \throws std::invalid_argument: When the options ask for count simulation.
    CountFingerprint SparseCount(const OEChem::OEMolBase& mol) const override;

    /// \brief Return the unfolded count spec.
    ///
    /// \throws std::invalid_argument: When the options ask for count simulation, so an
    ///     unfolded count batch build fails before it reads a record.
    fingerprint::Spec SparseCountSpec() const override;

    /// \brief Return the normalized generator options.
    const MorganOptions& Options() const;

private:
    MorganOptions options_;
    fingerprint::Spec binary_spec_;
};

/// \brief Generate an RDKit-compatible folded binary Morgan fingerprint.
///
/// The production implementation is this library's own; RDKit is used only by
/// conformance tests.
///
/// \param mol Molecule to fingerprint.
/// \param options Morgan generation options.
/// \returns Dense binary Morgan fingerprint.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
fingerprint::Fingerprint morgan(const OEChem::OEMolBase& mol, const MorganOptions& options);
#else
fingerprint::Fingerprint morgan(const OEChem::OEMolBase& mol,
                                const MorganOptions& options = MorganOptions{});
#endif

/// \brief Generate a folded binary Morgan fingerprint with bit provenance mappings.
///
/// Mapping output records RDKit-style ``bitInfoMap`` entries for normal binary
/// and count-simulated binary Morgan output. Each mapped bit stores the center
/// atom id and Morgan radius for every environment that generated that bit.
///
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
MappedFingerprint morgan_with_mapping(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
MappedFingerprint morgan_with_mapping(const OEChem::OEMolBase& mol,
                                      const MorganOptions& options = MorganOptions{});
#endif

/// \brief Generate an RDKit-compatible folded count Morgan fingerprint.
///
/// Counts are accumulated from the same atom-environment events used by the
/// binary generator, then folded by ``raw_id % num_bits``.
/// Count simulation is only defined for binary Morgan output and is rejected
/// for this API.
///
/// \param mol Molecule to fingerprint.
/// \param options Morgan generation options.
/// \returns Sparse counted Morgan fingerprint.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
CountFingerprint morgan_count(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
CountFingerprint morgan_count(const OEChem::OEMolBase& mol,
                              const MorganOptions& options = MorganOptions{});
#endif

/// \brief Generate a folded count Morgan fingerprint with bit provenance mappings.
///
/// Mapping keys are folded count ids and mapping values record RDKit-style
/// ``bitInfoMap`` entries for each atom environment contributing to the count.
/// Count simulation is only defined for binary Morgan output and is rejected
/// for this API.
///
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
MappedCountFingerprint morgan_count_with_mapping(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
MappedCountFingerprint morgan_count_with_mapping(const OEChem::OEMolBase& mol,
                                                 const MorganOptions& options = MorganOptions{});
#endif

/// \brief Generate an RDKit-compatible sparse count Morgan fingerprint.
///
/// Counts are accumulated from raw atom-environment identifiers without
/// folding by ``num_bits``. This matches RDKit's sparse count Morgan output.
///
/// \param mol Molecule to fingerprint.
/// \param options Morgan generation options.
/// \returns Sparse counted Morgan fingerprint keyed by raw environment id.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
CountFingerprint morgan_sparse_count(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
CountFingerprint morgan_sparse_count(const OEChem::OEMolBase& mol,
                                     const MorganOptions& options = MorganOptions{});
#endif

/// \brief Generate a sparse count Morgan fingerprint with raw bit mappings.
///
/// Mapping keys are raw Morgan environment identifiers, matching RDKit sparse
/// count Morgan bit-info output.
///
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
MappedSparseCountFingerprint morgan_sparse_count_with_mapping(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
MappedSparseCountFingerprint morgan_sparse_count_with_mapping(
    const OEChem::OEMolBase& mol, const MorganOptions& options = MorganOptions{});
#endif

/// \brief Generate an RDKit-compatible sparse binary Morgan fingerprint.
///
/// On-bit identifiers are raw atom-environment identifiers without folding by
/// ``num_bits``. This matches RDKit's sparse binary Morgan output.
///
/// \param mol Molecule to fingerprint.
/// \param options Morgan generation options.
/// \returns Sparse binary Morgan fingerprint keyed by raw environment id.
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
SparseFingerprint morgan_sparse(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
SparseFingerprint morgan_sparse(const OEChem::OEMolBase& mol,
                                const MorganOptions& options = MorganOptions{});
#endif

/// \brief Generate a sparse binary Morgan fingerprint with raw bit mappings.
///
/// Mapping keys are raw Morgan environment identifiers, matching RDKit sparse
/// binary Morgan bit-info output.
///
/// \throws std::invalid_argument: When the requested options are unsupported
///     or invalid.
#ifdef SWIG
MappedSparseFingerprint morgan_sparse_with_mapping(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
MappedSparseFingerprint morgan_sparse_with_mapping(const OEChem::OEMolBase& mol,
                                                   const MorganOptions& options = MorganOptions{});
#endif

/// \cond VALLIS_FINGERPRINT_BINDING_DETAIL
/// \brief Profile native folded binary Morgan generation stages.
///
/// This diagnostic helper is intended for benchmark tooling. It follows the
/// same compatibility logic as ``morgan`` and reports elapsed
/// native stage times without changing public fingerprint behavior.
#ifdef SWIG
MorganProfile profile_morgan(
    const OEChem::OEMolBase& mol,
    const MorganOptions& options);
#else
MorganProfile profile_morgan(const OEChem::OEMolBase& mol,
                             const MorganOptions& options = MorganOptions{});
#endif
/// \endcond

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_MORGAN_H
