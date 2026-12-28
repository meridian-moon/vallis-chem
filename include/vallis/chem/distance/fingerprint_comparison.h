/**
 * @file fingerprint_comparison.h
 * @brief Pairwise comparison based on molecular fingerprint similarity.
 */

#ifndef VALLIS_DISTANCE_FINGERPRINT_COMPARISON_H
#define VALLIS_DISTANCE_FINGERPRINT_COMPARISON_H

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/facts.h"

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::distance {

/**
 * @brief Configuration for fingerprint-based comparison.
 *
 * Fields are grouped by the axis they control. Per-family fields are read only
 * when the matching ``fp_type`` is selected, and per-metric fields only when the
 * matching ``metric`` is selected; an unused field is ignored rather than
 * rejected, so a default-constructed struct is a working Morgan configuration.
 * The Python layer is stricter, because it can see which arguments the caller
 * actually named.
 *
 * The OpenEye types ``circular``, ``tree`` and ``path`` read their width and
 * range from the ``openeye_*`` fields rather than from ``num_bits``,
 * ``min_distance`` and ``max_distance``: C++ cannot tell a set ``num_bits``
 * from its 2048 default, and OpenEye's own defaults differ by type. ``maccs``
 * reads none of them. An ``openeye_*`` field left unset takes OpenEye's
 * default for the type; ``fingerprint::OpenEyeGenerator`` resolves and
 * validates them.
 */
struct FingerprintOptions {
    /// morgan, atom_pair, topological_torsion (vallis-chem's fingerprint module);
    /// circular, tree, path, maccs (OpenEye OEGraphSim, through fingerprint::OpenEyeGenerator).
    std::string fp_type = "morgan";
    /// binary, count, sparse, sparse_count. The OpenEye types accept binary only.
    std::string storage = "binary";
    /// Folding width. The sparse storages do not fold, so this value does not
    /// shape their output -- but the Morgan generator still validates it,
    /// and rejects zero even there. Leave it nonzero.
    unsigned int num_bits = 2048;
    std::string metric = "tanimoto"; ///< User-facing metric name.
    bool similarity = false;         ///< Return raw similarity instead of distance.

    unsigned int radius = 2;             ///< Morgan only.
    unsigned int min_distance = 1;       ///< Atom pair only (the generator's default).
    unsigned int max_distance = 30;      ///< Atom pair only (the generator's default).
    unsigned int torsion_atom_count = 4; ///< Topological torsion only.
    bool use_chirality = false;          ///< morgan, atom_pair and topological_torsion.

    /// Width for circular, tree and path. -1 takes OpenEye's default for the type.
    int openeye_num_bits = -1;
    /// Circular minimum radius, or tree/path minimum bond count. -1: OpenEye's default.
    int openeye_min_distance = -1;
    /// Circular maximum radius, or tree/path maximum bond count. -1: OpenEye's default.
    int openeye_max_distance = -1;
    /// OEFPAtomType expression for circular, tree and path, such as
    /// "AtmNum|Arom|Chiral" or "DefaultCircularAtom". Empty: OpenEye's default.
    std::string atom_type;
    /// OEFPBondType expression for circular, tree and path, such as
    /// "Order|Chiral". Empty: OpenEye's default.
    std::string bond_type;

    double p = 2.0;             ///< Minkowski exponent; minkowski only.
    double tversky_alpha = 0.5; ///< tversky only.
    double tversky_beta = 0.5;  ///< tversky only.
};

/**
 * @brief Fingerprint-based pairwise comparison scored with the similarity module.
 *
 * Computes all molecular fingerprints upfront during construction -- with the
 * fingerprint module's Morgan, atom-pair and topological-torsion generators,
 * or with ``fingerprint::OpenEyeGenerator`` for the OpenEye types -- then
 * delegates scalar and batch comparisons to the similarity module. The
 * fingerprint data is immutable and shared across clones via
 * ``std::shared_ptr``.
 */
class FingerprintComparison : public Comparison {
public:
    using Options = FingerprintOptions;

    /**
     * @brief Construct a FingerprintComparison from a set of molecules.
     *
     * Generates fingerprints for every molecule in *mols* using the
     * fingerprint type and parameters specified by *opts*.
     *
     * :param mols: Pointers to molecules (not owned).
     * :param opts: Fingerprint options.
     * :raises ComparisonError: If the type, storage or metric is unknown, the
     *     combination is not supported, a generator refuses its options, or
     *     fingerprint generation fails for any molecule.
     */
    explicit FingerprintComparison(const std::vector<OEChem::OEMolBase*>& mols,
                                   const Options& opts = Options());

    double Compare(std::size_t i, std::size_t j) override;
    bool TryPDist(StorageBackend& storage, const PDistOptions& options) override;
    bool TryCDist(std::size_t n_a, double* output, const CDistOptions& options) override;
    std::unique_ptr<Comparison> Clone() const override;
    std::size_t Size() const override;
    std::string ComparisonName() const override;
    distance::Facts Facts() const override;
    /// Certified by ComparisonRepeatabilityTest.Fingerprint: a score does not
    /// depend on what the clone scored before, so the comparison-built
    /// clustering paths accept it.
    bool IsRepeatable() const override;
    /// Scoring and the bulk hooks compare precomputed bits; none runs OpenEye
    /// code. The OpenEye types run OEGraphSim only in the constructor, on the
    /// calling thread.
    bool RunsOpenEyeCode() const override;

private:
    struct Impl;
    std::shared_ptr<const Impl> pimpl_;

    /// Private clone constructor -- shares immutable fingerprint data.
    explicit FingerprintComparison(std::shared_ptr<const Impl> impl);
};

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_FINGERPRINT_COMPARISON_H
