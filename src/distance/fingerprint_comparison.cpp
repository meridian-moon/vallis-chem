/**
 * @file fingerprint_comparison.cpp
 * @brief Implementation of fingerprint-based comparison backed by the similarity module.
 */

#include "vallis/chem/distance/fingerprint_comparison.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <exception>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <oechem.h>

#include "fingerprint_family.h"
#include "index_range.h"
#include "interruption.h"
#include "kernel_options.h"
#include "metric_table.h"
#include "vallis/chem/distance/cdist.h"
#include "vallis/chem/distance/condensed_index.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/storage.h"
#include "vallis/chem/fingerprint/atom_pair.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/morgan.h"
#include "vallis/chem/fingerprint/openeye_generator.h"
#include "vallis/chem/fingerprint/sparse.h"
#include "vallis/chem/fingerprint/sparse_batch.h"
#include "vallis/chem/fingerprint/topological_torsion.h"
#include "vallis/chem/similarity/compare.h"
#include "vallis/chem/similarity/kernel_options.h"
#include "vallis/chem/similarity/metric.h"

namespace vallis::chem::distance {

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

namespace {

std::string to_lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

similarity::Metric make_metric(const FingerprintOptions& opts) {
    MetricParams params;
    params.p = opts.p;
    params.tversky_alpha = opts.tversky_alpha;
    params.tversky_beta = opts.tversky_beta;
    return resolve_metric(opts.metric, opts.similarity, params, MetricSurface::Fingerprint);
}

/**
 * Type-erased handle over one of the fingerprint module's three batch representations.
 *
 * Immutable after construction, which is what lets ``Clone()`` keep sharing a
 * single ``shared_ptr<const Impl>`` across worker threads.
 */
struct BatchHolder {
    BatchHolder() = default;
    BatchHolder(const BatchHolder&) = delete;
    BatchHolder& operator=(const BatchHolder&) = delete;
    BatchHolder(BatchHolder&&) = delete;
    BatchHolder& operator=(BatchHolder&&) = delete;
    virtual ~BatchHolder() = default;
    virtual std::size_t Size() const = 0;
    virtual double ComparePair(std::size_t i, std::size_t j,
                               const similarity::Metric& metric) const = 0;
    virtual std::vector<double> PDist(const similarity::Metric& metric,
                                      const similarity::KernelOptions& kernel) const = 0;
    virtual void PDistInto(const similarity::Metric& metric, double* output, std::size_t length,
                           const similarity::KernelOptions& kernel) const = 0;
    virtual void CDistInto(std::size_t n_a, const similarity::Metric& metric, double* output,
                           std::size_t length, const similarity::KernelOptions& kernel) const = 0;
};

template <typename FingerprintT, typename BatchT>
class TypedBatchHolder : public BatchHolder {
public:
    explicit TypedBatchHolder(std::vector<FingerprintT> fingerprints)
        : fingerprints_(std::move(fingerprints)), batch_(BatchT::FromFingerprints(fingerprints_)) {}

    std::size_t Size() const override { return fingerprints_.size(); }

    double ComparePair(std::size_t i, std::size_t j,
                       const similarity::Metric& metric) const override {
        return similarity::compare(fingerprints_[i], fingerprints_[j], metric);
    }

    std::vector<double> PDist(const similarity::Metric& metric,
                              const similarity::KernelOptions& kernel) const override {
        return similarity::pdist(batch_, metric, kernel);
    }

    void PDistInto(const similarity::Metric& metric, double* output, std::size_t length,
                   const similarity::KernelOptions& kernel) const override {
        similarity::detail::pdist_into(batch_, metric, output, length, kernel);
    }

    void CDistInto(std::size_t n_a, const similarity::Metric& metric, double* output,
                   std::size_t length, const similarity::KernelOptions& kernel) const override {
        const BatchT batch_a = Slice(0, n_a);
        const BatchT batch_b = Slice(n_a, fingerprints_.size());
        similarity::detail::cdist_into(batch_a, batch_b, metric, output, length, kernel);
    }

private:
    BatchT Slice(std::size_t begin, std::size_t end) const {
        BatchT slice(batch_.Spec());
        for (std::size_t i = begin; i < end; ++i) {
            slice.Append(fingerprints_[i]);
        }
        return slice;
    }

    std::vector<FingerprintT> fingerprints_;
    BatchT batch_;
};

void validate_molecule(const OEChem::OEMolBase* mol, std::size_t index) {
    if (mol == nullptr) {
        throw ComparisonError("FingerprintComparison received null molecule pointer at index " +
                              std::to_string(index));
    }
}

/// Every family name the constructor accepts, for the refusal messages.
const char* const SUPPORTED_FAMILIES =
    "'morgan', 'atom_pair', 'topological_torsion', 'circular', 'tree', 'path', 'maccs'";

/// The canonical name of the family *fp_type* selects. The OpenEye types are
/// returned by their lower-case names; ``openeye_type`` tells them apart.
std::string normalize_family(const std::string& fp_type) {
    std::string lower = to_lower(fp_type);
    if (lower == "morgan") {
        return "morgan";
    }
    if (lower == "atom_pair" || lower == "atompair") {
        return "atom_pair";
    }
    if (lower == "topological_torsion") {
        return "topological_torsion";
    }
    if (detail::openeye_type(fp_type).has_value()) {
        return lower;
    }
    if (lower == "distance_atom_pair") {
        throw ComparisonError(
            "Fingerprint type 'distance_atom_pair' is not implemented by vallis-chem's "
            "fingerprint module; use 'atom_pair' for the topological (2D) model");
    }
    if (lower == "lingo") {
        throw ComparisonError("OpenEye fingerprint type '" + fp_type +
                              "' is not supported: its width varies from molecule to molecule, "
                              "so it is not a fixed-width bit vector, and only OEGraphSim's own "
                              "Tanimoto scores it correctly. Supported types are " +
                              SUPPORTED_FAMILIES);
    }
    // "topological_torsions" and "topological_atom_pair", longer names for the
    // torsion and atom-pair generators, land here too: the fingerprint module
    // does not accept them, and the message lists the names it does.
    throw ComparisonError("Unknown fingerprint type: " + fp_type + ". Supported types are " +
                          SUPPORTED_FAMILIES);
}

std::string normalize_storage(const std::string& storage) {
    const std::string lower = to_lower(storage);
    if (lower == "binary" || lower == "count" || lower == "sparse" || lower == "sparse_count") {
        return lower;
    }
    throw ComparisonError("Unknown fingerprint storage: " + storage +
                          ". Supported storages are 'binary', 'count', 'sparse', 'sparse_count'");
}

// The fingerprint module's count_simulation approximates a repeat count by
// setting several bits for one feature in a *binary* fingerprint. The count
// generators already carry real counts, so it is switched off for them. On the
// binary path the per-family defaults are restated rather than unified: exact
// distances are pinned against those defaults, and quietly changing them here
// would move values in tests that are not about storage at all.
fingerprint::MorganOptions morgan_options(const FingerprintOptions& opts) {
    fingerprint::MorganOptions generator_opts;
    generator_opts.num_bits = opts.num_bits;
    generator_opts.radius = opts.radius;
    generator_opts.use_chirality = opts.use_chirality;
    generator_opts.count_simulation = false;
    return generator_opts;
}

fingerprint::AtomPairOptions atom_pair_options(const FingerprintOptions& opts, bool counted) {
    fingerprint::AtomPairOptions generator_opts;
    generator_opts.num_bits = opts.num_bits;
    generator_opts.min_distance = opts.min_distance;
    generator_opts.max_distance = opts.max_distance;
    generator_opts.use_chirality = opts.use_chirality;
    generator_opts.use_2d = true;
    generator_opts.count_simulation = !counted;
    return generator_opts;
}

fingerprint::TopologicalTorsionOptions torsion_options(const FingerprintOptions& opts,
                                                       bool counted) {
    fingerprint::TopologicalTorsionOptions generator_opts;
    generator_opts.num_bits = opts.num_bits;
    generator_opts.torsion_atom_count = opts.torsion_atom_count;
    generator_opts.use_chirality = opts.use_chirality;
    generator_opts.count_simulation = !counted;
    return generator_opts;
}

/// The generator of one of the three non-OpenEye families. Sparse storage is
/// still a set of on-bits, so it takes the binary path's count-simulation
/// setting, not the count path's.
std::unique_ptr<fingerprint::Generator> make_generator(const FingerprintOptions& opts,
                                                       const std::string& family, bool counted) {
    if (family == "morgan") {
        return std::make_unique<fingerprint::MorganGenerator>(morgan_options(opts));
    }
    if (family == "atom_pair") {
        return std::make_unique<fingerprint::AtomPairGenerator>(atom_pair_options(opts, counted));
    }
    // normalize_family returns three generator families and four OpenEye types,
    // and the OpenEye types never reach here, so this is the topological
    // torsion case. Any new caller must normalize first.
    return std::make_unique<fingerprint::TopologicalTorsionGenerator>(
        torsion_options(opts, counted));
}

/// Pass the OpenEye fields only to the types that read them: MACCS refuses
/// every option but its type, and FingerprintOptions documents that a field
/// the selected type does not read is ignored.
fingerprint::OpenEyeOptions openeye_options(const FingerprintOptions& opts,
                                            fingerprint::OpenEyeType type) {
    fingerprint::OpenEyeOptions generator_opts;
    generator_opts.type = type;
    if (type != fingerprint::OpenEyeType::MACCS) {
        generator_opts.num_bits = opts.openeye_num_bits;
        generator_opts.min_distance = opts.openeye_min_distance;
        generator_opts.max_distance = opts.openeye_max_distance;
        generator_opts.atom_type = opts.atom_type;
        generator_opts.bond_type = opts.bond_type;
    }
    return generator_opts;
}

std::vector<fingerprint::Fingerprint> make_openeye_fingerprints(
    const std::vector<OEChem::OEMolBase*>& mols, const FingerprintOptions& opts,
    const std::string& family, fingerprint::OpenEyeType type) {
    // A refusal of the options is about the option, not the molecule that
    // happens to be first, so it is not indexed. The generator resolves and
    // checks every option before it sees a molecule.
    std::optional<fingerprint::OpenEyeGenerator> generator;
    try {
        generator.emplace(openeye_options(opts, type));
    } catch (const std::exception& error) {
        throw ComparisonError("Fingerprint type '" + family + "': " + std::string(error.what()));
    }

    std::vector<fingerprint::Fingerprint> fingerprints;
    fingerprints.reserve(mols.size());
    chem::detail::InterruptionPoint interruption;
    for (std::size_t i = 0; i < mols.size(); ++i) {
        interruption.Check();
        try {
            fingerprints.push_back(generator->Fingerprint(*mols[i]));
        } catch (const std::exception& error) {
            throw ComparisonError("Failed to generate the OpenEye '" + family +
                                  "' fingerprint for molecule " + std::to_string(i) + ": " +
                                  std::string(error.what()));
        }
    }
    return fingerprints;
}

/// Build the per-molecule fingerprints for one family/storage cell and wrap
/// them in the matching batch holder.
std::shared_ptr<const BatchHolder> make_holder(const std::vector<OEChem::OEMolBase*>& mols,
                                               const FingerprintOptions& opts,
                                               const std::string& family,
                                               const std::string& storage) {
    for (std::size_t i = 0; i < mols.size(); ++i) {
        validate_molecule(mols[i], i);
    }

    const std::optional<fingerprint::OpenEyeType> openeye = detail::openeye_type(family);
    if (openeye.has_value()) {
        // The constructor admits only binary storage for the OpenEye types.
        return std::make_shared<TypedBatchHolder<fingerprint::Fingerprint, fingerprint::Batch>>(
            make_openeye_fingerprints(mols, opts, family, *openeye));
    }

    const bool counted = storage == "count" || storage == "sparse_count";
    const std::unique_ptr<fingerprint::Generator> generator = make_generator(opts, family, counted);
    chem::detail::InterruptionPoint interruption;

    if (storage == "binary") {
        std::vector<fingerprint::Fingerprint> fingerprints;
        fingerprints.reserve(mols.size());
        for (const OEChem::OEMolBase* mol : mols) {
            interruption.Check();
            fingerprints.push_back(generator->Fingerprint(*mol));
        }
        return std::make_shared<TypedBatchHolder<fingerprint::Fingerprint, fingerprint::Batch>>(
            std::move(fingerprints));
    }

    if (storage == "sparse") {
        std::vector<fingerprint::SparseFingerprint> fingerprints;
        fingerprints.reserve(mols.size());
        for (const OEChem::OEMolBase* mol : mols) {
            interruption.Check();
            fingerprints.push_back(generator->Sparse(*mol));
        }
        return std::make_shared<
            TypedBatchHolder<fingerprint::SparseFingerprint, fingerprint::SparseBatch>>(
            std::move(fingerprints));
    }

    // The constructor refuses topological_torsion with sparse_count, whose
    // unfolded counts need 64-bit indices, so both count forms here are 32-bit.
    const bool folded = (storage == "count");
    std::vector<fingerprint::CountFingerprint> fingerprints;
    fingerprints.reserve(mols.size());
    for (const OEChem::OEMolBase* mol : mols) {
        interruption.Check();
        fingerprints.push_back(folded ? generator->Count(*mol) : generator->SparseCount(*mol));
    }
    return std::make_shared<
        TypedBatchHolder<fingerprint::CountFingerprint, fingerprint::CountBatch>>(
        std::move(fingerprints));
}

} // namespace

namespace detail {

std::optional<fingerprint::OpenEyeType> openeye_type(const std::string& fp_type) {
    const std::string lower = to_lower(fp_type);
    if (lower == "circular") {
        return fingerprint::OpenEyeType::CIRCULAR;
    }
    if (lower == "tree") {
        return fingerprint::OpenEyeType::TREE;
    }
    if (lower == "path") {
        return fingerprint::OpenEyeType::PATH;
    }
    if (lower == "maccs") {
        return fingerprint::OpenEyeType::MACCS;
    }
    return std::nullopt;
}

} // namespace detail

// ---------------------------------------------------------------------------
// Impl
// ---------------------------------------------------------------------------

struct FingerprintComparison::Impl {
    std::shared_ptr<const BatchHolder> holder;
    FingerprintOptions opts;
    similarity::Metric metric = similarity::Metric::Jaccard();
};

// ---------------------------------------------------------------------------
// Constructor
// ---------------------------------------------------------------------------

FingerprintComparison::FingerprintComparison(const std::vector<OEChem::OEMolBase*>& mols,
                                             const Options& opts) {
    auto impl = std::make_shared<Impl>();
    impl->opts = opts;
    impl->metric = make_metric(opts);

    const std::string family = normalize_family(opts.fp_type);
    const std::string storage = normalize_storage(opts.storage);

    // OEGraphSim produces only binary bit vectors. This runs before the
    // counted-storage metric rule below, whose remedy (a numeric metric) cannot
    // help an OpenEye type.
    if (detail::openeye_type(family).has_value() && storage != "binary") {
        throw ComparisonError("Fingerprint type '" + family +
                              "' supports only storage='binary': OpenEye fingerprints are binary "
                              "bit vectors. Use storage='binary'");
    }

    // An unsupported cell cannot be fixed by changing the metric, so this guard
    // must run before the metric rule.
    if (storage == "sparse_count" && family == "topological_torsion") {
        throw ComparisonError(
            "Fingerprint type 'topological_torsion' does not support storage='sparse_count': "
            "its unfolded counts need 64-bit indices, and the similarity module has no batch "
            "or bulk kernel for them. Use 'binary', 'count', or 'sparse'");
    }

    // A boolean metric binarizes its inputs, discarding exactly the counts that
    // are the reason to select a counted storage.
    if ((storage == "count" || storage == "sparse_count") &&
        impl->metric.Space() == similarity::MetricSpace::BOOLEAN) {
        throw ComparisonError("Metric '" + opts.metric +
                              "' is a bit-set metric and discards the "
                              "counts in storage='" +
                              storage +
                              "'. Use a numeric metric such as 'manhattan', 'canberra', or "
                              "'bray_curtis'");
    }

    try {
        impl->holder = make_holder(mols, opts, family, storage);
    } catch (const ComparisonError&) {
        throw;
    } catch (const std::exception& exc) {
        throw ComparisonError("Failed to compute fingerprints: " + std::string(exc.what()));
    }

    pimpl_ = std::move(impl);
}

// ---------------------------------------------------------------------------
// Private clone constructor
// ---------------------------------------------------------------------------

FingerprintComparison::FingerprintComparison(std::shared_ptr<const Impl> impl)
    : pimpl_(std::move(impl)) {}

// ---------------------------------------------------------------------------
// Distance
// ---------------------------------------------------------------------------

double FingerprintComparison::Compare(std::size_t i, std::size_t j) {
    detail::check_compare_index_range("FingerprintComparison", i, j, pimpl_->holder->Size());

    return pimpl_->holder->ComparePair(i, j, pimpl_->metric);
}

bool FingerprintComparison::TryPDist(StorageBackend& storage, const PDistOptions& options) {
    // Asymmetric metrics have no condensed representation. The similarity
    // kernel refuses them too; raising here names the distance-level cause.
    try {
        pimpl_->metric.ValidateForPDist();
    } catch (const std::exception& exc) {
        throw ComparisonError("Metric '" + pimpl_->opts.metric +
                              "' cannot be used with pdist: " + std::string(exc.what()));
    }

    const std::size_t n = pimpl_->holder->Size();
    if (storage.NumSamples() != n) {
        throw ComparisonError("FingerprintComparison pdist storage size mismatch");
    }
    // Validates n once, so the fallback loop below can decode without checks.
    const std::size_t total_pairs = detail::checked_condensed_pair_count(n);

    const similarity::KernelOptions kernel_options =
        make_kernel_options(options.num_threads, options.chunk_size);

    try {
        double* data = storage.Data();
        if (data != nullptr) {
            pimpl_->holder->PDistInto(pimpl_->metric, data, storage.NumPairs(), kernel_options);
        } else {
            const std::vector<double> values =
                pimpl_->holder->PDist(pimpl_->metric, kernel_options);
            for (std::size_t k = 0; k < values.size(); ++k) {
                std::size_t i = 0;
                std::size_t j = 0;
                detail::condensed_to_pair_unchecked(k, n, i, j);
                storage.Set(i, j, values[k]);
            }
        }
    } catch (const std::exception& exc) {
        throw ComparisonError("Failed to compute fingerprint pdist: " + std::string(exc.what()));
    }

    if (options.progress) {
        options.progress(total_pairs, total_pairs);
    }
    return true;
}

bool FingerprintComparison::TryCDist(std::size_t n_a, double* output, const CDistOptions& options) {
    const std::size_t n_total = pimpl_->holder->Size();
    if (n_a > n_total) {
        throw ComparisonError("FingerprintComparison cdist split index is out of range");
    }
    const std::size_t n_b = n_total - n_a;
    const std::size_t total_pairs = n_a * n_b;
    if (total_pairs == 0) {
        return true;
    }

    const similarity::KernelOptions kernel_options =
        make_kernel_options(options.num_threads, options.chunk_size);

    try {
        pimpl_->holder->CDistInto(n_a, pimpl_->metric, output, total_pairs, kernel_options);
    } catch (const std::exception& exc) {
        throw ComparisonError("Failed to compute fingerprint cdist: " + std::string(exc.what()));
    }

    if (options.cutoff > 0.0) {
        for (std::size_t i = 0; i < total_pairs; ++i) {
            if (output[i] > options.cutoff) {
                output[i] = 0.0;
            }
        }
    }

    if (options.progress) {
        options.progress(total_pairs, total_pairs);
    }
    return true;
}

// ---------------------------------------------------------------------------
// Clone / Size / Name
// ---------------------------------------------------------------------------

std::unique_ptr<Comparison> FingerprintComparison::Clone() const {
    return std::unique_ptr<Comparison>(new FingerprintComparison(pimpl_));
}

std::size_t FingerprintComparison::Size() const { return pimpl_->holder->Size(); }

std::string FingerprintComparison::ComparisonName() const { return "fingerprint"; }

distance::Facts FingerprintComparison::Facts() const {
    distance::Facts facts;
    facts.is_distance = pimpl_->metric.Type() == similarity::MetricType::DISTANCE ? Capability::YES
                                                                                  : Capability::NO;
    facts.zero_self = pimpl_->metric.HasZeroSelfDistance() ? Capability::YES : Capability::NO;
    facts.triangle =
        pimpl_->metric.SatisfiesTriangleInequality() ? Capability::YES : Capability::NO;
    facts.data_integrity = DataIntegrity::COMPLETE;
    return facts;
}

bool FingerprintComparison::IsRepeatable() const { return true; }

bool FingerprintComparison::RunsOpenEyeCode() const { return false; }

} // namespace vallis::chem::distance
