/**
 * @file test_comparison_repeatability.cpp
 * @brief Which built-in comparison families return the same bits for a pair,
 * whatever their clone has scored before.
 *
 * The comparison-built threshold graph scores every pair twice, once to size
 * each row and once to fill it, on whichever clone the scheduler hands the
 * chunk. Its exactness rests on Compare being repeatable across differing
 * clone histories, which Comparison does not promise. These tests are
 * the evidence for that precondition, family by family. ROCS used to fail it
 * and no longer does on the fixtures below; the last three tests record that
 * half of it, measured rather than promised, and the comment above them
 * records the half that cannot be measured while the builders refuse it.
 *
 * This is the distance module's half of oecluster's file. Building whole
 * threshold graphs from each comparison, and the refusal of a comparison that
 * does not declare IsRepeatable(), need the cluster module, and
 * tests/cpp/cluster/test_comparison_repeatability.cpp holds them. Here the
 * whole-run check fills a matrix with pdist instead, which hands chunks to
 * clones the same way. The fixtures both files score are in
 * repeatability_test_support.h.
 */

#include <gtest/gtest-spi.h>
#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <oechem.h>
#include <oeomega2.h>

#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/descriptor_comparison.h"
#include "vallis/chem/distance/fingerprint_comparison.h"
#include "vallis/chem/distance/mcs_comparison.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/rmsd_comparison.h"
#include "vallis/chem/distance/rocs_comparison.h"
#include "vallis/chem/distance/storage.h"

#include "repeatability_test_support.h"

using namespace vallis::chem::distance;
using namespace repeatability_test;

namespace {

// Forwards every call but the bulk hooks, so pdist scores each pair through
// Compare on a clone of the wrapped comparison. The fingerprint and descriptor
// comparisons have bulk kernels that need not match Compare bit for bit, and
// the property under test is Compare's.
class PerPairComparison : public Comparison {
public:
    explicit PerPairComparison(std::unique_ptr<Comparison> inner) : inner_(std::move(inner)) {}

    double Compare(std::size_t i, std::size_t j) override { return inner_->Compare(i, j); }
    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<PerPairComparison>(inner_->Clone());
    }
    std::size_t Size() const override { return inner_->Size(); }
    std::string ComparisonName() const override { return inner_->ComparisonName(); }
    bool RunsOpenEyeCode() const override { return inner_->RunsOpenEyeCode(); }
    bool IsRepeatable() const override { return inner_->IsRepeatable(); }

private:
    std::unique_ptr<Comparison> inner_;
};

// The three checks the design names. (a) One clone reads every pair a
// second time after a shuffled history of the others. (b) Fresh clones,
// each first given its own shuffled history, read every pair again; so does
// a clone with no history at all. (c) Whole runs under several thread and
// chunk settings, where the scheduler decides which clone scores which
// chunk, give the baseline values. oecluster ran (c) as threshold graphs
// built from the comparison; that form needs the cluster module, so here a
// pdist fill stands in, compared bit for bit rather than through a threshold.
void ExpectRepeatable(Comparison& prototype, std::span<const std::size_t> thread_counts,
                      std::span<const std::size_t> chunk_sizes) {
    const std::size_t n = prototype.Size();
    ASSERT_GE(n, 2u);
    // Measuring the property is half of certifying it; the comparison must
    // also declare it, or the paths these checks stand for refuse it.
    EXPECT_TRUE(prototype.IsRepeatable())
        << prototype.ComparisonName() << " does not declare IsRepeatable()";
    const std::vector<Pair> pairs = AllPairs(n);

    std::unique_ptr<Comparison> first = prototype.Clone();
    const std::vector<double> baseline = Score(*first, n, Shuffled(pairs, 1));
    ExpectSameBits(Score(*first, n, Shuffled(pairs, 2)), baseline);

    for (const unsigned seed : {3u, 4u}) {
        std::unique_ptr<Comparison> clone = prototype.Clone();
        Score(*clone, n, Shuffled(pairs, seed + 100));
        ExpectSameBits(Score(*clone, n, Shuffled(pairs, seed)), baseline);
    }
    std::unique_ptr<Comparison> fresh = prototype.Clone();
    ExpectSameBits(Score(*fresh, n, pairs), baseline);

    PerPairComparison per_pair(prototype.Clone());
    for (const std::size_t threads : thread_counts) {
        for (const std::size_t chunk : chunk_sizes) {
            SCOPED_TRACE(::testing::Message() << "threads " << threads << ", chunk " << chunk);
            PDistOptions options;
            options.num_threads = threads;
            options.chunk_size = chunk;
            DenseStorage storage(n);
            pdist(per_pair, storage, options);
            std::vector<double> filled;
            filled.reserve(pairs.size());
            for (const Pair& pair : pairs) {
                filled.push_back(storage.Get(pair.i, pair.j));
            }
            ExpectSameBits(filled, baseline);
        }
    }
}

// One Omega conformer per molecule: OEShape finds nothing to overlay on
// planar input (test_rocs_comparison.cpp explains), so ROCS needs 3D.
std::vector<std::shared_ptr<OEChem::OEMol>> Conformers(const std::vector<const char*>& smiles) {
    OEConfGen::OEOmega omega;
    omega.SetMaxConfs(1);
    omega.SetStrictStereo(false);
    std::vector<std::shared_ptr<OEChem::OEMol>> mols;
    for (const char* smi : smiles) {
        auto mol = std::make_shared<OEChem::OEMol>();
        EXPECT_TRUE(OEChem::OESmilesToMol(*mol, smi)) << smi;
        EXPECT_TRUE(omega(*mol)) << smi;
        mols.push_back(mol);
    }
    return mols;
}

} // namespace

// Without this, a harness that compared nothing would pass every family.
TEST(ComparisonRepeatabilityTest, TheChecksCatchAHistoryDependentComparison) {
    HistoryComparison drifting(4);
    ::testing::TestPartResultArray failures;
    {
        ::testing::ScopedFakeTestPartResultReporter reporter(
            ::testing::ScopedFakeTestPartResultReporter::INTERCEPT_ONLY_CURRENT_THREAD, &failures);
        constexpr std::array<std::size_t, 1> ONE_THREAD{1};
        constexpr std::array<std::size_t, 1> ONE_CHUNK{4096};
        ExpectRepeatable(drifting, ONE_THREAD, ONE_CHUNK);
    }
    EXPECT_GT(failures.size(), 0);
}

TEST(ComparisonRepeatabilityTest, Fingerprint) {
    std::vector<OEChem::OEGraphMol> mols = GraphMols(FINGERPRINT_SMILES);
    FingerprintComparison comparison(Pointers(mols));
    ExpectRepeatable(comparison, THREADS, CHUNKS);
}

TEST(ComparisonRepeatabilityTest, Descriptor) {
    std::vector<OEChem::OEGraphMol> mols = GraphMols(FINGERPRINT_SMILES);
    DescriptorComparison comparison(Pointers(mols));
    ExpectRepeatable(comparison, THREADS, CHUNKS);
}

TEST(ComparisonRepeatabilityTest, RMSDInFrameAndOverlaid) {
    const std::vector<std::shared_ptr<OEChem::OEMol>> poses = Poses("CCCCCCOc1ccccc1", 6);
    ASSERT_GE(poses.size(), 3u);
    RMSDComparison in_frame(poses);
    ExpectRepeatable(in_frame, THREADS, CHUNKS);
    RMSDOptions overlay;
    overlay.overlay = true;
    RMSDComparison overlaid(poses, overlay);
    ExpectRepeatable(overlaid, THREADS, CHUNKS);
}

TEST(ComparisonRepeatabilityTest, MCS) {
    MCSComparison comparison(Topological(MCS_SMILES));
    ExpectRepeatable(comparison, THREADS, CHUNKS);
}

// ROCS used to fail the precondition outright: one OEOverlay was reused per
// clone, so a clone's score for a pair depended on what that clone had scored
// before. The stretched phenol below is the case rocs_comparison.cpp documents
// -- 0.546 on a fresh overlay, 1.0 on a used one -- and it is what made the
// difference observable rather than subtle.
//
// Since every search builds its own overlay, that is no longer true, and this
// test now pins the property that replaced it. It covers parts (a) and (b) of
// the instrument above, clone histories, over the pathological fixture, a
// multiconformer one, and all four score types. The threshold-graph check in
// tests/cpp/cluster/test_comparison_repeatability.cpp cannot run: the builders
// refuse ROCS, which does not declare IsRepeatable(), before it starts. That
// gap is why the refusal in src/cluster/diversity_validation.h stands even
// though the evidence it originally cited is gone -- ROCS is uncertified here,
// not disproved -- and closing it is what a slice that wanted to lift the
// refusal would have to do first.
void ExpectCloneHistoryDoesNotMatter(Comparison& prototype) {
    const std::size_t n = prototype.Size();
    ASSERT_GE(n, 2u);
    const std::vector<Pair> pairs = AllPairs(n);

    std::unique_ptr<Comparison> first = prototype.Clone();
    const std::vector<double> baseline = Score(*first, n, Shuffled(pairs, 1));
    ExpectSameBits(Score(*first, n, Shuffled(pairs, 2)), baseline);

    for (const unsigned seed : {3u, 4u}) {
        std::unique_ptr<Comparison> clone = prototype.Clone();
        Score(*clone, n, Shuffled(pairs, seed + 100));
        ExpectSameBits(Score(*clone, n, Shuffled(pairs, seed)), baseline);
    }
    std::unique_ptr<Comparison> fresh = prototype.Clone();
    ExpectSameBits(Score(*fresh, n, pairs), baseline);
}

/// Phenol with one atom at 200 angstroms, plus benzene and octane: accepted
/// input that reaches the saturating branch of the overlay.
std::vector<std::shared_ptr<OEChem::OEMol>> StretchedPhenolSet() {
    std::vector<std::shared_ptr<OEChem::OEMol>> mols =
        Conformers({"c1ccc(O)cc1", "c1ccccc1", "CCCCCCCC"});
    OEChem::OEConfBase* const active = mols[0]->GetActive();
    OESystem::OEIter<OEChem::OEAtomBase> atom = active->GetAtoms();
    EXPECT_TRUE(atom);
    std::array<double, 3> coords = {0.0, 0.0, 0.0};
    EXPECT_TRUE(active->GetCoords(&*atom, coords.data()));
    coords[0] = 200.0;
    EXPECT_TRUE(active->SetCoords(&*atom, coords.data()));
    return mols;
}

TEST(ComparisonRepeatabilityTest, ROCSScoresDoNotDependOnCloneHistory) {
    std::vector<std::shared_ptr<OEChem::OEMol>> mols = StretchedPhenolSet();

    // Not vacuous only if this fixture can still tell a reused overlay from a
    // fresh one. It is the pair that used to move: measured 2026-10-16, the
    // stretched phenol scores 0.546 against benzene, and the 1.0 it reached on
    // a reused overlay is the saturation value a regression would return here.
    ROCSComparison comparison(mols);
    EXPECT_LT(comparison.Compare(0, 1), 1.0);
    EXPECT_GT(comparison.Compare(0, 1), 0.0);

    ExpectCloneHistoryDoesNotMatter(comparison);
    // Measured repeatable here and still not declared so: this half of the
    // evidence is not the whole of it.
    EXPECT_FALSE(comparison.IsRepeatable());
}

TEST(ComparisonRepeatabilityTest, ROCSMulticonformerDoesNotDependOnCloneHistory) {
    // Conformer search is where a reused overlay would have most to carry.
    OEConfGen::OEOmega omega;
    omega.SetMaxConfs(20);
    omega.SetStrictStereo(false);
    std::vector<std::shared_ptr<OEChem::OEMol>> mols;
    for (const char* smi : {"CCCCCCCC", "CCCCCCCCO", "c1ccc(CCCCO)cc1"}) {
        auto mol = std::make_shared<OEChem::OEMol>();
        OEChem::OESmilesToMol(*mol, smi);
        ASSERT_TRUE(omega(*mol)) << smi;
        ASSERT_GT(mol->NumConfs(), 1u);
        mols.push_back(mol);
    }
    ROCSComparison comparison(mols);
    ExpectCloneHistoryDoesNotMatter(comparison);
}

TEST(ComparisonRepeatabilityTest, ROCSEveryScoreTypeIgnoresCloneHistory) {
    // Per score type, because the color term is prepared separately and a
    // single type would speak for one of four.
    std::vector<std::shared_ptr<OEChem::OEMol>> mols = StretchedPhenolSet();
    for (const ROCSScoreType type : {ROCSScoreType::COMBO_NORM, ROCSScoreType::COMBO,
                                     ROCSScoreType::SHAPE, ROCSScoreType::COLOR}) {
        SCOPED_TRACE(::testing::Message() << "score type " << static_cast<int>(type));
        ROCSOptions opts;
        opts.score_type = type;
        ROCSComparison comparison(mols, opts);
        ExpectCloneHistoryDoesNotMatter(comparison);
    }
}
