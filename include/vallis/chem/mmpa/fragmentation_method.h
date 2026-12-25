#ifndef VALLIS_MMPA_FRAGMENTATION_METHOD_H
#define VALLIS_MMPA_FRAGMENTATION_METHOD_H

#include "vallis/chem/mmpa/analysis_method.h"
#include "vallis/chem/mmpa/fragmenter.h"
#include "vallis/chem/mmpa/memory_index.h"

#include <vector>

namespace vallis::chem::mmpa {

/// \brief Analysis backend that fragments staged molecules into a memory index.
class FragmentationMethod : public AnalysisMethod {
public:
    FragmentationMethod() = default;

    void Clear() override;
    void AddMolecule(const MoleculeRecord& record) override;
    void Analyze(unsigned int threads) override;
    std::vector<MatchedPair> GetPairs(const QueryOptions& options) const override;
    std::vector<Transform> GetTransforms(const QueryOptions& options) const override;
    std::vector<Series> GetSeries() const override;
    std::vector<Series> GetSeries(bool include_up_enumerated) const override;
    bool ProducesSeries() const override { return true; }
    unsigned int LastAnalyzeWorkerCount() const override { return last_analyze_worker_count_; }

    /// \brief Choose how a molecule RDKit's ring perception would refuse is treated.
    ///
    /// Held on the fragmenter rather than on the base, so that Analyzer's
    /// snapshot-and-commit of the fragmenter carries it with every other
    /// fragmentation option.
    void SetRingPerceptionPolicy(RingPerceptionPolicy policy) override;
    RingPerceptionPolicy GetRingPerceptionPolicy() const override;

private:
    Fragmenter* GetFragmenter() override;
    void SetFragmenter(const Fragmenter& fragmenter) override;
    void RequireAnalyzed() const;

    std::vector<MoleculeRecord> molecules_;
    Fragmenter fragmenter_;
    MemoryIndex index_;
    bool analyzed_ = false;
    unsigned int last_analyze_worker_count_ = 1;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_FRAGMENTATION_METHOD_H
