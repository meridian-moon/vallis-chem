#ifndef VALLIS_MMPA_OE_MED_CHEM_METHOD_H
#define VALLIS_MMPA_OE_MED_CHEM_METHOD_H

#include "vallis/chem/mmpa/analysis_method.h"

#include <vector>

namespace vallis::chem::mmpa {

/// \brief Analysis method backed by OpenEye OEMedChem's native MMP index.
class OEMedChemMethod : public AnalysisMethod {
public:
    OEMedChemMethod() = default;

    void Clear() override;
    void AddMolecule(const MoleculeRecord& record) override;
    void Analyze(unsigned int threads) override;
    std::vector<MatchedPair> GetPairs(const QueryOptions& options) const override;
    std::vector<Transform> GetTransforms(const QueryOptions& options) const override;

    /// \brief Choose how a molecule RDKit's ring perception would refuse is treated.
    void SetRingPerceptionPolicy(RingPerceptionPolicy policy) override;

private:
    void RequireAnalyzed() const;

    std::vector<MoleculeRecord> molecules_;
    std::vector<MatchedPair> pairs_;
    bool analyzed_ = false;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_OE_MED_CHEM_METHOD_H
