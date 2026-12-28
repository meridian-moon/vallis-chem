#ifndef VALLIS_MMPA_RULE_ENVIRONMENT_STATISTICS_H
#define VALLIS_MMPA_RULE_ENVIRONMENT_STATISTICS_H

#include <cstdint>
#include <optional>
#include <string>

#include "vallis/chem/io/arrow_stream.h"
#include "vallis/chem/mmpa/delta_statistics.h"
#include "vallis/chem/mmpa/kramer.h"
#include "vallis/chem/mmpa/statistics.h"

namespace vallis::chem::mmpa {

/// \brief A stored rule environment's property-delta statistics.
///
/// The statistics are held as the DeltaStatistics summarize_deltas computed,
/// so the getters cannot drift from its fields; an undefined field reads as
/// zero through its getter, and its Has method says whether it is set.
class RuleEnvironmentStatistics {
public:
    RuleEnvironmentStatistics() = default;
    RuleEnvironmentStatistics(std::uint64_t rule_environment_id, std::string property_name,
                              std::string from_smiles, std::string to_smiles, unsigned int radius,
                              std::string smarts, std::string pseudo_smiles,
                              std::string parent_smarts, const DeltaStatistics& statistics,
                              std::string environment_smirks);

    std::uint64_t GetRuleEnvironmentId() const;
    const std::string& GetPropertyName() const;
    const std::string& GetFromSmiles() const;
    const std::string& GetToSmiles() const;
    const std::string& GetTransformSmiles() const;
    unsigned int GetRadius() const;
    const std::string& GetSmarts() const;
    const std::string& GetPseudoSmiles() const;
    const std::string& GetParentSmarts() const;
    std::uint32_t GetCount() const;
    double GetAvg() const;
    bool HasStd() const;
    double GetStd() const;
    bool HasKurtosis() const;
    double GetKurtosis() const;
    bool HasSkewness() const;
    double GetSkewness() const;
    double GetMin() const;
    double GetQ1() const;
    double GetMedian() const;
    double GetQ3() const;
    double GetMax() const;
    bool HasPairedT() const;
    double GetPairedT() const;
    bool HasPValue() const;
    double GetPValue() const;
    // The descriptive, '.'-joined WizePairZ environment SMIRKS for this
    // rule_environment (empty for non-WizePairZ). NOT an applicable transform.
    const std::string& GetEnvironmentSmirks() const;

    /// \brief The predicted delta under an aggregation.
    ///
    /// \param aggregation Statistic to read.
    /// \returns ``avg`` or ``median``.
    /// \throws std::invalid_argument On an unknown aggregation, with
    ///     oemmpa's message and the integer value.
    double PredictedDelta(Aggregation aggregation = Aggregation::AVG) const;

    /// Kramer uncertainty statistics; set only by annotate_kramer_statistics
    /// with an ExperimentalUncertainty that covers the property.
    std::optional<KramerResult> kramer;

private:
    std::uint64_t rule_environment_id_ = 0;
    std::string property_name_;
    std::string from_smiles_;
    std::string to_smiles_;
    std::string transform_smiles_;
    unsigned int radius_ = 0;
    std::string smarts_;
    std::string pseudo_smiles_;
    std::string parent_smarts_;
    DeltaStatistics statistics_;
    std::string environment_smirks_;
};

/// \brief Export rule-environment statistics rows as an Arrow C stream of one
/// record batch.
///
/// The columns are the keys of the rows' ``to_dicts()``: ``rule_environment_id``
/// (uint64), ``property``, ``from_smiles``, ``to_smiles``, ``transform``,
/// ``radius`` (int64), ``smarts``, ``pseudosmiles``, ``parent_smarts``, the
/// statistics as for TransformStatistics, ``environment_smirks`` (null when
/// empty) and, when any row has Kramer statistics, the KRAMER_FIELDS columns.
///
/// \param rows Rows to export.
/// \returns The stream, which owns copies of the values.
io::ArrowStream to_arrow(const std::vector<RuleEnvironmentStatistics>& rows);

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_RULE_ENVIRONMENT_STATISTICS_H
