#include "vallis/chem/mmpa/rule_environment_statistics.h"

#include <stdexcept>
#include <string>
#include <utility>

namespace vallis::chem::mmpa {

RuleEnvironmentStatistics::RuleEnvironmentStatistics(
    std::uint64_t rule_environment_id, std::string property_name, std::string from_smiles,
    std::string to_smiles, unsigned int radius, std::string smarts, std::string pseudo_smiles,
    std::string parent_smarts, const DeltaStatistics& statistics, std::string environment_smirks)
    : rule_environment_id_(rule_environment_id),
      property_name_(std::move(property_name)),
      from_smiles_(std::move(from_smiles)),
      to_smiles_(std::move(to_smiles)),
      transform_smiles_(from_smiles_ + ">>" + to_smiles_),
      radius_(radius),
      smarts_(std::move(smarts)),
      pseudo_smiles_(std::move(pseudo_smiles)),
      parent_smarts_(std::move(parent_smarts)),
      statistics_(statistics),
      environment_smirks_(std::move(environment_smirks)) {}

std::uint64_t RuleEnvironmentStatistics::GetRuleEnvironmentId() const {
    return rule_environment_id_;
}

const std::string& RuleEnvironmentStatistics::GetPropertyName() const { return property_name_; }

const std::string& RuleEnvironmentStatistics::GetFromSmiles() const { return from_smiles_; }

const std::string& RuleEnvironmentStatistics::GetToSmiles() const { return to_smiles_; }

const std::string& RuleEnvironmentStatistics::GetTransformSmiles() const {
    return transform_smiles_;
}

unsigned int RuleEnvironmentStatistics::GetRadius() const { return radius_; }

const std::string& RuleEnvironmentStatistics::GetSmarts() const { return smarts_; }

const std::string& RuleEnvironmentStatistics::GetPseudoSmiles() const { return pseudo_smiles_; }

const std::string& RuleEnvironmentStatistics::GetParentSmarts() const { return parent_smarts_; }

std::uint32_t RuleEnvironmentStatistics::GetCount() const { return statistics_.count; }

double RuleEnvironmentStatistics::GetAvg() const { return statistics_.avg; }

bool RuleEnvironmentStatistics::HasStd() const { return statistics_.std.has_value(); }

double RuleEnvironmentStatistics::GetStd() const { return statistics_.std.value_or(0.0); }

bool RuleEnvironmentStatistics::HasKurtosis() const { return statistics_.kurtosis.has_value(); }

double RuleEnvironmentStatistics::GetKurtosis() const { return statistics_.kurtosis.value_or(0.0); }

bool RuleEnvironmentStatistics::HasSkewness() const { return statistics_.skewness.has_value(); }

double RuleEnvironmentStatistics::GetSkewness() const { return statistics_.skewness.value_or(0.0); }

double RuleEnvironmentStatistics::GetMin() const { return statistics_.min; }

double RuleEnvironmentStatistics::GetQ1() const { return statistics_.q1; }

double RuleEnvironmentStatistics::GetMedian() const { return statistics_.median; }

double RuleEnvironmentStatistics::GetQ3() const { return statistics_.q3; }

double RuleEnvironmentStatistics::GetMax() const { return statistics_.max; }

bool RuleEnvironmentStatistics::HasPairedT() const { return statistics_.paired_t.has_value(); }

double RuleEnvironmentStatistics::GetPairedT() const { return statistics_.paired_t.value_or(0.0); }

bool RuleEnvironmentStatistics::HasPValue() const { return statistics_.p_value.has_value(); }

double RuleEnvironmentStatistics::GetPValue() const { return statistics_.p_value.value_or(0.0); }

const std::string& RuleEnvironmentStatistics::GetEnvironmentSmirks() const {
    return environment_smirks_;
}

double RuleEnvironmentStatistics::PredictedDelta(Aggregation aggregation) const {
    switch (aggregation) {
        case Aggregation::AVG:
            return statistics_.avg;
        case Aggregation::MEDIAN:
            return statistics_.median;
    }
    throw std::invalid_argument("unsupported aggregation: " +
                                std::to_string(static_cast<int>(aggregation)));
}

} // namespace vallis::chem::mmpa
