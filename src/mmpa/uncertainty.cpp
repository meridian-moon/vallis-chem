#include "vallis/chem/mmpa/uncertainty.h"

#include <cmath>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vallis::chem::mmpa {
namespace {

const char* const POOLED_REPLICATE_METHOD = "pooled-replicate-sd";

void require_valid_sigma(const std::string& property_name, double sigma) {
    if (!std::isfinite(sigma) || sigma < 0.0) {
        throw std::invalid_argument("sigma_exp for '" + property_name +
                                    "' must be finite and non-negative");
    }
}

// Pooled within-group standard deviation of one property's replicate groups.
struct PooledEstimate {
    double sigma = 0.0;
    unsigned int degrees_of_freedom = 0;
    unsigned int n_groups = 0;
};

PooledEstimate pool_replicates(const std::string& property_name,
                               const std::vector<std::vector<double>>& groups,
                               const ReplicateSettings& settings) {
    double sum_of_squares = 0.0;
    unsigned int degrees_of_freedom = 0;
    unsigned int usable = 0;
    for (const std::vector<double>& values : groups) {
        if (values.size() < 2) {
            continue;
        }
        double sum = 0.0;
        for (const double value : values) {
            sum += value;
        }
        const double mean = sum / static_cast<double>(values.size());
        for (const double value : values) {
            sum_of_squares += (value - mean) * (value - mean);
        }
        degrees_of_freedom += static_cast<unsigned int>(values.size() - 1);
        ++usable;
    }
    // cmp_less keeps oemmpa's integer comparison: a negative minimum is no
    // minimum. oemmpa would divide by zero for no usable group under a
    // min_df of zero or less; that is insufficient signal too.
    if (std::cmp_less(usable, settings.min_groups) ||
        std::cmp_less(degrees_of_freedom, settings.min_df) || degrees_of_freedom == 0) {
        throw std::invalid_argument(
            "insufficient replicate signal for '" + property_name + "': " + std::to_string(usable) +
            " usable group(s) (need >= " + std::to_string(settings.min_groups) +
            "), df=" + std::to_string(degrees_of_freedom) +
            " (need >= " + std::to_string(settings.min_df) + ")");
    }
    // A NaN or infinite replicate value pools to a NaN sigma, which oemmpa's
    // constructor rejected as it did a direct one.
    const double sigma = std::sqrt(sum_of_squares / degrees_of_freedom);
    require_valid_sigma(property_name, sigma);
    return {sigma, degrees_of_freedom, usable};
}

} // namespace

ExperimentalUncertainty ExperimentalUncertainty::FromSigma(
    const std::map<std::string, double>& sigma, const std::optional<std::string>& scale) {
    ExperimentalUncertainty uncertainty;
    uncertainty.scale_ = scale;
    for (const auto& [property_name, value] : sigma) {
        require_valid_sigma(property_name, value);
        uncertainty.entries_.emplace(property_name, Entry{value, std::nullopt, 0});
    }
    return uncertainty;
}

ExperimentalUncertainty ExperimentalUncertainty::FromSigma(
    double sigma, const std::string& property_name, const std::optional<std::string>& scale) {
    return FromSigma(std::map<std::string, double>{{property_name, sigma}}, scale);
}

void ReplicateSettings::Validate() const {}

ExperimentalUncertainty ExperimentalUncertainty::EmptyEstimate(const ReplicateSettings& settings) {
    settings.Validate();
    ExperimentalUncertainty uncertainty;
    uncertainty.method_ = POOLED_REPLICATE_METHOD;
    uncertainty.scale_ = settings.scale;
    return uncertainty;
}

void ExperimentalUncertainty::AddPooledEstimate(const std::string& property_name,
                                                const std::vector<std::vector<double>>& groups,
                                                const ReplicateSettings& settings) {
    const PooledEstimate estimate = pool_replicates(property_name, groups, settings);
    entries_.insert_or_assign(
        property_name, Entry{estimate.sigma, estimate.degrees_of_freedom, estimate.n_groups});
}

ExperimentalUncertainty ExperimentalUncertainty::FromReplicateGroups(
    const std::map<std::string, std::vector<std::vector<double>>>& groups,
    const ReplicateSettings& settings) {
    ExperimentalUncertainty uncertainty = EmptyEstimate(settings);
    if (groups.empty()) {
        throw std::invalid_argument("no properties had usable replicate groups");
    }
    for (const auto& [property_name, property_groups] : groups) {
        uncertainty.AddPooledEstimate(property_name, property_groups, settings);
    }
    return uncertainty;
}

ExperimentalUncertainty ExperimentalUncertainty::FromReplicateGroups(
    const std::vector<std::vector<double>>& groups, const std::string& property_name,
    const ReplicateSettings& settings) {
    ExperimentalUncertainty uncertainty = EmptyEstimate(settings);
    uncertainty.AddPooledEstimate(property_name, groups, settings);
    return uncertainty;
}

ExperimentalUncertainty ExperimentalUncertainty::FromMeasurements(
    const std::vector<Measurement>& measurements, ReplicateStratification stratify,
    const ReplicateSettings& settings) {
    ExperimentalUncertainty uncertainty = EmptyEstimate(settings);
    const bool within_source = stratify == ReplicateStratification::WITHIN_SOURCE;
    // Keys view the measurements' own strings, which outlive the grouping, so
    // a row of an existing group allocates nothing. A missing source is a
    // group of its own, distinct from an empty one, as oemmpa's (compound,
    // None) key was; POOLED keys every row by compound alone.
    using GroupKey = std::pair<std::string_view, std::optional<std::string_view>>;
    // Groups keep the order their compound first appears in, as oemmpa's
    // dictionaries did, so the pooled sums add in the same order.
    struct PropertyGroups {
        std::map<GroupKey, std::size_t> index;
        std::vector<std::vector<double>> groups;
    };
    std::map<std::string_view, PropertyGroups> by_property;
    for (const Measurement& measurement : measurements) {
        GroupKey key{measurement.compound_id, std::nullopt};
        if (within_source && measurement.source.has_value()) {
            key.second = *measurement.source;
        }
        PropertyGroups& property = by_property[measurement.property_name];
        const auto [slot, inserted] = property.index.try_emplace(key, property.groups.size());
        if (inserted) {
            property.groups.emplace_back();
        }
        property.groups[slot->second].push_back(measurement.value);
    }
    if (by_property.empty()) {
        throw std::invalid_argument("no properties had usable replicate groups");
    }
    for (const auto& [property_name, property] : by_property) {
        uncertainty.AddPooledEstimate(std::string(property_name), property.groups, settings);
    }
    return uncertainty;
}

const ExperimentalUncertainty::Entry* ExperimentalUncertainty::Find(
    const std::string& property_name) const {
    const auto entry = entries_.find(property_name);
    return entry == entries_.end() ? nullptr : &entry->second;
}

double ExperimentalUncertainty::Sigma(const std::string& property_name) const {
    const Entry* entry = Find(property_name);
    if (entry == nullptr) {
        throw std::out_of_range(property_name);
    }
    return entry->sigma;
}

std::optional<unsigned int> ExperimentalUncertainty::DegreesOfFreedom(
    const std::string& property_name) const {
    const Entry* entry = Find(property_name);
    return entry == nullptr ? std::nullopt : entry->degrees_of_freedom;
}

bool ExperimentalUncertainty::IsEstimated(const std::string& property_name) const {
    return DegreesOfFreedom(property_name).has_value();
}

unsigned int ExperimentalUncertainty::NGroups(const std::string& property_name) const {
    const Entry* entry = Find(property_name);
    return entry == nullptr ? 0 : entry->n_groups;
}

bool ExperimentalUncertainty::Has(const std::string& property_name) const {
    return Find(property_name) != nullptr;
}

std::vector<std::string> ExperimentalUncertainty::Properties() const {
    std::vector<std::string> names;
    names.reserve(entries_.size());
    for (const auto& [property_name, entry] : entries_) {
        names.push_back(property_name);
    }
    return names;
}

const std::string& ExperimentalUncertainty::GetMethod() const { return method_; }

const std::optional<std::string>& ExperimentalUncertainty::GetScale() const { return scale_; }

ExperimentalUncertainty ExperimentalUncertainty::WithSigma(
    const std::map<std::string, double>& overrides) const {
    ExperimentalUncertainty copy = *this;
    for (const auto& [property_name, value] : overrides) {
        require_valid_sigma(property_name, value);
        copy.entries_.insert_or_assign(property_name, Entry{value, std::nullopt, 0});
    }
    return copy;
}

} // namespace vallis::chem::mmpa
