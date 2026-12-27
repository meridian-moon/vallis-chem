#include "vallis/chem/mmpa/opportunity.h"

#include <stdexcept>

namespace vallis::chem::mmpa {

namespace {

void validate_min_evidence(int min_evidence) {
    if (min_evidence < 0) {
        throw std::invalid_argument("min_evidence must be greater than or equal to zero");
    }
}

// oemmpa's coerce_objective (_workflow.py), shared by both option structs.
std::optional<Objective> coerce_objective(const std::optional<Objective>& objective,
                                          const std::optional<std::string>& property_name,
                                          std::optional<bool> higher_is_better,
                                          Aggregation aggregation) {
    if (!objective.has_value()) {
        if (!property_name.has_value()) {
            return std::nullopt;
        }
        Objective built{
            .property_name = *property_name,
            .direction =
                higher_is_better.value_or(true) ? Direction::INCREASE : Direction::DECREASE,
            .aggregation = aggregation,
        };
        built.Validate();
        return built;
    }

    objective->Validate();
    if (property_name.has_value() && *property_name != objective->property_name) {
        throw std::invalid_argument("property_name must match objective");
    }
    if (higher_is_better.has_value() && *higher_is_better != objective->HigherIsBetter()) {
        throw std::invalid_argument("higher_is_better must match objective");
    }
    // oemmpa compared against its "avg" default, so an explicit average never
    // conflicts. An unknown aggregation failed normalization first, with the
    // message Objective::Validate gives for it.
    if (aggregation != Aggregation::AVG) {
        Objective{.aggregation = aggregation}.Validate();
        if (aggregation != objective->aggregation) {
            throw std::invalid_argument("aggregation must match objective");
        }
    }
    return objective;
}

} // namespace

void GenerateOptions::Validate() const { static_cast<void>(ResolveObjective()); }

std::optional<Objective> GenerateOptions::ResolveObjective() const {
    validate_min_evidence(min_evidence);
    return coerce_objective(objective, property_name, higher_is_better, aggregation);
}

void OpportunityOptions::Validate() const { static_cast<void>(ResolveObjective()); }

Objective OpportunityOptions::ResolveObjective() const {
    validate_min_evidence(min_evidence);
    std::optional<Objective> resolved =
        coerce_objective(objective, property_name, higher_is_better, aggregation);
    if (!resolved.has_value()) {
        throw std::invalid_argument("objective or property_name is required");
    }
    return *std::move(resolved);
}

} // namespace vallis::chem::mmpa
