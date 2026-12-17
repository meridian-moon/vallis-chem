#include "vallis/chem/MolAnnotation/registry.h"

#include "vallis/chem/MolAnnotation/kinds.h"

#include <algorithm>
#include <mutex>
#include <stdexcept>

namespace Vallis::MolAnnotation {

namespace {
// Placeholder for kinds whose class has not been written yet; replaced by the
// kind's own validator when that class arrives.
void no_rules(const Annotation&) {}
} // namespace

KindRegistry::KindRegistry() {
    validators_.emplace(KIND_REGION,
                        [](const Annotation& a) { RegionAnnotation::FromAnnotation(a); });
    validators_.emplace(KIND_SEGMENT,
                        [](const Annotation& a) { SegmentAnnotation::FromAnnotation(a); });
    validators_.emplace(KIND_SITE, [](const Annotation& a) { SiteAnnotation::FromAnnotation(a); });
    validators_.emplace(KIND_CONNECTION,
                        [](const Annotation& a) { ConnectionAnnotation::FromAnnotation(a); });
    validators_.emplace(KIND_INTERACTION,
                        [](const Annotation& a) { InteractionAnnotation::FromAnnotation(a); });
    // The classes for these kinds arrive in a later task.
    validators_.emplace(KIND_VARIANT, no_rules);
    validators_.emplace(KIND_MISSING, no_rules);
}

KindRegistry& KindRegistry::Instance() {
    static KindRegistry registry;
    return registry;
}

void KindRegistry::Register(const std::string& kind, Validator validator) {
    std::unique_lock lock(mutex_);
    if (!validators_.emplace(kind, std::move(validator)).second) {
        throw std::logic_error("kind '" + kind + "' is already registered");
    }
}

bool KindRegistry::IsRegistered(const std::string& kind) const {
    std::shared_lock lock(mutex_);
    return validators_.count(kind) != 0;
}

void KindRegistry::Validate(const Annotation& annotation) const {
    Validator validator;
    {
        // Copied out so a validator may itself use the registry without
        // deadlocking against a pending Register.
        std::shared_lock lock(mutex_);
        const auto it = validators_.find(annotation.GetKind());
        if (it == validators_.end()) {
            return;
        }
        validator = it->second;
    }
    validator(annotation);
}

std::vector<std::string> KindRegistry::Kinds() const {
    std::vector<std::string> kinds;
    {
        std::shared_lock lock(mutex_);
        kinds.reserve(validators_.size());
        for (const auto& entry : validators_) {
            kinds.push_back(entry.first);
        }
    }
    std::sort(kinds.begin(), kinds.end());
    return kinds;
}

} // namespace Vallis::MolAnnotation
