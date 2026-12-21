#include "vallis/chem/annotation/annotation.h"

#include <stdexcept>
#include <type_traits>

namespace vallis::chem::annotation {

// AnnotationSet::Replace moves an annotation into place after its indexes have changed, so
// the move must not throw; a throwing move would silently be a copy and break the guarantee.
static_assert(std::is_nothrow_move_constructible_v<Annotation>);
static_assert(std::is_nothrow_move_assignable_v<Annotation>);

std::vector<std::string> Annotation::GetTags() const { return {tags_.begin(), tags_.end()}; }

void Annotation::AddTag(const std::string& tag) { tags_.insert(tag); }

void Annotation::RemoveTag(const std::string& tag) { tags_.erase(tag); }

bool Annotation::HasTag(const std::string& tag) const { return tags_.count(tag) != 0; }

const Value& Annotation::GetProperty(const std::string& name) const {
    const auto it = properties_.find(name);
    if (it == properties_.end()) {
        throw std::out_of_range("no property '" + name + "'");
    }
    return it->second;
}

void Annotation::SetProperty(const std::string& name, Value value) {
    properties_.insert_or_assign(name, std::move(value));
}

bool Annotation::HasProperty(const std::string& name) const { return properties_.count(name) != 0; }

void Annotation::RemoveProperty(const std::string& name) { properties_.erase(name); }

std::vector<std::string> Annotation::PropertyNames() const {
    std::vector<std::string> names;
    names.reserve(properties_.size());
    for (const auto& entry : properties_) {
        names.push_back(entry.first);
    }
    return names;
}

void Annotation::AddTarget(Target target) {
    target.Check();
    targets_.push_back(std::move(target));
}

std::vector<Target> Annotation::TargetsWithRole(const std::string& role) const {
    std::vector<Target> matches;
    for (const Target& target : targets_) {
        if (target.role == role) {
            matches.push_back(target);
        }
    }
    return matches;
}

void Annotation::RemoveTarget(std::size_t index) {
    if (index >= targets_.size()) {
        throw std::out_of_range("target index " + std::to_string(index) + " out of range");
    }
    targets_.erase(targets_.begin() + static_cast<std::ptrdiff_t>(index));
}

void Annotation::Validate() const {
    for (const Target& target : targets_) {
        target.Check();
    }
}

bool Annotation::operator==(const Annotation& other) const {
    return id_ == other.id_ && kind_ == other.kind_ && type_ == other.type_ &&
           label_ == other.label_ && tags_ == other.tags_ && provenance_ == other.provenance_ &&
           properties_ == other.properties_ && targets_ == other.targets_;
}

} // namespace vallis::chem::annotation
