#include "vallis/chem/MolAnnotation/annotation_set.h"

#include "vallis/chem/MolAnnotation/registry.h"

#include <algorithm>
#include <cstdint>
#include <optional>
#include <stdexcept>

namespace Vallis::MolAnnotation {

namespace {

/// True for the reserved generated-id form ^a[1-9][0-9]*$, whatever the number's size.
bool is_generated_form(const std::string& id) {
    if (id.size() < 2 || id[0] != 'a' || id[1] < '1' || id[1] > '9') {
        return false;
    }
    return std::all_of(id.begin() + 2, id.end(), [](char c) { return c >= '0' && c <= '9'; });
}

/// The number of a generated-form id, or nullopt when it does not fit in size_t.
std::optional<std::size_t> generated_number(const std::string& id) {
    std::size_t value = 0;
    for (std::size_t i = 1; i < id.size(); ++i) {
        const auto digit = static_cast<std::size_t>(id[i] - '0');
        if (value > (SIZE_MAX - digit) / 10) {
            return std::nullopt;
        }
        value = value * 10 + digit;
    }
    return value;
}

} // namespace

void ReferenceSequence::Check() const {
    if (id.empty()) {
        throw std::invalid_argument("reference sequence needs an id");
    }
    const bool upper_only =
        std::all_of(sequence.begin(), sequence.end(), [](char c) { return c >= 'A' && c <= 'Z'; });
    if (!upper_only) {
        throw std::invalid_argument("reference '" + id +
                                    "' sequence must contain only upper-case letters");
    }
}

std::string AnnotationSet::Insert(Annotation annotation, bool restoring) {
    KindRegistry::Instance().Validate(annotation);
    // Every step that can reject the annotation runs before the first mutation,
    // and the vector push precedes the map insert, which is undone if it throws,
    // so a failure (including std::bad_alloc) leaves the set unchanged.
    std::size_t next_id = next_id_;
    if (annotation.GetId().empty()) {
        // A restored or removed id may leave gaps, so skip any that is taken.
        // a<SIZE_MAX> is never generated: the counter would wrap to a0 after it.
        std::string generated;
        while (true) {
            if (next_id == SIZE_MAX) {
                throw std::overflow_error("generated ids are exhausted");
            }
            generated = "a" + std::to_string(next_id++);
            if (positions_.count(generated) == 0) {
                break;
            }
        }
        annotation.SetId(std::move(generated));
    } else {
        const std::string& given = annotation.GetId();
        if (positions_.count(given) != 0) {
            throw std::invalid_argument("id '" + given + "' is already used");
        }
        if (restoring && is_generated_form(given)) {
            // Restoring a<SIZE_MAX> would wrap the counter, so it must stay below it.
            const auto number = generated_number(given);
            if (!number || *number == SIZE_MAX) {
                throw std::invalid_argument("id '" + given + "' is too large for a generated id");
            }
            next_id = std::max(next_id, *number + 1);
        }
    }
    std::string id = annotation.GetId();
    annotations_.push_back(std::move(annotation));
    try {
        positions_.emplace(id, annotations_.size() - 1);
    } catch (...) {
        annotations_.pop_back();
        throw;
    }
    next_id_ = next_id;
    return id;
}

std::string AnnotationSet::Add(Annotation annotation) {
    const std::string& id = annotation.GetId();
    if (is_generated_form(id)) {
        throw std::invalid_argument("id '" + id + "' is reserved for generated ids");
    }
    return Insert(std::move(annotation), false);
}

std::string AnnotationSet::AddRestoring(Annotation annotation) {
    return Insert(std::move(annotation), true);
}

void AnnotationSet::Remove(const std::string& id) {
    const auto found = positions_.find(id);
    if (found == positions_.end()) {
        throw std::out_of_range("no annotation '" + id + "'");
    }
    const std::size_t position = found->second;
    annotations_.erase(annotations_.begin() + static_cast<std::ptrdiff_t>(position));
    positions_.erase(found);
    for (std::size_t i = position; i < annotations_.size(); ++i) {
        positions_[annotations_[i].GetId()] = i;
    }
}

void AnnotationSet::Replace(Annotation annotation) {
    // The id must already be in the set, so the reserved-id rule, which applies
    // only to ids the set does not hold, never rejects a replacement.
    const auto found = positions_.find(annotation.GetId());
    if (found == positions_.end()) {
        throw std::out_of_range("no annotation '" + annotation.GetId() + "'");
    }
    KindRegistry::Instance().Validate(annotation);
    annotations_[found->second] = std::move(annotation);
}

Annotation AnnotationSet::Get(const std::string& id) const {
    const auto found = positions_.find(id);
    if (found == positions_.end()) {
        throw std::out_of_range("no annotation '" + id + "'");
    }
    return annotations_[found->second];
}

bool AnnotationSet::Contains(const std::string& id) const { return positions_.count(id) != 0; }

void AnnotationSet::AddReference(ReferenceSequence reference) {
    reference.Check();
    const auto found = reference_positions_.find(reference.id);
    if (found != reference_positions_.end()) {
        if (references_[found->second] == reference) {
            return;
        }
        throw std::invalid_argument("reference '" + reference.id +
                                    "' already exists with different content");
    }
    // Push first and undo on a failed map insert, so a throw leaves no stale position.
    const std::string id = reference.id;
    references_.push_back(std::move(reference));
    try {
        reference_positions_.emplace(id, references_.size() - 1);
    } catch (...) {
        references_.pop_back();
        throw;
    }
}

ReferenceSequence AnnotationSet::GetReference(const std::string& id) const {
    const auto found = reference_positions_.find(id);
    if (found == reference_positions_.end()) {
        throw std::out_of_range("no reference '" + id + "'");
    }
    return references_[found->second];
}

bool AnnotationSet::HasReference(const std::string& id) const {
    return reference_positions_.count(id) != 0;
}

} // namespace Vallis::MolAnnotation
