#include "vallis/chem/MolAnnotation/annotation_set.h"

#include "vallis/chem/MolAnnotation/registry.h"

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace Vallis::MolAnnotation {

namespace {

/// Match ^a[1-9][0-9]*$ and return the number, or 0 when the id is another form.
/// A number too large for size_t counts as not generated, which the counter
/// could never reach anyway.
std::size_t generated_number(const std::string& id) {
    if (id.size() < 2 || id[0] != 'a' || id[1] < '1' || id[1] > '9') {
        return 0;
    }
    std::size_t value = 0;
    for (std::size_t i = 1; i < id.size(); ++i) {
        if (id[i] < '0' || id[i] > '9') {
            return 0;
        }
        const auto digit = static_cast<std::size_t>(id[i] - '0');
        if (value > (SIZE_MAX - digit) / 10) {
            return 0;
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

std::string AnnotationSet::Insert(Annotation annotation) {
    KindRegistry::Instance().Validate(annotation);
    if (annotation.GetId().empty()) {
        // A restored or removed id may leave gaps, so skip any that is taken.
        std::string generated;
        do {
            generated = "a" + std::to_string(next_id_++);
        } while (positions_.count(generated) != 0);
        annotation.SetId(std::move(generated));
    } else if (positions_.count(annotation.GetId()) != 0) {
        throw std::invalid_argument("id '" + annotation.GetId() + "' is already used");
    }
    const std::size_t number = generated_number(annotation.GetId());
    if (number >= next_id_) {
        next_id_ = number + 1;
    }
    std::string id = annotation.GetId();
    positions_.emplace(id, annotations_.size());
    annotations_.push_back(std::move(annotation));
    return id;
}

std::string AnnotationSet::Add(Annotation annotation) {
    const std::string& id = annotation.GetId();
    if (generated_number(id) != 0) {
        throw std::invalid_argument("id '" + id + "' is reserved for generated ids");
    }
    return Insert(std::move(annotation));
}

std::string AnnotationSet::AddRestoring(Annotation annotation) {
    return Insert(std::move(annotation));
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
    reference_positions_.emplace(reference.id, references_.size());
    references_.push_back(std::move(reference));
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
