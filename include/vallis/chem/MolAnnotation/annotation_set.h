/// \file annotation_set.h
/// \brief The container that owns a molecule's annotations and reference sequences.
#pragma once

#include "vallis/chem/MolAnnotation/annotation.h"
#include "vallis/chem/MolAnnotation/sequence.h"

#include <cstddef>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Vallis::MolAnnotation {

class AnnotationSet;

#ifndef SWIG
namespace detail {

/// \brief Grants the JSON reader and merge code access to AnnotationSet::AddRestoring.
class AnnotationSetAccess {
public:
    static std::string AddRestoring(AnnotationSet& set, Annotation annotation);
};

} // namespace detail
#endif

/// \brief Owns annotations in insertion order and the reference sequences they address.
///
/// Ids of the form ``a<N>`` (no leading zero) are reserved for ids the set
/// generates, so a caller-chosen id can never collide with a later generated
/// one. Every id matching that form is reserved, however many digits it has.
/// Generation stops with std::overflow_error before a<SIZE_MAX>. Reading code that restores saved
/// annotations bypasses that rule.
class AnnotationSet {
public:
    /// \brief Validate and store an annotation and return its id.
    ///
    /// An empty id gets the next free ``a<N>``. Throws std::invalid_argument for
    /// an invalid annotation, a reserved id or an id already in use.
    std::string Add(Annotation annotation);
    /// \brief Remove an annotation; throws std::out_of_range for an unknown id.
    void Remove(const std::string& id);
    /// \brief Replace the annotation with the same id, keeping its position.
    ///
    /// Throws std::out_of_range for an unknown id and std::invalid_argument for an
    /// invalid annotation.
    void Replace(Annotation annotation);
    /// \brief A copy of an annotation; throws std::out_of_range for an unknown id.
    Annotation Get(const std::string& id) const;
    /// \brief A copy converted to a typed class through its FromAnnotation.
    template <class T>
    T Get(const std::string& id) const {
        return T::FromAnnotation(Get(id));
    }
    bool Contains(const std::string& id) const;
    std::size_t Size() const { return annotations_.size(); }
    /// \brief Copies of every annotation in insertion order.
    std::vector<Annotation> Annotations() const { return annotations_; }

    /// \brief Store a reference sequence.
    ///
    /// Adding an equal sequence again does nothing; the same id with other content
    /// throws std::invalid_argument, as does a sequence that fails Check.
    void AddReference(ReferenceSequence reference);
    /// \brief A copy of a reference sequence; throws std::out_of_range for an unknown id.
    ReferenceSequence GetReference(const std::string& id) const;
    bool HasReference(const std::string& id) const;
    /// \brief Copies of every reference sequence in insertion order.
    std::vector<ReferenceSequence> References() const { return references_; }

private:
    friend class detail::AnnotationSetAccess;

    /// \brief Like Add but allows reserved ids and keeps the counter above restored ones.
    ///
    /// Throws std::invalid_argument for a reserved id whose number does not fit
    /// in size_t or equals SIZE_MAX, which would wrap the counter.
    std::string AddRestoring(Annotation annotation);
    std::string Insert(Annotation annotation, bool restoring);

    std::vector<Annotation> annotations_;
    std::unordered_map<std::string, std::size_t> positions_;
    std::size_t next_id_ = 1;
    std::vector<ReferenceSequence> references_;
    std::unordered_map<std::string, std::size_t> reference_positions_;
};

#ifndef SWIG
namespace detail {

inline std::string AnnotationSetAccess::AddRestoring(AnnotationSet& set, Annotation annotation) {
    return set.AddRestoring(std::move(annotation));
}

} // namespace detail
#endif

} // namespace Vallis::MolAnnotation
