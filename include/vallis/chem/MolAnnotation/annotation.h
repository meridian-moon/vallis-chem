/// \file annotation.h
/// \brief The annotation record every annotation class builds on.
#pragma once

#include "vallis/chem/MolAnnotation/provenance.h"
#include "vallis/chem/MolAnnotation/target.h"
#include "vallis/chem/MolAnnotation/value.h"

#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::MolAnnotation {

/// \brief A typed note about one or more places in a molecule.
///
/// Subclasses add behavior, not data members: everything an annotation carries
/// lives here so that copies, comparison and serialization stay uniform.
class Annotation {
public:
    Annotation() = default;
    explicit Annotation(std::string kind) : kind_(std::move(kind)) {}
    Annotation(const Annotation&) = default;
    Annotation(Annotation&&) noexcept = default;
    Annotation& operator=(const Annotation&) = default;
    Annotation& operator=(Annotation&&) noexcept = default;
    virtual ~Annotation() = default;

    const std::string& GetId() const { return id_; }
    void SetId(std::string id) { id_ = std::move(id); }
    const std::string& GetKind() const { return kind_; }
    void SetKind(std::string kind) { kind_ = std::move(kind); }
    const std::string& GetType() const { return type_; }
    void SetType(std::string type) { type_ = std::move(type); }
    const std::string& GetLabel() const { return label_; }
    void SetLabel(std::string label) { label_ = std::move(label); }

    /// \brief The tags in sorted order.
    std::vector<std::string> GetTags() const;
    void AddTag(const std::string& tag);
    void RemoveTag(const std::string& tag);
    bool HasTag(const std::string& tag) const;

    const Provenance& GetProvenance() const { return provenance_; }
    void SetProvenance(Provenance provenance) { provenance_ = std::move(provenance); }

    /// \brief Read a property; throws std::out_of_range when it is not set.
    const Value& GetProperty(const std::string& name) const;
    void SetProperty(const std::string& name, Value value);
    bool HasProperty(const std::string& name) const;
    void RemoveProperty(const std::string& name);
    /// \brief The property names in sorted order.
    std::vector<std::string> PropertyNames() const;

    /// \brief Append a target; throws std::invalid_argument when it is malformed.
    void AddTarget(Target target);
    const std::vector<Target>& GetTargets() const { return targets_; }
    /// \brief The targets with the given role, in order.
    std::vector<Target> TargetsWithRole(const std::string& role) const;
    /// \brief Remove one target; throws std::out_of_range for a bad index.
    void RemoveTarget(std::size_t index);
    void ClearTargets() { targets_.clear(); }

    /// \brief Throw std::invalid_argument when the annotation is inconsistent.
    ///
    /// The base class checks every target; subclasses extend it.
    virtual void Validate() const;

    bool operator==(const Annotation& other) const;

private:
    std::string id_;
    std::string kind_;
    std::string type_;
    std::string label_;
    std::set<std::string> tags_;
    Provenance provenance_;
    std::map<std::string, Value> properties_;
    std::vector<Target> targets_;
};

} // namespace Vallis::MolAnnotation
