#include "vallis/chem/annotation/kinds.h"

#include "kind_support.h"

#include <stdexcept>
#include <utility>

namespace vallis::chem::annotation {

static_assert(sizeof(VariantAnnotation) == sizeof(Annotation));

namespace {
using detail::describe;

std::string get_text(const Annotation& a, const std::string& name) {
    return a.HasProperty(name) ? a.GetProperty(name).AsString() : std::string();
}

bool is_variant_subject(const Target& target) {
    return target.form == TargetForm::REFERENCE_RANGE || target.form == TargetForm::RESIDUE;
}

/// Read a required string property, naming the annotation when it is absent or not text.
const std::string& require_text(const Annotation& a, const std::string& name) {
    if (!a.HasProperty(name) || a.GetProperty(name).Kind() != ValueKind::STRING) {
        throw std::invalid_argument(describe(a) + "a variant needs the string property '" + name +
                                    "'");
    }
    return a.GetProperty(name).AsString();
}

VariantAnnotation make_variant(std::string variant_type, std::string reference_id, int begin,
                               int end, std::string reference_residues,
                               std::string observed_residues, std::string origin) {
    VariantAnnotation variant;
    variant.SetVariantType(std::move(variant_type));
    variant.SetReferenceResidues(std::move(reference_residues));
    variant.SetObservedResidues(std::move(observed_residues));
    variant.SetOrigin(std::move(origin));
    variant.AddTarget(Target::ReferenceRange(std::move(reference_id), begin, end));
    variant.Validate();
    return variant;
}
} // namespace

std::string VariantAnnotation::GetOrigin() const { return get_text(*this, "origin"); }

void VariantAnnotation::SetOrigin(std::string origin) {
    SetProperty("origin", Value::FromString(std::move(origin)));
}

std::string VariantAnnotation::GetReferenceResidues() const {
    return get_text(*this, "reference_residues");
}

void VariantAnnotation::SetReferenceResidues(std::string residues) {
    SetProperty("reference_residues", Value::FromString(std::move(residues)));
}

std::string VariantAnnotation::GetObservedResidues() const {
    return get_text(*this, "observed_residues");
}

void VariantAnnotation::SetObservedResidues(std::string residues) {
    SetProperty("observed_residues", Value::FromString(std::move(residues)));
}

bool VariantAnnotation::GetReferenceRange(Target& out) const {
    for (const Target& target : TargetsWithRole(ROLE_SUBJECT)) {
        if (target.form == TargetForm::REFERENCE_RANGE) {
            out = target;
            return true;
        }
    }
    return false;
}

std::vector<ResidueKey> VariantAnnotation::ObservedResidueKeys() const {
    std::vector<ResidueKey> keys;
    for (const Target& target : TargetsWithRole(ROLE_SUBJECT)) {
        if (target.form == TargetForm::RESIDUE) {
            keys.push_back(target.residue);
        }
    }
    return keys;
}

std::vector<Target> VariantAnnotation::Anchors() const { return TargetsWithRole(ROLE_ANCHOR); }

VariantAnnotation VariantAnnotation::Substitution(std::string reference_id, int position,
                                                  std::string reference_residues,
                                                  std::string observed_residues,
                                                  std::string origin) {
    return make_variant(VARIANT_SUBSTITUTION, std::move(reference_id), position, position,
                        std::move(reference_residues), std::move(observed_residues),
                        std::move(origin));
}

VariantAnnotation VariantAnnotation::Insertion(std::string reference_id, int after_position,
                                               std::string inserted, std::string origin) {
    // An insertion sits between two positions, which the spec writes as the empty range
    // ``after_position + 1 .. after_position``.
    return make_variant(VARIANT_INSERTION, std::move(reference_id), after_position + 1,
                        after_position, "", std::move(inserted), std::move(origin));
}

VariantAnnotation VariantAnnotation::Deletion(std::string reference_id, int begin, int end,
                                              std::string deleted, std::string origin) {
    return make_variant(VARIANT_DELETION, std::move(reference_id), begin, end, std::move(deleted),
                        "", std::move(origin));
}

VariantAnnotation VariantAnnotation::FromAnnotation(const Annotation& annotation) {
    detail::require_kind(annotation, KIND_VARIANT);
    VariantAnnotation variant;
    static_cast<Annotation&>(variant) = annotation;
    variant.Validate();
    return variant;
}

void VariantAnnotation::Validate() const {
    Annotation::Validate();
    bool has_subject = false;
    for (const Target& target : TargetsWithRole(ROLE_SUBJECT)) {
        has_subject = has_subject || is_variant_subject(target);
    }
    if (!has_subject) {
        throw std::invalid_argument(describe(*this) +
                                    "a variant needs a SUBJECT target that is a reference range "
                                    "or a residue");
    }
    const std::string& reference = require_text(*this, "reference_residues");
    const std::string& observed = require_text(*this, "observed_residues");
    if (require_text(*this, "origin").empty()) {
        throw std::invalid_argument(describe(*this) + "a variant's origin must not be empty");
    }

    Target range;
    if (!GetReferenceRange(range)) {
        return;
    }
    const std::string& type = GetType();
    if (type == VARIANT_SUBSTITUTION) {
        if (range.begin != range.end) {
            throw std::invalid_argument(describe(*this) +
                                        "a substitution needs a one-position reference range");
        }
        if (reference.size() != 1 || observed.size() != 1) {
            throw std::invalid_argument(describe(*this) +
                                        "a substitution needs one-letter reference and observed "
                                        "residues");
        }
    } else if (type == VARIANT_INSERTION) {
        if (range.begin != range.end + 1) {
            throw std::invalid_argument(describe(*this) +
                                        "an insertion needs an empty reference range "
                                        "(begin == end + 1)");
        }
        if (!reference.empty()) {
            throw std::invalid_argument(describe(*this) + "an insertion has no reference residues");
        }
    } else if (type == VARIANT_DELETION) {
        if (!observed.empty()) {
            throw std::invalid_argument(describe(*this) + "a deletion has no observed residues");
        }
        const int range_length = range.end - range.begin + 1;
        if (std::cmp_not_equal(reference.size(), range_length)) {
            throw std::invalid_argument(describe(*this) +
                                        "a deletion's reference residues must match the length "
                                        "of its reference range");
        }
    }
}

} // namespace vallis::chem::annotation
