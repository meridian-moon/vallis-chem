#include "vallis/chem/annotation/kinds.h"

#include "kind_support.h"

#include <cstdint>
#include <stdexcept>

namespace vallis::chem::annotation {

static_assert(sizeof(SegmentAnnotation) == sizeof(Annotation));

namespace {
using detail::describe;

std::int64_t get_int(const Annotation& a, const std::string& name) {
    return a.GetProperty(name).AsInt();
}

bool starts_with(const std::string& text, const std::string& prefix) {
    return text.starts_with(prefix);
}
} // namespace

std::string SegmentAnnotation::GetSourceReference() const {
    return HasProperty("reference_id") ? GetProperty("reference_id").AsString() : std::string();
}

void SegmentAnnotation::SetSourceReference(std::string reference_id) {
    SetProperty("reference_id", Value::FromString(std::move(reference_id)));
}

std::int64_t SegmentAnnotation::GetSourceBegin() const { return get_int(*this, "source_begin"); }

std::int64_t SegmentAnnotation::GetSourceEnd() const { return get_int(*this, "source_end"); }

void SegmentAnnotation::SetSourceRange(int begin, int end) {
    SetProperty("source_begin", Value::FromInt(begin));
    SetProperty("source_end", Value::FromInt(end));
}

std::string SegmentAnnotation::GetOrganism() const {
    return HasProperty("organism") ? GetProperty("organism").AsString() : std::string();
}

void SegmentAnnotation::SetOrganism(std::string organism) {
    SetProperty("organism", Value::FromString(std::move(organism)));
}

std::int64_t SegmentAnnotation::GetTaxonId() const { return get_int(*this, "taxon_id"); }

void SegmentAnnotation::SetTaxonId(int taxon_id) {
    SetProperty("taxon_id", Value::FromInt(taxon_id));
}

SegmentAnnotation SegmentAnnotation::OfResidues(std::string segment_type, std::string chain,
                                                int begin_number, char begin_icode, int end_number,
                                                char end_icode, std::string component) {
    SegmentAnnotation segment;
    segment.SetSegmentType(std::move(segment_type));
    segment.AddTarget(Target::ResidueRange(std::move(chain), begin_number, begin_icode, end_number,
                                           end_icode, ROLE_SUBJECT, std::move(component)));
    // Not validated here, unlike the other named constructors: a ``reference`` or
    // ``fusion_partner`` segment needs properties that only the caller can set afterwards.
    return segment;
}

SegmentAnnotation SegmentAnnotation::FromAnnotation(const Annotation& annotation) {
    detail::require_kind(annotation, KIND_SEGMENT);
    SegmentAnnotation segment;
    static_cast<Annotation&>(segment) = annotation;
    segment.Validate();
    return segment;
}

void SegmentAnnotation::Validate() const {
    Annotation::Validate();
    const std::vector<Target> subjects = TargetsWithRole(ROLE_SUBJECT);
    if (subjects.size() != 1) {
        throw std::invalid_argument(describe(*this) +
                                    "a segment needs exactly one SUBJECT target, found " +
                                    std::to_string(subjects.size()));
    }
    const Target& subject = subjects.front();
    const bool residue_range = subject.form == TargetForm::RESIDUE_RANGE;
    const bool entity_range =
        subject.form == TargetForm::REFERENCE_RANGE && starts_with(subject.reference_id, "entity:");
    if (!residue_range && !entity_range) {
        throw std::invalid_argument(describe(*this) +
                                    "a segment's SUBJECT must be a residue range or a "
                                    "reference range on an 'entity:' reference");
    }
    const std::string& type = GetType();
    if (type == SEGMENT_REFERENCE || type == SEGMENT_FUSION_PARTNER) {
        for (const char* name : {"reference_id", "source_begin", "source_end"}) {
            if (!HasProperty(name)) {
                throw std::invalid_argument(describe(*this) + "a segment of type '" + type +
                                            "' needs the property '" + name + "'");
            }
        }
    }
}

} // namespace vallis::chem::annotation
