#include "vallis/chem/MolAnnotation/kinds.h"

#include <stdexcept>

namespace Vallis::MolAnnotation {

static_assert(sizeof(SegmentAnnotation) == sizeof(Annotation));

namespace {
std::string describe(const Annotation& a) {
    return "annotation " + (a.GetId().empty() ? std::string("(no id)") : a.GetId()) + ": ";
}

int get_int(const Annotation& a, const std::string& name) {
    return static_cast<int>(a.GetProperty(name).AsInt());
}

bool starts_with(const std::string& text, const std::string& prefix) {
    return text.compare(0, prefix.size(), prefix) == 0;
}
} // namespace

std::string SegmentAnnotation::GetSourceReference() const {
    return HasProperty("reference_id") ? GetProperty("reference_id").AsString() : std::string();
}

void SegmentAnnotation::SetSourceReference(std::string reference_id) {
    SetProperty("reference_id", Value::FromString(std::move(reference_id)));
}

int SegmentAnnotation::GetSourceBegin() const { return get_int(*this, "source_begin"); }

int SegmentAnnotation::GetSourceEnd() const { return get_int(*this, "source_end"); }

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

int SegmentAnnotation::GetTaxonId() const { return get_int(*this, "taxon_id"); }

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
    return segment;
}

SegmentAnnotation SegmentAnnotation::FromAnnotation(const Annotation& annotation) {
    if (annotation.GetKind() != KIND_SEGMENT) {
        throw std::invalid_argument(
            "annotation " +
            (annotation.GetId().empty() ? std::string("(no id)") : annotation.GetId()) +
            " is kind '" + annotation.GetKind() + "', not 'segment'");
    }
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

} // namespace Vallis::MolAnnotation
