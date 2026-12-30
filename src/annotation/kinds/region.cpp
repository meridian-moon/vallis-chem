#include "vallis/chem/annotation/kinds.h"

#include "kind_support.h"

#include <stdexcept>

namespace vallis::chem::annotation {

static_assert(sizeof(RegionAnnotation) == sizeof(Annotation));

namespace {
using detail::describe;

bool is_region_subject(const Target& target) {
    switch (target.form) {
        case TargetForm::REFERENCE_RANGE:
        case TargetForm::RESIDUE_RANGE:
            return true;
        case TargetForm::FRAGMENT:
            return !target.residues.empty() && target.atoms.empty();
        default:
            return false;
    }
}
} // namespace

std::string RegionAnnotation::GetPattern() const {
    return HasProperty("pattern") ? GetProperty("pattern").AsString() : std::string();
}

void RegionAnnotation::SetPattern(std::string pattern) {
    SetProperty("pattern", Value::FromString(std::move(pattern)));
}

RegionAnnotation RegionAnnotation::Domain(std::string reference_id, int begin, int end,
                                          std::string label) {
    RegionAnnotation region;
    region.SetRegionType(REGION_DOMAIN);
    region.SetLabel(std::move(label));
    region.AddTarget(Target::ReferenceRange(std::move(reference_id), begin, end));
    region.Validate();
    return region;
}

RegionAnnotation RegionAnnotation::OfResidues(std::string region_type, std::string chain,
                                              int begin_number, char begin_icode, int end_number,
                                              char end_icode, std::string component) {
    RegionAnnotation region;
    region.SetRegionType(std::move(region_type));
    region.AddTarget(Target::ResidueRange(std::move(chain), begin_number, begin_icode, end_number,
                                          end_icode, ROLE_SUBJECT, std::move(component)));
    region.Validate();
    return region;
}

RegionAnnotation RegionAnnotation::FromAnnotation(const Annotation& annotation) {
    detail::require_kind(annotation, KIND_REGION);
    RegionAnnotation region;
    static_cast<Annotation&>(region) = annotation;
    region.Validate();
    return region;
}

void RegionAnnotation::Validate() const {
    Annotation::Validate();
    for (const Target& target : TargetsWithRole(ROLE_SUBJECT)) {
        if (is_region_subject(target)) {
            return;
        }
    }
    throw std::invalid_argument(describe(*this) +
                                "a region needs a SUBJECT target that is a reference range, "
                                "a residue range or a fragment of residues");
}

} // namespace vallis::chem::annotation
