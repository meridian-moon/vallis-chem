#include "vallis/chem/annotation/kinds.h"

#include "kind_support.h"

#include <stdexcept>

namespace vallis::chem::annotation {

static_assert(sizeof(SiteAnnotation) == sizeof(Annotation));

namespace {
using detail::describe;

std::string get_text(const Annotation& a, const std::string& name) {
    return a.HasProperty(name) ? a.GetProperty(name).AsString() : std::string();
}

bool is_site_subject(const Target& target) {
    return target.form == TargetForm::RESIDUE || target.form == TargetForm::ATOM ||
           target.form == TargetForm::REFERENCE_RANGE;
}
} // namespace

std::string SiteAnnotation::GetMechanism() const { return get_text(*this, "mechanism"); }

void SiteAnnotation::SetMechanism(std::string mechanism) {
    SetProperty("mechanism", Value::FromString(std::move(mechanism)));
}

std::string SiteAnnotation::GetLigandName() const { return get_text(*this, "ligand_name"); }

void SiteAnnotation::SetLigandName(std::string ligand_name) {
    SetProperty("ligand_name", Value::FromString(std::move(ligand_name)));
}

std::string SiteAnnotation::GetLigandId() const { return get_text(*this, "ligand_id"); }

void SiteAnnotation::SetLigandId(std::string ligand_id) {
    SetProperty("ligand_id", Value::FromString(std::move(ligand_id)));
}

std::vector<Target> SiteAnnotation::ReactiveAtoms() const {
    return TargetsWithRole(ROLE_REACTIVE_ATOM);
}

std::vector<Target> SiteAnnotation::Partners() const { return TargetsWithRole(ROLE_PARTNER); }

SiteAnnotation SiteAnnotation::Catalytic(const ResidueKey& residue, const AtomKey& reactive_atom) {
    SiteAnnotation site;
    site.SetSiteType(SITE_CATALYTIC);
    site.AddTarget(Target::Residue(residue));
    site.AddTarget(Target::Atom(reactive_atom, ROLE_REACTIVE_ATOM));
    site.Validate();
    return site;
}

SiteAnnotation SiteAnnotation::Covalent(const ResidueKey& residue, const AtomKey& reactive_atom,
                                        const AtomKey& partner_atom) {
    SiteAnnotation site;
    site.SetSiteType(SITE_COVALENT);
    site.AddTarget(Target::Residue(residue));
    site.AddTarget(Target::Atom(reactive_atom, ROLE_REACTIVE_ATOM));
    site.AddTarget(Target::Atom(partner_atom, ROLE_PARTNER));
    site.Validate();
    return site;
}

SiteAnnotation SiteAnnotation::Binding(std::vector<ResidueKey> residues, std::string ligand_name) {
    SiteAnnotation site;
    site.SetSiteType(SITE_BINDING);
    site.SetLigandName(std::move(ligand_name));
    for (ResidueKey& residue : residues) {
        site.AddTarget(Target::Residue(std::move(residue)));
    }
    site.Validate();
    return site;
}

SiteAnnotation SiteAnnotation::FromAnnotation(const Annotation& annotation) {
    detail::require_kind(annotation, KIND_SITE);
    SiteAnnotation site;
    static_cast<Annotation&>(site) = annotation;
    site.Validate();
    return site;
}

void SiteAnnotation::Validate() const {
    Annotation::Validate();
    for (const Target& target : TargetsWithRole(ROLE_SUBJECT)) {
        if (is_site_subject(target)) {
            return;
        }
    }
    throw std::invalid_argument(describe(*this) +
                                "a site needs a SUBJECT target that is a residue, an atom or a "
                                "reference range");
}

} // namespace vallis::chem::annotation
