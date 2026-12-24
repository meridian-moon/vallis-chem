#include "vallis/chem/annotation/kinds.h"

#include "kind_support.h"

#include <stdexcept>

namespace vallis::chem::annotation {

static_assert(sizeof(InteractionAnnotation) == sizeof(Annotation));

using detail::describe;

std::string InteractionAnnotation::GetNote() const {
    return HasProperty("note") ? GetProperty("note").AsString() : std::string();
}

void InteractionAnnotation::SetNote(std::string note) {
    SetProperty("note", Value::FromString(std::move(note)));
}

InteractionAnnotation InteractionAnnotation::For(const Target& interaction_target) {
    InteractionAnnotation interaction;
    interaction.SetType(interaction_target.interaction_type);
    interaction.AddTarget(interaction_target);
    interaction.Validate();
    return interaction;
}

InteractionAnnotation InteractionAnnotation::FromAnnotation(const Annotation& annotation) {
    detail::require_kind(annotation, KIND_INTERACTION);
    InteractionAnnotation interaction;
    static_cast<Annotation&>(interaction) = annotation;
    interaction.Validate();
    return interaction;
}

void InteractionAnnotation::Validate() const {
    Annotation::Validate();
    const std::vector<Target> subjects = TargetsWithRole(ROLE_SUBJECT);
    if (subjects.size() != 1 || subjects.front().form != TargetForm::INTERACTION) {
        throw std::invalid_argument(describe(*this) +
                                    "an interaction needs exactly one SUBJECT target of form "
                                    "INTERACTION, found " +
                                    std::to_string(subjects.size()) + " SUBJECT targets");
    }
}

} // namespace vallis::chem::annotation
