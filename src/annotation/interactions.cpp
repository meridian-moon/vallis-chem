#include "vallis/chem/annotation/interactions.h"

#include "set_index.h"

#include <oebio.h>
#include <oechem.h>

#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

namespace {

std::vector<AtomKey> fragment_keys(const OEBio::OEInteractionHintFragment* fragment) {
    std::vector<AtomKey> keys;
    if (fragment == nullptr) {
        return keys;
    }
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = fragment->GetAtoms(); atom; ++atom) {
        keys.push_back(atom_key_of(*atom));
    }
    return keys;
}

/// Position and address of the first hint whose key is that of one of the annotation's
/// SUBJECT interaction targets; other roles (CONTEXT and so on) never select a hint.
std::pair<int, const OEBio::OEInteractionHint*> locate(
    const OEBio::OEInteractionHintContainer& container, const Annotation& annotation) {
    std::vector<std::string> wanted;
    for (const Target& target : annotation.GetTargets()) {
        if (target.form == TargetForm::INTERACTION && target.role == ROLE_SUBJECT) {
            wanted.push_back(SetIndex::InteractionKey(target));
        }
    }
    if (wanted.empty()) {
        return {-1, nullptr};
    }
    int position = 0;
    for (OESystem::OEIter<const OEBio::OEInteractionHint> hint = container.GetInteractions(); hint;
         ++hint, ++position) {
        const std::string key = SetIndex::InteractionKey(interaction_target(*hint));
        for (const std::string& candidate : wanted) {
            if (candidate == key) {
                return {position, &*hint};
            }
        }
    }
    return {-1, nullptr};
}

} // namespace

Target interaction_target(const OEBio::OEInteractionHint& hint, const std::string& role) {
    return Target::Interaction(hint.GetInteractionType().GetName(),
                               fragment_keys(hint.GetBgnFragment()),
                               fragment_keys(hint.GetEndFragment()), role);
}

std::vector<Annotation> annotations_for_hint(const AnnotationSet& set,
                                             const OEBio::OEInteractionHint& hint) {
    return set.ForInteraction(hint);
}

const OEBio::OEInteractionHint* find_hint(const OEBio::OEInteractionHintContainer& container,
                                          const Annotation& annotation) {
    return locate(container, annotation).second;
}

int find_hint_index(const OEBio::OEInteractionHintContainer& container,
                    const Annotation& annotation) {
    return locate(container, annotation).first;
}

} // namespace vallis::chem::annotation
