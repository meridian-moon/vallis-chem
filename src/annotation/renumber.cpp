#include "vallis/chem/annotation/renumber.h"

#include "kinds/kind_support.h"

#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

namespace {

using hierarchy::RenumberedResidue;
using hierarchy::ResidueRenumbering;

std::string position_text(int number, char insertion_code) {
    const char code = normalize_insertion_code(insertion_code);
    return std::to_string(number) + (code == ' ' ? std::string() : std::string(1, code));
}

std::string key_text(const ResidueKey& key) {
    return key.chain + ":" + position_text(key.number, key.insertion_code);
}

std::string range_text(const Target& range) {
    return range.chain + ":" + position_text(range.begin_number, range.begin_insertion_code) + "-" +
           position_text(range.end_number, range.end_insertion_code);
}

/// The rule by which queries and resolve decide that a residue of the chain is in the range.
bool covers(const Target& range, const ResidueKey& key) {
    const auto order = residue_order(key.number, key.insertion_code);
    return residue_order(range.begin_number, range.begin_insertion_code) <= order &&
           order <= residue_order(range.end_number, range.end_insertion_code);
}

/// Moves the keys of one component. Every ``owner`` is the start of an error message.
class KeyMover {
public:
    KeyMover(const ResidueRenumbering& renumbering, const std::string& component)
        : renumbering_(renumbering), component_(component) {
        for (const RenumberedResidue& residue : renumbering.Residues()) {
            by_chain_[residue.from.chain].push_back(&residue);
            const auto [origin, added] = origins_.try_emplace(residue.to, Origin{&residue.from});
            if (!added && !(*origin->second.first == residue.from)) {
                origin->second.several = true;
            }
        }
    }

    bool Moves(const std::string& component) const { return component == component_; }

    void Move(ResidueKey& key, const std::string& owner) const {
        if (!Moves(key.component)) {
            return;
        }
        const std::optional<ResidueKey> placed = renumbering_.Place(key);
        if (!placed) {
            throw std::invalid_argument(owner + "residue " + key_text(key) +
                                        " has no place in the renumbering");
        }
        if (OthersEndAt(*placed, key)) {
            throw std::invalid_argument(owner + "residue " + key_text(key) + " would become " +
                                        key_text(*placed) +
                                        ", where the renumbering also puts another residue");
        }
        key = *placed;
    }

    void Move(Target& target, const std::string& owner) const {
        switch (target.form) {
            case TargetForm::ATOM:
                Move(target.atom.residue, owner);
                break;
            case TargetForm::RESIDUE:
                Move(target.residue, owner);
                break;
            case TargetForm::RESIDUE_RANGE:
                MoveRange(target, owner);
                break;
            case TargetForm::FRAGMENT:
                Move(target.atoms, owner);
                for (ResidueKey& residue : target.residues) {
                    Move(residue, owner);
                }
                break;
            case TargetForm::INTERACTION:
                Move(target.begin_atoms, owner);
                Move(target.end_atoms, owner);
                break;
            case TargetForm::REFERENCE_RANGE:
            case TargetForm::COMPONENT:
            case TargetForm::POINT:
                break;
        }
    }

private:
    /// The old positions of the residues that end at one new position.
    struct Origin {
        const ResidueKey* first;
        bool several = false; ///< True when they come from more than one position.
    };

    void Move(std::vector<AtomKey>& atoms, const std::string& owner) const {
        for (AtomKey& atom : atoms) {
            Move(atom.residue, owner);
        }
    }

    /// True when a residue that was not at the old position ends at the new one.
    bool OthersEndAt(ResidueKey new_key, ResidueKey old_key) const {
        // The keys of a renumbering have no component.
        new_key.component.clear();
        old_key.component.clear();
        const auto origin = origins_.find(new_key);
        return origin != origins_.end() &&
               (origin->second.several || !(*origin->second.first == old_key));
    }

    void MoveRange(Target& range, const std::string& owner) const {
        if (!Moves(range.component)) {
            return;
        }
        ResidueKey begin{range.chain, range.begin_number, range.begin_insertion_code, "",
                         range.component};
        ResidueKey end{range.chain, range.end_number, range.end_insertion_code, "",
                       range.component};
        const std::string range_owner = owner + "range " + range_text(range) + ": ";
        Move(begin, range_owner);
        Move(end, range_owner);

        Target moved = range;
        moved.begin_number = begin.number;
        moved.begin_insertion_code = begin.insertion_code;
        moved.end_number = end.number;
        moved.end_insertion_code = end.insertion_code;
        if (residue_order(end.number, end.insertion_code) <
            residue_order(begin.number, begin.insertion_code)) {
            throw std::invalid_argument(range_owner + "it would end before it begins, as " +
                                        range_text(moved));
        }
        if (const auto chain = by_chain_.find(range.chain); chain != by_chain_.end()) {
            for (const RenumberedResidue* residue : chain->second) {
                const bool covered = covers(range, residue->from);
                if (covered != covers(moved, residue->to)) {
                    throw std::invalid_argument(range_owner + "it would become " +
                                                range_text(moved) + ", which " +
                                                (covered ? "loses" : "gains") +
                                                " the residue that was " + key_text(residue->from));
                }
            }
        }
        range = std::move(moved);
    }

    const ResidueRenumbering& renumbering_;
    const std::string& component_;
    std::unordered_map<ResidueKey, Origin> origins_;
    std::unordered_map<std::string, std::vector<const RenumberedResidue*>> by_chain_;
};

Annotation renumbered(const Annotation& annotation, const KeyMover& mover) {
    const std::string owner = detail::describe(annotation);
    Annotation copy = annotation;
    copy.ClearTargets();
    for (Target target : annotation.GetTargets()) {
        mover.Move(target, owner);
        copy.AddTarget(std::move(target));
    }
    return copy;
}

SequenceMap renumbered(const SequenceMap& map, const KeyMover& mover) {
    if (!mover.Moves(map.GetComponent())) {
        return map;
    }
    const std::string owner = "sequence map of reference '" + map.GetReferenceId() +
                              "' and chain '" + map.GetChain() + "': ";
    std::vector<ConstructResidue> residues = map.GetResidues();
    std::unordered_set<ResidueKey> new_keys;
    for (ConstructResidue& residue : residues) {
        if (!residue.observed) {
            continue;
        }
        const ResidueKey old_key = residue.key;
        mover.Move(residue.key, owner);
        // Two residues the molecule lacks can meet at one position.
        if (!new_keys.insert(residue.key).second) {
            std::string message = owner;
            message += "residue ";
            message += key_text(old_key);
            message += " would repeat the key ";
            message += key_text(residue.key);
            message += " of an earlier position";
            throw std::invalid_argument(message);
        }
    }
    return {map.GetReferenceId(), map.GetChain(), map.GetComponent(), map.GetRuns(),
            std::move(residues)};
}

} // namespace

AnnotationSet renumber_residues(const AnnotationSet& set, const ResidueRenumbering& renumbering,
                                const std::string& component) {
    if (!renumbering.ChangesAnything()) {
        return set;
    }
    const KeyMover mover(renumbering, component);
    std::vector<Annotation> annotations;
    annotations.reserve(set.Size());
    for (const Annotation& annotation : detail::AnnotationSetAccess::Annotations(set)) {
        annotations.push_back(renumbered(annotation, mover));
    }
    std::vector<SequenceMap> maps = set.SequenceMaps();
    for (SequenceMap& map : maps) {
        map = renumbered(map, mover);
    }
    return detail::AnnotationSetAccess::CopyWith(set, std::move(annotations), std::move(maps));
}

} // namespace vallis::chem::annotation
