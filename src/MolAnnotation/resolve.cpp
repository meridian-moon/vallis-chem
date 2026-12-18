#include "vallis/chem/MolAnnotation/resolve.h"

#include "vallis/chem/MolAnnotation/annotation_set.h"

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Vallis::MolAnnotation {

namespace {

bool is_blank(char code) { return code == ' ' || code == '\0'; }

std::string residue_path(const std::string& component, const std::string& chain, int number,
                         char insertion_code) {
    std::string path = component.empty() ? std::string() : component + "/";
    path += chain + ":" + std::to_string(number);
    if (!is_blank(insertion_code)) {
        path += insertion_code;
    }
    return path;
}

std::string residue_path(const ResidueKey& key) {
    return residue_path(key.component, key.chain, key.number, key.insertion_code);
}

std::string atom_path(const ResidueKey& residue, const std::string& atom_name, char alt_loc) {
    std::string path = residue_path(residue) + "." + atom_name;
    if (!is_blank(alt_loc)) {
        path += std::string("[") + alt_loc + "]";
    }
    return path;
}

std::string range_path(const Target& target) {
    return residue_path(target.component, target.chain, target.begin_number,
                        target.begin_insertion_code) +
           "-" + std::to_string(target.end_number) +
           (is_blank(target.end_insertion_code) ? std::string()
                                                : std::string(1, target.end_insertion_code));
}

void sort_unique(std::vector<AtomPosition>& positions) {
    std::sort(positions.begin(), positions.end());
    positions.erase(std::unique(positions.begin(), positions.end()), positions.end());
}

int conformer_count(const OEChem::OEMolBase& mol) {
    const auto* multi = dynamic_cast<const OEChem::OEMCMolBase*>(&mol);
    return multi == nullptr ? 1 : static_cast<int>(multi->NumConfs());
}

} // namespace

namespace detail {

/// Lookup tables built in one pass over the atoms, and the target rules that read them.
class Resolver {
public:
    Resolver(const AnnotationSet& set, bool design_unit) : set_(set), design_unit_(design_unit) {}

    /// Add the atoms of a molecule, or of one design-unit component, to the tables.
    void AddComponent(const std::string& tag, const OEChem::OEMolBase& mol) {
        tags_.push_back(tag);
        const int count = conformer_count(mol);
        conformer_count_ = tags_.size() == 1 ? count : std::min(conformer_count_, count);
        std::vector<AtomPosition>* component_atoms =
            design_unit_ ? &component_atoms_[tag] : nullptr;
        for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            AtomKey key = atom_key_of(*atom, tag);
            const AtomPosition position{tag, atom->GetIdx(), -1};
            auto [residue, inserted] = residues_.try_emplace(key.residue);
            if (inserted) {
                chains_[{tag, key.residue.chain}].emplace(
                    residue_order(key.residue.number, key.residue.insertion_code),
                    &residue->second);
            }
            std::vector<std::string>& names = residue->second.names;
            if (std::find(names.begin(), names.end(), key.residue.name) == names.end()) {
                names.push_back(key.residue.name);
            }
            residue->second.atoms.emplace_back(key.atom_name, position);
            if (component_atoms != nullptr) {
                component_atoms->push_back(position);
            }
            atoms_by_key_[std::move(key)].push_back(position);
        }
    }

    Resolution Run(const ResolveOptions& options) {
        Resolution resolution;
        std::vector<AtomPosition> positions;
        for (const Annotation& annotation : set_.Annotations()) {
            const std::string& id = annotation.GetId();
            const std::vector<Target>& targets = annotation.GetTargets();
            Resolution::AnnotationAtoms atoms;
            for (std::size_t i = 0; i < targets.size(); ++i) {
                const Target& target = targets[i];
                positions.clear();
                std::string reason;
                if (!ResolveTarget(target, positions, reason)) {
                    if (options.strict) {
                        std::string message = "annotation ";
                        message += id;
                        message += " target ";
                        message += std::to_string(i);
                        message += ": ";
                        message += reason;
                        throw std::invalid_argument(message);
                    }
                    resolution.unresolved_.push_back({id, i, reason});
                }
                if (positions.empty()) {
                    continue;
                }
                for (AtomPosition& position : positions) {
                    position.conformer = target.conformer;
                }
                std::vector<AtomPosition>& by_role = atoms.by_role[target.role];
                by_role.insert(by_role.end(), positions.begin(), positions.end());
                atoms.all.insert(atoms.all.end(), positions.begin(), positions.end());
            }
            if (atoms.all.empty()) {
                continue;
            }
            sort_unique(atoms.all);
            for (auto& [role, role_atoms] : atoms.by_role) {
                sort_unique(role_atoms);
            }
            for (const AtomPosition& position : atoms.all) {
                AtomPosition site = position;
                site.conformer = -1;
                std::vector<std::string>& ids = resolution.annotations_on_[site];
                // Positions are sorted, so one atom's conformers are adjacent and its id
                // would repeat only at the back.
                if (ids.empty() || ids.back() != id) {
                    ids.push_back(id);
                }
            }
            resolution.atoms_.emplace(id, std::move(atoms));
        }
        for (auto& [site, ids] : resolution.annotations_on_) {
            std::sort(ids.begin(), ids.end());
        }
        return resolution;
    }

private:
    /// The atoms of one residue (every alternate location) and its distinct names.
    struct ResidueAtoms {
        std::vector<std::string> names;
        std::vector<std::pair<std::string, AtomPosition>> atoms; ///< (atom name, position)

        bool HasName(const std::string& name) const {
            return name.empty() ||
                   std::any_of(names.begin(), names.end(), [&](const std::string& actual) {
                       return actual.empty() || actual == name;
                   });
        }

        std::string NamesText() const {
            std::string text;
            for (const std::string& name : names) {
                text += (text.empty() ? "" : "/") + name;
            }
            return text;
        }
    };

    /// Call ``visit`` with the tag itself, or with every tag when it is empty.
    template <class Visit>
    void ForEachComponent(const std::string& component, Visit visit) const {
        if (!component.empty()) {
            visit(component);
            return;
        }
        for (const std::string& tag : tags_) {
            visit(tag);
        }
    }

    bool FindAtom(const AtomKey& key, std::vector<AtomPosition>& out, std::string& reason) const {
        bool present = false;
        const ResidueAtoms* mismatch = nullptr;
        bool found = false;
        ForEachComponent(key.residue.component, [&](const std::string& tag) {
            AtomKey lookup = key;
            lookup.residue.component = tag;
            const auto atoms = atoms_by_key_.find(lookup);
            if (atoms == atoms_by_key_.end()) {
                return;
            }
            present = true;
            const ResidueAtoms& residue = residues_.at(lookup.residue);
            if (!residue.HasName(key.residue.name)) {
                mismatch = mismatch == nullptr ? &residue : mismatch;
                return;
            }
            found = true;
            out.insert(out.end(), atoms->second.begin(), atoms->second.end());
        });
        if (!found) {
            reason = present ? "residue name " + key.residue.name + " does not match " +
                                   mismatch->NamesText()
                             : "no atom " + atom_path(key.residue, key.atom_name, key.alt_loc);
        }
        return found;
    }

    bool FindResidue(const ResidueKey& key, std::vector<AtomPosition>& out,
                     std::string& reason) const {
        const ResidueAtoms* mismatch = nullptr;
        bool found = false;
        ForEachComponent(key.component, [&](const std::string& tag) {
            ResidueKey lookup = key;
            lookup.component = tag;
            const auto residue = residues_.find(lookup);
            if (residue == residues_.end()) {
                return;
            }
            if (!residue->second.HasName(key.name)) {
                mismatch = mismatch == nullptr ? &residue->second : mismatch;
                return;
            }
            found = true;
            AppendAtoms(residue->second, "", out);
        });
        if (!found) {
            reason = mismatch != nullptr
                         ? "residue name " + key.name + " does not match " + mismatch->NamesText()
                         : "no residue " + residue_path(key);
        }
        return found;
    }

    /// Append the residue's atoms, or only those named ``atom_name`` when it is not empty;
    /// false when no atom was appended.
    static bool AppendAtoms(const ResidueAtoms& residue, const std::string& atom_name,
                            std::vector<AtomPosition>& out) {
        bool appended = false;
        for (const auto& [name, position] : residue.atoms) {
            if (atom_name.empty() || name == atom_name) {
                out.push_back(position);
                appended = true;
            }
        }
        return appended;
    }

    bool FindResidueRange(const Target& target, std::vector<AtomPosition>& out,
                          std::string& reason) const {
        const auto first = residue_order(target.begin_number, target.begin_insertion_code);
        const auto last = residue_order(target.end_number, target.end_insertion_code);
        const std::size_t before = out.size();
        ForEachComponent(target.component, [&](const std::string& tag) {
            const auto chain = chains_.find({tag, target.chain});
            if (chain == chains_.end()) {
                return;
            }
            const auto end = chain->second.upper_bound(last);
            for (auto residue = chain->second.lower_bound(first); residue != end; ++residue) {
                AppendAtoms(*residue->second, "", out);
            }
        });
        if (out.size() == before) {
            reason = "no residue " + range_path(target);
            return false;
        }
        return true;
    }

    const std::vector<SequenceMap>& MapsFor(const std::string& reference_id) {
        auto [maps, inserted] = maps_.try_emplace(reference_id);
        if (inserted) {
            maps->second = set_.GetSequenceMaps(reference_id);
        }
        return maps->second;
    }

    bool FindReferenceRange(const Target& target, std::vector<AtomPosition>& out,
                            std::string& reason) {
        if (target.begin > target.end) {
            return true; // The empty range between two positions covers no residue.
        }
        bool any_map = false;
        std::string missing_atom;
        const std::size_t before = out.size();
        for (const SequenceMap& map : MapsFor(target.reference_id)) {
            if ((!target.chain.empty() && map.GetChain() != target.chain) ||
                (!target.component.empty() && map.GetComponent() != target.component)) {
                continue;
            }
            any_map = true;
            for (int position = target.begin; position <= target.end; ++position) {
                ResidueKey key;
                if (!map.ReferenceToResidue(position, key)) {
                    continue;
                }
                ForEachComponent(key.component, [&](const std::string& tag) {
                    ResidueKey lookup = key;
                    lookup.component = tag;
                    const auto residue = residues_.find(lookup);
                    if (residue == residues_.end() || !residue->second.HasName(key.name)) {
                        return;
                    }
                    if (!AppendAtoms(residue->second, target.atom_name, out) &&
                        missing_atom.empty()) {
                        missing_atom = atom_path(lookup, target.atom_name, ' ');
                    }
                });
            }
        }
        if (!any_map) {
            reason = "no sequence map for " + target.reference_id;
            return false;
        }
        if (out.size() == before) {
            reason = !missing_atom.empty()
                         ? "no atom " + missing_atom
                         : "no residue " + target.reference_id + ":" +
                               std::to_string(target.begin) + "-" + std::to_string(target.end);
            return false;
        }
        return true;
    }

    /// Resolve every member; keep the found atoms and the first member's failure.
    bool FindAtoms(const std::vector<AtomKey>& keys, std::vector<AtomPosition>& out,
                   std::string& reason) const {
        bool all_found = true;
        for (const AtomKey& key : keys) {
            std::string member_reason;
            if (!FindAtom(key, out, member_reason) && all_found) {
                all_found = false;
                reason = member_reason;
            }
        }
        return all_found;
    }

    bool FindResidues(const std::vector<ResidueKey>& keys, std::vector<AtomPosition>& out,
                      std::string& reason) const {
        bool all_found = true;
        for (const ResidueKey& key : keys) {
            std::string member_reason;
            if (!FindResidue(key, out, member_reason) && all_found) {
                all_found = false;
                reason = member_reason;
            }
        }
        return all_found;
    }

    bool ResolveTarget(const Target& target, std::vector<AtomPosition>& out, std::string& reason) {
        if (target.conformer >= conformer_count_) {
            reason = "conformer " + std::to_string(target.conformer) + " out of range";
            return false;
        }
        switch (target.form) {
            case TargetForm::ATOM:
                return FindAtom(target.atom, out, reason);
            case TargetForm::RESIDUE:
                return FindResidue(target.residue, out, reason);
            case TargetForm::RESIDUE_RANGE:
                return FindResidueRange(target, out, reason);
            case TargetForm::REFERENCE_RANGE:
                return FindReferenceRange(target, out, reason);
            case TargetForm::FRAGMENT: {
                const bool atoms_found = FindAtoms(target.atoms, out, reason);
                std::string residue_reason;
                const bool residues_found = FindResidues(target.residues, out, residue_reason);
                if (atoms_found && !residues_found) {
                    reason = residue_reason;
                }
                return atoms_found && residues_found;
            }
            case TargetForm::INTERACTION: {
                const bool begin_found = FindAtoms(target.begin_atoms, out, reason);
                std::string end_reason;
                const bool end_found = FindAtoms(target.end_atoms, out, end_reason);
                if (begin_found && !end_found) {
                    reason = end_reason;
                }
                return begin_found && end_found;
            }
            case TargetForm::COMPONENT: {
                if (!design_unit_) {
                    return true;
                }
                const auto atoms = component_atoms_.find(target.component);
                if (atoms == component_atoms_.end()) {
                    reason = "no component " + target.component;
                    return false;
                }
                out.insert(out.end(), atoms->second.begin(), atoms->second.end());
                return true;
            }
            case TargetForm::POINT:
                return true;
        }
        return true;
    }

    const AnnotationSet& set_;
    bool design_unit_;
    std::vector<std::string> tags_;
    int conformer_count_ = 1;
    std::unordered_map<AtomKey, std::vector<AtomPosition>> atoms_by_key_;
    /// Keyed without the residue name, so alternate-location variants share an entry.
    std::unordered_map<ResidueKey, ResidueAtoms> residues_;
    /// Residues of each (component, chain) by residue_order, so a range is a bounded walk.
    /// Unordered-map nodes do not move, so the pointers stay valid as residues are added.
    std::map<std::pair<std::string, std::string>,
             std::multimap<std::pair<int, int>, const ResidueAtoms*>>
        chains_;
    std::unordered_map<std::string, std::vector<AtomPosition>> component_atoms_;
    std::unordered_map<std::string, std::vector<SequenceMap>> maps_;
};

} // namespace detail

std::vector<AtomPosition> Resolution::AtomsFor(const std::string& id) const {
    const auto atoms = atoms_.find(id);
    return atoms == atoms_.end() ? std::vector<AtomPosition>{} : atoms->second.all;
}

std::vector<AtomPosition> Resolution::AtomsFor(const std::string& id,
                                               const std::string& role) const {
    const auto atoms = atoms_.find(id);
    if (atoms == atoms_.end()) {
        return {};
    }
    const auto by_role = atoms->second.by_role.find(role);
    return by_role == atoms->second.by_role.end() ? std::vector<AtomPosition>{} : by_role->second;
}

std::vector<std::string> Resolution::AnnotationsOn(const AtomPosition& position) const {
    AtomPosition site = position;
    site.conformer = -1;
    const auto ids = annotations_on_.find(site);
    return ids == annotations_on_.end() ? std::vector<std::string>{} : ids->second;
}

std::vector<std::string> Resolution::AnnotationsOn(unsigned atom_index) const {
    return AnnotationsOn(AtomPosition{"", atom_index, -1});
}

Resolution resolve(const AnnotationSet& set, const OEChem::OEMolBase& mol,
                   const ResolveOptions& options) {
    detail::Resolver resolver(set, false);
    resolver.AddComponent("", mol);
    return resolver.Run(options);
}

Resolution resolve(const AnnotationSet& set, const OEBio::OEDesignUnit& du,
                   const ResolveOptions& options) {
    detail::Resolver resolver(set, true);
    // The component molecules are read while the iterator holds them; the tables keep only
    // copied keys and indices.
    for (OESystem::OEIter<std::pair<std::string, const OEChem::OEMolBase&>> tagged =
             du.GetTaggedComponents(OEBio::OEDesignUnitComponents::All);
         tagged; ++tagged) {
        resolver.AddComponent(tagged->first, tagged->second);
    }
    return resolver.Run(options);
}

} // namespace Vallis::MolAnnotation

std::size_t std::hash<Vallis::MolAnnotation::AtomPosition>::operator()(
    const Vallis::MolAnnotation::AtomPosition& position) const noexcept {
    std::size_t h = std::hash<std::string>{}(position.component);
    h ^= std::hash<unsigned>{}(position.index) + 0x9e3779b97f4a7c15ULL + (h << 6U) + (h >> 2U);
    h ^= std::hash<int>{}(position.conformer) + 0x9e3779b97f4a7c15ULL + (h << 6U) + (h >> 2U);
    return h;
}
