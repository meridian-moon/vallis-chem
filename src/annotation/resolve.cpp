#include "vallis/chem/annotation/resolve.h"

#include "resolve_components.h"
#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/kinds.h"
#include "vallis/chem/detail/sequence/residue_codes.h"

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <cstdint>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

using vallis::chem::detail::sequence::one_letter_code;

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
        const int count = conformer_count(mol);
        auto [conformers, new_tag] = conformer_counts_.try_emplace(tag, count);
        if (new_tag) {
            tags_.push_back(tag);
        } else {
            conformers->second = std::min(conformers->second, count);
        }
        std::vector<AtomPosition>* component_atoms =
            design_unit_ ? &component_atoms_[tag] : nullptr;
        for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            AtomKey key = atom_key_of(*atom, tag);
            const AtomEntry entry{key.atom_name, key.residue.name, {tag, atom->GetIdx(), -1}};
            auto [residue, inserted] = residues_.try_emplace(key.residue);
            if (inserted) {
                chains_[{tag, key.residue.chain}].emplace(
                    residue_order(key.residue.number, key.residue.insertion_code),
                    &residue->second);
            }
            residue->second.push_back(entry);
            if (component_atoms != nullptr) {
                component_atoms->push_back(entry.position);
            }
            atoms_by_key_[std::move(key)].push_back(entry);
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
    /// One atom with its own residue name. A position can hold residues of several names
    /// (microheterogeneity, one per alternate location), so a name check selects atoms, not
    /// positions.
    struct AtomEntry {
        std::string atom_name;
        std::string residue_name;
        AtomPosition position;
    };

    /// What Select found among a list of atoms.
    struct Selection {
        bool name_matched = false; ///< Some atom has the requested residue name.
        bool appended = false;     ///< Some atom also has the requested atom name.
    };

    static bool NameMatches(const std::string& requested, const std::string& actual) {
        return requested.empty() || actual.empty() || requested == actual;
    }

    /// Append the atoms whose residue name matches ``residue_name`` and, when ``atom_name`` is
    /// not empty, whose atom name is ``atom_name``.
    static Selection Select(const std::vector<AtomEntry>& entries, const std::string& residue_name,
                            const std::string& atom_name, std::vector<AtomPosition>& out) {
        Selection selection;
        for (const AtomEntry& entry : entries) {
            if (!NameMatches(residue_name, entry.residue_name)) {
                continue;
            }
            selection.name_matched = true;
            if (atom_name.empty() || entry.atom_name == atom_name) {
                out.push_back(entry.position);
                selection.appended = true;
            }
        }
        return selection;
    }

    /// The distinct residue names of the atoms in first-seen order, joined by "/".
    static std::string NamesText(const std::vector<AtomEntry>& entries) {
        std::vector<std::string> names;
        for (const AtomEntry& entry : entries) {
            if (std::find(names.begin(), names.end(), entry.residue_name) == names.end()) {
                names.push_back(entry.residue_name);
            }
        }
        std::string text;
        for (const std::string& name : names) {
            text += (text.empty() ? "" : "/") + name;
        }
        return text;
    }

    static std::string MismatchReason(const std::string& requested,
                                      const std::vector<AtomEntry>& entries) {
        return "residue name " + requested + " does not match " + NamesText(entries);
    }

    std::string ConformerReason() const {
        return "conformer " + std::to_string(conformer_) + " out of range";
    }

    /// True when the component has the current target's conformer. A tag the structure lacks
    /// sets no limit: its lookups fail with their own reason.
    bool HasConformer(const std::string& tag) const {
        const auto count = conformer_counts_.find(tag);
        return count == conformer_counts_.end() || conformer_ < count->second;
    }

    /// Call ``visit`` with the tag itself, or with every tag when it is empty, skipping the
    /// components that lack the current target's conformer. False when components were
    /// skipped and none was visited, so the conformer is out of range wherever it would look.
    template <class Visit>
    bool ForEachComponent(const std::string& component, Visit visit) const {
        if (!component.empty()) {
            if (!HasConformer(component)) {
                return false;
            }
            visit(component);
            return true;
        }
        bool visited = false;
        bool skipped = false;
        for (const std::string& tag : tags_) {
            if (HasConformer(tag)) {
                visit(tag);
                visited = true;
            } else {
                skipped = true;
            }
        }
        return visited || !skipped;
    }

    bool FindAtom(const AtomKey& key, std::vector<AtomPosition>& out, std::string& reason) const {
        bool present = false;
        bool found = false;
        std::string mismatch;
        const bool searched = ForEachComponent(key.residue.component, [&](const std::string& tag) {
            AtomKey lookup = key;
            lookup.residue.component = tag;
            // A key without an alternate location names the atom in whichever locations the
            // structure kept: OEChem's default reader keeps the first one with its letter.
            if (is_blank(key.alt_loc)) {
                const auto residue = residues_.find(lookup.residue);
                if (residue == residues_.end()) {
                    return;
                }
                bool named = false;
                bool appended = false;
                for (const AtomEntry& entry : residue->second) {
                    if (entry.atom_name != key.atom_name) {
                        continue;
                    }
                    named = true;
                    if (NameMatches(key.residue.name, entry.residue_name)) {
                        out.push_back(entry.position);
                        appended = true;
                    }
                }
                present = present || named;
                found = found || appended;
                if (named && !appended && mismatch.empty()) {
                    mismatch = MismatchReason(key.residue.name, residue->second);
                }
                return;
            }
            const auto atoms = atoms_by_key_.find(lookup);
            if (atoms == atoms_by_key_.end()) {
                return;
            }
            present = true;
            if (Select(atoms->second, key.residue.name, "", out).appended) {
                found = true;
            } else if (mismatch.empty()) {
                mismatch = MismatchReason(key.residue.name, atoms->second);
            }
        });
        if (found) {
            return true;
        }
        if (!searched) {
            reason = ConformerReason();
        } else if (present) {
            reason = mismatch;
        } else {
            reason = "no atom " + atom_path(key.residue, key.atom_name, key.alt_loc);
        }
        return false;
    }

    bool FindResidue(const ResidueKey& key, std::vector<AtomPosition>& out, std::string& reason) {
        bool found = false;
        std::string mismatch;
        const bool searched = ForEachComponent(key.component, [&](const std::string& tag) {
            ResidueKey lookup = key;
            lookup.component = tag;
            const auto residue = residues_.find(lookup);
            if (residue == residues_.end()) {
                return;
            }
            if (Select(residue->second, key.name, "", out).appended) {
                found = true;
            } else if (mismatch.empty()) {
                mismatch = MismatchReason(key.name, residue->second);
            }
        });
        if (found) {
            return true;
        }
        if (!searched) {
            reason = ConformerReason();
        } else if (!mismatch.empty()) {
            reason = mismatch;
        } else if (OnUnobservedResidues(key.component, key.chain, key.number, key.insertion_code,
                                        key.number, key.insertion_code, CodesOf(key.name))) {
            return true;
        } else {
            reason = "no residue " + residue_path(key);
        }
        return false;
    }

    bool FindResidueRange(const Target& target, std::vector<AtomPosition>& out,
                          std::string& reason) {
        const auto first = residue_order(target.begin_number, target.begin_insertion_code);
        const auto last = residue_order(target.end_number, target.end_insertion_code);
        const std::size_t before = out.size();
        const bool searched = ForEachComponent(target.component, [&](const std::string& tag) {
            const auto chain = chains_.find({tag, target.chain});
            if (chain == chains_.end()) {
                return;
            }
            const auto end = chain->second.upper_bound(last);
            for (auto residue = chain->second.lower_bound(first); residue != end; ++residue) {
                Select(*residue->second, "", "", out);
            }
        });
        if (out.size() == before) {
            if (searched &&
                OnUnobservedResidues(target.component, target.chain, target.begin_number,
                                     target.begin_insertion_code, target.end_number,
                                     target.end_insertion_code, {UNKNOWN_CODE})) {
                return true;
            }
            reason = searched ? "no residue " + range_path(target) : ConformerReason();
            return false;
        }
        return true;
    }

    /// The code of a residue without a known one; it agrees with every code.
    static constexpr char UNKNOWN_CODE = 'X';

    static bool CodesAgree(char a, char b) {
        return a == b || a == UNKNOWN_CODE || b == UNKNOWN_CODE;
    }

    /// A run of unobserved construct positions with its estimated author numbers.
    struct UnobservedRun {
        std::string component;
        std::int64_t low = 0;
        std::int64_t high = 0;
        std::string codes; ///< One-letter code of each position; the first is numbered ``low``.
        /// True when observed residues on both sides leave exactly the run's length between their
        /// numbers. Otherwise, as at a chain end, nothing confirms the count, and a number may
        /// mean another position than the one it is counted to.
        bool numbers_fit = false;

        /// True when the residue at ``number`` can have one of the one-letter codes ``named``.
        bool Agrees(std::int64_t number, const std::string& named) const {
            const auto agrees = [&](char position) {
                return std::any_of(named.begin(), named.end(),
                                   [&](char code) { return CodesAgree(position, code); });
            };
            if (numbers_fit) {
                return agrees(codes[static_cast<std::size_t>(number - low)]);
            }
            return std::any_of(codes.begin(), codes.end(), agrees);
        }
    };

    /// The one-letter codes a residue name can have. The header's MODRES records decide the
    /// parents of modified residues in its construct, and annotate_from_header keeps each record
    /// as a ``modified_residue`` site, whether or not the residue is observed. So the parents the
    /// set's sites give the name come first, by name alone as in the construct, and the built-in
    /// table only serves a name without one. A set can hold several parents of one name (two
    /// chains, or two headers), and any of them may be the construct's.
    std::string CodesOf(const std::string& residue_name) {
        if (!parent_codes_built_) {
            BuildParentCodes();
            parent_codes_built_ = true;
        }
        const auto codes = parent_codes_.find(residue_name);
        return codes == parent_codes_.end() ? std::string(1, one_letter_code(residue_name, {}))
                                            : codes->second;
    }

    void BuildParentCodes() {
        for (const Annotation& site : set_.OfKind(KIND_SITE, SITE_MODIFIED_RESIDUE)) {
            if (!site.HasProperty("standard_residue")) {
                continue;
            }
            const Value& parent = site.GetProperty("standard_residue");
            if (parent.Kind() != ValueKind::STRING || parent.AsString().empty()) {
                continue;
            }
            for (const Target& target : site.GetTargets()) {
                const std::string& name = target.residue.name;
                if (target.form != TargetForm::RESIDUE || name.empty()) {
                    continue;
                }
                const char code = one_letter_code(name, {{name, parent.AsString()}});
                std::string& codes = parent_codes_[name];
                if (codes.find(code) == std::string::npos) {
                    codes += code;
                }
            }
        }
    }

    /// True when residues ``begin`` to ``end`` lie within one run of unobserved construct
    /// positions of a map of the chain (and component, when set), so they are residues the
    /// structure lacks rather than residues it does not know, and one of ``codes`` agrees with
    /// the construct at ``begin``. Unobserved positions have no author numbers; they are counted
    /// from the nearest observed neighbour, across a numbering jump too, and stay below the
    /// observed residue that follows the run. build_construct instead leaves an internal run
    /// unnumbered unless the flanking numbers leave exactly its length: refusing to count here
    /// would make residues that a header names in such a run unresolved.
    bool OnUnobservedResidues(const std::string& component, const std::string& chain, int begin,
                              char begin_insertion_code, int end, char end_insertion_code,
                              const std::string& codes) {
        if (!is_blank(begin_insertion_code) || !is_blank(end_insertion_code)) {
            return false;
        }
        if (!unobserved_runs_built_) {
            BuildUnobservedRuns();
            unobserved_runs_built_ = true;
        }
        // The run numbers are estimates, so with author numbering that is not increasing
        // they can cover a residue a map names as observed. Such a residue, when the
        // structure lacks it, is absent, not unobserved.
        const auto observed = observed_residues_.find(chain);
        if (observed != observed_residues_.end()) {
            const auto stop = observed->second.upper_bound(residue_order(end, ' '));
            for (auto residue = observed->second.lower_bound(residue_order(begin, ' '));
                 residue != stop; ++residue) {
                if (component.empty() || residue->second == component) {
                    return false;
                }
            }
        }
        const auto runs = unobserved_runs_.find(chain);
        if (runs == unobserved_runs_.end()) {
            return false;
        }
        return std::any_of(runs->second.begin(), runs->second.end(), [&](const UnobservedRun& run) {
            return (component.empty() || run.component == component) && run.low <= begin &&
                   end <= run.high && run.Agrees(begin, codes);
        });
    }

    void BuildUnobservedRuns() {
        for (const SequenceMap& map : set_.SequenceMaps()) {
            const std::vector<ConstructResidue>& residues = map.GetResidues();
            for (const ConstructResidue& residue : residues) {
                if (residue.observed) {
                    observed_residues_[residue.key.chain].emplace(
                        residue_order(residue.key.number, residue.key.insertion_code),
                        map.GetComponent());
                }
            }
            std::size_t first = 0;
            while (first < residues.size()) {
                if (residues[first].observed) {
                    ++first;
                    continue;
                }
                std::size_t end = first;
                while (end < residues.size() && !residues[end].observed) {
                    ++end;
                }
                const ResidueKey* left = first > 0 ? &residues[first - 1].key : nullptr;
                const ResidueKey* right = end < residues.size() ? &residues[end].key : nullptr;
                const auto length = static_cast<std::int64_t>(end - first);
                std::string codes;
                for (; first < end; ++first) {
                    codes += residues[first].code;
                }
                if (left == nullptr && right == nullptr) {
                    continue; // Nothing observed to count from.
                }
                // 64-bit, so counting from a number near the int limits cannot overflow.
                std::int64_t low = 0;
                std::int64_t high = 0;
                if (left != nullptr) {
                    low = std::int64_t{left->number} + 1;
                    high = std::int64_t{left->number} + length;
                } else {
                    low = std::int64_t{right->number} - length;
                    high = std::int64_t{right->number} - 1;
                }
                const bool numbers_fit = left != nullptr && right != nullptr &&
                                         std::int64_t{right->number} - left->number == length + 1;
                if (right != nullptr) {
                    high = std::min(high, std::int64_t{right->number} - 1);
                }
                if (low <= high) {
                    unobserved_runs_[map.GetChain()].push_back(
                        {map.GetComponent(), low, high, std::move(codes), numbers_fit});
                }
            }
        }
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
        bool searched = false;
        bool conformer_skipped = false;
        bool unobserved = false; // Some position is aligned to an unobserved residue.
        // Some position names an observed residue that no searched component holds. The map
        // says the structure should have it, so it is absent rather than unobserved.
        bool missing = false;
        std::string failure; // The first residue found without the requested atoms.
        const std::size_t before = out.size();
        // 64-bit bounds, so a range ending at INT_MAX neither overflows nor wraps.
        const std::int64_t first = target.begin;
        const std::int64_t last = target.end;
        for (const SequenceMap& map : MapsFor(target.reference_id)) {
            if ((!target.chain.empty() && map.GetChain() != target.chain) ||
                (!target.component.empty() && map.GetComponent() != target.component)) {
                continue;
            }
            any_map = true;
            // Only MATCH runs place reference positions on construct residues, so the walk
            // visits the part of each MATCH run inside the range rather than every position.
            for (const auto& run : map.GetRuns()) {
                if (run.type != RunType::MATCH) {
                    continue;
                }
                const std::int64_t run_first = run.reference_begin;
                const std::int64_t low = std::max(first, run_first);
                const std::int64_t high = std::min(last, run_first + run.length - 1);
                for (std::int64_t position = low; position <= high; ++position) {
                    ResidueKey key;
                    if (!map.ReferenceToResidue(static_cast<int>(position), key)) {
                        // Inside a MATCH run, so the position is aligned to a construct
                        // residue the structure lacks: it covers no atoms, and is not absent.
                        if (ForEachComponent(map.GetComponent(), [](const std::string&) {})) {
                            unobserved = true;
                        } else {
                            conformer_skipped = true;
                        }
                        continue;
                    }
                    bool present = false;
                    const bool visited =
                        ForEachComponent(key.component, [&](const std::string& tag) {
                            ResidueKey lookup = key;
                            lookup.component = tag;
                            const auto residue = residues_.find(lookup);
                            if (residue == residues_.end()) {
                                return;
                            }
                            present = true;
                            const Selection selection =
                                Select(residue->second, key.name, target.atom_name, out);
                            if (selection.appended || !failure.empty()) {
                                return;
                            }
                            failure = selection.name_matched
                                          ? "no atom " + atom_path(lookup, target.atom_name, ' ')
                                          : MismatchReason(key.name, residue->second);
                        });
                    searched = searched || visited;
                    conformer_skipped = conformer_skipped || !visited;
                    missing = missing || (visited && !present);
                }
            }
        }
        if (!any_map) {
            reason = "no sequence map for " + target.reference_id;
            return false;
        }
        if (out.size() == before) {
            if (!failure.empty()) {
                reason = failure;
            } else if (unobserved && !missing) {
                return true;
            } else if (conformer_skipped && !searched) {
                reason = ConformerReason();
            } else {
                reason = "no residue " + target.reference_id + ":" + std::to_string(target.begin) +
                         "-" + std::to_string(target.end);
            }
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
                      std::string& reason) {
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
        conformer_ = target.conformer;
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
                if (!HasConformer(target.component)) {
                    reason = ConformerReason();
                    return false;
                }
                out.insert(out.end(), atoms->second.begin(), atoms->second.end());
                return true;
            }
            case TargetForm::POINT:
                if (!ForEachComponent(target.component, [](const std::string& /*tag*/) {})) {
                    reason = ConformerReason();
                    return false;
                }
                return true;
        }
        return true;
    }

    const AnnotationSet& set_;
    bool design_unit_;
    /// Distinct component tags in the order they were added.
    std::vector<std::string> tags_;
    /// Conformer count of each component, the smallest when molecules share a tag.
    std::unordered_map<std::string, int> conformer_counts_;
    /// Conformer of the target being resolved; -1 names none and fits every component.
    int conformer_ = -1;
    std::unordered_map<AtomKey, std::vector<AtomEntry>> atoms_by_key_;
    /// Keyed without the residue name, so alternate-location variants share an entry.
    std::unordered_map<ResidueKey, std::vector<AtomEntry>> residues_;
    /// Residues of each (component, chain) by residue_order, so a range is a bounded walk.
    /// Unordered-map nodes do not move, so the pointers stay valid as residues are added.
    std::map<std::pair<std::string, std::string>,
             std::multimap<std::pair<int, int>, const std::vector<AtomEntry>*>>
        chains_;
    std::unordered_map<std::string, std::vector<AtomPosition>> component_atoms_;
    std::unordered_map<std::string, std::vector<SequenceMap>> maps_;
    /// Unobserved runs of every map by chain, built on the first residue range that needs them.
    std::unordered_map<std::string, std::vector<UnobservedRun>> unobserved_runs_;
    /// Components of the residues every map names as observed, by chain and residue_order;
    /// built with the unobserved runs.
    std::unordered_map<std::string, std::multimap<std::pair<int, int>, std::string>>
        observed_residues_;
    bool unobserved_runs_built_ = false;
    /// Distinct codes of the parents that the set's sites give each modified residue name, built
    /// on the first residue key that needs them.
    std::unordered_map<std::string, std::string> parent_codes_;
    bool parent_codes_built_ = false;
};

Resolution resolve_components(
    const AnnotationSet& set,
    const std::function<void(const ComponentVisitor&)>& for_each_component,
    const ResolveOptions& options) {
    Resolver resolver(set, true);
    for_each_component([&](const std::string& tag, const OEChem::OEMolBase& mol) {
        resolver.AddComponent(tag, mol);
    });
    return resolver.Run(options);
}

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
    // The component molecules are read while the iterator holds them; the tables keep only
    // copied keys and indices.
    const auto for_each_component = [&](const detail::ComponentVisitor& visit) {
        for (OESystem::OEIter<std::pair<std::string, const OEChem::OEMolBase&>> tagged =
                 du.GetTaggedComponents(OEBio::OEDesignUnitComponents::All);
             tagged; ++tagged) {
            visit(tagged->first, tagged->second);
        }
    };
    return detail::resolve_components(set, for_each_component, options);
}

} // namespace vallis::chem::annotation

std::size_t std::hash<vallis::chem::annotation::AtomPosition>::operator()(
    const vallis::chem::annotation::AtomPosition& position) const noexcept {
    std::size_t h = std::hash<std::string>{}(position.component);
    h ^= std::hash<unsigned>{}(position.index) + 0x9e3779b97f4a7c15ULL + (h << 6U) + (h >> 2U);
    h ^= std::hash<int>{}(position.conformer) + 0x9e3779b97f4a7c15ULL + (h << 6U) + (h >> 2U);
    return h;
}
