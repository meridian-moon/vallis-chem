#include "set_index.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <tuple>

namespace vallis::chem::annotation {

namespace {

constexpr char SEPARATOR = '\x1f';

std::string kind_key(const std::string& kind) { return std::string("k") + SEPARATOR + kind; }

std::string type_key(const std::string& kind, const std::string& type) {
    return std::string("t") + SEPARATOR + kind + SEPARATOR + type;
}

std::string tag_key(const std::string& tag) { return std::string("g") + SEPARATOR + tag; }

std::string source_key(const std::string& source) { return std::string("s") + SEPARATOR + source; }

std::string interaction_posting_key(const std::string& interaction_key) {
    return std::string("i") + SEPARATOR + interaction_key;
}

/// Chain ranges are kept per component and chain, so a range never leaks across either.
std::string chain_key(const std::string& component, const std::string& chain) {
    return component + SEPARATOR + chain;
}

std::string atom_text(const AtomKey& key) {
    const ResidueKey& r = key.residue;
    std::string text = r.component;
    text += SEPARATOR;
    text += r.chain;
    text += SEPARATOR;
    text += std::to_string(r.number);
    text += SEPARATOR;
    text += normalize_insertion_code(r.insertion_code);
    text += SEPARATOR;
    text += key.atom_name;
    text += SEPARATOR;
    text += normalize_alt_loc(key.alt_loc);
    return text;
}

std::string joined_sorted(const std::vector<AtomKey>& atoms) {
    std::vector<std::string> texts;
    texts.reserve(atoms.size());
    for (const AtomKey& atom : atoms) {
        texts.push_back(atom_text(atom));
    }
    std::sort(texts.begin(), texts.end());
    std::string joined;
    for (const std::string& text : texts) {
        if (!joined.empty()) {
            joined += '\x1e';
        }
        joined += text;
    }
    return joined;
}

/// Sort and drop repeats, so an annotation holds each index entry once.
template <class T, class Less>
void unique_sorted(std::vector<T>& values, Less less) {
    std::sort(values.begin(), values.end(), less);
    values.erase(
        std::unique(values.begin(), values.end(),
                    [&less](const T& a, const T& b) { return !less(a, b) && !less(b, a); }),
        values.end());
}

template <class Map, class Key>
void reserve_in(Map& map, const Key& key) {
    reserve_extra(map[key], 1);
}

/// Reserve room for every range of one annotation. The ranges are sorted by key, so each
/// distinct key is reserved once for all the ranges the annotation adds under it.
template <class Range>
void reserve_ranges(IntervalIndex& index, const std::vector<Range>& ranges) {
    std::vector<IntervalIndex::Range> under_key;
    for (auto first = ranges.begin(); first != ranges.end();) {
        const auto last = std::find_if(first, ranges.end(),
                                       [&first](const Range& r) { return r.key != first->key; });
        under_key.clear();
        for (auto it = first; it != last; ++it) {
            under_key.push_back({it->begin, it->end});
        }
        index.Reserve(first->key, under_key);
        first = last;
    }
}

void link_serial(std::vector<std::size_t>& list, std::size_t serial) {
    // Debug-only check of the Reserve contract that lets SetIndex::Link be noexcept.
    assert(list.capacity() > list.size() && "Reserve missed a posting list");
    list.insert(std::lower_bound(list.begin(), list.end(), serial), serial);
}

void unlink_serial(std::vector<std::size_t>& list, std::size_t serial) {
    const auto found = std::lower_bound(list.begin(), list.end(), serial);
    if (found != list.end() && *found == serial) {
        list.erase(found);
    }
}

template <class Map, class Key>
void prune_in(Map& map, const Key& key) {
    const auto found = map.find(key);
    if (found != map.end() && found->second.empty()) {
        map.erase(found);
    }
}

template <class Map, class Key>
const std::vector<std::size_t>* lookup(const Map& map, const Key& key) {
    const auto found = map.find(key);
    return found == map.end() ? nullptr : &found->second;
}

} // namespace

std::int64_t SetIndex::ResidueOrdinal(int number, char insertion_code) {
    // residue_order ranks a code in [0, 154]; the band is wide enough to hold that rank
    // without spilling into a neighbouring residue number.
    constexpr std::int64_t BAND = 1024;
    constexpr std::int64_t OFFSET = 512;
    const auto order = residue_order(number, insertion_code);
    return static_cast<std::int64_t>(order.first) * BAND + OFFSET + order.second;
}

std::string SetIndex::InteractionKey(const Target& target) {
    if (target.form != TargetForm::INTERACTION) {
        return {};
    }
    return target.interaction_type + "|" + joined_sorted(target.begin_atoms) + "|" +
           joined_sorted(target.end_atoms);
}

SetIndex::Entries SetIndex::Describe(const Annotation& annotation) {
    Entries entries;
    entries.keys.push_back(kind_key(annotation.GetKind()));
    entries.keys.push_back(type_key(annotation.GetKind(), annotation.GetType()));
    for (const std::string& tag : annotation.GetTags()) {
        entries.keys.push_back(tag_key(tag));
    }
    if (!annotation.GetProvenance().source.empty()) {
        entries.keys.push_back(source_key(annotation.GetProvenance().source));
    }
    for (const Target& target : annotation.GetTargets()) {
        switch (target.form) {
            case TargetForm::ATOM:
                entries.atoms.push_back(target.atom);
                entries.residues.push_back(target.atom.residue);
                break;
            case TargetForm::RESIDUE:
                entries.residues.push_back(target.residue);
                break;
            case TargetForm::FRAGMENT:
                for (const AtomKey& atom : target.atoms) {
                    entries.atoms.push_back(atom);
                    entries.residues.push_back(atom.residue);
                }
                for (const ResidueKey& residue : target.residues) {
                    entries.residues.push_back(residue);
                }
                break;
            case TargetForm::RESIDUE_RANGE:
                entries.residue_ranges.push_back(
                    {chain_key(target.component, target.chain),
                     ResidueOrdinal(target.begin_number, target.begin_insertion_code),
                     ResidueOrdinal(target.end_number, target.end_insertion_code)});
                break;
            case TargetForm::REFERENCE_RANGE:
                // An empty range (begin == end + 1) sits between two positions and is
                // indexed as the closed range over both of them.
                entries.reference_ranges.push_back({target.reference_id,
                                                    std::min(target.begin, target.end),
                                                    std::max(target.begin, target.end)});
                break;
            case TargetForm::INTERACTION:
                entries.keys.push_back(interaction_posting_key(InteractionKey(target)));
                break;
            case TargetForm::COMPONENT:
            case TargetForm::POINT:
                break;
        }
    }
    unique_sorted(entries.keys, std::less<>());
    unique_sorted(entries.residues, std::less<>());
    unique_sorted(entries.atoms, std::less<>());
    const auto range_less = [](const Range& a, const Range& b) {
        return std::tie(a.key, a.begin, a.end) < std::tie(b.key, b.begin, b.end);
    };
    unique_sorted(entries.residue_ranges, range_less);
    unique_sorted(entries.reference_ranges, range_less);
    return entries;
}

void SetIndex::Reserve(const Entries& entries) {
    try {
        for (const std::string& key : entries.keys) {
            reserve_in(by_key_, key);
        }
        for (const ResidueKey& residue : entries.residues) {
            reserve_in(by_residue_, residue);
        }
        for (const AtomKey& atom : entries.atoms) {
            reserve_in(by_atom_, atom);
        }
        reserve_ranges(residue_ranges_, entries.residue_ranges);
        reserve_ranges(reference_ranges_, entries.reference_ranges);
    } catch (...) {
        Prune(entries);
        throw;
    }
}

// Precondition: Reserve(entries) succeeded and nothing was linked since. It left every
// posting list with room for the one serial linked here (the entries are unique per list)
// and every interval length class with room for all of this annotation's ranges in it
// under that key (at least size + count), so no insert below allocates. clang-tidy cannot
// see that precondition, hence the suppression.
// NOLINTNEXTLINE(bugprone-exception-escape)
void SetIndex::Link(const Entries& entries, std::size_t serial) noexcept {
    for (const std::string& key : entries.keys) {
        link_serial(by_key_[key], serial);
    }
    for (const ResidueKey& residue : entries.residues) {
        link_serial(by_residue_[residue], serial);
    }
    for (const AtomKey& atom : entries.atoms) {
        link_serial(by_atom_[atom], serial);
    }
    for (const Range& range : entries.residue_ranges) {
        residue_ranges_.Insert(range.key, range.begin, range.end, serial);
    }
    for (const Range& range : entries.reference_ranges) {
        reference_ranges_.Insert(range.key, range.begin, range.end, serial);
    }
}

void SetIndex::Unlink(const Entries& entries, std::size_t serial) noexcept {
    for (const std::string& key : entries.keys) {
        if (const auto found = by_key_.find(key); found != by_key_.end()) {
            unlink_serial(found->second, serial);
        }
    }
    for (const ResidueKey& residue : entries.residues) {
        if (const auto found = by_residue_.find(residue); found != by_residue_.end()) {
            unlink_serial(found->second, serial);
        }
    }
    for (const AtomKey& atom : entries.atoms) {
        if (const auto found = by_atom_.find(atom); found != by_atom_.end()) {
            unlink_serial(found->second, serial);
        }
    }
    for (const Range& range : entries.residue_ranges) {
        residue_ranges_.Erase(range.key, range.begin, range.end, serial);
    }
    for (const Range& range : entries.reference_ranges) {
        reference_ranges_.Erase(range.key, range.begin, range.end, serial);
    }
}

void SetIndex::Prune(const Entries& entries) noexcept {
    for (const std::string& key : entries.keys) {
        prune_in(by_key_, key);
    }
    for (const ResidueKey& residue : entries.residues) {
        prune_in(by_residue_, residue);
    }
    for (const AtomKey& atom : entries.atoms) {
        prune_in(by_atom_, atom);
    }
    for (const Range& range : entries.residue_ranges) {
        residue_ranges_.Prune(range.key);
    }
    for (const Range& range : entries.reference_ranges) {
        reference_ranges_.Prune(range.key);
    }
}

void SetIndex::Add(const Annotation& annotation, std::size_t serial) {
    const Entries entries = Describe(annotation);
    Reserve(entries);
    Link(entries, serial);
}

void SetIndex::AddAll(const std::vector<Annotation>& annotations, std::size_t first_serial) {
    std::vector<Entries> described;
    described.reserve(annotations.size());
    for (const Annotation& annotation : annotations) {
        described.push_back(Describe(annotation));
    }
    std::size_t linked = 0;
    try {
        // Reserve per annotation: each Reserve sizes the lists for one more serial on top of
        // those already linked, which a single up-front Reserve for the batch would not.
        for (; linked < described.size(); ++linked) {
            Reserve(described[linked]);
            Link(described[linked], first_serial + linked);
        }
    } catch (...) {
        for (std::size_t i = 0; i < linked; ++i) {
            Unlink(described[i], first_serial + i);
        }
        for (std::size_t i = 0; i < linked; ++i) {
            Prune(described[i]);
        }
        throw;
    }
}

void SetIndex::Remove(const Annotation& annotation, std::size_t serial) {
    const Entries entries = Describe(annotation);
    Unlink(entries, serial);
    Prune(entries);
}

void SetIndex::Replace(const Annotation& old_annotation, const Annotation& new_annotation,
                       std::size_t serial) {
    const Entries old_entries = Describe(old_annotation);
    const Entries new_entries = Describe(new_annotation);
    Reserve(new_entries);
    // Empty lists of the old entries are pruned only after the new ones are
    // linked, so a list both annotations use is never freed and reallocated.
    Unlink(old_entries, serial);
    Link(new_entries, serial);
    Prune(old_entries);
}

const SetIndex::Postings* SetIndex::ByKind(const std::string& kind) const {
    return lookup(by_key_, kind_key(kind));
}

const SetIndex::Postings* SetIndex::ByKindAndType(const std::string& kind,
                                                  const std::string& type) const {
    return lookup(by_key_, type_key(kind, type));
}

const SetIndex::Postings* SetIndex::ByTag(const std::string& tag) const {
    return lookup(by_key_, tag_key(tag));
}

const SetIndex::Postings* SetIndex::BySource(const std::string& source) const {
    return lookup(by_key_, source_key(source));
}

const SetIndex::Postings* SetIndex::ByInteraction(const std::string& interaction_key) const {
    return lookup(by_key_, interaction_posting_key(interaction_key));
}

const SetIndex::Postings* SetIndex::ByResidue(const ResidueKey& key) const {
    return lookup(by_residue_, key);
}

const SetIndex::Postings* SetIndex::ByAtom(const AtomKey& key) const {
    return lookup(by_atom_, key);
}

std::vector<std::size_t> SetIndex::ByResidueRange(const ResidueKey& key) const {
    const std::int64_t ordinal = ResidueOrdinal(key.number, key.insertion_code);
    return residue_ranges_.Overlapping(chain_key(key.component, key.chain), ordinal, ordinal);
}

std::vector<std::size_t> SetIndex::ByReferenceRange(const std::string& reference_id, int begin,
                                                    int end) const {
    return reference_ranges_.Overlapping(reference_id, begin, end);
}

} // namespace vallis::chem::annotation
