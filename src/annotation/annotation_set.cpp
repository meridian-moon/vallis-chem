#include "vallis/chem/annotation/annotation_set.h"

#include "set_index.h"
#include "vallis/chem/annotation/interactions.h"
#include "vallis/chem/annotation/registry.h"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace vallis::chem::annotation {

namespace {

/// True for the reserved generated-id form ^a[1-9][0-9]*$, whatever the number's size.
bool is_generated_form(const std::string& id) {
    if (id.size() < 2 || id[0] != 'a' || id[1] < '1' || id[1] > '9') {
        return false;
    }
    return std::all_of(id.begin() + 2, id.end(), [](char c) { return c >= '0' && c <= '9'; });
}

/// The number of a generated-form id, or nullopt when it does not fit in size_t.
std::optional<std::size_t> generated_number(const std::string& id) {
    std::size_t value = 0;
    for (std::size_t i = 1; i < id.size(); ++i) {
        const auto digit = static_cast<std::size_t>(id[i] - '0');
        if (value > (SIZE_MAX - digit) / 10) {
            return std::nullopt;
        }
        value = value * 10 + digit;
    }
    return value;
}

/// Callers may not choose an id of the generated form; only restoring code may.
void reject_reserved_id(const std::string& id) {
    if (is_generated_form(id)) {
        throw std::invalid_argument("id '" + id + "' is reserved for generated ids");
    }
}

/// Separates the parts of a lookup key; the SequenceMap constructor rejects a chain or
/// component that contains it, so distinct maps never share a key.
constexpr char KEY_SEPARATOR = '\x1f';

std::string chain_map_key(const std::string& component, const std::string& chain) {
    return component + KEY_SEPARATOR + chain;
}

} // namespace

void ReferenceSequence::Check() const {
    if (id.empty()) {
        throw std::invalid_argument("reference sequence needs an id");
    }
    if (sequence.empty()) {
        throw std::invalid_argument("reference '" + id + "' sequence must not be empty");
    }
    const bool upper_only =
        std::all_of(sequence.begin(), sequence.end(), [](char c) { return c >= 'A' && c <= 'Z'; });
    if (!upper_only) {
        throw std::invalid_argument("reference '" + id +
                                    "' sequence must contain only upper-case letters");
    }
}

AnnotationSet::AnnotationSet() = default;
AnnotationSet::~AnnotationSet() = default;
AnnotationSet::AnnotationSet(AnnotationSet&& other) noexcept = default;
AnnotationSet& AnnotationSet::operator=(AnnotationSet&& other) noexcept = default;

AnnotationSet::AnnotationSet(const AnnotationSet& other)
    : annotations_(other.annotations_),
      serials_(other.serials_),
      positions_(other.positions_),
      next_id_(other.next_id_),
      next_serial_(other.next_serial_),
      index_(other.index_ ? std::make_unique<SetIndex>(*other.index_) : nullptr),
      references_(other.references_),
      reference_positions_(other.reference_positions_),
      sequence_maps_(other.sequence_maps_),
      sequence_maps_by_chain_(other.sequence_maps_by_chain_) {}

AnnotationSet& AnnotationSet::operator=(const AnnotationSet& other) {
    if (this != &other) {
        // Copy first, then move in: a failed copy leaves this set untouched.
        AnnotationSet copy(other);
        *this = std::move(copy);
    }
    return *this;
}

void AnnotationSet::AssignId(Annotation& annotation, bool restoring, std::size_t& next_id) const {
    if (annotation.GetId().empty()) {
        // A restored or removed id may leave gaps, so skip any that is taken.
        // a<SIZE_MAX> is never generated: the counter would wrap to a0 after it.
        std::string generated;
        while (true) {
            if (next_id == SIZE_MAX) {
                throw std::overflow_error("generated ids are exhausted");
            }
            generated = "a" + std::to_string(next_id++);
            if (positions_.count(generated) == 0) {
                break;
            }
        }
        annotation.SetId(std::move(generated));
        return;
    }
    const std::string& given = annotation.GetId();
    if (positions_.count(given) != 0) {
        throw std::invalid_argument("id '" + given + "' is already used");
    }
    if (restoring && is_generated_form(given)) {
        // Restoring a<SIZE_MAX> would wrap the counter, so it must stay below it.
        const auto number = generated_number(given);
        if (!number || *number == SIZE_MAX) {
            throw std::invalid_argument("id '" + given + "' is too large for a generated id");
        }
        next_id = std::max(next_id, *number + 1);
    }
}

std::string AnnotationSet::Insert(Annotation annotation, bool restoring) {
    KindRegistry::Instance().Validate(annotation);
    // Every step that can reject the annotation or allocate runs before the
    // first change to the lists that queries read. The order is: reserve the
    // vectors, insert the id (the only step that needs undoing), index the
    // annotation (strong guarantee of its own), then push into the reserved
    // vectors and assign the counters last. A throw anywhere, including
    // std::bad_alloc, leaves the set unchanged.
    std::size_t next_id = next_id_;
    AssignId(annotation, restoring, next_id);
    std::string id = annotation.GetId();
    const std::size_t serial = next_serial_;
    if (!index_) {
        index_ = std::make_unique<SetIndex>();
    }
    reserve_extra(annotations_, 1);
    reserve_extra(serials_, 1);
    const auto inserted = positions_.emplace(id, annotations_.size());
    try {
        index_->Add(annotation, serial);
    } catch (...) {
        positions_.erase(inserted.first);
        throw;
    }
    annotations_.push_back(std::move(annotation));
    serials_.push_back(serial);
    next_serial_ = serial + 1;
    next_id_ = next_id;
    return id;
}

std::vector<std::string> AnnotationSet::AddAll(std::vector<Annotation> annotations) {
    // Check and name every annotation first, in order, so the first failure is the one a loop
    // of Add calls would report and nothing has changed when it is thrown. Given ids cannot
    // have the generated form, so generated ids never collide with ids given in the batch.
    std::size_t next_id = next_id_;
    std::unordered_set<std::string> given_ids;
    std::vector<std::string> ids;
    ids.reserve(annotations.size());
    for (Annotation& annotation : annotations) {
        const bool generate = annotation.GetId().empty();
        reject_reserved_id(annotation.GetId());
        KindRegistry::Instance().Validate(annotation);
        AssignId(annotation, false, next_id);
        if (!generate && !given_ids.insert(annotation.GetId()).second) {
            throw std::invalid_argument("id '" + annotation.GetId() + "' is already used");
        }
        ids.push_back(annotation.GetId());
    }
    // The commit follows Insert: reserve, insert the ids (undone by erasing them), index (all
    // or none of its own), then push into the reserved vectors, which cannot throw.
    if (!index_) {
        index_ = std::make_unique<SetIndex>();
    }
    reserve_extra(annotations_, annotations.size());
    reserve_extra(serials_, annotations.size());
    std::size_t inserted = 0;
    try {
        for (; inserted < ids.size(); ++inserted) {
            positions_.emplace(ids[inserted], annotations_.size() + inserted);
        }
        index_->AddAll(annotations, next_serial_);
    } catch (...) {
        for (std::size_t i = 0; i < inserted; ++i) {
            positions_.erase(ids[i]);
        }
        throw;
    }
    for (Annotation& annotation : annotations) {
        annotations_.push_back(std::move(annotation));
        serials_.push_back(next_serial_++);
    }
    next_id_ = next_id;
    return ids;
}

std::vector<std::string> AnnotationSet::AddAll(std::vector<ReferenceSequence> references,
                                               std::vector<SequenceMap> maps,
                                               std::vector<Annotation> annotations) {
    // AddReference and AddSequenceMap only append, so cutting back to the old sizes undoes
    // them; AddAll undoes itself.
    const std::size_t reference_count = references_.size();
    const std::size_t map_count = sequence_maps_.size();
    try {
        for (ReferenceSequence& reference : references) {
            AddReference(std::move(reference));
        }
        for (SequenceMap& map : maps) {
            AddSequenceMap(std::move(map));
        }
        return AddAll(std::move(annotations));
    } catch (...) {
        TruncateReferencesAndMaps(reference_count, map_count);
        throw;
    }
}

void AnnotationSet::TruncateReferencesAndMaps(std::size_t reference_count,
                                              std::size_t map_count) noexcept {
    // AddSequenceMap appends a map's position to the end of its chain's list, so the positions
    // to drop are at the ends of those lists.
    for (auto it = sequence_maps_by_chain_.begin(); it != sequence_maps_by_chain_.end();) {
        std::vector<std::size_t>& positions = it->second;
        while (!positions.empty() && positions.back() >= map_count) {
            positions.pop_back();
        }
        it = positions.empty() ? sequence_maps_by_chain_.erase(it) : std::next(it);
    }
    sequence_maps_.erase(sequence_maps_.begin() + static_cast<std::ptrdiff_t>(map_count),
                         sequence_maps_.end());
    for (std::size_t i = reference_count; i < references_.size(); ++i) {
        reference_positions_.erase(references_[i].id);
    }
    references_.erase(references_.begin() + static_cast<std::ptrdiff_t>(reference_count),
                      references_.end());
}

AnnotationSet AnnotationSet::CopyWith(std::vector<Annotation> annotations,
                                      std::vector<SequenceMap> maps) const {
    assert(annotations.size() == annotations_.size() && maps.size() == sequence_maps_.size());
    for (const Annotation& annotation : annotations) {
        KindRegistry::Instance().Validate(annotation);
    }
    // The index is built once from the new annotations. Copying the set and calling Replace for
    // each annotation would shift the posting list of a common kind once per annotation.
    AnnotationSet copy;
    copy.index_ = std::make_unique<SetIndex>();
    copy.index_->AddAll(annotations, 0);
    copy.serials_.resize(annotations.size());
    std::iota(copy.serials_.begin(), copy.serials_.end(), std::size_t{0});
    copy.next_serial_ = annotations.size();
    copy.annotations_ = std::move(annotations);
    copy.positions_ = positions_;
    copy.next_id_ = next_id_;
    copy.references_ = references_;
    copy.reference_positions_ = reference_positions_;
    for (SequenceMap& map : maps) {
        map.Recompute(references_[reference_positions_.at(map.GetReferenceId())]);
    }
    copy.sequence_maps_ = std::move(maps);
    copy.sequence_maps_by_chain_ = sequence_maps_by_chain_;
    return copy;
}

void AnnotationSet::Merge(const AnnotationSet& other) {
    // Work on a copy and swap it in, so a throw part-way leaves this set unchanged.
    // The copy also makes merging a set into itself safe.
    AnnotationSet merged(*this);
    for (const ReferenceSequence& reference : other.references_) {
        merged.AddReference(reference);
    }
    for (const SequenceMap& map : other.sequence_maps_) {
        merged.AddSequenceMap(map);
    }
    for (const Annotation& incoming : other.annotations_) {
        Annotation annotation = incoming;
        const std::string& id = annotation.GetId();
        if (is_generated_form(id) && merged.positions_.count(id) != 0) {
            // An empty id makes Insert generate the next free a<N>.
            annotation.SetId("");
        }
        merged.Insert(std::move(annotation), true);
    }
    *this = std::move(merged);
}

std::string AnnotationSet::Add(Annotation annotation) {
    reject_reserved_id(annotation.GetId());
    return Insert(std::move(annotation), false);
}

std::string AnnotationSet::AddRestoring(Annotation annotation) {
    return Insert(std::move(annotation), true);
}

void AnnotationSet::Remove(const std::string& id) {
    const auto found = positions_.find(id);
    if (found == positions_.end()) {
        throw std::out_of_range("no annotation '" + id + "'");
    }
    const std::size_t position = found->second;
    // The index entries go first: describing the annotation can allocate and
    // throw, and nothing has changed yet at that point.
    index_->Remove(annotations_[position], serials_[position]);
    annotations_.erase(annotations_.begin() + static_cast<std::ptrdiff_t>(position));
    serials_.erase(serials_.begin() + static_cast<std::ptrdiff_t>(position));
    positions_.erase(found);
    for (std::size_t i = position; i < annotations_.size(); ++i) {
        positions_[annotations_[i].GetId()] = i;
    }
}

void AnnotationSet::Replace(Annotation annotation) {
    // The id must already be in the set, so the reserved-id rule, which applies
    // only to ids the set does not hold, never rejects a replacement.
    const auto found = positions_.find(annotation.GetId());
    if (found == positions_.end()) {
        throw std::out_of_range("no annotation '" + annotation.GetId() + "'");
    }
    KindRegistry::Instance().Validate(annotation);
    index_->Replace(annotations_[found->second], annotation, serials_[found->second]);
    annotations_[found->second] = std::move(annotation);
}

const Annotation& AnnotationSet::AtSerial(std::size_t serial) const {
    const auto found = std::lower_bound(serials_.begin(), serials_.end(), serial);
    return annotations_[static_cast<std::size_t>(found - serials_.begin())];
}

namespace {

bool same_residue_and_name(const ResidueKey& target, const ResidueKey& query) {
    return target == query && SameName(target, query);
}

using detail::MappedPosition;

/// True when a reference-range target covers the mapped position of the residue. A target
/// that names a chain or a component only applies to the maps of that chain or component.
bool reference_range_covers(const Target& t, const MappedPosition& mapped) {
    if (t.form != TargetForm::REFERENCE_RANGE || t.reference_id != mapped.map->GetReferenceId()) {
        return false;
    }
    if ((!t.chain.empty() && t.chain != mapped.map->GetChain()) ||
        (!t.component.empty() && t.component != mapped.map->GetComponent())) {
        return false;
    }
    // begin == end + 1 is an insertion point, which touches both neighbours.
    return std::min(t.begin, t.end) <= mapped.position &&
           mapped.position <= std::max(t.begin, t.end);
}

bool residue_range_contains(const Target& t, const ResidueKey& key) {
    return t.component == key.component && t.chain == key.chain &&
           residue_order(t.begin_number, t.begin_insertion_code) <=
               residue_order(key.number, key.insertion_code) &&
           residue_order(key.number, key.insertion_code) <=
               residue_order(t.end_number, t.end_insertion_code);
}

bool targets_residue(const Annotation& a, const ResidueKey& key,
                     const std::vector<MappedPosition>& mapped) {
    for (const Target& t : a.GetTargets()) {
        switch (t.form) {
            case TargetForm::REFERENCE_RANGE:
                if (std::any_of(mapped.begin(), mapped.end(), [&t](const MappedPosition& m) {
                        return reference_range_covers(t, m);
                    })) {
                    return true;
                }
                break;
            case TargetForm::RESIDUE:
                if (same_residue_and_name(t.residue, key)) {
                    return true;
                }
                break;
            case TargetForm::ATOM:
                if (same_residue_and_name(t.atom.residue, key)) {
                    return true;
                }
                break;
            case TargetForm::FRAGMENT:
                for (const ResidueKey& r : t.residues) {
                    if (same_residue_and_name(r, key)) {
                        return true;
                    }
                }
                for (const AtomKey& atom : t.atoms) {
                    if (same_residue_and_name(atom.residue, key)) {
                        return true;
                    }
                }
                break;
            case TargetForm::RESIDUE_RANGE:
                if (residue_range_contains(t, key)) {
                    return true;
                }
                break;
            default:
                break;
        }
    }
    return false;
}

bool has_alt_loc(const AtomKey& key) { return key.alt_loc != ' ' && key.alt_loc != '\0'; }

/// The same atom with a blank alternate location: an annotation on it holds for every location.
AtomKey without_alt_loc(AtomKey key) {
    key.alt_loc = ' ';
    return key;
}

bool targets_exact_atom(const Annotation& a, const AtomKey& key) {
    for (const Target& t : a.GetTargets()) {
        if (t.form == TargetForm::ATOM && t.atom == key) {
            return true;
        }
        if (t.form == TargetForm::FRAGMENT &&
            std::find(t.atoms.begin(), t.atoms.end(), key) != t.atoms.end()) {
            return true;
        }
    }
    return false;
}

/// An atom key with an alternate location also reaches annotations on the blank location, as
/// ForAtom does.
bool targets_atom(const Annotation& a, const AtomKey& key) {
    return targets_exact_atom(a, key) ||
           (has_alt_loc(key) && targets_exact_atom(a, without_alt_loc(key)));
}

/// Serials of the annotations on the atom, including those on its blank alternate location when
/// the key names one.
SetIndex::Postings atom_postings(const SetIndex& index, const AtomKey& key) {
    SetIndex::Postings serials;
    if (const SetIndex::Postings* exact = index.ByAtom(key)) {
        serials = *exact;
    }
    if (has_alt_loc(key)) {
        if (const SetIndex::Postings* blank = index.ByAtom(without_alt_loc(key))) {
            SetIndex::Postings joined;
            std::set_union(serials.begin(), serials.end(), blank->begin(), blank->end(),
                           std::back_inserter(joined));
            serials = std::move(joined);
        }
    }
    return serials;
}

/// Serials of the annotations carrying at least one of the tags.
SetIndex::Postings any_tag_postings(const SetIndex& index, const std::vector<std::string>& tags) {
    SetIndex::Postings serials;
    for (const std::string& tag : tags) {
        if (const SetIndex::Postings* tagged = index.ByTag(tag)) {
            SetIndex::Postings joined;
            std::set_union(serials.begin(), serials.end(), tagged->begin(), tagged->end(),
                           std::back_inserter(joined));
            serials = std::move(joined);
        }
    }
    return serials;
}

bool targets_chain(const Annotation& a, const std::string& chain) {
    for (const Target& t : a.GetTargets()) {
        switch (t.form) {
            case TargetForm::ATOM:
                if (t.atom.residue.chain == chain) {
                    return true;
                }
                break;
            case TargetForm::RESIDUE:
                if (t.residue.chain == chain) {
                    return true;
                }
                break;
            case TargetForm::RESIDUE_RANGE:
            case TargetForm::REFERENCE_RANGE:
                if (t.chain == chain) {
                    return true;
                }
                break;
            case TargetForm::FRAGMENT:
                for (const ResidueKey& r : t.residues) {
                    if (r.chain == chain) {
                        return true;
                    }
                }
                for (const AtomKey& atom : t.atoms) {
                    if (atom.residue.chain == chain) {
                        return true;
                    }
                }
                break;
            default:
                break;
        }
    }
    return false;
}

bool overlaps_reference(const Annotation& a, const Query& q) {
    for (const Target& t : a.GetTargets()) {
        if (t.form != TargetForm::REFERENCE_RANGE || t.reference_id != q.reference_id) {
            continue;
        }
        // begin == end + 1 is an insertion point, which touches both neighbours.
        const int low = std::min(t.begin, t.end);
        const int high = std::max(t.begin, t.end);
        if (low <= q.reference_end && high >= q.reference_begin) {
            return true;
        }
    }
    return false;
}

/// The full test of every criterion; the indexes only narrow which annotations reach it.
bool satisfies(const Annotation& a, const Query& q, const std::vector<MappedPosition>& mapped) {
    if (!q.kind.empty() && a.GetKind() != q.kind) {
        return false;
    }
    if (!q.type.empty() && a.GetType() != q.type) {
        return false;
    }
    if (!std::all_of(q.tags_all.begin(), q.tags_all.end(),
                     [&a](const std::string& tag) { return a.HasTag(tag); })) {
        return false;
    }
    if (!q.tags_any.empty() &&
        !std::any_of(q.tags_any.begin(), q.tags_any.end(),
                     [&a](const std::string& tag) { return a.HasTag(tag); })) {
        return false;
    }
    if (!q.source.empty() && a.GetProvenance().source != q.source) {
        return false;
    }
    if (q.use_residue && !targets_residue(a, q.residue, mapped)) {
        return false;
    }
    if (q.use_atom && !targets_atom(a, q.atom)) {
        return false;
    }
    if (!q.chain.empty() && !targets_chain(a, q.chain)) {
        return false;
    }
    if (!q.reference_id.empty() && !overlaps_reference(a, q)) {
        return false;
    }
    return q.label_contains.empty() || a.GetLabel().find(q.label_contains) != std::string::npos;
}

/// Keeps the shortest of the candidate serial lists offered to it.
class ShortestCandidates {
public:
    /// A missing list means the criterion matches nothing, so the result is empty.
    void Offer(const SetIndex::Postings* list) {
        if (list == nullptr) {
            Offer(SetIndex::Postings{});
            return;
        }
        if (!have_ || list->size() < Size()) {
            borrowed_ = list;
            owned_.clear();
            have_ = true;
        }
    }
    void Offer(SetIndex::Postings list) {
        if (!have_ || list.size() < Size()) {
            owned_ = std::move(list);
            borrowed_ = nullptr;
            have_ = true;
        }
    }
    bool Has() const { return have_; }
    const SetIndex::Postings& Get() const { return borrowed_ != nullptr ? *borrowed_ : owned_; }

private:
    std::size_t Size() const { return Get().size(); }

    bool have_ = false;
    const SetIndex::Postings* borrowed_ = nullptr;
    SetIndex::Postings owned_;
};

} // namespace

std::vector<detail::MappedPosition> AnnotationSet::MapResidue(const ResidueKey& key) const {
    std::vector<MappedPosition> mapped;
    const auto found = sequence_maps_by_chain_.find(chain_map_key(key.component, key.chain));
    if (found == sequence_maps_by_chain_.end()) {
        return mapped;
    }
    for (const std::size_t position : found->second) {
        const SequenceMap& map = sequence_maps_[position];
        const int reference_position = map.ResidueToReference(key);
        if (reference_position > 0) {
            mapped.push_back({&map, reference_position});
        }
    }
    return mapped;
}

std::vector<Annotation> AnnotationSet::Find(const Query& query) const {
    return Search(query, nullptr);
}

std::vector<Annotation> AnnotationSet::Search(const Query& query,
                                              std::size_t* candidates_visited) const {
    std::vector<Annotation> found;
    if (annotations_.empty()) {
        return found;
    }
    // Every criterion with an index offers its candidate list and the shortest
    // one is scanned; satisfies() then applies all the criteria to each candidate.
    ShortestCandidates candidates;
    std::vector<MappedPosition> mapped;
    if (query.use_residue) {
        mapped = MapResidue(query.residue);
    }
    if (!query.kind.empty() && !query.type.empty()) {
        candidates.Offer(index_->ByKindAndType(query.kind, query.type));
    } else if (!query.kind.empty()) {
        candidates.Offer(index_->ByKind(query.kind));
    }
    for (const std::string& tag : query.tags_all) {
        candidates.Offer(index_->ByTag(tag));
    }
    if (!query.tags_any.empty()) {
        candidates.Offer(any_tag_postings(*index_, query.tags_any));
    }
    if (!query.source.empty()) {
        candidates.Offer(index_->BySource(query.source));
    }
    if (query.use_atom) {
        candidates.Offer(atom_postings(*index_, query.atom));
    }
    if (query.use_residue) {
        SetIndex::Postings merged;
        if (const SetIndex::Postings* keyed = index_->ByResidue(query.residue)) {
            merged = *keyed;
        }
        const SetIndex::Postings ranged = index_->ByResidueRange(query.residue);
        SetIndex::Postings both;
        std::set_union(merged.begin(), merged.end(), ranged.begin(), ranged.end(),
                       std::back_inserter(both));
        // Reference-range annotations reach the residue through its maps; each lookup is an
        // interval query on the reference, never a scan of the annotations.
        for (const MappedPosition& m : mapped) {
            const SetIndex::Postings through_map =
                index_->ByReferenceRange(m.map->GetReferenceId(), m.position, m.position);
            SetIndex::Postings joined;
            std::set_union(both.begin(), both.end(), through_map.begin(), through_map.end(),
                           std::back_inserter(joined));
            both = std::move(joined);
        }
        candidates.Offer(std::move(both));
    }
    if (!query.reference_id.empty()) {
        candidates.Offer(index_->ByReferenceRange(query.reference_id, query.reference_begin,
                                                  query.reference_end));
    }
    if (candidates_visited != nullptr) {
        *candidates_visited = candidates.Has() ? candidates.Get().size() : annotations_.size();
    }
    if (candidates.Has()) {
        for (const std::size_t serial : candidates.Get()) {
            const Annotation& a = AtSerial(serial);
            if (satisfies(a, query, mapped)) {
                found.push_back(a);
            }
        }
    } else {
        // No indexed criterion: scan the annotations (never the atoms).
        for (const Annotation& a : annotations_) {
            if (satisfies(a, query, mapped)) {
                found.push_back(a);
            }
        }
    }
    return found;
}

std::vector<Annotation> AnnotationSet::ForResidue(const ResidueKey& key) const {
    Query query;
    query.use_residue = true;
    query.residue = key;
    return Find(query);
}

std::vector<Annotation> AnnotationSet::ForAtom(const AtomKey& key) const {
    std::vector<Annotation> found;
    if (!index_) {
        return found;
    }
    // The atom index holds exactly the ATOM targets and FRAGMENT members with this key, so its
    // postings need no further check.
    const SetIndex::Postings serials = atom_postings(*index_, key);
    found.reserve(serials.size());
    for (const std::size_t serial : serials) {
        found.push_back(AtSerial(serial));
    }
    return found;
}

std::vector<Annotation> AnnotationSet::ForAtom(const OEChem::OEAtomBase& atom,
                                               const std::string& component) const {
    return ForAtom(atom_key_of(atom, component));
}

std::vector<Annotation> AnnotationSet::ForResidue(const OEChem::OEAtomBase& atom,
                                                  const std::string& component) const {
    return ForResidue(residue_key_of(atom, component));
}

std::vector<Annotation> AnnotationSet::ForInteraction(const OEBio::OEInteractionHint& hint) const {
    std::vector<Annotation> found;
    if (!index_) {
        return found;
    }
    const std::string key = SetIndex::InteractionKey(interaction_target(hint));
    if (const SetIndex::Postings* serials = index_->ByInteraction(key)) {
        found.reserve(serials->size());
        for (const std::size_t serial : *serials) {
            found.push_back(AtSerial(serial));
        }
    }
    return found;
}

std::vector<Annotation> AnnotationSet::OfKind(const std::string& kind,
                                              const std::string& type) const {
    Query query;
    query.kind = kind;
    query.type = type;
    return Find(query);
}

std::vector<Annotation> AnnotationSet::WithTag(const std::string& tag) const {
    Query query;
    query.tags_all.push_back(tag);
    return Find(query);
}

Annotation AnnotationSet::Get(const std::string& id) const {
    const auto found = positions_.find(id);
    if (found == positions_.end()) {
        throw std::out_of_range("no annotation '" + id + "'");
    }
    return annotations_[found->second];
}

bool AnnotationSet::Contains(const std::string& id) const { return positions_.count(id) != 0; }

void AnnotationSet::AddReference(ReferenceSequence reference) {
    reference.Check();
    const auto found = reference_positions_.find(reference.id);
    if (found != reference_positions_.end()) {
        if (references_[found->second] == reference) {
            return;
        }
        throw std::invalid_argument("reference '" + reference.id +
                                    "' already exists with different content");
    }
    // Push first and undo on a failed map insert, so a throw leaves no stale position.
    const std::string id = reference.id;
    references_.push_back(std::move(reference));
    try {
        reference_positions_.emplace(id, references_.size() - 1);
    } catch (...) {
        references_.pop_back();
        throw;
    }
}

ReferenceSequence AnnotationSet::GetReference(const std::string& id) const {
    const auto found = reference_positions_.find(id);
    if (found == reference_positions_.end()) {
        throw std::out_of_range("no reference '" + id + "'");
    }
    return references_[found->second];
}

namespace {

/// Throw std::invalid_argument when a run reaches outside the reference or an observed residue
/// sits on another chain than the map's.
void check_sequence_map_bounds(const SequenceMap& map, std::size_t reference_length) {
    const std::vector<Run>& runs = map.GetRuns();
    for (std::size_t i = 0; i < runs.size(); ++i) {
        const Run& run = runs[i];
        if (run.type == RunType::CONSTRUCT_ONLY) {
            continue;
        }
        // The constructor guarantees reference_begin >= 1 and length >= 1. Comparing against the
        // remaining length avoids adding to a position that may sit near INT_MAX.
        const auto begin = static_cast<std::size_t>(run.reference_begin);
        if (begin > reference_length ||
            static_cast<std::size_t>(run.length) > reference_length - begin + 1) {
            throw std::invalid_argument("sequence map run " + std::to_string(i) +
                                        " reaches past the reference length " +
                                        std::to_string(reference_length));
        }
    }
    const std::vector<ConstructResidue>& residues = map.GetResidues();
    for (std::size_t i = 0; i < residues.size(); ++i) {
        if (residues[i].observed && residues[i].key.chain != map.GetChain()) {
            throw std::invalid_argument("sequence map construct position " + std::to_string(i + 1) +
                                        " has a residue on chain '" + residues[i].key.chain +
                                        "', not '" + map.GetChain() + "'");
        }
    }
}

} // namespace

void AnnotationSet::AddSequenceMap(SequenceMap map) {
    const auto reference = reference_positions_.find(map.GetReferenceId());
    if (reference == reference_positions_.end()) {
        throw std::invalid_argument("sequence map references unknown reference '" +
                                    map.GetReferenceId() + "'");
    }
    // Every check runs before anything is stored, so a rejected map leaves the set unchanged.
    check_sequence_map_bounds(map, references_[reference->second].sequence.size());
    const std::string key = chain_map_key(map.GetComponent(), map.GetChain());
    const auto chain_maps = sequence_maps_by_chain_.find(key);
    if (chain_maps != sequence_maps_by_chain_.end()) {
        for (const std::size_t position : chain_maps->second) {
            const SequenceMap& existing = sequence_maps_[position];
            if (existing.GetReferenceId() != map.GetReferenceId()) {
                continue;
            }
            if (existing.SameContent(map)) {
                return;
            }
            throw std::invalid_argument("sequence map for " + map.GetReferenceId() + "/" +
                                        map.GetComponent() + "/" + map.GetChain() +
                                        " already exists with different content");
        }
    }
    map.Recompute(references_[reference->second]);
    // Push first and undo on a failed index insert, so a throw leaves nothing half-added.
    sequence_maps_.push_back(std::move(map));
    try {
        sequence_maps_by_chain_[key].push_back(sequence_maps_.size() - 1);
    } catch (...) {
        sequence_maps_.pop_back();
        throw;
    }
}

std::vector<SequenceMap> AnnotationSet::GetSequenceMaps(const std::string& reference_id) const {
    std::vector<SequenceMap> maps;
    for (const SequenceMap& map : sequence_maps_) {
        if (map.GetReferenceId() == reference_id) {
            maps.push_back(map);
        }
    }
    return maps;
}

const SequenceMap* AnnotationSet::FindSequenceMap(const std::string& reference_id,
                                                  const std::string& chain,
                                                  const std::string& component) const {
    const auto found = sequence_maps_by_chain_.find(chain_map_key(component, chain));
    if (found == sequence_maps_by_chain_.end()) {
        return nullptr;
    }
    for (const std::size_t position : found->second) {
        if (sequence_maps_[position].GetReferenceId() == reference_id) {
            return &sequence_maps_[position];
        }
    }
    return nullptr;
}

SequenceMap AnnotationSet::GetSequenceMap(const std::string& reference_id, const std::string& chain,
                                          const std::string& component) const {
    const SequenceMap* map = FindSequenceMap(reference_id, chain, component);
    if (map == nullptr) {
        throw std::out_of_range("no sequence map for " + reference_id + "/" + component + "/" +
                                chain);
    }
    return *map;
}

bool AnnotationSet::HasSequenceMap(const std::string& reference_id, const std::string& chain,
                                   const std::string& component) const {
    return FindSequenceMap(reference_id, chain, component) != nullptr;
}

bool AnnotationSet::HasReference(const std::string& id) const {
    return reference_positions_.count(id) != 0;
}

} // namespace vallis::chem::annotation
