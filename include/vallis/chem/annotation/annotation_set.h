/// \file annotation_set.h
/// \brief The container that owns a molecule's annotations and reference sequences.
#pragma once

#include "vallis/chem/annotation/annotation.h"
#include "vallis/chem/annotation/query.h"
#include "vallis/chem/annotation/sequence.h"

#include <cstddef>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace OEChem {
class OEAtomBase;
}

namespace OEBio {
class OEInteractionHint;
}

namespace vallis::chem::annotation {

class AnnotationSet;
class SetIndex;

#ifndef SWIG
namespace detail {

/// \brief A residue seen as a position of a reference through one sequence map.
struct MappedPosition {
    const SequenceMap* map;
    int position;
};

/// \brief Grants library code and its tests access to AnnotationSet's private members.
///
/// The JSON reader restores saved ids through AddRestoring, the ``annotate_*`` producers add
/// their results through AddAll, the atom mirror reads Annotations, renumber_residues builds its
/// result through CopyWith, and the tests read CandidatesVisited.
class AnnotationSetAccess {
public:
    static std::string AddRestoring(AnnotationSet& set, Annotation annotation);
    static std::vector<std::string> AddAll(AnnotationSet& set, std::vector<Annotation> annotations);
    static std::vector<std::string> AddAll(AnnotationSet& set,
                                           std::vector<ReferenceSequence> references,
                                           std::vector<SequenceMap> maps,
                                           std::vector<Annotation> annotations);
    /// \brief The stored annotations in insertion order, without the copies
    /// AnnotationSet::Annotations makes. Valid until the set changes.
    static const std::vector<Annotation>& Annotations(const AnnotationSet& set);
    /// \brief A copy of the set with these annotations and maps in place of its own; see
    /// AnnotationSet::CopyWith.
    static AnnotationSet CopyWith(const AnnotationSet& set, std::vector<Annotation> annotations,
                                  std::vector<SequenceMap> maps);
    /// \brief How many annotations Find tests against the query, for checking the indexes.
    static std::size_t CandidatesVisited(const AnnotationSet& set, const Query& query);
};

} // namespace detail
#endif

/// \brief Owns annotations in insertion order and the reference sequences they address.
///
/// Ids of the form ``a<N>`` (no leading zero) are reserved for ids the set
/// generates, so a caller-chosen id can never collide with a later generated
/// one. Every id matching that form is reserved, however many digits it has.
/// Generation stops with std::overflow_error before a<SIZE_MAX>. Reading code that restores saved
/// annotations bypasses that rule.
///
/// Queries use indexes kept up to date by every mutation, so they never walk the
/// atoms of a molecule and Find starts from the shortest candidate list. The
/// const members never write, so concurrent queries on one set are safe.
class AnnotationSet {
public:
    AnnotationSet();
    ~AnnotationSet();
    AnnotationSet(const AnnotationSet& other);
    AnnotationSet& operator=(const AnnotationSet& other);
    AnnotationSet(AnnotationSet&& other) noexcept;
    AnnotationSet& operator=(AnnotationSet&& other) noexcept;

    /// \brief Validate and store an annotation and return its id.
    ///
    /// An empty id gets the next free ``a<N>``. Throws std::invalid_argument for
    /// an invalid annotation, a reserved id or an id already in use.
    std::string Add(Annotation annotation);
    /// \brief Remove an annotation; throws std::out_of_range for an unknown id.
    ///
    /// Costs O(N) in the size of the set: the annotations after the removed one shift down so
    /// insertion order stays the storage order, and their recorded positions are updated.
    void Remove(const std::string& id);
    /// \brief Replace the annotation with the same id, keeping its position.
    ///
    /// Throws std::out_of_range for an unknown id and std::invalid_argument for an
    /// invalid annotation.
    void Replace(Annotation annotation);
    /// \brief A copy of an annotation; throws std::out_of_range for an unknown id.
    Annotation Get(const std::string& id) const;
    /// \brief A copy converted to a typed class through its FromAnnotation.
    template <class T>
    T Get(const std::string& id) const {
        return T::FromAnnotation(Get(id));
    }
    bool Contains(const std::string& id) const;
    std::size_t Size() const { return annotations_.size(); }
    /// \brief Copies of every annotation in insertion order.
    std::vector<Annotation> Annotations() const { return annotations_; }

    /// \brief Copies of the annotations meeting every criterion of the query, in insertion order.
    std::vector<Annotation> Find(const Query& query) const;
    /// \brief Annotations with a target on the residue, including atom-level targets and ranges.
    ///
    /// A non-empty name in the key must agree with the name in the target's key.
    std::vector<Annotation> ForResidue(const ResidueKey& key) const;
    /// \brief Annotations with an atom target, or a fragment member, equal to the key, in
    /// insertion order.
    ///
    /// A key with an alternate location also finds the targets that name the same atom
    /// without one, since such a target resolves to the atom in every alternate location; a
    /// key without one finds only targets without one. Query::use_atom stays an exact match.
    std::vector<Annotation> ForAtom(const AtomKey& key) const;
    std::vector<Annotation> ForAtom(const OEChem::OEAtomBase& atom,
                                    const std::string& component = "") const;
    std::vector<Annotation> ForResidue(const OEChem::OEAtomBase& atom,
                                       const std::string& component = "") const;
    /// \brief Annotations with an INTERACTION target matching a perceived hint, found by index.
    ///
    /// See annotations_for_hint, which returns the same result.
    std::vector<Annotation> ForInteraction(const OEBio::OEInteractionHint& hint) const;
    /// \brief Annotations of a kind, and of a type when it is not empty.
    std::vector<Annotation> OfKind(const std::string& kind, const std::string& type = "") const;
    std::vector<Annotation> WithTag(const std::string& tag) const;

    /// \brief Store a reference sequence.
    ///
    /// Adding an equal sequence again does nothing; the same id with other content
    /// throws std::invalid_argument, as does a sequence that fails Check.
    void AddReference(ReferenceSequence reference);
    /// \brief A copy of a reference sequence; throws std::out_of_range for an unknown id.
    ReferenceSequence GetReference(const std::string& id) const;
    bool HasReference(const std::string& id) const;
    /// \brief Copies of every reference sequence in insertion order.
    std::vector<ReferenceSequence> References() const { return references_; }

    /// \brief Store a sequence map and recompute its identity and coverage.
    ///
    /// The reference must exist, else std::invalid_argument is thrown. A map is identified by
    /// (reference id, component, chain): adding one with the same content again does nothing,
    /// and one with other content throws std::invalid_argument. A run reaching past the reference
    /// length, or an observed residue whose key chain differs from the map's chain, also throws
    /// std::invalid_argument, and the set is unchanged.
    void AddSequenceMap(SequenceMap map);
    /// \brief Copies of the maps of one reference in insertion order.
    std::vector<SequenceMap> GetSequenceMaps(const std::string& reference_id) const;
    /// \brief A copy of one map; throws std::out_of_range when there is none.
    SequenceMap GetSequenceMap(const std::string& reference_id, const std::string& chain,
                               const std::string& component = "") const;
    bool HasSequenceMap(const std::string& reference_id, const std::string& chain,
                        const std::string& component = "") const;
    /// \brief Copies of every sequence map in insertion order.
    std::vector<SequenceMap> SequenceMaps() const { return sequence_maps_; }

    /// \brief Add another set's references, then maps, then annotations, each in its order.
    ///
    /// References and maps follow the rules of AddReference and AddSequenceMap. An incoming
    /// id of the reserved ``a<N>`` form that is already used here is renumbered to the next
    /// free ``a<N>``; any other used id throws std::invalid_argument. Annotations do not
    /// refer to one another by id, so renumbering needs no further rewriting. On any throw
    /// the set is unchanged.
    void Merge(const AnnotationSet& other);

private:
    friend class detail::AnnotationSetAccess;

    /// \brief Like Add but allows reserved ids and keeps the counter above restored ones.
    ///
    /// Throws std::invalid_argument for a reserved id whose number does not fit
    /// in size_t or equals SIZE_MAX, which would wrap the counter.
    std::string AddRestoring(Annotation annotation);
    std::string Insert(Annotation annotation, bool restoring);
    /// \brief Give the annotation its id, as Insert does, without changing the set.
    ///
    /// An empty id gets the next free ``a<N>`` from ``next_id``, which advances past it. A
    /// given id must not be used; when ``restoring`` one of the reserved form, ``next_id``
    /// moves above it. Callers reject the reserved form first when they are not restoring.
    void AssignId(Annotation& annotation, bool restoring, std::size_t& next_id) const;
    /// \brief Add annotations as Add does, all or none.
    ///
    /// Every annotation is validated and given its id before the set changes, so on any throw,
    /// including std::bad_alloc, the set and its indexes are as they were. Returns the ids in
    /// order. This replaces staging a whole-set copy, which costs O(N) per call.
    std::vector<std::string> AddAll(std::vector<Annotation> annotations);
    /// \brief Add references, then maps, then annotations, as AddReference, AddSequenceMap and
    /// AddAll do, all or none.
    std::vector<std::string> AddAll(std::vector<ReferenceSequence> references,
                                    std::vector<SequenceMap> maps,
                                    std::vector<Annotation> annotations);
    /// \brief Drop the references and maps stored after the first ``reference_count`` and
    /// ``map_count``, undoing AddReference and AddSequenceMap calls.
    void TruncateReferencesAndMaps(std::size_t reference_count, std::size_t map_count) noexcept;
    /// \brief A copy with other annotations and maps, the references and the id counter kept.
    ///
    /// ``annotations`` must hold the ids of this set and ``maps`` the reference ids, components
    /// and chains of its maps, both in the order of this set. Throws std::invalid_argument for an
    /// invalid annotation.
    AnnotationSet CopyWith(std::vector<Annotation> annotations,
                           std::vector<SequenceMap> maps) const;
    /// \brief Find, also counting into ``candidates_visited`` (when not null) the annotations
    /// it tests.
    std::vector<Annotation> Search(const Query& query, std::size_t* candidates_visited) const;

    /// \brief The map for an identity, or nullptr.
    const SequenceMap* FindSequenceMap(const std::string& reference_id, const std::string& chain,
                                       const std::string& component) const;
    /// \brief The positions a residue takes on references through the maps of its chain.
    std::vector<detail::MappedPosition> MapResidue(const ResidueKey& key) const;

    /// \brief The annotation at a serial the index returned.
    const Annotation& AtSerial(std::size_t serial) const;

    std::vector<Annotation> annotations_;
    /// Stable serial of each annotation, ascending and parallel to annotations_; the
    /// index stores serials, so Remove does not have to renumber it.
    std::vector<std::size_t> serials_;
    std::unordered_map<std::string, std::size_t> positions_;
    std::size_t next_id_ = 1;
    std::size_t next_serial_ = 0;
    /// Null only in a moved-from set and before the first Add.
    std::unique_ptr<SetIndex> index_;
    std::vector<ReferenceSequence> references_;
    std::unordered_map<std::string, std::size_t> reference_positions_;
    std::vector<SequenceMap> sequence_maps_;
    /// Positions in sequence_maps_ of the maps of each (component, chain), so a residue
    /// query reaches only the maps that can contain the residue.
    std::unordered_map<std::string, std::vector<std::size_t>> sequence_maps_by_chain_;
};

#ifndef SWIG
namespace detail {

inline std::string AnnotationSetAccess::AddRestoring(AnnotationSet& set, Annotation annotation) {
    return set.AddRestoring(std::move(annotation));
}

inline std::vector<std::string> AnnotationSetAccess::AddAll(AnnotationSet& set,
                                                            std::vector<Annotation> annotations) {
    return set.AddAll(std::move(annotations));
}

inline std::vector<std::string> AnnotationSetAccess::AddAll(
    AnnotationSet& set, std::vector<ReferenceSequence> references, std::vector<SequenceMap> maps,
    std::vector<Annotation> annotations) {
    return set.AddAll(std::move(references), std::move(maps), std::move(annotations));
}

inline const std::vector<Annotation>& AnnotationSetAccess::Annotations(const AnnotationSet& set) {
    return set.annotations_;
}

inline AnnotationSet AnnotationSetAccess::CopyWith(const AnnotationSet& set,
                                                   std::vector<Annotation> annotations,
                                                   std::vector<SequenceMap> maps) {
    return set.CopyWith(std::move(annotations), std::move(maps));
}

inline std::size_t AnnotationSetAccess::CandidatesVisited(const AnnotationSet& set,
                                                          const Query& query) {
    std::size_t visited = 0;
    set.Search(query, &visited);
    return visited;
}

} // namespace detail
#endif

} // namespace vallis::chem::annotation
