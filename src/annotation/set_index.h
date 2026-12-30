/// \file set_index.h
/// \brief Lookup indexes over the annotations of an AnnotationSet.
#pragma once

#include "interval_index.h"
#include "vallis/chem/annotation/annotation.h"
#include "vallis/chem/annotation/target.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace vallis::chem::annotation {

/// \brief Posting lists and range indexes that let queries avoid scanning atoms or annotations.
///
/// Every posting list holds the stable serials of annotations in ascending order,
/// which is insertion order, because the owning set assigns serials from a
/// counter that only grows. Serials do not change when other annotations are
/// removed, so Remove never renumbers an index entry.
///
/// The mutators give the strong exception guarantee. They compute everything
/// that can allocate (the description of the annotation and the storage for the
/// new entries) before changing any list, and the final linking and unlinking
/// steps cannot throw. Const members never write, so concurrent queries are safe.
class SetIndex {
public:
    /// \brief Index an annotation under a serial that is not yet indexed.
    void Add(const Annotation& annotation, std::size_t serial);
    /// \brief Index ``annotations[i]`` under ``first_serial + i``, all or none.
    ///
    /// None of those serials may be indexed yet. On a throw the entries already linked are
    /// unlinked again, which cannot throw because their descriptions were computed first.
    void AddAll(const std::vector<Annotation>& annotations, std::size_t first_serial);
    /// \brief Remove every entry of an annotation previously added under ``serial``.
    void Remove(const Annotation& annotation, std::size_t serial);
    /// \brief Re-index ``serial`` from its old content to its new content.
    void Replace(const Annotation& old_annotation, const Annotation& new_annotation,
                 std::size_t serial);

    /// \brief The canonical key of an interaction target.
    ///
    /// ``type|`` followed by the sorted begin atoms, ``|`` and the sorted end
    /// atoms, so the same contact has the same key whichever way round it is
    /// written. Other target forms give an empty key.
    static std::string InteractionKey(const Target& target);
    /// \brief The position of a residue within its chain, ordered like residue_order.
    ///
    /// The insertion-code rank is offset into a fixed band per residue number, so
    /// the order is monotonic for negative numbers and for any code character.
    static std::int64_t ResidueOrdinal(int number, char insertion_code);

    using Postings = std::vector<std::size_t>;

    /// \brief Serials of annotations of a kind, or nullptr when there are none.
    const Postings* ByKind(const std::string& kind) const;
    const Postings* ByKindAndType(const std::string& kind, const std::string& type) const;
    const Postings* ByTag(const std::string& tag) const;
    const Postings* BySource(const std::string& source) const;
    const Postings* ByInteraction(const std::string& interaction_key) const;
    /// \brief Annotations with a RESIDUE, ATOM or FRAGMENT target on the residue.
    const Postings* ByResidue(const ResidueKey& key) const;
    const Postings* ByAtom(const AtomKey& key) const;
    /// \brief Annotations with a residue range containing the residue.
    std::vector<std::size_t> ByResidueRange(const ResidueKey& key) const;
    /// \brief Annotations with a reference range overlapping ``[begin, end]``.
    std::vector<std::size_t> ByReferenceRange(const std::string& reference_id, int begin,
                                              int end) const;

private:
    struct Range {
        std::string key;
        std::int64_t begin;
        std::int64_t end;
    };
    struct Entries {
        std::vector<std::string> keys;
        std::vector<ResidueKey> residues;
        std::vector<AtomKey> atoms;
        std::vector<Range> residue_ranges;
        std::vector<Range> reference_ranges;
    };

    static Entries Describe(const Annotation& annotation);
    /// \brief Allocate the storage Link needs; on failure remove the empty lists it made.
    void Reserve(const Entries& entries);
    void Link(const Entries& entries, std::size_t serial) noexcept;
    void Unlink(const Entries& entries, std::size_t serial) noexcept;
    void Prune(const Entries& entries) noexcept;

    std::unordered_map<std::string, Postings> by_key_;
    std::unordered_map<ResidueKey, Postings> by_residue_;
    std::unordered_map<AtomKey, Postings> by_atom_;
    IntervalIndex residue_ranges_;
    IntervalIndex reference_ranges_;
};

} // namespace vallis::chem::annotation
