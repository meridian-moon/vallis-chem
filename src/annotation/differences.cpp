#include "vallis/chem/annotation/differences.h"

#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/kinds.h"
#include "vallis/chem/detail/sequence/align.h"
#include "vallis/chem/detail/sequence/differences.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

namespace {

namespace sequence = vallis::chem::detail::sequence;

bool is_entity_reference(const std::string& reference_id) {
    const std::string prefix = "entity:";
    return reference_id.starts_with(prefix);
}

/// A maximal stretch of aligned columns, by its first 0-based reference and construct
/// positions.
struct Block {
    std::size_t reference = 0;
    std::size_t construct = 0;
    std::size_t length = 0;
};

/// Part of a stretch whose observed residues are in increasing residue order on one chain:
/// the construct positions [begin, end] and the first and last observed residue, null when
/// none is.
struct Piece {
    int begin = 0;
    int end = 0;
    const ResidueKey* first = nullptr;
    const ResidueKey* last = nullptr;
};

/// True when ``next`` comes after ``previous`` on the same chain in residue order.
bool follows(const ResidueKey& previous, const ResidueKey& next) {
    return previous.chain == next.chain && previous.component == next.component &&
           residue_order(previous.number, previous.insertion_code) <
               residue_order(next.number, next.insertion_code);
}

/// Turns one map into the annotations it implies without touching the set, so that a
/// failure part-way leaves the set unchanged.
class DifferenceWalker {
public:
    DifferenceWalker(const AnnotationSet& set, const SequenceMap& map,
                     const DifferenceOptions& options)
        : map_(map),
          options_(options),
          reference_(set.GetReference(map.GetReferenceId()).sequence) {
        FindEntityMap(set);
        BuildAlignment();
    }

    std::vector<Annotation> Collect() {
        differences_ = sequence::differences(alignment_, reference_, map_.ConstructSequence());
        for (const Block& block : blocks_) {
            AddGaps(block.reference, block.construct);
            AddReferenceSegments(block);
            AddSubstitutions(block.reference + block.length);
        }
        constexpr std::size_t END = std::numeric_limits<std::size_t>::max();
        AddGaps(END, END);
        AddMissing();
        return std::move(out_);
    }

private:
    // SequenceMap records no entity id, so "the construct came from an entity" is read from
    // the reference ids: the map is against an ``entity:`` reference itself, or the set holds
    // an ``entity:`` map of the same chain and component. Such maps are built from
    // label_seq_id, so a construct position equals the entity position there, and
    // ConstructToReference on the entity map translates the construct positions of this map.
    void FindEntityMap(const AnnotationSet& set) {
        if (is_entity_reference(map_.GetReferenceId())) {
            entity_map_ = &map_;
            return;
        }
        for (const ReferenceSequence& reference : set.References()) {
            if (is_entity_reference(reference.id) &&
                set.HasSequenceMap(reference.id, map_.GetChain(), map_.GetComponent())) {
                entity_copy_ =
                    set.GetSequenceMap(reference.id, map_.GetChain(), map_.GetComponent());
                entity_map_ = &*entity_copy_;
                return;
            }
        }
    }

    /// The map's runs as an alignment of the reference and the construct, and its MATCH
    /// stretches in blocks_.
    void BuildAlignment() {
        const auto reference_length = static_cast<long long>(reference_.size());
        for (const Run& run : map_.GetRuns()) {
            const auto length = static_cast<std::size_t>(run.length);
            if (run.type == RunType::CONSTRUCT_ONLY) {
                Append(sequence::RunKind::B_ONLY, length);
                continue;
            }
            const long long run_end = static_cast<long long>(run.reference_begin) + run.length - 1;
            if (run_end > reference_length) {
                throw std::invalid_argument(
                    "sequence map of chain " + map_.GetChain() + " reaches position " +
                    std::to_string(run_end) + " of reference '" + map_.GetReferenceId() +
                    "', which has " + std::to_string(reference_length) + " residues");
            }
            const auto begin = static_cast<std::size_t>(run.reference_begin - 1);
            // A jump between runs is a reference-only gap the runs leave implicit; spelling it
            // out finds the deletion the same way as an explicit run. Reference positions
            // before the first run are outside the alignment.
            if (alignment_.a_end == 0) {
                alignment_.a_begin = alignment_.a_end = begin;
            }
            Append(sequence::RunKind::A_ONLY, begin - alignment_.a_end);
            Append(
                run.type == RunType::MATCH ? sequence::RunKind::MATCH : sequence::RunKind::A_ONLY,
                length);
        }
    }

    /// Extend the alignment, keeping neighbouring runs different in kind.
    void Append(sequence::RunKind kind, std::size_t length) {
        if (length == 0) {
            return;
        }
        const bool extends = !alignment_.runs.empty() && alignment_.runs.back().kind == kind;
        if (extends) {
            alignment_.runs.back().length += length;
        } else {
            alignment_.runs.push_back({kind, length});
        }
        if (kind == sequence::RunKind::MATCH) {
            if (extends) {
                blocks_.back().length += length;
            } else {
                blocks_.push_back({alignment_.a_end, alignment_.b_end, length});
            }
        }
        alignment_.a_end += kind == sequence::RunKind::B_ONLY ? 0 : length;
        alignment_.b_end += kind == sequence::RunKind::A_ONLY ? 0 : length;
    }

    const ConstructResidue& ResidueAt(int construct_position) const {
        return map_.GetResidues()[static_cast<std::size_t>(construct_position - 1)];
    }

    bool ObservedAt(int construct_position) const {
        return construct_position >= 1 &&
               std::cmp_less_equal(construct_position, map_.GetResidues().size()) &&
               ResidueAt(construct_position).observed;
    }

    char ReferenceAt(int reference_position) const {
        return reference_[static_cast<std::size_t>(reference_position - 1)];
    }

    /// A range on the map's reference, limited to the map's chain and component.
    Target RangeOn(const std::string& reference_id, int begin, int end) const {
        Target target = Target::ReferenceRange(reference_id, begin, end);
        target.chain = map_.GetChain();
        target.component = map_.GetComponent();
        return target;
    }

    void AddAnchors(Annotation& annotation, int before, int after) const {
        if (ObservedAt(before)) {
            annotation.AddTarget(
                Target::Atom(AtomKey{ResidueAt(before).key, "C", ' '}, ROLE_ANCHOR));
        }
        if (ObservedAt(after)) {
            annotation.AddTarget(
                Target::Atom(AtomKey{ResidueAt(after).key, "N", ' '}, ROLE_ANCHOR));
        }
    }

    /// The construct positions [begin, end] split into maximal pieces whose observed residues
    /// increase in residue order (spec: number, then insertion code, blank first). Author
    /// numbering need not increase along a chain, and one range over a decrease would run
    /// backwards. An unobserved position stays in the piece in progress, so leading ones join
    /// the first piece.
    std::vector<Piece> Pieces(int begin, int end) const {
        std::vector<Piece> pieces{{begin, end}};
        for (int position = begin; position <= end; ++position) {
            if (!ObservedAt(position)) {
                continue;
            }
            const ResidueKey& key = ResidueAt(position).key;
            if (pieces.back().last != nullptr && !follows(*pieces.back().last, key)) {
                pieces.back().end = position - 1;
                pieces.push_back({position, end});
            }
            Piece& piece = pieces.back();
            piece.first = piece.first == nullptr ? &key : piece.first;
            piece.last = &key;
        }
        return pieces;
    }

    /// The residue range of a piece's observed residues, else, for a piece with none, the
    /// range of its construct positions on the entity, else nothing.
    std::optional<Target> PieceSubject(const Piece& piece) const {
        if (piece.first != nullptr) {
            return Target::ResidueRange(piece.first->chain, piece.first->number,
                                        piece.first->insertion_code, piece.last->number,
                                        piece.last->insertion_code, ROLE_SUBJECT,
                                        piece.first->component);
        }
        if (entity_map_ == nullptr) {
            return std::nullopt;
        }
        const int first = piece.begin;
        const int last = piece.end;
        const int entity_first = entity_map_->ConstructToReference(first);
        const int entity_last = entity_map_->ConstructToReference(last);
        if (entity_first == -1 || entity_last == -1 || entity_last - entity_first != last - first) {
            return std::nullopt;
        }
        return RangeOn(entity_map_->GetReferenceId(), entity_first, entity_last);
    }

    void Finish(Annotation& annotation) {
        annotation.SetProvenance(options_.provenance);
        annotation.Validate();
        out_.push_back(annotation);
    }

    void FinishVariant(VariantAnnotation& variant) {
        variant.SetOrigin(options_.origin);
        Finish(variant);
    }

    /// One ``reference`` segment per piece of the MATCH block, each with its own source range.
    void AddReferenceSegments(const Block& block) {
        // The reference position of a construct position of the block is that position + shift.
        const int shift = static_cast<int>(block.reference) - static_cast<int>(block.construct);
        const int begin = static_cast<int>(block.construct) + 1;
        const int end = static_cast<int>(block.construct + block.length);
        for (const Piece& piece : Pieces(begin, end)) {
            std::optional<Target> subject = PieceSubject(piece);
            if (!subject) {
                continue;
            }
            SegmentAnnotation segment;
            segment.SetSegmentType(SEGMENT_REFERENCE);
            segment.AddTarget(std::move(*subject));
            segment.SetSourceReference(map_.GetReferenceId());
            segment.SetSourceRange(piece.begin + shift, piece.end + shift);
            Finish(segment);
        }
    }

    /// The substitutions before the 0-based reference position ``reference_end``.
    void AddSubstitutions(std::size_t reference_end) {
        for (; next_ < differences_.size() &&
               differences_[next_].kind == sequence::DifferenceKind::SUBSTITUTION &&
               differences_[next_].a_begin < reference_end;
             ++next_) {
            const int position = static_cast<int>(differences_[next_].a_begin) + 1;
            const ConstructResidue& residue =
                ResidueAt(static_cast<int>(differences_[next_].b_begin) + 1);
            const char reference = ReferenceAt(position);
            // X is an unknown residue on either side, so the column says nothing about a
            // difference: sequence_map_from_pairs gives X to a residue whose name has no known
            // code, and a reference may hold X where its residue is unknown.
            if (residue.code == 'X' || reference == 'X') {
                continue;
            }
            VariantAnnotation variant;
            variant.SetVariantType(VARIANT_SUBSTITUTION);
            variant.SetReferenceResidues(std::string(1, reference));
            variant.SetObservedResidues(std::string(1, residue.code));
            variant.AddTarget(RangeOn(map_.GetReferenceId(), position, position));
            if (residue.observed) {
                variant.AddTarget(Target::Residue(residue.key));
            }
            FinishVariant(variant);
        }
    }

    /// A variant over the construct positions [first, last] (none when first > last), placed
    /// on the reference range [begin, end], with anchors on the flanking construct positions.
    void AddVariant(const char* variant_type, int begin, int end, int first, int last) {
        VariantAnnotation variant;
        variant.SetVariantType(variant_type);
        variant.SetReferenceResidues(
            begin <= end ? reference_.substr(static_cast<std::size_t>(begin - 1),
                                             static_cast<std::size_t>(end - begin + 1))
                         : std::string());
        variant.AddTarget(RangeOn(map_.GetReferenceId(), begin, end));
        std::string observed;
        for (int position = first; position <= last; ++position) {
            observed += ResidueAt(position).code;
            if (ResidueAt(position).observed) {
                variant.AddTarget(Target::Residue(ResidueAt(position).key));
            }
        }
        variant.SetObservedResidues(std::move(observed));
        AddAnchors(variant, first - 1, last + 1);
        FinishVariant(variant);
    }

    /// The differences other than substitutions that end at or before the 0-based positions
    /// ``reference_end`` and ``construct_end``. Reference-only columns outside the aligned
    /// span are outside the construct, so a terminal deletion gives nothing.
    void AddGaps(std::size_t reference_end, std::size_t construct_end) {
        for (; next_ < differences_.size() && differences_[next_].a_end <= reference_end &&
               differences_[next_].b_end <= construct_end;
             ++next_) {
            const sequence::Difference& difference = differences_[next_];
            const int begin = static_cast<int>(difference.a_begin) + 1;
            const int end = static_cast<int>(difference.a_end);
            const int first = static_cast<int>(difference.b_begin) + 1;
            const int last = static_cast<int>(difference.b_end);
            if (!difference.terminal) {
                const char* variant_type = VARIANT_DELINS;
                if (difference.kind == sequence::DifferenceKind::DELETION) {
                    variant_type = VARIANT_DELETION;
                } else if (difference.kind == sequence::DifferenceKind::INSERTION) {
                    variant_type = VARIANT_INSERTION;
                }
                AddVariant(variant_type, begin, end, first, last);
            } else if (difference.kind == sequence::DifferenceKind::INSERTION) {
                AddTerminalConstructOnly(first, last);
            }
        }
    }

    /// The construct-only positions [first, last] before or after every MATCH column.
    void AddTerminalConstructOnly(int first, int last) {
        bool all_tags = true;
        for (int position = first; position <= last; ++position) {
            all_tags = all_tags && ResidueAt(position).expression_tag;
        }
        if (all_tags) {
            for (const Piece& piece : Pieces(first, last)) {
                std::optional<Target> subject = PieceSubject(piece);
                if (!subject) {
                    // A segment's subject must be a residue range or an entity range, and a
                    // tag run with no observed residue and no entity has neither. Every
                    // position of it is then unobserved, so the MissingAnnotation over it
                    // keeps the fact as a tag instead.
                    untagged_runs_.emplace_back(first, last);
                    continue;
                }
                SegmentAnnotation segment;
                segment.SetSegmentType(SEGMENT_EXPRESSION_TAG);
                segment.AddTarget(std::move(*subject));
                Finish(segment);
            }
            return;
        }
        // An insertion before the aligned span sits just before its first reference position,
        // one after it just after its last, whatever reference-only columns lie between.
        std::size_t after = 0;
        if (!blocks_.empty()) {
            const bool leading = std::cmp_less_equal(last, blocks_.front().construct);
            after = leading ? blocks_.front().reference
                            : blocks_.back().reference + blocks_.back().length;
        }
        const int position = static_cast<int>(after);
        AddVariant(VARIANT_INSERTION, position + 1, position, first, last);
    }

    void AddMissing() {
        const auto size = static_cast<int>(map_.GetResidues().size());
        int position = 1;
        while (position <= size) {
            if (ObservedAt(position)) {
                ++position;
                continue;
            }
            const int first = position;
            while (position <= size && !ObservedAt(position)) {
                ++position;
            }
            AddMissingRun(first, position - 1, size);
        }
    }

    void AddMissingRun(int first, int last, int size) {
        // A run over the whole construct (nothing observed) starts at position 1, so it is
        // n_terminal like any other run that does, and it has no anchor. Every other run is
        // maximal, so the positions on either side of it are observed and give its anchors:
        // MissingAnnotation::Validate accepts a run without anchors (header annotation makes
        // them when numbering is not monotonic), so the anchors must come from here.
        const char* segment_position = SEGMENT_INTERNAL;
        if (first == 1) {
            segment_position = SEGMENT_N_TERMINAL;
        } else if (last == size) {
            segment_position = SEGMENT_C_TERMINAL;
        }
        const ResidueKey* before = first > 1 ? &ResidueAt(first - 1).key : nullptr;
        const ResidueKey* after = last < size ? &ResidueAt(last + 1).key : nullptr;
        MissingAnnotation missing =
            MissingAnnotation::Residues(segment_position, last - first + 1, before, after);
        // The reference range is given only when every position of the run is aligned, in
        // order and without a gap, so the range names exactly the missing residues.
        const int reference_first = map_.ConstructToReference(first);
        bool aligned = reference_first != -1;
        for (int position = first + 1; aligned && position <= last; ++position) {
            aligned = map_.ConstructToReference(position) == reference_first + (position - first);
        }
        if (aligned) {
            missing.AddTarget(
                RangeOn(map_.GetReferenceId(), reference_first, reference_first + (last - first)));
        }
        for (const auto& [tag_first, tag_last] : untagged_runs_) {
            if (first <= tag_first && tag_last <= last) {
                missing.AddTag(SEGMENT_EXPRESSION_TAG);
            }
        }
        Finish(missing);
    }

    const SequenceMap& map_;
    const DifferenceOptions& options_;
    std::string reference_;
    std::optional<SequenceMap> entity_copy_;
    const SequenceMap* entity_map_ = nullptr;
    sequence::Alignment alignment_;
    std::vector<Block> blocks_;
    std::vector<sequence::Difference> differences_;
    /// The first difference not yet turned into an annotation.
    std::size_t next_ = 0;
    std::vector<Annotation> out_;
    /// Construct positions [first, last] of expression-tag runs that got no segment.
    std::vector<std::pair<int, int>> untagged_runs_;
};

} // namespace

std::vector<std::string> annotate_sequence_differences(AnnotationSet& set, const SequenceMap& map,
                                                       const DifferenceOptions& options) {
    if (!set.HasReference(map.GetReferenceId())) {
        throw std::invalid_argument("unknown reference '" + map.GetReferenceId() + "'");
    }
    std::vector<Annotation> annotations = DifferenceWalker(set, map, options).Collect();
    // All or none, so a late failure (such as exhausted generated ids) leaves the set unchanged.
    return detail::AnnotationSetAccess::AddAll(set, std::move(annotations));
}

} // namespace vallis::chem::annotation
