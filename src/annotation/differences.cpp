#include "vallis/chem/annotation/differences.h"

#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/kinds.h"

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

namespace {

bool is_entity_reference(const std::string& reference_id) {
    const std::string prefix = "entity:";
    return reference_id.starts_with(prefix);
}

/// One alignment column; -1 marks the side with no position.
struct Column {
    int reference = -1;
    int construct = -1;

    RunType Type() const {
        if (reference == -1) {
            return RunType::CONSTRUCT_ONLY;
        }
        return construct == -1 ? RunType::REFERENCE_ONLY : RunType::MATCH;
    }
};

/// A maximal stretch of columns of one type, as the half-open column range [begin, end).
struct Block {
    RunType type = RunType::MATCH;
    std::size_t begin = 0;
    std::size_t end = 0;
};

/// Part of a block whose observed residues are in increasing residue order on one chain:
/// the columns [begin, end) and the first and last observed residue, null when none is.
struct Piece {
    std::size_t begin = 0;
    std::size_t end = 0;
    const ResidueKey* first = nullptr;
    const ResidueKey* last = nullptr;
};

constexpr std::size_t NO_BLOCK = static_cast<std::size_t>(-1);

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
        ExpandColumns();
        GroupBlocks();
    }

    std::vector<Annotation> Collect() {
        for (std::size_t i = 0; i < blocks_.size(); ++i) {
            const Block& block = blocks_[i];
            if (block.type == RunType::MATCH) {
                AddReferenceSegments(block);
                AddSubstitutions(block);
            } else if (first_match_ == NO_BLOCK || i < first_match_ || i > last_match_) {
                // Reference-only columns outside the aligned span are outside the construct.
                if (block.type == RunType::CONSTRUCT_ONLY) {
                    AddTerminalConstructOnly(block, first_match_ == NO_BLOCK || i < first_match_);
                }
            } else {
                std::size_t next = i;
                while (blocks_[next].type != RunType::MATCH) {
                    ++next;
                }
                AddInternalGap(i, next);
                i = next - 1;
            }
        }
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

    void ExpandColumns() {
        const auto reference_length = static_cast<long long>(reference_.size());
        int last_reference = 0;
        for (const Run& run : map_.GetRuns()) {
            if (run.type != RunType::CONSTRUCT_ONLY) {
                const long long run_end =
                    static_cast<long long>(run.reference_begin) + run.length - 1;
                if (run_end > reference_length) {
                    throw std::invalid_argument(
                        "sequence map of chain " + map_.GetChain() + " reaches position " +
                        std::to_string(run_end) + " of reference '" + map_.GetReferenceId() +
                        "', which has " + std::to_string(reference_length) + " residues");
                }
                // A jump between runs is a reference-only gap the runs leave implicit;
                // spelling it out finds the deletion the same way as an explicit run.
                if (last_reference > 0) {
                    for (int p = last_reference + 1; p < run.reference_begin; ++p) {
                        columns_.push_back({p, -1});
                    }
                }
                last_reference = static_cast<int>(run_end);
            }
            for (int k = 0; k < run.length; ++k) {
                Column column;
                if (run.type != RunType::CONSTRUCT_ONLY) {
                    column.reference = run.reference_begin + k;
                }
                if (run.type != RunType::REFERENCE_ONLY) {
                    column.construct = run.construct_begin + k;
                }
                columns_.push_back(column);
            }
        }
    }

    void GroupBlocks() {
        for (std::size_t i = 0; i < columns_.size(); ++i) {
            const RunType type = columns_[i].Type();
            if (blocks_.empty() || blocks_.back().type != type) {
                blocks_.push_back({type, i, i + 1});
            } else {
                blocks_.back().end = i + 1;
            }
            if (type == RunType::MATCH) {
                last_match_ = blocks_.size() - 1;
                if (first_match_ == NO_BLOCK) {
                    first_match_ = last_match_;
                }
            }
        }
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

    /// The block split into maximal pieces whose observed residues increase in residue order
    /// (spec: number, then insertion code, blank first). Author numbering need not increase
    /// along a chain, and one range over a decrease would run backwards. An unobserved column
    /// stays in the piece in progress, so leading ones join the first piece.
    std::vector<Piece> Pieces(const Block& block) const {
        std::vector<Piece> pieces{{block.begin, block.end}};
        for (std::size_t i = block.begin; i < block.end; ++i) {
            if (!ObservedAt(columns_[i].construct)) {
                continue;
            }
            const ResidueKey& key = ResidueAt(columns_[i].construct).key;
            if (pieces.back().last != nullptr && !follows(*pieces.back().last, key)) {
                pieces.back().end = i;
                pieces.push_back({i, block.end});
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
        const int first = columns_[piece.begin].construct;
        const int last = columns_[piece.end - 1].construct;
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
        for (const Piece& piece : Pieces(block)) {
            std::optional<Target> subject = PieceSubject(piece);
            if (!subject) {
                continue;
            }
            SegmentAnnotation segment;
            segment.SetSegmentType(SEGMENT_REFERENCE);
            segment.AddTarget(std::move(*subject));
            segment.SetSourceReference(map_.GetReferenceId());
            segment.SetSourceRange(columns_[piece.begin].reference,
                                   columns_[piece.end - 1].reference);
            Finish(segment);
        }
    }

    void AddSubstitutions(const Block& block) {
        for (std::size_t i = block.begin; i < block.end; ++i) {
            const Column& column = columns_[i];
            const ConstructResidue& residue = ResidueAt(column.construct);
            const char reference = ReferenceAt(column.reference);
            // X is an unknown residue on either side, so the column says nothing about a
            // difference: sequence_map_from_pairs gives X to a residue whose name has no known
            // code, and a reference may hold X where its residue is unknown.
            if (residue.code == reference || residue.code == 'X' || reference == 'X') {
                continue;
            }
            VariantAnnotation variant;
            variant.SetVariantType(VARIANT_SUBSTITUTION);
            variant.SetReferenceResidues(std::string(1, reference));
            variant.SetObservedResidues(std::string(1, residue.code));
            variant.AddTarget(RangeOn(map_.GetReferenceId(), column.reference, column.reference));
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

    /// The non-MATCH blocks [first_block, end_block) between two MATCH blocks.
    void AddInternalGap(std::size_t first_block, std::size_t end_block) {
        const int after_reference = columns_[blocks_[first_block - 1].end - 1].reference;
        const int before_construct = columns_[blocks_[first_block - 1].end - 1].construct;
        const int next_construct = columns_[blocks_[end_block].begin].construct;
        int reference_begin = 0;
        int reference_end = -1;
        for (std::size_t b = first_block; b < end_block; ++b) {
            if (blocks_[b].type == RunType::REFERENCE_ONLY) {
                reference_end = columns_[blocks_[b].end - 1].reference;
                reference_begin =
                    reference_begin == 0 ? columns_[blocks_[b].begin].reference : reference_begin;
            }
        }
        const bool has_reference = reference_begin != 0;
        const bool has_construct = next_construct - before_construct > 1;
        if (has_reference && has_construct) {
            AddVariant(VARIANT_DELINS, reference_begin, reference_end, before_construct + 1,
                       next_construct - 1);
        } else if (has_reference) {
            AddVariant(VARIANT_DELETION, reference_begin, reference_end, before_construct + 1,
                       before_construct);
        } else {
            AddVariant(VARIANT_INSERTION, after_reference + 1, after_reference,
                       before_construct + 1, next_construct - 1);
        }
    }

    void AddTerminalConstructOnly(const Block& block, bool leading) {
        const int first = columns_[block.begin].construct;
        const int last = columns_[block.end - 1].construct;
        bool all_tags = true;
        for (int position = first; position <= last; ++position) {
            all_tags = all_tags && ResidueAt(position).expression_tag;
        }
        if (all_tags) {
            for (const Piece& piece : Pieces(block)) {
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
        int after = 0;
        if (leading) {
            after =
                first_match_ == NO_BLOCK ? 0 : columns_[blocks_[first_match_].begin].reference - 1;
        } else {
            after = columns_[blocks_[last_match_].end - 1].reference;
        }
        AddVariant(VARIANT_INSERTION, after + 1, after, first, last);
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
    std::vector<Column> columns_;
    std::vector<Block> blocks_;
    std::size_t first_match_ = NO_BLOCK;
    std::size_t last_match_ = NO_BLOCK;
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
