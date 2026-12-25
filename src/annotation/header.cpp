#include "vallis/chem/annotation/header.h"

#include "construct.h"
#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/kinds.h"
#include "vallis/chem/annotation/sequence.h"
#include "vallis/chem/detail/sequence/residue_codes.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

#include <oechem.h>

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

using vallis::chem::detail::sequence::nucleotide_code;
using vallis::chem::detail::sequence::one_letter_code;

namespace {

namespace structure = vallis::chem::io::structure;

constexpr const char* FUSION_TAG = "fusion";

char blank_code(char insertion_code) { return normalize_insertion_code(insertion_code); }

ResidueKey key_of(const structure::ResidueId& id) {
    return ResidueKey{id.chain, id.seq_num, blank_code(id.icode), id.name, ""};
}

AtomKey atom_of(const structure::ConnPartner& partner) {
    // An alternate location is kept as read, as the molecule's atom keys keep it; only a missing
    // one becomes blank.
    const char alt_loc = partner.alt_loc == '\0' ? ' ' : partner.alt_loc;
    return AtomKey{key_of(partner.res), partner.atom, alt_loc};
}

std::pair<int, int> order_of(const structure::ResidueId& id) {
    return residue_order(id.seq_num, blank_code(id.icode));
}

/// False for a range whose end comes before its begin, which no residue range target allows.
bool ordered(const structure::ResidueId& begin, const structure::ResidueId& end) {
    return !(order_of(end) < order_of(begin));
}

/// ``<database>:<accession>``, with wwPDB's ``UNP`` written as ``UniProtKB`` to match the
/// reference ids UniProtKB entries get; empty without an accession.
std::string source_reference(const std::string& db_name, const std::string& accession) {
    if (accession.empty()) {
        return "";
    }
    if (db_name.empty()) {
        return accession;
    }
    return (db_name == "UNP" ? std::string("UniProtKB") : db_name) + ":" + accession;
}

/// True for a symmetry operator that leaves a partner in the asymmetric unit. io reads
/// ``1_555`` from mmCIF and ``1555`` from PDB both as ``1555``; a partner may also give none.
bool identity_symmetry(const std::string& symmetry) {
    return symmetry.empty() || symmetry == "1555" || symmetry == "1_555" || symmetry == "." ||
           symmetry == "?";
}

/// True when ``text`` contains the upper-case ``upper`` ignoring case.
bool contains_ignoring_case(std::string_view text, std::string_view upper) {
    for (std::size_t i = 0; i + upper.size() <= text.size(); ++i) {
        if (equals_ignoring_case(text.substr(i, upper.size()), upper)) {
            return true;
        }
    }
    return false;
}

/// True when two observed residues have equal keys. A structure can hold such a pair: residues
/// ``10A`` and ``10a`` of one chain are two residues to the reader and one key.
bool shares_residue_key(const std::vector<ConstructResidue>& residues) {
    std::set<ResidueKey> keys;
    return std::any_of(residues.begin(), residues.end(), [&keys](const ConstructResidue& residue) {
        return residue.observed && !keys.insert(residue.key).second;
    });
}

/// What one header implies, collected before anything touches the set.
struct Staged {
    std::vector<ReferenceSequence> references;
    std::vector<SequenceMap> maps;
    std::map<std::string, std::size_t> map_of_chain; ///< Index into maps of each chain's map.
    std::vector<Annotation> annotations;
};

class HeaderReader {
public:
    HeaderReader(const OEChem::OEMolBase& mol, const structure::Structure& header)
        : mol_(mol), header_(header), parents_(modres_parents(header)) {
        provenance_.source = OEChem::OEHasMMCIFData(mol) ? "mmCIF" : "PDB";
        provenance_.record_id =
            header.meta.id_code.empty() ? header.meta.entry_id : header.meta.id_code;
    }

    Staged Read() {
        AddEntities();
        AddDbrefs();
        AddSeqadvs();
        AddMissingResidues();
        AddMissingAtoms();
        AddSecondaryStructure();
        AddConnections();
        AddModres();
        AddSites();
        AddCispeps();
        return std::move(staged_);
    }

private:
    void Finish(Annotation& annotation) {
        annotation.SetProvenance(provenance_);
        annotation.Validate();
        staged_.annotations.push_back(std::move(annotation));
    }

    char LetterOf(const std::string& residue_name) const {
        return one_letter_code(residue_name, parents_);
    }

    /// The one-letter code of a residue of a chain: a nucleotide code in a nucleic-acid strand.
    char LetterOf(const std::string& residue_name, const std::string& chain) const {
        return nucleic_strands_.count(chain) > 0 ? nucleotide_code(residue_name, parents_)
                                                 : LetterOf(residue_name);
    }

    /// True for an entity of nucleotides: its polymer type names them or, with no polymer type
    /// (PDB-format records), most of its residues are nucleotides and not amino acids. A
    /// majority rather than every residue, so one modified base without MODRES (code X either
    /// way) does not send a DNA entity down the peptide path.
    bool IsNucleicAcid(const structure::Entity& entity) const {
        if (!entity.polymer_type.empty()) {
            return entity.polymer_type.find("nucleotide") != std::string::npos;
        }
        const auto nucleotides = std::count_if(
            entity.sequence.begin(), entity.sequence.end(), [this](const std::string& name) {
                return nucleotide_code(name, parents_) != 'X' && LetterOf(name) == 'X';
            });
        return 2 * static_cast<std::size_t>(nucleotides) > entity.sequence.size();
    }

    void AddEntities() {
        for (const structure::Entity& entity : header_.entities) {
            if (entity.type != "polymer" || entity.sequence.empty()) {
                continue;
            }
            const bool nucleic = IsNucleicAcid(entity);
            ReferenceSequence reference;
            reference.id = "entity:" + entity.id;
            for (const std::string& name : entity.sequence) {
                reference.sequence.push_back(nucleic ? nucleotide_code(name, parents_)
                                                     : LetterOf(name));
            }
            reference.description = entity.description;
            reference.provenance = provenance_;
            for (const std::string& strand : entity.strand_ids) {
                if (nucleic) {
                    nucleic_strands_.insert(strand);
                    AddNucleicAcidMap(entity, reference, strand);
                } else if (is_polypeptide_entity(entity)) {
                    AddEntityMap(entity, reference.id, strand);
                }
            }
            staged_.references.push_back(std::move(reference));
        }
    }

    /// A construct from the entity places each observed residue at its entity position, so the
    /// map is one MATCH run over the whole construct.
    void AddEntityMap(const structure::Entity& entity, const std::string& reference_id,
                      const std::string& strand) {
        Construct construct;
        try {
            construct = build_construct(mol_, strand, "", header_);
        } catch (const std::invalid_argument&) {
            // A strand with no protein residues, or residues that cannot sit on the entity
            // sequence, has nothing a map could say.
            return;
        }
        if (!construct.from_entity || construct.entity_id != entity.id) {
            return;
        }
        StageMap(reference_id, strand, std::move(construct.residues));
    }

    /// A nucleic-acid strand's residues sit at their label_seq_id in the first model. Derived
    /// label ids (a PDB-format record) say nothing about positions, and nucleic acids get no
    /// alignment-based placement, so such a strand gets no map; nor does one with a residue no
    /// entity letter matches.
    void AddNucleicAcidMap(const structure::Entity& entity, const ReferenceSequence& reference,
                           const std::string& strand) {
        if (!header_.meta.labels_derived.empty() || header_.models.empty()) {
            return;
        }
        std::vector<ConstructResidue> residues(reference.sequence.size());
        for (std::size_t i = 0; i < residues.size(); ++i) {
            residues[i].code = reference.sequence[i];
        }
        std::vector<bool> mismatched(residues.size(), false);
        bool placed_any = false;
        for (const structure::Chain& chain : header_.models.front().chains) {
            if (chain.auth_id != strand) {
                continue;
            }
            for (const structure::Residue& residue : chain.residues) {
                if (residue.entity_id != entity.id || !residue.label_seq_id ||
                    *residue.label_seq_id < 1 ||
                    static_cast<std::size_t>(*residue.label_seq_id) > residues.size()) {
                    continue;
                }
                const auto index = static_cast<std::size_t>(*residue.label_seq_id) - 1;
                ConstructResidue& slot = residues[index];
                if (slot.observed) {
                    continue;
                }
                if (nucleotide_code(residue.name, parents_) != slot.code) {
                    // Another variant at this position (microheterogeneity) may still match.
                    mismatched[index] = true;
                    continue;
                }
                slot.observed = true;
                slot.key = ResidueKey{strand, residue.seq_num, blank_code(residue.icode),
                                      residue.name, ""};
                placed_any = true;
            }
        }
        for (std::size_t i = 0; i < residues.size(); ++i) {
            if (mismatched[i] && !residues[i].observed) {
                return;
            }
        }
        if (placed_any) {
            StageMap(reference.id, strand, std::move(residues));
        }
    }

    /// Stage a map of one MATCH run over the whole construct, unless the strand has one or two
    /// of its residues share a key, which SequenceMap refuses. Such a strand goes without a map
    /// rather than costing the entry its other annotations.
    void StageMap(const std::string& reference_id, const std::string& strand,
                  std::vector<ConstructResidue> residues) {
        if (staged_.map_of_chain.count(strand) > 0 || shares_residue_key(residues)) {
            return;
        }
        Run run;
        run.type = RunType::MATCH;
        run.reference_begin = 1;
        run.construct_begin = 1;
        run.length = static_cast<int>(residues.size());
        staged_.map_of_chain.emplace(strand, staged_.maps.size());
        staged_.maps.emplace_back(reference_id, strand, "", std::vector<Run>{run},
                                  std::move(residues));
    }

    void AddDbrefs() {
        std::map<std::string, std::set<std::string>> references_of_chain;
        for (const structure::DbRef& dbref : header_.dbrefs) {
            const std::string reference = source_reference(dbref.db_name, dbref.db_accession);
            if (!reference.empty()) {
                references_of_chain[dbref.chain].insert(reference);
            }
        }
        for (const structure::DbRef& dbref : header_.dbrefs) {
            const std::string reference = source_reference(dbref.db_name, dbref.db_accession);
            const structure::ResidueId begin{dbref.chain, dbref.seq_begin, dbref.ins_begin, ""};
            const structure::ResidueId end{dbref.chain, dbref.seq_end, dbref.ins_end, ""};
            if (reference.empty() || !ordered(begin, end)) {
                continue;
            }
            const bool fusion = references_of_chain[dbref.chain].size() >= 2;
            SegmentAnnotation segment = SegmentAnnotation::OfResidues(
                fusion ? SEGMENT_FUSION_PARTNER : SEGMENT_REFERENCE, dbref.chain, dbref.seq_begin,
                blank_code(dbref.ins_begin), dbref.seq_end, blank_code(dbref.ins_end));
            if (fusion) {
                segment.AddTag(FUSION_TAG);
            }
            segment.SetSourceReference(reference);
            segment.SetSourceRange(static_cast<int>(dbref.db_seq_begin),
                                   static_cast<int>(dbref.db_seq_end));
            Finish(segment);
        }
    }

    void AddSeqadvs() {
        for (const structure::SeqAdv& record : header_.seqadvs) {
            const std::string& text = record.conflict;
            if (equals_ignoring_case(text, "EXPRESSION TAG") ||
                equals_ignoring_case(text, "LINKER")) {
                SegmentAnnotation segment = SegmentAnnotation::OfResidues(
                    equals_ignoring_case(text, "LINKER") ? SEGMENT_LINKER : SEGMENT_EXPRESSION_TAG,
                    record.res.chain, record.res.seq_num, blank_code(record.res.icode),
                    record.res.seq_num, blank_code(record.res.icode));
                Finish(segment);
                continue;
            }
            AddVariant(record);
        }
    }

    void AddVariant(const structure::SeqAdv& record) {
        const std::string& text = record.conflict;
        const bool observed = !record.res.name.empty();
        const bool in_database = !record.db_res.empty();
        VariantAnnotation variant;
        std::string origin = ORIGIN_UNCLASSIFIED;
        if (equals_ignoring_case(text, "DELETION") || (!observed && in_database)) {
            variant.SetVariantType(VARIANT_DELETION);
        } else if (equals_ignoring_case(text, "INSERTION") || (observed && !in_database)) {
            variant.SetVariantType(VARIANT_INSERTION);
        } else {
            variant.SetVariantType(VARIANT_SUBSTITUTION);
        }
        if (equals_ignoring_case(text, "ENGINEERED MUTATION") ||
            equals_ignoring_case(text, "ENGINEERED")) {
            origin = ORIGIN_ENGINEERED;
        } else if (equals_ignoring_case(text, "CONFLICT")) {
            origin = ORIGIN_CONFLICT;
        } else if (equals_ignoring_case(text, "VARIANT")) {
            origin = ORIGIN_NATURAL;
        } else if (!equals_ignoring_case(text, "DELETION") &&
                   !equals_ignoring_case(text, "INSERTION")) {
            variant.SetProperty("conflict", Value::FromString(text));
        }
        variant.SetOrigin(origin);

        const bool insertion = variant.GetType() == VARIANT_INSERTION;
        const bool deletion = variant.GetType() == VARIANT_DELETION;
        // A side the row leaves blank is an unknown residue, X.
        variant.SetReferenceResidues(
            insertion ? "" : std::string(1, in_database ? LetterOf(record.db_res) : 'X'));
        variant.SetObservedResidues(
            deletion ? "" : std::string(1, observed ? LetterOf(record.res.name) : 'X'));

        const std::string reference = source_reference(record.db_name, record.db_accession);
        bool has_subject = false;
        if (record.db_seq && *record.db_seq >= 1 && !reference.empty()) {
            const int position = static_cast<int>(*record.db_seq);
            // An insertion sits after its database position: the empty range after it.
            Target range = insertion ? Target::ReferenceRange(reference, position + 1, position)
                                     : Target::ReferenceRange(reference, position, position);
            range.chain = record.res.chain;
            variant.AddTarget(std::move(range));
            has_subject = true;
        }
        if (observed) {
            variant.AddTarget(Target::Residue(key_of(record.res)));
            has_subject = true;
        }
        if (has_subject) {
            Finish(variant);
        }
    }

    void AddMissingResidues() {
        // Records grouped by model and chain, in order of first appearance.
        std::vector<std::vector<const structure::MissingResidue*>> groups;
        std::map<std::pair<int, std::string>, std::size_t> group_of;
        for (const structure::MissingResidue& record : header_.missing_residues) {
            const auto [found, added] =
                group_of.emplace(std::make_pair(record.model, record.res.chain), groups.size());
            if (added) {
                groups.emplace_back();
            }
            groups[found->second].push_back(&record);
        }
        // The map and author numbering can place the same gap, so both kinds of run are identified
        // by their residues, with map_positions deciding which residues are neighbours. Invariant:
        // every map run is in `listed`, and a chain's map runs are added before its first numbered
        // run, so each gap is added once, by the map where it can, whatever the record order.
        // Residues are compared, not annotations: two gaps of equal length between the same
        // observed residues have equal annotations.
        std::set<std::vector<ResidueKey>> listed;
        std::set<std::string> matched_chains;
        std::map<ResidueKey, std::size_t> map_positions;
        for (const auto& records : groups) {
            const std::string& chain = records.front()->res.chain;
            const auto map = staged_.map_of_chain.find(chain);
            if (map == staged_.map_of_chain.end() || !OfMappedModel(records.front()->model)) {
                continue;
            }
            const std::vector<ConstructResidue>& residues = staged_.maps[map->second].GetResidues();
            if (!RecordsMatchMap(residues, records)) {
                continue;
            }
            matched_chains.insert(chain);
            std::size_t next = 0;
            for (std::size_t i = 0; i < residues.size(); ++i) {
                if (!residues[i].observed) {
                    map_positions.emplace(key_of(records[next++]->res), i);
                }
            }
            for (std::vector<ResidueKey>& run : MissingRuns({}, map_positions, records)) {
                listed.insert(std::move(run));
            }
        }
        for (const auto& records : groups) {
            const int model = records.front()->model;
            const std::string& chain = records.front()->res.chain;
            if (matched_chains.erase(chain) > 0) {
                AddMissingFromMap(staged_.maps[staged_.map_of_chain.at(chain)]);
            }
            const std::vector<ResidueKey> observed = ObservedPolymer(model, chain);
            for (const std::vector<ResidueKey>& run :
                 MissingRuns(observed, map_positions, records)) {
                // The map's gaps are the mapped model's own, so its records cannot name another
                // gap there, even when they list only part of one. Another model's can.
                const bool in_map_gap =
                    OfMappedModel(model) &&
                    std::all_of(run.begin(), run.end(), [&](const ResidueKey& key) {
                        return map_positions.count(key) > 0;
                    });
                if (listed.insert(run).second && !in_map_gap) {
                    AddMissingRun(observed, run);
                }
            }
        }
    }

    /// True for records of the model whose residues the entity maps place: the first model
    /// (build_construct reads it), or no model number at all, as a single-model entry gives.
    bool OfMappedModel(int model) const {
        return model == 0 || (!header_.models.empty() && model == header_.models.front().number);
    }

    /// True when the map has residues and each record stands, in order, for the map's next
    /// unobserved position: the same letter, and an author number after the observed residue before
    /// the position and before the one after it. Where those neighbours' numbers do not increase (a
    /// fusion partner numbered from 1000 inside its host), a number past either neighbour will do.
    bool RecordsMatchMap(const std::vector<ConstructResidue>& residues,
                         const std::vector<const structure::MissingResidue*>& records) const {
        const std::size_t size = residues.size();
        if (size == 0) {
            return false;
        }
        // The nearest observed residue before and after each position.
        std::vector<const ResidueKey*> before(size, nullptr);
        std::vector<const ResidueKey*> after(size, nullptr);
        for (std::size_t i = 1; i < size; ++i) {
            before[i] = residues[i - 1].observed ? &residues[i - 1].key : before[i - 1];
        }
        for (std::size_t i = size - 1; i-- > 0;) {
            after[i] = residues[i + 1].observed ? &residues[i + 1].key : after[i + 1];
        }
        const auto order = [](const ResidueKey& key) {
            return residue_order(key.number, key.insertion_code);
        };
        std::size_t next = 0;
        for (std::size_t i = 0; i < size; ++i) {
            if (residues[i].observed) {
                continue;
            }
            if (next == records.size()) {
                return false;
            }
            const structure::ResidueId& record = records[next++]->res;
            if (LetterOf(record.name, record.chain) != residues[i].code) {
                return false;
            }
            const auto number = order_of(record);
            const bool past_before = before[i] == nullptr || order(*before[i]) < number;
            const bool short_of_after = after[i] == nullptr || number < order(*after[i]);
            const bool increasing =
                before[i] == nullptr || after[i] == nullptr || order(*before[i]) < order(*after[i]);
            if (increasing ? !(past_before && short_of_after) : !(past_before || short_of_after)) {
                return false;
            }
        }
        return next == records.size();
    }

    /// The map's unobserved runs, for records that match its unobserved positions one for one.
    /// The map knows the chain order, which author numbering need not follow (a fusion's
    /// partner is often numbered from 1000), so it places the runs exactly.
    void AddMissingFromMap(const SequenceMap& map) {
        const std::vector<ConstructResidue>& residues = map.GetResidues();
        const auto size = static_cast<int>(residues.size());
        const auto observed_at = [&](int position) {
            return residues[static_cast<std::size_t>(position - 1)].observed;
        };
        int position = 1;
        while (position <= size) {
            if (observed_at(position)) {
                ++position;
                continue;
            }
            const int first = position;
            while (position <= size && !observed_at(position)) {
                ++position;
            }
            const int last = position - 1;
            const ResidueKey* before =
                first > 1 ? &residues[static_cast<std::size_t>(first - 2)].key : nullptr;
            const ResidueKey* after =
                last < size ? &residues[static_cast<std::size_t>(last)].key : nullptr;
            const char* segment_position = SEGMENT_INTERNAL;
            if (first == 1) {
                segment_position = SEGMENT_N_TERMINAL;
            } else if (last == size) {
                segment_position = SEGMENT_C_TERMINAL;
            }
            MissingAnnotation missing =
                MissingAnnotation::Residues(segment_position, last - first + 1, before, after);
            Target range = Target::ReferenceRange(map.GetReferenceId(), first, last);
            range.chain = map.GetChain();
            missing.AddTarget(std::move(range));
            Finish(missing);
        }
    }

    /// The observed polymer residues of a chain in the model the records name (the first model
    /// when there is no such model), in residue order of the file.
    std::vector<ResidueKey> ObservedPolymer(int model_number, const std::string& chain) const {
        std::vector<ResidueKey> keys;
        if (header_.models.empty()) {
            return keys;
        }
        const structure::Model* model = &header_.models.front();
        for (const structure::Model& candidate : header_.models) {
            if (candidate.number == model_number) {
                model = &candidate;
            }
        }
        std::set<std::string> polymer_entities;
        for (const structure::Entity& entity : header_.entities) {
            if (entity.type == "polymer") {
                polymer_entities.insert(entity.id);
            }
        }
        for (const structure::Chain& model_chain : model->chains) {
            if (model_chain.auth_id != chain) {
                continue;
            }
            for (const structure::Residue& residue : model_chain.residues) {
                const bool polymer = residue.entity_id.empty()
                                         ? !residue.het
                                         : polymer_entities.count(residue.entity_id) > 0;
                if (polymer) {
                    keys.push_back(ResidueKey{chain, residue.seq_num, blank_code(residue.icode),
                                              residue.name, ""});
                }
            }
        }
        return keys;
    }

    /// The records split into runs of neighbouring residues, each position counted once: one listed
    /// under two residue names (microheterogeneity) is still one missing residue. Two residues with
    /// map positions are neighbours when those are adjacent, any others when their author numbers
    /// follow one another with no observed residue between.
    static std::vector<std::vector<ResidueKey>> MissingRuns(
        const std::vector<ResidueKey>& observed,
        const std::map<ResidueKey, std::size_t>& map_positions,
        const std::vector<const structure::MissingResidue*>& records) {
        std::set<std::pair<int, int>> observed_orders;
        for (const ResidueKey& key : observed) {
            observed_orders.insert(residue_order(key.number, key.insertion_code));
        }
        const auto follows = [&](const ResidueKey& previous, const ResidueKey& next) {
            const auto previous_position = map_positions.find(previous);
            const auto next_position = map_positions.find(next);
            if (previous_position != map_positions.end() && next_position != map_positions.end()) {
                return next_position->second == previous_position->second + 1;
            }
            const auto from = residue_order(previous.number, previous.insertion_code);
            const auto to = residue_order(next.number, next.insertion_code);
            const bool next_number =
                next.number == previous.number || next.number == previous.number + 1;
            const auto between = observed_orders.upper_bound(from);
            return next_number && from < to &&
                   (between == observed_orders.end() || !(*between < to));
        };
        std::vector<std::vector<ResidueKey>> runs;
        std::set<ResidueKey> counted;
        for (const structure::MissingResidue* record : records) {
            ResidueKey key = key_of(record->res);
            // ResidueKey compares the insertion code but not the name.
            if (!counted.insert(key).second) {
                continue;
            }
            if (runs.empty() || !follows(runs.back().back(), key)) {
                runs.emplace_back();
            }
            runs.back().push_back(std::move(key));
        }
        return runs;
    }

    /// A numbered run, anchored in the one gap between observed residues that encloses it. When
    /// author numbering is not monotonic several gaps may enclose a run; it then gets no anchors
    /// and is called internal.
    void AddMissingRun(const std::vector<ResidueKey>& observed,
                       const std::vector<ResidueKey>& run) {
        const auto first = residue_order(run.front().number, run.front().insertion_code);
        const auto last = residue_order(run.back().number, run.back().insertion_code);
        const std::size_t count = observed.size();
        const auto order = [&](std::size_t i) {
            return residue_order(observed[i].number, observed[i].insertion_code);
        };
        std::vector<std::size_t> enclosing;
        for (std::size_t gap = 0; gap <= count; ++gap) {
            if ((gap == 0 || order(gap - 1) < first) && (gap == count || last < order(gap))) {
                enclosing.push_back(gap);
            }
        }
        const char* segment_position = SEGMENT_INTERNAL;
        const ResidueKey* before = nullptr;
        const ResidueKey* after = nullptr;
        if (enclosing.size() == 1) {
            const std::size_t gap = enclosing.front();
            before = gap > 0 ? &observed[gap - 1] : nullptr;
            after = gap < count ? &observed[gap] : nullptr;
            if (gap == 0) {
                segment_position = SEGMENT_N_TERMINAL;
            } else if (gap == count) {
                segment_position = SEGMENT_C_TERMINAL;
            }
        }
        MissingAnnotation missing = MissingAnnotation::Residues(
            segment_position, static_cast<int>(run.size()), before, after);
        Finish(missing);
    }

    void AddMissingAtoms() {
        // Each model of a multi-model entry lists its residues' missing atoms, mostly the same
        // ones; a residue whose same atoms are already staged is not added again. The name is
        // compared too, which ResidueKey leaves out: two residues may share a position.
        std::set<std::tuple<ResidueKey, std::string, std::set<std::string>>> staged;
        for (const structure::MissingAtoms& record : header_.missing_atoms) {
            if (record.atoms.empty()) {
                continue;
            }
            const ResidueKey key = key_of(record.res);
            const std::set<std::string> atoms(record.atoms.begin(), record.atoms.end());
            if (!staged.emplace(key, key.name, atoms).second) {
                continue;
            }
            MissingAnnotation missing = MissingAnnotation::Atoms(key, record.atoms);
            Finish(missing);
        }
    }

    void AddRegion(const char* region_type, const structure::ResidueId& begin,
                   const structure::ResidueId& end) {
        if (!ordered(begin, end)) {
            return;
        }
        RegionAnnotation region = RegionAnnotation::OfResidues(
            region_type, begin.chain, begin.seq_num, blank_code(begin.icode), end.seq_num,
            blank_code(end.icode));
        Finish(region);
    }

    void AddSecondaryStructure() {
        for (const structure::Helix& helix : header_.helices) {
            AddRegion(REGION_HELIX, helix.begin, helix.end);
        }
        for (const structure::Sheet& sheet : header_.sheets) {
            for (const structure::Strand& strand : sheet.strands) {
                AddRegion(REGION_STRAND, strand.begin, strand.end);
            }
        }
    }

    /// The atoms of the molecule that carry an alternate location, by key.
    std::set<AtomKey> AlternateLocationAtoms() const {
        std::set<AtomKey> keys;
        for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            AtomKey key = atom_key_of(*atom);
            if (normalize_alt_loc(key.alt_loc) != ' ') {
                keys.insert(std::move(key));
            }
        }
        return keys;
    }

    void AddConnections() {
        static const std::map<std::string, const char*> TYPES = {
            {"disulf", CONNECTION_DISULFIDE},
            {"covale", CONNECTION_COVALENT},
            {"metalc", CONNECTION_METAL_COORDINATION}};
        // A record on an alternate location the molecule does not carry (the default reader keeps
        // only the first one) would never resolve, so it is left out.
        const std::set<AtomKey> alternates = AlternateLocationAtoms();
        const auto absent = [&alternates](const AtomKey& key) {
            return normalize_alt_loc(key.alt_loc) != ' ' && alternates.count(key) == 0;
        };
        for (const structure::Connection& record : header_.connections) {
            const auto type = TYPES.find(record.type);
            // A partner in a symmetry mate is not an atom of this molecule, and no target can
            // say so: it would resolve to a false bond within the asymmetric unit.
            if (type == TYPES.end() || !identity_symmetry(record.p1.symmetry) ||
                !identity_symmetry(record.p2.symmetry)) {
                continue;
            }
            const AtomKey first = atom_of(record.p1);
            const AtomKey second = atom_of(record.p2);
            if (absent(first) || absent(second)) {
                continue;
            }
            ConnectionAnnotation connection =
                ConnectionAnnotation::Between(type->second, first, second);
            if (record.distance) {
                connection.SetDistance(*record.distance);
            }
            Finish(connection);
        }
    }

    void AddModres() {
        for (const structure::ModRes& record : header_.modres) {
            SiteAnnotation site;
            site.SetSiteType(SITE_MODIFIED_RESIDUE);
            site.AddTarget(Target::Residue(key_of(record.res)));
            site.SetProperty("standard_residue", Value::FromString(record.std_res));
            Finish(site);
        }
    }

    void AddSites() {
        for (const structure::Site& record : header_.sites) {
            if (record.residues.empty()) {
                continue;
            }
            SiteAnnotation site;
            site.SetSiteType(contains_ignoring_case(record.description, "BINDING SITE FOR")
                                 ? SITE_BINDING
                                 : SITE_SITE);
            site.SetLabel(record.id);
            for (const structure::ResidueId& residue : record.residues) {
                site.AddTarget(Target::Residue(key_of(residue)));
            }
            if (!record.evidence.empty()) {
                site.SetProperty("evidence", Value::FromString(record.evidence));
            }
            if (!record.description.empty()) {
                site.SetProperty("description", Value::FromString(record.description));
            }
            Finish(site);
        }
    }

    void AddCispeps() {
        for (const structure::CisPep& record : header_.cispeps) {
            Annotation cis(KIND_CIS_PEPTIDE);
            cis.AddTarget(Target::Residue(key_of(record.pep1)));
            cis.AddTarget(Target::Residue(key_of(record.pep2)));
            cis.SetProperty("angle", Value::FromReal(record.angle));
            Finish(cis);
        }
    }

    const OEChem::OEMolBase& mol_;
    const structure::Structure& header_;
    std::map<std::string, std::string> parents_;
    Provenance provenance_;
    Staged staged_;
    std::set<std::string> nucleic_strands_; ///< Strands of nucleic-acid entities.
};

} // namespace

std::vector<std::string> annotate_from_header(const OEChem::OEMolBase& mol, AnnotationSet& set) {
    const structure::Structure header = structure::from_oemol(mol);
    if (header.meta.headerless) {
        return {};
    }
    Staged staged = HeaderReader(mol, header).Read();
    // All or none, so a conflicting reference or map, or a late add failure, leaves the set
    // unchanged.
    return detail::AnnotationSetAccess::AddAll(
        set, std::move(staged.references), std::move(staged.maps), std::move(staged.annotations));
}

} // namespace vallis::chem::annotation
