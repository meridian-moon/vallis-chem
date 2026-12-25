#include "construct.h"

#include "align_runs.h"
#include "vallis/chem/detail/sequence/residue_codes.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

using vallis::chem::detail::sequence::one_letter_code;

namespace {

namespace structure = vallis::chem::io::structure;

constexpr const char* EXPRESSION_TAG_CONFLICT = "EXPRESSION TAG";

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

const structure::Entity* find_entity(const structure::Structure& header, const std::string& chain) {
    for (const structure::Entity& entity : header.entities) {
        if (is_polypeptide_entity(entity) &&
            std::find(entity.strand_ids.begin(), entity.strand_ids.end(), chain) !=
                entity.strand_ids.end()) {
            return &entity;
        }
    }
    return nullptr;
}

bool is_expression_tag(const std::string& conflict) {
    return equals_ignoring_case(conflict, EXPRESSION_TAG_CONFLICT);
}

/// Author number and normalised insertion code of each expression tag of a chain.
using TagNumbers = std::set<std::pair<int, char>>;

/// Expression tags the header names in one chain. Insertion codes are normalised as ResidueKey
/// compares them, so a lower-case or missing SEQADV code still finds its residue.
TagNumbers expression_tag_numbers(const structure::Structure& header, const std::string& chain) {
    TagNumbers tags;
    for (const structure::SeqAdv& record : header.seqadvs) {
        if (is_expression_tag(record.conflict) && record.res.chain == chain) {
            tags.emplace(record.res.seq_num, normalize_insertion_code(record.res.icode));
        }
    }
    return tags;
}

bool is_tagged(const TagNumbers& tags, int number, char insertion_code) {
    return tags.count({number, normalize_insertion_code(insertion_code)}) > 0;
}

/// Mark expression tags at unobserved positions. They have no author number, so it is
/// estimated by counting from the nearest observed neighbour. A run between two observed
/// residues gets numbers only when the neighbours' numbers leave exactly the run's length
/// between them; a numbering jump or reset there says nothing about which numbers the run holds.
void tag_unobserved(const TagNumbers& tags, const std::vector<int>& numbers,
                    std::vector<ConstructResidue>& residues) {
    std::vector<int> observed_positions;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        if (residues[i].observed) {
            observed_positions.push_back(static_cast<int>(i));
        }
    }
    for (std::size_t i = 0; i < residues.size(); ++i) {
        if (residues[i].observed) {
            continue;
        }
        const int position = static_cast<int>(i);
        const auto right =
            std::upper_bound(observed_positions.begin(), observed_positions.end(), position);
        const bool has_right = right != observed_positions.end();
        const bool has_left = right != observed_positions.begin();
        int estimate = 0;
        if (has_left) {
            const int left = *std::prev(right);
            const int left_number = numbers[static_cast<std::size_t>(left)];
            if (has_right) {
                const long long number_span =
                    static_cast<long long>(numbers[static_cast<std::size_t>(*right)]) - left_number;
                if (number_span != *right - left) {
                    residues[i].expression_tag = false;
                    continue;
                }
            }
            estimate = left_number + (position - left);
        } else {
            estimate = numbers[static_cast<std::size_t>(*right)] - (*right - position);
        }
        residues[i].expression_tag = is_tagged(tags, estimate, ' ');
    }
}

/// True when a residue's atoms include the backbone N, CA and C, which marks an amino acid
/// whose name gives no code.
bool has_backbone(const std::set<std::string>& atom_names) {
    return atom_names.count("N") > 0 && atom_names.count("CA") > 0 && atom_names.count("C") > 0;
}

/// One author position (number, insertion code) of a chain's observed polymer: its residue-name
/// variants in residue order, more than one under microheterogeneity.
using ObservedPosition = std::vector<ConstructResidue>;

/// The chain's observed protein polymer positions in residue order (first atom). A residue
/// belongs to the polymer when its name gives a one-letter code or OEBio calls it a standard
/// protein residue. A residue known only by its N, CA and C backbone atoms stays in the chain as
/// X when the entity sequence names it or, without an entity, when it is peptide-bonded to a
/// polymer residue. PDB files often put cofactors and free amino acids (SAM, SAH) under the
/// protein's chain id, and those carry atoms named N, CA and C too; requiring the entity name or a
/// peptide bond leaves them out with the waters and other ligands.
std::vector<ObservedPosition> observed_positions(const OEChem::OEMolBase& mol,
                                                 const std::string& chain,
                                                 const std::string& component,
                                                 const std::map<std::string, std::string>& parents,
                                                 const structure::Entity* entity) {
    struct Candidate {
        int number = 0;
        char insertion = ' ';
        std::string name;
        bool standard = false;
        std::set<std::string> atom_names;
        const OEChem::OEAtomBase* n_atom = nullptr;
        const OEChem::OEAtomBase* c_atom = nullptr;
    };
    std::vector<Candidate> candidates;
    std::map<std::tuple<int, char, std::string>, std::size_t> index;
    std::map<unsigned int, std::size_t> candidate_of_atom;
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (!OEChem::OEHasResidue(atom)) {
            continue;
        }
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
        if (trimmed(residue.GetExtChainID()) != chain) {
            continue;
        }
        const char insertion = residue.GetInsertCode() == '\0' ? ' ' : residue.GetInsertCode();
        const std::string name = trimmed(residue.GetName());
        const auto [found, added] = index.emplace(
            std::make_tuple(residue.GetResidueNumber(), insertion, name), candidates.size());
        if (added) {
            Candidate candidate;
            candidate.number = residue.GetResidueNumber();
            candidate.insertion = insertion;
            candidate.name = name;
            candidate.standard = OEBio::OEIsStandardProteinResidue(residue);
            candidates.push_back(candidate);
        }
        Candidate& candidate = candidates[found->second];
        const std::string atom_name = trimmed(atom->GetName());
        candidate.atom_names.insert(atom_name);
        if (atom_name == "N" && candidate.n_atom == nullptr) {
            candidate.n_atom = &*atom;
        } else if (atom_name == "C" && candidate.c_atom == nullptr) {
            candidate.c_atom = &*atom;
        }
        candidate_of_atom.emplace(atom->GetIdx(), found->second);
    }

    std::vector<char> letters(candidates.size(), 'X');
    std::vector<bool> polymer(candidates.size(), false);
    std::vector<std::size_t> backbone_only;
    std::set<std::string> entity_names;
    if (entity != nullptr) {
        entity_names.insert(entity->sequence.begin(), entity->sequence.end());
    }
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const Candidate& candidate = candidates[i];
        letters[i] = one_letter_code(candidate.name, parents);
        if (letters[i] != 'X' || candidate.standard) {
            polymer[i] = true;
        } else if (has_backbone(candidate.atom_names)) {
            if (entity == nullptr) {
                backbone_only.push_back(i);
            } else {
                polymer[i] = entity_names.count(candidate.name) > 0;
            }
        }
    }

    // True when the atom is bonded to an atom of the given name in another polymer residue.
    const auto links_polymer = [&](const OEChem::OEAtomBase* atom, std::size_t self,
                                   const char* partner) {
        if (atom == nullptr) {
            return false;
        }
        for (OESystem::OEIter<const OEChem::OEAtomBase> other = atom->GetAtoms(); other; ++other) {
            const auto owner = candidate_of_atom.find(other->GetIdx());
            if (owner != candidate_of_atom.end() && owner->second != self &&
                polymer[owner->second] && trimmed(other->GetName()) == partner) {
                return true;
            }
        }
        return false;
    };
    // Without an entity, a backbone-only residue joins the polymer through a peptide bond (its N
    // to a C, or its C to an N) with a polymer residue; repeat so runs of such residues join too.
    for (bool grew = true; grew;) {
        grew = false;
        for (const std::size_t i : backbone_only) {
            if (!polymer[i] && (links_polymer(candidates[i].n_atom, i, "C") ||
                                links_polymer(candidates[i].c_atom, i, "N"))) {
                polymer[i] = true;
                grew = true;
            }
        }
    }

    std::vector<ObservedPosition> positions;
    std::map<std::pair<int, char>, std::size_t> position_of;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const Candidate& candidate = candidates[i];
        if (!polymer[i]) {
            continue;
        }
        ConstructResidue slot;
        slot.code = letters[i];
        slot.observed = true;
        slot.key =
            ResidueKey{chain, candidate.number, candidate.insertion, candidate.name, component};
        const auto [found, added] = position_of.emplace(
            std::make_pair(candidate.number, candidate.insertion), positions.size());
        if (added) {
            positions.emplace_back();
        }
        positions[found->second].push_back(slot);
    }
    return positions;
}

/// The chain's observed residues, one per author position: the first variant stands for it.
Construct observed_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                             const std::string& component,
                             const std::map<std::string, std::string>& parents,
                             const structure::Entity* entity) {
    Construct construct;
    for (const ObservedPosition& variants :
         observed_positions(mol, chain, component, parents, entity)) {
        construct.residues.push_back(variants.front());
    }
    return construct;
}

/// True when a residue can sit at an entity position: the same one-letter code and, for X, the
/// same name. A code-less residue (a ligand with backbone atoms that the entity lists somewhere)
/// would otherwise fit every X position, an UNK among them.
bool fits_position(char code, const std::string& name, char entity_code,
                   const std::string& entity_name) {
    return code == entity_code && (code != 'X' || name == entity_name);
}

/// The first variant that fits the entity position; nullptr when none does.
const ConstructResidue* variant_fitting(const ObservedPosition& variants, char entity_code,
                                        const std::string& entity_name) {
    const auto found =
        std::find_if(variants.begin(), variants.end(), [&](const ConstructResidue& v) {
            return fits_position(v.code, v.key.name, entity_code, entity_name);
        });
    return found == variants.end() ? nullptr : &*found;
}

using ResidueOrder = std::pair<int, int>; // as returned by residue_order

std::string mismatch_message(const std::string& chain) {
    return "chain '" + chain + "' residues do not match its entity sequence";
}

/// The letters of the REMARK 465 residues each gap holds: entry b lists, in (author number,
/// insertion code) order, the unobserved residues between observed residues b - 1 and b
/// (entry 0 before the first, the last entry after the last). Only records of the chain's first
/// model with records are read, and a record counts only when exactly one gap encloses it: a
/// numbering reset can make several pairs of observed neighbours enclose a number, and a record
/// naming an observed residue contradicts it.
std::vector<std::string> recorded_gaps(const structure::Structure& header, const std::string& chain,
                                       const std::vector<ObservedPosition>& observed,
                                       const std::map<std::string, std::string>& parents) {
    const std::size_t count = observed.size();
    std::vector<ResidueOrder> orders;
    orders.reserve(count);
    for (const ObservedPosition& variants : observed) {
        orders.push_back(
            residue_order(variants.front().key.number, variants.front().key.insertion_code));
    }
    const std::set<ResidueOrder> observed_orders(orders.begin(), orders.end());

    std::vector<std::vector<std::pair<ResidueOrder, char>>> by_gap(count + 1);
    bool any = false;
    int first_model = 0;
    for (const structure::MissingResidue& record : header.missing_residues) {
        if (record.res.chain != chain) {
            continue;
        }
        if (!any) {
            first_model = record.model;
            any = true;
        }
        if (record.model != first_model) {
            continue;
        }
        const ResidueOrder order = residue_order(record.res.seq_num, record.res.icode);
        if (observed_orders.count(order) > 0) {
            continue;
        }
        std::vector<std::size_t> enclosing;
        for (std::size_t b = 0; b <= count; ++b) {
            const bool after_left = b == 0 || orders[b - 1] < order;
            const bool before_right = b == count || order < orders[b];
            if (after_left && before_right) {
                enclosing.push_back(b);
            }
        }
        if (enclosing.size() == 1) {
            by_gap[enclosing.front()].emplace_back(order,
                                                   one_letter_code(record.res.name, parents));
        }
    }

    std::vector<std::string> gaps(count + 1);
    for (std::size_t b = 0; b <= count; ++b) {
        std::sort(by_gap[b].begin(), by_gap[b].end());
        for (const auto& entry : by_gap[b]) {
            gaps[b].push_back(entry.second);
        }
    }
    return gaps;
}

/// True when the entity positions [begin, end) can be the gap the records name. A gap with as
/// many positions as records must carry their letters; a longer one (REMARK 465 need not list
/// every residue) must contain them in order.
bool gap_agrees(const std::string& reference, std::size_t begin, std::size_t end,
                const std::string& letters) {
    const std::size_t length = end - begin;
    if (length < letters.size()) {
        return false;
    }
    if (length == letters.size()) {
        return reference.compare(begin, length, letters) == 0;
    }
    std::size_t next = 0;
    for (std::size_t p = begin; p < end && next < letters.size(); ++p) {
        if (reference[p] == letters[next]) {
            ++next;
        }
    }
    return next == letters.size();
}

/// Place observed residues, in residue order, onto the entity sequence of a chain whose label
/// ids were derived and so say nothing about positions (a PDB-format record). Throws
/// std::invalid_argument when the residues cannot sit, in order, on identical entity letters.
///
/// The observed one-letter string is aligned to the entity with align_runs, and the
/// alignment's MATCH columns are the preferred positions. Gaps are then refined:
///
/// - (a) where REMARK 465 records of the chain say which observed neighbours a gap lies between
///   (ordered by author number and insertion code), the gap is put there, so long as its letters
///   agree with the records;
/// - (b) where no record speaks for a gap and the neighbours' author numbers imply the alignment's
///   gap length, the alignment already agrees;
/// - (c) otherwise the aligner's deterministic placement stands.
///
/// Gap sliding over repeated letters only moves which identical-letter positions are
/// unobserved, so every observed residue stays on an identical letter and in order. The search
/// is a dynamic programme over each residue's identical-letter positions that minimises first
/// the gaps that disagree with their records and then the residues moved off their aligned
/// position. When the alignment itself mismatches (a gapless mismatch can outscore two gaps),
/// the closest identical-letter placement is used instead; only a chain with no such placement
/// throws.
///
/// A position with several residue-name variants (microheterogeneity) may sit on an entity
/// letter that any of its variants carries, and takes the key of the first variant with that
/// letter. The aligner sees only the first variant's letter. An X residue sits only on an
/// entity position of the same name (fits_position).
///
/// Cost: for L observed residues with up to P candidate positions each (P is at most the entity
/// length), a gap with records compares every candidate of a residue with every candidate of
/// the one before, so the search is O(P^2 x L); a gap without records keeps a running minimum
/// and costs O(P x L). Candidates are only the identical-letter positions, which keeps P well
/// below the entity length for real sequences, so this is left as is.
void place_by_sequence(const structure::Structure& header, const std::string& chain,
                       const std::vector<ObservedPosition>& observed,
                       const std::map<std::string, std::string>& parents,
                       const std::vector<std::string>& entity_names,
                       std::vector<ConstructResidue>& residues) {
    const std::size_t total = residues.size();
    const std::size_t count = observed.size();
    if (count == 0) {
        return;
    }
    if (count > total) {
        throw std::invalid_argument(mismatch_message(chain));
    }

    std::string reference;
    for (const ConstructResidue& slot : residues) {
        reference.push_back(slot.code);
    }
    std::string codes;
    for (const ObservedPosition& variants : observed) {
        codes.push_back(variants.front().code);
    }

    // The aligned entity position of each observed residue; none for a CONSTRUCT_ONLY one.
    constexpr auto NONE = static_cast<std::size_t>(-1);
    std::vector<std::size_t> aligned(count, NONE);
    for (const Run& run : align_runs(reference, codes, AlignmentMode::SEMI_GLOBAL, 10, 1)) {
        for (int k = 0; run.type == RunType::MATCH && k < run.length; ++k) {
            aligned[static_cast<std::size_t>(run.construct_begin + k - 1)] =
                static_cast<std::size_t>(run.reference_begin + k - 1);
        }
    }
    const std::vector<std::string> gaps = recorded_gaps(header, chain, observed, parents);

    // cost = disagreeing gaps * (count + 1) + moved residues, so one gap outweighs every move.
    using Cost = long long;
    constexpr Cost UNREACHABLE = -1;
    const Cost gap_weight = static_cast<Cost>(count) + 1;
    const auto gap_cost = [&](std::size_t gap, std::size_t begin, std::size_t end) -> Cost {
        return gaps[gap].empty() || gap_agrees(reference, begin, end, gaps[gap]) ? 0 : gap_weight;
    };

    // For residue i: its candidate entity positions, the best cost of placing residues 0..i with
    // i at each candidate, and the candidate index of residue i - 1 on that best path.
    std::vector<std::vector<std::size_t>> positions(count);
    std::vector<std::vector<Cost>> best(count);
    std::vector<std::vector<std::size_t>> from(count);
    for (std::size_t i = 0; i < count; ++i) {
        for (std::size_t p = i; p + count - i <= total; ++p) {
            if (variant_fitting(observed[i], reference[p], entity_names[p]) != nullptr) {
                positions[i].push_back(p);
            }
        }
        best[i].assign(positions[i].size(), UNREACHABLE);
        from[i].assign(positions[i].size(), NONE);
        std::size_t scanned = 0;
        Cost prefix_best = UNREACHABLE;
        std::size_t prefix_from = NONE;
        for (std::size_t j = 0; j < positions[i].size(); ++j) {
            const std::size_t p = positions[i][j];
            const Cost moved = p == aligned[i] ? 0 : 1;
            if (i == 0) {
                best[i][j] = gap_cost(0, 0, p) + moved;
                continue;
            }
            if (gaps[i].empty()) {
                // Any earlier position will do, so keep a running minimum over them.
                for (; scanned < positions[i - 1].size() && positions[i - 1][scanned] < p;
                     ++scanned) {
                    const Cost cost = best[i - 1][scanned];
                    if (cost != UNREACHABLE && (prefix_best == UNREACHABLE || cost < prefix_best)) {
                        prefix_best = cost;
                        prefix_from = scanned;
                    }
                }
                if (prefix_best != UNREACHABLE) {
                    best[i][j] = prefix_best + moved;
                    from[i][j] = prefix_from;
                }
                continue;
            }
            for (std::size_t k = 0; k < positions[i - 1].size() && positions[i - 1][k] < p; ++k) {
                if (best[i - 1][k] == UNREACHABLE) {
                    continue;
                }
                const Cost cost = best[i - 1][k] + gap_cost(i, positions[i - 1][k] + 1, p) + moved;
                if (best[i][j] == UNREACHABLE || cost < best[i][j]) {
                    best[i][j] = cost;
                    from[i][j] = k;
                }
            }
        }
    }

    std::size_t last = NONE;
    Cost last_cost = UNREACHABLE;
    for (std::size_t j = 0; j < positions[count - 1].size(); ++j) {
        if (best[count - 1][j] == UNREACHABLE) {
            continue;
        }
        const Cost cost = best[count - 1][j] + gap_cost(count, positions[count - 1][j] + 1, total);
        if (last_cost == UNREACHABLE || cost < last_cost) {
            last_cost = cost;
            last = j;
        }
    }
    if (last == NONE) {
        throw std::invalid_argument(mismatch_message(chain));
    }
    for (std::size_t i = count; i-- > 0;) {
        const std::size_t p = positions[i][last];
        ConstructResidue& slot = residues[p];
        slot.observed = true;
        slot.key = variant_fitting(observed[i], slot.code, entity_names[p])->key;
        last = from[i][last];
    }
}

/// Place the observed residues of a chain by label_seq_id and mark expression tags; false when
/// no observed residue could be placed at a position of the entity sequence. A residue whose
/// letter differs from the entity's is skipped, so another variant at the same label position
/// can take it; throws std::invalid_argument when no variant at a position matches.
bool place_residues(const structure::Structure& header, const structure::Entity& entity,
                    const std::string& chain, const std::string& component,
                    const std::map<std::string, std::string>& parents,
                    std::vector<ConstructResidue>& residues) {
    const auto tags = expression_tag_numbers(header, chain);
    std::vector<int> numbers(residues.size(), 0);
    std::vector<bool> mismatched(residues.size(), false);
    bool placed_any = false;
    if (!header.models.empty()) {
        for (const structure::Chain& model_chain : header.models.front().chains) {
            if (model_chain.auth_id != chain) {
                continue;
            }
            for (const structure::Residue& residue : model_chain.residues) {
                if (residue.entity_id != entity.id || !residue.label_seq_id) {
                    continue;
                }
                const int position = *residue.label_seq_id;
                if (position < 1 || static_cast<std::size_t>(position) > residues.size() ||
                    residues[static_cast<std::size_t>(position) - 1].observed) {
                    continue;
                }
                const auto index = static_cast<std::size_t>(position) - 1;
                ConstructResidue& slot = residues[index];
                if (!fits_position(one_letter_code(residue.name, parents), residue.name, slot.code,
                                   entity.sequence[index])) {
                    // Another variant at this position (microheterogeneity) may still match.
                    mismatched[index] = true;
                    continue;
                }
                slot.observed = true;
                slot.key =
                    ResidueKey{chain, residue.seq_num, residue.icode, residue.name, component};
                slot.expression_tag = is_tagged(tags, residue.seq_num, residue.icode);
                numbers[index] = residue.seq_num;
                placed_any = true;
            }
        }
    }
    for (std::size_t i = 0; i < residues.size(); ++i) {
        if (mismatched[i] && !residues[i].observed) {
            throw std::invalid_argument(mismatch_message(chain));
        }
    }
    if (placed_any) {
        tag_unobserved(tags, numbers, residues);
    }
    return placed_any;
}

} // namespace

std::map<std::string, std::string> modres_parents(const structure::Structure& header) {
    std::map<std::string, std::string> parents;
    for (const structure::ModRes& record : header.modres) {
        if (!record.res.name.empty() && !record.std_res.empty()) {
            parents.emplace(record.res.name, record.std_res);
        }
    }
    return parents;
}

bool is_polypeptide_entity(const structure::Entity& entity) {
    const bool polypeptide =
        entity.polymer_type.empty() || entity.polymer_type.find("polypeptide") != std::string::npos;
    return entity.type == "polymer" && polypeptide && !entity.sequence.empty();
}

bool equals_ignoring_case(std::string_view text, std::string_view upper) {
    return text.size() == upper.size() &&
           std::equal(text.begin(), text.end(), upper.begin(), [](char a, char b) {
               return std::toupper(static_cast<unsigned char>(a)) == b;
           });
}

Construct build_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                          const std::string& component) {
    return build_construct(mol, chain, component, structure::from_oemol(mol));
}

Construct build_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                          const std::string& component, const structure::Structure& header) {
    const auto parents = modres_parents(header);
    const structure::Entity* entity = find_entity(header, chain);

    if (entity != nullptr) {
        Construct construct;
        construct.entity_id = entity->id;
        construct.from_entity = true;
        for (const std::string& name : entity->sequence) {
            ConstructResidue slot;
            slot.code = one_letter_code(name, parents);
            construct.residues.push_back(slot);
        }
        if (header.meta.labels_derived.empty()) {
            // An entity none of whose residues the chain holds falls back to the observed
            // residues.
            if (place_residues(header, *entity, chain, component, parents, construct.residues)) {
                return construct;
            }
        } else {
            // Derived label ids number the observed residues from 1 and say nothing about
            // positions in the entity sequence (a PDB-format record), so place them by sequence.
            const std::vector<ObservedPosition> observed =
                observed_positions(mol, chain, component, parents, entity);
            if (!observed.empty()) {
                place_by_sequence(header, chain, observed, parents, entity->sequence,
                                  construct.residues);
                const auto tags = expression_tag_numbers(header, chain);
                std::vector<int> numbers(construct.residues.size(), 0);
                for (std::size_t i = 0; i < construct.residues.size(); ++i) {
                    ConstructResidue& slot = construct.residues[i];
                    if (slot.observed) {
                        numbers[i] = slot.key.number;
                        slot.expression_tag =
                            is_tagged(tags, slot.key.number, slot.key.insertion_code);
                    }
                }
                tag_unobserved(tags, numbers, construct.residues);
                return construct;
            }
        }
    }

    Construct construct = observed_construct(mol, chain, component, parents, entity);
    if (construct.residues.empty()) {
        throw std::invalid_argument("chain '" + chain + "' has no protein residues");
    }
    return construct;
}

} // namespace vallis::chem::annotation
