#include "construct.h"

#include "residue_codes.h"
#include "vallis/chem/MolIO/structure/oemol_bridge.h"

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace Vallis::MolAnnotation {

namespace {

namespace structure = Vallis::MolIO::structure;

constexpr const char* EXPRESSION_TAG_CONFLICT = "EXPRESSION TAG";

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

std::map<std::string, std::string> modres_parents(const structure::Structure& header) {
    std::map<std::string, std::string> parents;
    for (const structure::ModRes& record : header.modres) {
        if (!record.res.name.empty() && !record.std_res.empty()) {
            parents.emplace(record.res.name, record.std_res);
        }
    }
    return parents;
}

const structure::Entity* find_entity(const structure::Structure& header, const std::string& chain) {
    for (const structure::Entity& entity : header.entities) {
        const bool polypeptide = entity.polymer_type.empty() ||
                                 entity.polymer_type.find("polypeptide") != std::string::npos;
        if (entity.type == "polymer" && polypeptide && !entity.sequence.empty() &&
            std::find(entity.strand_ids.begin(), entity.strand_ids.end(), chain) !=
                entity.strand_ids.end()) {
            return &entity;
        }
    }
    return nullptr;
}

/// The mmCIF reader keeps the conflict text as written (lower case in wwPDB files), the PDB
/// reader upper case.
bool is_expression_tag(const std::string& conflict) {
    const std::string tag = EXPRESSION_TAG_CONFLICT;
    return conflict.size() == tag.size() &&
           std::equal(conflict.begin(), conflict.end(), tag.begin(), [](char a, char b) {
               return std::toupper(static_cast<unsigned char>(a)) == b;
           });
}

/// Expression tags the header names in one chain, by author number and insertion code.
std::set<std::pair<int, char>> expression_tag_numbers(const structure::Structure& header,
                                                      const std::string& chain) {
    std::set<std::pair<int, char>> tags;
    for (const structure::SeqAdv& record : header.seqadvs) {
        if (is_expression_tag(record.conflict) && record.res.chain == chain) {
            tags.emplace(record.res.seq_num, record.res.icode);
        }
    }
    return tags;
}

/// Mark expression tags at unobserved positions. They have no author number, so it is
/// estimated by counting from the nearest observed neighbour; a SEQADV counts only when its
/// number falls strictly between the neighbours' numbers.
void tag_unobserved(const std::set<std::pair<int, char>>& tags, const std::vector<int>& numbers,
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
        bool above_left = true;
        bool below_right = true;
        if (has_left) {
            const int left = *std::prev(right);
            const int left_number = numbers[static_cast<std::size_t>(left)];
            estimate = left_number + (position - left);
            above_left = estimate > left_number;
        } else {
            estimate = numbers[static_cast<std::size_t>(*right)] - (*right - position);
        }
        if (has_right) {
            below_right = estimate < numbers[static_cast<std::size_t>(*right)];
        }
        residues[i].expression_tag = above_left && below_right && tags.count({estimate, ' '}) > 0;
    }
}

/// Place the observed residues of a chain and mark expression tags; false when no observed
/// residue could be placed at a position of the entity sequence.
bool place_residues(const structure::Structure& header, const structure::Entity& entity,
                    const std::string& chain, const std::string& component,
                    std::vector<ConstructResidue>& residues) {
    const auto tags = expression_tag_numbers(header, chain);
    std::vector<int> numbers(residues.size(), 0);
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
                ConstructResidue& slot = residues[static_cast<std::size_t>(position) - 1];
                slot.observed = true;
                slot.key =
                    ResidueKey{chain, residue.seq_num, residue.icode, residue.name, component};
                slot.expression_tag = tags.count({residue.seq_num, residue.icode}) > 0;
                numbers[static_cast<std::size_t>(position) - 1] = residue.seq_num;
                placed_any = true;
            }
        }
    }
    if (placed_any) {
        tag_unobserved(tags, numbers, residues);
    }
    return placed_any;
}

Construct observed_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                             const std::string& component,
                             const std::map<std::string, std::string>& parents) {
    Construct construct;
    std::set<std::pair<int, char>> seen;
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
        const char letter = one_letter_code(name, parents);
        if (letter == 'X' && !OEBio::OEIsStandardProteinResidue(residue)) {
            continue;
        }
        if (!seen.emplace(residue.GetResidueNumber(), insertion).second) {
            continue;
        }
        ConstructResidue slot;
        slot.code = letter;
        slot.observed = true;
        slot.key = ResidueKey{chain, residue.GetResidueNumber(), insertion, name, component};
        construct.residues.push_back(slot);
    }
    return construct;
}

} // namespace

Construct build_construct(const OEChem::OEMolBase& mol, const std::string& chain,
                          const std::string& component) {
    const structure::Structure header = structure::from_oemol(mol);
    const auto parents = modres_parents(header);

    // Label ids derived for a molecule that had none (a PDB-format record) number the observed
    // residues from 1, so they say nothing about positions in the entity sequence.
    const structure::Entity* entity =
        header.meta.labels_derived.empty() ? find_entity(header, chain) : nullptr;
    if (entity != nullptr) {
        Construct construct;
        construct.entity_id = entity->id;
        construct.from_entity = true;
        for (const std::string& name : entity->sequence) {
            ConstructResidue slot;
            slot.code = one_letter_code(name, parents);
            construct.residues.push_back(slot);
        }
        // An entity none of whose residues the chain holds falls back to the observed residues.
        if (place_residues(header, *entity, chain, component, construct.residues)) {
            return construct;
        }
    }

    Construct construct = observed_construct(mol, chain, component, parents);
    if (construct.residues.empty()) {
        throw std::invalid_argument("chain '" + chain + "' has no protein residues");
    }
    return construct;
}

} // namespace Vallis::MolAnnotation
