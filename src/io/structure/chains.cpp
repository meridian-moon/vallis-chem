/// \file chains.cpp
/// \brief rename_chains and remove_chains of a Structure.
///
/// The records that name residues are edited by the traversal renumber_residues uses
/// (residue_edit.h). Here are the edits it is given, and what names chains without a residue:
/// entities, assemblies, components and lists of chain ids.

#include "vallis/chem/io/structure/chains.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../detail/chain_names.h"
#include "mmcif_carriers.h"
#include "mmcif_write_internal.h"
#include "pdb_format.h"
#include "residue_edit.h"
#include "structure_chains.h"

namespace vallis::chem::io::structure {

namespace {

using Names = std::map<std::string, std::string>;
using Chains = std::set<std::string>;
using CutNames = std::map<std::string, std::vector<std::string>>; ///< ChainNames::cut

/// An edit of whole chains: a residue keeps its number and goes where its chain goes.
class ChainMap : public ResidueMap {
public:
    explicit ChainMap(CutNames cut = {}) : cut_(std::move(cut)) {}
    std::vector<std::string> ChainsOfColumn(const std::string& column) const final {
        const auto longer = cut_.find(column);
        return longer == cut_.end() ? std::vector<std::string>{column} : longer->second;
    }
    std::optional<ResiduePlace> Place(const ResidueId& id) const final {
        std::optional<std::string> chain = PlaceChain(id.chain);
        if (!chain) return std::nullopt;
        return ResiduePlace{std::move(*chain), id.seq_num, id.icode};
    }

private:
    CutNames cut_;
};

class RenamedChains final : public ChainMap {
public:
    /// \p known has the chains from before.
    RenamedChains(const Names& names, ChainNames known)
        : ChainMap(std::move(known.cut)), names_(names) {
        for (const std::string& chain : known.ids) {
            if (std::optional<std::string> id = RenamedChains::PlaceChain(chain))
                ids_.insert(std::move(*id));
        }
    }
    std::optional<std::string> PlaceChain(const std::string& chain) const override {
        const auto name = names_.find(chain);
        return name == names_.end() ? chain : name->second;
    }
    bool ColumnNames(const std::string& chain) const override {
        return fits_chain_column(chain) || ids_.count(chain.substr(0, 1)) == 0;
    }

private:
    const Names& names_;
    Chains ids_; ///< every chain id after the edit
};

class RemovedChains final : public ChainMap {
public:
    RemovedChains(const Chains& chains, CutNames cut) : ChainMap(std::move(cut)), chains_(chains) {}
    std::optional<std::string> PlaceChain(const std::string& chain) const override {
        if (chains_.count(chain) != 0) return std::nullopt;
        return chain;
    }

private:
    const Chains& chains_;
};

/// Changes nothing and notes every chain it is asked for.
class ChainRecorder final : public ChainMap {
public:
    explicit ChainRecorder(Chains& chains) : chains_(chains) {}
    std::optional<std::string> PlaceChain(const std::string& chain) const override {
        chains_.insert(chain);
        return chain;
    }

private:
    Chains& chains_;
};

Structure header_of(const Structure& s) {
    Structure header;
    for_each_family(header, s, [](auto& to, const auto& from) { to = from; });
    return header;
}

/// Applies \p chains to every record that names a residue. The models must be those from before.
void edit_records(Structure& s, const ResidueMap& chains) {
    std::map<std::string, std::string> het_keys;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) {
                ResidueId id{c.auth_id, r.seq_num, r.icode, r.name};
                const std::string old_key = het_key(id);
                const std::optional<std::string> chain = chains.PlaceChain(c.auth_id);
                if (chain) id.chain = *chain;
                het_keys.emplace(old_key, chain ? het_key(id) : std::string());
            }
        }
    }
    edit_header_residues(s, chains, std::move(het_keys), observed_positions(s));
}

// --- lists of chain ids
// -------------------------------------------------------------------------

/// Applies \p chains to a list of ids, which has a blank one as ""; true when it changed.
bool edit_ids(std::vector<std::string>& ids, const ResidueMap& chains) {
    std::vector<std::string> left;
    for (const std::string& id : ids) {
        if (std::optional<std::string> to = chains.PlaceChain(id)) left.push_back(std::move(*to));
    }
    if (left == ids) return false;
    ids = std::move(left);
    return true;
}

/// Applies \p chains to the ids in \p text and joins them with \p separator; nothing when none
/// changed, so that the text can keep its layout.
std::optional<std::string> edit_listed(const std::string& text, const ResidueMap& chains,
                                       bool null_is_blank, const char* separator) {
    std::vector<std::string> ids = compnd_chain_ids(text);
    if (null_is_blank) null_to_blank(ids);
    if (!edit_ids(ids, chains)) return std::nullopt;
    return chain_list(ids, separator);
}

/// Applies \p chains to the raw value of an item that lists chain ids. One that does not change
/// keeps its layout, and one without an id left becomes a null.
void edit_raw_ids(std::string& raw, const ResidueMap& chains, bool null_is_blank) {
    if (raw_is_null(raw)) return;
    const auto ids = edit_listed(text_from_raw(raw), chains, null_is_blank, ",");
    if (ids) raw = ids->empty() ? RAW_UNKNOWN : raw_from_text(*ids);
}

/// An item of an owned category that lists author chains.
struct ChainListItem {
    const char* category;
    const char* item;
};
constexpr std::array<ChainListItem, 2> CHAIN_LISTS = {{
    {"_entity_poly", "pdbx_strand_id"},
    {"_pdbx_struct_assembly_gen", "auth_asym_id_list"},
}};

std::optional<std::size_t> column_of(const RawCategory& raw, const std::string& item) {
    for (std::size_t i = 0; i < raw.items.size(); ++i) {
        if (lower(raw.items[i]) == lower(item)) return i;
    }
    return std::nullopt;
}

/// The text of a row at \p column; empty for a null and for a column that is not there.
std::string text_at(const std::vector<std::string>& row, const std::optional<std::size_t>& column) {
    return column && *column < row.size() ? text_from_raw(row[*column]) : std::string();
}

/// Applies \p edit to each raw value of \p item that is kept beside the rows of \p category or in
/// a row kept whole.
void for_each_raw(Structure& s, const std::string& category, const std::string& item,
                  const std::function<void(std::string&)>& edit) {
    const auto filed = s.extra_items.find(category);
    if (filed != s.extra_items.end()) {
        for (auto& [key, items] : filed->second) {
            for (auto& [name, raw] : items) {
                if (lower(name) == item) edit(raw);
            }
        }
    }
    for (RawCategory& raw : s.extra_rows) {
        if (lower(raw.name) != category) continue;
        const std::optional<std::size_t> column = column_of(raw, item);
        if (!column) continue;
        for (std::vector<std::string>& row : raw.rows) {
            if (*column < row.size()) edit(row[*column]);
        }
    }
}

/// Applies \p chains to the lists of chain ids: the strands of the entities, the chains of the
/// assemblies, and the items kept beside them. \p null_is_blank is that of ChainNames.
void edit_lists(Structure& s, const ResidueMap& chains, bool null_is_blank) {
    for (Entity& e : s.entities) {
        edit_ids(e.strand_ids, chains);
        for (SpecToken& token : e.compnd) {
            if (token.first != "CHAIN") continue;
            if (auto ids = edit_listed(token.second, chains, null_is_blank, ", "))
                token.second = std::move(*ids);
        }
    }
    for (Assembly& a : s.assemblies) {
        for (AssemblyGen& gen : a.gens) edit_ids(gen.chains, chains);
    }
    for (const ChainListItem& list : CHAIN_LISTS) {
        for_each_raw(s, list.category, list.item, [&chains, null_is_blank](std::string& raw) {
            edit_raw_ids(raw, chains, null_is_blank);
        });
    }
}

/// True when a list of the entities or the assemblies has \p chain.
bool has_listed_chain(const Structure& s, const std::string& chain) {
    const auto listed = [&chain](const std::vector<std::string>& ids) {
        return std::find(ids.begin(), ids.end(), chain) != ids.end();
    };
    return std::any_of(s.entities.begin(), s.entities.end(),
                       [&listed](const Entity& e) { return listed(e.strand_ids); }) ||
           std::any_of(s.assemblies.begin(), s.assemblies.end(), [&listed](const Assembly& a) {
               return std::any_of(a.gens.begin(), a.gens.end(),
                                  [&listed](const AssemblyGen& g) { return listed(g.chains); });
           });
}

// --- sugars
// -------------------------------------------------------------------------------------

/// A residue as a row of _pdbx_branch_scheme names it: subchain, author chain, number, name.
using BranchName = std::vector<std::string>;

std::set<BranchName> branch_names(const Structure& s) {
    std::set<BranchName> out;
    if (s.models.empty()) return out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues)
            out.insert({r.label_asym_id, c.auth_id, std::to_string(r.seq_num), r.name});
    }
    return out;
}

/// Applies \p chains to the rows of _pdbx_branch_scheme, the one passed-through category that the
/// writer makes from the atoms. It finds the row of a sugar by these ids, so a row with the old
/// ones would lose the depositor's data or, in a swap, give it to another sugar. The models must be
/// those from before.
void edit_branch_scheme(Structure& s, const ResidueMap& chains) {
    const auto raw =
        std::find_if(s.extra_categories.begin(), s.extra_categories.end(),
                     [](const RawCategory& c) { return lower(c.name) == "_pdbx_branch_scheme"; });
    if (raw == s.extra_categories.end()) return;
    const std::set<BranchName> residues = branch_names(s);
    const std::optional<std::size_t> asym = column_of(*raw, "asym_id");
    struct Convention {
        std::optional<std::size_t> chain, number, name;
    };
    const std::array<Convention, 2> conventions = {
        {{column_of(*raw, "pdb_asym_id"), column_of(*raw, "pdb_seq_num"),
          column_of(*raw, "pdb_mon_id")},
         {column_of(*raw, "auth_asym_id"), column_of(*raw, "auth_seq_num"),
          column_of(*raw, "auth_mon_id")}}};
    std::vector<std::vector<std::string>> left;
    for (std::vector<std::string>& row : raw->rows) {
        bool stays = true;
        for (const Convention& c : conventions) {
            const std::string chain = text_at(row, c.chain);
            if (residues.count({text_at(row, asym), chain, text_at(row, c.number),
                                text_at(row, c.name)}) == 0) {
                continue;
            }
            const std::optional<std::string> to = chains.PlaceChain(chain);
            if (!to) {
                stays = false;
                break;
            }
            if (*to != chain && c.chain) row.at(*c.chain) = raw_from_text(*to);
        }
        if (stays) left.push_back(std::move(row));
    }
    raw->rows = std::move(left);
    if (raw->rows.empty()) s.extra_categories.erase(raw);
}

// --- removal
// ------------------------------------------------------------------------------------

/// The label_asym_ids that only residues of removed chains have.
Chains removed_subchains(const Structure& s, const ResidueMap& chains) {
    Chains gone;
    Chains left;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            Chains& ids = chains.PlaceChain(c.auth_id) ? left : gone;
            for (const Residue& r : c.residues) ids.insert(r.label_asym_id);
        }
    }
    // A chain without atoms: the sequence scheme has its ids, beside or among its rows.
    Chains gone_unobserved;
    const auto note = [&](const std::string& asym, const std::string& strand) {
        if (asym.empty() || strand.empty()) return;
        if (chains.PlaceChain(strand)) {
            left.insert(asym);
        } else {
            gone_unobserved.insert(asym);
        }
    };
    const std::string scheme = "_pdbx_poly_seq_scheme";
    const auto filed = s.extra_items.find(scheme);
    if (filed != s.extra_items.end()) {
        for (const Entity& e : s.entities) {
            for (const std::string& asym : e.subchains) {
                const std::string start = compose_key({asym, ""});
                for (auto row = filed->second.lower_bound(start);
                     row != filed->second.end() && row->first.starts_with(start); ++row) {
                    for (const auto& [item, raw] : row->second) {
                        if (lower(item) == "pdb_strand_id") note(asym, text_from_raw(raw));
                    }
                }
            }
        }
    }
    for (const RawCategory& raw : s.extra_rows) {
        if (lower(raw.name) != scheme) continue;
        const auto asym = column_of(raw, "asym_id");
        const auto strand = column_of(raw, "pdb_strand_id");
        for (const auto& row : raw.rows) note(text_at(row, asym), text_at(row, strand));
    }
    gone.insert(gone_unobserved.begin(), gone_unobserved.end());
    for (const std::string& asym : left) gone.erase(asym);
    gone.erase("");
    return gone;
}

/// Removes the rows kept whole in \p category for which \p gone(category, row) is true.
void erase_rows(
    Structure& s, const std::string& category,
    const std::function<bool(const RawCategory&, const std::vector<std::string>&)>& gone) {
    for (RawCategory& raw : s.extra_rows) {
        if (lower(raw.name) != category) continue;
        raw.rows.erase(std::remove_if(raw.rows.begin(), raw.rows.end(),
                                      [&](const auto& row) { return gone(raw, row); }),
                       raw.rows.end());
    }
}

void erase_empty_rows(std::vector<RawCategory>& categories) {
    categories.erase(std::remove_if(categories.begin(), categories.end(),
                                    [](const RawCategory& raw) { return raw.rows.empty(); }),
                     categories.end());
}

/// How many molecules of each entity the first model has: for a polymer and a sugar its subchains,
/// for the others the residues.
std::map<std::string, std::size_t> molecule_counts(const Structure& s) {
    std::map<std::string, std::size_t> out;
    if (s.models.empty()) return out;
    Chains branched_or_polymer;
    for (const Entity& e : s.entities) {
        const std::string type = lower(written_entity_type(e));
        if (type == "polymer" || type == "branched") {
            branched_or_polymer.insert(e.id);
            out[e.id] = e.subchains.size();
        }
    }
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (branched_or_polymer.count(r.entity_id) == 0) ++out[r.entity_id];
        }
    }
    return out;
}

/// Removes the residues of the chains from every model, with their bonds.
void remove_residues(Structure& s, const ResidueMap& chains) {
    for (Model& m : s.models) {
        // The place of each chain left, by its old index, as chain index and first residue.
        std::vector<std::optional<std::pair<std::size_t, std::size_t>>> places;
        std::vector<Chain> left;
        bool after_removed = false;
        for (Chain& c : m.chains) {
            if (!chains.PlaceChain(c.auth_id)) {
                places.emplace_back();
                after_removed = true;
                continue;
            }
            // Two parts of a chain with a removed one between them are one run of residues now, as
            // a reader of the atoms sees them.
            if (after_removed && !left.empty() && left.back().auth_id == c.auth_id) {
                places.emplace_back(std::pair(left.size() - 1, left.back().residues.size()));
                std::move(c.residues.begin(), c.residues.end(),
                          std::back_inserter(left.back().residues));
            } else {
                places.emplace_back(std::pair(left.size(), std::size_t{0}));
                left.push_back(std::move(c));
            }
            after_removed = false;
        }
        m.chains = std::move(left);
        const auto move = [&places](AtomRef& ref) {
            const auto& place = places.at(ref.chain);
            if (!place) return false;
            ref.chain = place->first;
            ref.residue += place->second;
            return true;
        };
        m.bonds.erase(std::remove_if(m.bonds.begin(), m.bonds.end(),
                                     [&move](Bond& b) { return !move(b.a) || !move(b.b); }),
                      m.bonds.end());
    }
}

/// Removes the entities that lost a chain or a residue and have none left, and what is kept about
/// them. \p before has the entities as they were.
void remove_entities(Structure& s, const std::vector<Entity>& before,
                     const Chains& entities_that_lost_residues) {
    Chains with_residues;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) with_residues.insert(r.entity_id);
        }
    }
    Chains gone;
    std::vector<Entity> left;
    for (std::size_t i = 0; i < s.entities.size(); ++i) {
        Entity& e = s.entities[i];
        e.compnd.erase(std::remove_if(e.compnd.begin(), e.compnd.end(),
                                      [](const SpecToken& token) {
                                          return token.first == "CHAIN" && token.second.empty();
                                      }),
                       e.compnd.end());
        const bool lost = e.strand_ids != before[i].strand_ids ||
                          e.subchains != before[i].subchains || e.compnd != before[i].compnd ||
                          entities_that_lost_residues.count(e.id) != 0;
        if (lost && e.strand_ids.empty() && with_residues.count(e.id) == 0) {
            gone.insert(e.id);
        } else {
            left.push_back(std::move(e));
        }
    }
    s.entities = std::move(left);
    if (gone.empty()) return;
    for (std::vector<RawCategory>* categories : {&s.extra_rows, &s.extra_categories}) {
        for (RawCategory& raw : *categories) {
            const auto column = column_of(raw, lower(raw.name) == "_entity" ? "id" : "entity_id");
            if (!column) continue;
            raw.rows.erase(std::remove_if(raw.rows.begin(), raw.rows.end(),
                                          [&](const std::vector<std::string>& row) {
                                              return gone.count(text_at(row, column)) != 0;
                                          }),
                           raw.rows.end());
        }
        erase_empty_rows(*categories);
    }
}

/// The key of the items kept beside a generator, and the list of label ids the writer gives it.
struct GeneratorKey {
    std::string key, asym_ids;
};

GeneratorKey generator_key(const Structure& s, const Assembly& a, const AssemblyGen& gen) {
    const std::string asym_ids = assembly_asym_ids(s, gen.chains);
    return {compose_key({a.id, oper_expression(gen.oper_ids), asym_ids}), asym_ids};
}

std::vector<std::vector<GeneratorKey>> generator_keys(const Structure& s) {
    std::vector<std::vector<GeneratorKey>> out;
    for (const Assembly& a : s.assemblies) {
        out.emplace_back();
        for (const AssemblyGen& gen : a.gens) out.back().push_back(generator_key(s, a, gen));
    }
    return out;
}

/// Removes the generators and assemblies that have no chain left, and the subchains \p gone from
/// the lists kept beside them. \p old_keys has the generators' keys from before.
void remove_assemblies(Structure& s, const std::vector<std::vector<GeneratorKey>>& old_keys,
                       const ResidueMap& chains, const Chains& gone) {
    // An id of no subchain with atoms can stand for a chain itself, as the reader takes it.
    const std::map<std::string, std::string> subchains = label_asym_chains(s);
    const auto edit = [&](std::string& raw) {
        if (raw_is_null(raw)) return;
        const std::vector<std::string> ids = compnd_chain_ids(text_from_raw(raw));
        std::vector<std::string> left;
        for (const std::string& id : ids) {
            if (gone.count(id) == 0 && (subchains.count(id) != 0 || chains.PlaceChain(id)))
                left.push_back(id);
        }
        if (left.size() == ids.size()) return;
        raw = left.empty() ? RAW_UNKNOWN : raw_from_text(chain_list(left, ","));
    };
    const std::string category = "_pdbx_struct_assembly_gen";
    for_each_raw(s, category, "asym_id_list", edit);

    std::map<std::string, std::vector<std::pair<std::string, std::string>>> filed;
    if (const auto rows = s.extra_items.find(category); rows != s.extra_items.end()) {
        filed = std::move(rows->second);
        s.extra_items.erase(rows);
    }
    Chains gone_ids;
    std::vector<Assembly> left;
    for (std::size_t i = 0; i < s.assemblies.size(); ++i) {
        Assembly& a = s.assemblies[i];
        std::vector<AssemblyGen> gens;
        for (std::size_t k = 0; k < a.gens.size(); ++k) {
            AssemblyGen& gen = a.gens[k];
            if (gen.chains.empty()) continue;
            // Two generators that differed in a removed chain only would build the same copies.
            if (std::any_of(gens.begin(), gens.end(), [&gen](const AssemblyGen& other) {
                    return other.chains == gen.chains && other.oper_ids == gen.oper_ids;
                })) {
                continue;
            }
            const auto items = filed.find(old_keys[i][k].key);
            if (items != filed.end()) {
                const GeneratorKey key = generator_key(s, a, gen);
                // As when the list is read: one that the writer makes itself is not filed.
                auto& row = items->second;
                row.erase(std::remove_if(row.begin(), row.end(),
                                         [&key](const auto& item) {
                                             return lower(item.first) == "asym_id_list" &&
                                                    text_from_raw(item.second) == key.asym_ids;
                                         }),
                          row.end());
                if (!row.empty()) s.extra_items[category].emplace(key.key, std::move(row));
            }
            gens.push_back(std::move(gen));
        }
        a.gens = std::move(gens);
        if (!old_keys[i].empty() && a.gens.empty()) {
            gone_ids.insert(a.id);
        } else {
            left.push_back(std::move(a));
        }
    }
    s.assemblies = std::move(left);

    // Assemblies of the rows kept whole, such as the sub-assemblies of a virus.
    Chains named;
    Chains lost;
    erase_rows(s, category, [&](const RawCategory& raw, const auto& row) {
        const std::string id = text_at(row, column_of(raw, "assembly_id"));
        const bool empty = text_at(row, column_of(raw, "asym_id_list")).empty();
        (empty ? lost : named).insert(id);
        return empty;
    });
    for (const Assembly& a : s.assemblies) named.insert(a.id);
    lost.insert(gone_ids.begin(), gone_ids.end());
    const auto of_lost = [&](const char* item) {
        return [&, item](const RawCategory& raw, const std::vector<std::string>& row) {
            const std::string id = text_at(row, column_of(raw, item));
            return lost.count(id) != 0 && named.count(id) == 0;
        };
    };
    erase_rows(s, "_pdbx_struct_assembly", of_lost("id"));
    erase_rows(s, "_pdbx_struct_assembly_prop", of_lost("biol_id"));
}

/// The components that a residue, a sequence or a record of HET data or of missing residues uses.
Chains used_components(const Structure& s) {
    Chains out;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) {
                out.insert(r.name);
                out.insert(r.label_comp_id);
            }
        }
    }
    for (const Entity& e : s.entities) out.insert(e.sequence.begin(), e.sequence.end());
    for (const MissingResidue& m : s.missing_residues) out.insert(m.res.name);
    for (const MissingAtoms& m : s.missing_atoms) out.insert(m.res.name);
    const auto add_key = [&out](const std::string& key) {
        out.insert(key.substr(key.rfind(' ') + 1));
    };
    for (const auto& [key, text] : s.het_text) add_key(key);
    for (const auto& [key, counts] : s.het_atom_counts) add_key(key);
    for (const PdbRecord& record : s.extra_pdb_records) {
        if (trim_tag(record.first) == "HET") out.insert(col(join_line(record), 8, 10));
    }
    return out;
}

/// Removes the ids in \p gone from \p ids.
void remove_ids(std::vector<std::string>& ids, const Chains& gone) {
    ids.erase(std::remove_if(ids.begin(), ids.end(),
                             [&gone](const std::string& id) { return gone.count(id) != 0; }),
              ids.end());
}

} // namespace

ChainNames chain_names(const Structure& s) {
    ChainNames names;
    Chains& chains = names.ids;
    const ChainRecorder recorder(chains);
    Structure header = header_of(s);
    // Only the other names tell what the column of a HET record kept verbatim stands for.
    Chains het_columns;
    for (const PdbRecord& record : s.extra_pdb_records) {
        if (const std::optional<ResidueId> residue = het_record_residue(record))
            het_columns.insert(residue->chain);
    }
    header.extra_pdb_records.clear();
    header.extra_pdb_positions.clear();
    edit_header_residues(header, recorder, {}, observed_positions(s));
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) chains.insert(c.auth_id);
    }
    if (het_columns.count("") != 0) chains.insert("");
    names.null_is_blank =
        chains.count(BLANK_CHAIN_NAME) == 0 && (chains.count("") != 0 || has_listed_chain(s, ""));
    // The lists are edited on a copy too, so that both sides agree on what they are.
    header.entities = s.entities;
    header.assemblies = s.assemblies;
    edit_lists(header, recorder, names.null_is_blank);
    for (const std::string& column : het_columns) {
        if (chains.count(column) != 0) continue;
        std::vector<std::string> longer;
        for (auto id = chains.upper_bound(column); id != chains.end() && id->starts_with(column);
             ++id) {
            longer.push_back(*id);
        }
        if (!longer.empty()) names.cut.emplace(column, std::move(longer));
    }
    for (const std::string& column : het_columns) {
        if (names.cut.count(column) == 0) chains.insert(column);
    }
    return names;
}

void read_blank_chains(Structure& s) {
    if (!has_listed_chain(s, BLANK_CHAIN_NAME) || !chain_names(s).null_is_blank) return;
    for (Entity& e : s.entities) null_to_blank(e.strand_ids);
    for (Assembly& a : s.assemblies) {
        for (AssemblyGen& gen : a.gens) null_to_blank(gen.chains);
    }
}

void check_null_name(const std::map<std::string, std::string>& changed,
                     const std::set<std::string>& known, const std::string& function) {
    if (known.count("") == 0 || changed.count("") != 0) return;
    for (const auto& [from, to] : changed) {
        if (to != BLANK_CHAIN_NAME) continue;
        std::string message = function;
        message += ": chain '";
        message += from;
        message += "' cannot be 'NULL', which COMPND and REMARK 350 call the chain without an id";
        throw std::invalid_argument(message);
    }
}

void rename_chains(Structure& s, const std::map<std::string, std::string>& names) {
    if (names.empty()) return;
    const std::string function = "io: rename_chains";
    const ChainNames known = chain_names(s);
    for (const auto& [from, to] : names)
        chem::detail::check_chain_is_known(from, known.ids, function);
    const Names changed = chem::detail::changed_chain_names(names, known.ids, function);
    check_null_name(changed, known.ids, function);
    if (changed.empty()) return;

    // The checks are done, so nothing below throws.
    const ResidueFingerprints fingerprints(s);
    const RenamedChains chains(changed, known);
    edit_branch_scheme(s, chains);
    edit_records(s, chains);
    edit_lists(s, chains, known.null_is_blank);
    for (Model& m : s.models) {
        for (Chain& c : m.chains) {
            if (std::optional<std::string> id = chains.PlaceChain(c.auth_id))
                c.auth_id = std::move(*id);
        }
    }
    fingerprints.Update(s);
}

void remove_chains(Structure& s, const std::set<std::string>& gone) {
    if (gone.empty()) return;
    const ChainNames known = chain_names(s);
    for (const std::string& chain : gone)
        chem::detail::check_chain_is_known(chain, known.ids, "io: remove_chains");

    const ResidueFingerprints fingerprints(s);
    const RemovedChains chains(gone, known.cut);
    const Chains subchains = removed_subchains(s, chains);
    const Chains old_components = used_components(s);
    const std::map<std::string, int> old_formul_numbers = derived_formul_numbers(s);
    const std::map<std::string, std::size_t> old_counts = molecule_counts(s);
    const std::vector<std::vector<GeneratorKey>> old_generators = generator_keys(s);
    const std::vector<Entity> old_entities = s.entities;
    Chains entities_that_lost_residues;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            if (chains.PlaceChain(c.auth_id)) continue;
            for (const Residue& r : c.residues) entities_that_lost_residues.insert(r.entity_id);
        }
    }

    edit_branch_scheme(s, chains);
    edit_records(s, chains);
    edit_lists(s, chains, known.null_is_blank);
    remove_residues(s, chains);
    for (Entity& e : s.entities) remove_ids(e.subchains, subchains);
    remove_entities(s, old_entities, entities_that_lost_residues);
    remove_assemblies(s, old_generators, chains, subchains);
    erase_empty_rows(s.extra_rows);

    const std::map<std::string, std::size_t> counts = molecule_counts(s);
    if (const auto filed = s.extra_items.find("_entity"); filed != s.extra_items.end()) {
        for (const auto& [id, count] : counts) {
            const auto row = filed->second.find(compose_key({id}));
            const auto old = old_counts.find(id);
            if (row == filed->second.end() || old == old_counts.end()) continue;
            for (auto& [item, raw] : row->second) {
                if (lower(item) == "pdbx_number_of_molecules" && raw == std::to_string(old->second))
                    raw = std::to_string(count);
            }
        }
    }
    const Chains components = used_components(s);
    const std::map<std::string, int> formul_numbers = derived_formul_numbers(s);
    s.components.erase(std::remove_if(s.components.begin(), s.components.end(),
                                      [&](const Component& c) {
                                          return old_components.count(c.id) != 0 &&
                                                 components.count(c.id) == 0;
                                      }),
                       s.components.end());
    for (Component& c : s.components) {
        const auto old = old_formul_numbers.find(c.id);
        const auto now = formul_numbers.find(c.id);
        if (old != old_formul_numbers.end() && now != formul_numbers.end() &&
            c.formul_number == old->second) {
            c.formul_number = now->second;
        }
    }
    fingerprints.Update(s);
    // Rows that lost their last record: an entity, an assembly, a component, a site.
    drop_unwritten_extra_items(s);
}

} // namespace vallis::chem::io::structure
