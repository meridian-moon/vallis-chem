/// \file chain_copies.cpp
/// \brief copy_chains: the atoms of the copies from the molecule, the header from one edited
/// Structure for each application, appended.

#include "chain_copies.h"

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "structure/mmcif_carriers.h"
#include "structure/mmcif_write_internal.h"
#include "structure/oemol_internal.h"
#include "structure/pdb_format.h"
#include "structure/residue_edit.h"
#include "structure/structure_chains.h"
#include "vallis/chem/io/structure/chains.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

namespace vallis::chem::io {

namespace {

namespace st = structure;
using Names = std::map<std::string, std::string>;
using Chains = std::set<std::string>;

// --- the molecule
// ----------------------------------------------------------------------------------

std::string trimmed(const std::string& text) {
    const std::size_t first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

/// The chain of an atom as from_oemol reads it.
std::string chain_of(const OEChem::OEAtomBase& atom) {
    const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(&atom);
    std::string chain = trimmed(residue.GetExtChainID());
    return chain.empty() ? trimmed(std::string(1, residue.GetChainID())) : chain;
}

/// The multi-conformer molecule of a conformer, else the molecule itself.
const OEChem::OEMolBase* owner_of(const OEChem::OEMolBase& mol) {
    if (const auto* conformer = dynamic_cast<const OEChem::OEConfBase*>(&mol))
        return &conformer->GetMCMol();
    return &mol;
}

/// The chains of the atoms, in the order in which they first appear.
std::vector<std::string> atom_chain_order(const OEChem::OEMolBase& mol) {
    std::vector<std::string> out;
    Chains seen;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        std::string chain = chain_of(*a);
        if (seen.insert(chain).second) out.push_back(std::move(chain));
    }
    return out;
}

// --- names
// ----------------------------------------------------------------------------------------

/// The copies one application makes: its chains in the order of the molecule, with their new names.
struct Plan {
    const ChainApplication* application = nullptr;
    std::vector<std::string> sources;
    std::vector<std::string> names; ///< one for each source
};

std::vector<Plan> plans_of(const std::vector<ChainApplication>& applications,
                           const std::vector<std::string>& molecule_chains) {
    std::vector<Plan> plans;
    for (const ChainApplication& application : applications) {
        Plan plan;
        plan.application = &application;
        const Chains wanted(application.chains.begin(), application.chains.end());
        for (const std::string& chain : molecule_chains) {
            if (wanted.count(chain) != 0) plan.sources.push_back(chain);
        }
        if (!plan.sources.empty()) plans.push_back(std::move(plan));
    }
    return plans;
}

/// The plan that makes the first copy of each source: an identity one, else the first.
std::map<std::string, std::size_t> first_copies(const std::vector<Plan>& plans) {
    std::map<std::string, std::size_t> first;
    for (std::size_t p = 0; p < plans.size(); ++p) {
        for (const std::string& source : plans[p].sources) {
            const auto it = first.find(source);
            if (it == first.end()) {
                first.emplace(source, p);
            } else if (plans[p].application->identity && !plans[it->second].application->identity) {
                it->second = p;
            }
        }
    }
    return first;
}

/// Names with CopyNames::NUMBERED: \p taken has every chain id of the molecule.
void number_copies(std::vector<Plan>& plans, Chains taken) {
    const std::map<std::string, std::size_t> first = first_copies(plans);
    std::map<std::string, int> next;
    for (std::size_t p = 0; p < plans.size(); ++p) {
        for (const std::string& source : plans[p].sources) {
            if (first.at(source) == p) {
                plans[p].names.push_back(source);
                continue;
            }
            int& k = next.emplace(source, 2).first->second;
            std::string name = source + "-" + std::to_string(k);
            while (taken.count(name) != 0) name = source + "-" + std::to_string(++k);
            ++k;
            taken.insert(name);
            plans[p].names.push_back(std::move(name));
        }
    }
}

constexpr std::size_t SHORT_NAME_COUNT = 62;

/// Names with CopyNames::SHORT.
void short_names(std::vector<Plan>& plans, const std::string& function) {
    std::size_t total = 0;
    for (const Plan& plan : plans) total += plan.sources.size();
    if (total > SHORT_NAME_COUNT) {
        throw std::invalid_argument(function + ": the result would have " + std::to_string(total) +
                                    " chains, and one-character names are enough for 62 only");
    }
    const std::map<std::string, std::size_t> first = first_copies(plans);
    Chains kept;
    for (const auto& [source, p] : first) {
        if (source.size() == 1) kept.insert(source);
    }
    std::string free;
    for (char c = 'A'; c <= 'Z'; ++c) free += c;
    for (char c = 'a'; c <= 'z'; ++c) free += c;
    for (char c = '0'; c <= '9'; ++c) free += c;
    std::size_t next = 0;
    for (std::size_t p = 0; p < plans.size(); ++p) {
        for (const std::string& source : plans[p].sources) {
            if (first.at(source) == p && source.size() == 1) {
                plans[p].names.push_back(source);
                continue;
            }
            while (next < free.size() && kept.count(free.substr(next, 1)) != 0) ++next;
            if (next == free.size()) {
                std::string message = function;
                message += ": no one-character name is left for a copy of '";
                message += source;
                message += '\'';
                throw std::invalid_argument(message);
            }
            plans[p].names.push_back(free.substr(next++, 1));
        }
    }
}

/// The new label ids of each plan by the old ones: the first copy of a chain keeps them, the
/// others get ``E-2``, ``E-3`` and so on, passing over those that are taken.
std::vector<Names> label_names(const std::vector<Plan>& plans, const st::Structure& s) {
    std::map<std::string, std::vector<std::string>> labels_of; // by author chain
    Chains taken;
    for (const st::Chain& c : s.models.front().chains) {
        for (const st::Residue& r : c.residues) {
            if (r.label_asym_id.empty()) continue;
            taken.insert(r.label_asym_id);
            auto& labels = labels_of[c.auth_id];
            if (std::find(labels.begin(), labels.end(), r.label_asym_id) == labels.end())
                labels.push_back(r.label_asym_id);
        }
    }
    for (const st::Entity& e : s.entities) taken.insert(e.subchains.begin(), e.subchains.end());
    const std::map<std::string, std::size_t> first = first_copies(plans);
    std::map<std::string, int> next;
    std::vector<Names> out(plans.size());
    for (std::size_t p = 0; p < plans.size(); ++p) {
        for (const std::string& source : plans[p].sources) {
            if (first.at(source) == p) continue;
            const auto labels = labels_of.find(source);
            if (labels == labels_of.end()) continue;
            for (const std::string& label : labels->second) {
                int& k = next.emplace(label, 2).first->second;
                std::string name = label + "-" + std::to_string(k);
                while (taken.count(name) != 0) name = label + "-" + std::to_string(++k);
                ++k;
                taken.insert(name);
                out[p].emplace(label, std::move(name));
            }
        }
    }
    return out;
}

// --- the header of one application
// -------------------------------------------------------------

/// Categories of what is true of the input only: the crystal, its symmetry, and the assemblies.
const std::set<std::string>& input_only_categories() {
    static const std::set<std::string> categories = {
        "_cell",
        "_symmetry",
        "_symmetry_equiv",
        "_space_group",
        "_space_group_symop",
        "_atom_sites",
        "_database_pdb_matrix",
        "_struct_ncs_oper",
        "_struct_ncs_ens",
        "_struct_ncs_ens_gen",
        "_struct_ncs_dom",
        "_struct_ncs_dom_lim",
        "_pdbx_struct_oper_list",
        "_pdbx_struct_assembly",
        "_pdbx_struct_assembly_gen",
        "_pdbx_struct_assembly_prop",
        "_pdbx_struct_assembly_auth_evidence",
        "_pdbx_struct_assembly_auth_classification",
        "_pdbx_struct_assembly_gen_depositor_info",
        "_pdbx_struct_assembly_depositor_info",
        "_pdbx_struct_special_symmetry",
        "_pdbx_validate_symm_contact",
        "_vallis_assembly_chains",
        "_vallis_oper_serial",
    };
    return categories;
}

bool is_input_only(const std::string& category) {
    return input_only_categories().count(st::lower(category)) != 0;
}

/// True for a PDB record of the crystal or the assemblies.
bool is_input_only(const st::PdbRecord& record) {
    const std::string tag = st::trim_tag(record.first);
    if (tag == "CRYST1") return true;
    for (const char* family : {"ORIGX", "SCALE", "MTRIX"}) {
        if (tag.size() == 6 && tag.compare(0, 5, family) == 0) return true;
    }
    if (tag != "REMARK") return false;
    const std::string number = st::col(st::join_line(record), 8, 10);
    return number == "290" || number == "350";
}

bool links_to_mate(const st::Connection& c) {
    const auto mate = [](const std::string& symmetry) {
        return !symmetry.empty() && symmetry != "1555" && symmetry != "1_555";
    };
    return mate(c.p1.symmetry) || mate(c.p2.symmetry);
}

/// \p s without what is true of it alone: the crystal, the assemblies and links to mates.
void strip_input_only(st::Structure& s) {
    s.crystal = st::Crystal();
    s.assemblies.clear();
    s.operators.clear();
    s.connections.erase(std::remove_if(s.connections.begin(), s.connections.end(), links_to_mate),
                        s.connections.end());
    for (auto it = s.extra_items.begin(); it != s.extra_items.end();) {
        it = is_input_only(it->first) ? s.extra_items.erase(it) : std::next(it);
    }
    for (std::vector<st::RawCategory>* categories : {&s.extra_rows, &s.extra_categories}) {
        categories->erase(
            std::remove_if(categories->begin(), categories->end(),
                           [](const st::RawCategory& raw) { return is_input_only(raw.name); }),
            categories->end());
    }
    std::vector<st::PdbRecord> records;
    std::vector<int> positions;
    for (std::size_t i = 0; i < s.extra_pdb_records.size(); ++i) {
        if (is_input_only(s.extra_pdb_records[i])) continue;
        records.push_back(s.extra_pdb_records[i]);
        if (i < s.extra_pdb_positions.size()) positions.push_back(s.extra_pdb_positions[i]);
    }
    s.extra_pdb_records = std::move(records);
    s.extra_pdb_positions = std::move(positions);
}

std::optional<std::size_t> column_of(const st::RawCategory& raw, const std::string& item) {
    for (std::size_t i = 0; i < raw.items.size(); ++i) {
        if (st::lower(raw.items[i]) == item) return i;
    }
    return std::nullopt;
}

/// True for an item that holds a label asym id, such as `beg_label_asym_id` or
/// `pdbx_label_asym_id_2`.
bool holds_label_id(const std::string& item) {
    return st::lower(item).find("label_asym_id") != std::string::npos;
}

/// Moves the items kept under the keys whose first field is a key of \p labels to the same keys
/// with its value. Every key moves once, so two label ids can change places.
void move_keyed_items(std::map<std::string, std::vector<std::pair<std::string, std::string>>>& rows,
                      const Names& labels) {
    std::vector<std::pair<std::string, std::vector<std::pair<std::string, std::string>>>> moved;
    for (const auto& [from, to] : labels) {
        const std::string whole = st::compose_key({from});
        const std::string start = st::compose_key({from, ""});
        for (auto it = rows.begin(); it != rows.end();) {
            if (it->first == whole) {
                moved.emplace_back(st::compose_key({to}), std::move(it->second));
            } else if (it->first.starts_with(start)) {
                moved.emplace_back(st::compose_key({to, ""}) + it->first.substr(start.size()),
                                   std::move(it->second));
            } else {
                ++it;
                continue;
            }
            it = rows.erase(it);
        }
    }
    for (auto& [key, items] : moved) rows[std::move(key)] = std::move(items);
}

/// Gives the residues, entities and sugars of \p s the label ids \p labels, and so every kept item
/// that names a residue by its label id.
void rename_labels(st::Structure& s, const Names& labels) {
    if (labels.empty()) return;
    const auto rename = [&labels](std::string& id) {
        const auto it = labels.find(id);
        if (it != labels.end()) id = it->second;
    };
    // A raw value that does not change keeps its layout.
    const auto rename_raw = [&labels](std::string& raw) {
        if (st::raw_is_null(raw)) return;
        const auto it = labels.find(st::text_from_raw(raw));
        if (it != labels.end()) raw = st::raw_from_text(it->second);
    };
    for (st::Model& m : s.models) {
        for (st::Chain& c : m.chains) {
            for (st::Residue& r : c.residues) rename(r.label_asym_id);
        }
    }
    for (st::Entity& e : s.entities) {
        for (std::string& id : e.subchains) rename(id);
    }
    for (auto& [category, rows] : s.extra_items) {
        for (auto& [key, items] : rows) {
            for (auto& [item, raw] : items) {
                if (holds_label_id(item)) rename_raw(raw);
            }
        }
    }
    // The sequence scheme keys its kept items by the label id.
    if (const auto scheme = s.extra_items.find("_pdbx_poly_seq_scheme");
        scheme != s.extra_items.end()) {
        move_keyed_items(scheme->second, labels);
    }
    // Rows kept whole name residues by their label ids too; the writer finds the row of a sugar
    // by it.
    const auto renamed_column = [](const st::RawCategory& raw, const std::string& item) {
        const std::string category = st::lower(raw.name);
        if (holds_label_id(item)) return true;
        return st::lower(item) == "asym_id" &&
               (category == "_pdbx_branch_scheme" || category == "_pdbx_poly_seq_scheme");
    };
    for (std::vector<st::RawCategory>* categories : {&s.extra_rows, &s.extra_categories}) {
        for (st::RawCategory& raw : *categories) {
            // The other patched categories keep the author chains of the source too.
            if (categories == &s.extra_categories && st::lower(raw.name) != "_pdbx_branch_scheme")
                continue;
            for (std::size_t i = 0; i < raw.items.size(); ++i) {
                if (!renamed_column(raw, raw.items[i])) continue;
                for (std::vector<std::string>& row : raw.rows) {
                    if (i < row.size()) rename_raw(row[i]);
                }
            }
        }
    }
}

/// Drops the ids kept for the rows that wwPDB numbers by position, so that the writer numbers the
/// rows of copies after those of the source.
void drop_positional_ids(st::Structure& s) {
    for (auto& [category, rows] : s.extra_items) {
        const char* id = st::positional_id_item(category);
        if (id == nullptr || st::lower(category) == "_audit_author") continue;
        for (auto& [key, items] : rows) {
            items.erase(
                std::remove_if(items.begin(), items.end(),
                               [id](const auto& item) { return st::lower(item.first) == id; }),
                items.end());
        }
    }
}

/// The value filed for \p item in the kept items \p items of a row, if any.
std::string* filed_item(std::vector<std::pair<std::string, std::string>>& items,
                        const std::string& item) {
    for (auto& [name, raw] : items) {
        if (st::lower(name) == item) return &raw;
    }
    return nullptr;
}

/// For each sequence difference of \p s, the alignment of \p s (index into `dbrefs`) that its
/// filed align_id names. With \p drop_others a difference that names none of them loses its
/// align_id, which would name an alignment of another copy.
std::vector<std::optional<std::size_t>> named_alignments(st::Structure& s, bool drop_others) {
    std::vector<std::optional<std::size_t>> out(s.seqadvs.size());
    const auto differences = s.extra_items.find("_struct_ref_seq_dif");
    if (differences == s.extra_items.end()) return out;
    std::map<std::string, std::size_t> by_id;
    if (const auto alignments = s.extra_items.find("_struct_ref_seq");
        alignments != s.extra_items.end()) {
        const std::vector<std::string> keys = st::identity_keys(s, "_struct_ref_seq");
        for (std::size_t m = 0; m < keys.size(); ++m) {
            const auto row = alignments->second.find(keys[m]);
            if (row == alignments->second.end()) continue;
            const std::string* id = filed_item(row->second, "align_id");
            if (id != nullptr && !st::raw_is_null(*id)) by_id.emplace(st::text_from_raw(*id), m);
        }
    }
    const std::vector<std::string> keys = st::identity_keys(s, "_struct_ref_seq_dif");
    for (std::size_t i = 0; i < keys.size() && i < out.size(); ++i) {
        const auto row = differences->second.find(keys[i]);
        if (row == differences->second.end()) continue;
        std::vector<std::pair<std::string, std::string>>& items = row->second;
        const std::string* id = filed_item(items, "align_id");
        if (id == nullptr || st::raw_is_null(*id)) continue;
        const auto alignment = by_id.find(st::text_from_raw(*id));
        if (alignment != by_id.end()) {
            out[i] = alignment->second;
        } else if (drop_others) {
            items.erase(std::remove_if(
                            items.begin(), items.end(),
                            [](const auto& item) { return st::lower(item.first) == "align_id"; }),
                        items.end());
        }
    }
    return out;
}

void move_atoms(st::Structure& s, const geometry::RigidTransform& transform) {
    for (st::Model& m : s.models) {
        for (st::Chain& c : m.chains) {
            for (st::Residue& r : c.residues) {
                for (st::Atom& a : r.atoms) {
                    const std::array<double, 3> moved =
                        transform.Apply({a.xyz.x, a.xyz.y, a.xyz.z});
                    a.xyz = {moved[0], moved[1], moved[2]};
                }
            }
        }
    }
}

// --- rows of the categories kept whole
// -------------------------------------------------------------

/// How an item of a category kept whole names a chain.
enum class ChainItem { NONE, AUTHOR, LABEL };

/// Items that hold an author chain (``auth_asym_id``, ``pdb_strand_id``, ...) or a label id
/// (``label_asym_id``, ``asym_id``, ...), as the PDBx dictionary names them. Lists, and the chains
/// a remediation or a remapping started from (``pre_``, ``orig_``), name no chain of the structure.
ChainItem chain_item(const std::string& item) {
    const std::string name = st::lower(item);
    if (name.ends_with("_list") || name.starts_with("pre_") || name.starts_with("orig_"))
        return ChainItem::NONE;
    for (const char* author : {"auth_asym_id", "pdb_asym_id", "strand_id"}) {
        if (name.find(author) != std::string::npos) return ChainItem::AUTHOR;
    }
    return name.find("asym_id") != std::string::npos ? ChainItem::LABEL : ChainItem::NONE;
}

/// Categories whose ``id`` is the `_atom_site.id` of an atom.
bool id_names_atom(const std::string& category) {
    return category == "_atom_site_anisotrop" || category == "_pdbx_atom_site_aniso_tls";
}

/// True for an item that holds the `_atom_site.id` of an atom, such as
/// `_geom_bond.atom_site_id_1`.
bool names_atom(const std::string& category, const std::string& item) {
    const std::string name = st::lower(item);
    return name.starts_with("atom_site_id") || (name == "id" && id_names_atom(category));
}

/// True for the categories whose values hold for the frame of the input, so for copies that do
/// not move only: anisotropic displacements and their TLS parts.
bool holds_for_frame(const std::string& category) { return id_names_atom(category); }

/// True for the symmetry code of a mate, such as ``2_555`` or ``1565``; ``1_555`` is the input
/// itself. Other symmetries, such as the ``C2`` of a point group, are no codes.
bool is_mate_code(const std::string& code) {
    std::string digits = code;
    if (const std::size_t underscore = digits.find('_'); underscore != std::string::npos)
        digits.erase(underscore, 1);
    constexpr std::size_t CODE_DIGITS = 4;
    if (digits.size() < CODE_DIGITS || digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    return code != "1_555" && code != "1555";
}

/// The rows of the categories kept whole that name no chain and that the header of an earlier plan
/// has, by category and items.
using ChainlessRows =
    std::map<std::pair<std::string, std::vector<std::string>>, std::set<std::vector<std::string>>>;

/// What the rows of the categories kept whole need to name the copies of one plan.
struct KeptRowNames {
    Names chains;                  ///< new author chains by those of the source
    const Names* labels = nullptr; ///< new label ids by those of the source
    const std::map<std::string, std::string>* label_chains = nullptr; ///< label id -> chain
    const Chains* known = nullptr;                                    ///< every chain of the source
    const Names* serials = nullptr;     ///< `_atom_site.id` of the copies by those of the sources
    bool moves = false;                 ///< the copies are moved
    ChainlessRows* chainless = nullptr; ///< the rows naming no chain that earlier plans keep
};

/// Gives the rows of the categories kept whole (`_pdbx_refine_tls_group`, `_pdbx_validate_*`,
/// `_geom_*`, ...) to the copies of one plan, in its header \p s. A row is the copies' when every
/// chain it names, by an author chain or a label id, is one they copy; it gets their chains, label
/// ids and atom serials. A row that names a symmetry mate is left out, as links to mates are.
/// A row that names no chain, or chains in text only, is for the result once: it stays in the
/// first header that has it. remove_chains has taken the rows of the entities a plan does not copy
/// out of that plan's header, so which plan that is depends on the row, and a row of an entity
/// that no plan copies is in no header. `_pdbx_branch_scheme` follows the chain edits instead.
void give_kept_rows(st::Structure& s, const Plan& plan, const KeptRowNames& to) {
    const Chains sources(plan.sources.begin(), plan.sources.end());
    for (st::RawCategory& raw : s.extra_categories) {
        const std::string category = st::lower(raw.name);
        if (category == "_pdbx_branch_scheme") continue;
        std::vector<ChainItem> kinds;
        std::vector<bool> atoms;
        std::vector<bool> symmetries;
        for (const std::string& item : raw.items) {
            kinds.push_back(chain_item(item));
            atoms.push_back(names_atom(category, item));
            symmetries.push_back(st::lower(item).find("symmetry") != std::string::npos);
        }
        std::set<std::vector<std::string>>& earlier = (*to.chainless)[{category, raw.items}];
        // Kept apart from `earlier` until the category is done: rows that the input repeats stay.
        std::vector<std::vector<std::string>> chainless;
        std::vector<std::vector<std::string>> rows;
        for (std::vector<std::string>& row : raw.rows) {
            Chains named;
            bool mate = false;
            for (std::size_t i = 0; i < row.size() && i < raw.items.size(); ++i) {
                if (st::raw_is_null(row[i])) continue;
                const std::string value = trimmed(st::text_from_raw(row[i]));
                if (symmetries[i]) mate = mate || is_mate_code(value);
                if (kinds[i] == ChainItem::AUTHOR && to.known->count(value) != 0)
                    named.insert(value);
                if (kinds[i] != ChainItem::LABEL) continue;
                // A label id that no atom has places the row nowhere.
                if (const auto chain = to.label_chains->find(value);
                    chain != to.label_chains->end())
                    named.insert(chain->second);
            }
            if (named.empty()) {
                if (earlier.count(row) == 0) {
                    chainless.push_back(row);
                    rows.push_back(std::move(row));
                }
                continue;
            }
            if (mate) continue;
            if (!std::includes(sources.begin(), sources.end(), named.begin(), named.end()))
                continue;
            if (to.moves && holds_for_frame(category)) continue;
            for (std::size_t i = 0; i < row.size() && i < raw.items.size(); ++i) {
                if (st::raw_is_null(row[i])) continue;
                const Names* names = kinds[i] == ChainItem::AUTHOR  ? &to.chains
                                     : kinds[i] == ChainItem::LABEL ? to.labels
                                     : atoms[i]                     ? to.serials
                                                                    : nullptr;
                if (names == nullptr) continue;
                const auto renamed = names->find(trimmed(st::text_from_raw(row[i])));
                if (renamed != names->end()) row[i] = st::raw_from_text(renamed->second);
            }
            rows.push_back(std::move(row));
        }
        raw.rows = std::move(rows);
        earlier.insert(std::make_move_iterator(chainless.begin()),
                       std::make_move_iterator(chainless.end()));
    }
}

/// The header of the copies of one plan: \p base with the chains of the plan only, under their new
/// names. \p first is true when the plan makes only first copies, which keep the row ids of the
/// source. \p alignments gets, for each sequence difference of the header, the alignment of the
/// header that it names (named_alignments). \p kept names the copies in the rows of the categories
/// kept whole.
st::Structure header_of_plan(const st::Structure& base, const Chains& known, const Plan& plan,
                             const Names& labels, bool first, KeptRowNames kept,
                             std::vector<std::optional<std::size_t>>& alignments) {
    st::Structure s = base;
    Chains others = known;
    for (const std::string& source : plan.sources) others.erase(source);
    st::remove_chains(s, others);
    Names names;
    for (std::size_t i = 0; i < plan.sources.size(); ++i) {
        if (plan.names[i] != plan.sources[i]) names.emplace(plan.sources[i], plan.names[i]);
    }
    st::rename_chains(s, names);
    rename_labels(s, labels);
    kept.chains = std::move(names);
    kept.labels = &labels;
    kept.known = &known;
    kept.moves = !plan.application->identity;
    give_kept_rows(s, plan, kept);
    // Read before the alignments of copies lose their ids.
    alignments = named_alignments(s, !first);
    if (!first) drop_positional_ids(s);
    move_atoms(s, plan.application->transform);
    return s;
}

// --- appending headers
// -----------------------------------------------------------------------------

template <typename T>
void append(std::vector<T>& to, std::vector<T>& from) {
    std::move(from.begin(), from.end(), std::back_inserter(to));
}

/// Appends the values of \p from that \p to lacks.
template <typename T>
void append_new(std::vector<T>& to, std::vector<T>& from) {
    std::set<T> present(to.begin(), to.end());
    for (T& value : from) {
        if (present.count(value) == 0) to.push_back(std::move(value));
    }
}

void append_raw(std::vector<st::RawCategory>& to, std::vector<st::RawCategory>& from) {
    for (st::RawCategory& raw : from) {
        const auto same = std::find_if(to.begin(), to.end(), [&raw](const st::RawCategory& c) {
            return st::lower(c.name) == st::lower(raw.name) && c.items == raw.items;
        });
        if (same == to.end()) {
            to.push_back(std::move(raw));
        } else {
            append_new(same->rows, raw.rows);
        }
    }
}

/// A COMPND CHAIN value with the ids of \p more that \p value lacks.
std::string joined_chain_list(const std::string& value, const std::string& more) {
    std::vector<std::string> ids = st::compnd_chain_ids(value);
    std::vector<std::string> added = st::compnd_chain_ids(more);
    append_new(ids, added);
    std::string out;
    for (const std::string& id : ids) out += (out.empty() ? "" : ", ") + id;
    return out;
}

void append_entities(st::Structure& to, st::Structure& from) {
    for (st::Entity& e : from.entities) {
        const auto same = std::find_if(to.entities.begin(), to.entities.end(),
                                       [&e](const st::Entity& other) { return other.id == e.id; });
        if (same == to.entities.end()) {
            to.entities.push_back(std::move(e));
            continue;
        }
        append_new(same->strand_ids, e.strand_ids);
        append_new(same->subchains, e.subchains);
        for (const st::SpecToken& token : e.compnd) {
            if (token.first != "CHAIN") continue;
            const auto chain =
                std::find_if(same->compnd.begin(), same->compnd.end(),
                             [](const st::SpecToken& t) { return t.first == "CHAIN"; });
            if (chain != same->compnd.end())
                chain->second = joined_chain_list(chain->second, token.second);
        }
    }
}

void append_models(st::Structure& to, st::Structure& from) {
    if (to.models.empty() || from.models.empty()) return;
    st::Model& model = to.models.front();
    st::Model& more = from.models.front();
    const std::size_t offset = model.chains.size();
    for (st::Bond bond : more.bonds) {
        bond.a.chain += offset;
        bond.b.chain += offset;
        model.bonds.push_back(bond);
    }
    append(model.chains, more.chains);
}

/// Appends to \p to the header and the atoms of \p from, a header of other copies.
void append_header(st::Structure& to, st::Structure& from) {
    append_models(to, from);
    append_entities(to, from);
    append(to.missing_residues, from.missing_residues);
    append(to.missing_atoms, from.missing_atoms);
    append(to.dbrefs, from.dbrefs);
    append(to.seqadvs, from.seqadvs);
    append(to.modres, from.modres);
    to.het_text.insert(from.het_text.begin(), from.het_text.end());
    to.het_atom_counts.insert(from.het_atom_counts.begin(), from.het_atom_counts.end());
    append(to.helices, from.helices);
    append(to.sheets, from.sheets);
    append(to.connections, from.connections);
    append(to.cispeps, from.cispeps);
    append(to.sites, from.sites);
    for (auto& [category, rows] : from.extra_items)
        to.extra_items[category].insert(rows.begin(), rows.end());
    append_raw(to.extra_rows, from.extra_rows);
    append_raw(to.extra_categories, from.extra_categories);
    const std::set<st::PdbRecord> records(to.extra_pdb_records.begin(), to.extra_pdb_records.end());
    for (std::size_t i = 0; i < from.extra_pdb_records.size(); ++i) {
        if (records.count(from.extra_pdb_records[i]) != 0) continue;
        to.extra_pdb_records.push_back(from.extra_pdb_records[i]);
        to.extra_pdb_positions.push_back(
            i < from.extra_pdb_positions.size() ? from.extra_pdb_positions[i] : -1);
    }
    for (st::Component& c : from.components) {
        if (std::none_of(to.components.begin(), to.components.end(),
                         [&c](const st::Component& other) { return other.id == c.id; })) {
            to.components.push_back(std::move(c));
        }
    }
}

// --- ids and numbers of the result
// --------------------------------------------------------------

/// Ids such as wwPDB gives helices, sheets and sites: AA1 to AA9, AB1 and so on.
class FreeIds {
public:
    explicit FreeIds(Chains taken) : taken_(std::move(taken)) {}
    std::string Next() {
        while (true) {
            const std::size_t group = next_ / 9;
            std::string id;
            if (group < std::size_t{26} * 26) {
                id = std::string{static_cast<char>('A' + group / 26),
                                 static_cast<char>('A' + group % 26),
                                 static_cast<char>('1' + next_ % 9)};
            } else {
                id = std::to_string(next_);
            }
            ++next_;
            if (taken_.insert(id).second) return id;
        }
    }

private:
    Chains taken_;
    std::size_t next_ = 0;
};

/// Gives each element of \p values after the first with an id a new id; \p id reads and writes it.
/// Returns the old and new ids of the elements that changed, by position.
template <typename T, typename Id>
std::vector<std::pair<std::size_t, std::pair<std::string, std::string>>> unique_ids(
    std::vector<T>& values, Id id) {
    Chains taken;
    for (T& value : values) taken.insert(id(value));
    FreeIds free(taken);
    Chains seen;
    std::vector<std::pair<std::size_t, std::pair<std::string, std::string>>> changed;
    for (std::size_t i = 0; i < values.size(); ++i) {
        std::string& current = id(values[i]);
        if (seen.insert(current).second) continue;
        std::string fresh = free.Next();
        changed.push_back({i, {current, fresh}});
        current = fresh;
        seen.insert(std::move(fresh));
    }
    return changed;
}

/// True when the serials of \p values count them from 1 in order.
template <typename T, typename Serial>
bool counted(const std::vector<T>& values, Serial serial) {
    int expected = 0;
    for (const T& value : values) {
        if (serial(value) != ++expected) return false;
    }
    return true;
}

/// The serials of the disulfides of \p connections as the mmCIF reader counts them: one for each
/// pair of residues, which the rows of its alternate locations share. Other links keep theirs.
std::vector<int> bridge_serials(const std::vector<st::Connection>& connections) {
    std::vector<int> out;
    out.reserve(connections.size());
    int count = 0;
    for (std::size_t i = 0; i < connections.size(); ++i) {
        const st::Connection& c = connections[i];
        if (c.type != "disulf") {
            out.push_back(c.serial);
            continue;
        }
        std::size_t first = 0;
        while (first < i && !(connections[first].type == "disulf" &&
                              st::same_residue(connections[first].p1.res, c.p1.res) &&
                              st::same_residue(connections[first].p2.res, c.p2.res))) {
            ++first;
        }
        out.push_back(first < i ? out[first] : ++count);
    }
    return out;
}

/// The serials of \p connections.
std::vector<int> serials_of(const std::vector<st::Connection>& connections) {
    std::vector<int> out;
    out.reserve(connections.size());
    for (const st::Connection& c : connections) out.push_back(c.serial);
    return out;
}

/// The categories whose items are kept by the identity of an element that numbers change.
constexpr std::array<const char*, 4> IDENTITY_CATEGORIES = {"_struct_conf", "_struct_mon_prot_cis",
                                                            "_struct_site_gen", "_struct_conn"};

/// Moves the items of \p category kept under \p old_keys, the identity keys of its rows before an
/// edit, to the keys the same rows have now.
void rekey_identity_items(st::Structure& s, const std::string& category,
                          const std::vector<std::string>& old_keys) {
    const auto rows = s.extra_items.find(category);
    if (rows == s.extra_items.end()) return;
    const std::vector<std::string> new_keys = st::identity_keys(s, category);
    if (old_keys.size() != new_keys.size() || old_keys == new_keys) return;
    auto old_rows = std::move(rows->second);
    std::map<std::string, std::vector<std::pair<std::string, std::string>>> moved;
    for (std::size_t i = 0; i < old_keys.size(); ++i) {
        const auto items = old_rows.find(old_keys[i]);
        if (items != old_rows.end()) moved[new_keys[i]] = items->second;
    }
    for (const std::string& key : old_keys) old_rows.erase(key);
    for (auto& [key, items] : moved) old_rows[key] = std::move(items);
    rows->second = std::move(old_rows);
}

/// Gives the items kept by element identity in \p before the keys of the same elements in \p s.
void rekey_identity_items(const st::Structure& before, st::Structure& s) {
    for (const char* category : IDENTITY_CATEGORIES)
        rekey_identity_items(s, category, st::identity_keys(before, category));
}

/// Gives \p item the value \p to where it is \p from in the rows of \p category kept whole.
void rename_in_kept_rows(st::Structure& s, const std::string& category, const std::string& item,
                         const std::string& from, const std::string& to) {
    for (std::vector<st::RawCategory>* categories : {&s.extra_rows, &s.extra_categories}) {
        for (st::RawCategory& raw : *categories) {
            if (st::lower(raw.name) != category) continue;
            const std::optional<std::size_t> column = column_of(raw, item);
            if (!column) continue;
            for (std::vector<std::string>& row : raw.rows) {
                if (*column < row.size() && !st::raw_is_null(row[*column]) &&
                    st::text_from_raw(row[*column]) == from) {
                    row[*column] = st::raw_from_text(to);
                }
            }
        }
    }
}

/// Gives each value of \p column of \p rows that an earlier row or \p taken has the next number of
/// the same prefix that is free.
void unique_values(std::vector<std::vector<std::string>>& rows, std::size_t column, Chains taken) {
    for (std::vector<std::string>& row : rows) {
        if (column >= row.size() || st::raw_is_null(row[column])) continue;
        const std::string current = st::text_from_raw(row[column]);
        if (taken.insert(current).second) continue;
        const std::size_t digits = current.find_last_not_of("0123456789") + 1;
        const std::string prefix = current.substr(0, digits);
        long n = digits < current.size() ? std::strtol(current.c_str() + digits, nullptr, 10) : 1;
        do {
            ++n;
        } while (!taken.insert(prefix + std::to_string(n)).second);
        row[column] = st::raw_from_text(prefix + std::to_string(n));
    }
}

/// Gives the rows kept whole in categories that wwPDB numbers by position the ids that no row
/// before them has, as the writer does for the rows of the model: the next number of the same
/// prefix that is free.
void unique_kept_row_ids(st::Structure& s) {
    for (st::RawCategory& raw : s.extra_rows) {
        const std::string category = st::lower(raw.name);
        const char* id = st::positional_id_item(category);
        if (id == nullptr || category == "_audit_author") continue;
        const std::optional<std::size_t> column = column_of(raw, id);
        if (!column) continue;
        Chains taken;
        if (const auto filed = s.extra_items.find(category); filed != s.extra_items.end()) {
            for (const auto& [key, items] : filed->second) {
                for (const auto& [item, value] : items) {
                    if (st::lower(item) == id && !st::raw_is_null(value))
                        taken.insert(st::text_from_raw(value));
                }
            }
        }
        unique_values(raw.rows, *column, std::move(taken));
    }
}

/// The item that identifies a row of \p raw, a category kept whole, when that item is the whole
/// key: ``id``, ``ordinal`` or ``pdbx_ordinal``. In the categories listed here ``id`` is one item
/// of a longer key or names an atom (the PDBx dictionary), so their rows keep it.
std::optional<std::size_t> row_id_column(const st::RawCategory& raw) {
    const std::string category = st::lower(raw.name);
    if (category == "_pdbx_branch_scheme" || id_names_atom(category) ||
        category == "_pdbx_nonstandard_list" || category == "_pdbx_struct_pack_gen") {
        return std::nullopt;
    }
    for (const char* item : {"id", "ordinal", "pdbx_ordinal"}) {
        if (const std::optional<std::size_t> column = column_of(raw, item)) return column;
    }
    return std::nullopt;
}

/// Gives the rows of the categories kept whole that their copies repeat ids of their own, and
/// drops the categories left without rows.
void unique_kept_category_ids(st::Structure& s) {
    for (st::RawCategory& raw : s.extra_categories) {
        if (const std::optional<std::size_t> column = row_id_column(raw))
            unique_values(raw.rows, *column, {});
    }
    s.extra_categories.erase(
        std::remove_if(s.extra_categories.begin(), s.extra_categories.end(),
                       [](const st::RawCategory& raw) { return raw.rows.empty(); }),
        s.extra_categories.end());
}

/// The categories whose rows are keyed by the id of their sheet.
constexpr std::array<const char*, 4> SHEET_CATEGORIES = {
    "_struct_sheet", "_struct_sheet_range", "_struct_sheet_order", "_pdbx_struct_sheet_hbond"};

/// Gives the sheets and sites of \p from whose ids \p to has already new ones, with the items kept
/// under them, so that appending \p from to \p to keeps the items of both.
void give_free_ids(const st::Structure& to, st::Structure& from) {
    Chains taken;
    Chains used;
    for (const st::Sheet& sheet : to.sheets) used.insert(sheet.id);
    for (const st::Sheet& sheet : from.sheets) taken.insert(sheet.id);
    taken.insert(used.begin(), used.end());
    FreeIds free_sheets(taken);
    for (st::Sheet& sheet : from.sheets) {
        if (used.count(sheet.id) == 0) continue;
        const std::string fresh = free_sheets.Next();
        for (const char* category : SHEET_CATEGORIES) {
            if (const auto rows = from.extra_items.find(category); rows != from.extra_items.end())
                move_keyed_items(rows->second, {{sheet.id, fresh}});
        }
        for (const char* category : SHEET_CATEGORIES) {
            rename_in_kept_rows(from, category,
                                std::string(category) == "_struct_sheet" ? "id" : "sheet_id",
                                sheet.id, fresh);
        }
        // The legacy hydrogen bonds of a sheet name chains, so the copies have rows of their own.
        rename_in_kept_rows(from, "_struct_sheet_hbond", "sheet_id", sheet.id, fresh);
        sheet.id = fresh;
    }

    taken.clear();
    used.clear();
    for (const st::Site& site : to.sites) used.insert(site.id);
    for (const st::Site& site : from.sites) taken.insert(site.id);
    taken.insert(used.begin(), used.end());
    FreeIds free_sites(taken);
    const std::vector<std::string> old_keys = st::identity_keys(from, "_struct_site_gen");
    for (st::Site& site : from.sites) {
        if (used.count(site.id) == 0) continue;
        const std::string fresh = free_sites.Next();
        if (const auto rows = from.extra_items.find("_struct_site"); rows != from.extra_items.end())
            move_keyed_items(rows->second, {{site.id, fresh}});
        rename_in_kept_rows(from, "_struct_site", "id", site.id, fresh);
        rename_in_kept_rows(from, "_struct_site_gen", "site_id", site.id, fresh);
        site.id = fresh;
    }
    rekey_identity_items(from, "_struct_site_gen", old_keys);
}

/// How many molecules of each entity the first model has: for a polymer and a sugar its subchains,
/// for the others the residues. As remove_chains counts them.
std::map<std::string, std::size_t> molecule_counts(const st::Structure& s) {
    std::map<std::string, std::size_t> out;
    if (s.models.empty()) return out;
    Chains branched_or_polymer;
    for (const st::Entity& e : s.entities) {
        const std::string type = st::lower(st::written_entity_type(e));
        if (type == "polymer" || type == "branched") {
            branched_or_polymer.insert(e.id);
            out[e.id] = e.subchains.size();
        }
    }
    for (const st::Chain& c : s.models[0].chains) {
        for (const st::Residue& r : c.residues) {
            if (branched_or_polymer.count(r.entity_id) == 0) ++out[r.entity_id];
        }
    }
    return out;
}

/// Gives the result the ids, numbers and counts that the copies made wrong.
void finish_header(const st::Structure& source, st::Structure& s) {
    // Entities and components in the order of the source.
    const auto rank = [](const auto& list, const std::string& id) {
        for (std::size_t i = 0; i < list.size(); ++i) {
            if (list[i].id == id) return i;
        }
        return list.size();
    };
    std::stable_sort(s.entities.begin(), s.entities.end(),
                     [&](const st::Entity& a, const st::Entity& b) {
                         return rank(source.entities, a.id) < rank(source.entities, b.id);
                     });
    std::stable_sort(s.components.begin(), s.components.end(),
                     [&](const st::Component& a, const st::Component& b) {
                         return rank(source.components, a.id) < rank(source.components, b.id);
                     });

    const st::Structure before = s;
    if (counted(source.helices, [](const st::Helix& h) { return h.serial; })) {
        int serial = 0;
        for (st::Helix& h : s.helices) h.serial = ++serial;
    }
    unique_ids(s.helices, [](st::Helix& h) -> std::string& { return h.id; });
    // The reader of the result's mmCIF rows counts the disulfides by their place, and the SSBOND
    // records stored beside the rows must say the same, whichever copy comes first.
    if (serials_of(source.connections) == bridge_serials(source.connections)) {
        const std::vector<int> serials = bridge_serials(s.connections);
        for (std::size_t i = 0; i < s.connections.size(); ++i) s.connections[i].serial = serials[i];
    }
    if (counted(source.cispeps, [](const st::CisPep& c) { return c.serial; })) {
        int serial = 0;
        for (st::CisPep& c : s.cispeps) c.serial = ++serial;
    } else {
        // mmCIF writes the serial as the id of the row, which must be unique.
        int top = 0;
        for (const st::CisPep& c : s.cispeps) top = std::max(top, c.serial);
        std::set<int> seen;
        for (st::CisPep& c : s.cispeps) {
            if (!seen.insert(c.serial).second) c.serial = ++top;
        }
    }
    rekey_identity_items(before, s);
    unique_kept_row_ids(s);
    unique_kept_category_ids(s);

    const std::map<std::string, std::size_t> old_counts = molecule_counts(source);
    const std::map<std::string, std::size_t> counts = molecule_counts(s);
    // The row of an entity is that of the first header with the entity, where remove_chains has
    // counted the molecules of that plan alone. So the source says whether the number is a count.
    const auto source_filed = source.extra_items.find("_entity");
    if (const auto filed = s.extra_items.find("_entity");
        filed != s.extra_items.end() && source_filed != source.extra_items.end()) {
        for (const auto& [id, count] : counts) {
            const std::string key = st::compose_key({id});
            const auto row = filed->second.find(key);
            const auto source_row = source_filed->second.find(key);
            const auto old = old_counts.find(id);
            if (row == filed->second.end() || source_row == source_filed->second.end() ||
                old == old_counts.end()) {
                continue;
            }
            const auto number = std::find_if(
                source_row->second.begin(), source_row->second.end(), [](const auto& item) {
                    return st::lower(item.first) == "pdbx_number_of_molecules";
                });
            if (number == source_row->second.end() ||
                number->second != std::to_string(old->second)) {
                continue;
            }
            for (auto& [item, raw] : row->second) {
                if (st::lower(item) == "pdbx_number_of_molecules") raw = std::to_string(count);
            }
        }
    }
    st::ResidueFingerprints(source).Update(s);
    st::drop_unwritten_extra_items(s);
}

/// The text of a value token of a written table: ids are written bare or in quotes.
std::string token_text(const std::string& token) {
    if (token.size() >= 2 && (token.front() == '\'' || token.front() == '"') &&
        token.back() == token.front()) {
        return token.substr(1, token.size() - 2);
    }
    return token;
}

/// The align_id the writer gives each alignment of \p s.
std::vector<std::string> written_align_ids(const st::Structure& s) {
    const st::OutTable table = st::owned_table(s, "_struct_ref_seq");
    std::vector<std::string> ids;
    const auto column =
        std::find_if(table.items.begin(), table.items.end(),
                     [](const std::string& item) { return st::lower(item) == "align_id"; });
    if (column == table.items.end()) return ids;
    const auto c = static_cast<std::size_t>(column - table.items.begin());
    for (std::size_t i = 0; i < s.dbrefs.size() && i < table.rows.size(); ++i)
        ids.push_back(c < table.rows[i].size() ? token_text(table.rows[i][c]) : std::string());
    return ids;
}

/// Gives each sequence difference of \p s the align_id that the writer gives its alignment, the
/// one \p alignments names for it. The writer numbers the alignments of copies, so their
/// differences would otherwise keep naming the alignments of the source.
void name_own_alignments(st::Structure& s,
                         const std::vector<std::optional<std::size_t>>& alignments) {
    const auto differences = s.extra_items.find("_struct_ref_seq_dif");
    if (differences == s.extra_items.end() || alignments.size() != s.seqadvs.size()) return;
    const std::vector<std::string> ids = written_align_ids(s);
    const std::vector<std::string> keys = st::identity_keys(s, "_struct_ref_seq_dif");
    for (std::size_t i = 0; i < keys.size() && i < alignments.size(); ++i) {
        const std::optional<std::size_t>& named = alignments[i];
        if (!named) continue;
        const std::size_t alignment = *named;
        if (alignment >= ids.size() || ids[alignment].empty()) continue;
        const auto row = differences->second.find(keys[i]);
        if (row == differences->second.end()) continue;
        if (std::string* id = filed_item(row->second, "align_id"))
            *id = st::raw_from_text(ids[alignment]);
    }
}

// --- the atoms
// ------------------------------------------------------------------------------------

/// U' = R U R^T, in the integer units of PDB ANISOU records.
OEChem::OEAnisoUij rotated(const OEChem::OEAnisoUij& u, const geometry::RigidTransform& t) {
    const std::array<std::array<double, 3>, 3> m = {{
        {static_cast<double>(u.GetU11()), static_cast<double>(u.GetU12()),
         static_cast<double>(u.GetU13())},
        {static_cast<double>(u.GetU12()), static_cast<double>(u.GetU22()),
         static_cast<double>(u.GetU23())},
        {static_cast<double>(u.GetU13()), static_cast<double>(u.GetU23()),
         static_cast<double>(u.GetU33())},
    }};
    const auto& r = t.rotation;
    std::array<std::array<double, 3>, 3> out{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                for (std::size_t l = 0; l < 3; ++l) sum += r[i][k] * m[k][l] * r[j][l];
            }
            out[i][j] = sum;
        }
    }
    const auto whole = [](double value) { return static_cast<int>(std::lround(value)); };
    return {whole(out[0][0]), whole(out[1][1]), whole(out[2][2]),
            whole(out[0][1]), whole(out[0][2]), whole(out[1][2])};
}

using AtomCopies = std::map<const OEChem::OEAtomBase*, OEChem::OEAtomBase*>;

/// The first neighbour of \p atom other than \p other that has a copy in \p made, or nullptr.
OEChem::OEAtomBase* copied_neighbour(const OEChem::OEAtomBase& atom,
                                     const OEChem::OEAtomBase* other, const AtomCopies& made) {
    for (OESystem::OEIter<OEChem::OEAtomBase> n = atom.GetAtoms(); n; ++n) {
        const OEChem::OEAtomBase* neighbour = n;
        if (neighbour != other && made.count(neighbour) != 0) return n;
    }
    return nullptr;
}

/// Gives the copies in \p made, atoms, and \p bonds, pairs of a bond and its copy, the stereo of
/// their sources. OEChem keeps stereo relative to neighbour atoms, so a copy gets it seen from the
/// copies of the neighbours; a rotation and a translation do not change it. A centre left with
/// fewer than three neighbours, or a double bond left with none at one end, has none.
void copy_stereo(
    const AtomCopies& made,
    const std::vector<std::pair<const OEChem::OEBondBase*, OEChem::OEBondBase*>>& bonds) {
    constexpr unsigned int TETRAHEDRAL = OEChem::OEAtomStereo::Tetrahedral;
    constexpr std::size_t CENTRE_NEIGHBOURS = 3;
    for (const auto& [original, atom] : made) {
        // NewAtom copied the data that holds the stereo of the source, which this replaces.
        if (!original->HasStereoSpecified(TETRAHEDRAL)) continue;
        std::vector<OEChem::OEAtomBase*> around;
        std::vector<OEChem::OEAtomBase*> copies;
        for (OESystem::OEIter<OEChem::OEAtomBase> n = original->GetAtoms(); n; ++n) {
            const auto copy = made.find(n);
            if (copy == made.end() || around.size() == CENTRE_NEIGHBOURS) continue;
            around.push_back(n);
            copies.push_back(copy->second);
        }
        const unsigned int value = around.size() == CENTRE_NEIGHBOURS
                                       ? original->GetStereo(around, TETRAHEDRAL)
                                       : OEChem::OEAtomStereo::Undefined;
        atom->SetStereo(copies, TETRAHEDRAL, value);
    }
    constexpr unsigned int CIS_TRANS = OEChem::OEBondStereo::CisTrans;
    for (const auto& [original, bond] : bonds) {
        if (!original->HasStereoSpecified(CIS_TRANS)) continue;
        OEChem::OEAtomBase* from_begin =
            copied_neighbour(*original->GetBgn(), original->GetEnd(), made);
        OEChem::OEAtomBase* from_end =
            copied_neighbour(*original->GetEnd(), original->GetBgn(), made);
        if (from_begin == nullptr || from_end == nullptr) continue;
        const unsigned int value = original->GetStereo({from_begin, from_end}, CIS_TRANS);
        bond->SetStereo({made.at(from_begin), made.at(from_end)}, CIS_TRANS, value);
    }
}

/// The label ids of a residue, as the header has them.
struct LabelIds {
    std::string asym_id;
    std::string entity_id;
    int seq_id = 0; ///< 0 for none, as OEResidue has it
};

/// True when the residue of \p atom carries label ids, by the rule of from_oemol: OEChem's PDB
/// reader gives an atom its chain as the subchain, with a blank entity.
bool has_label_ids(const OEChem::OEAtomBase& atom) {
    const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(&atom);
    return !trimmed(residue.GetEntityID()).empty() && !trimmed(residue.GetSubChainID()).empty();
}

/// The label ids that \p source, which from_oemol read from \p mol, has for the atoms of \p mol
/// that carry none: those it derived.
std::unordered_map<const OEChem::OEAtomBase*, LabelIds> derived_label_ids(
    const OEChem::OEMolBase& mol, const st::Structure& source) {
    std::unordered_map<const OEChem::OEAtomBase*, LabelIds> out;
    const std::unordered_map<const OEChem::OEAtomBase*, st::AtomRef> refs = st::atom_refs(mol);
    const std::vector<st::Chain>& chains = source.models.front().chains;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (has_label_ids(*a)) continue;
        const st::AtomRef& ref = refs.at(a);
        const st::Residue& residue = chains.at(ref.chain).residues.at(ref.residue);
        if (residue.label_asym_id.empty()) continue;
        out.emplace(a, LabelIds{residue.label_asym_id, residue.entity_id,
                                residue.label_seq_id.value_or(0)});
    }
    return out;
}

/// The atoms of the result that carry no label ids, each with those its residue has in the header.
using UnlabelledAtoms = std::vector<std::pair<OEChem::OEAtomBase*, LabelIds>>;

/// Gives the atoms their label ids, as to_oemol does for a molecule that would not derive them.
void set_label_ids(const UnlabelledAtoms& atoms) {
    for (const auto& [atom, ids] : atoms) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        residue.SetSubChainID(ids.asym_id.c_str());
        residue.SetEntityID(ids.entity_id.c_str());
        residue.SetSequenceID(ids.seq_id);
        OEChem::OEAtomSetResidue(atom, residue);
    }
}

/// The label ids of \p header by those that a reader derives from \p result, whose atoms carry
/// none: it names the subchains in the order of the residues, so a copy that comes before its
/// source has the id that the header gives the source. \p unlabelled has the atoms with their
/// label ids in \p header. Nothing when the reader does not derive the subchains of the header:
/// when it keeps two apart that the header holds as one or the other way round, or when a new id
/// is that of residues without atoms.
std::optional<Names> derived_label_names(const OEChem::OEMolBase& result,
                                         const UnlabelledAtoms& unlabelled,
                                         const st::Structure& header) {
    const std::unordered_map<const OEChem::OEAtomBase*, std::string> derived =
        st::derived_subchains(result);
    Names names;   // the derived id of each id of the header
    Names sources; // and the other way round
    for (const auto& [atom, ids] : unlabelled) {
        const auto subchain = derived.find(atom);
        if (subchain == derived.end() || subchain->second.empty()) return std::nullopt;
        const auto name = names.emplace(ids.asym_id, subchain->second).first;
        const auto source = sources.emplace(subchain->second, ids.asym_id).first;
        if (name->second != subchain->second || source->second != ids.asym_id) return std::nullopt;
    }
    const auto stays_free = [&names, &sources](const std::string& id) {
        return id.empty() || names.count(id) != 0 || sources.count(id) == 0;
    };
    for (const st::Chain& c : header.models.front().chains) {
        for (const st::Residue& r : c.residues) {
            if (!stays_free(r.label_asym_id)) return std::nullopt;
        }
    }
    for (const st::Entity& e : header.entities) {
        if (!std::all_of(e.subchains.begin(), e.subchains.end(), stays_free)) return std::nullopt;
    }
    std::erase_if(names, [](const auto& name) { return name.first == name.second; });
    return names;
}

/// Copies the atoms of one plan from \p mol into \p result. \p derived has the label ids of the
/// atoms of \p mol that carry none; \p unlabelled gets their copies, with the label ids that the
/// header of the plan has for them.
void copy_atoms(const OEChem::OEMolBase& mol, const Plan& plan, const Names& labels,
                const std::unordered_map<const OEChem::OEAtomBase*, LabelIds>& derived,
                OEChem::OEMolBase& result, UnlabelledAtoms& unlabelled) {
    Names names;
    for (std::size_t i = 0; i < plan.sources.size(); ++i)
        names.emplace(plan.sources[i], plan.names[i]);
    const geometry::RigidTransform& transform = plan.application->transform;
    AtomCopies made;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const std::string chain = chain_of(*a);
        const auto name = names.find(chain);
        if (name == names.end()) continue;
        const OEChem::OEAtomBase* original = a;
        OEChem::OEAtomBase* atom = result.NewAtom(*original);
        made.emplace(a, atom);
        std::array<float, 3> xyz{};
        mol.GetCoords(a, xyz.data());
        const std::array<double, 3> moved = transform.Apply({xyz[0], xyz[1], xyz[2]});
        result.SetCoords(
            atom, std::array<float, 3>{static_cast<float>(moved[0]), static_cast<float>(moved[1]),
                                       static_cast<float>(moved[2])}
                      .data());
        OEChem::OEAnisoUij u;
        if (OEChem::OEGetAnisou(u, a)) OEChem::OESetAnisou(atom, rotated(u, transform));
        if (const auto ids = derived.find(a); ids != derived.end()) {
            LabelIds of_copy = ids->second;
            const auto label = labels.find(of_copy.asym_id);
            if (label != labels.end()) of_copy.asym_id = label->second;
            unlabelled.emplace_back(atom, std::move(of_copy));
        }
        if (name->second == chain && labels.empty()) continue;
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        // OEChem's PDB reader has no label ids and gives an atom its chain as the subchain, with
        // a blank entity.
        const std::string entity = residue.GetEntityID();
        const bool has_label_ids = entity.find_first_not_of(' ') != std::string::npos;
        const std::string subchain = trimmed(residue.GetSubChainID());
        if (has_label_ids) {
            const auto label = labels.find(subchain);
            if (label != labels.end()) residue.SetSubChainID(label->second.c_str());
        } else if (subchain == chain) {
            residue.SetSubChainID(name->second.c_str());
        }
        residue.SetExtChainID(name->second.c_str());
        OEChem::OEAtomSetResidue(atom, residue);
    }
    std::vector<std::pair<const OEChem::OEBondBase*, OEChem::OEBondBase*>> bonds;
    for (OESystem::OEIter<const OEChem::OEBondBase> b = mol.GetBonds(); b; ++b) {
        const auto begin = made.find(b->GetBgn());
        const auto end = made.find(b->GetEnd());
        if (begin == made.end() || end == made.end()) continue;
        OEChem::OEBondBase* bond = result.NewBond(begin->second, end->second, b->GetOrder());
        bond->SetAromatic(b->IsAromatic());
        bond->SetIntType(b->GetIntType());
        // The data of a bond holds its type, perceived flags and what callers attached, as that of
        // an atom does, which NewAtom copies. Stereo is data too, under the tag of its class, and
        // names atoms of the source; copy_stereo sets it anew.
        for (OESystem::OEIter<OESystem::OEBaseData> d = b->GetDataIter(); d; ++d) {
            if (d->GetTag() != OEChem::OEBondStereo::CisTrans) bond->AddBaseData(d);
        }
        // Set only where the data did not carry them, which would hold them twice.
        if (bond->IsInRing() != b->IsInRing()) bond->SetInRing(b->IsInRing());
        if (bond->IsChiral() != b->IsChiral()) bond->SetChiral(b->IsChiral());
        bonds.emplace_back(b, bond);
    }
    copy_stereo(made, bonds);
}

void number_atoms(OEChem::OEMolBase& mol) {
    int serial = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(a);
        residue.SetSerialNumber(++serial);
        OEChem::OEAtomSetResidue(a, residue);
    }
}

} // namespace

bool shares_atoms(const OEChem::OEMolBase& a, const OEChem::OEMolBase& b) {
    return owner_of(a) == owner_of(b);
}

void take_snapshot(const OEChem::OEMolBase& mol, OEChem::OEGraphMol& single) {
    single = OEChem::OEGraphMol(mol);
    // A conformer without a header has that of its molecule.
    const OEChem::OEMolBase* header = &mol;
    if (!OEChem::OEHasPDBData(mol) && !OEChem::OEHasMMCIFData(mol)) header = owner_of(mol);
    OEChem::OEClearPDBData(single);
    OEChem::OEClearMMCIFData(single);
    OEChem::OECopyPDBData(single, *header);
    OEChem::OECopyMMCIFData(single, *header);
    single.SetTitle(header->GetTitle());
}

std::vector<ChainCopy> copy_chains(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                                   const std::vector<ChainApplication>& applications,
                                   CopyNames names) {
    const std::string function = "io";
    if (shares_atoms(mol, result)) {
        throw std::invalid_argument(function +
                                    ": the result cannot be the molecule or share its atoms");
    }
    if (names != CopyNames::NUMBERED && names != CopyNames::SHORT)
        throw std::invalid_argument(function + ": 'names' is no value of CopyNames");
    OEChem::OEGraphMol single;
    take_snapshot(mol, single);
    std::vector<Plan> plans = plans_of(applications, atom_chain_order(single));
    if (plans.empty())
        throw std::invalid_argument(function + ": the molecule has none of the chains to copy");
    st::Structure source = st::from_oemol(single);
    st::Structure base = source;
    strip_input_only(base);
    const Chains known = st::chain_names(base).ids;
    if (names == CopyNames::SHORT) {
        short_names(plans, function);
    } else {
        Chains taken = known;
        for (const std::string& chain : atom_chain_order(single)) taken.insert(chain);
        number_copies(plans, std::move(taken));
    }
    const std::vector<Names> labels = label_names(plans, source);
    const std::map<std::string, std::string> label_chains = st::label_asym_chains(source);
    // The atom serials of each plan's copies by those of their sources, as number_atoms counts
    // them in the order copy_atoms makes the atoms.
    std::vector<Names> serials(plans.size());
    std::size_t serial = 0;
    for (std::size_t p = 0; p < plans.size(); ++p) {
        const Chains sources(plans[p].sources.begin(), plans[p].sources.end());
        for (OESystem::OEIter<const OEChem::OEAtomBase> a = single.GetAtoms(); a; ++a) {
            if (sources.count(chain_of(*a)) == 0) continue;
            serials[p].emplace(std::to_string(OEChem::OEAtomGetResidue(a).GetSerialNumber()),
                               std::to_string(++serial));
        }
    }

    const std::map<std::string, std::size_t> first = first_copies(plans);
    st::Structure header;
    // For each sequence difference of header, the alignment of header it names.
    std::vector<std::optional<std::size_t>> alignments;
    ChainlessRows chainless;
    for (std::size_t p = 0; p < plans.size(); ++p) {
        const bool only_first =
            std::all_of(plans[p].sources.begin(), plans[p].sources.end(),
                        [&first, p](const std::string& source) { return first.at(source) == p; });
        std::vector<std::optional<std::size_t>> named;
        KeptRowNames kept;
        kept.label_chains = &label_chains;
        kept.serials = &serials[p];
        kept.chainless = &chainless;
        st::Structure copies =
            header_of_plan(base, known, plans[p], labels[p], only_first, kept, named);
        // append_header appends the alignments and differences of copies in their order.
        const std::size_t offset = header.dbrefs.size();
        for (const std::optional<std::size_t>& m : named)
            alignments.push_back(m ? std::optional<std::size_t>(*m + offset) : std::nullopt);
        if (p == 0) {
            header = std::move(copies);
        } else {
            give_free_ids(header, copies);
            append_header(header, copies);
        }
    }
    finish_header(source, header);
    name_own_alignments(header, alignments);
    // The fingerprint says which label ids the reader derived, and those of the header are now the
    // ones of the copies.
    if (!source.meta.labels_derived.empty())
        header.meta.labels_derived = st::label_fingerprint(header.models.front());
    const std::unordered_map<const OEChem::OEAtomBase*, LabelIds> derived =
        derived_label_ids(single, source);

    // The checks are done; result changes from here on.
    result.Clear();
    result.SetDimension(3);
    result.SetTitle(single.GetTitle());
    std::vector<ChainCopy> out;
    UnlabelledAtoms unlabelled;
    for (std::size_t p = 0; p < plans.size(); ++p) {
        copy_atoms(single, plans[p], labels[p], derived, result, unlabelled);
        for (std::size_t i = 0; i < plans[p].sources.size(); ++i) {
            out.push_back({plans[p].names[i], plans[p].sources[i], plans[p].application->operation,
                           plans[p].application->transform});
        }
    }
    number_atoms(result);
    // write_header keeps the kinds of header data a molecule has, so the result gets those of the
    // input to replace.
    OEChem::OECopyPDBData(result, single);
    if (OEChem::OEHasMMCIFData(single)) OEChem::OECopyMMCIFData(result, single);
    // A molecule read from a PDB file has no label ids on its atoms: the reader derives them from
    // the order of the chains, and the header names residues by them. The copies have the label
    // ids of the header, which that order gives only by chance (not when a moved copy comes
    // first), and a reader that derives others takes the rows of one chain for those of another.
    // So the header gets the ids that the order gives, and the ids stay derived: a reader does
    // not take a derived label_seq_id for the place of a residue in the sequence of its entity,
    // and OEChem's PDB writer orders the residues of a chain by the entity id of their atoms, so
    // label ids on the atoms would change what both make of the copies.
    std::optional<st::Structure> as_copied;
    if (!unlabelled.empty() && !source.meta.labels_derived.empty()) {
        const std::optional<Names> names = derived_label_names(result, unlabelled, header);
        if (names && !names->empty()) {
            as_copied = header;
            rename_labels(header, *names);
            header.meta.labels_derived = st::label_fingerprint(header.models.front());
        }
    }
    st::write_header(header, result);
    if (unlabelled.empty() || st::derives_label_ids(result, header.meta.labels_derived)) return out;
    // Without a block the header is the PDB records, which name no residue by a label id: a
    // reader derives ids of its own from them, as it did for the source, and nothing is at odds.
    if (!source.meta.labels_derived.empty() && !OEChem::OEHasMMCIFData(result)) return out;
    // Only where a reader would not derive the ids of the header, as when the source had label
    // ids on some of its atoms and so none that count as derived, do the atoms carry them.
    if (as_copied) st::write_header(*as_copied, result);
    set_label_ids(unlabelled);
    return out;
}

} // namespace vallis::chem::io
