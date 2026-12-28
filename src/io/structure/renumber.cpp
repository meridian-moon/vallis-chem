/// \file renumber.cpp
/// \brief renumber_residues, and the traversal of the header records it shares with the edits of
/// chains (residue_edit.h).
///
/// Every decision is made on a copy of the header families, and the models' new numbers are
/// collected beside them, so a residue without a place throws before the Structure changes.

#include "vallis/chem/io/structure/renumber.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstddef>
#include <cstdio>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include "mmcif_carriers.h"
#include "mmcif_write_internal.h"
#include "pdb_format.h"
#include "pdb_records_internal.h"
#include "residue_edit.h"

namespace vallis::chem::io::structure {

namespace {

using hierarchy::normalize_insertion_code;
using hierarchy::ResidueKey;
using hierarchy::ResidueRenumbering;

/// The items Structure::extra_items files for one row.
using FiledItems = std::vector<std::pair<std::string, std::string>>;
/// The filed rows of one category, by row key.
using FiledRows = std::map<std::string, FiledItems>;

struct Position {
    int number = 0;
    char icode = ' ';
};

ResidueKey key_of(const ResidueId& id) { return {id.chain, id.seq_num, id.icode, id.name, ""}; }

/// The new position of \p id, or nothing when it has no place. The map holds normalized insertion
/// codes, so a code that does not change keeps the character the model has.
std::optional<Position> place(const ResidueRenumbering& renumbering, const ResidueId& id) {
    const std::optional<ResidueKey> key = renumbering.Place(key_of(id));
    if (!key) return std::nullopt;
    const bool same_code =
        normalize_insertion_code(key->insertion_code) == normalize_insertion_code(id.icode);
    return Position{key->number, same_code ? id.icode : key->insertion_code};
}

/// A renumbering as the records see it: every chain keeps its id.
class RenumberingMap final : public ResidueMap {
public:
    explicit RenumberingMap(const ResidueRenumbering& renumbering) : renumbering_(renumbering) {}

    std::optional<ResiduePlace> Place(const ResidueId& id) const override {
        const std::optional<Position> position = place(renumbering_, id);
        if (!position) return std::nullopt;
        return ResiduePlace{id.chain, position->number, position->icode};
    }

private:
    const ResidueRenumbering& renumbering_;
};

FiledItems::iterator find_item(FiledItems& items, const std::string& name) {
    return std::find_if(items.begin(), items.end(),
                        [&name](const auto& item) { return lower(item.first) == lower(name); });
}

void erase_item(FiledItems* items, const std::string& name) {
    if (items == nullptr) return;
    const auto it = find_item(*items, name);
    if (it != items->end()) items->erase(it);
}

/// The text filed for \p name; empty when the item is absent or null.
std::string filed_text(FiledItems& items, const std::string& name) {
    const auto it = find_item(items, name);
    return it == items.end() || raw_is_null(it->second) ? std::string() : text_from_raw(it->second);
}

/// The whole of \p text as an int.
std::optional<int> whole_int(const std::string& text) {
    int value = 0;
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    if (error != std::errc() || end != text.data() + text.size()) return std::nullopt;
    return value;
}

/// The items that name one residue in a row of an mmCIF category.
struct ResidueItems {
    const char* name; ///< null where the category gives the residue no name
    const char* chain;
    const char* number;
    /// The insertion code; items after the first are further ones the dictionary has for it.
    std::vector<const char*> codes;
    /// Holds the same number, unless the depositor gave the residue another one.
    const char* copy = nullptr;
};

/// An owned category whose rows name residues by their author numbers.
struct NumberedCategory {
    const char* category;
    /// What DroppedRecord::record says for a row the model does not hold.
    const char* record;
    std::vector<ResidueItems> residues;
};

/// Every author residue number that the PDBx/mmCIF dictionary (5.362) defines in an owned category
/// (carrier_specs), in the order of the families in a PDB file. Numbers of the entity's sequence
/// (label_seq_id, seq_num, ndb_seq_num, pdbx_beg_seq_num) and of a database are not among them.
const std::vector<NumberedCategory>& numbered_categories() {
    static const std::vector<NumberedCategory> CATEGORIES = {
        {"_pdbx_unobs_or_zero_occ_residues",
         "REMARK 465",
         {{"auth_comp_id", "auth_asym_id", "auth_seq_id", {"PDB_ins_code"}}}},
        {"_pdbx_unobs_or_zero_occ_atoms",
         "REMARK 470",
         {{"auth_comp_id", "auth_asym_id", "auth_seq_id", {"PDB_ins_code"}}}},
        {"_struct_ref_seq",
         "DBREF",
         {{nullptr, "pdbx_strand_id", "pdbx_auth_seq_align_beg", {"pdbx_seq_align_beg_ins_code"}},
          {nullptr, "pdbx_strand_id", "pdbx_auth_seq_align_end", {"pdbx_seq_align_end_ins_code"}}}},
        {"_struct_ref_seq_dif",
         "SEQADV",
         {{"mon_id", "pdbx_pdb_strand_id", "pdbx_auth_seq_num", {"pdbx_pdb_ins_code"}}}},
        {"_pdbx_struct_mod_residue",
         "MODRES",
         {{"auth_comp_id", "auth_asym_id", "auth_seq_id", {"PDB_ins_code"}}}},
        // The model holds the helices, so the other rows are turns and strands.
        {"_struct_conf",
         "_struct_conf",
         {{"beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id", {"pdbx_beg_PDB_ins_code"}},
          {"end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id", {"pdbx_end_PDB_ins_code"}}}},
        {"_struct_sheet_range",
         "SHEET",
         {{"beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id", {"pdbx_beg_PDB_ins_code"}},
          {"end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id", {"pdbx_end_PDB_ins_code"}}}},
        {"_pdbx_struct_sheet_hbond",
         "SHEET",
         {{"range_1_auth_comp_id",
           "range_1_auth_asym_id",
           "range_1_auth_seq_id",
           {"range_1_PDB_ins_code"}},
          {"range_2_auth_comp_id",
           "range_2_auth_asym_id",
           "range_2_auth_seq_id",
           {"range_2_PDB_ins_code"}}}},
        {"_struct_conn",
         "LINK",
         {{"ptnr1_auth_comp_id",
           "ptnr1_auth_asym_id",
           "ptnr1_auth_seq_id",
           {"pdbx_ptnr1_PDB_ins_code"}},
          {"ptnr2_auth_comp_id",
           "ptnr2_auth_asym_id",
           "ptnr2_auth_seq_id",
           {"pdbx_ptnr2_PDB_ins_code"}},
          {"pdbx_ptnr3_auth_comp_id",
           "pdbx_ptnr3_auth_asym_id",
           "pdbx_ptnr3_auth_seq_id",
           {"pdbx_ptnr3_PDB_ins_code", "pdbx_ptnr3_auth_ins_code"}}}},
        {"_struct_mon_prot_cis",
         "CISPEP",
         {{"auth_comp_id",
           "auth_asym_id",
           "auth_seq_id",
           {"pdbx_PDB_ins_code", "pdbx_auth_ins_code"}},
          {"pdbx_auth_comp_id_2",
           "pdbx_auth_asym_id_2",
           "pdbx_auth_seq_id_2",
           {"pdbx_PDB_ins_code_2", "pdbx_auth_ins_code_2"}}}},
        {"_struct_site",
         "SITE",
         {{"pdbx_auth_comp_id", "pdbx_auth_asym_id", "pdbx_auth_seq_id", {"pdbx_auth_ins_code"}}}},
        {"_struct_site_gen",
         "SITE",
         {{"auth_comp_id", "auth_asym_id", "auth_seq_id", {"pdbx_auth_ins_code"}}}},
        {"_pdbx_poly_seq_scheme",
         "_pdbx_poly_seq_scheme",
         {{"pdb_mon_id", "pdb_strand_id", "pdb_seq_num", {"pdb_ins_code"}, "auth_seq_num"}}}};
    return CATEGORIES;
}

const NumberedCategory& numbered_category(const std::string& name) {
    for (const NumberedCategory& c : numbered_categories()) {
        if (name == c.category) return c;
    }
    throw std::logic_error("io: renumber_residues: no author numbers are listed for " + name);
}

/// The items that carry a residue the model holds, and the rows that have them.
struct Carrier {
    const ResidueItems* items;
    std::vector<FiledItems*> rows; ///< the filed items of the rows, where there are any
};

/// The carrier of the residue at \p index in the rows of \p category.
Carrier carrier(const std::string& category, std::size_t index, std::vector<FiledItems*> rows) {
    return {&numbered_category(category).residues.at(index), std::move(rows)};
}

/// The raw value of an insertion code; null for a blank.
std::string raw_code(char icode) {
    return icode == ' ' ? RAW_UNKNOWN : raw_from_text(std::string(1, icode));
}

/// Gives \p items the text \p chain for the item \p name, where that is not what it has.
void set_chain(FiledItems& items, const char* name, const std::string& chain) {
    const auto it = find_item(items, name);
    if (it != items.end() && text_from_raw(it->second) != chain) it->second = raw_from_text(chain);
}

/// Gives the residues that \p residues finds in \p items their new places. A null or a text that is
/// no number names no residue, but the chain beside it still changes. When a residue has no place,
/// nothing changes and it is returned.
std::optional<ResidueId> move_items(FiledItems& items, const std::vector<ResidueItems>& residues,
                                    const ResidueMap& map) {
    struct Move {
        const ResidueItems* names;
        ResidueId id;
        std::optional<int> number;
        ResiduePlace to;
    };
    // Two residues can share an item (the chain of _struct_ref_seq), so all are read first.
    std::vector<Move> moves;
    for (const ResidueItems& names : residues) {
        std::optional<int> number = whole_int(filed_text(items, names.number));
        if (!number && names.copy != nullptr) number = whole_int(filed_text(items, names.copy));
        ResidueId id{filed_text(items, names.chain), number.value_or(0), ' ',
                     names.name == nullptr ? std::string() : filed_text(items, names.name)};
        if (!number) {
            if (id.chain.empty()) continue;
            const std::optional<std::string> chain = map.PlaceChain(id.chain);
            if (!chain) return id;
            moves.push_back({&names, id, number, {*chain, 0, ' '}});
            continue;
        }
        // Without the item, a row does not say which chain it means, a blank one included.
        const bool has_chain = find_item(items, names.chain) != items.end();
        if (!has_chain && map.PlaceChain("") != std::optional<std::string>("")) continue;
        for (const char* code : names.codes) {
            const std::string text = filed_text(items, code);
            if (id.icode == ' ' && !text.empty()) id.icode = text[0];
        }
        const std::optional<ResiduePlace> to = map.Place(id);
        if (!to) return id;
        moves.push_back({&names, id, number, *to});
    }
    for (const Move& move : moves) {
        const ResidueItems& names = *move.names;
        if (move.to.chain != move.id.chain) set_chain(items, names.chain, move.to.chain);
        if (!move.number) continue;
        for (const char* name : {names.number, names.copy}) {
            if (name != nullptr && whole_int(filed_text(items, name)) == move.number)
                find_item(items, name)->second = std::to_string(move.to.number);
        }
        if (move.to.icode == move.id.icode) continue;
        bool written = false;
        for (const char* code : names.codes) {
            const auto it = find_item(items, code);
            if (it == items.end()) continue;
            it->second = raw_code(move.to.icode);
            written = true;
        }
        if (!written && move.to.icode != ' ')
            items.emplace_back(names.codes.front(), raw_code(move.to.icode));
    }
    return std::nullopt;
}

/// One residue a record names, by the fields that hold it.
struct NamedResidue {
    ResidueId id;
    std::string* chain;
    int* number;
    char* icode;
    Carrier carrier;
    /// False where the format gives the residue no name (DBREF), so an empty one says nothing.
    bool has_name = true;
    /// True where the record is of a chain even if it names no residue in it.
    bool has_chain = false;
};

NamedResidue named(ResidueId& id, Carrier carrier) {
    return {id, &id.chain, &id.seq_num, &id.icode, std::move(carrier)};
}

/// False for a field that names no residue. The readers store such a field as number 0: with an
/// empty name in an absent registration or a SEQADV deletion, and with the null (or text that is
/// no number) filed for its item when it came from mmCIF. 0 is a residue number otherwise.
bool names_residue(const NamedResidue& r) {
    if (*r.number != 0) return true;
    if (r.has_name && r.id.name.empty()) return false;
    return std::none_of(r.carrier.rows.begin(), r.carrier.rows.end(), [&r](FiledItems* items) {
        return items != nullptr && find_item(*items, r.carrier.items->number) != items->end();
    });
}

/// True for a field that names neither a residue nor a chain, such as the registration of a sheet's
/// first strand. It is not a residue of the blank chain.
bool names_nothing(const NamedResidue& r) {
    return !r.has_chain && r.id.chain.empty() && !names_residue(r);
}

/// The chain filed for \p r beside a record; empty when none is.
std::string filed_chain(const NamedResidue& r, FiledItems* items) {
    return items == nullptr ? std::string() : filed_text(*items, r.carrier.items->chain);
}

/// Gives the residues of one record their new places. When one has no place, nothing changes
/// and that residue is returned.
std::optional<ResidueId> move_residues(const std::vector<NamedResidue>& residues,
                                       const ResidueMap& map) {
    struct Move {
        std::optional<std::string> chain;
        std::optional<Position> position;
        std::vector<std::string> filed_chains; ///< for the rows of the carrier
    };
    // Two residues can share a field (the chain of a DBREF), so all are read first.
    std::vector<Move> moves;
    moves.reserve(residues.size());
    for (const NamedResidue& r : residues) {
        Move move;
        if (names_residue(r)) {
            std::optional<ResiduePlace> to = map.Place(r.id);
            if (!to) return r.id;
            move.chain = std::move(to->chain);
            move.position = Position{to->number, to->icode};
        } else if (!names_nothing(r)) {
            move.chain = map.PlaceChain(r.id.chain);
            if (!move.chain) return r.id;
        }
        for (FiledItems* items : r.carrier.rows) {
            const std::string chain = filed_chain(r, items);
            const auto to = chain.empty() ? chain : map.PlaceChain(chain);
            if (!to) return r.id;
            move.filed_chains.push_back(*to);
        }
        moves.push_back(std::move(move));
    }
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const NamedResidue& r = residues[i];
        const Move& move = moves[i];
        for (std::size_t k = 0; k < r.carrier.rows.size(); ++k) {
            if (!move.filed_chains[k].empty())
                set_chain(*r.carrier.rows[k], r.carrier.items->chain, move.filed_chains[k]);
        }
        if (move.chain) *r.chain = *move.chain;
        if (!move.position) continue;
        const bool new_code = *r.icode != move.position->icode;
        *r.number = move.position->number;
        *r.icode = move.position->icode;
        for (FiledItems* items : r.carrier.rows) {
            if (items == nullptr) continue;
            // The writer prefers a filed value over the model's, and a filed null over a model
            // value that is the default, so either would bring the old one back.
            const ResidueItems& names = *r.carrier.items;
            if (*r.number == 0) erase_item(items, names.number);
            if (!new_code) continue;
            if (!filed_text(*items, names.codes.front()).empty())
                erase_item(items, names.codes.front());
            for (std::size_t k = 1; k < names.codes.size(); ++k) {
                const auto it = find_item(*items, names.codes[k]);
                if (it != items->end()) it->second = raw_code(*r.icode);
            }
        }
    }
    return std::nullopt;
}

/// SSBOND serials as the mmCIF reader counts them: one for each residue pair.
std::vector<int> counted_serials(const std::vector<Connection>& connections) {
    std::vector<int> out;
    int count = 0;
    for (std::size_t i = 0; i < connections.size(); ++i) {
        const Connection& c = connections[i];
        if (c.type != "disulf") {
            out.push_back(c.serial);
            continue;
        }
        std::size_t first = 0;
        while (first < i && !(connections[first].type == "disulf" &&
                              same_residue(connections[first].p1.res, c.p1.res) &&
                              same_residue(connections[first].p2.res, c.p2.res))) {
            ++first;
        }
        out.push_back(first < i ? out[first] : ++count);
    }
    return out;
}

/// What renumber_residues throws when two residues would become one. The arguments are het_keys.
std::invalid_argument residues_meet(const std::string& first, const std::string& second,
                                    const std::string& to) {
    return std::invalid_argument("io: renumber_residues: residues " + first + " and " + second +
                                 " would both become " + to);
}

/// The edit of a Structure that holds copies of the header families and nothing else.
class HeaderEdit {
public:
    /// The arguments of edit_header_residues.
    HeaderEdit(Structure& header, const ResidueMap& map,
               std::map<std::string, std::string> het_keys, ObservedResidues observed)
        : s_(header), map_(map), het_keys_(std::move(het_keys)), observed_(std::move(observed)) {
        for (const auto& [from, to] : het_keys_) het_sources_[to].insert(from);
    }

    /// Edits every family, in the order a PDB file has them.
    std::vector<DroppedRecord> Run() {
        MissingResidues();
        WholeRows("_pdbx_unobs_or_zero_occ_residues");
        MissingAtoms();
        WholeRows("_pdbx_unobs_or_zero_occ_atoms");
        DbRefs();
        WholeRows("_struct_ref_seq");
        SeqAdvs();
        WholeRows("_struct_ref_seq_dif");
        ModifiedResidues();
        WholeRows("_pdbx_struct_mod_residue");
        Het();
        Helices();
        WholeRows("_struct_conf");
        Sheets();
        WholeRows("_struct_sheet_range");
        WholeRows("_pdbx_struct_sheet_hbond");
        Connections();
        WholeRows("_struct_conn");
        CisPeps();
        WholeRows("_struct_mon_prot_cis");
        Sites();
        WholeRows("_struct_site");
        WholeRows("_struct_site_gen");
        WholeRows("_pdbx_poly_seq_scheme");
        UnmodelledNumbers();
        ObservedSchemeRows();
        return std::move(dropped_);
    }

private:
    /// The rows filed for \p category, taken out of the structure.
    FiledRows Take(const std::string& category) {
        const auto it = s_.extra_items.find(category);
        if (it == s_.extra_items.end()) return {};
        FiledRows rows = std::move(it->second);
        s_.extra_items.erase(it);
        return rows;
    }

    void Drop(const std::string& record, const ResidueId& residue) {
        dropped_.push_back({record, residue});
    }

    /// Edits the records of a category keyed by identity_keys. \p rows_of(record) is the
    /// number of its rows, \p residues_of(record, rows) what it names, and
    /// \p drop(record, residue) reports a record without a place, which is removed.
    template <typename T, typename RowsOf, typename ResiduesOf, typename OnDrop>
    void Records(std::vector<T>& records, const std::string& category, RowsOf rows_of,
                 ResiduesOf residues_of, OnDrop drop) {
        const std::vector<std::string> keys = identity_keys(s_, category);
        FiledRows filed = Take(category);
        std::vector<T> left;
        std::vector<std::string> left_keys;
        std::size_t row = 0;
        for (T& record : records) {
            const std::size_t end = row + rows_of(record);
            std::vector<FiledItems*> rows;
            for (std::size_t i = row; i < end; ++i) {
                const auto it = filed.find(keys[i]);
                rows.push_back(it == filed.end() ? nullptr : &it->second);
            }
            if (const auto lost = move_residues(residues_of(record, rows), map_)) {
                drop(record, *lost);
            } else {
                left.push_back(std::move(record));
                left_keys.insert(left_keys.end(), keys.begin() + static_cast<std::ptrdiff_t>(row),
                                 keys.begin() + static_cast<std::ptrdiff_t>(end));
            }
            row = end;
        }
        records = std::move(left);
        if (filed.empty()) return;
        // The new keys are the ones a reader gives these records, which has nothing filed yet.
        const std::vector<std::string> new_keys = identity_keys(s_, category);
        FiledRows moved;
        for (std::size_t i = 0; i < left_keys.size(); ++i) {
            const auto it = filed.find(left_keys[i]);
            if (it != filed.end()) moved.emplace(new_keys[i], std::move(it->second));
        }
        if (!moved.empty()) s_.extra_items[category] = std::move(moved);
    }

    /// Records for a family with one row for each record and one PDB record name.
    template <typename T, typename ResiduesOf>
    void OneRowRecords(std::vector<T>& records, const std::string& category,
                       const std::string& name, ResiduesOf residues_of) {
        Records(
            records, category, [](const T&) { return std::size_t{1}; }, residues_of,
            [&](const T&, const ResidueId& lost) { Drop(name, lost); });
    }

    void MissingResidues() {
        OneRowRecords(s_.missing_residues, "_pdbx_unobs_or_zero_occ_residues", "REMARK 465",
                      [](MissingResidue& m, const std::vector<FiledItems*>& rows) {
                          return std::vector{
                              named(m.res, carrier("_pdbx_unobs_or_zero_occ_residues", 0, rows))};
                      });
    }

    void MissingAtoms() {
        using Missing = structure::MissingAtoms;
        Records(
            s_.missing_atoms, "_pdbx_unobs_or_zero_occ_atoms",
            [](const Missing& m) { return m.atoms.size(); },
            [](Missing& m, const std::vector<FiledItems*>& rows) {
                return std::vector{named(m.res, carrier("_pdbx_unobs_or_zero_occ_atoms", 0, rows))};
            },
            [this](const Missing&, const ResidueId& lost) { Drop("REMARK 470", lost); });
    }

    void DbRefs() {
        OneRowRecords(s_.dbrefs, "_struct_ref_seq", "DBREF",
                      [](DbRef& d, const std::vector<FiledItems*>& rows) {
                          return std::vector<NamedResidue>{{{d.chain, d.seq_begin, d.ins_begin, ""},
                                                            &d.chain,
                                                            &d.seq_begin,
                                                            &d.ins_begin,
                                                            carrier("_struct_ref_seq", 0, rows),
                                                            false,
                                                            true},
                                                           {{d.chain, d.seq_end, d.ins_end, ""},
                                                            &d.chain,
                                                            &d.seq_end,
                                                            &d.ins_end,
                                                            carrier("_struct_ref_seq", 1, rows),
                                                            false,
                                                            true}};
                      });
    }

    void SeqAdvs() {
        OneRowRecords(s_.seqadvs, "_struct_ref_seq_dif", "SEQADV",
                      [](SeqAdv& a, const std::vector<FiledItems*>& rows) {
                          // A deletion names the chain and no residue.
                          NamedResidue r = named(a.res, carrier("_struct_ref_seq_dif", 0, rows));
                          r.has_chain = true;
                          return std::vector{std::move(r)};
                      });
    }

    void ModifiedResidues() {
        OneRowRecords(
            s_.modres, "_pdbx_struct_mod_residue", "MODRES",
            [](ModRes& m, const std::vector<FiledItems*>& rows) {
                return std::vector{named(m.res, carrier("_pdbx_struct_mod_residue", 0, rows))};
            });
    }

    /// The new het_key of a het_key; empty when the residue has no place, which is reported once
    /// for each residue. Only a residue the models lack takes its fields from the key: the name
    /// follows the last space, the number and code the one before. A digit used as an insertion
    /// code reads as part of the number there.
    std::string NewHetKey(const std::string& key) {
        const auto known = het_keys_.find(key);
        if (known != het_keys_.end()) return known->second;
        const std::size_t name = key.rfind(' ');
        const std::size_t number =
            name == std::string::npos || name == 0 ? std::string::npos : key.rfind(' ', name - 1);
        if (number == std::string::npos) return key;
        ResidueId id;
        id.chain = key.substr(0, number);
        id.name = key.substr(name + 1);
        std::string digits = key.substr(number + 1, name - number - 1);
        if (!whole_int(digits) && !digits.empty()) {
            id.icode = digits.back();
            digits.pop_back();
        }
        const std::optional<int> value = whole_int(digits);
        if (!value) return key;
        id.seq_num = *value;
        return PlaceHet(id) ? het_key(id) : std::string();
    }

    /// Moves \p id; false when it has no place, which is reported once for each residue.
    bool PlaceHet(ResidueId& id) {
        const std::optional<ResiduePlace> to = map_.Place(id);
        if (!to) {
            if (lost_het_.insert(het_key(id)).second) Drop("HET", id);
            return false;
        }
        id.chain = to->chain;
        id.seq_num = to->number;
        id.icode = to->icode;
        return true;
    }

    /// Notes that HET data of the het_key \p from goes to \p to. Another residue with that key,
    /// one of the models included, would share the data or lose its own, so it is refused.
    void MoveHetData(const std::string& from, const std::string& to) {
        std::set<std::string>& sources = het_sources_[to];
        sources.insert(from);
        if (sources.size() > 1) throw residues_meet(*sources.begin(), *sources.rbegin(), to);
    }

    template <typename T>
    void HetMap(std::map<std::string, T>& values) {
        std::map<std::string, T> moved;
        for (auto& [key, value] : values) {
            const std::string new_key = NewHetKey(key);
            if (new_key.empty()) continue;
            MoveHetData(key, new_key);
            moved.emplace(new_key, std::move(value));
        }
        values = std::move(moved);
    }

    void Het() {
        HetMap(s_.het_text);
        HetMap(s_.het_atom_counts);
        VerbatimHet();
    }

    /// The chain of the residue \p id of a HET record: of those its column can stand for, the one
    /// whose atoms have the residue, else the first.
    std::string ChainOfColumn(ResidueId id) const {
        const std::vector<std::string> chains = map_.ChainsOfColumn(id.chain);
        for (const std::string& chain : chains) {
            id.chain = chain;
            if (het_keys_.count(het_key(id)) != 0) return chain;
        }
        return chains.front();
    }

    /// The HET records kept verbatim. Alone among the families, HET can have some beside the ones
    /// the writer derives (a repeat, or a residue without HETATM atoms), and a file must not give
    /// one residue both numbers.
    void VerbatimHet() {
        constexpr std::size_t CHAIN = 6; // column 13, in a value that starts at column 7
        constexpr std::size_t NUMBER = 7;
        constexpr std::size_t WIDTH = 4;
        std::vector<PdbRecord> records;
        std::vector<int> positions;
        std::vector<int> removed; // positions among the HET records of the source
        for (std::size_t i = 0; i < s_.extra_pdb_records.size(); ++i) {
            PdbRecord record = std::move(s_.extra_pdb_records[i]);
            const std::optional<int> position = i < s_.extra_pdb_positions.size()
                                                    ? std::optional(s_.extra_pdb_positions[i])
                                                    : std::nullopt;
            if (std::optional<ResidueId> named = het_record_residue(record)) {
                ResidueId id = std::move(*named);
                id.chain = ChainOfColumn(id);
                const ResidueId old = id;
                if (!PlaceHet(id) || !map_.ColumnNames(id.chain)) {
                    if (position && *position >= 0) removed.push_back(*position);
                    continue;
                }
                MoveHetData(het_key(old), het_key(id));
                std::string& value = record.second;
                value.resize(std::max(value.size(), NUMBER + WIDTH + 1), ' ');
                std::array<char, 16> text{};
                std::snprintf(text.data(), text.size(), "%4d%c", id.seq_num, id.icode);
                value.replace(NUMBER, WIDTH + 1, text.data());
                // The column holds one character. ChainsOfColumn finds a longer id again.
                if (id.chain != old.chain) value[CHAIN] = id.chain.empty() ? ' ' : id.chain[0];
                value.erase(value.find_last_not_of(' ') + 1);
            }
            if (position) positions.push_back(*position);
            records.push_back(std::move(record));
        }
        // A position counts the records of its tag, so those after a removed one move up.
        for (std::size_t i = 0; i < positions.size(); ++i) {
            if (trim_tag(records[i].first) != "HET") continue;
            positions[i] -= static_cast<int>(
                std::count_if(removed.begin(), removed.end(),
                              [at = positions[i]](int gone) { return gone < at; }));
        }
        s_.extra_pdb_records = std::move(records);
        s_.extra_pdb_positions = std::move(positions);
    }

    void Helices() {
        // The mmCIF reader numbers helices by position. A gap would make the PDB pairs disagree
        // with the MMCIF block written beside them, and from_oemol would then drop the block's
        // metadata.
        const auto counted = [this] {
            for (std::size_t i = 0; i < s_.helices.size(); ++i) {
                if (s_.helices[i].serial != static_cast<int>(i) + 1) return false;
            }
            return true;
        };
        const bool was_counted = counted();
        OneRowRecords(s_.helices, "_struct_conf", "HELIX",
                      [](Helix& h, const std::vector<FiledItems*>& rows) {
                          return std::vector{named(h.begin, carrier("_struct_conf", 0, rows)),
                                             named(h.end, carrier("_struct_conf", 1, rows))};
                      });
        if (!was_counted || counted()) return;
        // The serial is part of a full identity key, so the filed rows follow it.
        const std::vector<std::string> keys = identity_keys(s_, "_struct_conf");
        FiledRows filed = Take("_struct_conf");
        for (std::size_t i = 0; i < s_.helices.size(); ++i)
            s_.helices[i].serial = static_cast<int>(i) + 1;
        const std::vector<std::string> new_keys = identity_keys(s_, "_struct_conf");
        for (std::size_t i = 0; i < keys.size(); ++i) {
            const auto it = filed.find(keys[i]);
            if (it != filed.end())
                s_.extra_items["_struct_conf"].emplace(new_keys[i], std::move(it->second));
        }
    }

    /// The filed rows of the sheet categories keyed by strand numbers.
    struct SheetRows {
        FiledRows range, order, hbond;
    };

    static std::string RangeKey(const Sheet& sheet, std::size_t k) {
        return compose_key({sheet.id, strand_range_id(sheet.strands[k])});
    }
    static std::string PairKey(const Sheet& sheet, std::size_t k) {
        return compose_key(
            {sheet.id, strand_range_id(sheet.strands[k - 1]), strand_range_id(sheet.strands[k])});
    }

    void Sheets() {
        SheetRows old_rows{Take("_struct_sheet_range"), Take("_struct_sheet_order"),
                           Take("_pdbx_struct_sheet_hbond")};
        SheetRows new_rows;
        std::vector<Sheet> left;
        for (Sheet& sheet : s_.sheets) {
            const bool had_strands = !sheet.strands.empty();
            OneSheet(sheet, old_rows, new_rows);
            if (!had_strands || !sheet.strands.empty()) left.push_back(std::move(sheet));
        }
        s_.sheets = std::move(left);
        if (!new_rows.range.empty())
            s_.extra_items["_struct_sheet_range"] = std::move(new_rows.range);
        if (!new_rows.order.empty())
            s_.extra_items["_struct_sheet_order"] = std::move(new_rows.order);
        if (!new_rows.hbond.empty())
            s_.extra_items["_pdbx_struct_sheet_hbond"] = std::move(new_rows.hbond);
    }

    static void ClearRegistration(Strand& strand) {
        strand.cur_atom.clear();
        strand.cur = ResidueId();
        strand.prev_atom.clear();
        strand.prev = ResidueId();
    }

    /// True when \p r, or what is filed for it, names a chain that goes.
    bool LosesChain(const NamedResidue& r) const {
        if (!names_nothing(r) && !map_.PlaceChain(r.id.chain)) return true;
        return std::any_of(r.carrier.rows.begin(), r.carrier.rows.end(),
                           [&r, this](FiledItems* items) {
                               const std::string chain = filed_chain(r, items);
                               return !chain.empty() && !map_.PlaceChain(chain);
                           });
    }

    void OneSheet(Sheet& sheet, SheetRows& old_rows, SheetRows& new_rows) {
        const auto take = [](FiledRows& rows, const std::string& key) {
            const auto it = rows.find(key);
            if (it == rows.end()) return FiledItems();
            FiledItems items = std::move(it->second);
            rows.erase(it);
            return items;
        };
        struct Left {
            Strand strand;
            FiledItems range, order, hbond;
        };
        std::vector<Left> left;
        const std::size_t count = sheet.strands.size();
        bool after_removed = false;
        int sense = 1; // of the strand before this one, relative to the last strand left
        for (std::size_t k = 0; k < count; ++k) {
            Left row;
            row.range = take(old_rows.range, RangeKey(sheet, k));
            if (k > 0) {
                row.order = take(old_rows.order, PairKey(sheet, k));
                row.hbond = take(old_rows.hbond, PairKey(sheet, k));
            }
            Strand& st = sheet.strands[k];
            const NamedResidue cur =
                named(st.cur, carrier("_pdbx_struct_sheet_hbond", 1, {&row.hbond}));
            const NamedResidue prev =
                named(st.prev, carrier("_pdbx_struct_sheet_hbond", 0, {&row.hbond}));
            // The registration is of this strand and the one before it, so a chain that goes with
            // the other strand does not take this one along.
            if (LosesChain(cur) || LosesChain(prev)) {
                ClearRegistration(st);
                row.hbond.clear();
            }
            const auto lost =
                move_residues({named(st.begin, carrier("_struct_sheet_range", 0, {&row.range})),
                               named(st.end, carrier("_struct_sheet_range", 1, {&row.range})),
                               named(st.cur, cur.carrier), named(st.prev, prev.carrier)},
                              map_);
            sense *= st.sense;
            if (lost) {
                Drop("SHEET", *lost);
                after_removed = true;
                continue;
            }
            row.strand = st;
            if (after_removed) {
                row.strand.sense = left.empty() ? 0 : sense;
                ClearRegistration(row.strand);
                row.order.clear();
                row.hbond.clear();
            }
            left.push_back(std::move(row));
            after_removed = false;
            sense = 1;
        }

        const bool renumbered = left.size() != count;
        sheet.strands.clear();
        for (std::size_t k = 0; k < left.size(); ++k) {
            sheet.strands.push_back(std::move(left[k].strand));
            if (!renumbered) continue;
            sheet.strands[k].strand = static_cast<int>(k) + 1;
            // Range ids as the file gave them would replace the new numbers.
            erase_item(&left[k].range, "id");
            for (FiledItems* items : {&left[k].order, &left[k].hbond}) {
                erase_item(items, "range_id_1");
                erase_item(items, "range_id_2");
            }
        }
        for (std::size_t k = 0; k < left.size(); ++k) {
            if (!left[k].range.empty())
                new_rows.range.emplace(RangeKey(sheet, k), std::move(left[k].range));
            if (k == 0) continue;
            if (!left[k].order.empty())
                new_rows.order.emplace(PairKey(sheet, k), std::move(left[k].order));
            if (!left[k].hbond.empty())
                new_rows.hbond.emplace(PairKey(sheet, k), std::move(left[k].hbond));
        }
        if (!renumbered) return;
        if (sheet.num_strands > 0) sheet.num_strands = static_cast<int>(sheet.strands.size());
        // Rows kept whole name strands by the numbers they had. A reader could take one for a
        // strand that now has that number, with the residues of its old registration.
        EraseExtraRows("_struct_sheet_order", "sheet_id", sheet.id);
        EraseExtraRows("_pdbx_struct_sheet_hbond", "sheet_id", sheet.id);
        if (sheet.strands.empty()) EraseExtraRows("_struct_sheet", "id", sheet.id);
    }

    /// Removes the rows kept whole in \p category whose \p item is \p value.
    void EraseExtraRows(const std::string& category, const std::string& item,
                        const std::string& value) {
        for (RawCategory& raw : s_.extra_rows) {
            if (lower(raw.name) != lower(category)) continue;
            const auto at = std::find_if(raw.items.begin(), raw.items.end(), [&](const auto& name) {
                return lower(name) == lower(item);
            });
            if (at == raw.items.end()) continue;
            const auto column = static_cast<std::size_t>(at - raw.items.begin());
            raw.rows.erase(std::remove_if(raw.rows.begin(), raw.rows.end(),
                                          [&](const std::vector<std::string>& row) {
                                              return column < row.size() &&
                                                     text_from_raw(row[column]) == value;
                                          }),
                           raw.rows.end());
        }
        EraseEmptyExtraRows();
    }

    void EraseEmptyExtraRows() {
        s_.extra_rows.erase(std::remove_if(s_.extra_rows.begin(), s_.extra_rows.end(),
                                           [](const RawCategory& raw) { return raw.rows.empty(); }),
                            s_.extra_rows.end());
    }

    /// Edits the rows of \p category kept whole. A row that names a residue without a place is
    /// removed and reported.
    void WholeRows(const std::string& category) {
        const NumberedCategory& numbered = numbered_category(category);
        std::set<std::string> lost_atoms;
        for (RawCategory& raw : s_.extra_rows) {
            if (lower(raw.name) != category) continue;
            std::vector<std::vector<std::string>> left;
            for (std::vector<std::string>& values : raw.rows) {
                values.resize(raw.items.size(), RAW_UNKNOWN);
                FiledItems items;
                for (std::size_t i = 0; i < values.size(); ++i)
                    items.emplace_back(raw.items[i], std::move(values[i]));
                if (const auto lost = move_items(items, numbered.residues, map_)) {
                    ReportRow(numbered, items, *lost, lost_atoms);
                    continue;
                }
                // A new insertion code can need a column the rows did not have.
                for (std::size_t i = raw.items.size(); i < items.size(); ++i)
                    raw.items.push_back(items[i].first);
                std::vector<std::string> row;
                for (auto& item : items) row.push_back(std::move(item.second));
                left.push_back(std::move(row));
            }
            for (std::vector<std::string>& row : left) row.resize(raw.items.size(), RAW_UNKNOWN);
            raw.rows = std::move(left);
        }
        EraseEmptyExtraRows();
    }

    /// Reports a row removed from \p numbered. The rows of the missing atoms of one residue in one
    /// model give one entry, as the ones the model holds do; \p lost_atoms has those reported.
    void ReportRow(const NumberedCategory& numbered, FiledItems& items, const ResidueId& lost,
                   std::set<std::string>& lost_atoms) {
        const std::string category = numbered.category;
        if (category == "_pdbx_unobs_or_zero_occ_atoms" &&
            !lost_atoms.insert(filed_text(items, "PDB_model_num") + " " + het_key(lost)).second) {
            return;
        }
        const bool bridge =
            category == "_struct_conn" && lower(filed_text(items, "conn_type_id")) == "disulf";
        Drop(bridge ? "SSBOND" : numbered.record, lost);
    }

    void Connections() {
        const auto counted = [this] {
            const std::vector<int> serials = counted_serials(s_.connections);
            return std::equal(serials.begin(), serials.end(), s_.connections.begin(),
                              [](int serial, const Connection& c) { return serial == c.serial; });
        };
        // As for helices; the serial is in no identity key, so nothing filed depends on it.
        const bool was_counted = counted();
        std::vector<Connection> lost_bridges;
        std::vector<ResidueId> lost_links;
        Records(
            s_.connections, "_struct_conn", [](const Connection&) { return std::size_t{1}; },
            [](Connection& c, const std::vector<FiledItems*>& rows) {
                return std::vector{named(c.p1.res, carrier("_struct_conn", 0, rows)),
                                   named(c.p2.res, carrier("_struct_conn", 1, rows))};
            },
            [&](const Connection& c, const ResidueId& lost) {
                if (c.type != "disulf") {
                    lost_links.push_back(lost);
                    return;
                }
                // One SSBOND record stands for the rows of a bridge's alternate locations.
                const bool repeated = std::any_of(
                    lost_bridges.begin(), lost_bridges.end(), [&c](const Connection& o) {
                        return same_residue(o.p1.res, c.p1.res) && same_residue(o.p2.res, c.p2.res);
                    });
                if (repeated) return;
                lost_bridges.push_back(c);
                Drop("SSBOND", lost);
            });
        for (const ResidueId& lost : lost_links) Drop("LINK", lost);
        if (!was_counted) return;
        const std::vector<int> serials = counted_serials(s_.connections);
        for (std::size_t i = 0; i < serials.size(); ++i) s_.connections[i].serial = serials[i];
    }

    void CisPeps() {
        OneRowRecords(s_.cispeps, "_struct_mon_prot_cis", "CISPEP",
                      [](CisPep& c, const std::vector<FiledItems*>& rows) {
                          return std::vector{
                              named(c.pep1, carrier("_struct_mon_prot_cis", 0, rows)),
                              named(c.pep2, carrier("_struct_mon_prot_cis", 1, rows))};
                      });
    }

    void Sites() {
        const std::string category = "_struct_site_gen";
        const std::vector<std::string> keys = identity_keys(s_, category);
        FiledRows filed = Take(category);
        std::vector<FiledItems> left_items; // one for each residue left, over all sites
        std::vector<Site> left;
        std::size_t row = 0;
        for (Site& site : s_.sites) {
            const std::size_t count = site.residues.size();
            const std::size_t first = left_items.size();
            std::vector<ResidueId> residues;
            for (ResidueId& residue : site.residues) {
                const auto it = filed.find(keys[row++]);
                FiledItems items = it == filed.end() ? FiledItems() : std::move(it->second);
                if (const auto lost = move_residues(
                        {named(residue, carrier("_struct_site_gen", 0, {&items}))}, map_)) {
                    Drop("SITE", *lost);
                    continue;
                }
                residues.push_back(std::move(residue));
                left_items.push_back(std::move(items));
            }
            site.residues = std::move(residues);
            if (site.residues.size() == count) {
                left.push_back(std::move(site));
            } else if (site.residues.empty()) {
                EraseExtraRows("_struct_site", "id", site.id);
            } else {
                for (std::size_t i = first; i < left_items.size(); ++i)
                    SetCount(left_items[i], "pdbx_num_res", site.residues.size());
                const auto sites = s_.extra_items.find("_struct_site");
                if (sites != s_.extra_items.end()) {
                    const auto items = sites->second.find(compose_key({site.id}));
                    if (items != sites->second.end())
                        SetCount(items->second, "pdbx_num_residues", site.residues.size());
                }
                left.push_back(std::move(site));
            }
        }
        s_.sites = std::move(left);
        const std::vector<std::string> new_keys = identity_keys(s_, category);
        for (std::size_t i = 0; i < left_items.size(); ++i) {
            if (!left_items[i].empty())
                s_.extra_items[category].emplace(new_keys[i], std::move(left_items[i]));
        }
    }

    static void SetCount(FiledItems& items, const std::string& name, std::size_t count) {
        if (!filed_text(items, name).empty())
            find_item(items, name)->second = std::to_string(count);
    }

    /// Author numbers in items the model does not hold: the residue a site is for, the third
    /// partner of a connection, and the residues without atoms in the sequence scheme, whose other
    /// rows the writer takes from the atoms.
    void UnmodelledNumbers() {
        FiledNumbers("_struct_site", 0);
        FiledNumbers("_struct_conn", 2);
        FiledNumbers("_pdbx_poly_seq_scheme", 0, observed_);
    }

    /// Edits the residue at \p index in the filed rows of \p category that give both a chain
    /// and a number; a residue without a place loses its number, and with its chain the rest. A
    /// null or empty chain is the blank one. The rows at the positions \p observed stay: what the
    /// scheme files for a residue with atoms is the depositor's own numbering. The chain does not
    /// tell those rows apart, because a null one is filed for them too.
    void FiledNumbers(const std::string& category, std::size_t index,
                      const ObservedResidues& observed = {}) {
        const ResidueItems& names = numbered_category(category).residues.at(index);
        const auto rows = s_.extra_items.find(category);
        if (rows == s_.extra_items.end()) return;
        for (auto& [key, items] : rows->second) {
            const bool has_atoms = observed.count(SchemePosition(key)) != 0;
            if (has_atoms || find_item(items, names.chain) == items.end()) continue;
            const auto residue = move_items(items, {names}, map_);
            if (!residue) continue;
            if (!map_.PlaceChain(residue->chain)) {
                ClearResidue(category, items, names);
                continue;
            }
            std::vector<const char*> lost = names.codes;
            lost.push_back(names.number);
            if (names.copy != nullptr) lost.push_back(names.copy);
            for (const char* name : lost) {
                const auto it = find_item(items, name);
                if (it != items.end()) it->second = RAW_UNKNOWN;
            }
        }
    }

    /// Makes every item of the residue \p names finds a null, the label ids of a third partner too.
    static void ClearResidue(const std::string& category, FiledItems& items,
                             const ResidueItems& names) {
        const std::string partner = category == "_struct_conn" ? "pdbx_ptnr3_" : "";
        for (auto& [name, value] : items) {
            const std::string item = lower(name);
            const auto is = [&item](const char* other) {
                return other != nullptr && item == lower(other);
            };
            if (is(names.name) || is(names.chain) || is(names.number) || is(names.copy) ||
                std::any_of(names.codes.begin(), names.codes.end(), is) ||
                (!partner.empty() && item.starts_with(partner))) {
                value = RAW_UNKNOWN;
            }
        }
    }

    /// The start of a row key of _pdbx_poly_seq_scheme that observed_positions gives.
    static std::string SchemePosition(const std::string& key) {
        return key.substr(0, key.rfind('|'));
    }

    /// Removes what is filed for the residues with atoms in _pdbx_poly_seq_scheme and would replace
    /// a new value. Unlike in the other families, the writer prefers even a filed null there, and
    /// the reader files the null code of every residue without one. Other numbers filed are the
    /// depositor's and stay.
    void ObservedSchemeRows() {
        const std::string category = "_pdbx_poly_seq_scheme";
        const auto rows = s_.extra_items.find(category);
        if (rows == s_.extra_items.end()) return;
        const ResidueItems& names = numbered_category(category).residues.front();
        for (auto row = rows->second.begin(); row != rows->second.end();) {
            FiledItems& items = row->second;
            const auto residue = observed_.find(SchemePosition(row->first));
            const std::optional<ResiduePlace> position =
                residue == observed_.end() ? std::nullopt : map_.Place(residue->second);
            if (position && position->chain != residue->second.chain) {
                const std::string chain = filed_text(items, names.chain);
                const auto to = chain.empty() ? std::nullopt : map_.PlaceChain(chain);
                if (to) {
                    set_chain(items, names.chain, *to);
                } else {
                    erase_item(&items, names.chain);
                }
            }
            if (position && position->icode != residue->second.icode) {
                for (const char* code : names.codes) erase_item(&items, code);
            }
            if (position && position->number == 0 && residue->second.seq_num != 0) {
                for (const char* name : {names.number, names.copy}) {
                    const auto it = find_item(items, name);
                    if (it != items.end() && raw_is_null(it->second)) items.erase(it);
                }
            }
            row = items.empty() ? rows->second.erase(row) : std::next(row);
        }
        if (rows->second.empty()) s_.extra_items.erase(rows);
    }

    Structure& s_;
    const ResidueMap& map_;
    std::map<std::string, std::string> het_keys_;
    /// The old het_keys of the residues that get each new one.
    std::map<std::string, std::set<std::string>> het_sources_;
    ObservedResidues observed_;
    std::vector<DroppedRecord> dropped_;
    std::set<std::string> lost_het_;
};

/// The new positions of the residues of every model, in order. Throws when one has no place, or
/// when two of one name and model that were apart would share one.
std::vector<Position> model_positions(const Structure& s, const ResidueRenumbering& renumbering) {
    std::vector<Position> out;
    for (const Model& m : s.models) {
        std::map<std::pair<ResidueKey, std::string>, ResidueId> old_ids; // by new key and name
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) {
                const ResidueId id{c.auth_id, r.seq_num, r.icode, r.name};
                const std::optional<Position> position = place(renumbering, id);
                if (!position) {
                    throw std::invalid_argument(
                        "io: renumber_residues: the renumbering has no place for residue " +
                        het_key(id) + ", which has atoms");
                }
                out.push_back(*position);
                const ResidueId new_id{c.auth_id, position->number, position->icode, r.name};
                const auto [other, added] = old_ids.emplace(std::pair(key_of(new_id), r.name), id);
                if (!added && !(key_of(other->second) == key_of(id)))
                    throw residues_meet(het_key(other->second), het_key(id), het_key(new_id));
            }
        }
    }
    return out;
}

/// The new het_key of every residue of the models by its old one, from the result of
/// model_positions.
std::map<std::string, std::string> model_het_keys(const Structure& s,
                                                  const std::vector<Position>& positions) {
    std::map<std::string, std::string> out;
    auto position = positions.begin();
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) {
                out.emplace(het_key({c.auth_id, r.seq_num, r.icode, r.name}),
                            het_key({c.auth_id, position->number, position->icode, r.name}));
                ++position;
            }
        }
    }
    return out;
}

} // namespace

std::optional<ResidueId> het_record_residue(const PdbRecord& record) {
    if (trim_tag(record.first) != "HET") return std::nullopt;
    const std::string line = join_line(record);
    const std::optional<int> number = whole_int(col(line, 14, 17));
    if (!number) return std::nullopt;
    return ResidueId{col(line, 13, 13), *number, col_raw(line, 18, 18)[0], col(line, 8, 10)};
}

ObservedResidues observed_positions(const Structure& s) {
    ObservedResidues out;
    if (s.models.empty()) return out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.label_seq_id)
                out.emplace(compose_key({r.label_asym_id, std::to_string(*r.label_seq_id)}),
                            ResidueId{c.auth_id, r.seq_num, r.icode, r.name});
        }
    }
    return out;
}

std::vector<DroppedRecord> edit_header_residues(Structure& header, const ResidueMap& map,
                                                std::map<std::string, std::string> het_keys,
                                                ObservedResidues observed) {
    return HeaderEdit(header, map, std::move(het_keys), std::move(observed)).Run();
}

ResidueFingerprints::ResidueFingerprints(const Structure& s)
    : het_absent_(!s.meta.het_absent.empty() && residue_fingerprint(s, false) == s.meta.het_absent),
      water_formul_absent_(!s.meta.water_formul_absent.empty() &&
                           residue_fingerprint(s, true) == s.meta.water_formul_absent) {
    if (s.meta.labels_derived.empty()) return;
    for (std::size_t i = 0; i < s.models.size() && !labelled_; ++i) {
        if (label_fingerprint(s.models[i]) == s.meta.labels_derived) labelled_ = i;
    }
}

void ResidueFingerprints::Update(Structure& s) const {
    if (het_absent_) s.meta.het_absent = residue_fingerprint(s, false);
    if (water_formul_absent_) s.meta.water_formul_absent = residue_fingerprint(s, true);
    if (labelled_) s.meta.labels_derived = label_fingerprint(s.models[*labelled_]);
}

std::vector<DroppedRecord> renumber_residues(Structure& s,
                                             const hierarchy::ResidueRenumbering& renumbering) {
    if (!renumbering.ChangesAnything()) return {};
    const std::vector<Position> positions = model_positions(s, renumbering);
    Structure header;
    for_each_family(header, s, [](auto& to, const auto& from) { to = from; });
    std::vector<DroppedRecord> dropped = edit_header_residues(
        header, RenumberingMap(renumbering), model_het_keys(s, positions), observed_positions(s));

    const ResidueFingerprints fingerprints(s);
    auto position = positions.begin();
    for (Model& m : s.models) {
        for (Chain& c : m.chains) {
            for (Residue& r : c.residues) {
                r.seq_num = position->number;
                r.icode = position->icode;
                ++position;
            }
        }
    }
    for_each_family(s, header, [](auto& to, auto& from) { to = std::move(from); });
    fingerprints.Update(s);
    // Rows that lost their last record: a site, a sheet, a reference, a connection type.
    if (!dropped.empty()) drop_unwritten_extra_items(s);
    return dropped;
}

} // namespace vallis::chem::io::structure
