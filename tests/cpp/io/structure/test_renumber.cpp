/// \file test_renumber.cpp
/// \brief renumber_residues on every record family.

#include <gtest/gtest.h>
#include <oechem.h>

#include <algorithm>
#include <array>
#include <functional>
#include <iomanip>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../../../../src/io/structure/mmcif_carriers.h"
#include "../../../../src/io/structure/pdb_format.h"
#include "../support/fixtures.h"
#include "vallis/chem/hierarchy/residue_table.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/structure/mmcif.h"
#include "vallis/chem/io/structure/mmcif_write.h"
#include "vallis/chem/io/structure/oemol_bridge.h"
#include "vallis/chem/io/structure/pdb_records.h"
#include "vallis/chem/io/structure/renumber.h"

namespace {
using namespace vallis::chem::io::structure;
using vallis::chem::hierarchy::RenumberedResidue;
using vallis::chem::hierarchy::ResidueKey;
using vallis::chem::hierarchy::ResidueRenumbering;
using vallis::chem::hierarchy::ResidueTable;
using vallis::chem::io::test::fixture_path;
using vallis::chem::io::test::load_molecule;
using vallis::chem::io::test::load_with_oechem;
using vallis::chem::io::test::oechem_text;
using vallis::chem::io::test::pdb_pairs_tagged;

// --- molecules -------------------------------------------------------------------------------

void read_pdb_text(const std::string& text, OEChem::OEMolBase& mol) {
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ASSERT_TRUE(ifs.openstring(text));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
}

Structure read_cif(const std::string& id) {
    return MmcifDocument(read_text_file(fixture_path(id + ".cif.gz")), id).ReadBlock(0);
}

/// Every residue of the molecule with its number changed by \p shift_of(key).
ResidueRenumbering renumbering_of(const OEChem::OEMolBase& mol,
                                  const std::function<int(const ResidueKey&)>& shift_of) {
    std::vector<const OEChem::OEAtomBase*> atoms(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        atoms[a->GetIdx()] = a;
    std::vector<RenumberedResidue> residues;
    const ResidueTable table(mol);
    for (const auto& residue : table.Residues()) {
        RenumberedResidue entry{residue.key, residue.key, true};
        entry.to.number += shift_of(residue.key);
        entry.polymer = !OEChem::OEAtomGetResidue(atoms[residue.atom_indices.front()]).IsHetAtom();
        residues.push_back(std::move(entry));
    }
    return ResidueRenumbering(std::move(residues));
}

ResidueRenumbering shifted(const OEChem::OEMolBase& mol, int by) {
    return renumbering_of(mol, [by](const ResidueKey&) { return by; });
}

/// Gives the atoms the new numbers, as a caller of renumber_residues does.
void renumber_atoms(OEChem::OEMolBase& mol, int by) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        r.SetResidueNumber(r.GetResidueNumber() + by);
        OEChem::OEAtomSetResidue(a, r);
    }
}

// --- residues named by records -----------------------------------------------------------------

/// Every residue a header record of \p s names, with a label for the field.
std::vector<std::pair<std::string, ResidueId>> named_residues(const Structure& s) {
    std::vector<std::pair<std::string, ResidueId>> out;
    const auto add = [&out](const std::string& field, const ResidueId& id) {
        out.emplace_back(field, id);
    };
    for (const auto& m : s.missing_residues) add("REMARK 465", m.res);
    for (const auto& m : s.missing_atoms) add("REMARK 470", m.res);
    for (const auto& d : s.dbrefs) {
        add("DBREF begin", {d.chain, d.seq_begin, d.ins_begin, ""});
        add("DBREF end", {d.chain, d.seq_end, d.ins_end, ""});
    }
    for (const auto& a : s.seqadvs) add("SEQADV", a.res);
    for (const auto& m : s.modres) add("MODRES", m.res);
    for (const auto& h : s.helices) {
        add("HELIX begin", h.begin);
        add("HELIX end", h.end);
    }
    for (const auto& sheet : s.sheets) {
        for (const auto& st : sheet.strands) {
            add("SHEET begin", st.begin);
            add("SHEET end", st.end);
            if (st.cur_atom.empty()) continue;
            add("SHEET cur", st.cur);
            add("SHEET prev", st.prev);
        }
    }
    for (const auto& c : s.connections) {
        add(c.type + " 1", c.p1.res);
        add(c.type + " 2", c.p2.res);
    }
    for (const auto& c : s.cispeps) {
        add("CISPEP 1", c.pep1);
        add("CISPEP 2", c.pep2);
    }
    for (const auto& site : s.sites) {
        for (const auto& r : site.residues) add("SITE", r);
    }
    return out;
}

/// The named residues with the names of the atoms they stand for, or their number less \p shift
/// when the first model lacks them.
std::vector<std::string> residues_and_atoms(const Structure& s, int shift) {
    std::vector<std::string> out;
    for (const auto& [field, id] : named_residues(s)) {
        std::ostringstream text;
        text << field << ' ' << id.chain << ' ' << id.name << ':';
        bool found = false;
        for (const Chain& c : s.models[0].chains) {
            for (const Residue& r : c.residues) {
                if (c.auth_id != id.chain || r.seq_num != id.seq_num || r.icode != id.icode ||
                    (!id.name.empty() && r.name != id.name)) {
                    continue;
                }
                found = true;
                std::set<std::string> names; // The PDB writer of OEChem reorders atoms.
                for (const Atom& a : r.atoms) names.insert(a.name);
                for (const std::string& name : names) text << ' ' << name;
            }
        }
        if (!found) text << " absent " << id.seq_num - shift << id.icode;
        out.push_back(text.str());
    }
    return out;
}

/// The mean position of the atoms of each named residue the first model has. A text form of a
/// coordinate would depend on how a file rounded it.
std::vector<Vec3> residue_centers(const Structure& s) {
    std::vector<Vec3> out;
    for (const auto& [field, id] : named_residues(s)) {
        for (const Chain& c : s.models[0].chains) {
            for (const Residue& r : c.residues) {
                if (c.auth_id != id.chain || r.seq_num != id.seq_num || r.icode != id.icode ||
                    (!id.name.empty() && r.name != id.name)) {
                    continue;
                }
                Vec3 center{};
                for (const Atom& a : r.atoms) {
                    center.x += a.xyz.x / static_cast<double>(r.atoms.size());
                    center.y += a.xyz.y / static_cast<double>(r.atoms.size());
                    center.z += a.xyz.z / static_cast<double>(r.atoms.size());
                }
                out.push_back(center);
            }
        }
    }
    return out;
}

/// One failure for each entry that differs; a long list printed whole is cut short.
void expect_same_entries(const std::vector<std::string>& a, const std::vector<std::string>& b) {
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) EXPECT_EQ(a[i], b[i]) << i;
}

void expect_same_centers(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
    constexpr double FILE_PRECISION = 0.0015;
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        EXPECT_NEAR(a[i].x, b[i].x, FILE_PRECISION) << i;
        EXPECT_NEAR(a[i].y, b[i].y, FILE_PRECISION) << i;
        EXPECT_NEAR(a[i].z, b[i].z, FILE_PRECISION) << i;
    }
}

std::vector<std::string> families_of(const Structure& s) {
    std::set<std::string> out;
    for (const auto& [field, id] : named_residues(s)) out.insert(field.substr(0, field.find(' ')));
    return {out.begin(), out.end()};
}

std::string text_of(const std::vector<DroppedRecord>& dropped) {
    std::string out;
    for (const DroppedRecord& d : dropped) {
        out += (out.empty() ? "" : ", ") + d.record + " " + d.residue.chain + " " +
               std::to_string(d.residue.seq_num) + " " + d.residue.name;
    }
    return out;
}

void expect_equal(const Structure& a, const Structure& b, const std::string& what) {
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << what << ": " << why;
}

// --- built structures ----------------------------------------------------------------------------

ResidueId id(int number, const std::string& name) { return {"A", number, ' ', name}; }

Residue model_residue(int number, const std::string& name, bool het = false) {
    Residue r;
    r.name = r.label_comp_id = name;
    r.seq_num = number;
    r.het = het;
    Atom a;
    a.name = "CA";
    a.element = "C";
    r.atoms.push_back(a);
    return r;
}

/// Chain A: GLY 10, ALA 11, CYS 12, MSE 13 (HETATM), PRO 14, CYS 15, a zinc and a water.
const std::vector<std::tuple<int, std::string, bool>>& family_residues() {
    static const std::vector<std::tuple<int, std::string, bool>> RESIDUES = {
        {10, "GLY", false}, {11, "ALA", false}, {12, "CYS", false}, {13, "MSE", true},
        {14, "PRO", false}, {15, "CYS", false}, {101, "ZN", true},  {201, "HOH", true}};
    return RESIDUES;
}

Strand strand(int number, ResidueId begin, ResidueId end, int sense) {
    Strand st;
    st.strand = number;
    st.begin = std::move(begin);
    st.end = std::move(end);
    st.sense = sense;
    return st;
}

Strand registered(Strand st, ResidueId cur, ResidueId prev) {
    st.cur_atom = "N";
    st.cur = std::move(cur);
    st.prev_atom = "O";
    st.prev = std::move(prev);
    return st;
}

Connection connection(const std::string& type, ResidueId a, ResidueId b, int serial = 0) {
    Connection c;
    c.type = type;
    c.serial = serial;
    c.p1.res = std::move(a);
    c.p1.atom = "SG";
    c.p2.res = std::move(b);
    c.p2.atom = type == "disulf" ? "SG" : "ZN";
    return c;
}

/// family_residues() with one record of every family renumber_residues rewrites.
Structure all_families() {
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back({"A", {}});
    for (const auto& [number, name, het] : family_residues())
        s.models[0].chains[0].residues.push_back(model_residue(number, name, het));
    s.missing_residues = {{0, id(16, "SER")}};
    s.missing_atoms = {{0, id(11, "ALA"), {"CB", "O"}}};
    DbRef ref;
    ref.chain = "A";
    ref.seq_begin = 10;
    ref.seq_end = 16;
    ref.db_seq_begin = 510;
    ref.db_seq_end = 516;
    s.dbrefs = {ref};
    SeqAdv adv;
    adv.res = id(13, "MSE");
    adv.db_res = "MET";
    adv.db_seq = 513;
    s.seqadvs = {adv};
    s.modres = {{"", id(13, "MSE"), "MET", "SELENOMETHIONINE"}};
    s.het_text = {{"A 13 MSE", "ON CHAIN"}, {"A 101 ZN", "ZINC SITE"}, {"A 17 EDO", "NO ATOMS"}};
    s.het_atom_counts = {{"A 101 ZN", {2, 1}}, {"A 17 EDO", {4, 0}}};
    Helix helix;
    helix.serial = 1;
    helix.id = "1";
    helix.begin = id(10, "GLY");
    helix.end = id(12, "CYS");
    s.helices = {helix};
    Sheet sheet;
    sheet.id = "A";
    sheet.num_strands = 2;
    sheet.strands = {
        strand(1, id(10, "GLY"), id(11, "ALA"), 0),
        registered(strand(2, id(14, "PRO"), id(15, "CYS"), -1), id(14, "PRO"), id(11, "ALA"))};
    s.sheets = {sheet};
    s.connections = {connection("disulf", id(12, "CYS"), id(15, "CYS"), 1),
                     connection("metalc", id(12, "CYS"), id(101, "ZN"))};
    s.cispeps = {{1, id(13, "MSE"), id(14, "PRO"), 0, 0.5}};
    s.sites = {{"AC1", "SOFTWARE", "BINDING SITE", {id(12, "CYS"), id(201, "HOH")}}};
    return s;
}

/// The map of family_residues() with the change of number \p shift_of gives.
ResidueRenumbering family_map(const std::function<int(int)>& shift_of) {
    std::vector<RenumberedResidue> residues;
    for (const auto& [number, name, het] : family_residues()) {
        residues.push_back({{"A", number, ' ', name, ""},
                            {"A", number + shift_of(number), ' ', name, ""},
                            number < 100});
    }
    return ResidueRenumbering(std::move(residues));
}

/// Residue 12 and those before it move by 100, the later polymer residues by 200.
ResidueRenumbering split_map() {
    return family_map([](int number) { return number > 100 ? 0 : number <= 12 ? 100 : 200; });
}

/// GLY \p first to \p last of chain A as a map in which the residues up to \p edge move by 100
/// and the residues from \p next by 200; those between are not in the molecule.
ResidueRenumbering gap_map(int first, int edge, int next, int last) {
    std::vector<RenumberedResidue> residues;
    for (int n = first; n <= last; ++n) {
        if (n > edge && n < next) continue;
        residues.push_back(
            {{"A", n, ' ', "GLY", ""}, {"A", n + (n <= edge ? 100 : 200), ' ', "GLY", ""}, true});
    }
    return ResidueRenumbering(std::move(residues));
}

/// The value of \p item filed for row \p key of \p category, or "none".
std::string filed(const Structure& s, const std::string& category, const std::string& key,
                  const std::string& item) {
    const auto cat = s.extra_items.find(category);
    if (cat == s.extra_items.end()) return "none";
    const auto row = cat->second.find(key);
    if (row == cat->second.end()) return "none";
    for (const auto& [name, value] : row->second) {
        if (name == item) return value;
    }
    return "none";
}

// --- renumber_residues: what moves ---------------------------------------------------------------

TEST(StructureRenumber, EveryRecordFamilyMoves) {
    const Structure before = all_families();
    ASSERT_EQ(named_residues(before).size(), 22u);
    Structure s = before;
    const auto dropped = renumber_residues(s, family_map([](int) { return 1000; }));
    EXPECT_EQ(text_of(dropped), "");

    const auto old_residues = named_residues(before);
    const auto new_residues = named_residues(s);
    ASSERT_EQ(new_residues.size(), old_residues.size());
    for (std::size_t i = 0; i < old_residues.size(); ++i) {
        const ResidueId& from = old_residues[i].second;
        const ResidueId& to = new_residues[i].second;
        EXPECT_EQ(to.seq_num, from.seq_num + 1000) << old_residues[i].first;
        EXPECT_EQ(to.chain, from.chain);
        EXPECT_EQ(to.icode, from.icode);
        EXPECT_EQ(to.name, from.name);
    }
    for (std::size_t i = 0; i < family_residues().size(); ++i) {
        EXPECT_EQ(s.models[0].chains[0].residues[i].seq_num,
                  std::get<0>(family_residues()[i]) + 1000);
    }
    EXPECT_EQ(s.dbrefs[0].db_seq_begin, 510);
    EXPECT_EQ(s.dbrefs[0].db_seq_end, 516);
    EXPECT_EQ(s.seqadvs[0].db_seq, 513);
    EXPECT_EQ(s.sheets[0].num_strands, 2);
    EXPECT_EQ(s.sheets[0].strands[1].sense, -1);
}

TEST(StructureRenumber, EveryModelMoves) {
    Structure s = all_families();
    s.models.push_back(s.models[0]);
    s.models[1].number = 2;
    renumber_residues(s, family_map([](int) { return 5; }));
    for (const Model& m : s.models) EXPECT_EQ(m.chains[0].residues[0].seq_num, 15);
}

TEST(StructureRenumber, InsertionCodesMove) {
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back({"A", {model_residue(52, "GLY"), model_residue(52, "ALA")}});
    // The map holds normalized codes; a code it does not change keeps its case.
    s.models[0].chains[0].residues[0].icode = 'b';
    s.models[0].chains[0].residues[1].icode = 'C';
    Helix helix;
    helix.begin = {"A", 52, 'b', "GLY"};
    helix.end = {"A", 52, 'C', "ALA"};
    s.helices = {helix};
    const ResidueRenumbering map({{{"A", 52, 'B', "GLY", ""}, {"A", 60, 'B', "GLY", ""}, true},
                                  {{"A", 52, 'C', "ALA", ""}, {"A", 61, ' ', "ALA", ""}, true}});
    EXPECT_TRUE(renumber_residues(s, map).empty());
    EXPECT_EQ(het_key(s.helices[0].begin), "A 60b GLY");
    EXPECT_EQ(het_key(s.helices[0].end), "A 61 ALA");
    EXPECT_EQ(s.models[0].chains[0].residues[0].icode, 'b');
    EXPECT_EQ(s.models[0].chains[0].residues[1].icode, ' ');
}

TEST(StructureRenumber, NothingToChangeChangesNothing) {
    const Structure before = all_families();
    Structure s = before;
    EXPECT_TRUE(renumber_residues(s, family_map([](int) { return 0; })).empty());
    expect_equal(before, s, "unchanged");
    EXPECT_TRUE(renumber_residues(s, ResidueRenumbering()).empty());
    expect_equal(before, s, "empty map");
}

TEST(StructureRenumber, DataBesideARecordStaysWithIt) {
    Structure s = all_families();
    // Two records apart only in a later field share a short key, and two equal ones need "#2".
    s.modres.push_back({"", id(13, "MSE"), "MET", "ANOTHER COMMENT"});
    s.missing_residues.push_back(s.missing_residues[0]);
    const std::vector<std::string> categories = {"_struct_ref_seq",
                                                 "_struct_ref_seq_dif",
                                                 "_struct_conf",
                                                 "_pdbx_struct_mod_residue",
                                                 "_struct_conn",
                                                 "_struct_mon_prot_cis",
                                                 "_struct_site_gen",
                                                 "_pdbx_unobs_or_zero_occ_residues",
                                                 "_pdbx_unobs_or_zero_occ_atoms"};
    std::map<std::string, std::vector<std::string>> old_keys;
    for (const std::string& category : categories) {
        old_keys[category] = identity_keys(s, category);
        ASSERT_FALSE(old_keys[category].empty()) << category;
        for (std::size_t i = 0; i < old_keys[category].size(); ++i)
            s.extra_items[category][old_keys[category][i]] = {{"note", "row" + std::to_string(i)}};
    }
    ASSERT_NE(old_keys["_pdbx_unobs_or_zero_occ_residues"][1].find("#2"), std::string::npos);
    s.extra_items["_struct_sheet_range"]["A|2"] = {{"note", "strand 2"}};
    s.extra_items["_struct_sheet_order"]["A|1|2"] = {{"note", "order 2"}};
    s.extra_items["_pdbx_struct_sheet_hbond"]["A|1|2"] = {{"note", "bond 2"}};

    EXPECT_TRUE(renumber_residues(s, family_map([](int) { return 1000; })).empty());
    for (const std::string& category : categories) {
        const std::vector<std::string> keys = identity_keys(s, category);
        ASSERT_EQ(keys.size(), old_keys[category].size()) << category;
        EXPECT_EQ(s.extra_items[category].size(), keys.size()) << category;
        for (std::size_t i = 0; i < keys.size(); ++i) {
            EXPECT_NE(keys[i], old_keys[category][i]);
            EXPECT_EQ(filed(s, category, keys[i], "note"), "row" + std::to_string(i)) << category;
        }
    }
    EXPECT_EQ(filed(s, "_struct_sheet_range", "A|2", "note"), "strand 2");
    EXPECT_EQ(filed(s, "_struct_sheet_order", "A|1|2", "note"), "order 2");
    EXPECT_EQ(filed(s, "_pdbx_struct_sheet_hbond", "A|1|2", "note"), "bond 2");
    // EDO 17 has no atoms: it moves with its neighbors.
    EXPECT_EQ(s.het_text, (std::map<std::string, std::string>{{"A 1013 MSE", "ON CHAIN"},
                                                              {"A 1101 ZN", "ZINC SITE"},
                                                              {"A 1017 EDO", "NO ATOMS"}}));
    EXPECT_EQ(s.het_atom_counts, (std::map<std::string, std::pair<int, int>>{
                                     {"A 1101 ZN", {2, 1}}, {"A 1017 EDO", {4, 0}}}));
}

TEST(StructureRenumber, KeysThatTradePlacesTradeTheirData) {
    // Residues 1 and 2 trade numbers, so each new key is the other's old one.
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back({"A", {model_residue(1, "GLY"), model_residue(2, "GLY")}});
    s.modres = {{"", id(1, "GLY"), "GLY", "first"}, {"", id(2, "GLY"), "GLY", "second"}};
    const auto keys = identity_keys(s, "_pdbx_struct_mod_residue");
    s.extra_items["_pdbx_struct_mod_residue"] = {{keys[0], {{"note", "first"}}},
                                                 {keys[1], {{"note", "second"}}}};
    s.het_text = {{"A 1 GLY", "first"}, {"A 2 GLY", "second"}};
    const ResidueRenumbering map({{{"A", 1, ' ', "GLY", ""}, {"A", 2, ' ', "GLY", ""}, true},
                                  {{"A", 2, ' ', "GLY", ""}, {"A", 1, ' ', "GLY", ""}, true}});
    EXPECT_TRUE(renumber_residues(s, map).empty());
    EXPECT_EQ(filed(s, "_pdbx_struct_mod_residue", keys[1], "note"), "first");
    EXPECT_EQ(filed(s, "_pdbx_struct_mod_residue", keys[0], "note"), "second");
    EXPECT_EQ(s.het_text,
              (std::map<std::string, std::string>{{"A 2 GLY", "first"}, {"A 1 GLY", "second"}}));
}

TEST(StructureRenumber, MissingResiduesMoveWithTheirNeighbours) {
    OEChem::OEGraphMol mol;
    load_molecule("2rh1", mol);
    Structure s = from_oemol(mol);
    const Structure before = s;
    ASSERT_GT(before.missing_residues.size(), 40u);
    EXPECT_EQ(text_of(renumber_residues(s, shifted(mol, 1000))), "");
    ASSERT_EQ(s.missing_residues.size(), before.missing_residues.size());
    for (std::size_t i = 0; i < s.missing_residues.size(); ++i) {
        EXPECT_EQ(s.missing_residues[i].res.seq_num, before.missing_residues[i].res.seq_num + 1000);
        EXPECT_EQ(s.missing_residues[i].res.name, before.missing_residues[i].res.name);
    }
}

TEST(StructureRenumber, AuthorNumbersInExtraItemsMove) {
    // Residue 1 of the sequence was not observed: ASP -6 (entity position 1).
    OEChem::OEGraphMol mol;
    load_molecule("2rh1", mol);
    Structure s = from_oemol(mol);
    ASSERT_EQ(filed(s, "_pdbx_poly_seq_scheme", "A|1|ASP", "pdb_seq_num"), "-6");
    renumber_residues(s, shifted(mol, 1000));
    EXPECT_EQ(filed(s, "_pdbx_poly_seq_scheme", "A|1|ASP", "pdb_seq_num"), "994");

    Structure sites = read_cif("1l63");
    OEChem::OEGraphMol lysozyme;
    to_oemol(sites, 0, lysozyme);
    ASSERT_EQ(filed(sites, "_struct_site", "AC1", "pdbx_auth_seq_id"), "173");
    renumber_residues(sites, shifted(lysozyme, 1000));
    EXPECT_EQ(filed(sites, "_struct_site", "AC1", "pdbx_auth_seq_id"), "1173");
    EXPECT_EQ(sites.sites[0].description, "BINDING SITE FOR RESIDUE CL A 173");
}

TEST(StructureRenumber, NumbersThatShareAnInsertionCodeMoveTogether) {
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back({"A", {model_residue(5, "GLY"), model_residue(5, "ASP")}});
    s.models[0].chains[0].residues[1].icode = 'A';
    auto& items = s.extra_items["_pdbx_poly_seq_scheme"]["A|2|ASP"];
    items = {{"pdb_strand_id", "A"},
             {"pdb_mon_id", "ASP"},
             {"auth_seq_num", "5"},
             {"pdb_seq_num", "5"},
             {"pdb_ins_code", "A"}};
    const ResidueRenumbering map({{{"A", 5, ' ', "GLY", ""}, {"A", 7, ' ', "GLY", ""}, true},
                                  {{"A", 5, 'A', "ASP", ""}, {"A", 8, ' ', "ASP", ""}, true}});
    EXPECT_TRUE(renumber_residues(s, map).empty());
    const auto value = [&s](const std::string& item) {
        return filed(s, "_pdbx_poly_seq_scheme", "A|2|ASP", item);
    };
    EXPECT_EQ(value("auth_seq_num"), "8");
    EXPECT_EQ(value("pdb_seq_num"), "8");
    EXPECT_EQ(value("pdb_ins_code"), "?");
}

TEST(StructureRenumber, BlankChainIdsAgreeWithTheResidueTable) {
    OEChem::OEGraphMol mol;
    read_pdb_text(
        "SSBOND   1 CYS      1    CYS      2                          1555   1555  2.03\n"
        "ATOM      1  SG  CYS     1       0.000   0.000   0.000  1.00 10.00           S\n"
        "ATOM      2  SG  CYS     2       2.030   0.000   0.000  1.00 10.00           S\n"
        "END\n",
        mol);
    const ResidueTable table(mol);
    Structure s = from_oemol(mol);
    ASSERT_EQ(s.models[0].chains.size(), 1u);
    EXPECT_EQ(s.models[0].chains[0].auth_id, table.Residues()[0].key.chain);
    ASSERT_EQ(s.connections.size(), 1u);
    EXPECT_EQ(s.connections[0].p1.res.chain, table.Residues()[0].key.chain);
    EXPECT_TRUE(renumber_residues(s, shifted(mol, 10)).empty());
    EXPECT_EQ(s.models[0].chains[0].residues[1].seq_num, 12);
    EXPECT_EQ(s.connections[0].p2.res.seq_num, 12);

    // A molecule whose residues got only the one-letter chain id.
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue r;
        r.SetName("CYS");
        r.SetResidueNumber(1);
        r.SetChainID('B');
        OEChem::OEAtomSetResidue(a, r);
    }
    EXPECT_EQ(from_oemol(mol).models[0].chains[0].auth_id, "B");
    EXPECT_EQ(ResidueTable(mol).Residues()[0].key.chain, "B");
}

// --- renumber_residues: fields without a residue -------------------------------------------------

TEST(StructureRenumber, FieldsWithoutAResidueStay) {
    // wwPDB gives a SEQADV deletion neither a residue name nor a number, and residue 0 is a number
    // like any other.
    const std::string cif = std::string(R"(data_t
_struct_ref.id 1
_struct_ref.db_name UNP
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.pdbx_auth_seq_align_beg
_struct_ref_seq.pdbx_auth_seq_align_end
1 1 A ? 5
2 1 A 0 5
loop_
_struct_ref_seq_dif.pdbx_ordinal
_struct_ref_seq_dif.mon_id
_struct_ref_seq_dif.pdbx_pdb_strand_id
_struct_ref_seq_dif.pdbx_auth_seq_num
_struct_ref_seq_dif.db_mon_id
_struct_ref_seq_dif.details
1 ?   A ? LYS deletion
2 ALA A 0 ?   'expression tag'
loop_
_struct_sheet_range.sheet_id
_struct_sheet_range.id
_struct_sheet_range.beg_auth_comp_id
_struct_sheet_range.beg_auth_asym_id
_struct_sheet_range.beg_auth_seq_id
_struct_sheet_range.end_auth_comp_id
_struct_sheet_range.end_auth_asym_id
_struct_sheet_range.end_auth_seq_id
S 1 GLY A 5 GLY A 5
S 2 GLY A 5 GLY A 5
)") + vallis::chem::io::test::MINIMAL_ATOMS;
    Structure s = MmcifDocument(cif, "t").ReadBlock(0);
    ASSERT_EQ(s.seqadvs.size(), 2u);
    ASSERT_EQ(s.models[0].chains[0].residues[0].seq_num, 5);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    EXPECT_EQ(text_of(renumber_residues(s, shifted(mol, 50))), "");
    EXPECT_EQ(s.seqadvs[0].res.seq_num, 0);
    EXPECT_EQ(s.seqadvs[1].res.seq_num, 50);
    EXPECT_EQ(s.dbrefs[0].seq_begin, 0);
    EXPECT_EQ(s.dbrefs[0].seq_end, 55);
    EXPECT_EQ(s.dbrefs[1].seq_begin, 50);
    ASSERT_EQ(s.sheets.size(), 1u);
    for (const Strand& st : s.sheets[0].strands) {
        EXPECT_EQ(st.begin.seq_num, 55);
        EXPECT_EQ(st.cur.seq_num, 0);
        EXPECT_EQ(st.prev.seq_num, 0);
    }
    // The nulls still read as nulls.
    std::ostringstream text;
    write_mmcif_block(s, text);
    const Structure again = MmcifDocument(text.str(), "w").ReadBlock(0);
    EXPECT_EQ(filed(again, "_struct_ref_seq_dif", identity_keys(again, "_struct_ref_seq_dif")[0],
                    "pdbx_auth_seq_num"),
              "?");
    EXPECT_EQ(again.seqadvs[1].res.seq_num, 50);
}

// --- renumber_residues: residues without a place -------------------------------------------------

TEST(StructureRenumber, ModelResidueWithoutAPlaceThrows) {
    Structure s = all_families();
    // MSE 13 has atoms, but the map lacks it and its neighbors move apart.
    std::vector<RenumberedResidue> residues = split_map().Residues();
    residues.erase(residues.begin() + 3);
    const Structure before = s;
    try {
        renumber_residues(s, ResidueRenumbering(std::move(residues)));
        ADD_FAILURE() << "no exception";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("A 13 MSE"), std::string::npos) << e.what();
    }
    expect_equal(before, s, "after the exception");
}

TEST(StructureRenumber, RecordWithoutAPlaceIsDroppedAndReported) {
    Structure s;
    s.missing_residues = {{0, id(2, "SER")}, {0, id(5, "THR")}, {0, id(12, "VAL")}};
    const auto keys = identity_keys(s, "_pdbx_unobs_or_zero_occ_residues");
    for (const std::string& key : keys)
        s.extra_items["_pdbx_unobs_or_zero_occ_residues"][key] = {{"note", key}};
    // THR 5 lies between residues that move by 100 and by 200.
    const auto dropped = renumber_residues(s, gap_map(3, 4, 6, 9));
    ASSERT_EQ(dropped.size(), 1u);
    EXPECT_EQ(dropped[0].record, "REMARK 465");
    EXPECT_EQ(het_key(dropped[0].residue), "A 5 THR");
    ASSERT_EQ(s.missing_residues.size(), 2u);
    EXPECT_EQ(s.missing_residues[0].res.seq_num, 102);
    EXPECT_EQ(s.missing_residues[1].res.seq_num, 212);
    const auto& rows = s.extra_items["_pdbx_unobs_or_zero_occ_residues"];
    const auto left = identity_keys(s, "_pdbx_unobs_or_zero_occ_residues");
    ASSERT_EQ(rows.size(), 2u);
    EXPECT_EQ(rows.at(left[0])[0].second, keys[0]);
    EXPECT_EQ(rows.at(left[1])[0].second, keys[2]);
}

TEST(StructureRenumber, DroppedRecordsFollowTheOrderOfAPdbFile) {
    const ResidueId lost = id(5, "THR"), other = id(3, "GLY");
    Structure s;
    s.missing_residues = {{0, lost}};
    s.missing_atoms = {{0, lost, {"CB", "CG2"}}};
    DbRef ref;
    ref.chain = "A";
    ref.seq_begin = 3;
    ref.seq_end = 5;
    s.dbrefs = {ref};
    SeqAdv adv;
    adv.res = lost;
    s.seqadvs = {adv};
    s.modres = {{"", lost, "THR", ""}};
    s.het_text = {{"A 5 THR", "TEXT"}};
    s.het_atom_counts = {{"A 5 THR", {3, 2}}};
    Helix helix;
    helix.begin = other;
    helix.end = lost;
    s.helices = {helix};
    s.sheets = {{"A", 1, {strand(1, lost, id(6, "GLY"), 0)}}};
    // LINK comes first in the model. mmCIF lists a bridge once for each alternate location, which
    // is one SSBOND record.
    s.connections = {connection("metalc", other, lost), connection("disulf", lost, other, 1),
                     connection("disulf", lost, other, 1), connection("hydrog", lost, other)};
    s.cispeps = {{1, other, lost, 0, 0.0}};
    s.sites = {{"AC1", "", "", {lost}}};
    s.extra_items["_struct_site"]["AC1"] = {{"note", "gone"}};
    const auto dropped = renumber_residues(s, gap_map(3, 4, 6, 9));
    std::vector<std::string> records;
    for (const DroppedRecord& d : dropped) {
        records.push_back(d.record);
        EXPECT_EQ(d.residue.seq_num, 5) << d.record;
        EXPECT_EQ(d.residue.name, d.record == "DBREF" ? "" : "THR") << d.record;
    }
    EXPECT_EQ(records, (std::vector<std::string>{"REMARK 465", "REMARK 470", "DBREF", "SEQADV",
                                                 "MODRES", "HET", "HELIX", "SHEET", "SSBOND",
                                                 "LINK", "LINK", "CISPEP", "SITE"}));
    EXPECT_TRUE(named_residues(s).empty());
    EXPECT_TRUE(s.het_text.empty());
    EXPECT_TRUE(s.het_atom_counts.empty());
    EXPECT_TRUE(s.sheets.empty());
    EXPECT_TRUE(s.sites.empty());
    EXPECT_TRUE(s.extra_items.empty());
}

TEST(StructureRenumber, SiteLosesOnlyTheResidue) {
    Structure s;
    s.sites = {{"AC1", "", "", {id(3, "GLY"), id(5, "THR"), id(6, "GLY")}}, {"AC2", "", "", {}}};
    s.extra_items["_struct_site"]["AC1"] = {{"pdbx_num_residues", "3"}};
    const auto keys = identity_keys(s, "_struct_site_gen");
    for (const std::string& key : keys)
        s.extra_items["_struct_site_gen"][key] = {{"pdbx_num_res", "3"}, {"note", key}};
    EXPECT_EQ(text_of(renumber_residues(s, gap_map(3, 4, 6, 9))), "SITE A 5 THR");
    ASSERT_EQ(s.sites.size(), 2u);
    ASSERT_EQ(s.sites[0].residues.size(), 2u);
    EXPECT_EQ(s.sites[0].residues[0].seq_num, 103);
    EXPECT_EQ(s.sites[0].residues[1].seq_num, 206);
    EXPECT_EQ(filed(s, "_struct_site", "AC1", "pdbx_num_residues"), "2");
    const auto left = identity_keys(s, "_struct_site_gen");
    EXPECT_EQ(filed(s, "_struct_site_gen", left[1], "note"), keys[2]);
    EXPECT_EQ(filed(s, "_struct_site_gen", left[1], "pdbx_num_res"), "2");
}

/// Sheet S with five strands; the third and the fourth name THR 5, which gap_map(1, 4, 6, 20) has
/// no place for: the third as an end, the fourth in its registration.
Structure five_strands() {
    Structure s;
    s.sheets = {
        {"S",
         5,
         {strand(1, id(1, "GLY"), id(2, "GLY"), 0),
          registered(strand(2, id(3, "GLY"), id(4, "GLY"), -1), id(3, "GLY"), id(1, "GLY")),
          registered(strand(3, id(5, "THR"), id(6, "GLY"), -1), id(6, "GLY"), id(3, "GLY")),
          registered(strand(4, id(8, "GLY"), id(9, "GLY"), 1), id(8, "GLY"), id(5, "THR")),
          registered(strand(5, id(11, "GLY"), id(12, "GLY"), -1), id(11, "GLY"), id(9, "GLY"))}}};
    return s;
}

TEST(StructureRenumber, SheetLosesOnlyTheStrand) {
    Structure s = five_strands();
    s.sheets[0].strands.push_back(
        registered(strand(6, id(14, "GLY"), id(15, "GLY"), 1), id(14, "GLY"), id(11, "GLY")));
    s.sheets[0].num_strands = 6;
    for (int k = 1; k <= 6; ++k) {
        const std::string n = std::to_string(k);
        s.extra_items["_struct_sheet_range"]["S|" + n] = {{"id", "R" + n}, {"note", "range " + n}};
        if (k == 1) continue;
        const std::string pair = "S|" + std::to_string(k - 1) + "|" + n;
        s.extra_items["_struct_sheet_order"][pair] = {{"range_id_2", "R" + n},
                                                      {"note", "order " + n}};
        s.extra_items["_pdbx_struct_sheet_hbond"][pair] = {{"note", "bond " + n}};
    }
    // Rows kept whole name strands by their old numbers, so they would join the wrong strand.
    s.extra_rows = {{"_pdbx_struct_sheet_hbond",
                     {"sheet_id", "range_id_1", "range_id_2"},
                     {{"S", "6", "3"}, {"T", "1", "2"}}}};
    EXPECT_EQ(text_of(renumber_residues(s, gap_map(1, 4, 6, 20))), "SHEET A 5 THR, SHEET A 5 THR");
    ASSERT_EQ(s.sheets.size(), 1u);
    const Sheet& sheet = s.sheets[0];
    ASSERT_EQ(sheet.strands.size(), 4u);
    EXPECT_EQ(sheet.num_strands, 4);
    const std::vector<int> begins = {101, 103, 211, 214}, senses = {0, -1, 1, 1};
    for (std::size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(sheet.strands[i].strand, static_cast<int>(i) + 1);
        EXPECT_EQ(sheet.strands[i].begin.seq_num, begins[i]);
        // The third strand left had sense -1 to a strand of sense 1 to one of sense -1.
        EXPECT_EQ(sheet.strands[i].sense, senses[i]) << i;
    }
    EXPECT_EQ(sheet.strands[1].prev.seq_num, 101);
    EXPECT_EQ(sheet.strands[2].cur_atom, "");
    EXPECT_EQ(sheet.strands[2].cur.name, "");
    EXPECT_EQ(sheet.strands[2].prev.seq_num, 0);
    EXPECT_EQ(sheet.strands[3].cur.seq_num, 214);
    EXPECT_EQ(sheet.strands[3].prev.seq_num, 211);

    EXPECT_EQ(filed(s, "_struct_sheet_range", "S|3", "note"), "range 5");
    EXPECT_EQ(filed(s, "_struct_sheet_range", "S|3", "id"), "none");
    EXPECT_EQ(filed(s, "_struct_sheet_order", "S|1|2", "note"), "order 2");
    EXPECT_EQ(filed(s, "_struct_sheet_order", "S|2|3", "note"), "none");
    EXPECT_EQ(filed(s, "_struct_sheet_order", "S|3|4", "note"), "order 6");
    EXPECT_EQ(filed(s, "_struct_sheet_order", "S|3|4", "range_id_2"), "none");
    EXPECT_EQ(filed(s, "_pdbx_struct_sheet_hbond", "S|2|3", "note"), "none");
    EXPECT_EQ(filed(s, "_pdbx_struct_sheet_hbond", "S|3|4", "note"), "bond 6");
    ASSERT_EQ(s.extra_rows.size(), 1u);
    EXPECT_EQ(s.extra_rows[0].rows, (std::vector<std::vector<std::string>>{{"T", "1", "2"}}));
}

TEST(StructureRenumber, FirstStrandLeftHasNoSenseAndNoRegistration) {
    Structure s = five_strands();
    s.sheets[0].strands.erase(s.sheets[0].strands.begin(), s.sheets[0].strands.begin() + 2);
    renumber_residues(s, gap_map(1, 4, 6, 20));
    ASSERT_EQ(s.sheets[0].strands.size(), 1u);
    EXPECT_EQ(s.sheets[0].num_strands, 1);
    EXPECT_EQ(s.sheets[0].strands[0].strand, 1);
    EXPECT_EQ(s.sheets[0].strands[0].sense, 0);
    EXPECT_EQ(s.sheets[0].strands[0].cur_atom, "");
}

TEST(StructureRenumber, SerialsStillCountAfterADrop) {
    Structure s;
    for (int i = 0; i < 3; ++i) {
        Helix h;
        h.serial = i + 1;
        h.begin = h.end = i == 1 ? id(5, "THR") : id(3 + i, "GLY");
        s.helices.push_back(h);
        s.connections.push_back(connection("disulf", h.begin, id(8 + i, "CYS"), i + 1));
    }
    renumber_residues(s, gap_map(3, 4, 6, 20));
    // 3 + 2 is the residue without a place too.
    ASSERT_EQ(s.helices.size(), 1u);
    EXPECT_EQ(s.helices[0].serial, 1);

    Structure own;
    for (const auto& [serial, number] : std::vector<std::pair<int, int>>{{4, 3}, {5, 5}, {7, 6}}) {
        Helix h;
        h.serial = serial;
        h.begin = h.end = id(number, "GLY");
        own.helices.push_back(h);
        own.connections.push_back(connection("disulf", h.begin, id(8, "CYS"), serial));
    }
    Structure counted = own;
    for (int i = 0; i < 3; ++i) counted.helices[i].serial = counted.connections[i].serial = i + 1;
    renumber_residues(own, gap_map(3, 4, 6, 20));
    renumber_residues(counted, gap_map(3, 4, 6, 20));
    ASSERT_EQ(own.helices.size(), 2u);
    EXPECT_EQ(own.helices[1].serial, 7);
    EXPECT_EQ(own.connections[1].serial, 7);
    EXPECT_EQ(counted.helices[1].serial, 2);
    EXPECT_EQ(counted.connections[1].serial, 2);
}

// --- renumber_residues: verbatim records ---------------------------------------------------------

/// GLY 1 and two EDO ligands, with \p header before the atoms.
std::string ligand_pdb(const std::string& header) {
    return "HEADER    TEST STRUCTURE                          01-JAN-20   9ZZY\n" + header +
           R"(ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
HETATM    6  C1  EDO A 101       6.000   0.000   0.000  1.00 20.00           C
HETATM    7  O1  EDO A 101       6.000   1.430   0.000  1.00 20.00           O
HETATM    8  C1  EDO A 102      16.000   0.000   0.000  1.00 20.00           C
HETATM    9  O1  EDO A 102      16.000   1.430   0.000  1.00 20.00           O
HETATM   10  O   HOH A 201      26.000   1.430   0.000  1.00 20.00           O
END
)";
}

TEST(StructureRenumber, VerbatimHetRecordsMove) {
    // The reader decodes the first HET of each residue with HETATM atoms and keeps the repeat and
    // the one of GLY 1 as they are, beside the decoded ones.
    OEChem::OEGraphMol mol;
    read_pdb_text(ligand_pdb("HET    EDO  A 101       2\n"
                             "HET    EDO  A 101       4     AGAIN\n"
                             "HET    GLY  A   1       4\n"
                             "HET    EDO  A 102       2\n"),
                  mol);
    Structure s = from_oemol(mol);
    ASSERT_EQ(s.het_text.size(), 2u);
    ASSERT_EQ(s.extra_pdb_records.size(), 2u);
    EXPECT_EQ(text_of(renumber_residues(s, shifted(mol, 10))), "");
    std::vector<std::string> het;
    for (const PdbRecord& r : to_pdb_records(s)) {
        if (trim_tag(r.first) == "HET") het.push_back(r.second);
    }
    EXPECT_EQ(het, (std::vector<std::string>{" EDO  A 111       2", " EDO  A 111       4     AGAIN",
                                             " GLY  A  11       4", " EDO  A 112       2"}));
}

TEST(StructureRenumber, VerbatimHetRecordWithoutAPlaceIsDropped) {
    Structure s;
    s.extra_pdb_records = {{"REMARK", " 500 GLY A   5"},
                           {"HET   ", " GLY  A   3       4"},
                           {"HET   ", " THR  A   5       7"},
                           {"HET   ", " GLY  A   6       4"},
                           {"HET   ", " UNREADABLE"}};
    s.extra_pdb_positions = {0, 0, 1, 2, 3};
    EXPECT_EQ(text_of(renumber_residues(s, gap_map(3, 4, 6, 9))), "HET A 5 THR");
    EXPECT_EQ(s.extra_pdb_records, (std::vector<PdbRecord>{{"REMARK", " 500 GLY A   5"},
                                                           {"HET   ", " GLY  A 103       4"},
                                                           {"HET   ", " GLY  A 206       4"},
                                                           {"HET   ", " UNREADABLE"}}));
    EXPECT_EQ(s.extra_pdb_positions, (std::vector<int>{0, 0, 1, 2}));
}

TEST(StructureRenumber, UndecodedFamiliesKeepTheOldNumbersWhole) {
    // A REMARK 465 row out of its columns: the reader keeps the whole remark verbatim.
    OEChem::OEGraphMol mol;
    read_pdb_text(ligand_pdb("REMARK 465\n"
                             "REMARK 465 MISSING RESIDUES\n"
                             "REMARK 465   M RES C SSSEQI\n"
                             "REMARK 465     SER A     2\n"
                             "REMARK 465 LOOSE TEXT A 3\n"),
                  mol);
    Structure s = from_oemol(mol);
    EXPECT_TRUE(s.missing_residues.empty());
    const auto before = s.extra_pdb_records;
    ASSERT_EQ(before.size(), 5u);
    EXPECT_TRUE(renumber_residues(s, shifted(mol, 10)).empty());
    EXPECT_EQ(s.extra_pdb_records, before);
    EXPECT_TRUE(s.missing_residues.empty());
}

// --- renumber_residues: fingerprints -------------------------------------------------------------

TEST(StructureRenumber, HeaderGainsNoHetOrFormulRecords) {
    OEChem::OEGraphMol mol;
    read_pdb_text(ligand_pdb(""), mol);
    Structure s = from_oemol(mol);
    ASSERT_FALSE(s.meta.het_absent.empty());
    ASSERT_FALSE(s.meta.water_formul_absent.empty());
    const auto before = to_pdb_records(s);
    const Metadata old_meta = s.meta;
    renumber_residues(s, shifted(mol, 10));
    EXPECT_NE(s.meta.het_absent, old_meta.het_absent);
    EXPECT_NE(s.meta.water_formul_absent, old_meta.water_formul_absent);
    EXPECT_EQ(to_pdb_records(s), before);

    // Through the molecule too, whose reader takes the fingerprints again.
    renumber_atoms(mol, 10);
    write_header(s, mol);
    EXPECT_TRUE(pdb_pairs_tagged(mol, "HET").empty());
    EXPECT_TRUE(pdb_pairs_tagged(mol, "FORMUL").empty());
    EXPECT_EQ(from_oemol(mol).meta.het_absent, s.meta.het_absent);
}

TEST(StructureRenumber, StaleFingerprintsStay) {
    OEChem::OEGraphMol mol;
    read_pdb_text(ligand_pdb(""), mol);
    Structure s = from_oemol(mol);
    s.meta.het_absent = s.meta.water_formul_absent = s.meta.labels_derived = "0123456789abcdef";
    renumber_residues(s, shifted(mol, 10));
    EXPECT_EQ(s.meta.het_absent, "0123456789abcdef");
    EXPECT_EQ(s.meta.water_formul_absent, "0123456789abcdef");
    EXPECT_EQ(s.meta.labels_derived, "0123456789abcdef");

    Structure decoded = all_families();
    renumber_residues(decoded, family_map([](int) { return 1000; }));
    EXPECT_EQ(decoded.meta.het_absent, "");
    EXPECT_EQ(decoded.meta.water_formul_absent, "");
    EXPECT_EQ(decoded.meta.labels_derived, "");
}

TEST(StructureRenumber, MoleculeGainsNoLabelIds) {
    OEChem::OEGraphMol mol;
    load_molecule("1CBN", mol);
    const auto has_label_ids = [](const OEChem::OEMolBase& m) {
        for (OESystem::OEIter<const OEChem::OEAtomBase> a = m.GetAtoms(); a; ++a) {
            const std::string entity = OEChem::OEAtomGetResidue(a).GetEntityID();
            if (entity.find_first_not_of(' ') != std::string::npos) return true;
        }
        return false;
    };
    Structure s = from_oemol(mol);
    ASSERT_FALSE(has_label_ids(mol));
    ASSERT_EQ(s.meta.labels_derived, label_fingerprint(s.models[0]));
    renumber_residues(s, shifted(mol, 1000));
    EXPECT_EQ(s.meta.labels_derived, label_fingerprint(s.models[0]));
    OEChem::OEGraphMol built;
    to_oemol(s, 0, built);
    EXPECT_FALSE(has_label_ids(built));

    renumber_atoms(mol, 1000);
    write_header(s, mol);
    EXPECT_FALSE(has_label_ids(mol));
    EXPECT_EQ(from_oemol(mol).meta.labels_derived, s.meta.labels_derived);
}

// --- renumber_residues: values that replace the model's ------------------------------------------

TEST(StructureRenumber, FiledInsertionCodeDoesNotReturn) {
    // An insertion code of two characters is filed, and a filed value replaces the model's. The
    // helix would read back at 52A.
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back({"A", {model_residue(52, "GLY")}});
    s.models[0].chains[0].residues[0].icode = 'A';
    Helix helix;
    helix.serial = 1;
    helix.begin = helix.end = {"A", 52, 'A', "GLY"};
    s.helices = {helix};
    const std::string key = identity_keys(s, "_struct_conf")[0];
    s.extra_items["_struct_conf"][key] = {{"pdbx_beg_PDB_ins_code", "AB"},
                                          {"pdbx_end_PDB_ins_code", "?"}};
    const ResidueRenumbering map({{{"A", 52, 'A', "GLY", ""}, {"A", 53, 'C', "GLY", ""}, true}});
    renumber_residues(s, map);
    const std::string moved = identity_keys(s, "_struct_conf")[0];
    EXPECT_EQ(filed(s, "_struct_conf", moved, "pdbx_beg_PDB_ins_code"), "none");
    EXPECT_EQ(filed(s, "_struct_conf", moved, "pdbx_end_PDB_ins_code"), "?");
    std::ostringstream text;
    write_mmcif_block(s, text);
    const Structure again = MmcifDocument(text.str(), "w").ReadBlock(0);
    ASSERT_EQ(again.helices.size(), 1u);
    EXPECT_EQ(het_key(again.helices[0].begin), "A 53C GLY");
    EXPECT_EQ(het_key(again.helices[0].end), "A 53C GLY");
}

TEST(StructureRenumber, NoOldNumberComesBackFromTheMmcifBlock) {
    OEChem::OEGraphMol mol;
    load_molecule("2rh1", mol);
    Structure s = from_oemol(mol);
    renumber_residues(s, shifted(mol, 1000));
    renumber_atoms(mol, 1000);
    write_header(s, mol);
    Structure again = from_oemol(mol);
    // The writer gives _pdbx_branch_scheme the numbers of the atoms; every other raw category
    // keeps its own.
    const auto drop_branches = [](Structure& x) {
        x.extra_categories.erase(
            std::remove_if(x.extra_categories.begin(), x.extra_categories.end(),
                           [](const RawCategory& c) { return c.name == "_pdbx_branch_scheme"; }),
            x.extra_categories.end());
    };
    drop_branches(again);
    drop_branches(s);
    expect_equal(s, again, "2rh1");
}

TEST(StructureRenumber, PdbFileOfAMoleculeOpenEyeReadFromMmcif) {
    // OEChem's PDB writer makes these records from the MMCIF block, by its atom table.
    constexpr int SHIFT = 1000;
    struct Columns {
        std::string record;
        std::vector<std::size_t> numbers; // 0-based starts of the four-column residue numbers
    };
    const std::vector<Columns> families = {{"SEQRES", {}},       {"DBREF ", {14, 20}},
                                           {"SEQADV", {18}},     {"HET   ", {13}},
                                           {"SSBOND", {17, 31}}, {"LINK  ", {22, 52}}};
    for (const std::string id : {"1l63", "2rh1"}) {
        SCOPED_TRACE(id);
        OEChem::OEGraphMol mol;
        load_with_oechem(id, mol);
        Structure s = from_oemol(mol);
        const std::string before = oechem_text(mol, OEChem::OEFormat::PDB);
        EXPECT_EQ(text_of(renumber_residues(s, shifted(mol, SHIFT))), "");
        renumber_atoms(mol, SHIFT);
        write_header(s, mol);
        const std::string after = oechem_text(mol, OEChem::OEFormat::PDB);
        for (const Columns& family : families) {
            SCOPED_TRACE(family.record);
            const auto lines_of = [&family](const std::string& text, int shift) {
                std::vector<std::string> out;
                std::istringstream lines(text);
                for (std::string line; std::getline(lines, line);) {
                    if (!line.starts_with(family.record)) continue;
                    for (const std::size_t at : family.numbers) {
                        const int number = std::stoi(line.substr(at, 4)) + shift;
                        std::ostringstream field;
                        field << std::setw(4) << number;
                        line.replace(at, 4, field.str());
                    }
                    out.push_back(line);
                }
                return out;
            };
            EXPECT_EQ(lines_of(after, 0), lines_of(before, SHIFT));
        }
    }
}

TEST(StructureRenumber, DropKeepsTheMmcifMetadata) {
    // from_oemol reads the PDB pairs over the block when the two disagree, which upper-cases text
    // and loses extra items. A dropped helix or bridge must not make them disagree.
    OEChem::OEGraphMol mol;
    load_molecule("2rh1", mol);
    Structure s = from_oemol(mol);
    ASSERT_GT(s.helices.size(), 3u);
    const Helix second = s.helices[1];
    // Residues up to the one before the second helix's last move by 1000, the rest by 2000, and
    // the last is not in the map or in the molecule.
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        if (r.GetResidueNumber() == second.end.seq_num) mol.DeleteAtom(a);
    }
    const auto shift_of = [&second](int number) {
        return number < second.end.seq_num ? 1000 : 2000;
    };
    s = from_oemol(mol);
    const auto dropped = renumber_residues(
        s, renumbering_of(mol, [&](const ResidueKey& k) { return shift_of(k.number); }));
    const auto is_helix = [](const DroppedRecord& d) { return d.record == "HELIX"; };
    ASSERT_EQ(std::count_if(dropped.begin(), dropped.end(), is_helix), 1) << text_of(dropped);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        r.SetResidueNumber(r.GetResidueNumber() + shift_of(r.GetResidueNumber()));
        OEChem::OEAtomSetResidue(a, r);
    }
    write_header(s, mol);
    const Structure again = from_oemol(mol);
    EXPECT_TRUE(again.meta.pdb_text_upper);
    EXPECT_EQ(again.meta.title, s.meta.title);
    EXPECT_EQ(again.extra_items, s.extra_items);
    EXPECT_EQ(residues_and_atoms(again, 0), residues_and_atoms(s, 0));
}

TEST(StructureRenumber, ThereAndBackGivesTheSameHeader) {
    for (const std::string id : {"1CBN", "1IEP", "6LU7", "2rh1"}) {
        SCOPED_TRACE(id);
        OEChem::OEGraphMol mol;
        load_molecule(id, mol);
        const Structure before = from_oemol(mol);
        Structure s = before;
        EXPECT_EQ(text_of(renumber_residues(s, shifted(mol, 1000))), "");
        EXPECT_NE(logical_pdb_records(to_pdb_records(s)),
                  logical_pdb_records(to_pdb_records(before)));
        renumber_atoms(mol, 1000);
        EXPECT_EQ(text_of(renumber_residues(s, shifted(mol, -1000))), "");
        EXPECT_EQ(logical_pdb_records(to_pdb_records(s)),
                  logical_pdb_records(to_pdb_records(before)));
        expect_equal(before, s, id);
    }
}

// --- renumber_residues: rows and items the model does not hold
// --------------------------------------

/// Every author residue number of the owned categories of CIF \p text, as "category.item value",
/// found by the names of the items and not by the table the implementation goes through.
std::vector<std::pair<std::string, int>> author_numbers(const std::string& text) {
    std::vector<std::pair<std::string, int>> out;
    for (const RawCategory& raw : MmcifDocument(text, "written").RawCategories(0)) {
        if (!is_owned_category(raw.name) && raw.name != "_atom_site") continue;
        for (std::size_t i = 0; i < raw.items.size(); ++i) {
            if (raw.items[i].find("auth_seq") == std::string::npos &&
                raw.items[i].find("pdb_seq_num") == std::string::npos) {
                continue;
            }
            for (const auto& row : raw.rows) {
                if (!raw_is_null(row[i]))
                    out.emplace_back(raw.name + "." + raw.items[i], std::stoi(row[i]));
            }
        }
    }
    return out;
}

/// The values of \p item in the rows of \p category in CIF \p text whose \p key is \p value.
std::set<std::string> written_values_of(const std::string& text, const std::string& category,
                                        const std::string& item, const std::string& key,
                                        const std::string& value) {
    std::set<std::string> out;
    for (const RawCategory& raw : MmcifDocument(text, "written").RawCategories(0)) {
        if (raw.name != category) continue;
        const auto column = [&raw](const std::string& name) {
            return static_cast<std::size_t>(std::find(raw.items.begin(), raw.items.end(), name) -
                                            raw.items.begin());
        };
        for (const auto& row : raw.rows) {
            if (row.at(column(key)) == value) out.insert(row.at(column(item)));
        }
    }
    return out;
}

TEST(StructureRenumber, NoOldNumberIsLeftInTheWrittenMmcif) {
    // The numbers of these entries are below LOWEST_NEW, and all of them move by SHIFT.
    constexpr int SHIFT = 5000;
    constexpr int LOWEST_NEW = 4900;
    for (const std::string id : {"2rh1", "1a14", "1l63", "3htb"}) {
        SCOPED_TRACE(id);
        const Structure source = read_cif(id);
        OEChem::OEGraphMol mol;
        to_oemol(source, 0, mol);
        Structure s = from_oemol(mol);
        std::ostringstream old_text;
        write_mmcif_block(s, old_text);
        const auto old_numbers = author_numbers(old_text.str());
        for (const auto& [item, number] : old_numbers) ASSERT_LT(number, LOWEST_NEW) << item;

        EXPECT_EQ(text_of(renumber_residues(s, shifted(mol, SHIFT))), "");
        renumber_atoms(mol, SHIFT);
        write_header(s, mol);
        std::ostringstream text;
        write_mmcif_block(from_oemol(mol), text);
        const auto numbers = author_numbers(text.str());
        EXPECT_EQ(numbers.size(), old_numbers.size());
        std::map<std::string, int> left;
        for (const auto& [item, number] : numbers) left[item] += number < LOWEST_NEW ? 1 : 0;
        for (const auto& [item, count] : left) EXPECT_EQ(count, 0) << item;
        if (id != "2rh1") continue;
        // The unobserved atoms of the ligand 12P are in rows the model does not hold.
        const std::set<std::string> number = {"5416"};
        EXPECT_EQ(written_values_of(text.str(), "_pdbx_unobs_or_zero_occ_atoms", "auth_seq_id",
                                    "auth_comp_id", "12P"),
                  number);
        EXPECT_EQ(written_values_of(text.str(), "_atom_site", "auth_seq_id", "auth_comp_id", "12P"),
                  number);
    }
}

TEST(StructureRenumber, StrandRowsOfStructConfMove) {
    // AlphaFold DB files list strands beside the helices.
    std::ostringstream cif;
    cif << R"(data_t
loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
HELX_RH_AL_P H1 GLY A 1 GLY A 3
STRN S1 GLY A 3 GLY A 5
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
)";
    for (int i = 1; i <= 5; ++i) {
        cif << "ATOM " << i << " C CA GLY A " << i << " A " << i << ' ' << i << " 0 0\n";
    }
    Structure s = MmcifDocument(cif.str(), "t").ReadBlock(0);
    ASSERT_EQ(s.extra_rows.size(), 1u);
    std::vector<RenumberedResidue> residues;
    for (int i = 1; i <= 5; ++i)
        residues.push_back({{"A", i, ' ', "GLY", ""}, {"A", i + 1000, ' ', "GLY", ""}, true});
    EXPECT_EQ(text_of(renumber_residues(s, ResidueRenumbering(residues))), "");
    std::ostringstream text;
    write_mmcif_block(s, text);
    const auto value = [&text](const std::string& item, const std::string& row) {
        return written_values_of(text.str(), "_struct_conf", item, "id", row);
    };
    EXPECT_EQ(value("beg_auth_seq_id", "H1"), (std::set<std::string>{"1001"}));
    EXPECT_EQ(value("beg_auth_seq_id", "S1"), (std::set<std::string>{"1003"}));
    EXPECT_EQ(value("end_auth_seq_id", "S1"), (std::set<std::string>{"1005"}));
}

TEST(StructureRenumber, WholeRowWithoutAPlaceIsDroppedAndReported) {
    using Rows = std::vector<std::vector<std::string>>;
    Structure s;
    s.missing_residues = {{0, id(5, "THR")}};
    const std::vector<std::string> unobserved = {"PDB_model_num", "auth_asym_id", "auth_comp_id",
                                                 "auth_seq_id", "auth_atom_id"};
    // The families are out of order here; the result has them in the order of a PDB file.
    s.extra_rows = {
        {"_pdbx_poly_seq_scheme",
         {"pdb_strand_id", "pdb_mon_id", "pdb_seq_num", "auth_seq_num"},
         {{"A", "THR", "5", "5"}, {"A", "GLY", "6", "6"}, {"A", "GLY", "4", "77"}}},
        {"_struct_site",
         {"id", "pdbx_auth_asym_id", "pdbx_auth_comp_id", "pdbx_auth_seq_id"},
         {{"AC1", "A", "THR", "5"}, {"AC1", "?", "?", "?"}}},
        {"_struct_conn",
         {"conn_type_id", "ptnr1_auth_asym_id", "ptnr1_auth_comp_id", "ptnr1_auth_seq_id",
          "ptnr2_auth_asym_id", "ptnr2_auth_comp_id", "ptnr2_auth_seq_id"},
         {{"covale", "A", "GLY", "3", "A", "THR", "5"},
          {"disulf", "A", "THR", "5", "A", "GLY", "6"},
          {"covale", "A", "GLY", "3", "A", "GLY", "6"}}},
        {"_pdbx_struct_sheet_hbond",
         {"sheet_id", "range_1_auth_asym_id", "range_1_auth_seq_id", "range_2_auth_asym_id",
          "range_2_auth_seq_id"},
         {{"T", "A", "3", "A", "5"}}},
        {"_struct_conf",
         {"conf_type_id", "beg_auth_asym_id", "beg_auth_seq_id", "end_auth_asym_id",
          "end_auth_seq_id"},
         {{"STRN", "A", "4", "A", "5"},
          {"STRN", "A", "4", "A", "6"},
          {"TURN", "A", "x", "A", "?"}}},
        {"_pdbx_unobs_or_zero_occ_atoms",
         unobserved,
         {{"1", "A", "THR", "5", "CB"},
          {"1", "A", "THR", "5", "OG1"},
          {"2", "A", "THR", "5", "CB"},
          {"1", "A", "GLY", "6", "O"}}},
        {"_pdbx_unobs_or_zero_occ_residues",
         {"auth_asym_id", "auth_comp_id", "auth_seq_id"},
         {{"A", "THR", "5"}, {"A", "GLY", "3"}}}};
    // One entry for the atoms of a residue in a model, as for the ones the model holds.
    EXPECT_EQ(text_of(renumber_residues(s, gap_map(3, 4, 6, 9))),
              "REMARK 465 A 5 THR, REMARK 465 A 5 THR, REMARK 470 A 5 THR, REMARK 470 A 5 THR, "
              "_struct_conf A 5 , SHEET A 5 , LINK A 5 THR, SSBOND A 5 THR, SITE A 5 THR, "
              "_pdbx_poly_seq_scheme A 5 THR");
    std::map<std::string, Rows> rows;
    for (const RawCategory& raw : s.extra_rows) rows[raw.name] = raw.rows;
    // The number the depositor gave a residue is not the one of its atoms, and stays.
    EXPECT_EQ(
        rows,
        (std::map<std::string, Rows>{
            {"_pdbx_poly_seq_scheme", {{"A", "GLY", "206", "206"}, {"A", "GLY", "104", "77"}}},
            {"_struct_site", {{"AC1", "?", "?", "?"}}},
            {"_struct_conn", {{"covale", "A", "GLY", "103", "A", "GLY", "206"}}},
            {"_struct_conf", {{"STRN", "A", "104", "A", "206"}, {"TURN", "A", "x", "A", "?"}}},
            {"_pdbx_unobs_or_zero_occ_atoms", {{"1", "A", "GLY", "206", "O"}}},
            {"_pdbx_unobs_or_zero_occ_residues", {{"A", "GLY", "103"}}}}));
}

/// GLY 52 and ALA 53 become 52 and 52A.
ResidueRenumbering inserted_map() {
    return ResidueRenumbering({{{"A", 52, ' ', "GLY", ""}, {"A", 52, ' ', "GLY", ""}, true},
                               {{"A", 53, ' ', "ALA", ""}, {"A", 52, 'A', "ALA", ""}, true}});
}

TEST(StructureRenumber, NewInsertionCodeGetsAColumn) {
    // Without the code the row and the site would name GLY 52.
    Structure s;
    s.extra_rows = {{"_pdbx_unobs_or_zero_occ_atoms",
                     {"auth_asym_id", "auth_comp_id", "auth_seq_id"},
                     {{"A", "GLY", "52"}, {"A", "ALA", "53"}, {"A", "GLY", "52"}}}};
    s.sites = {{"AC1", "", "", {}}};
    s.extra_items["_struct_site"]["AC1"] = {
        {"pdbx_auth_asym_id", "A"}, {"pdbx_auth_comp_id", "ALA"}, {"pdbx_auth_seq_id", "53"}};
    EXPECT_TRUE(renumber_residues(s, inserted_map()).empty());
    EXPECT_EQ(s.extra_rows[0].items, (std::vector<std::string>{"auth_asym_id", "auth_comp_id",
                                                               "auth_seq_id", "PDB_ins_code"}));
    EXPECT_EQ(s.extra_rows[0].rows,
              (std::vector<std::vector<std::string>>{
                  {"A", "GLY", "52", "?"}, {"A", "ALA", "52", "A"}, {"A", "GLY", "52", "?"}}));
    EXPECT_EQ(filed(s, "_struct_site", "AC1", "pdbx_auth_seq_id"), "52");
    EXPECT_EQ(filed(s, "_struct_site", "AC1", "pdbx_auth_ins_code"), "A");
}

TEST(StructureRenumber, FiledItemsOfConnectionsAndCisPeptidesMove) {
    Structure s;
    s.connections = {connection("metalc", id(52, "GLY"), id(53, "ALA")),
                     connection("hydrog", id(52, "GLY"), id(53, "ALA"))};
    const auto keys = identity_keys(s, "_struct_conn");
    s.extra_items["_struct_conn"] = {{keys[0],
                                      {{"pdbx_ptnr3_auth_asym_id", "A"},
                                       {"pdbx_ptnr3_auth_comp_id", "ALA"},
                                       {"pdbx_ptnr3_auth_seq_id", "53"},
                                       {"pdbx_ptnr3_PDB_ins_code", "?"},
                                       {"pdbx_ptnr3_auth_ins_code", "?"}}},
                                     {keys[1], {{"pdbx_ptnr3_auth_seq_id", "?"}}}};
    s.cispeps = {{1, id(52, "GLY"), id(53, "ALA"), 0, 0.5}};
    const auto cis = identity_keys(s, "_struct_mon_prot_cis");
    s.extra_items["_struct_mon_prot_cis"][cis[0]] = {{"pdbx_auth_ins_code", "?"},
                                                     {"pdbx_auth_ins_code_2", "?"}};
    EXPECT_TRUE(renumber_residues(s, inserted_map()).empty());
    const auto new_keys = identity_keys(s, "_struct_conn");
    EXPECT_EQ(filed(s, "_struct_conn", new_keys[0], "pdbx_ptnr3_auth_seq_id"), "52");
    EXPECT_EQ(filed(s, "_struct_conn", new_keys[0], "pdbx_ptnr3_PDB_ins_code"), "A");
    EXPECT_EQ(filed(s, "_struct_conn", new_keys[0], "pdbx_ptnr3_auth_ins_code"), "A");
    EXPECT_EQ(filed(s, "_struct_conn", new_keys[1], "pdbx_ptnr3_auth_seq_id"), "?");
    const auto new_cis = identity_keys(s, "_struct_mon_prot_cis");
    EXPECT_EQ(filed(s, "_struct_mon_prot_cis", new_cis[0], "pdbx_auth_ins_code"), "?");
    EXPECT_EQ(filed(s, "_struct_mon_prot_cis", new_cis[0], "pdbx_auth_ins_code_2"), "A");
}

TEST(StructureRenumber, ThirdPartnerWithoutAPlaceLosesItsNumber) {
    Structure s;
    s.connections = {connection("metalc", id(3, "GLY"), id(6, "GLY"))};
    s.extra_items["_struct_conn"][identity_keys(s, "_struct_conn")[0]] = {
        {"pdbx_ptnr3_auth_asym_id", "A"},
        {"pdbx_ptnr3_auth_comp_id", "THR"},
        {"pdbx_ptnr3_auth_seq_id", "5"},
        {"pdbx_ptnr3_PDB_ins_code", "B"}};
    EXPECT_EQ(text_of(renumber_residues(s, gap_map(3, 4, 6, 9))), "");
    const std::string key = identity_keys(s, "_struct_conn")[0];
    EXPECT_EQ(filed(s, "_struct_conn", key, "pdbx_ptnr3_auth_seq_id"), "?");
    EXPECT_EQ(filed(s, "_struct_conn", key, "pdbx_ptnr3_PDB_ins_code"), "?");
}

TEST(StructureRenumber, DigitInsertionCodeKeepsTheHetText) {
    // "A 1651 EDO" is the key of residue 165 with the code 1, not of a residue 1651.
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back(
        {"A", {model_residue(10, "GLY"), model_residue(165, "EDO", true)}});
    s.models[0].chains[0].residues[1].icode = '1';
    s.het_text = {{"A 1651 EDO", "TEXT"}};
    s.het_atom_counts = {{"A 1651 EDO", {2, 1}}};
    const ResidueRenumbering map(
        {{{"A", 10, ' ', "GLY", ""}, {"A", 1010, ' ', "GLY", ""}, true},
         {{"A", 165, '1', "EDO", ""}, {"A", 1165, '1', "EDO", ""}, false}});
    EXPECT_EQ(text_of(renumber_residues(s, map)), "");
    EXPECT_EQ(s.het_text, (std::map<std::string, std::string>{{"A 11651 EDO", "TEXT"}}));
    EXPECT_EQ(s.het_atom_counts,
              (std::map<std::string, std::pair<int, int>>{{"A 11651 EDO", {2, 1}}}));
}

/// GLY 3, GLY 4 and GLY 6 of the blank chain move by 100.
ResidueRenumbering blank_chain_map() {
    std::vector<RenumberedResidue> residues;
    for (const int n : {3, 4, 6})
        residues.push_back({{"", n, ' ', "GLY", ""}, {"", n + 100, ' ', "GLY", ""}, true});
    return ResidueRenumbering(std::move(residues));
}

TEST(StructureRenumber, FiledItemsOfABlankChainMove) {
    // A blank chain is filed as a null or as an empty text; an item that is not there names none.
    for (const std::string blank : {"?", ".", ""}) {
        SCOPED_TRACE("chain '" + blank + "'");
        Structure s;
        s.sites = {{"AC1", "", "", {}}, {"AC2", "", "", {}}};
        s.extra_items["_struct_site"] = {
            {"AC1",
             {{"pdbx_auth_asym_id", blank},
              {"pdbx_auth_comp_id", "GLY"},
              {"pdbx_auth_seq_id", "4"}}},
            {"AC2", {{"pdbx_auth_comp_id", "GLY"}, {"pdbx_auth_seq_id", "4"}}}};
        s.connections = {connection("metalc", {"", 3, ' ', "GLY"}, {"", 4, ' ', "GLY"})};
        s.extra_items["_struct_conn"][identity_keys(s, "_struct_conn")[0]] = {
            {"pdbx_ptnr3_auth_asym_id", blank},
            {"pdbx_ptnr3_auth_comp_id", "GLY"},
            {"pdbx_ptnr3_auth_seq_id", "6"}};
        s.extra_items["_pdbx_poly_seq_scheme"]["A|3|SER"] = {
            {"pdb_strand_id", blank}, {"pdb_mon_id", "SER"}, {"pdb_seq_num", "5"}};
        EXPECT_EQ(text_of(renumber_residues(s, blank_chain_map())), "");
        EXPECT_EQ(filed(s, "_struct_site", "AC1", "pdbx_auth_seq_id"), "104");
        EXPECT_EQ(filed(s, "_struct_site", "AC2", "pdbx_auth_seq_id"), "4");
        EXPECT_EQ(
            filed(s, "_struct_conn", identity_keys(s, "_struct_conn")[0], "pdbx_ptnr3_auth_seq_id"),
            "106");
        EXPECT_EQ(filed(s, "_pdbx_poly_seq_scheme", "A|3|SER", "pdb_seq_num"), "105");
    }
}

TEST(StructureRenumber, DepositorsNumberOfAnObservedResidueOfABlankChainStays) {
    // The reader files every null, so on a blank chain it files the chain of the residues with
    // atoms too.
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back({"", {model_residue(3, "GLY"), model_residue(4, "GLY")}});
    for (int i = 0; i < 2; ++i) {
        s.models[0].chains[0].residues[i].label_asym_id = "A";
        s.models[0].chains[0].residues[i].label_seq_id = i + 1;
    }
    s.extra_items["_pdbx_poly_seq_scheme"] = {
        {"A|2|GLY", {{"auth_seq_num", "77"}, {"pdb_strand_id", "?"}, {"pdb_ins_code", "?"}}},
        {"A|3|SER",
         {{"pdb_seq_num", "5"},
          {"auth_seq_num", "?"},
          {"pdb_mon_id", "?"},
          {"pdb_strand_id", "?"}}}};
    EXPECT_EQ(text_of(renumber_residues(s, blank_chain_map())), "");
    EXPECT_EQ(s.models[0].chains[0].residues[1].seq_num, 104);
    EXPECT_EQ(filed(s, "_pdbx_poly_seq_scheme", "A|2|GLY", "auth_seq_num"), "77");
    EXPECT_EQ(filed(s, "_pdbx_poly_seq_scheme", "A|3|SER", "pdb_seq_num"), "105");
}

TEST(StructureRenumber, SchemeRowGetsTheNewInsertionCode) {
    // The reader files the null code of a residue with atoms, and the writer prefers a filed null.
    const std::string category = "_pdbx_poly_seq_scheme";
    Structure s = read_cif("2rh1");
    const auto map_of = [](const Structure& from, const ResidueId& old_id,
                           const ResidueId& new_id) {
        std::vector<RenumberedResidue> residues;
        for (const Chain& c : from.models[0].chains) {
            for (const Residue& r : c.residues) {
                const ResidueKey key{c.auth_id, r.seq_num, r.icode, r.name, ""};
                ResidueKey to = key;
                if (same_residue({c.auth_id, r.seq_num, r.icode, r.name}, old_id)) {
                    to.number = new_id.seq_num;
                    to.insertion_code = new_id.icode;
                }
                residues.push_back({key, to, !r.het});
            }
        }
        return ResidueRenumbering(std::move(residues));
    };
    std::string row; // the row key of residue 31
    ResidueId plain;
    for (const Residue& r : s.models[0].chains[0].residues) {
        if (r.seq_num != 31 || !r.label_seq_id) continue;
        row = compose_key({r.label_asym_id, std::to_string(*r.label_seq_id), r.name});
        plain = {"A", 31, ' ', r.name};
    }
    ASSERT_TRUE(raw_is_null(filed(s, category, row, "pdb_ins_code"))) << row;
    const std::string seq_id = row.substr(2, row.rfind('|') - 2);
    const auto written = [&](const Structure& from, const std::string& item) {
        std::ostringstream text;
        write_mmcif_block(from, text);
        return written_values_of(text.str(), category, item, "seq_id", seq_id);
    };
    const ResidueId inserted{"A", 30, 'A', plain.name};
    EXPECT_EQ(text_of(renumber_residues(s, map_of(s, plain, inserted))), "");
    EXPECT_EQ(written(s, "pdb_seq_num"), std::set<std::string>{"30"});
    EXPECT_EQ(written(s, "pdb_ins_code"), std::set<std::string>{"A"});
    std::ostringstream text;
    write_mmcif_block(s, text);
    Structure again = MmcifDocument(text.str(), "w").ReadBlock(0);
    expect_equal(s, again, "2rh1 with residue 30A");

    EXPECT_EQ(text_of(renumber_residues(again, map_of(again, inserted, plain))), "");
    EXPECT_EQ(written(again, "pdb_seq_num"), std::set<std::string>{"31"});
    EXPECT_EQ(written(again, "pdb_ins_code"), std::set<std::string>{"?"});
}

/// GLY 3, GLY 4A and GLY 5 of chain A with atoms, at the positions 1 to 3 of the entity "A".
Structure three_observed() {
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back(
        {"A", {model_residue(3, "GLY"), model_residue(4, "GLY"), model_residue(5, "GLY")}});
    std::vector<Residue>& residues = s.models[0].chains[0].residues;
    residues[1].icode = 'A';
    for (int i = 0; i < 3; ++i) {
        residues[i].label_asym_id = "A";
        residues[i].label_seq_id = i + 1;
    }
    return s;
}

TEST(StructureRenumber, FiledCodeOfASchemeRowGoesWithTheOldCode) {
    // A code of two characters is filed. GLY 4A loses its code, GLY 5 gets one, GLY 3 has none.
    Structure s = three_observed();
    s.extra_items["_pdbx_poly_seq_scheme"] = {
        {"A|1|GLY", {{"auth_seq_num", "71"}, {"pdb_ins_code", "."}}},
        {"A|2|GLY", {{"auth_seq_num", "72"}, {"pdb_ins_code", "AB"}}},
        {"A|3|GLY", {{"pdb_ins_code", "?"}}}};
    const ResidueRenumbering map({{{"A", 3, ' ', "GLY", ""}, {"A", 13, ' ', "GLY", ""}, true},
                                  {{"A", 4, 'A', "GLY", ""}, {"A", 14, ' ', "GLY", ""}, true},
                                  {{"A", 5, ' ', "GLY", ""}, {"A", 14, 'B', "GLY", ""}, true}});
    EXPECT_EQ(text_of(renumber_residues(s, map)), "");
    // What the depositor gave stays, and a row with nothing filed is not kept.
    EXPECT_EQ(s.extra_items.at("_pdbx_poly_seq_scheme"),
              (std::map<std::string, std::vector<std::pair<std::string, std::string>>>{
                  {"A|1|GLY", {{"auth_seq_num", "71"}, {"pdb_ins_code", "."}}},
                  {"A|2|GLY", {{"auth_seq_num", "72"}}}}));
}

TEST(StructureRenumber, FiledNullNumberOfASchemeRowGoesAtZero) {
    // As for the other families: a filed null number goes only when the number becomes 0.
    Structure s = three_observed();
    s.extra_items["_pdbx_poly_seq_scheme"] = {
        {"A|1|GLY", {{"pdb_seq_num", "?"}, {"auth_seq_num", "."}, {"hetero", "n"}}},
        {"A|2|GLY", {{"pdb_seq_num", "?"}, {"auth_seq_num", "."}, {"hetero", "n"}}}};
    const ResidueRenumbering map({{{"A", 3, ' ', "GLY", ""}, {"A", 0, ' ', "GLY", ""}, true},
                                  {{"A", 4, 'A', "GLY", ""}, {"A", 1, 'A', "GLY", ""}, true},
                                  {{"A", 5, ' ', "GLY", ""}, {"A", 2, ' ', "GLY", ""}, true}});
    EXPECT_EQ(text_of(renumber_residues(s, map)), "");
    EXPECT_EQ(s.extra_items.at("_pdbx_poly_seq_scheme"),
              (std::map<std::string, std::vector<std::pair<std::string, std::string>>>{
                  {"A|1|GLY", {{"hetero", "n"}}},
                  {"A|2|GLY", {{"pdb_seq_num", "?"}, {"auth_seq_num", "."}, {"hetero", "n"}}}}));
}

TEST(StructureRenumber, WholeRowsOfABlankChainMove) {
    using Rows = std::vector<std::vector<std::string>>;
    Structure s;
    s.extra_rows = {
        {"_struct_site",
         {"id", "pdbx_auth_asym_id", "pdbx_auth_comp_id", "pdbx_auth_seq_id"},
         {{"AC1", "?", "GLY", "4"}, {"AC2", ".", "GLY", "6"}, {"AC3", "?", "?", "?"}}},
        {"_struct_conn",
         {"conn_type_id", "ptnr1_auth_asym_id", "ptnr1_auth_seq_id", "ptnr2_auth_asym_id",
          "ptnr2_auth_seq_id", "pdbx_ptnr3_auth_asym_id", "pdbx_ptnr3_auth_seq_id"},
         {{"covale", "?", "3", "?", "4", "?", "6"}}},
        {"_pdbx_poly_seq_scheme",
         {"pdb_strand_id", "pdb_mon_id", "pdb_seq_num"},
         {{"?", "SER", "5"}}}};
    EXPECT_EQ(text_of(renumber_residues(s, blank_chain_map())), "");
    ASSERT_EQ(s.extra_rows.size(), 3u);
    EXPECT_EQ(
        s.extra_rows[0].rows,
        (Rows{{"AC1", "?", "GLY", "104"}, {"AC2", ".", "GLY", "106"}, {"AC3", "?", "?", "?"}}));
    EXPECT_EQ(s.extra_rows[1].rows, (Rows{{"covale", "?", "103", "?", "104", "?", "106"}}));
    EXPECT_EQ(s.extra_rows[2].rows, (Rows{{"?", "SER", "105"}}));
}

// --- renumber_residues: residues that meet -------------------------------------------------------

/// Runs renumber_residues, which must refuse with a message that has each of \p names and leave
/// \p s as it is.
void expect_refused(Structure& s, const ResidueRenumbering& map,
                    const std::vector<std::string>& names) {
    const Structure before = s;
    try {
        renumber_residues(s, map);
        ADD_FAILURE() << "no exception";
    } catch (const std::invalid_argument& e) {
        for (const std::string& name : names)
            EXPECT_NE(std::string(e.what()).find(name), std::string::npos) << e.what();
    }
    expect_equal(before, s, "after the exception");
}

/// Residues 201 and 202 of chain A, with the names given, both become 301.
ResidueRenumbering meeting_map(const std::string& first, const std::string& second) {
    return ResidueRenumbering({{{"A", 10, ' ', "GLY", ""}, {"A", 110, ' ', "GLY", ""}, true},
                               {{"A", 201, ' ', first, ""}, {"A", 301, ' ', first, ""}, false},
                               {{"A", 202, ' ', second, ""}, {"A", 301, ' ', second, ""}, false}});
}

Structure two_ligands(const std::string& first, const std::string& second) {
    Structure s;
    s.models.emplace_back();
    s.models[0].chains.push_back({"A",
                                  {model_residue(10, "GLY"), model_residue(201, first, true),
                                   model_residue(202, second, true)}});
    return s;
}

TEST(StructureRenumber, WatersThatMeetAreRefused) {
    Structure s = two_ligands("HOH", "HOH");
    s.missing_residues = {{0, id(11, "SER")}};
    expect_refused(s, meeting_map("HOH", "HOH"), {"A 201 HOH", "A 202 HOH"});

    // The two can be in different Chain entries, and in a later model.
    s = two_ligands("HOH", "HOH");
    s.models.push_back(s.models[0]);
    s.models[0].chains[0].residues.pop_back();
    s.models[1].chains.push_back({"A", {s.models[1].chains[0].residues.back()}});
    s.models[1].chains[0].residues.pop_back();
    expect_refused(s, meeting_map("HOH", "HOH"), {"A 201 HOH", "A 202 HOH"});
}

TEST(StructureRenumber, HetEntriesThatMeetAreRefused) {
    // EDO 202 has no atoms in the models, only HET data.
    const auto one_ligand = [] {
        Structure s = two_ligands("EDO", "EDO");
        s.models[0].chains[0].residues.pop_back();
        return s;
    };
    const std::vector<std::string> names = {"A 201 EDO", "A 202 EDO"};
    Structure text = one_ligand();
    text.het_text = {{"A 201 EDO", "FIRST"}, {"A 202 EDO", "SECOND"}};
    expect_refused(text, meeting_map("EDO", "EDO"), names);
    Structure counts = one_ligand();
    counts.het_atom_counts = {{"A 201 EDO", {4, 1}}, {"A 202 EDO", {4, 0}}};
    expect_refused(counts, meeting_map("EDO", "EDO"), names);
    // The residue with atoms would get the data of the other one.
    Structure absent = one_ligand();
    absent.het_text = {{"A 202 EDO", "SECOND"}};
    expect_refused(absent, meeting_map("EDO", "EDO"), names);
    Structure verbatim = one_ligand();
    verbatim.extra_pdb_records = {{"HET   ", " EDO  A 202       4"}};
    verbatim.extra_pdb_positions = {0};
    expect_refused(verbatim, meeting_map("EDO", "EDO"), names);
}

TEST(StructureRenumber, ResiduesWithDifferentNamesMayMeet) {
    Structure s = two_ligands("EDO", "GOL");
    s.het_text = {{"A 201 EDO", "FIRST"}, {"A 202 GOL", "SECOND"}};
    s.het_atom_counts = {{"A 201 EDO", {4, 1}}, {"A 202 GOL", {6, 1}}};
    EXPECT_EQ(text_of(renumber_residues(s, meeting_map("EDO", "GOL"))), "");
    EXPECT_EQ(s.models[0].chains[0].residues[1].seq_num, 301);
    EXPECT_EQ(s.models[0].chains[0].residues[2].seq_num, 301);
    EXPECT_EQ(s.het_text, (std::map<std::string, std::string>{{"A 301 EDO", "FIRST"},
                                                              {"A 301 GOL", "SECOND"}}));
    EXPECT_EQ(s.het_atom_counts, (std::map<std::string, std::pair<int, int>>{
                                     {"A 301 EDO", {4, 1}}, {"A 301 GOL", {6, 1}}}));
}

TEST(StructureRenumber, ResiduesThatSharedAPositionMayMoveTogether) {
    Structure s = two_ligands("HOH", "HOH");
    s.models[0].chains[0].residues[2].seq_num = 201;
    s.het_text = {{"A 201 HOH", "TEXT"}};
    EXPECT_EQ(text_of(renumber_residues(s, meeting_map("HOH", "HOH"))), "");
    EXPECT_EQ(s.models[0].chains[0].residues[1].seq_num, 301);
    EXPECT_EQ(s.models[0].chains[0].residues[2].seq_num, 301);
    EXPECT_EQ(s.het_text, (std::map<std::string, std::string>{{"A 301 HOH", "TEXT"}}));
}

// --- the whole path ------------------------------------------------------------------------------

std::string as_pdb(const OEChem::OEMolBase& mol) {
    OEPlatform::oeosstream text;
    OEChem::oemolostream ofs(&text, false);
    ofs.SetFormat(OEChem::OEFormat::PDB);
    OEChem::OEGraphMol copy(mol);
    OEChem::OEWriteMolecule(ofs, copy);
    ofs.flush();
    return text.str();
}

TEST(StructureRenumber, FileReadBackAgrees) {
    // The covalent LINK records of 2RH1 come from mmCIF, those of 6LU7 from PDB.
    const std::vector<std::pair<std::string, std::vector<std::string>>> files = {
        {"1CBN", {"HELIX", "SHEET", "disulf"}},
        {"2rh1", {"HELIX", "SHEET", "disulf", "covale"}},
        {"6LU7", {"HELIX", "SHEET", "covale"}}};
    for (const auto& [id, expected] : files) {
        SCOPED_TRACE(id);
        OEChem::OEGraphMol mol;
        load_molecule(id, mol);
        Structure s = from_oemol(mol);
        const std::vector<std::string> before = residues_and_atoms(s, 0);
        const std::vector<Vec3> centers = residue_centers(s);
        const std::vector<std::string> families = families_of(s);
        for (const std::string& family : expected)
            EXPECT_TRUE(std::count(families.begin(), families.end(), family)) << family;
        renumber_residues(s, shifted(mol, 1000));
        renumber_atoms(mol, 1000);
        write_header(s, mol);

        OEChem::OEGraphMol from_pdb;
        read_pdb_text(as_pdb(mol), from_pdb);
        const Structure pdb = from_oemol(from_pdb);
        expect_same_entries(residues_and_atoms(pdb, 1000), before);
        expect_same_centers(residue_centers(pdb), centers);

        std::ostringstream text;
        write_mmcif_block(from_oemol(mol), text);
        const Structure cif = MmcifDocument(text.str(), "w").ReadBlock(0);
        expect_same_entries(residues_and_atoms(cif, 1000), before);
        expect_same_centers(residue_centers(cif), centers);
    }
}

} // namespace
