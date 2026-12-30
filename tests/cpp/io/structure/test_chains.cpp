/// \file test_chains.cpp
/// \brief rename_chains and remove_chains, of a Structure and of a molecule.

#include <gtest/gtest.h>
#include <oechem.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <clocale>
#include <cstddef>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../../../src/io/structure/mmcif_carriers.h"
#include "../../../../src/io/structure/pdb_format.h"
#include "../../../../src/io/structure/pdb_records_internal.h"
#include "../support/fixtures.h"
#include "vallis/chem/annotation.h"
#include "vallis/chem/io/chains.h"
#include "vallis/chem/io/structure/chains.h"
#include "vallis/chem/io/structure/mmcif.h"
#include "vallis/chem/io/structure/mmcif_write.h"
#include "vallis/chem/io/structure/oemol_bridge.h"
#include "vallis/chem/io/structure/pdb_records.h"

namespace {
namespace annotation = vallis::chem::annotation;
namespace io = vallis::chem::io;
namespace structure = vallis::chem::io::structure;
using namespace vallis::chem::io::structure;
using io::test::fixture_path;
using io::test::load_molecule;
using io::test::load_with_oechem;
using io::test::oechem_text;

using Names = std::map<std::string, std::string>;
using Chains = std::set<std::string>;

// --- structures and molecules ----------------------------------------------------------------

/// The two files of 4INS. As mmCIF it has label ids, extra items and assemblies that PDB lacks.
constexpr std::array<const char*, 2> SOURCES = {"pdb", "cif"};

Structure read_cif(const std::string& file) {
    return MmcifDocument(read_text_file(fixture_path(file)), file).ReadBlock(0);
}

void load(const std::string& source, OEChem::OEMolBase& mol) {
    if (source == "pdb") {
        load_molecule("4INS", mol);
    } else {
        to_oemol(read_cif("4INS.cif"), 0, mol);
    }
    ASSERT_GT(mol.NumAtoms(), 1000u);
}

Structure insulin(const std::string& source) {
    if (source == "cif") return read_cif("4INS.cif");
    OEChem::OEGraphMol mol;
    load(source, mol);
    return from_oemol(mol);
}

std::string cif_text(const Structure& s) {
    std::ostringstream out;
    write_mmcif_block(s, out);
    return out.str();
}

Structure read_back(const Structure& s) {
    return MmcifDocument(cif_text(s), "written").ReadBlock(0);
}

/// \p s without its label ids and the ids of entities that are no polymers. Those of a PDB file are
/// derived on each reading, and other chains give others.
Structure without_label_ids(Structure s) {
    s.meta.labels_derived.clear();
    for (Entity& e : s.entities) {
        e.subchains.clear();
        if (e.strand_ids.empty()) e.id.clear();
    }
    for (Model& m : s.models) {
        for (Chain& c : m.chains) {
            for (Residue& r : c.residues) {
                r.label_asym_id.clear();
                r.label_seq_id.reset();
                r.entity_id.clear();
            }
        }
    }
    return s;
}

/// \p s without what from_oemol makes of the residues each time: the templates, and the order of
/// the components that no record lists.
Structure without_templates(Structure s) {
    for (Component& c : s.components) {
        c.has_template = false;
        c.atoms.clear();
        c.bonds.clear();
    }
    std::sort(s.components.begin(), s.components.end(),
              [](const Component& a, const Component& b) { return a.id < b.id; });
    return s;
}

void expect_equal(const Structure& a, const Structure& b) {
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << why;
}

/// What a caller can see of a molecule: atoms and residues, header, annotation sets.
std::string state_of(const OEChem::OEMolBase& mol) {
    std::ostringstream out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        out << a->GetIdx() << ' ' << a->GetName() << ' ' << r.GetExtChainID() << ' '
            << r.GetChainID() << ' ' << r.GetSubChainID() << ' ' << r.GetEntityID() << ' '
            << r.GetResidueNumber() << r.GetInsertCode() << ' ' << a->GetImplicitHCount() << '\n';
    }
    for (OESystem::OEIter<const OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        out << p->GetTag() << p->GetValue() << '\n';
    out << OEChem::OEGetMMCIFData(mol) << '\n';
    if (mol.HasData(OESystem::OEGetTag(annotation::ANNOTATIONS_TAG)))
        out << annotation::to_json(annotation::get_annotations(mol));
    return out.str();
}

Chains atom_chains(const OEChem::OEMolBase& mol) {
    Chains out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        out.insert(OEChem::OEAtomGetResidue(a).GetExtChainID());
    return out;
}

// --- every author chain a structure names -------------------------------------------------------

bool contains(const std::string& text, const std::string& part) {
    return text.find(part) != std::string::npos;
}

/// True for an mmCIF item of author chain ids by its name, so without the table the
/// implementation goes through. An asym_id_list or an asym_id is of label ids.
bool names_author_chain(const std::string& item) {
    return contains(item, "auth_asym") || contains(item, "strand_id") ||
           contains(item, "pdb_asym_id") || contains(item, "PDB_chain");
}

std::vector<std::string> split(const std::string& text) { return compnd_chain_ids(text); }

using Places = std::map<std::string, Chains>;

/// The author chains by the field that names them. \p entity_text has the COMPND tokens.
Places places_of(const Structure& s) {
    Places out;
    const auto add = [&out](const std::string& place, const ResidueId& id) {
        // The registration of a first strand names no residue.
        if (!id.chain.empty()) out[place].insert(id.chain);
    };
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) out["atoms"].insert(c.auth_id);
    }
    for (const Entity& e : s.entities) {
        for (const std::string& strand : e.strand_ids) out["strand_ids"].insert(strand);
        for (const SpecToken& token : e.compnd) {
            if (token.first != "CHAIN") continue;
            for (const std::string& chain : split(token.second)) out["COMPND"].insert(chain);
        }
    }
    for (const DbRef& d : s.dbrefs) out["DBREF"].insert(d.chain);
    for (const SeqAdv& a : s.seqadvs) add("SEQADV", a.res);
    for (const ModRes& m : s.modres) add("MODRES", m.res);
    for (const auto& [key, text] : s.het_text) out["het_text"].insert(key.substr(0, key.find(' ')));
    for (const auto& [key, counts] : s.het_atom_counts)
        out["het_atom_counts"].insert(key.substr(0, key.find(' ')));
    for (const Helix& h : s.helices) {
        add("HELIX", h.begin);
        add("HELIX", h.end);
    }
    for (const Sheet& sheet : s.sheets) {
        for (const Strand& st : sheet.strands) {
            for (const ResidueId* id : {&st.begin, &st.end, &st.cur, &st.prev}) add("SHEET", *id);
        }
    }
    for (const Connection& c : s.connections) {
        add(c.type, c.p1.res);
        add(c.type, c.p2.res);
    }
    for (const CisPep& c : s.cispeps) {
        add("CISPEP", c.pep1);
        add("CISPEP", c.pep2);
    }
    for (const Site& site : s.sites) {
        for (const ResidueId& id : site.residues) add("SITE", id);
    }
    for (const Assembly& a : s.assemblies) {
        for (const AssemblyGen& g : a.gens)
            out["REMARK 350"].insert(g.chains.begin(), g.chains.end());
    }
    for (const MissingResidue& m : s.missing_residues) add("REMARK 465", m.res);
    for (const MissingAtoms& m : s.missing_atoms) add("REMARK 470", m.res);
    const auto add_raw = [&out](const std::string& category, const std::string& item,
                                const std::string& raw) {
        if (!names_author_chain(item) || raw_is_null(raw)) return;
        std::string place = category;
        place.append(".").append(item);
        for (const std::string& chain : split(text_from_raw(raw))) out[place].insert(chain);
    };
    for (const auto& [category, rows] : s.extra_items) {
        for (const auto& [key, items] : rows) {
            for (const auto& [item, raw] : items) add_raw(category, item, raw);
        }
    }
    for (const RawCategory& raw : s.extra_rows) {
        for (const auto& row : raw.rows) {
            for (std::size_t i = 0; i < row.size(); ++i) add_raw(raw.name, raw.items[i], row[i]);
        }
    }
    return out;
}

/// The author chains in the categories of CIF \p text that the writer makes from the model.
Places places_in_cif(const std::string& text) {
    Places out;
    for (const RawCategory& raw : MmcifDocument(text, "written").RawCategories(0)) {
        if (find_carrier(raw.name) == nullptr && !raw.name.starts_with("_vallis") &&
            raw.name != "_pdbx_branch_scheme") {
            continue;
        }
        for (std::size_t i = 0; i < raw.items.size(); ++i) {
            if (!names_author_chain(raw.items[i])) continue;
            // What the depositor called a sugar, which stays.
            if (raw.name == "_pdbx_branch_scheme" && raw.items[i] == "auth_asym_id") continue;
            for (const auto& row : raw.rows) {
                if (raw_is_null(row[i])) continue;
                for (const std::string& chain : split(text_from_raw(row[i])))
                    out[raw.name + "." + raw.items[i]].insert(chain);
            }
        }
    }
    return out;
}

/// The places of \p places that name one of \p chains.
std::string places_with(const Places& places, const Chains& chains) {
    std::string out;
    for (const auto& [place, named] : places) {
        for (const std::string& chain : named) {
            if (chains.count(chain) != 0) out.append(place).append(": ").append(chain).append("\n");
        }
    }
    return out;
}

/// The columns of the chain ids in the PDB records that name residues or chains.
Places places_in_pdb(const std::vector<PdbRecord>& records) {
    static const std::map<std::string, std::vector<int>> COLUMNS = {
        {"SEQRES", {12}},     {"DBREF", {13}},    {"DBREF1", {13}},     {"DBREF2", {13}},
        {"SEQADV", {17}},     {"MODRES", {17}},   {"HET", {13}},        {"HELIX", {20, 32}},
        {"SSBOND", {16, 30}}, {"LINK", {22, 52}}, {"CISPEP", {16, 30}}, {"SITE", {23, 34, 45, 56}},
        {"SHEET", {22, 33}}};
    Places out;
    for (const PdbRecord& r : records) {
        const std::string tag = trim_tag(r.first);
        const std::string line = join_line(r);
        const auto columns = COLUMNS.find(tag);
        if (columns != COLUMNS.end()) {
            for (const int column : columns->second) {
                const std::string chain = col(line, column, column);
                if (!chain.empty()) out[tag].insert(chain);
            }
        }
        const std::size_t list = line.find("CHAINS:");
        if (remark_number(r) == 350 && list != std::string::npos) {
            for (const std::string& chain : split(line.substr(list + 7)))
                out["REMARK 350"].insert(chain);
        }
    }
    return out;
}

const Entity* entity_with(const Structure& s, const std::string& strand) {
    for (const Entity& e : s.entities) {
        if (std::find(e.strand_ids.begin(), e.strand_ids.end(), strand) != e.strand_ids.end())
            return &e;
    }
    return nullptr;
}

const Assembly* assembly(const Structure& s, const std::string& id) {
    for (const Assembly& a : s.assemblies) {
        if (a.id == id) return &a;
    }
    return nullptr;
}

std::vector<std::vector<std::string>> strands_of(const Structure& s) {
    std::vector<std::vector<std::string>> out;
    for (const Entity& e : s.entities) {
        if (!e.strand_ids.empty()) out.push_back(e.strand_ids);
    }
    return out;
}

using Strands = std::vector<std::vector<std::string>>;

/// Gives entity 1 a third chain that has no atoms.
void add_unobserved_chain(Structure& s, const std::string& chain) {
    Entity& e = s.entities.front();
    e.strand_ids.push_back(chain);
    for (SpecToken& token : e.compnd) {
        if (token.first == "CHAIN") token.second += ", " + chain;
    }
    s.missing_residues.push_back({0, {chain, 1, ' ', "GLY"}});
    s.missing_residues.push_back({0, {chain, 2, ' ', "ILE"}});
}

/// A structure with one glycine in each of the chains.
Structure glycines(const std::vector<std::string>& chains) {
    Structure s;
    Model m;
    for (const std::string& chain : chains) {
        Residue r;
        r.name = "GLY";
        r.seq_num = 5;
        Atom a;
        a.name = "CA";
        a.element = "C";
        r.atoms = {a};
        m.chains.push_back({chain, {r}});
    }
    s.models = {m};
    return s;
}

/// The PDB pairs of \p mol as records.
std::vector<PdbRecord> pair_records(const OEChem::OEMolBase& mol) {
    std::vector<PdbRecord> out;
    for (const auto& [tag, value] : io::test::pdb_pairs(mol)) out.emplace_back(tag, value);
    return out;
}

void read_pdb(const std::string& text, OEChem::OEMolBase& mol) {
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ASSERT_TRUE(ifs.openstring(text));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
}

/// 4INS.pdb with chain A blank, as old files write it: the column is empty, and the lists of
/// COMPND and REMARK 350 say NULL.
std::string insulin_with_a_blank_chain() {
    static const std::map<std::string, std::vector<std::size_t>> COLUMNS = {
        {"ATOM", {21}},
        {"HETATM", {21}},
        {"TER", {21}},
        {"SEQRES", {11}},
        {"DBREF", {12}},
        {"HET", {12}},
        {"SSBOND", {15, 29}},
        {"HELIX", {19, 31}},
        {"LINK", {21, 51}},
        {"SITE", {22, 33, 44, 55}},
        {"SHEET", {21, 32, 49, 64}}};
    std::istringstream in(read_text_file(fixture_path("../4INS.pdb")));
    std::string out;
    for (std::string line; std::getline(in, line);) {
        const std::string tag = trim_tag(line.substr(0, 6));
        const auto columns = COLUMNS.find(tag);
        if (columns != COLUMNS.end()) {
            for (const std::size_t column : columns->second) {
                if (column < line.size() && line[column] == 'A') line[column] = ' ';
            }
        }
        const std::size_t list = tag == "COMPND"                  ? line.find(" CHAIN: A,")
                                 : line.starts_with("REMARK 350") ? line.find("CHAINS: A,")
                                                                  : std::string::npos;
        if (list != std::string::npos) line.replace(line.find(": A,", list) + 2, 1, "NULL");
        out += line + "\n";
    }
    return out;
}

// --- rename_chains
// ------------------------------------------------------------------------------

TEST(RenameChains, EveryRecordFollows) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        const Structure before = insulin(source);
        Structure s = before;
        const std::string named = places_with(places_of(s), {"A", "B"});
        for (const char* family : {"atoms", "strand_ids", "COMPND", "DBREF", "HELIX", "SHEET",
                                   "disulf", "metalc", "SITE", "REMARK 350"}) {
            EXPECT_TRUE(contains(named, std::string(family) + ": B")) << family;
        }
        structure::rename_chains(s, {{"A", "X"}, {"B", "LONG"}});
        EXPECT_EQ(places_with(places_of(s), {"A", "B"}), "");
        EXPECT_EQ(places_with(places_in_cif(cif_text(s)), {"A", "B"}), "");
        std::string renamed = places_with(places_of(s), {"X", "LONG"});
        for (const auto& [from, to] : Names{{": A\n", ": X\n"}, {": B\n", ": LONG\n"}}) {
            EXPECT_EQ(std::count(renamed.begin(), renamed.end(), '\n'),
                      std::count(named.begin(), named.end(), '\n'));
        }
        structure::rename_chains(s, {{"X", "A"}, {"LONG", "B"}});
        expect_equal(s, before);
        EXPECT_EQ(cif_text(s), cif_text(before));
    }
}

TEST(RenameChains, SwapsTwoChains) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        const Structure before = from_oemol(mol);
        io::rename_chains(mol, {{"A", "B"}, {"B", "A"}});
        const Structure s = from_oemol(mol);
        ASSERT_GE(s.connections.size(), 2u);
        const auto bridge =
            std::find_if(s.connections.begin(), s.connections.end(), [](const Connection& c) {
                return c.type == "disulf" && c.p1.res.chain != c.p2.res.chain;
            });
        ASSERT_NE(bridge, s.connections.end());
        EXPECT_EQ(het_key(bridge->p1.res), "B 7 CYS");
        EXPECT_EQ(het_key(bridge->p2.res), "A 7 CYS");
        EXPECT_EQ(strands_of(before), (Strands{{"A", "C"}, {"B", "D"}}));
        EXPECT_EQ(strands_of(s), (Strands{{"B", "C"}, {"A", "D"}}));
        ASSERT_GE(s.models[0].chains.size(), 2u);
        EXPECT_EQ(s.models[0].chains[0].auth_id, "B");
        EXPECT_EQ(s.models[0].chains[0].residues.size(), 21u);
        EXPECT_EQ(s.models[0].chains[1].auth_id, "A");
        EXPECT_EQ(s.models[0].chains[1].residues.size(), 30u);

        io::rename_chains(mol, {{"A", "B"}, {"B", "A"}});
        expect_equal(from_oemol(mol), before);
    }
}

TEST(RenameChains, WrittenFilesReadBack) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        io::rename_chains(mol, {{"A", "X"}});
        EXPECT_EQ(atom_chains(mol), (Chains{"B", "C", "D", "X"}));
        const Structure s = from_oemol(mol);
        EXPECT_EQ(places_with(places_of(s), {"A"}), "");

        OEChem::OEGraphMol again;
        OEChem::oemolistream ifs;
        ifs.SetFormat(OEChem::OEFormat::PDB);
        ASSERT_TRUE(ifs.openstring(oechem_text(mol, OEChem::OEFormat::PDB)));
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, again));
        std::vector<PdbRecord> records;
        for (const auto& [tag, value] : io::test::pdb_pairs(again))
            records.emplace_back(tag, value);
        const Places pdb = places_in_pdb(records);
        EXPECT_EQ(places_with(pdb, {"A"}), "");
        for (const char* family : {"SEQRES", "DBREF", "HELIX", "SSBOND", "SITE", "REMARK 350"})
            EXPECT_EQ(pdb.at(family).count("X"), 1u) << family;
        EXPECT_EQ(places_with(places_of(from_oemol(again)), {"A"}), "");

        const Structure cif = read_back(s);
        EXPECT_EQ(places_with(places_of(cif), {"A"}), "");
        const Places places = places_of(cif);
        for (const char* family :
             {"atoms", "strand_ids", "DBREF", "HELIX", "disulf", "SITE", "REMARK 350"})
            EXPECT_EQ(places.at(family).count("X"), 1u) << family;
        // LINK is of the zinc and chain B.
        EXPECT_EQ(places.at("metalc"), (Chains{"B", "D"}));
    }
}

TEST(RenameChains, RefusesBadNames) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        const std::string before = state_of(mol);
        const Structure s = from_oemol(mol);
        for (const Names& names :
             {Names{{"Z", "Y"}}, Names{{"Z", "Z"}}, Names{{"A", ""}}, Names{{"A", "A,B"}},
              Names{{"A", "A B"}}, Names{{"A", "A\t"}}, Names{{"A", "A:B"}}, Names{{"A", "A'"}},
              Names{{"A", "\"A"}}, Names{{"A", "A;B"}}, Names{{"A", "C"}},
              Names{{"A", "X"}, {"B", "X"}}, Names{{"A", "B"}, {"B", "C"}},
              Names{{"A", "X"}, {"Z", "Y"}}}) {
            SCOPED_TRACE(names.begin()->first + " to '" + names.begin()->second + "'");
            EXPECT_THROW(io::rename_chains(mol, names), std::invalid_argument);
            EXPECT_EQ(state_of(mol), before);
            Structure edited = s;
            EXPECT_THROW(structure::rename_chains(edited, names), std::invalid_argument);
            expect_equal(edited, s);
        }
    }
}

TEST(RenameChains, RefusesControlCharacters) {
    // OEChem cuts a chain id at a NUL, so "X\0A" and "X\0B" would merge A and B into X.
    const std::string with_nul("X\0A", 3);
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        annotation::AnnotationSet set;
        annotation::Annotation note("note");
        note.AddTarget(annotation::Target::Residue({"A", 1, ' ', "GLY", ""}));
        set.Add(note);
        annotation::set_annotations(mol, set);
        const std::string before = state_of(mol);
        const Structure s = from_oemol(mol);
        for (const Names& names :
             {Names{{"A", with_nul}}, Names{{"A", with_nul}, {"B", std::string("X\0B", 3)}},
              Names{{"A", "\x01"}}, Names{{"A", "A\x7f"}}, Names{{"A", std::string(1, '\0')}}}) {
            SCOPED_TRACE(names.begin()->first + " to " +
                         std::to_string(names.begin()->second.size()) + " characters");
            for (const io::AttachedAnnotations attached :
                 {io::AttachedAnnotations::THROW, io::AttachedAnnotations::CLEAR,
                  io::AttachedAnnotations::REWRITE}) {
                try {
                    io::rename_chains(mol, names, attached);
                    ADD_FAILURE() << "no exception";
                } catch (const std::invalid_argument& e) {
                    EXPECT_NE(std::string(e.what()).find("control character"), std::string::npos)
                        << e.what();
                }
                EXPECT_EQ(state_of(mol), before);
            }
            Structure edited = s;
            EXPECT_THROW(structure::rename_chains(edited, names), std::invalid_argument);
            expect_equal(edited, s);
            EXPECT_THROW(annotation::rename_chains(set, names), std::invalid_argument);
        }
    }
}

/// LC_CTYPE set to a UTF-8 locale while it lives, as Python sets it from the environment.
class Utf8Locale {
public:
    Utf8Locale() {
        const char* current = std::setlocale(LC_CTYPE, nullptr);
        if (current != nullptr) previous_ = current;
        for (const char* name : {"C.UTF-8", "en_US.UTF-8"}) {
            if (std::setlocale(LC_CTYPE, name) != nullptr) {
                set_ = true;
                break;
            }
        }
    }
    Utf8Locale(const Utf8Locale&) = delete;
    Utf8Locale& operator=(const Utf8Locale&) = delete;
    ~Utf8Locale() { std::setlocale(LC_CTYPE, previous_.c_str()); }
    [[nodiscard]] bool IsSet() const { return set_; }

private:
    std::string previous_ = "C";
    bool set_ = false;
};

TEST(RenameChains, AcceptsUtf8NamesUnderAUtf8Locale) {
    // To a UTF-8 locale on macOS, 0x80 of "\u03c0" and 0x85 of "\u00c5" are control characters
    // and 0xa0 of "\u00e0" is white space.
    const Utf8Locale locale;
    if (!locale.IsSet()) GTEST_SKIP() << "no UTF-8 locale";
    const std::string pi = "\xcf\x80";
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        try {
            io::remove_chains(mol, {pi});
            ADD_FAILURE() << "no exception";
        } catch (const std::invalid_argument& e) {
            EXPECT_NE(std::string(e.what()).find("there is no chain '" + pi + "'"),
                      std::string::npos)
                << e.what();
        }
        const Names names = {{"A", pi}, {"B", "\xc3\x85"}, {"C", "\xc3\xa0"}};
        Structure s = from_oemol(mol);
        io::rename_chains(mol, names);
        EXPECT_EQ(atom_chains(mol), (Chains{pi, "\xc3\x85", "\xc3\xa0", "D"}));
        structure::rename_chains(s, names);
        Chains renamed;
        for (const Chain& c : s.models[0].chains) renamed.insert(c.auth_id);
        EXPECT_EQ(renamed, atom_chains(mol));
    }
}

TEST(RenameChains, NamesThatStayChangeNothing) {
    OEChem::OEGraphMol mol;
    load("pdb", mol);
    annotation::AnnotationSet set;
    annotation::Annotation note("note");
    note.AddTarget(annotation::Target::Residue({"A", 1, ' ', "GLY", ""}));
    set.Add(note);
    annotation::set_annotations(mol, set);
    const std::string before = state_of(mol);
    for (const io::AttachedAnnotations attached :
         {io::AttachedAnnotations::THROW, io::AttachedAnnotations::CLEAR,
          io::AttachedAnnotations::REWRITE}) {
        io::rename_chains(mol, {}, attached);
        io::rename_chains(mol, {{"A", "A"}, {"C", "C"}}, attached);
        EXPECT_EQ(state_of(mol), before);
    }
}

TEST(RenameChains, AttachedAnnotations) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        annotation::AnnotationSet set;
        annotation::Annotation note("note");
        note.AddTarget(annotation::Target::Residue({"A", 1, ' ', "GLY", ""}));
        note.AddTarget(annotation::Target::Residue({"B", 1, ' ', "PHE", ""}));
        note.AddTarget(annotation::Target::Residue({"A", 1, ' ', "GLY", "protein"}));
        set.Add(note);
        annotation::set_annotations(mol, set);
        const std::string before = state_of(mol);

        EXPECT_THROW(io::rename_chains(mol, {{"A", "X"}}), std::invalid_argument);
        EXPECT_EQ(state_of(mol), before);

        OEChem::OEGraphMol cleared(mol);
        io::rename_chains(cleared, {{"A", "X"}}, io::AttachedAnnotations::CLEAR);
        EXPECT_FALSE(cleared.HasData(OESystem::OEGetTag(annotation::ANNOTATIONS_TAG)));
        EXPECT_EQ(atom_chains(cleared).count("X"), 1u);

        io::rename_chains(mol, {{"A", "X"}}, io::AttachedAnnotations::REWRITE);
        const auto targets = annotation::get_annotations(mol).Get("a1").GetTargets();
        ASSERT_EQ(targets.size(), 3u);
        EXPECT_EQ(targets[0].residue.chain, "X");
        EXPECT_EQ(targets[0].residue.name, "GLY");
        EXPECT_EQ(targets[1].residue.chain, "B");
        EXPECT_EQ(targets[2].residue.chain, "A");
        EXPECT_EQ(targets[2].residue.component, "protein");
    }
}

TEST(RenameChains, SetThatCannotFollowLeavesTheMolecule) {
    // The set names a residue of a chain X that the molecule does not have.
    OEChem::OEGraphMol mol;
    load("cif", mol);
    annotation::AnnotationSet set;
    annotation::Annotation note("note");
    note.AddTarget(annotation::Target::Residue({"A", 1, ' ', "GLY", ""}));
    note.AddTarget(annotation::Target::Residue({"X", 1, ' ', "GLY", ""}));
    set.Add(note);
    annotation::set_annotations(mol, set);
    const std::string before = state_of(mol);
    EXPECT_THROW(io::rename_chains(mol, {{"A", "X"}}, io::AttachedAnnotations::REWRITE),
                 std::invalid_argument);
    EXPECT_EQ(state_of(mol), before);
}

TEST(RenameChains, HeaderOnlyChain) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        Structure s = from_oemol(mol);
        add_unobserved_chain(s, "E");
        write_header(s, mol);
        ASSERT_EQ(places_of(from_oemol(mol)).at("REMARK 465"), (Chains{"E"}));
        ASSERT_EQ(atom_chains(mol).count("E"), 0u);
        io::rename_chains(mol, {{"E", "F"}});
        s = from_oemol(mol);
        EXPECT_EQ(places_of(s).at("REMARK 465"), (Chains{"F"}));
        EXPECT_EQ(strands_of(s), (Strands{{"A", "C", "F"}, {"B", "D"}}));
        EXPECT_EQ(places_with(places_of(s), {"E"}), "");
        // A name that only the header has is taken as well.
        EXPECT_THROW(io::rename_chains(mol, {{"A", "F"}}), std::invalid_argument);
    }
}

TEST(RenameChains, ChainThatIsAPrefixOfAnother) {
    // The ids are compared whole, in lists and in the keys of HET data too.
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        Structure s = insulin(source);
        structure::rename_chains(s, {{"B", "AA"}, {"C", "A-2"}, {"D", "AA-2"}});
        structure::rename_chains(s, {{"A", "Q"}});
        EXPECT_EQ(strands_of(s), (Strands{{"Q", "A-2"}, {"AA", "AA-2"}}));
        EXPECT_EQ(places_with(places_of(s), {"A"}), "");
        structure::rename_chains(s, {{"AA", "A"}});
        EXPECT_EQ(strands_of(s), (Strands{{"Q", "A-2"}, {"A", "AA-2"}}));
        EXPECT_EQ(places_with(places_of(s), {"AA"}), "");
        structure::rename_chains(s, {{"Q", "A"}, {"A", "B"}, {"A-2", "C"}, {"AA-2", "D"}});
        expect_equal(s, insulin(source));
    }
}

TEST(RenameChains, LongNamesStayInTheMmcifBlock) {
    OEChem::OEGraphMol mol;
    load("cif", mol);
    Structure expected = from_oemol(mol);
    const Names names = {{"A", "A-2"}, {"D", "HEAVY"}};
    structure::rename_chains(expected, names);
    io::rename_chains(mol, names);
    expect_equal(from_oemol(mol), expected);
    EXPECT_EQ(atom_chains(mol), (Chains{"A-2", "B", "C", "HEAVY"}));
}

TEST(RenameChains, HeaderOfTheMoleculeIsThatOfTheStructure) {
    for (const std::string id : {"1IGT", "2rh1", "4INS"}) {
        SCOPED_TRACE(id);
        OEChem::OEGraphMol mol;
        load_molecule(id, mol);
        Structure s = from_oemol(mol);
        const Names names = {{"A", "R"}};
        structure::rename_chains(s, names);
        io::rename_chains(mol, names);
        expect_equal(from_oemol(mol), s);
    }
}

TEST(RenameChains, BlockWithAnAtomTable) {
    // OEChem's mmCIF reader leaves the atom table in the block and gives no pairs. Its PDB writer
    // makes the header from the block, and only when the two agree.
    OEChem::OEGraphMol mol;
    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(fixture_path("4INS.cif")));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    ASSERT_FALSE(OEChem::OEHasPDBData(mol));
    Structure expected = from_oemol(mol);
    structure::rename_chains(expected, {{"A", "X"}, {"D", "A"}});
    io::rename_chains(mol, {{"A", "X"}, {"D", "A"}});
    expect_equal(from_oemol(mol), expected);
    std::istringstream lines(oechem_text(mol, OEChem::OEFormat::PDB));
    std::vector<PdbRecord> records;
    for (std::string line; std::getline(lines, line);) records.push_back(split_line(line));
    const Places places = places_in_pdb(records);
    EXPECT_EQ(places.at("SEQRES"), (Chains{"X", "B", "C", "A"}));
    EXPECT_EQ(places.at("DBREF"), (Chains{"X", "B", "C", "A"}));
    EXPECT_EQ(places_with(places, {"D"}), "");

    io::remove_chains(mol, {"A"});
    structure::remove_chains(expected, {"A"});
    expect_equal(from_oemol(mol), expected);
}

TEST(RenameChains, LongNameGivesAPdbMoleculeABlock) {
    // A PDB file gives pairs only, whose column has one character for a chain.
    OEChem::OEGraphMol mol;
    load("pdb", mol);
    ASSERT_FALSE(OEChem::OEHasMMCIFData(mol));
    const std::string cif_before = cif_text(from_oemol(mol));
    // A block says some things that the pairs do not, such as its name and the entry id.
    OEChem::OEGraphMol with_block(mol);
    OEChem::OESetMMCIFData(with_block, "data_x\n_entry.id 4INS\n");
    write_header(from_oemol(mol), with_block);
    const Structure before = from_oemol(with_block);
    Structure expected = before;
    structure::rename_chains(expected, {{"A", "A-2"}});
    io::rename_chains(mol, {{"A", "A-2"}});
    EXPECT_EQ(atom_chains(mol), (Chains{"A-2", "B", "C", "D"}));
    ASSERT_TRUE(OEChem::OEHasMMCIFData(mol));
    const Structure renamed = from_oemol(mol);
    expect_equal(renamed, expected);

    const Places cif = places_in_cif(cif_text(renamed));
    EXPECT_EQ(places_with(cif, {"A"}), "");
    const Places old_cif = places_in_cif(cif_text(before));
    for (const auto& [place, chains] : old_cif) {
        if (chains.count("A") != 0) {
            EXPECT_EQ(cif.at(place).count("A-2"), 1u) << place;
        }
    }
    EXPECT_EQ(cif.at("_struct_conn.ptnr1_auth_asym_id").count("A-2"), 1u);

    // A molecule that has a block keeps it, and has every record again under a short name.
    io::rename_chains(mol, {{"A-2", "A"}});
    EXPECT_TRUE(OEChem::OEHasMMCIFData(mol));
    expect_equal(from_oemol(mol), before);
    EXPECT_EQ(cif_text(from_oemol(mol)), cif_before);
    EXPECT_EQ(to_pdb_records(from_oemol(mol)), to_pdb_records(before));
    EXPECT_EQ(logical_pdb_records(pair_records(mol)), logical_pdb_records(to_pdb_records(before)));
}

TEST(RenameChains, PdbRecordsLeaveLongNamesOut) {
    // Cut to one character, a record of chain B-2 would read as one of chain B.
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        const std::vector<PdbRecord> before = pair_records(mol);
        io::rename_chains(mol, {{"A", "B-2"}, {"C", "Y"}});
        const std::vector<PdbRecord> records = pair_records(mol);
        const Places places = places_in_pdb(records);
        for (const char* tag : {"SEQRES", "DBREF", "HELIX"})
            EXPECT_EQ(places.at(tag), (Chains{"B", "Y", "D"})) << tag;
        const auto count = [](const std::vector<PdbRecord>& all, const std::string& tag) {
            return std::count_if(all.begin(), all.end(),
                                 [&tag](const PdbRecord& r) { return trim_tag(r.first) == tag; });
        };
        // A has one bridge of its own and two to B; both strands of the sheet are of B and D.
        EXPECT_EQ(count(before, "SSBOND"), 6);
        EXPECT_EQ(count(records, "SSBOND"), 3);
        EXPECT_EQ(count(records, "SHEET"), count(before, "SHEET"));
        // These lists hold a name of any length.
        EXPECT_EQ(places.at("REMARK 350"), (Chains{"B-2", "B", "Y", "D"}));
        EXPECT_EQ(strands_of(from_oemol(mol)), (Strands{{"B-2", "Y"}, {"B", "D"}}));
    }
}

TEST(RenameChains, EveryFamilyOfPdbRecordsLeavesLongNamesOut) {
    Structure s = glycines({"A", "AB"});
    for (Chain& c : s.models[0].chains) {
        c.residues[0].het = true;
        c.residues[0].name = "LIG";
    }
    s.components.resize(1);
    s.components[0].id = "LIG";
    s.components[0].name = "LIGAND";
    const ResidueId a{"A", 5, ' ', "GLY"};
    const ResidueId ab{"AB", 5, ' ', "GLY"};
    for (const std::string& chain : {"A", "AB"}) {
        const ResidueId id{chain, 5, ' ', "GLY"};
        s.dbrefs.push_back(
            {"1ABC", chain, 5, ' ', 5, ' ', "UNP", "P1", "X", 1, ' ', 1, ' ', false});
        s.dbrefs.push_back({"1ABC", chain, 5, ' ', 5, ' ', "UNP", "P1", "X", 1, ' ', 1, ' ', true});
        s.seqadvs.push_back({"1ABC", id, "UNP", "P1", "ALA", 4, "CONFLICT"});
        s.modres.push_back({"1ABC", id, "GLY", ""});
        s.helices.push_back({1, "1", id, id, 1, "", 1});
        s.missing_residues.push_back({0, id});
        s.missing_atoms.push_back({0, id, {"CB"}});
    }
    Strand first;
    first.strand = 1;
    first.begin = first.end = a;
    Strand second = first;
    second.strand = 2;
    second.sense = 1;
    second.cur_atom = second.prev_atom = "N";
    second.cur = second.prev = a;
    s.sheets = {{"S1", 2, {first, second}}, {"S2", 2, {first, second}}, {"S3", 2, {first, second}}};
    s.sheets[1].strands[1].prev = ab;
    s.sheets[2].strands[0].end = ab;
    for (const std::string& type : {"disulf", "covale"}) {
        for (const auto& [one, other] : {std::pair(a, a), std::pair(a, ab), std::pair(ab, a)}) {
            Connection c;
            c.type = type;
            c.p1.res = one;
            c.p2.res = other;
            s.connections.push_back(c);
        }
    }
    s.cispeps = {{1, a, a, 0, 0.0}, {2, a, ab, 0, 0.0}, {3, ab, a, 0, 0.0}};
    s.sites = {{"AC1", "", "", {a}}, {"AC2", "", "", {a, ab}}};
    std::map<std::string, int> counts;
    for (const PdbRecord& r : to_pdb_records(s)) {
        const std::string tag = trim_tag(r.first);
        ++counts[tag == "REMARK" ? tag + " " + std::to_string(remark_number(r)) : tag];
    }
    for (const char* tag : {"DBREF", "DBREF1", "DBREF2", "SEQADV", "MODRES", "HELIX", "HET",
                            "HETNAM", "SSBOND", "LINK", "CISPEP", "SITE"})
        EXPECT_EQ(counts[tag], 1) << tag;
    EXPECT_EQ(counts["SHEET"], 2);
    // The remarks are there without their heading's rows of AB, or not at all.
    const int lines_465 = counts["REMARK 465"];
    const int lines_470 = counts["REMARK 470"];
    s.missing_residues.erase(s.missing_residues.begin());
    s.missing_atoms.erase(s.missing_atoms.begin());
    counts.clear();
    for (const PdbRecord& r : to_pdb_records(s)) ++counts[std::to_string(remark_number(r))];
    EXPECT_GT(lines_465, 1);
    EXPECT_GT(lines_470, 1);
    EXPECT_EQ(counts.count("465"), 0u);
    EXPECT_EQ(counts.count("470"), 0u);
}

TEST(RenameChains, BlankChainGetsAName) {
    Structure s = glycines({"", "B"});
    const ResidueId blank{"", 5, ' ', "GLY"};
    s.missing_residues = {{0, {"", 6, ' ', "ALA"}}};
    s.seqadvs = {{"", {"", 0, ' ', ""}, "UNP", "P1", "GLY", 4, "DELETION"}};
    s.het_text = {{" 5 GLY", "TEXT"}, {"B 5 GLY", "B"}};
    Strand first;
    first.strand = 1;
    first.begin = first.end = blank;
    Strand second = first;
    second.strand = 2;
    second.sense = 1;
    second.cur_atom = second.prev_atom = "N";
    second.cur = second.prev = blank;
    s.sheets = {{"S", 2, {first, second}}};
    s.extra_items["_struct_site"]["AC1"] = {
        {"pdbx_auth_asym_id", "?"}, {"pdbx_auth_comp_id", "GLY"}, {"pdbx_auth_seq_id", "5"}};
    s.extra_items["_struct_site"]["AC2"] = {{"pdbx_auth_asym_id", "?"}, {"pdbx_auth_seq_id", "?"}};
    s.extra_rows = {{"_struct_conf",
                     {"beg_auth_asym_id", "beg_auth_seq_id", "end_auth_asym_id", "end_auth_seq_id"},
                     {{".", "5", "B", "5"}, {"?", "?", "B", "5"}}}};
    structure::rename_chains(s, {{"", "X"}});
    EXPECT_EQ(s.models[0].chains[0].auth_id, "X");
    EXPECT_EQ(s.missing_residues[0].res.chain, "X");
    EXPECT_EQ(s.seqadvs[0].res.chain, "X");
    EXPECT_EQ(s.het_text,
              (std::map<std::string, std::string>{{"X 5 GLY", "TEXT"}, {"B 5 GLY", "B"}}));
    const auto& strands = s.sheets[0].strands;
    EXPECT_EQ(strands[0].begin.chain, "X");
    // The first strand has no registration, which is not a residue of the blank chain.
    EXPECT_EQ(strands[0].cur.chain, "");
    EXPECT_EQ(strands[1].cur.chain, "X");
    EXPECT_EQ(strands[1].prev.chain, "X");
    EXPECT_EQ(s.extra_items["_struct_site"]["AC1"][0].second, "X");
    EXPECT_EQ(s.extra_items["_struct_site"]["AC2"][0].second, "?");
    EXPECT_EQ(s.extra_rows[0].rows,
              (std::vector<std::vector<std::string>>{{"X", "5", "B", "5"}, {"?", "?", "B", "5"}}));
}

TEST(RenameChains, NullIsTheBlankChainInLists) {
    OEChem::OEGraphMol mol;
    read_pdb(insulin_with_a_blank_chain(), mol);
    ASSERT_EQ(atom_chains(mol).count(" "), 1u);
    const Structure s = from_oemol(mol);
    EXPECT_EQ(strands_of(s), (Strands{{"", "C"}, {"B", "D"}}));
    ASSERT_NE(assembly(s, "3"), nullptr);
    EXPECT_EQ(assembly(s, "3")->gens[0].chains, (std::vector<std::string>{"", "B", "C", "D"}));
    // Written again, the lists say NULL.
    EXPECT_EQ(logical_pdb_records(to_pdb_records(s)), logical_pdb_records(pair_records(mol)));
    try {
        io::rename_chains(mol, {{"Z", "Y"}});
        ADD_FAILURE() << "chain Z is known";
    } catch (const std::invalid_argument& e) {
        EXPECT_TRUE(contains(e.what(), "the chains are '', 'B', 'C', 'D'")) << e.what();
    }
    EXPECT_THROW(io::rename_chains(mol, {{"NULL", "Y"}}), std::invalid_argument);

    // It is 4INS but for the name.
    OEChem::OEGraphMol insulin;
    load("pdb", insulin);
    OEChem::OEGraphMol renamed(mol);
    io::rename_chains(renamed, {{"", "X"}});
    io::rename_chains(insulin, {{"A", "X"}});
    expect_equal(from_oemol(renamed), from_oemol(insulin));
    EXPECT_EQ(pair_records(renamed), pair_records(insulin));

    io::rename_chains(mol, {{"C", "Q"}});
    EXPECT_EQ(strands_of(from_oemol(mol)), (Strands{{"", "Q"}, {"B", "D"}}));
    std::string compnd;
    for (const PdbRecord& r : pair_records(mol))
        compnd += trim_tag(r.first) == "COMPND" ? r.second : "";
    EXPECT_TRUE(contains(compnd, "CHAIN: NULL, Q;")) << compnd;
}

TEST(RenameChains, NullInTheMmcifBlock) {
    OEChem::OEGraphMol pdb;
    read_pdb(insulin_with_a_blank_chain(), pdb);
    Structure s = from_oemol(pdb);
    // A blank chain without atoms stands in the same lists.
    for (const bool with_atoms : {true, false}) {
        SCOPED_TRACE(with_atoms);
        if (!with_atoms) {
            std::vector<Chain>& chains = s.models[0].chains;
            chains.erase(std::remove_if(chains.begin(), chains.end(),
                                        [](const Chain& c) { return c.auth_id.empty(); }),
                         chains.end());
            s.models[0].bonds.clear();
        }
        OEChem::OEGraphMol mol;
        to_oemol(s, 0, mol);
        const Structure from_block = from_oemol(mol);
        EXPECT_EQ(strands_of(from_block), (Strands{{"", "C"}, {"B", "D"}}));
        EXPECT_EQ(assembly(from_block, "3")->gens[0].chains,
                  (std::vector<std::string>{"", "B", "C", "D"}));
        // The pairs alone give the same.
        OEChem::OEGraphMol pairs_only(mol);
        OEChem::OEClearMMCIFData(pairs_only);
        EXPECT_EQ(strands_of(from_oemol(pairs_only)), (Strands{{"", "C"}, {"B", "D"}}));

        io::rename_chains(mol, {{"", "X-2"}});
        const Structure renamed = from_oemol(mol);
        EXPECT_EQ(strands_of(renamed), (Strands{{"X-2", "C"}, {"B", "D"}}));
        EXPECT_FALSE(contains(cif_text(renamed), "NULL,"));
    }
}

TEST(RenameChains, NullCanBeAChain) {
    // No atom and no record has a blank chain, so NULL in a list is the chain of that name.
    Structure s = glycines({"NULL", "B"});
    Entity e;
    e.id = "1";
    e.type = "polymer";
    e.strand_ids = {"NULL", "B"};
    e.compnd = {{"MOLECULE", "GLYCINE"}, {"CHAIN", "NULL, B"}};
    s.entities = {e};
    EXPECT_EQ(strands_of(read_back(s)), (Strands{{"NULL", "B"}}));
    structure::rename_chains(s, {{"NULL", "X"}});
    EXPECT_EQ(s.entities[0].compnd[1].second, "X, B");
    // Beside a blank chain, the lists could not tell the two apart.
    s = glycines({"", "B"});
    EXPECT_THROW(structure::rename_chains(s, {{"B", "NULL"}}), std::invalid_argument);
    structure::rename_chains(s, {{"", "X"}, {"B", "NULL"}});
    EXPECT_EQ(s.models[0].chains[1].auth_id, "NULL");
    OEChem::OEGraphMol mol;
    read_pdb(insulin_with_a_blank_chain(), mol);
    const std::string before = state_of(mol);
    EXPECT_THROW(io::rename_chains(mol, {{"B", "NULL"}}), std::invalid_argument);
    EXPECT_EQ(state_of(mol), before);
}

TEST(RenameChains, SubchainWithBlanksFollows) {
    OEChem::OEGraphMol mol;
    load("pdb", mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(a);
        residue.SetSubChainID((std::string(residue.GetExtChainID()) + " ").c_str());
        OEChem::OEAtomSetResidue(a, residue);
    }
    io::rename_chains(mol, {{"A", "X"}});
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        EXPECT_NE(std::string(OEChem::OEAtomGetResidue(a).GetSubChainID()), "A ");
}

TEST(RenameChains, VerbatimHetRecordOfALongName) {
    // The record has one column, so it says X for XY.
    Structure s = glycines({"A", "B", "C"});
    s.extra_pdb_records = {{"HET   ", " SO4  A   9       5"}};
    s.extra_pdb_positions = {0};
    const Structure before = s;
    structure::rename_chains(s, {{"A", "XY"}});
    EXPECT_EQ(s.extra_pdb_records[0].second, " SO4  X   9       5");
    // Chain X is not there, so B can have the name, and the record still follows XY.
    EXPECT_THROW(structure::rename_chains(s, {{"X", "Q"}}), std::invalid_argument);
    Structure other = s;
    structure::rename_chains(s, {{"XY", "A"}});
    expect_equal(s, before);
    structure::rename_chains(other, {{"B", "Z"}});
    EXPECT_EQ(other.extra_pdb_records[0].second, " SO4  X   9       5");
    // In the pairs it would read as one of chain X.
    for (const PdbRecord& r : to_pdb_records(other)) EXPECT_NE(trim_tag(r.first), "HET");
    structure::remove_chains(other, {"XY"});
    EXPECT_TRUE(other.extra_pdb_records.empty());

    // Of two chains that it can mean, it follows the one with the residue.
    s = glycines({"A", "B"});
    s.models[0].chains[1].residues[0].seq_num = 6;
    s.extra_pdb_records = {{"HET   ", " GLY  B   6       5"}};
    s.extra_pdb_positions = {0};
    structure::rename_chains(s, {{"A", "Q-1"}, {"B", "Q-2"}});
    structure::rename_chains(s, {{"Q-1", "A"}, {"Q-2", "B"}});
    EXPECT_EQ(s.extra_pdb_records[0].second, " GLY  B   6       5");
}

TEST(RenameChains, NameThatAVerbatimHetRecordCuts) {
    Structure s = glycines({"A", "B"});
    s.extra_pdb_records = {{"HET   ", " SO4  A   9       5"}};
    s.extra_pdb_positions = {0};
    structure::rename_chains(s, {{"A", "XY"}});
    structure::rename_chains(s, {{"B", "X"}});
    EXPECT_EQ(s.models[0].chains[1].auth_id, "X");
}

TEST(RenameChains, AttachedOutsideTheEnumeration) {
    OEChem::OEGraphMol mol;
    load("pdb", mol);
    const std::string before = state_of(mol);
    for (const int value : {-1, 3, 7}) {
        EXPECT_THROW(
            io::rename_chains(mol, {{"A", "X"}}, static_cast<io::AttachedAnnotations>(value)),
            std::invalid_argument);
        EXPECT_EQ(state_of(mol), before);
    }
}

TEST(RenameChains, AtomsWithoutAChain) {
    OEChem::OEGraphMol mol;
    OEChem::OEParseSmiles(mol, "CCO");
    io::rename_chains(mol, {{"", "L"}});
    EXPECT_EQ(atom_chains(mol), (Chains{"L"}));
    // A molecule without a header gets none.
    EXPECT_FALSE(OEChem::OEHasPDBData(mol));
    EXPECT_FALSE(OEChem::OEHasMMCIFData(mol));
}

TEST(RenameChains, ReferenceChainOfBothEndsMovesOnce) {
    // A row of _struct_ref_seq names one chain for two residues.
    Structure s = glycines({"A", "B"});
    s.dbrefs = {{"1ABC", "A", 5, ' ', 5, ' ', "UNP", "P1", "X", 1, ' ', 1, ' ', false}};
    s.extra_rows = {{"_struct_ref_seq",
                     {"pdbx_strand_id", "pdbx_auth_seq_align_beg", "pdbx_auth_seq_align_end"},
                     {{"A", "5", "5"}, {"B", "5", "5"}}}};
    structure::rename_chains(s, {{"A", "B"}, {"B", "A"}});
    EXPECT_EQ(s.dbrefs[0].chain, "B");
    EXPECT_EQ(s.extra_rows[0].rows,
              (std::vector<std::vector<std::string>>{{"B", "5", "5"}, {"A", "5", "5"}}));
}

TEST(RenameChains, ListsOfChainsInKeptItems) {
    Structure s = glycines({"A", "B", "AA"});
    Entity e;
    e.id = "1";
    e.type = "polymer";
    e.strand_ids = {"A", "AA", "B"};
    e.compnd = {{"MOLECULE", "CHAIN A"}, {"CHAIN", "A, AA, B"}};
    s.entities = {e};
    s.extra_items["_entity_poly"]["1"] = {{"pdbx_strand_id", "AA,A,B"}};
    s.extra_rows = {{"_entity_poly", {"entity_id", "pdbx_strand_id"}, {{"9", "B,A"}}}};
    structure::rename_chains(s, {{"A", "B"}, {"B", "A"}});
    EXPECT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"B", "AA", "A"}));
    EXPECT_EQ(s.entities[0].compnd,
              (std::vector<SpecToken>{{"MOLECULE", "CHAIN A"}, {"CHAIN", "B, AA, A"}}));
    EXPECT_EQ(s.extra_items["_entity_poly"]["1"][0].second, "AA,B,A");
    EXPECT_EQ(s.extra_rows[0].rows[0][1], "A,B");
}

TEST(RenameChains, HetDataAndFingerprintsFollow) {
    // The fingerprints say that the source had no HET and no water FORMUL record.
    OEChem::OEGraphMol mol;
    const std::string lines =
        "HETATM    1 ZN    ZN A 101      10.000  10.000  10.000  1.00 10.00          ZN\n"
        "HETATM    2  O   HOH A 201      15.000  10.000  10.000  1.00 10.00           O\n"
        "END\n";
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ASSERT_TRUE(ifs.openstring("TITLE     DOCKED\n" + lines));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    Structure s = from_oemol(mol);
    ASSERT_NE(s.meta.het_absent, "");
    ASSERT_NE(s.meta.water_formul_absent, "");
    ASSERT_NE(s.meta.labels_derived, "");
    const std::string records = [&s] {
        std::string out;
        for (const PdbRecord& r : to_pdb_records(s)) out += join_line(r) + "\n";
        return out;
    }();
    structure::rename_chains(s, {{"A", "Z"}});
    std::string renamed;
    for (const PdbRecord& r : to_pdb_records(s)) renamed += join_line(r) + "\n";
    EXPECT_EQ(renamed, records);
    io::rename_chains(mol, {{"A", "Z"}});
    expect_equal(from_oemol(mol), s);

    s = glycines({"A", "B"});
    s.het_text = {{"A 5 GLY", "OF A"}, {"B 5 GLY", "OF B"}, {"A 9 SO4", "NO ATOMS"}};
    s.het_atom_counts = {{"A 5 GLY", {2, 1}}, {"B 5 GLY", {3, 1}}};
    s.extra_pdb_records = {{"HET   ", " GLY  B   5       1"}, {"HET   ", " SO4  A   9       5"}};
    s.extra_pdb_positions = {0, 1};
    structure::rename_chains(s, {{"A", "B"}, {"B", "A"}});
    EXPECT_EQ(s.het_text, (std::map<std::string, std::string>{
                              {"B 5 GLY", "OF A"}, {"A 5 GLY", "OF B"}, {"B 9 SO4", "NO ATOMS"}}));
    EXPECT_EQ(s.het_atom_counts, (std::map<std::string, std::pair<int, int>>{{"B 5 GLY", {2, 1}},
                                                                             {"A 5 GLY", {3, 1}}}));
    EXPECT_EQ(s.extra_pdb_records, (std::vector<PdbRecord>{{"HET   ", " GLY  A   5       1"},
                                                           {"HET   ", " SO4  B   9       5"}}));
}

/// The rows of _pdbx_branch_scheme in the written block of \p s, by asym_id and num.
std::map<std::string, std::vector<std::string>> branch_rows(const Structure& s) {
    std::map<std::string, std::vector<std::string>> out;
    for (const RawCategory& raw : MmcifDocument(cif_text(s), "written").RawCategories(0)) {
        if (raw.name != "_pdbx_branch_scheme") continue;
        const auto value = [&raw](const std::vector<std::string>& row, const std::string& item) {
            const auto at = std::find(raw.items.begin(), raw.items.end(), item);
            return row.at(static_cast<std::size_t>(at - raw.items.begin()));
        };
        for (const auto& row : raw.rows) {
            out[value(row, "asym_id") + " " + value(row, "num")] = {
                value(row, "pdb_asym_id"), value(row, "pdb_seq_num"), value(row, "auth_asym_id"),
                value(row, "auth_seq_num")};
        }
    }
    return out;
}

TEST(RenameChains, SugarsKeepTheDepositorsIds) {
    // 1A14 has its glycan in chain A, and the depositor had it in chain N, that of the protein.
    const Structure before = read_cif("1a14.cif.gz");
    const auto old_rows = branch_rows(before);
    ASSERT_GE(old_rows.size(), 2u);
    for (const auto& [key, row] : old_rows) {
        ASSERT_EQ(row[0], "A");
        ASSERT_EQ(row[2], "N");
    }
    ASSERT_NE(entity_with(before, "N"), nullptr);
    Structure s = before;
    structure::rename_chains(s, {{"A", "N"}, {"N", "A"}});
    auto expected = old_rows;
    for (auto& [key, row] : expected) row[0] = "N";
    EXPECT_EQ(branch_rows(s), expected);
    EXPECT_EQ(branch_rows(read_back(s)), expected);
    structure::rename_chains(s, {{"A", "N"}, {"N", "A"}});
    expect_equal(s, before);
}

/// Structures of the test data with several entities, sugars or assemblies.
constexpr std::array<const char*, 9> FIXTURES = {
    "1a14", "2rh1", "1l63", "3htb", "2buk", "1bna", "1l2y", "1crn_multichain", "1IGT"};

Structure fixture(const std::string& id) {
    if (id == "1crn_multichain") return read_cif(id + ".cif");
    if (id != "1IGT") return read_cif(id + ".cif.gz");
    OEChem::OEGraphMol mol;
    load_molecule(id, mol);
    return from_oemol(mol);
}

std::vector<std::pair<std::string, Structure>> fixtures() {
    std::vector<std::pair<std::string, Structure>> out;
    out.reserve(FIXTURES.size());
    for (const std::string id : FIXTURES) out.emplace_back(id, fixture(id));
    return out;
}

/// A new name of one character for every chain of \p s.
Names all_renamed(const Structure& s) {
    Chains used;
    for (const auto& [place, chains] : places_of(s)) used.insert(chains.begin(), chains.end());
    Names out;
    char next = '0';
    for (const Chain& c : s.models[0].chains) {
        if (out.count(c.auth_id) != 0) continue;
        while (used.count(std::string(1, next)) != 0) ++next;
        out[c.auth_id] = std::string(1, next++);
    }
    return out;
}

TEST(RenameChains, RoundTripsOfTheTestData) {
    for (const auto& [id, before] : fixtures()) {
        SCOPED_TRACE(id);
        const Names names = all_renamed(before);
        Chains old_names;
        Names back;
        for (const auto& [from, to] : names) {
            old_names.insert(from);
            back[to] = from;
        }
        Structure s = before;
        structure::rename_chains(s, names);
        EXPECT_EQ(places_with(places_of(s), old_names), "");
        EXPECT_EQ(places_with(places_in_cif(cif_text(s)), old_names), "");
        EXPECT_EQ(places_with(places_in_pdb(to_pdb_records(s)), old_names), "");
        // A reader of the file gets what a rename of the file as read gives.
        Structure reread = read_back(before);
        structure::rename_chains(reread, names);
        expect_equal(read_back(s), reread);
        structure::rename_chains(s, back);
        expect_equal(s, before);
        EXPECT_EQ(cif_text(s), cif_text(before));
    }
}

// --- remove_chains
// ------------------------------------------------------------------------------

TEST(RemoveChains, RecordsGo) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        Structure s = from_oemol(mol);
        ASSERT_NE(assembly(s, "2"), nullptr);
        ASSERT_EQ(assembly(s, "6")->gens.size(), 2u);
        structure::remove_chains(s, {"C", "D"});
        EXPECT_EQ(places_with(places_of(s), {"C", "D"}), "");
        EXPECT_EQ(places_with(places_in_cif(cif_text(s)), {"C", "D"}), "");
        EXPECT_EQ(places_with(places_in_pdb(to_pdb_records(s)), {"C", "D"}), "");
        EXPECT_EQ(strands_of(s), (Strands{{"A"}, {"B"}}));
        EXPECT_EQ(assembly(s, "2"), nullptr);
        EXPECT_EQ(assembly(s, "4"), nullptr);
        for (const char* id : {"1", "3", "5", "6", "7"}) {
            ASSERT_NE(assembly(s, id), nullptr) << id;
            ASSERT_EQ(assembly(s, id)->gens.size(), 1u) << id;
            EXPECT_EQ(assembly(s, id)->gens[0].chains, (std::vector<std::string>{"A", "B"})) << id;
        }
        EXPECT_EQ(assembly(s, "3")->gens[0].oper_ids.size(), 3u);
        ASSERT_EQ(s.helices.size(), 3u);
        EXPECT_EQ(s.helices[2].serial, 3);
        EXPECT_EQ(std::count_if(s.connections.begin(), s.connections.end(),
                                [](const Connection& c) { return c.type == "disulf"; }),
                  3);

        io::remove_chains(mol, {"C", "D"});
        EXPECT_EQ(atom_chains(mol), (Chains{"A", "B"}));
        const Structure again = from_oemol(mol);
        if (source == "cif") {
            expect_equal(again, s);
            expect_equal(read_back(again), read_back(s));
        } else {
            expect_equal(without_label_ids(again), without_label_ids(s));
        }
    }
}

TEST(RemoveChains, RecordsBetweenChains) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        const Structure before = insulin(source);
        ASSERT_EQ(before.sheets.size(), 1u);
        ASSERT_EQ(before.sheets[0].strands.size(), 2u);
        const bool b_first = before.sheets[0].strands[0].begin.chain == "B";
        // Without D, the strand of B is left, and without B, that of D, which was paired with it.
        for (const std::string gone : {"D", "B"}) {
            SCOPED_TRACE(gone);
            Structure s = before;
            structure::remove_chains(s, {gone});
            ASSERT_EQ(s.sheets.size(), 1u);
            ASSERT_EQ(s.sheets[0].strands.size(), 1u);
            const Strand& left = s.sheets[0].strands[0];
            EXPECT_EQ(left.begin.chain, gone == "D" ? "B" : "D");
            EXPECT_EQ(left.strand, 1);
            EXPECT_EQ(left.sense, 0);
            EXPECT_EQ(left.cur_atom, "");
            EXPECT_EQ(left.cur.chain, "");
            EXPECT_EQ(left.prev.chain, "");
            EXPECT_EQ(places_with(places_of(s), {gone}), "");
        }
        EXPECT_TRUE(b_first);

        Structure s = before;
        structure::remove_chains(s, {"A"});
        for (const Connection& c : s.connections) {
            EXPECT_NE(c.p1.res.chain, "A");
            EXPECT_NE(c.p2.res.chain, "A");
        }
        std::vector<int> serials;
        for (const Connection& c : s.connections) {
            if (c.type == "disulf") serials.push_back(c.serial);
        }
        EXPECT_EQ(serials, (std::vector<int>{1, 2, 3}));
        // SITE H1 has residues of A and B.
        const auto site = std::find_if(s.sites.begin(), s.sites.end(),
                                       [](const Site& x) { return x.id == "H1"; });
        ASSERT_NE(site, s.sites.end());
        EXPECT_EQ(site->residues.size(), 5u);
        for (const ResidueId& residue : site->residues) EXPECT_EQ(residue.chain, "B");
    }
}

TEST(RemoveChains, UnknownChain) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        const std::string before = state_of(mol);
        Structure s = from_oemol(mol);
        for (const Chains& chains : {Chains{"Z"}, Chains{"A", "Z"}, Chains{""}, Chains{"a"}}) {
            EXPECT_THROW(io::remove_chains(mol, chains), std::invalid_argument);
            EXPECT_EQ(state_of(mol), before);
            EXPECT_THROW(structure::remove_chains(s, chains), std::invalid_argument);
        }
        io::remove_chains(mol, {});
        EXPECT_EQ(state_of(mol), before);
        expect_equal(from_oemol(mol), s);
    }
}

TEST(RemoveChains, TheRestOfTheMoleculeStays) {
    OEChem::OEGraphMol mol;
    load("pdb", mol);
    OEChem::OEGraphMol whole(mol);
    std::map<unsigned int, unsigned int> degree;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = whole.GetAtoms(); a; ++a) {
        unsigned int kept = 0;
        for (OESystem::OEIter<const OEChem::OEAtomBase> n = a->GetAtoms(); n; ++n)
            kept += OEChem::OEAtomGetResidue(n).GetExtChainID() != std::string("A") ? 1 : 0;
        degree[a->GetIdx()] = kept;
    }
    io::remove_chains(mol, {"A"});
    std::size_t atoms = 0;
    std::size_t cut = 0;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a, ++atoms) {
        const OEChem::OEAtomBase* old = whole.GetAtom(OEChem::OEHasAtomIdx(a->GetIdx()));
        ASSERT_NE(old, nullptr);
        EXPECT_EQ(std::string(a->GetName()), old->GetName());
        EXPECT_EQ(a->GetExplicitDegree(), degree[a->GetIdx()]);
        // The sulfur that lost its bridge to chain A does not get a hydrogen.
        EXPECT_EQ(a->GetImplicitHCount(), old->GetImplicitHCount());
        if (a->GetExplicitDegree() != old->GetExplicitDegree()) ++cut;
    }
    EXPECT_EQ(cut, 2u);
    std::size_t of_a = 0;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = whole.GetAtoms(); a; ++a)
        of_a += OEChem::OEAtomGetResidue(a).GetExtChainID() == std::string("A") ? 1 : 0;
    EXPECT_EQ(atoms + of_a, whole.NumAtoms());
}

TEST(RemoveChains, AnnotationSetStays) {
    OEChem::OEGraphMol mol;
    load("pdb", mol);
    annotation::AnnotationSet set;
    annotation::Annotation note("note");
    note.AddTarget(annotation::Target::Residue({"A", 1, ' ', "GLY", ""}));
    set.Add(note);
    annotation::set_annotations(mol, set);
    io::remove_chains(mol, {"A"});
    EXPECT_EQ(annotation::to_json(annotation::get_annotations(mol)), annotation::to_json(set));
}

TEST(RemoveChains, HeaderOnlyChain) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        const Structure before = from_oemol(mol);
        Structure s = before;
        add_unobserved_chain(s, "E");
        write_header(s, mol);
        const unsigned int atoms = mol.NumAtoms();
        io::remove_chains(mol, {"E"});
        EXPECT_EQ(mol.NumAtoms(), atoms);
        expect_equal(from_oemol(mol), before);
    }
}

TEST(RemoveChains, EntityWithoutAChainGoes) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        Structure s = from_oemol(mol);
        ASSERT_NE(entity_with(s, "B"), nullptr);
        const std::string gone = entity_with(s, "B")->id;
        structure::remove_chains(s, {"B", "D"});
        EXPECT_EQ(strands_of(s), (Strands{{"A", "C"}}));
        for (const Entity& e : s.entities) EXPECT_NE(e.id, gone);
        const auto uses = [&s](const std::string& id) {
            return std::any_of(s.components.begin(), s.components.end(),
                               [&id](const Component& c) { return c.id == id; });
        };
        // The zinc ions were in B and D; phenylalanine is only in the B chain of insulin.
        EXPECT_FALSE(uses("ZN"));
        EXPECT_FALSE(uses("PHE"));
        if (source == "cif") {
            EXPECT_TRUE(uses("GLY"));
        }
        EXPECT_TRUE(s.sheets.empty());
        // Entity ids stay, so entity 1 keeps its data.
        EXPECT_EQ(s.entities.front().id, "1");
        const std::string text = cif_text(s);
        for (const RawCategory& raw : MmcifDocument(text, "written").RawCategories(0)) {
            if (!is_owned_category(raw.name)) continue;
            for (std::size_t i = 0; i < raw.items.size(); ++i) {
                if (raw.items[i] != "entity_id") continue;
                for (const auto& row : raw.rows) EXPECT_NE(row[i], gone) << raw.name;
            }
        }
        io::remove_chains(mol, {"B", "D"});
        const Structure again = from_oemol(mol);
        if (source == "cif") {
            expect_equal(again, s);
        } else {
            expect_equal(without_label_ids(again), without_label_ids(s));
        }
    }
}

TEST(RemoveChains, BlankChain) {
    OEChem::OEGraphMol mol;
    read_pdb(insulin_with_a_blank_chain(), mol);
    OEChem::OEGraphMol insulin;
    load("pdb", insulin);
    // Both chains of the entity, so that it goes with its data.
    for (const std::string also : {"C", "D"}) {
        SCOPED_TRACE(also);
        OEChem::OEGraphMol left(mol);
        OEChem::OEGraphMol expected(insulin);
        io::remove_chains(left, {"", also});
        io::remove_chains(expected, {"A", also});
        expect_equal(from_oemol(left), from_oemol(expected));
        EXPECT_EQ(pair_records(left), pair_records(expected));
    }
}

TEST(RemoveChains, PassedThroughRowsOfARemovedEntityGo) {
    for (const auto& [id, before] : fixtures()) {
        const Chains all = places_of(before).at("atoms");
        // A file without atoms has no block to read.
        if (all.size() < 2) continue;
        for (const std::string& chain : all) {
            SCOPED_TRACE(id);
            SCOPED_TRACE(chain);
            Structure s = before;
            structure::remove_chains(s, {chain});
            Chains entities;
            for (const Entity& e : s.entities) entities.insert(e.id);
            for (const RawCategory& raw : MmcifDocument(cif_text(s), "written").RawCategories(0)) {
                for (std::size_t i = 0; i < raw.items.size(); ++i) {
                    if (raw.items[i] != "entity_id") continue;
                    for (const auto& row : raw.rows)
                        EXPECT_EQ(entities.count(text_from_raw(row[i])), 1u) << raw.name;
                }
            }
        }
    }
    // Rows without the item, and of entities that stay, are kept.
    Structure s = glycines({"A", "B"});
    s.models[0].chains[0].residues[0].entity_id = "1";
    s.models[0].chains[1].residues[0].entity_id = "2";
    s.entities.resize(2);
    s.entities[0].id = "1";
    s.entities[1].id = "2";
    using Row = std::vector<std::string>;
    s.extra_categories = {
        {"_pdbx_entity_nonpoly", {"entity_id", "name"}, {Row{"1", "x"}, Row{"2", "y"}}},
        {"_pdbx_entity_branch", {"Entity_ID", "type"}, {Row{"1", "x"}}},
        {"_software", {"name"}, {Row{"1"}}}};
    structure::remove_chains(s, {"A"});
    ASSERT_EQ(s.extra_categories.size(), 2u);
    EXPECT_EQ(s.extra_categories[0].rows, (std::vector<Row>{Row{"2", "y"}}));
    EXPECT_EQ(s.extra_categories[1].name, "_software");
}

TEST(RemoveChains, EveryChain) {
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        const std::string title = from_oemol(mol).meta.title;
        io::remove_chains(mol, {"A", "B", "C", "D"});
        EXPECT_EQ(mol.NumAtoms(), 0u);
        const Structure s = from_oemol(mol);
        EXPECT_TRUE(places_of(s).empty());
        EXPECT_TRUE(s.entities.empty());
        EXPECT_TRUE(s.assemblies.empty());
        EXPECT_TRUE(s.components.empty());
        EXPECT_EQ(s.meta.title, title);
    }
}

TEST(RemoveChains, RoundTripsOfTheTestData) {
    for (const auto& [id, before] : fixtures()) {
        const Chains all = places_of(before).at("atoms");
        if (all.size() < 2) continue;
        for (const std::string& chain : all) {
            SCOPED_TRACE(id);
            SCOPED_TRACE(chain);
            Structure s = before;
            structure::remove_chains(s, {chain});
            EXPECT_EQ(places_with(places_of(s), {chain}), "");
            EXPECT_EQ(places_with(places_in_cif(cif_text(s)), {chain}), "");
            EXPECT_EQ(places_with(places_in_pdb(to_pdb_records(s)), {chain}), "");
            // Neither the file nor the molecule brings anything back.
            const Structure again = read_back(s);
            expect_equal(read_back(again), again);
            EXPECT_EQ(cif_text(again), cif_text(s));
            for (const Model& m : s.models) {
                for (const Bond& b : m.bonds) {
                    for (const AtomRef& ref : {b.a, b.b}) {
                        ASSERT_LT(ref.chain, m.chains.size());
                        ASSERT_LT(ref.residue, m.chains[ref.chain].residues.size());
                        ASSERT_LT(ref.atom, m.chains[ref.chain].residues[ref.residue].atoms.size());
                    }
                }
            }
        }
    }
}

TEST(RemoveChains, HeaderOfTheMoleculeIsThatOfTheStructure) {
    for (const std::string id : {"1a14", "2buk", "1bna", "1IGT"}) {
        OEChem::OEGraphMol mol;
        if (id == "1IGT") {
            load_molecule(id, mol);
        } else {
            to_oemol(read_cif(id + ".cif.gz"), 0, mol);
        }
        const Structure before = from_oemol(mol);
        for (const std::string& chain : atom_chains(mol)) {
            SCOPED_TRACE(id);
            SCOPED_TRACE(chain);
            Structure s = before;
            structure::remove_chains(s, {chain});
            s = without_templates(s);
            OEChem::OEGraphMol copy(mol);
            io::remove_chains(copy, {chain});
            const Structure again = without_templates(from_oemol(copy));
            if (id == "1IGT") {
                expect_equal(without_label_ids(again), without_label_ids(s));
            } else {
                expect_equal(again, s);
            }
        }
    }
}

TEST(RemoveChains, FiledItemsOfARemovedResidueAreNull) {
    Structure s = glycines({"A", "B"});
    const ResidueId b{"B", 5, ' ', "GLY"};
    s.sites = {{"AC1", "", "", {b}}, {"AC2", "", "", {}}};
    s.extra_items["_struct_site"] = {
        {"AC1",
         {{"pdbx_auth_asym_id", "A"},
          {"pdbx_auth_comp_id", "GLY"},
          {"pdbx_auth_seq_id", "5"},
          {"pdbx_num_residues", "1"}}},
        {"AC2", {{"pdbx_auth_asym_id", "B"}, {"pdbx_auth_seq_id", "5"}}}};
    Connection c;
    c.type = "metalc";
    c.p1.res = c.p2.res = b;
    s.connections = {c};
    const std::string key = identity_keys(s, "_struct_conn")[0];
    s.extra_items["_struct_conn"][key] = {{"pdbx_ptnr3_label_asym_id", "Q"},
                                          {"pdbx_ptnr3_auth_asym_id", "A"},
                                          {"pdbx_ptnr3_auth_seq_id", "5"},
                                          {"details", "text"}};
    structure::remove_chains(s, {"A"});
    using Items = std::vector<std::pair<std::string, std::string>>;
    EXPECT_EQ(s.extra_items["_struct_site"]["AC1"], (Items{{"pdbx_auth_asym_id", "?"},
                                                           {"pdbx_auth_comp_id", "?"},
                                                           {"pdbx_auth_seq_id", "?"},
                                                           {"pdbx_num_residues", "1"}}));
    EXPECT_EQ(s.extra_items["_struct_site"]["AC2"][0].second, "B");
    EXPECT_EQ(s.extra_items["_struct_conn"][key], (Items{{"pdbx_ptnr3_label_asym_id", "?"},
                                                         {"pdbx_ptnr3_auth_asym_id", "?"},
                                                         {"pdbx_ptnr3_auth_seq_id", "?"},
                                                         {"details", "text"}}));
}

TEST(RemoveChains, CountsOfMoleculesFollow) {
    Structure s = insulin("cif");
    const auto count = [&s](const std::string& entity) {
        for (const auto& [item, raw] : s.extra_items["_entity"][entity]) {
            if (item == "pdbx_number_of_molecules") return raw;
        }
        return std::string("none");
    };
    std::size_t waters = 0;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues)
            waters += r.name == "HOH" && (c.auth_id == "A" || c.auth_id == "B") ? 1 : 0;
    }
    ASSERT_EQ(s.entities.size(), 4u);
    ASSERT_EQ(count("1"), "2");
    structure::remove_chains(s, {"C", "D"});
    EXPECT_EQ(count("1"), "1");
    EXPECT_EQ(count("2"), "1");
    EXPECT_EQ(count("3"), "1");
    EXPECT_EQ(count("4"), std::to_string(waters));
}

TEST(RemoveChains, PartsOfAChainAroundARemovedOneJoin) {
    Structure s = glycines({"A", "B", "A", "C"});
    s.models[0].bonds = {{{0, 0, 0}, {1, 0, 0}}, {{0, 0, 0}, {2, 0, 0}}, {{2, 0, 0}, {3, 0, 0}}};
    structure::remove_chains(s, {"B"});
    ASSERT_EQ(s.models[0].chains.size(), 2u);
    EXPECT_EQ(s.models[0].chains[0].residues.size(), 2u);
    const std::vector<Bond>& bonds = s.models[0].bonds;
    ASSERT_EQ(bonds.size(), 2u);
    EXPECT_EQ(bonds[0].b.chain, 0u);
    EXPECT_EQ(bonds[0].b.residue, 1u);
    EXPECT_EQ(bonds[1].a.residue, 1u);
    EXPECT_EQ(bonds[1].b.chain, 1u);
}

TEST(RemoveChains, LabelSubchainsLeaveTheAssemblyLists) {
    Structure s = glycines({"A", "B"});
    s.models[0].chains[0].residues[0].label_asym_id = "C";
    s.models[0].chains[1].residues[0].label_asym_id = "D";
    s.operators = {{1, {}, "identity", 0}};
    s.assemblies = {{"1", "", "", "", {}, {{{"A", "B"}, {1}}}}};
    // The order of the file is not that of the atoms, so the list is filed.
    s.extra_items["_pdbx_struct_assembly_gen"]["1|1|C,D"] = {{"asym_id_list", "D,C"}};
    s.extra_items["_pdbx_struct_assembly"]["1"] = {{"oligomeric_count", "2"}};
    s.extra_rows = {{"_pdbx_struct_assembly", {"id", "details"}, {{"X", "point"}, {"Y", "point"}}},
                    {"_pdbx_struct_assembly_gen",
                     {"assembly_id", "oper_expression", "asym_id_list"},
                     {{"X", "(1-60)", "C, D"}, {"Y", "(1-60)", "C"}}},
                    {"_pdbx_struct_assembly_prop",
                     {"biol_id", "type", "value"},
                     {{"X", "MORE", "?"}, {"Y", "MORE", "?"}}}};
    structure::remove_chains(s, {"A"});
    ASSERT_EQ(s.assemblies.size(), 1u);
    EXPECT_EQ(s.assemblies[0].gens[0].chains, (std::vector<std::string>{"B"}));
    // The list the writer makes is the one of the file now, so none is filed.
    EXPECT_EQ(s.extra_items.count("_pdbx_struct_assembly_gen"), 0u);
    std::map<std::string, std::vector<std::vector<std::string>>> rows;
    for (const RawCategory& raw : s.extra_rows) rows[raw.name] = raw.rows;
    EXPECT_EQ(rows, (std::map<std::string, std::vector<std::vector<std::string>>>{
                        {"_pdbx_struct_assembly", {{"X", "point"}}},
                        {"_pdbx_struct_assembly_gen", {{"X", "(1-60)", "D"}}},
                        {"_pdbx_struct_assembly_prop", {{"X", "MORE", "?"}}}}));
}

// --- conformers
// ---------------------------------------------------------------------------------

/// Two conformers of 4INS from its mmCIF file; each has header data of its own.
void two_conformers(OEChem::OEMol& mol) {
    to_oemol(read_cif("4INS.cif"), 0, mol);
    std::vector<float> coords(3 * static_cast<std::size_t>(mol.GetMaxAtomIdx()));
    mol.GetCoords(coords.data());
    for (float& x : coords) x += 1.0F;
    mol.NewConf(coords.data());
    ASSERT_EQ(mol.NumConfs(), 2u);
}

OEChem::OEConfBase& conformer_at(OEChem::OEMol& mol, int index) {
    OESystem::OEIter<OEChem::OEConfBase> c = mol.GetConfs();
    for (int i = 0; i < index; ++i) ++c;
    return *static_cast<OEChem::OEConfBase*>(c);
}

TEST(ChainsOfConformers, EveryConformerChanges) {
    for (const bool by_conformer : {false, true}) {
        SCOPED_TRACE(by_conformer);
        OEChem::OEMol mol;
        two_conformers(mol);
        annotation::AnnotationSet set;
        annotation::Annotation note("note");
        note.AddTarget(annotation::Target::Residue({"A", 1, ' ', "GLY", ""}));
        set.Add(note);
        OEChem::OEConfBase& second = conformer_at(mol, 1);
        annotation::set_annotations(second, set);
        OEChem::OEMolBase& given = by_conformer
                                       ? static_cast<OEChem::OEMolBase&>(conformer_at(mol, 0))
                                       : static_cast<OEChem::OEMolBase&>(mol);
        const std::string before = state_of(mol);
        // A set on any of the conformers counts.
        EXPECT_THROW(io::rename_chains(given, {{"A", "X"}}), std::invalid_argument);
        EXPECT_EQ(state_of(mol), before);
        io::rename_chains(given, {{"A", "X"}}, io::AttachedAnnotations::REWRITE);
        EXPECT_EQ(atom_chains(mol), (Chains{"B", "C", "D", "X"}));
        for (OESystem::OEIter<OEChem::OEConfBase> c = mol.GetConfs(); c; ++c) {
            EXPECT_EQ(atom_chains(*c), (Chains{"B", "C", "D", "X"}));
            if (OEChem::OEHasMMCIFData(*c) || OEChem::OEHasPDBData(*c)) {
                EXPECT_EQ(places_with(places_of(from_oemol(*c)), {"A"}), "");
            }
        }
        EXPECT_EQ(annotation::get_annotations(second).Get("a1").GetTargets()[0].residue.chain, "X");

        const unsigned int atoms = mol.NumAtoms();
        OEChem::OEGraphMol whole(second);
        io::remove_chains(given, {"X"});
        EXPECT_EQ(mol.NumConfs(), 2u);
        EXPECT_LT(mol.NumAtoms(), atoms);
        for (OESystem::OEIter<OEChem::OEConfBase> c = mol.GetConfs(); c; ++c)
            EXPECT_EQ(atom_chains(*c), (Chains{"B", "C", "D"}));
        for (OESystem::OEIter<const OEChem::OEAtomBase> a = second.GetAtoms(); a; ++a) {
            std::array<float, 3> now{};
            std::array<float, 3> then{};
            second.GetCoords(a, now.data());
            whole.GetCoords(whole.GetAtom(OEChem::OEHasAtomIdx(a->GetIdx())), then.data());
            ASSERT_EQ(now[0], then[0]);
        }
    }
}

TEST(ChainsOfConformers, LongNameGivesABlockWhereThereAreRecords) {
    // OEChem's PDB reader leaves the pairs to the molecule; a copy gives its conformers some too.
    for (const bool of_conformers : {false, true}) {
        SCOPED_TRACE(of_conformers);
        OEChem::OEGraphMol single;
        load("pdb", single);
        OEChem::OEMol mol(single);
        std::vector<float> coords(3 * static_cast<std::size_t>(mol.GetMaxAtomIdx()));
        mol.GetCoords(coords.data());
        mol.NewConf(coords.data());
        for (OESystem::OEIter<OEChem::OEConfBase> c = mol.GetConfs(); c; ++c)
            OEChem::OEClearPDBData(*c);
        OEChem::OEConfBase& second = conformer_at(mol, 1);
        if (of_conformers) {
            OEChem::OECopyPDBData(second, single);
            OEChem::OEClearPDBData(mol);
        }
        io::rename_chains(mol, {{"A", "A-2"}});
        EXPECT_EQ(OEChem::OEHasMMCIFData(mol), !of_conformers);
        EXPECT_FALSE(OEChem::OEHasMMCIFData(conformer_at(mol, 0)));
        EXPECT_EQ(OEChem::OEHasMMCIFData(second), of_conformers);
        const OEChem::OEMolBase& named = of_conformers ? static_cast<OEChem::OEMolBase&>(second)
                                                       : static_cast<OEChem::OEMolBase&>(mol);
        EXPECT_EQ(strands_of(from_oemol(named)), (Strands{{"A-2", "C"}, {"B", "D"}}));
    }
}

TEST(ChainsOfConformers, HeadersOfConformersOnly) {
    OEChem::OEMol mol;
    two_conformers(mol);
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    // Only the second conformer names a chain E.
    Structure s = read_cif("4INS.cif");
    OEChem::OEGraphMol single;
    to_oemol(s, 0, single);
    OEChem::OEConfBase& first = conformer_at(mol, 0);
    OEChem::OECopyPDBData(first, single);
    OEChem::OECopyMMCIFData(first, single);
    OEChem::OEConfBase& second = conformer_at(mol, 1);
    OEChem::OECopyPDBData(second, single);
    OEChem::OECopyMMCIFData(second, single);
    s = from_oemol(second);
    add_unobserved_chain(s, "E");
    write_header(s, second);

    EXPECT_THROW(io::rename_chains(mol, {{"A", "E"}}), std::invalid_argument);
    io::rename_chains(mol, {{"A", "E"}, {"E", "A"}});
    EXPECT_FALSE(OEChem::OEHasMMCIFData(mol));
    EXPECT_EQ(strands_of(from_oemol(conformer_at(mol, 0))), (Strands{{"E", "C"}, {"B", "D"}}));
    EXPECT_EQ(strands_of(from_oemol(second)), (Strands{{"E", "C", "A"}, {"B", "D"}}));
    // The first conformer has no chain A any more.
    io::remove_chains(mol, {"A"});
    EXPECT_EQ(strands_of(from_oemol(second)), (Strands{{"E", "C"}, {"B", "D"}}));
}

TEST(RenameChains, VerbatimHetRecordOfAnotherChainsNameGoes) {
    // The one column would name chain B, which is there, for B-2.
    const auto het = [](const Structure& s) {
        std::vector<std::string> out;
        out.reserve(s.extra_pdb_records.size());
        for (const PdbRecord& r : s.extra_pdb_records) out.push_back(r.second);
        return out;
    };
    using Values = std::vector<std::string>;
    Structure s = glycines({"A", "B"});
    s.extra_pdb_records = {{"HET   ", " SO4  A   9       5"}, {"HET   ", " SO4  B   9       5"}};
    s.extra_pdb_positions = {0, 1};
    Structure before = s;
    structure::rename_chains(s, {{"A", "B-2"}});
    EXPECT_EQ(het(s), Values{" SO4  B   9       5"});
    EXPECT_EQ(s.extra_pdb_positions, std::vector<int>{0});
    // The other chain can get the name in the same call,
    s = before;
    structure::rename_chains(s, {{"A", "A-2"}, {"B", "A"}});
    EXPECT_EQ(het(s), Values{" SO4  A   9       5"});
    // or in a later one,
    s = before;
    structure::rename_chains(s, {{"A", "A-2"}});
    EXPECT_EQ(het(s), (Values{" SO4  A   9       5", " SO4  B   9       5"}));
    structure::rename_chains(s, {{"B", "A"}});
    EXPECT_EQ(het(s), Values{" SO4  A   9       5"});
    // or give it up.
    s = before;
    structure::rename_chains(s, {{"A", "B-2"}, {"B", "C"}});
    EXPECT_EQ(het(s), (Values{" SO4  B   9       5", " SO4  C   9       5"}));
    structure::rename_chains(s, {{"B-2", "A"}, {"C", "B"}});
    expect_equal(s, before);
}

// --- header data with long chain ids in from_oemol
// ------------------------------------------------------------------------------

/// Gives \p mol the PDB pairs that vallis-chem 0.7.0 to 0.9.0 stored with its MMCIF block, with
/// long chain ids cut to one character. \p s is the Structure of \p mol.
void use_pairs_of_earlier_versions(OEChem::OEMolBase& mol, const Structure& s) {
    const std::vector<PdbRecord> records = to_pdb_records(s, LongChainIds::CUT);
    OEChem::OEClearPDBData(mol);
    for (const PdbRecord& r : records) OEChem::OEAddPDBData(mol, r.first, r.second);
}

/// The first pair of lines that differ, without regard to case: the pairs have free text of an
/// mmCIF file in upper case, and pass 2 can give back that of the block.
std::string first_difference(const std::vector<std::string>& a, const std::vector<std::string>& b) {
    const auto same = [](char x, char y) {
        return std::toupper(static_cast<unsigned char>(x)) ==
               std::toupper(static_cast<unsigned char>(y));
    };
    for (std::size_t i = 0; i < std::max(a.size(), b.size()); ++i) {
        const std::string x = i < a.size() ? a[i] : "(none)";
        const std::string y = i < b.size() ? b[i] : "(none)";
        if (!std::equal(x.begin(), x.end(), y.begin(), y.end(), same)) {
            std::string out = x;
            return out.append("\n").append(y);
        }
    }
    return {};
}

/// Every record of \p s, also those that to_pdb_records leaves out.
std::vector<std::string> all_records(const Structure& s) {
    return logical_pdb_records(to_pdb_records(s, LongChainIds::CUT));
}

/// What SEQRES would say: the chains and the sequence of each entity that has any.
std::vector<std::pair<std::vector<std::string>, std::vector<std::string>>> sequences_of(
    const Structure& s) {
    std::vector<std::pair<std::vector<std::string>, std::vector<std::string>>> out;
    for (const Entity& e : s.entities) {
        if (!e.sequence.empty()) out.emplace_back(e.strand_ids, e.sequence);
    }
    return out;
}

/// Expects of \p edited, which got a REMARK 999 in its pairs, every record of \p before.
void expect_records_and_remark(const Structure& edited, const Structure& before) {
    std::vector<std::string> records = all_records(edited);
    const auto remark = std::find(records.begin(), records.end(), "REMARK 999 EDITED");
    ASSERT_NE(remark, records.end());
    records.erase(remark);
    EXPECT_EQ(first_difference(records, all_records(before)), "");
    EXPECT_TRUE(sequences_of(edited) == sequences_of(before));
    EXPECT_EQ(strands_of(edited), strands_of(before));
}

/// Removes the pairs of \p mol for which \p gone is true.
void remove_pairs(OEChem::OEMolBase& mol, const std::function<bool(const std::string&)>& gone) {
    const std::vector<PdbRecord> records = pair_records(mol);
    OEChem::OEClearPDBData(mol);
    for (const PdbRecord& r : records) {
        if (!gone(join_line(r))) OEChem::OEAddPDBData(mol, r.first, r.second);
    }
}

/// Deletes the atoms of \p mol whose residue \p gone picks.
void delete_atoms(OEChem::OEMolBase& mol,
                  const std::function<bool(const OEChem::OEResidue&)>& gone) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (gone(OEChem::OEAtomGetResidue(a))) mol.DeleteAtom(a);
    }
}

/// 4INS.pdb where only SEQRES and the atoms say which chains are alike.
Structure insulin_without_compnd() {
    OEChem::OEGraphMol mol;
    load("pdb", mol);
    remove_pairs(mol, [](const std::string& line) { return line.starts_with("COMPND"); });
    return from_oemol(mol);
}

TEST(LongChainIds, PairsOfEarlierVersionsAreNoEdit) {
    // They say B for chain B-2, beside the records of B itself.
    for (const std::string source : SOURCES) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load(source, mol);
        io::rename_chains(mol, {{"A", "B-2"}});
        const Structure expected = from_oemol(mol);
        const auto helices_of_b = [&mol] {
            const std::vector<PdbRecord> records = pair_records(mol);
            return std::count_if(records.begin(), records.end(), [](const PdbRecord& r) {
                return trim_tag(r.first) == "HELIX" && col(join_line(r), 20, 20) == "B";
            });
        };
        EXPECT_EQ(helices_of_b(), 1);
        use_pairs_of_earlier_versions(mol, expected);
        EXPECT_EQ(helices_of_b(), 3);
        const Structure s = from_oemol(mol);
        expect_equal(s, expected);
        EXPECT_EQ(cif_text(s), cif_text(expected));
        EXPECT_EQ(places_of(s).at("HELIX"), (Chains{"B-2", "B", "C", "D"}));
    }
}

/// The fixtures and the forms of 4INS. The tests are apart, so that they can run at the same time.
class LongChainIdsOf : public ::testing::TestWithParam<const char*> {
protected:
    static Structure Read() {
        const std::string id = GetParam();
        if (id == "4INS_without_COMPND") return insulin_without_compnd();
        return id.starts_with("4INS_") ? insulin(id.substr(5)) : fixture(id);
    }
};

TEST_P(LongChainIdsOf, RecordsStayWhenThePairsAreEdited) {
    const Structure s = Read();
    const std::string first = s.models[0].chains.front().auth_id;
    const std::string last = s.models[0].chains.back().auth_id;
    Names every;
    for (const Chain& c : s.models[0].chains) every[c.auth_id] = c.auth_id + "x";
    // One id that starts with that of another chain, or every id.
    for (const Names& names : {Names{{first, last + "-2"}}, every}) {
        SCOPED_TRACE(names.begin()->second);
        Structure renamed = s;
        structure::rename_chains(renamed, names);
        OEChem::OEGraphMol mol;
        to_oemol(renamed, 0, mol);
        const Structure before = from_oemol(mol);
        OEChem::OEGraphMol edited(mol);
        OEChem::OEAddPDBData(edited, "REMARK", " 999 EDITED");
        const Structure once = from_oemol(edited);
        expect_records_and_remark(once, before);
        // A second trip finds the same.
        OEChem::OEGraphMol again;
        to_oemol(once, 0, again);
        expect_records_and_remark(from_oemol(again), before);

        // The pairs of an earlier version are no edit, and when they are edited, their cut records
        // are not taken for those of another chain.
        OEChem::OEGraphMol old(mol);
        use_pairs_of_earlier_versions(old, before);
        EXPECT_EQ(cif_text(from_oemol(old)), cif_text(before));
        OEChem::OEAddPDBData(old, "REMARK", " 999 EDITED");
        expect_records_and_remark(from_oemol(old), before);
    }
}

INSTANTIATE_TEST_SUITE_P(Fixtures, LongChainIdsOf, ::testing::ValuesIn(FIXTURES),
                         [](const auto& test) { return std::string(test.param); });
INSTANTIATE_TEST_SUITE_P(Insulin, LongChainIdsOf,
                         ::testing::Values("4INS_pdb", "4INS_cif", "4INS_without_COMPND"),
                         [](const auto& test) { return std::string(test.param); });

TEST(LongChainIds, RecordsStayWhenResiduesAreEdited) {
    // Label ids that from_oemol derived no longer fit such a molecule, so its pairs are read then.
    for (const Structure& s : {insulin("pdb"), insulin("cif"), insulin_without_compnd()}) {
        Structure renamed = s;
        structure::rename_chains(renamed, {{"A", "B-2"}, {"D", "D-2"}});
        OEChem::OEGraphMol mol;
        to_oemol(renamed, 0, mol);
        const Structure before = from_oemol(mol);
        for (const bool earlier : {false, true}) {
            OEChem::OEGraphMol dry(mol);
            if (earlier) use_pairs_of_earlier_versions(dry, before);
            delete_atoms(
                dry, [](const OEChem::OEResidue& r) { return std::string(r.GetName()) == "HOH"; });
            const auto without_water = [](std::vector<std::string> records) {
                std::erase_if(records, [](const std::string& line) {
                    return line.starts_with("FORMUL") && line.find("HOH") != std::string::npos;
                });
                return records;
            };
            const Structure edited = from_oemol(dry);
            EXPECT_EQ(first_difference(without_water(all_records(edited)),
                                       without_water(all_records(before))),
                      "");
            EXPECT_TRUE(sequences_of(edited) == sequences_of(before));
        }
    }
}

TEST(LongChainIds, HetDataStaysWhenThePairsAreEdited) {
    OEChem::OEGraphMol mol;
    read_pdb(
        "HET    LIG  A   5       2     THE LIGAND OF A\n"
        "HET    LIG  B   5       1     THE LIGAND OF B\n"
        "HET    SO4  A   9       5\n"
        "HETATM    1  C1  LIG A   5      10.000  10.000  10.000  1.00 10.00           C\n"
        "HETATM    2  C1  LIG B   5      20.000  10.000  10.000  1.00 10.00           C\n"
        "END\n",
        mol);
    io::rename_chains(mol, {{"A", "X-1"}});
    const Structure before = from_oemol(mol);
    ASSERT_EQ(before.het_text.size(), 2u);
    ASSERT_EQ(before.het_atom_counts.size(), 1u);
    ASSERT_EQ(before.extra_pdb_records.size(), 1u);
    for (const bool earlier : {false, true}) {
        SCOPED_TRACE(earlier);
        OEChem::OEGraphMol edited(mol);
        if (earlier) use_pairs_of_earlier_versions(edited, before);
        OEChem::OEAddPDBData(edited, "REMARK", " 999 EDITED");
        Structure s = from_oemol(edited);
        expect_records_and_remark(s, before);
        EXPECT_EQ(s.het_text, before.het_text);
        EXPECT_EQ(s.het_atom_counts, before.het_atom_counts);
        structure::rename_chains(s, {{"X-1", "A"}});
        const auto het = [](const std::vector<PdbRecord>& records) {
            return std::count_if(records.begin(), records.end(),
                                 [](const PdbRecord& r) { return trim_tag(r.first) == "HET"; });
        };
        EXPECT_EQ(het(to_pdb_records(s)), 3);

        // The record of B is one that the pairs could have.
        remove_pairs(edited, [](const std::string& line) { return line.starts_with("HET "); });
        s = from_oemol(edited);
        EXPECT_EQ(het(to_pdb_records(s)), 0);
        EXPECT_EQ(s.het_text.size(), 1u);
        EXPECT_EQ(s.extra_pdb_records.size(), 2u);
    }
}

TEST(LongChainIds, RecordsThatThePairsCouldHoldAreEdited) {
    for (const std::string source : SOURCES) {
        for (const bool earlier : {false, true}) {
            SCOPED_TRACE(source + (earlier ? " earlier" : ""));
            OEChem::OEGraphMol mol;
            load(source, mol);
            io::rename_chains(mol, {{"A", "B-2"}, {"C", "Y"}});
            const Structure before = from_oemol(mol);
            if (earlier) use_pairs_of_earlier_versions(mol, before);

            OEChem::OEGraphMol fewer(mol);
            remove_pairs(fewer, [](const std::string& line) {
                return (line.starts_with("HELIX") && line[19] == 'Y') ||
                       line.starts_with("SSBOND   4");
            });
            const Structure without = from_oemol(fewer);
            ASSERT_EQ(before.helices.size(), 6u);
            ASSERT_EQ(without.helices.size(), 4u);
            std::vector<std::string> chains;
            chains.reserve(without.helices.size());
            for (const Helix& h : without.helices) chains.push_back(h.begin.chain);
            EXPECT_EQ(chains, (std::vector<std::string>{"B-2", "B-2", "B", "D"}));
            EXPECT_EQ(places_of(without).at("disulf"), (Chains{"B-2", "B", "Y", "D"}));
            const auto bridges = [](const Structure& s) {
                return std::count_if(s.connections.begin(), s.connections.end(),
                                     [](const Connection& c) { return c.type == "disulf"; });
            };
            EXPECT_EQ(bridges(without), bridges(before) - 1);
            EXPECT_EQ(sequences_of(without), sequences_of(before));

            // B-2 and Y are of one entity, whose sequence the pairs have with Y.
            OEChem::OEGraphMol mutated(mol);
            const std::vector<PdbRecord> records = pair_records(mutated);
            OEChem::OEClearPDBData(mutated);
            for (PdbRecord r : records) {
                if (join_line(r).starts_with("SEQRES   1 Y")) r.second.replace(13, 3, "ALA");
                OEChem::OEAddPDBData(mutated, r.first, r.second);
            }
            const Structure changed = from_oemol(mutated);
            const Entity* entity = entity_with(changed, "B-2");
            ASSERT_NE(entity, nullptr);
            EXPECT_EQ(entity->strand_ids, (std::vector<std::string>{"B-2", "Y"}));
            ASSERT_EQ(entity->sequence.size(), 21u);
            EXPECT_EQ(entity->sequence[0], "ALA");
            EXPECT_EQ(places_of(changed).at("DBREF"), places_of(before).at("DBREF"));

            OEChem::OEGraphMol unsequenced(mol);
            remove_pairs(unsequenced, [](const std::string& line) {
                return line.starts_with("SEQRES") && line[11] == 'Y';
            });
            const Structure left = from_oemol(unsequenced);
            entity = entity_with(left, "B-2");
            ASSERT_NE(entity, nullptr);
            EXPECT_TRUE(entity->sequence.empty());
            EXPECT_EQ(sequences_of(left).size(), 1u);
        }
    }
}

TEST(LongChainIds, IdenticalChainsStayInOneEntity) {
    // Without COMPND only SEQRES and the residues say which chains are alike.
    const auto is_seqres = [](const std::string& line) { return line.starts_with("SEQRES"); };
    const std::vector<Names> renamings = {
        {{"A", "Q"}}, {{"A", "A-2"}}, {{"A", "A-2"}, {"C", "Cx"}}};
    for (const auto& [id, sequenced] :
         {std::pair{"4INS", false}, std::pair{"4INS", true}, std::pair{"1IGT", false}}) {
        OEChem::OEGraphMol source;
        load_molecule(id, source);
        remove_pairs(source, [&, with_seqres = sequenced](const std::string& line) {
            return line.starts_with("COMPND") || line.starts_with("DBREF") ||
                   line.starts_with("SEQADV") || (is_seqres(line) && !with_seqres);
        });
        const Structure read = from_oemol(source);
        for (const Names& names : renamings) {
            const std::string a = names.at("A");
            const std::string c = names.count("C") != 0 ? names.at("C") : "C";
            SCOPED_TRACE(::testing::Message()
                         << id << (sequenced ? " with SEQRES " : " ") << a << " " << c);
            Structure renamed = read;
            structure::rename_chains(renamed, names);
            OEChem::OEGraphMol mol;
            to_oemol(renamed, 0, mol);
            const Strands expected = {{a, c}, {"B", "D"}};
            ASSERT_EQ(strands_of(from_oemol(mol)), expected);

            // SEQRES that goes is an edit too.
            OEChem::OEGraphMol without_het(mol);
            delete_atoms(without_het, [](const OEChem::OEResidue& r) { return r.IsHetAtom(); });
            remove_pairs(without_het, is_seqres);
            EXPECT_EQ(strands_of(from_oemol(without_het)), expected);

            OEChem::OEGraphMol with_remark(mol);
            OEChem::OEAddPDBData(with_remark, "REMARK", " 999 EDITED");
            remove_pairs(with_remark, is_seqres);
            const Structure edited = from_oemol(with_remark);
            EXPECT_EQ(strands_of(edited), expected);
            // Pairs cannot say the sequence of an entity when all its chains have long ids.
            EXPECT_EQ(sequences_of(edited).size(), sequenced && c == "Cx" ? 1u : 0u);
            OEChem::OEGraphMol again;
            to_oemol(edited, 0, again);
            EXPECT_EQ(strands_of(from_oemol(again)), expected);
        }
    }
}

TEST(LongChainIds, RowsAddedForAnotherChainAreRead) {
    // The caller adds the first row of chain B to REMARK 465 or 470, which only chain A had.
    const std::vector<std::string> missing_residues = {
        " 465",
        " 465 MISSING RESIDUES",
        " 465 THE FOLLOWING RESIDUES WERE NOT LOCATED IN THE",
        " 465 EXPERIMENT. (M=MODEL NUMBER; RES=RESIDUE NAME; C=CHAIN",
        " 465 IDENTIFIER; SSSEQ=SEQUENCE NUMBER; I=INSERTION CODE.)",
        " 465",
        " 465   M RES C SSSEQI"};
    const std::vector<std::string> missing_atoms = {
        " 470",
        " 470 MISSING ATOM",
        " 470 THE FOLLOWING RESIDUES HAVE MISSING ATOMS (M=MODEL NUMBER;",
        " 470 RES=RESIDUE NAME; C=CHAIN IDENTIFIER; SSEQ=SEQUENCE NUMBER;",
        " 470 I=INSERTION CODE):",
        " 470   M RES CSSEQI  ATOMS"};
    const auto rows_of = [](const Structure& s) {
        std::vector<std::string> out;
        out.reserve(s.missing_residues.size() + s.missing_atoms.size());
        for (const MissingResidue& m : s.missing_residues) out.push_back(m.res.chain);
        for (const MissingAtoms& m : s.missing_atoms) out.push_back(m.res.chain);
        return out;
    };
    using Rows = std::vector<std::string>;
    const std::string other_row = " 465     GLY B     4";
    for (const auto& [heading, row] :
         {std::pair{missing_residues, other_row},
          std::pair{missing_atoms, std::string(" 470     GLY B   5    N    C")}}) {
        std::string row_of_a = row;
        row_of_a[13] = 'A';
        std::string text;
        for (const std::string& line : heading) text.append("REMARK").append(line).append("\n");
        text += "REMARK" + row_of_a +
                "\n"
                "ATOM      1  CA  GLY A   5      10.000  10.000  10.000  1.00 10.00           C\n"
                "ATOM      2  CA  GLY B   5      20.000  10.000  10.000  1.00 10.00           C\n"
                "END\n";
        OEChem::OEGraphMol mol;
        read_pdb(text, mol);
        io::rename_chains(mol, {{"A", "A-2"}});
        const Structure before = from_oemol(mol);
        ASSERT_EQ(rows_of(before), Rows{"A-2"});
        for (const bool earlier : {false, true}) {
            SCOPED_TRACE(row + (earlier ? " earlier" : ""));
            OEChem::OEGraphMol edited(mol);
            if (earlier) {
                use_pairs_of_earlier_versions(edited, before);
            } else {
                for (const std::string& line : heading)
                    OEChem::OEAddPDBData(edited, "REMARK", line);
            }
            // The heading alone is no record of its own when its last row goes.
            if (earlier) {
                OEChem::OEGraphMol other(edited);
                OEChem::OEAddPDBData(other, "REMARK", " 999 EDITED");
                const Structure s = from_oemol(other);
                EXPECT_EQ(rows_of(s), Rows{"A-2"});
                EXPECT_EQ(s.extra_pdb_records.size(), 1u);
            }
            OEChem::OEAddPDBData(edited, "REMARK", row);
            const Structure s = from_oemol(edited);
            EXPECT_EQ(rows_of(s), (Rows{"A-2", "B"}));
            EXPECT_TRUE(s.extra_pdb_records.empty());
            OEChem::OEGraphMol again;
            to_oemol(s, 0, again);
            EXPECT_EQ(rows_of(from_oemol(again)), (Rows{"A-2", "B"}));
        }
    }
}

TEST(LongChainIds, HetFingerprintGoesWithTheResidues) {
    // The file has no HET record for its ligands, which the fingerprint says.
    for (const std::string name : {"Q", "A-2"}) {
        SCOPED_TRACE(name);
        OEChem::OEGraphMol mol;
        read_pdb(
            "REMARK   2 RESOLUTION.    1.50 ANGSTROMS.\n"
            "ATOM      1  CA  GLY A   5      10.000  10.000  10.000  1.00 10.00           C\n"
            "HETATM    2  C1  LIG A   6      20.000  10.000  10.000  1.00 10.00           C\n"
            "END\n",
            mol);
        Structure s = from_oemol(mol);
        structure::rename_chains(s, {{"A", name}});
        to_oemol(s, 0, mol);
        OEChem::OEAddPDBData(mol, "REMARK", " 999 EDITED");
        EXPECT_EQ(from_oemol(mol).meta.het_absent, s.meta.het_absent);
        EXPECT_NE(s.meta.het_absent, "");
        delete_atoms(mol, [](const OEChem::OEResidue& r) { return r.IsHetAtom(); });
        EXPECT_EQ(from_oemol(mol).meta.het_absent, "");
    }
}

// --- the entity of a chain after an edit, with long and with one-character names
// ------------------------------------------------------------------------------

/// One source of the matrix: a file, the families its header has, the chains that get a name, and
/// the edits to make.
struct EntityCase {
    const char* source;   ///< 4INS_pdb, 4INS_cif, 4INS_sorted or 1IGT
    const char* header;   ///< COMPND_SEQRES, SEQRES, COMPND or none
    const char* renaming; ///< one, two (alike) or all
    const char* edits;    ///< EntityEdit::key of each
    bool earlier_pairs;   ///< also with pairs as an earlier version stored them
};

std::string name_of(const EntityCase& c) {
    return std::string(c.source) + "_" + c.header + "_" + c.renaming;
}

void PrintTo(const EntityCase& c, std::ostream* out) { *out << name_of(c); }

/// The matrix, thinned where cases repeat each other: every edit where only SEQRES says which
/// chains are alike, since only there a chain with a long id has no record of its own, and the
/// edits that move or remove chains elsewhere.
std::vector<EntityCase> entity_cases() {
    return {
        {"4INS_pdb", "SEQRES", "one", "FMLWRDACSBPTUVGIK", false},
        {"4INS_pdb", "SEQRES", "two", "FMLWRDA", true},
        {"4INS_pdb", "SEQRES", "all", "FMWAPUGIK", false},
        {"4INS_sorted", "SEQRES", "two", "FW", false},
        {"4INS_pdb", "COMPND_SEQRES", "two", "FMWA", false},
        {"4INS_pdb", "COMPND", "all", "FWR", false},
        {"4INS_pdb", "none", "two", "MWD", false},
        {"4INS_cif", "COMPND_SEQRES", "all", "FWA", false},
        {"4INS_cif", "none", "two", "MRD", false},
        // 1IGT has no water, and is slow.
        {"1IGT", "SEQRES", "two", "F", false},
    };
}

/// 4INS.pdb with the waters and ligands of each chain right after its residues.
std::string insulin_sorted_by_chain() {
    std::istringstream in(
        io::test::read_text_gz(std::string(VALLIS_IO_TEST_DATA_DIR) + "/4INS.pdb"));
    std::string header;
    std::map<char, std::string> atoms;
    for (std::string line; std::getline(in, line);) {
        if (line.starts_with("ATOM  ") || line.starts_with("HETATM")) {
            atoms[line[21]] += line + "\n";
        } else if (atoms.empty()) {
            header += line + "\n";
        }
    }
    for (const auto& [chain, lines] : atoms) header += lines;
    return header + "END\n";
}

/// The molecule of \p c, once through from_oemol and to_oemol, so that it has a block.
void load_entity_case(const EntityCase& c, OEChem::OEMolBase& mol) {
    const std::string source = c.source;
    if (source == "4INS_sorted") {
        read_pdb(insulin_sorted_by_chain(), mol);
    } else if (source == "4INS_cif") {
        load("cif", mol);
    } else {
        load_molecule(source.substr(0, 4), mol);
    }
    const std::string header = c.header;
    remove_pairs(mol, [&header](const std::string& line) {
        return (line.starts_with("COMPND") && header.find("COMPND") == std::string::npos) ||
               (line.starts_with("SEQRES") && header.find("SEQRES") == std::string::npos);
    });
    const Structure settled = from_oemol(mol);
    to_oemol(settled, 0, mol);
}

/// The chains and the sequence of each entity that has either, with the chains under the names
/// \p original gives them, in one order. Without the sequences when not \p with_sequences.
std::vector<std::string> entities_of(const Structure& s, const Names& original,
                                     bool with_sequences = true) {
    std::vector<std::string> out;
    for (const Entity& e : s.entities) {
        if (e.strand_ids.empty() && e.sequence.empty()) continue;
        std::set<std::string> chains;
        for (const std::string& chain : e.strand_ids) {
            const auto name = original.find(chain);
            chains.insert(name == original.end() ? chain : name->second);
        }
        std::string text = "{";
        for (const std::string& chain : chains) text.append(chain).append(" ");
        text.append("}");
        if (with_sequences) {
            text.append(" ").append(std::to_string(e.sequence.size())).append(":");
            for (const std::string& residue : e.sequence) text.append(" ").append(residue);
        }
        out.push_back(std::move(text));
    }
    std::sort(out.begin(), out.end());
    return out;
}

/// The chains whose polymer residues do not fit the sequence of their entity, or that it does not
/// list. Empty when every chain has the entity it belongs to.
std::string chains_that_misfit(const Structure& s) {
    std::set<std::string> out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            const auto e = std::find_if(s.entities.begin(), s.entities.end(),
                                        [&r](const Entity& x) { return x.id == r.entity_id; });
            if (e == s.entities.end()) {
                out.insert(c.auth_id + " (no entity)");
                continue;
            }
            if (e->type != "polymer") continue;
            if (std::find(e->strand_ids.begin(), e->strand_ids.end(), c.auth_id) ==
                e->strand_ids.end())
                out.insert(c.auth_id + " (not listed by entity " + e->id + ")");
            if (e->sequence.empty()) continue;
            const int n = r.label_seq_id.value_or(0);
            if (n < 1 || std::cmp_greater(n, e->sequence.size()) ||
                e->sequence[static_cast<std::size_t>(n - 1)] != r.name)
                out.insert(c.auth_id + " (sequence of entity " + e->id + ")");
        }
    }
    std::string text;
    for (const std::string& chain : out) text.append(chain).append("; ");
    return text;
}

/// An edit of a molecule whose polymer chains are \p chains, in the order of the file.
struct EntityEdit {
    char key;
    const char* name;
    std::function<void(OEChem::OEMolBase&, const std::vector<std::string>& chains)> apply;
    bool with_earlier_pairs; ///< whether pairs as an earlier version stored them are worth a run
    /// False where the pairs keep the SEQRES of a chain without atoms, which cannot be read then:
    /// with one-character names every sequence goes, and an entity whose chains all have long ids
    /// keeps the one of the block, which no pair could say.
    bool same_sequences = true;
    /// False where the edit gives a residue another name than its sequence has for it.
    bool names_as_sequenced = true;
};

/// Gives the chains of \p mol the names of \p names by hand, without rename_chains: in the atoms
/// and in SEQRES, as a caller with OEChem alone would. The names have one character.
void call_chains_by_hand(OEChem::OEMolBase& mol, const Names& names) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        const auto name = names.find(r.GetExtChainID());
        if (name == names.end()) continue;
        r.SetExtChainID(name->second);
        OEChem::OEAtomSetResidue(a, r);
    }
    const std::vector<PdbRecord> records = pair_records(mol);
    OEChem::OEClearPDBData(mol);
    for (PdbRecord r : records) {
        if (join_line(r).starts_with("SEQRES")) {
            const auto name = names.find(std::string(1, r.second[5]));
            if (name != names.end()) r.second[5] = name->second[0];
        }
        OEChem::OEAddPDBData(mol, r.first, r.second);
    }
}

/// Gives the polymer residues of \p chain another name: those at the places \p renamed has, counted
/// from 0 along the chain, or every residue called by a key of \p variants.
void name_residues(OEChem::OEMolBase& mol, const std::string& chain,
                   const std::map<int, std::string>& renamed, const Names& variants = {}) {
    int place = -1;
    int last_number = 0;
    char last_code = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        if (r.GetExtChainID() != chain || r.IsHetAtom()) continue;
        if (place < 0 || r.GetResidueNumber() != last_number || r.GetInsertCode() != last_code) {
            ++place;
            last_number = r.GetResidueNumber();
            last_code = r.GetInsertCode();
        }
        const auto at = renamed.find(place);
        const auto variant = variants.find(r.GetName());
        if (at == renamed.end() && variant == variants.end()) continue;
        r.SetName(at != renamed.end() ? at->second : variant->second);
        OEChem::OEAtomSetResidue(a, r);
    }
}

const std::vector<EntityEdit>& entity_edits() {
    static const std::vector<EntityEdit> EDITS = {
        {'F', "remove_chains of the first chain",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             io::remove_chains(mol, {chains.front()});
         },
         true},
        {'M', "remove_chains of a middle chain",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             io::remove_chains(mol, {chains[1]});
         },
         false},
        {'L', "remove_chains of the last chain",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             io::remove_chains(mol, {chains.back()});
         },
         false},
        {'W', "waters deleted",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>&) {
             delete_atoms(mol, [](const OEChem::OEResidue& r) {
                 return std::string(r.GetName()).find("HOH") != std::string::npos;
             });
         },
         true},
        {'R', "a REMARK added",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>&) {
             OEChem::OEAddPDBData(mol, "REMARK", " 999 EDITED");
         },
         true},
        {'D', "a residue deleted",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             int number = 0;
             for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
                 const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
                 if (r.GetExtChainID() == chains.front() && !r.IsHetAtom()) {
                     number = r.GetResidueNumber() + 3;
                     break;
                 }
             }
             delete_atoms(mol, [&](const OEChem::OEResidue& r) {
                 return r.GetExtChainID() == chains.front() && r.GetResidueNumber() == number;
             });
         },
         false},
        {'A', "the atoms of a chain deleted",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             delete_atoms(
                 mol, [&](const OEChem::OEResidue& r) { return r.GetExtChainID() == chains[1]; });
         },
         false, false},
        {'C', "a chain deleted and the next one called by its name, by hand",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             delete_atoms(
                 mol, [&](const OEChem::OEResidue& r) { return r.GetExtChainID() == chains[2]; });
             remove_pairs(mol, [&](const std::string& line) {
                 return line.starts_with("SEQRES") && line[11] == chains[2][0];
             });
             call_chains_by_hand(mol, {{chains[3], chains[2]}});
         },
         false},
        {'S', "the last two chains change names by hand",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             call_chains_by_hand(mol, {{chains[2], chains[3]}, {chains[3], chains[2]}});
         },
         false},
        {'B', "the middle chains change names by hand",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             call_chains_by_hand(mol, {{chains[1], chains[2]}, {chains[2], chains[1]}});
         },
         false},
        {'P', "a residue called by a protonation name",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             name_residues(mol, chains[0], {{5, "CYX"}});
             name_residues(mol, chains[1], {{4, "HIP"}});
         },
         false, true, false},
        {'T', "every cysteine and histidine called by a protonation name",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             for (const std::string& chain : chains)
                 name_residues(mol, chain, {}, {{"CYS", "CYX"}, {"HIS", "HID"}});
         },
         false, true, false},
        {'U', "a residue mutated",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             name_residues(mol, chains[0], {{2, "ALA"}});
             name_residues(mol, chains[1], {{9, "ALA"}});
         },
         false, true, false},
        {'V', "two residues mutated",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             name_residues(mol, chains[0], {{2, "ALA"}, {12, "TRP"}});
         },
         false, true, false},
        {'G', "several residues in a row deleted",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             int first = 0;
             for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
                 const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
                 if (r.GetExtChainID() == chains.front() && !r.IsHetAtom()) {
                     first = r.GetResidueNumber();
                     break;
                 }
             }
             delete_atoms(mol, [&](const OEChem::OEResidue& r) {
                 return r.GetExtChainID() == chains.front() && r.GetResidueNumber() >= first + 7 &&
                        r.GetResidueNumber() < first + 12;
             });
         },
         false},
        {'I', "a residue inserted",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             // A tryptophan of one atom beside the first C-alpha atom of the chain, under its
             // number with an insertion code.
             for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
                 OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
                 if (r.GetExtChainID() != chains.front() || r.IsHetAtom() ||
                     std::string(a->GetName()).find("CA") == std::string::npos)
                     continue;
                 std::array<float, 3> xyz{};
                 mol.GetCoords(a, xyz.data());
                 xyz[0] += 1.5F;
                 OEChem::OEAtomBase* added = mol.NewAtom(6);
                 added->SetName(" CA ");
                 r.SetName("TRP");
                 r.SetInsertCode('A');
                 OEChem::OEAtomSetResidue(added, r);
                 mol.SetCoords(added, xyz.data());
                 break;
             }
         },
         false, true, false},
        {'K', "only the C-alpha atoms of a chain left, and a REMARK added",
         [](OEChem::OEMolBase& mol, const std::vector<std::string>& chains) {
             for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
                 const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
                 if (r.GetExtChainID() == chains.front() && !r.IsHetAtom() &&
                     std::string(a->GetName()).find("CA") == std::string::npos)
                     mol.DeleteAtom(a);
             }
             OEChem::OEAddPDBData(mol, "REMARK", " 999 EDITED");
         },
         false},
    };
    return EDITS;
}

class EntityOfAChain : public ::testing::TestWithParam<EntityCase> {};

TEST_P(EntityOfAChain, IsTheSameWithLongAndWithOneCharacterNames) {
    // A chain keeps its entity through an edit whatever it is called: a name that no PDB record
    // can hold must give the chains and sequences that a one-character name gives.
    const EntityCase& c = GetParam();
    OEChem::OEGraphMol source;
    load_entity_case(c, source);
    std::vector<std::string> chains;
    {
        const Structure s = from_oemol(source);
        for (const Chain& chain : s.models[0].chains) {
            const bool polymer = std::any_of(chain.residues.begin(), chain.residues.end(),
                                             [](const Residue& r) { return !r.het; });
            if (polymer && std::find(chains.begin(), chains.end(), chain.auth_id) == chains.end())
                chains.push_back(chain.auth_id);
        }
        ASSERT_EQ(chains_that_misfit(s), "");
    }
    ASSERT_EQ(chains.size(), 4u);
    // Chains 0 and 2 are alike in both files.
    const std::string renaming = c.renaming;
    const std::size_t step = renaming == "all" ? 1 : 2;
    const std::size_t count = renaming == "one" ? 1 : renaming == "two" ? 2 : 4;
    const std::array<const char*, 4> suffixes = {"-2", "x", "10", "d"};
    const std::array<const char*, 4> letters = {"Q", "Z", "Y", "X"};
    // [0] the long names, [1] the one-character names.
    std::array<Names, 2> names;
    std::array<Names, 2> original;
    std::array<std::vector<std::string>, 2> renamed_chains = {chains, chains};
    for (std::size_t i = 0; i < count; ++i) {
        const std::string& chain = chains[i * step];
        const std::array<std::string, 2> to = {chain + suffixes[i * step], letters[i * step]};
        for (std::size_t k = 0; k < 2; ++k) {
            names[k][chain] = to[k];
            original[k][to[k]] = chain;
            renamed_chains[k][i * step] = to[k];
        }
    }
    std::array<OEChem::OEGraphMol, 2> renamed = {source, source};
    for (std::size_t k = 0; k < 2; ++k) io::rename_chains(renamed[k], names[k]);

    for (const EntityEdit& edit : entity_edits()) {
        if (std::string(c.edits).find(edit.key) == std::string::npos) continue;
        const std::string what = edit.name;
        std::array<std::vector<std::string>, 2> found;
        for (std::size_t k = 0; k < 2; ++k) {
            SCOPED_TRACE(what + (k == 0 ? ", long names" : ", one-character names"));
            OEChem::OEGraphMol mol(renamed[k]);
            edit.apply(mol, renamed_chains[k]);
            const Structure s = from_oemol(mol);
            if (edit.names_as_sequenced) EXPECT_EQ(chains_that_misfit(s), "");
            found[k] = entities_of(s, original[k], edit.same_sequences);
        }
        EXPECT_EQ(found[0], found[1]) << what;

        if (!edit.with_earlier_pairs || !c.earlier_pairs) continue;
        SCOPED_TRACE(what + ", pairs of an earlier version");
        OEChem::OEGraphMol old(renamed[0]);
        use_pairs_of_earlier_versions(old, from_oemol(old));
        edit.apply(old, renamed_chains[0]);
        const Structure s = from_oemol(old);
        EXPECT_EQ(chains_that_misfit(s), "");
        EXPECT_EQ(entities_of(s, original[0]), found[1]);
    }
}

INSTANTIATE_TEST_SUITE_P(Matrix, EntityOfAChain, ::testing::ValuesIn(entity_cases()),
                         [](const auto& test) { return name_of(test.param); });

/// 4INS.pdb without COMPND, once through from_oemol and to_oemol, with \p names.
void load_renamed_insulin(const Names& names, OEChem::OEMolBase& mol) {
    load_entity_case({"4INS_pdb", "SEQRES", "", "", false}, mol);
    io::rename_chains(mol, names);
}

TEST(EntityOfALongChain, ChainThatIsAnotherOneByNowIsDerivedAnew) {
    // The block says which chains each entity had. Two of them changed places since, without
    // rename_chains, so the residues of each are not in the sequence its name stands for.
    OEChem::OEGraphMol mol;
    load_renamed_insulin({{"A", "A-2"}, {"B", "Bx"}, {"C", "C10"}, {"D", "Dd"}}, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        const std::string chain = r.GetExtChainID();
        if (chain != "Bx" && chain != "C10") continue;
        r.SetExtChainID(chain == "Bx" ? "C10" : "Bx");
        OEChem::OEAtomSetResidue(a, r);
    }
    const Structure s = from_oemol(mol);
    EXPECT_EQ(chains_that_misfit(s), "");
    for (const auto& [chain, length] :
         {std::pair{"A-2", 21u}, std::pair{"Dd", 30u}, std::pair{"Bx", 0u}, std::pair{"C10", 0u}}) {
        SCOPED_TRACE(chain);
        const Entity* entity = entity_with(s, chain);
        ASSERT_NE(entity, nullptr);
        EXPECT_EQ(entity->strand_ids, std::vector<std::string>{chain});
        EXPECT_EQ(entity->sequence.size(), length);
    }
}

TEST(EntityOfALongChain, BlockThatDoesNotNameTheChainsLeavesThemToTheResidues) {
    // A block written before the chains of sequenced entities were recorded: SEQRES names the
    // chains it can, and the others are alike by their residues, without a sequence.
    OEChem::OEGraphMol mol;
    load_renamed_insulin({{"A", "A-2"}, {"C", "Cx"}}, mol);
    std::string block = OEChem::OEGetMMCIFData(mol);
    const std::size_t begin = block.find("loop_\n_vallis_entity_atom_chains.");
    ASSERT_NE(begin, std::string::npos) << block;
    block.erase(begin, block.find("#\n", begin) + 2 - begin);
    OEChem::OESetMMCIFData(mol, block);
    ASSERT_EQ(strands_of(from_oemol(mol)), (Strands{{"A-2", "Cx"}, {"B", "D"}}));

    delete_atoms(mol, [](const OEChem::OEResidue& r) { return r.GetExtChainID() == "A-2"; });
    const Structure s = from_oemol(mol);
    EXPECT_EQ(chains_that_misfit(s), "");
    const Entity* sequenced = entity_with(s, "B");
    ASSERT_NE(sequenced, nullptr);
    EXPECT_EQ(sequenced->strand_ids, (std::vector<std::string>{"B", "D"}));
    EXPECT_EQ(sequenced->sequence.size(), 30u);
    const Entity* derived = entity_with(s, "Cx");
    ASSERT_NE(derived, nullptr);
    EXPECT_EQ(derived->strand_ids, std::vector<std::string>{"Cx"});
    EXPECT_TRUE(derived->sequence.empty());
}

TEST(EntityOfALongChain, ChainsCalledByHandAreReadAsWithOneCharacterNames) {
    // Each case renames one chain, to a long name or to Q, and then edits by hand. A chain that
    // the block no longer knows by its name has SEQRES, which says its entity as it does without
    // a long name; and what is read is written so that a later edit reads it again.
    struct Case {
        const char* what;
        const char* renamed;
        std::function<void(OEChem::OEMolBase&, const std::string& name)> edit;
        bool names_as_sequenced = true; ///< false where SEQRES gets a name no residue has
    };
    const auto mutate_seqres = [](OEChem::OEMolBase& mol, char chain) {
        const std::vector<PdbRecord> records = pair_records(mol);
        OEChem::OEClearPDBData(mol);
        for (PdbRecord r : records) {
            if (join_line(r).starts_with(std::string("SEQRES   1 ") + chain))
                r.second.replace(13, 3, "ALA");
            OEChem::OEAddPDBData(mol, r.first, r.second);
        }
    };
    const std::vector<Case> cases = {
        {"B called Z, the renamed chain removed", "A",
         [](OEChem::OEMolBase& mol, const std::string& name) {
             call_chains_by_hand(mol, {{"B", "Z"}});
             io::remove_chains(mol, {name});
         }},
        {"B called Z, C removed", "A",
         [](OEChem::OEMolBase& mol, const std::string&) {
             call_chains_by_hand(mol, {{"B", "Z"}});
             io::remove_chains(mol, {"C"});
         }},
        {"A and C change names, B removed", "D",
         [](OEChem::OEMolBase& mol, const std::string&) {
             call_chains_by_hand(mol, {{"A", "C"}, {"C", "A"}});
             io::remove_chains(mol, {"B"});
         }},
        {"B and D change names, the renamed chain removed", "C",
         [](OEChem::OEMolBase& mol, const std::string& name) {
             call_chains_by_hand(mol, {{"B", "D"}, {"D", "B"}});
             io::remove_chains(mol, {name});
         }},
        {"B called Z with another first residue in SEQRES", "A",
         [&](OEChem::OEMolBase& mol, const std::string&) {
             call_chains_by_hand(mol, {{"B", "Z"}});
             mutate_seqres(mol, 'Z');
         },
         false},
        {"B and D called Y and Z with another first residue in SEQRES", "A",
         [&](OEChem::OEMolBase& mol, const std::string&) {
             call_chains_by_hand(mol, {{"B", "Y"}, {"D", "Z"}});
             mutate_seqres(mol, 'Y');
             mutate_seqres(mol, 'Z');
         },
         false},
    };
    for (const Case& c : cases) {
        SCOPED_TRACE(c.what);
        std::array<std::vector<std::string>, 2> found;
        for (std::size_t k = 0; k < 2; ++k) {
            const std::string name = k == 0 ? std::string(c.renamed) + "-2" : "Q";
            OEChem::OEGraphMol mol;
            load_renamed_insulin({{c.renamed, name}}, mol);
            c.edit(mol, name);
            const Structure s = from_oemol(mol);
            if (c.names_as_sequenced) EXPECT_EQ(chains_that_misfit(s), "") << name;
            found[k] = entities_of(s, {{name, c.renamed}});
        }
        EXPECT_EQ(found[0], found[1]);
    }
}

TEST(EntityOfALongChain, SequenceOfAnotherChainThatDoesNotFitIsNotTaken) {
    // A-2 and C are alike, and only C has SEQRES. The caller gives C the SEQRES of D and leaves
    // the atoms: what SEQRES now says of C is not the sequence of A-2, which parts from C as a
    // chain with SEQRES of its own would.
    OEChem::OEGraphMol mol;
    load_renamed_insulin({{"A", "A-2"}}, mol);
    const std::vector<PdbRecord> records = pair_records(mol);
    const auto seqres_of = [](const PdbRecord& r, char chain) {
        return join_line(r).starts_with("SEQRES") && r.second[5] == chain;
    };
    OEChem::OEClearPDBData(mol);
    bool copied = false;
    for (const PdbRecord& r : records) {
        if (seqres_of(r, 'C')) continue;
        if (seqres_of(r, 'D') && !copied) {
            for (PdbRecord copy : records) {
                if (!seqres_of(copy, 'D')) continue;
                copy.second[5] = 'C';
                OEChem::OEAddPDBData(mol, copy.first, copy.second);
            }
            copied = true;
        }
        OEChem::OEAddPDBData(mol, r.first, r.second);
    }
    const Structure s = from_oemol(mol);
    // SEQRES was read.
    ASSERT_TRUE(
        std::none_of(s.extra_pdb_records.begin(), s.extra_pdb_records.end(),
                     [](const PdbRecord& r) { return join_line(r).starts_with("SEQRES"); }));
    const Entity* entity = entity_with(s, "A-2");
    ASSERT_NE(entity, nullptr);
    EXPECT_EQ(entity->strand_ids, std::vector<std::string>{"A-2"});
    EXPECT_TRUE(entity->sequence.empty());
    const Entity* sequenced = entity_with(s, "C");
    ASSERT_NE(sequenced, nullptr);
    EXPECT_EQ(sequenced->sequence.size(), 30u);
    OEChem::OEGraphMol again;
    to_oemol(s, 0, again);
    EXPECT_EQ(strands_of(from_oemol(again)), strands_of(s));
}

/// 1BNA.pdb, two strands of one sequence, with SEQRES and without COMPND, once through from_oemol
/// and to_oemol, with strand A called \p name.
void load_renamed_dna(const std::string& name, OEChem::OEMolBase& mol) {
    read_pdb(io::test::read_text_gz(fixture_path("1bna.pdb.gz")), mol);
    remove_pairs(mol, [](const std::string& line) { return line.starts_with("COMPND"); });
    const Structure settled = from_oemol(mol);
    to_oemol(settled, 0, mol);
    io::rename_chains(mol, {{"A", name}});
}

TEST(EntityOfALongChain, NucleicAcidStaysWithItsEntity) {
    const std::vector<std::pair<const char*, std::function<void(OEChem::OEMolBase&)>>> edits = {
        {"a REMARK added",
         [](OEChem::OEMolBase& mol) { OEChem::OEAddPDBData(mol, "REMARK", " 999 EDITED"); }},
        {"waters deleted",
         [](OEChem::OEMolBase& mol) {
             delete_atoms(mol, [](const OEChem::OEResidue& r) {
                 return std::string(r.GetName()).find("HOH") != std::string::npos;
             });
         }},
        {"a residue deleted",
         [](OEChem::OEMolBase& mol) {
             delete_atoms(mol, [](const OEChem::OEResidue& r) {
                 return r.GetResidueNumber() == 5 && !r.IsHetAtom();
             });
         }},
        {"a residue mutated",
         [](OEChem::OEMolBase& mol) {
             for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
                 OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
                 if (r.GetResidueNumber() != 6 || r.IsHetAtom()) continue;
                 r.SetName("DT");
                 OEChem::OEAtomSetResidue(a, r);
             }
         }},
    };
    for (const auto& [what, edit] : edits) {
        SCOPED_TRACE(what);
        std::array<std::vector<std::string>, 2> found;
        const std::array<std::string, 2> names = {"A-2", "Q"};
        for (std::size_t k = 0; k < 2; ++k) {
            OEChem::OEGraphMol mol;
            load_renamed_dna(names[k], mol);
            edit(mol);
            found[k] = entities_of(from_oemol(mol), {{names[k], "A"}});
        }
        EXPECT_EQ(found[0], found[1]);
        EXPECT_EQ(found[0],
                  std::vector<std::string>{"{A B } 12: DC DG DC DG DA DA DT DT DC DG DC DG"});
    }
}

TEST(EntityOfALongChain, NucleicAcidOfOtherNucleotidesIsDerivedAnew) {
    // Nucleotides are compared by their names: a strand of other ones is not the one that the
    // block recorded, although both are nucleic acids of one length.
    OEChem::OEGraphMol mol;
    load_renamed_dna("A-2", mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        // OEChem pads a short name.
        const std::string name = r.GetName();
        const bool cytosine = name.find("DC") != std::string::npos;
        if (r.GetExtChainID() != "A-2" || (!cytosine && name.find("DG") == std::string::npos))
            continue;
        r.SetName(cytosine ? "DG" : "DC");
        OEChem::OEAtomSetResidue(a, r);
    }
    const Structure s = from_oemol(mol);
    const Entity* edited = entity_with(s, "A-2");
    ASSERT_NE(edited, nullptr);
    EXPECT_EQ(edited->strand_ids, std::vector<std::string>{"A-2"});
    EXPECT_TRUE(edited->sequence.empty());
    const Entity* other = entity_with(s, "B");
    ASSERT_NE(other, nullptr);
    EXPECT_EQ(other->strand_ids, std::vector<std::string>{"B"});
    EXPECT_EQ(other->sequence.size(), 12u);
}

/// The PDB file at \p path with SEQRES and, with \p cell, CRYST1 as its whole header, once through
/// from_oemol and to_oemol. Nothing but SEQRES says a sequence then, and a chain with a long id has
/// no pair at all, so that an edit of the residues leaves the pairs as the block has them.
void load_with_seqres_alone(const std::string& path, bool cell, OEChem::OEMolBase& mol) {
    std::istringstream in(io::test::read_text_gz(path));
    std::string text;
    for (std::string line; std::getline(in, line);) {
        if (line.starts_with("ATOM  ") || line.starts_with("HETATM") ||
            line.starts_with("TER   ") || line.starts_with("SEQRES") ||
            (cell && line.starts_with("CRYST1")))
            text.append(line).append("\n");
    }
    read_pdb(text + "END\n", mol);
    const Structure settled = from_oemol(mol);
    to_oemol(settled, 0, mol);
}

/// An edit of the residues of a molecule in which \p chain was renamed.
struct ResidueEdit {
    const char* what;
    std::function<void(OEChem::OEMolBase&, const std::string& chain)> apply;
    /// False where the edit gives a residue another name than its sequence has for it.
    bool names_as_sequenced = true;
};

/// Renames \p chain of the molecule \p load gives, to a long name and to Q, makes each edit, and
/// expects the chains and sequences of the entities to be those of Q, with \p length residues in
/// the sequence of the renamed chain, also after a second conversion.
void expect_sequence_kept(const std::function<void(OEChem::OEMolBase&)>& load,
                          const std::string& chain, std::size_t length,
                          const std::vector<ResidueEdit>& edits) {
    OEChem::OEGraphMol source;
    load(source);
    for (const ResidueEdit& edit : edits) {
        SCOPED_TRACE(edit.what);
        std::array<std::vector<std::string>, 2> found;
        const std::array<std::string, 2> names = {chain + "-2", "Q"};
        for (std::size_t k = 0; k < 2; ++k) {
            SCOPED_TRACE(names[k]);
            OEChem::OEGraphMol mol(source);
            io::rename_chains(mol, {{chain, names[k]}});
            edit.apply(mol, names[k]);
            const Structure s = from_oemol(mol);
            if (edit.names_as_sequenced) EXPECT_EQ(chains_that_misfit(s), "");
            found[k] = entities_of(s, {{names[k], chain}});
            const Entity* entity = entity_with(s, names[k]);
            ASSERT_NE(entity, nullptr);
            EXPECT_EQ(entity->sequence.size(), length);
            // What is read is written so that the next conversion reads it again.
            OEChem::OEGraphMol again;
            to_oemol(s, 0, again);
            OEChem::OEAddPDBData(again, "REMARK", " 999 AGAIN");
            EXPECT_EQ(entities_of(from_oemol(again), {{names[k], chain}}), found[k]);
        }
        EXPECT_EQ(found[0], found[1]);
    }
}

const std::vector<ResidueEdit>& residue_edits() {
    static const std::vector<ResidueEdit> EDITS = {
        {"waters deleted",
         [](OEChem::OEMolBase& mol, const std::string&) {
             delete_atoms(mol, [](const OEChem::OEResidue& r) {
                 return std::string(r.GetName()).find("HOH") != std::string::npos;
             });
         }},
        {"two residues deleted",
         [](OEChem::OEMolBase& mol, const std::string& chain) {
             int first = 0;
             for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
                 const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
                 if (r.GetExtChainID() == chain && !r.IsHetAtom()) {
                     first = r.GetResidueNumber();
                     break;
                 }
             }
             delete_atoms(mol, [&](const OEChem::OEResidue& r) {
                 return r.GetExtChainID() == chain && !r.IsHetAtom() &&
                        (r.GetResidueNumber() == first + 2 || r.GetResidueNumber() == first + 3);
             });
         }},
        {"every histidine and cysteine called by a protonation name",
         [](OEChem::OEMolBase& mol, const std::string& chain) {
             name_residues(mol, chain, {}, {{"HIS", "HIE"}, {"CYS", "CYX"}});
         },
         false},
        {"the residues of HETATM records deleted",
         [](OEChem::OEMolBase& mol, const std::string&) {
             delete_atoms(mol, [](const OEChem::OEResidue& r) { return r.IsHetAtom(); });
         }},
    };
    return EDITS;
}

TEST(EntityOfALongChain, OnlyChainKeepsItsSequenceWhenResiduesAreEdited) {
    // 3HTB has one chain. Under a long name no PDB pair names it, so an edit of the residues leaves
    // the pairs as the block has them, and the rows of the block are all that says its entity.
    for (const bool cell : {true, false}) {
        SCOPED_TRACE(cell ? "SEQRES and CRYST1" : "SEQRES alone, which leaves no pair");
        expect_sequence_kept(
            [cell](OEChem::OEMolBase& mol) {
                load_with_seqres_alone(fixture_path("3htb.pdb.gz"), cell, mol);
            },
            "A", 164, residue_edits());
    }
}

TEST(EntityOfALongChain, ChainKeepsItsSequenceWhenTheOtherOneIsRemoved) {
    // 6LU7 has a protein and a peptide. With either removed, the one left has a long name and no
    // SEQRES pair, as the only chain of a file has.
    const std::string path = std::string(VALLIS_IO_TEST_DATA_DIR) + "/6LU7.pdb";
    const auto load = [&path](OEChem::OEMolBase& mol) { load_with_seqres_alone(path, true, mol); };
    const auto remove = [](const char* other) {
        return std::vector<ResidueEdit>{{"remove_chains of the other chain",
                                         [other](OEChem::OEMolBase& mol, const std::string&) {
                                             io::remove_chains(mol, {other});
                                         }}};
    };
    expect_sequence_kept(load, "A", 306, remove("C"));
    expect_sequence_kept(load, "C", 6, remove("A"));
}

TEST(EntityOfALongChain, ChainsThatAllHaveLongNamesKeepTheirSequencesWithoutWaters) {
    OEChem::OEGraphMol mol;
    load_with_seqres_alone(std::string(VALLIS_IO_TEST_DATA_DIR) + "/4INS.pdb", true, mol);
    OEChem::OEGraphMol letters(mol);
    io::rename_chains(mol, {{"A", "A-2"}, {"B", "Bx"}, {"C", "C10"}, {"D", "Dd"}});
    io::rename_chains(letters, {{"A", "Q"}, {"B", "Z"}, {"C", "Y"}, {"D", "X"}});
    const auto without_waters = [](OEChem::OEMolBase& edited) {
        delete_atoms(edited, [](const OEChem::OEResidue& r) {
            return std::string(r.GetName()).find("HOH") != std::string::npos;
        });
        return from_oemol(edited);
    };
    const Structure s = without_waters(mol);
    EXPECT_EQ(chains_that_misfit(s), "");
    EXPECT_EQ(
        entities_of(s, {{"A-2", "A"}, {"Bx", "B"}, {"C10", "C"}, {"Dd", "D"}}),
        entities_of(without_waters(letters), {{"Q", "A"}, {"Z", "B"}, {"Y", "C"}, {"X", "D"}}));
    const Entity* entity = entity_with(s, "A-2");
    ASSERT_NE(entity, nullptr);
    EXPECT_EQ(entity->strand_ids, (std::vector<std::string>{"A-2", "C10"}));
    EXPECT_EQ(entity->sequence.size(), 21u);
}

} // namespace
