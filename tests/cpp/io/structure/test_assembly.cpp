/// \file test_assembly.cpp
/// \brief list_assemblies and expand_assembly, and the copies of chains below them.

#include <gtest/gtest.h>
#include <oebio.h>
#include <oechem.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../../../src/io/chain_copies.h"
#include "../support/fixtures.h"
#include "gemmi/cif.hpp"
#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/header.h"
#include "vallis/chem/annotation/kinds.h"
#include "vallis/chem/io/assembly.h"
#include "vallis/chem/io/chains.h"
#include "vallis/chem/io/structure/mmcif.h"
#include "vallis/chem/io/structure/mmcif_write.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

namespace {
namespace io = vallis::chem::io;
namespace structure = vallis::chem::io::structure;
using io::test::fixture_path;
using io::test::load_molecule;
using io::test::oechem_text;

using Chains = std::set<std::string>;
using Point = std::array<double, 3>;

// --- molecules
// -------------------------------------------------------------------------------------

structure::Structure read_cif_text(const std::string& text) {
    return structure::MmcifDocument(text, "written").ReadBlock(0);
}

/// 4INS from its PDB file through OEChem, from its mmCIF file through OEChem ("oechem"), whose
/// MMCIF block has the atom table, or from its mmCIF file through to_oemol.
void load_insulin(const std::string& source, OEChem::OEMolBase& mol) {
    if (source == "pdb") {
        load_molecule("4INS", mol);
    } else if (source == "oechem") {
        OEChem::oemolistream ifs;
        ASSERT_TRUE(ifs.open(fixture_path("4INS.cif")));
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    } else {
        const std::string text = structure::read_text_file(fixture_path("4INS.cif"));
        structure::to_oemol(read_cif_text(text), 0, mol);
    }
    ASSERT_GT(mol.NumAtoms(), 1000u);
}

std::string number(double value) {
    std::ostringstream out;
    out.precision(10);
    out << value;
    return out.str();
}

/// An operator of `_pdbx_struct_oper_list`: a rotation about z by \p degrees, then a translation.
std::string oper_row(const std::string& id, double degrees, const Point& translation) {
    const double angle = degrees * M_PI / 180.0;
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    std::ostringstream out;
    out << id << " 'point symmetry operation' " << number(c) << ' ' << number(-s) << " 0 "
        << number(translation[0]) << ' ' << number(s) << ' ' << number(c) << " 0 "
        << number(translation[1]) << " 0 0 1 " << number(translation[2]) << '\n';
    return out.str();
}

/// The loop `_pdbx_struct_oper_list` of the rows \p opers (oper_row).
std::string oper_list(const std::string& opers) {
    std::ostringstream out;
    out << "loop_\n_pdbx_struct_oper_list.id\n_pdbx_struct_oper_list.type\n";
    for (int row = 1; row <= 3; ++row) {
        for (int column = 1; column <= 3; ++column) {
            out << "_pdbx_struct_oper_list.matrix[" << row << "][" << column << "]\n";
        }
        out << "_pdbx_struct_oper_list.vector[" << row << "]\n";
    }
    out << opers << "#\n";
    return out.str();
}

/// An mmCIF block with one GLY of each of \p chains (N at (1, 0, 0) and CA at (2, 0, 0)),
/// operators and one assembly made by \p gens: (oper_expression, asym_id_list). Label ids are
/// L1, L2, ...
std::string assembly_cif(const std::vector<std::string>& chains, const std::string& opers,
                         const std::vector<std::pair<std::string, std::string>>& gens) {
    std::ostringstream out;
    out << "data_test\n"
           "loop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
           "_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n"
           "_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n"
           "_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
           "_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n"
           "_atom_site.pdbx_formal_charge\n_atom_site.auth_seq_id\n_atom_site.auth_comp_id\n"
           "_atom_site.auth_asym_id\n_atom_site.auth_atom_id\n_atom_site.pdbx_PDB_model_num\n";
    int serial = 0;
    for (std::size_t i = 0; i < chains.size(); ++i) {
        const std::string label = "L" + std::to_string(i + 1);
        out << "ATOM " << ++serial << " N N . GLY " << label << " 1 1 ? 1.000 0.000 0.000 1.00 "
            << "10.00 ? 5 GLY " << chains[i] << " N 1\n";
        out << "ATOM " << ++serial << " C CA . GLY " << label << " 1 1 ? 2.000 0.000 0.000 1.00 "
            << "10.00 ? 5 GLY " << chains[i] << " CA 1\n";
    }
    out << "#\n" << oper_list(opers);
    out << "loop_\n_pdbx_struct_assembly.id\n_pdbx_struct_assembly.details\n"
           "_pdbx_struct_assembly.oligomeric_details\n_pdbx_struct_assembly.oligomeric_count\n"
           "1 author_defined_assembly dimeric 2\n#\n"
           "loop_\n_pdbx_struct_assembly_gen.assembly_id\n"
           "_pdbx_struct_assembly_gen.oper_expression\n_pdbx_struct_assembly_gen.asym_id_list\n";
    for (const auto& [expression, asym_ids] : gens)
        out << "1 '" << expression << "' " << asym_ids << '\n';
    out << "#\n";
    return out.str();
}

void load_cif(const std::string& text, OEChem::OEMolBase& mol) {
    structure::to_oemol(read_cif_text(text), 0, mol);
    ASSERT_GT(mol.NumAtoms(), 0u);
}

std::string name_of(const OEChem::OEAtomBase& atom) {
    std::string name = atom.GetName();
    name.erase(0, name.find_first_not_of(' '));
    name.erase(name.find_last_not_of(' ') + 1);
    return name;
}

std::string chain_of(const OEChem::OEAtomBase& atom) {
    return OEChem::OEAtomGetResidue(&atom).GetExtChainID();
}

Chains atom_chains(const OEChem::OEMolBase& mol) {
    Chains out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        out.insert(chain_of(*a));
    return out;
}

std::vector<std::string> copy_names(const std::vector<io::ChainCopy>& copies) {
    std::vector<std::string> out;
    out.reserve(copies.size());
    for (const io::ChainCopy& copy : copies) out.push_back(copy.chain);
    return out;
}

/// The coordinates of the atom of \p chain with the name \p name.
Point position(const OEChem::OEMolBase& mol, const std::string& chain, const std::string& name) {
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (chain_of(*a) != chain || name_of(*a) != name) continue;
        std::array<float, 3> xyz{};
        mol.GetCoords(a, xyz.data());
        return {xyz[0], xyz[1], xyz[2]};
    }
    ADD_FAILURE() << "no atom " << name << " in chain " << chain;
    return {};
}

void expect_near(const Point& a, const Point& b) {
    for (std::size_t i = 0; i < 3; ++i) EXPECT_NEAR(a[i], b[i], 1e-3) << "coordinate " << i;
}

std::string state_of(const OEChem::OEMolBase& mol) {
    std::ostringstream out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        std::array<float, 3> xyz{};
        mol.GetCoords(a, xyz.data());
        out << a->GetIdx() << ' ' << a->GetName() << ' ' << chain_of(*a) << ' ' << xyz[0] << ' '
            << xyz[1] << ' ' << xyz[2] << '\n';
    }
    for (OESystem::OEIter<const OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        out << p->GetTag() << p->GetValue() << '\n';
    out << OEChem::OEGetMMCIFData(mol) << '\n' << mol.NumBonds() << '\n';
    return out.str();
}

template <typename F>
std::string message_of(F f) {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return e.what();
    }
    ADD_FAILURE() << "no std::invalid_argument";
    return {};
}

// --- list_assemblies
// ------------------------------------------------------------------------------

TEST(ListAssemblies, Insulin) {
    for (const std::string source : {"pdb", "cif"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load_insulin(source, mol);
        const std::vector<io::AssemblyInfo> assemblies = io::list_assemblies(mol);
        // REMARK 350 and _pdbx_struct_assembly both list seven.
        ASSERT_EQ(assemblies.size(), 7u);
        for (std::size_t i = 0; i < assemblies.size(); ++i)
            EXPECT_EQ(assemblies[i].id, std::to_string(i + 1));
        const io::AssemblyInfo& third = assemblies[2];
        ASSERT_EQ(third.parts.size(), 1u);
        EXPECT_EQ(third.parts[0].chains, (std::vector<std::string>{"A", "B", "C", "D"}));
        EXPECT_EQ(third.parts[0].operations, (std::vector<std::string>{"1", "2", "3"}));
        EXPECT_TRUE(third.author_unit.empty());
        const io::AssemblyInfo& sixth = assemblies[5];
        ASSERT_EQ(sixth.parts.size(), 2u);
        EXPECT_EQ(sixth.parts[0].chains, (std::vector<std::string>{"A", "B"}));
        EXPECT_EQ(sixth.parts[0].operations, std::vector<std::string>{"1"});
        EXPECT_EQ(sixth.parts[1].chains, (std::vector<std::string>{"C", "D"}));
        EXPECT_EQ(sixth.parts[1].operations, std::vector<std::string>{"2"});
        const std::string dimeric = source == "pdb" ? "DIMERIC" : "dimeric";
        EXPECT_EQ(assemblies[0].author_unit, dimeric);
        EXPECT_EQ(assemblies[0].software_unit, dimeric);
        EXPECT_TRUE(assemblies[2].author_unit.empty());
        EXPECT_EQ(assemblies[2].software_unit, source == "pdb" ? "DODECAMERIC" : "dodecameric");
    }
}

TEST(ListAssemblies, NoHeader) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    EXPECT_TRUE(io::list_assemblies(mol).empty());
}

TEST(ListAssemblies, SubAssembliesAreLeftOut) {
    // 2BUK has a complete icosahedral assembly, sub-assemblies of it, and the crystal asymmetric
    // unit by a product; its REMARK 350 lists the first only.
    OEChem::OEGraphMol mol;
    const std::string text = io::test::read_text_gz(fixture_path("2buk.cif.gz"));
    structure::to_oemol(read_cif_text(text), 0, mol);
    const std::vector<io::AssemblyInfo> assemblies = io::list_assemblies(mol);
    ASSERT_EQ(assemblies.size(), 1u);
    EXPECT_EQ(assemblies[0].id, "1");
    ASSERT_EQ(assemblies[0].parts.size(), 1u);
    EXPECT_EQ(assemblies[0].parts[0].operations.size(), 60u);
}

// --- expand_assembly
// ------------------------------------------------------------------------------

TEST(ExpandAssembly, OperatorProducts) {
    const std::string opers =
        oper_row("1", 0, {0, 0, 0}) + oper_row("2", 90, {0, 0, 0}) + oper_row("X0", 0, {10, 0, 0});
    OEChem::OEGraphMol mol;
    load_cif(assembly_cif({"A"}, opers, {{"(X0)(1,2)", "L1"}}), mol);
    const std::vector<io::AssemblyInfo> assemblies = io::list_assemblies(mol);
    ASSERT_EQ(assemblies.size(), 1u);
    ASSERT_EQ(assemblies[0].parts.size(), 1u);
    EXPECT_EQ(assemblies[0].parts[0].chains, std::vector<std::string>{"A"});
    EXPECT_EQ(assemblies[0].parts[0].operations, (std::vector<std::string>{"X0-1", "X0-2"}));

    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result);
    ASSERT_EQ(copies.size(), 2u);
    // No identity: the first copy keeps the name.
    EXPECT_EQ(copies[0].chain, "A");
    EXPECT_EQ(copies[0].operation, "X0-1");
    EXPECT_EQ(copies[1].chain, "A-2");
    EXPECT_EQ(copies[1].source, "A");
    EXPECT_EQ(copies[1].operation, "X0-2");
    // The right factor is applied first.
    expect_near(copies[1].transform.Apply({1, 0, 0}), {10, 1, 0});
    expect_near(position(result, "A-2", "N"), {10, 1, 0});
    expect_near(position(result, "A-2", "CA"), {10, 2, 0});
    expect_near(position(result, "A", "N"), {11, 0, 0});
    EXPECT_EQ(result.NumAtoms(), 2 * mol.NumAtoms());
}

TEST(ExpandAssembly, IdentityKeepsTheName) {
    const std::string opers = oper_row("1", 0, {0, 0, 0}) + oper_row("2", 90, {0, 0, 0});
    OEChem::OEGraphMol mol;
    load_cif(assembly_cif({"A"}, opers, {{"(2,1)", "L1"}}), mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result);
    ASSERT_EQ(copies.size(), 2u);
    EXPECT_EQ(copies[0].chain, "A-2");
    EXPECT_EQ(copies[0].operation, "2");
    EXPECT_EQ(copies[1].chain, "A");
    EXPECT_EQ(copies[1].operation, "1");
    expect_near(position(result, "A", "N"), {1, 0, 0});
    expect_near(position(result, "A-2", "N"), {0, 1, 0});
}

TEST(ExpandAssembly, TakenNameIsPassedOver) {
    const std::string opers = oper_row("1", 0, {0, 0, 0}) + oper_row("2", 90, {0, 0, 0});
    OEChem::OEGraphMol mol;
    load_cif(assembly_cif({"A", "A-2"}, opers, {{"(1,2)", "L1,L2"}}), mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result);
    EXPECT_EQ(copy_names(copies), (std::vector<std::string>{"A", "A-2", "A-3", "A-2-2"}));
    EXPECT_EQ(atom_chains(result), (Chains{"A", "A-2", "A-3", "A-2-2"}));
    EXPECT_EQ(copies[3].source, "A-2");
    expect_near(position(result, "A-3", "N"), {0, 1, 0});
}

TEST(ExpandAssembly, ChainRepeatedInParts) {
    const std::string opers = oper_row("1", 0, {0, 0, 0});
    OEChem::OEGraphMol mol;
    load_cif(assembly_cif({"A", "B"}, opers, {{"1", "L1"}, {"1", "L1,L2"}}), mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result);
    EXPECT_EQ(copy_names(copies), (std::vector<std::string>{"A", "B"}));
    EXPECT_EQ(result.NumAtoms(), mol.NumAtoms());
}

/// The number of bonds between atoms \p a of residue \p ra of chain \p ca and the like of \p b.
std::size_t bonds_between(const OEChem::OEMolBase& mol, const std::string& ca, int ra,
                          const std::string& cb, int rb) {
    std::size_t count = 0;
    const auto is = [](const OEChem::OEAtomBase* atom, const std::string& chain, int residue) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(atom);
        return r.GetExtChainID() == chain && r.GetResidueNumber() == residue &&
               name_of(*atom) == "SG";
    };
    for (OESystem::OEIter<const OEChem::OEBondBase> b = mol.GetBonds(); b; ++b) {
        const OEChem::OEAtomBase* x = b->GetBgn();
        const OEChem::OEAtomBase* y = b->GetEnd();
        if ((is(x, ca, ra) && is(y, cb, rb)) || (is(y, ca, ra) && is(x, cb, rb))) ++count;
    }
    return count;
}

TEST(ExpandAssembly, BondsBetweenChains) {
    for (const std::string source : {"pdb", "cif", "oechem"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load_insulin(source, mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "3");
        EXPECT_EQ(result.NumAtoms(), 3 * mol.NumAtoms());
        EXPECT_EQ(result.NumBonds(), 3 * mol.NumBonds());
        for (const std::string suffix : {"", "-2", "-3"})
            EXPECT_EQ(bonds_between(result, "A" + suffix, 7, "B" + suffix, 7), 1u) << suffix;
    }
}

/// An mmCIF block with \p count chains, A to Z and then a to z, and the assembly of all of them by
/// \p operations operators.
std::string many_chains(std::size_t count, int operations) {
    std::vector<std::string> chains;
    std::string asym_ids;
    for (std::size_t i = 0; i < count; ++i) {
        chains.emplace_back(1, static_cast<char>(i < 26 ? 'A' + i : 'a' + (i - 26)));
        asym_ids += (i == 0 ? "L" : ",L") + std::to_string(i + 1);
    }
    std::string opers;
    for (int i = 1; i <= operations; ++i)
        opers += oper_row(std::to_string(i), 360.0 * (i - 1) / operations, {0, 0, 0});
    return assembly_cif(chains, opers, {{"(1-" + std::to_string(operations) + ")", asym_ids}});
}

TEST(ExpandAssembly, ShortNamesRunOut) {
    OEChem::OEGraphMol enough;
    load_cif(many_chains(31, 2), enough);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies =
        io::expand_assembly(enough, result, "1", io::CopyNames::SHORT);
    ASSERT_EQ(copies.size(), 62u);
    Chains names;
    for (const io::ChainCopy& copy : copies) {
        EXPECT_EQ(copy.chain.size(), 1u) << copy.chain;
        names.insert(copy.chain);
    }
    EXPECT_EQ(names.size(), 62u);
    EXPECT_EQ(copies[0].chain, "A");
    EXPECT_EQ(copies[31].chain, "f"); // the first one that the chains of the molecule leave free

    OEChem::OEGraphMol too_many;
    load_cif(many_chains(21, 3), too_many);
    OEChem::OEGraphMol untouched;
    OEChem::OESmilesToMol(untouched, "CCO");
    const std::string message =
        message_of([&] { io::expand_assembly(too_many, untouched, "1", io::CopyNames::SHORT); });
    EXPECT_NE(message.find("62"), std::string::npos) << message;
    EXPECT_EQ(untouched.NumAtoms(), 3u);
}

TEST(ExpandAssembly, ShortNamesOfInsulin) {
    OEChem::OEGraphMol mol;
    load_insulin("pdb", mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies =
        io::expand_assembly(mol, result, "3", io::CopyNames::SHORT);
    EXPECT_EQ(copy_names(copies), (std::vector<std::string>{"A", "B", "C", "D", "E", "F", "G", "H",
                                                            "I", "J", "K", "L"}));
    EXPECT_EQ(copies[4].source, "A");
    EXPECT_EQ(copies[4].operation, "2");
}

TEST(ExpandAssembly, Refuses) {
    OEChem::OEGraphMol mol;
    load_insulin("pdb", mol);
    OEChem::OEGraphMol result;
    OEChem::OESmilesToMol(result, "CCO");
    const std::string unknown = message_of([&] { io::expand_assembly(mol, result, "9"); });
    EXPECT_NE(unknown.find("1, 2, 3, 4, 5, 6, 7"), std::string::npos) << unknown;
    EXPECT_EQ(result.NumAtoms(), 3u);

    OEChem::OEGraphMol bare;
    OEChem::OESmilesToMol(bare, "CCO");
    EXPECT_THROW(io::expand_assembly(bare, result), std::invalid_argument);

    const std::string opers = oper_row("1", 0, {0, 0, 0});
    OEChem::OEGraphMol undefined;
    load_cif(assembly_cif({"A"}, opers, {{"(1,5)", "L1"}}), undefined);
    const std::string operation = message_of([&] { io::expand_assembly(undefined, result); });
    EXPECT_NE(operation.find("'5'"), std::string::npos) << operation;

    OEChem::OEGraphMol without_chains(mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = without_chains.GetAtoms(); a; ++a) {
        const std::string chain = chain_of(*a);
        if (chain == "A" || chain == "B") without_chains.DeleteAtom(a);
    }
    EXPECT_THROW(io::expand_assembly(without_chains, result, "1"), std::invalid_argument);
    EXPECT_EQ(result.NumAtoms(), 3u);

    const std::string before = state_of(mol);
    EXPECT_THROW(io::expand_assembly(mol, mol, "1"), std::invalid_argument);
    EXPECT_EQ(state_of(mol), before);

    OEChem::OEMol multi(mol);
    EXPECT_THROW(io::expand_assembly(*multi.GetActive(), multi, "1"), std::invalid_argument);
    EXPECT_EQ(multi.NumAtoms(), mol.NumAtoms());
    EXPECT_THROW(io::expand_assembly(mol, result, "1", static_cast<io::CopyNames>(7)),
                 std::invalid_argument);
}

TEST(ExpandAssembly, InputDoesNotChange) {
    OEChem::OEGraphMol mol;
    load_insulin("cif", mol);
    const std::string before = state_of(mol);
    OEChem::OEGraphMol result;
    io::expand_assembly(mol, result, "3");
    EXPECT_EQ(state_of(mol), before);
}

// --- the header of the result
// ---------------------------------------------------------------------

std::size_t count_if_chain(const std::vector<structure::Helix>& helices, const std::string& c) {
    std::size_t n = 0;
    for (const structure::Helix& h : helices) n += h.begin.chain == c ? 1 : 0;
    return n;
}

void expect_assembly_three(const structure::Structure& s) {
    std::map<std::string, std::vector<std::string>> strands;
    std::map<std::string, std::vector<std::string>> sequences;
    for (const structure::Entity& e : s.entities) {
        strands[e.id] = e.strand_ids;
        sequences[e.id] = e.sequence;
    }
    EXPECT_EQ(strands["1"], (std::vector<std::string>{"A", "C", "A-2", "C-2", "A-3", "C-3"}));
    EXPECT_EQ(strands["2"], (std::vector<std::string>{"B", "D", "B-2", "D-2", "B-3", "D-3"}));
    EXPECT_EQ(sequences["1"].size(), 21u);
    EXPECT_EQ(sequences["2"].size(), 30u);
    EXPECT_EQ(s.helices.size(), 18u);
    for (const std::string chain : {"A", "A-2", "A-3", "C-3"})
        EXPECT_EQ(count_if_chain(s.helices, chain), 2u) << chain;
    std::set<int> serials;
    std::set<std::string> helix_ids;
    for (const structure::Helix& h : s.helices) {
        serials.insert(h.serial);
        helix_ids.insert(h.id);
    }
    EXPECT_EQ(serials.size(), 18u);
    EXPECT_EQ(helix_ids.size(), 18u);
    ASSERT_EQ(s.sheets.size(), 3u);
    std::set<std::string> sheet_ids;
    for (const structure::Sheet& sheet : s.sheets) sheet_ids.insert(sheet.id);
    EXPECT_EQ(sheet_ids.size(), 3u);
    std::size_t disulfides = 0;
    for (const structure::Connection& c : s.connections) {
        EXPECT_TRUE(c.p1.symmetry.empty() || c.p1.symmetry == "1555") << c.p1.symmetry;
        EXPECT_TRUE(c.p2.symmetry.empty() || c.p2.symmetry == "1555") << c.p2.symmetry;
        disulfides += c.type == "disulf" ? 1 : 0;
    }
    EXPECT_EQ(disulfides, 18u);
    EXPECT_TRUE(s.assemblies.empty());
    EXPECT_FALSE(s.crystal.has_cell);
    EXPECT_TRUE(s.crystal.ncs.empty());
    std::set<std::string> sites;
    for (const structure::Site& site : s.sites) sites.insert(site.id);
    EXPECT_EQ(sites.size(), s.sites.size());
    EXPECT_EQ(s.sites.size(), 24u);
}

TEST(ExpandAssembly, Header) {
    for (const std::string source : {"pdb", "cif", "oechem"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load_insulin(source, mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "3");
        EXPECT_FALSE(OEBio::OEHasCrystalSymmetry(result));
        EXPECT_TRUE(io::list_assemblies(result).empty());
        const structure::Structure s = structure::from_oemol(result);
        expect_assembly_three(s);
        // Label ids of copies.
        std::set<std::string> labels;
        for (const structure::Chain& c : s.models[0].chains) {
            for (const structure::Residue& r : c.residues) labels.insert(r.label_asym_id);
        }
        if (source != "pdb") {
            for (const std::string id : {"A", "A-2", "A-3", "E", "E-2", "E-3", "J-3"})
                EXPECT_EQ(labels.count(id), 1u) << id;
        }
    }
}

/// Each chain of \p s by the entity of its first residue and that entity's sequence.
std::map<std::string, std::pair<std::string, std::vector<std::string>>> chain_entities(
    const structure::Structure& s) {
    std::map<std::string, std::vector<std::string>> sequence_of;
    std::map<std::string, std::string> polymer_entity_of;
    for (const structure::Entity& e : s.entities) {
        sequence_of[e.id] = e.sequence;
        for (const std::string& strand : e.strand_ids) polymer_entity_of[strand] = e.id;
    }
    std::map<std::string, std::pair<std::string, std::vector<std::string>>> out;
    for (const structure::Chain& c : s.models[0].chains) {
        const auto entity = polymer_entity_of.find(c.auth_id);
        if (entity == polymer_entity_of.end()) continue;
        out[c.auth_id] = {entity->second, sequence_of[entity->second]};
    }
    return out;
}

TEST(ExpandAssembly, ReadAgain) {
    for (const std::string source : {"pdb", "cif", "oechem"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load_insulin(source, mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "3");
        const structure::Structure built = structure::from_oemol(result);
        const auto expected = chain_entities(built);
        ASSERT_EQ(expected.size(), 12u);
        for (const auto& [chain, entity] : expected)
            EXPECT_EQ(entity.second.size(), entity.first == "1" ? 21u : 30u) << chain;

        // As mmCIF.
        std::ostringstream text;
        structure::write_mmcif_block(built, text);
        const structure::Structure cif = read_cif_text(text.str());
        EXPECT_EQ(chain_entities(cif), expected);
        expect_assembly_three(cif);

        // Through a molecule.
        OEChem::OEGraphMol again;
        structure::to_oemol(cif, 0, again);
        EXPECT_EQ(again.NumAtoms(), result.NumAtoms());
        const structure::Structure molecule = structure::from_oemol(again);
        EXPECT_EQ(chain_entities(molecule), expected);
        expect_assembly_three(molecule);
    }
}

TEST(ExpandAssembly, ShortNamesSurvivePdb) {
    for (const std::string source : {"pdb", "cif"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load_insulin(source, mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "3", io::CopyNames::SHORT);
        const std::string text = oechem_text(result, OEChem::OEFormat::PDB);
        OEChem::oemolistream ifs;
        ifs.SetFormat(OEChem::OEFormat::PDB);
        ifs.openstring(text);
        OEChem::OEGraphMol again;
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, again));
        EXPECT_EQ(again.NumAtoms(), result.NumAtoms());
        EXPECT_EQ(atom_chains(again).size(), 12u);
        const structure::Structure s = structure::from_oemol(again);
        const auto entities = chain_entities(s);
        ASSERT_EQ(entities.size(), 12u);
        for (const auto& [chain, entity] : entities) {
            EXPECT_EQ(entity.second.size(), entity.first == "1" ? 21u : 30u) << chain;
        }
        std::size_t disulfides = 0;
        for (const structure::Connection& c : s.connections)
            disulfides += c.type == "disulf" ? 1 : 0;
        EXPECT_EQ(disulfides, 18u);
        EXPECT_EQ(s.helices.size(), 18u);
    }
}

TEST(ExpandAssembly, AnisotropicBFactorsTurn) {
    // 1A6M has ANISOU records; a rotation by 90 degrees about z swaps U11 and U22.
    OEChem::OEGraphMol mol;
    load_molecule("1A6M", mol);
    // An assembly of its own, written into a copy of the header.
    const structure::Structure s = structure::from_oemol(mol);
    structure::Structure edited = s;
    edited.assemblies.clear();
    structure::Assembly a;
    a.id = "1";
    structure::AssemblyGen gen;
    gen.chains = {"A"};
    gen.oper_ids = {1, 2};
    a.gens.push_back(gen);
    edited.assemblies.push_back(a);
    edited.operators.clear();
    structure::Operator identity;
    identity.id = 1;
    structure::Operator turn;
    turn.id = 2;
    turn.op.m[0][0] = 0;
    turn.op.m[0][1] = -1;
    turn.op.m[1][0] = 1;
    turn.op.m[1][1] = 0;
    edited.operators = {identity, turn};
    structure::write_header(edited, mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result);
    ASSERT_FALSE(copies.empty());
    std::size_t checked = 0;
    std::map<std::pair<std::string, int>, OEChem::OEAnisoUij> by_atom;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a2 = result.GetAtoms(); a2; ++a2) {
        OEChem::OEAnisoUij u;
        if (!OEChem::OEGetAnisou(u, a2)) continue;
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a2);
        const std::pair<std::string, int> key(
            std::string(a2->GetName()) + "/" + std::to_string(r.GetResidueNumber()),
            r.GetExtChainID() == "A" ? 0 : 1);
        by_atom[key] = u;
    }
    for (const auto& [key, u] : by_atom) {
        if (key.second != 0) continue;
        const auto turned = by_atom.find({key.first, 1});
        ASSERT_NE(turned, by_atom.end()) << key.first;
        EXPECT_EQ(turned->second.GetU11(), u.GetU22()) << key.first;
        EXPECT_EQ(turned->second.GetU22(), u.GetU11()) << key.first;
        EXPECT_EQ(turned->second.GetU33(), u.GetU33()) << key.first;
        EXPECT_EQ(turned->second.GetU12(), -u.GetU12()) << key.first;
        EXPECT_EQ(turned->second.GetU13(), -u.GetU23()) << key.first;
        EXPECT_EQ(turned->second.GetU23(), u.GetU13()) << key.first;
        ++checked;
    }
    EXPECT_GT(checked, 1000u);
}

TEST(ExpandAssembly, IdentityOnly) {
    // 1IGT has sugars and several entities, and an assembly of the identity alone.
    OEChem::OEGraphMol mol;
    load_molecule("1IGT", mol);
    const std::vector<io::AssemblyInfo> assemblies = io::list_assemblies(mol);
    ASSERT_FALSE(assemblies.empty());
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result, assemblies[0].id);
    EXPECT_EQ(result.NumAtoms(), mol.NumAtoms());
    EXPECT_EQ(result.NumBonds(), mol.NumBonds());
    for (const io::ChainCopy& copy : copies) EXPECT_EQ(copy.chain, copy.source);
    const structure::Structure before = structure::from_oemol(mol);
    const structure::Structure after = structure::from_oemol(result);
    ASSERT_EQ(after.entities.size(), before.entities.size());
    for (std::size_t i = 0; i < before.entities.size(); ++i) {
        EXPECT_EQ(after.entities[i].strand_ids, before.entities[i].strand_ids);
        EXPECT_EQ(after.entities[i].sequence, before.entities[i].sequence);
    }
    EXPECT_EQ(after.connections.size(), before.connections.size());
    EXPECT_EQ(after.helices.size(), before.helices.size());
    EXPECT_TRUE(after.assemblies.empty());
}

TEST(ExpandAssembly, ActiveConformer) {
    OEChem::OEGraphMol graph;
    load_insulin("pdb", graph);
    OEChem::OEMol mol(graph);
    const OEChem::OEMolBase& base = graph;
    OEChem::OEConfBase* moved = mol.NewConf(&base);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = moved->GetAtoms(); a; ++a) {
        std::array<float, 3> xyz{};
        moved->GetCoords(a, xyz.data());
        xyz[0] += 5.0F;
        moved->SetCoords(a, xyz.data());
    }
    mol.SetActive(moved);
    OEChem::OEGraphMol result;
    io::expand_assembly(mol, result, "1");
    Point expected = position(graph, "A", "CA");
    expected[0] += 5.0;
    expect_near(position(result, "A", "CA"), expected);
    EXPECT_EQ(io::list_assemblies(*moved).size(), 7u);
}

TEST(CopyChains, SugarsAndEntities) {
    // 1IGT: two heavy and two light chains, sugars on the heavy ones in chains of their own, and
    // waters. Its assembly is the identity only, so two operations are given here.
    OEChem::OEGraphMol mol;
    load_molecule("1IGT", mol);
    vallis::chem::geometry::RigidTransform turn;
    turn.rotation = {{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}}};
    turn.translation = {100, 0, 0};
    const std::vector<std::string> all = {"A", "B", "C", "D", "E", "F"};
    const std::vector<io::ChainApplication> applications = {
        {"1", vallis::chem::geometry::RigidTransform(), true, all}, {"2", turn, false, all}};
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies =
        io::copy_chains(mol, result, applications, io::CopyNames::NUMBERED);
    EXPECT_EQ(copy_names(copies), (std::vector<std::string>{"A", "B", "C", "D", "E", "F", "A-2",
                                                            "B-2", "C-2", "D-2", "E-2", "F-2"}));
    EXPECT_EQ(result.NumAtoms(), 2 * mol.NumAtoms());
    EXPECT_EQ(result.NumBonds(), 2 * mol.NumBonds());

    const structure::Structure source = structure::from_oemol(mol);
    const structure::Structure built = structure::from_oemol(result);
    std::ostringstream text;
    structure::write_mmcif_block(built, text);
    const structure::Structure cif = read_cif_text(text.str());
    OEChem::OEGraphMol again;
    structure::to_oemol(cif, 0, again);
    const structure::Structure molecule = structure::from_oemol(again);
    // Each residue keeps the type of its entity, and each copy of a chain the entity of its source.
    const auto residue_entities = [](const structure::Structure& s) {
        std::map<std::string, std::string> type_of;
        for (const structure::Entity& e : s.entities) type_of[e.id] = e.type;
        std::map<std::string, std::string> polymer_of;
        for (const structure::Entity& e : s.entities) {
            for (const std::string& strand : e.strand_ids) polymer_of[strand] = e.id;
        }
        std::map<std::string, std::string> out; // chain, number, name -> entity type and polymer
        for (const structure::Chain& c : s.models[0].chains) {
            for (const structure::Residue& r : c.residues) {
                out[c.auth_id + " " + std::to_string(r.seq_num) + " " + r.name] =
                    type_of[r.entity_id] + " " + polymer_of[c.auth_id];
            }
        }
        return out;
    };
    const auto before = residue_entities(source);
    for (const structure::Structure* s : {&built, &cif, &molecule}) {
        const auto after = residue_entities(*s);
        ASSERT_EQ(after.size(), 2 * before.size());
        for (const auto& [key, value] : before) {
            const std::size_t space = key.find(' ');
            const std::string copy = key.substr(0, space) + "-2" + key.substr(space);
            const auto first = after.find(key);
            const auto second = after.find(copy);
            ASSERT_NE(first, after.end()) << key;
            ASSERT_NE(second, after.end()) << copy;
            EXPECT_EQ(first->second, value) << key;
            EXPECT_EQ(second->second, value) << copy;
        }
        std::map<std::string, std::vector<std::string>> sequences;
        for (const structure::Entity& e : s->entities) {
            for (const std::string& strand : e.strand_ids) sequences[strand] = e.sequence;
        }
        for (const structure::Entity& e : source.entities) {
            for (const std::string& strand : e.strand_ids) {
                EXPECT_EQ(sequences[strand], e.sequence) << strand;
                EXPECT_EQ(sequences[strand + "-2"], e.sequence) << strand;
            }
        }
    }
    // The sugars' links are there for each copy.
    std::size_t source_links = 0;
    std::size_t links = 0;
    for (const structure::Connection& c : source.connections) source_links += c.type != "disulf";
    for (const structure::Connection& c : molecule.connections) links += c.type != "disulf";
    EXPECT_EQ(links, 2 * source_links);
}

// --- mmCIF ids and label ids of the copies
// ---------------------------------------------------------

std::string written_cif(const OEChem::OEMolBase& result) {
    std::ostringstream text;
    structure::write_mmcif_block(structure::from_oemol(result), text);
    return text.str();
}

gemmi::cif::Document parse_cif(const std::string& text) {
    return gemmi::cif::read_memory(text.data(), text.size(), "written");
}

/// Rows of \p category with the values of \p items, nulls as "?".
std::vector<std::vector<std::string>> cif_rows(gemmi::cif::Block& block,
                                               const std::string& category,
                                               const std::vector<std::string>& items) {
    std::vector<std::vector<std::string>> out;
    for (const auto row : block.find(category + ".", items)) {
        std::vector<std::string> values;
        values.reserve(items.size());
        for (std::size_t i = 0; i < items.size(); ++i) {
            const int column = static_cast<int>(i);
            values.push_back(gemmi::cif::is_null(row[column]) ? "?" : row.str(column));
        }
        out.push_back(std::move(values));
    }
    return out;
}

/// The keys that must be unique in their category.
const std::vector<std::pair<std::string, std::vector<std::string>>>& unique_keys() {
    static const std::vector<std::pair<std::string, std::vector<std::string>>> keys = {
        {"_struct_conf", {"id"}},
        {"_struct_conn", {"id"}},
        {"_struct_site", {"id"}},
        {"_struct_site_gen", {"id"}},
        {"_struct_ref_seq", {"align_id"}},
        {"_struct_ref_seq_dif", {"pdbx_ordinal"}},
        {"_pdbx_struct_mod_residue", {"id"}},
        {"_struct_mon_prot_cis", {"pdbx_id"}},
        {"_pdbx_unobs_or_zero_occ_residues", {"id"}},
        {"_pdbx_unobs_or_zero_occ_atoms", {"id"}},
        {"_struct_sheet", {"id"}},
        {"_struct_sheet_range", {"sheet_id", "id"}},
        {"_struct_sheet_order", {"sheet_id", "range_id_1", "range_id_2"}},
        {"_pdbx_struct_sheet_hbond", {"sheet_id", "range_id_1", "range_id_2"}},
        {"_struct_asym", {"id"}},
        {"_entity", {"id"}},
    };
    return keys;
}

void expect_unique_keys(gemmi::cif::Block& block) {
    for (const auto& [category, items] : unique_keys()) {
        std::set<std::vector<std::string>> seen;
        for (std::vector<std::string>& key : cif_rows(block, category, items)) {
            std::string shown;
            for (const std::string& value : key) shown += ' ' + value;
            EXPECT_TRUE(seen.insert(std::move(key)).second) << category << shown;
        }
    }
}

/// The items that hold a label asym id, each with the author chain beside it.
const std::vector<std::array<std::string, 3>>& label_items() {
    static const std::vector<std::array<std::string, 3>> items = {
        {"_struct_conf", "beg_label_asym_id", "beg_auth_asym_id"},
        {"_struct_conf", "end_label_asym_id", "end_auth_asym_id"},
        {"_struct_sheet_range", "beg_label_asym_id", "beg_auth_asym_id"},
        {"_struct_sheet_range", "end_label_asym_id", "end_auth_asym_id"},
        {"_pdbx_struct_sheet_hbond", "range_1_label_asym_id", "range_1_auth_asym_id"},
        {"_pdbx_struct_sheet_hbond", "range_2_label_asym_id", "range_2_auth_asym_id"},
        {"_struct_conn", "ptnr1_label_asym_id", "ptnr1_auth_asym_id"},
        {"_struct_conn", "ptnr2_label_asym_id", "ptnr2_auth_asym_id"},
        {"_struct_site_gen", "label_asym_id", "auth_asym_id"},
        {"_struct_mon_prot_cis", "label_asym_id", "auth_asym_id"},
        {"_struct_mon_prot_cis", "pdbx_label_asym_id_2", "pdbx_auth_asym_id_2"},
        {"_pdbx_struct_mod_residue", "label_asym_id", "auth_asym_id"},
        {"_pdbx_unobs_or_zero_occ_residues", "label_asym_id", "auth_asym_id"},
        {"_pdbx_unobs_or_zero_occ_atoms", "label_asym_id", "auth_asym_id"},
    };
    return items;
}

/// The label ids of the atoms of each author chain.
std::map<std::string, Chains> atom_labels(gemmi::cif::Block& block) {
    std::map<std::string, Chains> out;
    for (const auto& row : cif_rows(block, "_atom_site", {"auth_asym_id", "label_asym_id"}))
        out[row[0]].insert(row[1]);
    return out;
}

/// Checks that each label id of a kept item is one of the atoms of its author chain; returns how
/// many items of copies (author chains with a "-") it checked.
std::size_t expect_labels_of_atoms(gemmi::cif::Block& block) {
    const std::map<std::string, Chains> labels = atom_labels(block);
    std::size_t of_copies = 0;
    for (const auto& [category, label, auth] : label_items()) {
        for (const auto& row : cif_rows(block, category, {label, auth})) {
            const auto chain = labels.find(row[1]);
            if (row[0] == "?" || chain == labels.end()) continue;
            EXPECT_EQ(chain->second.count(row[0]), 1u)
                << category << '.' << label << ' ' << row[0] << " of chain " << row[1];
            of_copies += row[1].find('-') != std::string::npos ? 1 : 0;
        }
    }
    return of_copies;
}

TEST(ExpandAssembly, CopiesHaveTheirOwnMmcifIds) {
    struct Case {
        std::string source; // "cif" or "oechem" for 4INS, else an mmCIF fixture
        std::string id;
    };
    for (const Case& c : {Case{"cif", "3"}, Case{"oechem", "3"}, Case{"cif", "4"}, Case{"cif", "6"},
                          Case{"1a14.cif.gz", "1"}}) {
        SCOPED_TRACE(c.source + " assembly " + c.id);
        OEChem::OEGraphMol mol;
        if (c.source == "cif" || c.source == "oechem") {
            load_insulin(c.source, mol);
        } else {
            load_cif(structure::read_text_file(fixture_path(c.source)), mol);
        }
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, c.id);
        gemmi::cif::Document doc = parse_cif(written_cif(result));
        gemmi::cif::Block& block = doc.blocks.at(0);
        expect_unique_keys(block);
        const std::size_t checked = expect_labels_of_atoms(block);
        if (c.id != "6") EXPECT_GT(checked, 0u);
    }
}

TEST(ExpandAssembly, MmcifIdsOfInsulinAsWwpdb) {
    // wwPDB's file of assembly 3 numbers the helices HELX_P1 to HELX_P18 and gives the copies'
    // helices and strands the label ids of the copies.
    const std::string theirs_text =
        structure::read_text_file(fixture_path("4INS-assembly3.cif.gz"));
    gemmi::cif::Document theirs_doc = parse_cif(theirs_text);
    gemmi::cif::Block& theirs = theirs_doc.blocks.at(0);
    const std::vector<std::string> helix = {"id", "beg_auth_asym_id", "beg_label_asym_id",
                                            "end_label_asym_id"};
    const std::vector<std::string> strand = {"beg_auth_asym_id", "beg_label_asym_id",
                                             "end_label_asym_id"};
    const auto wanted_helices = cif_rows(theirs, "_struct_conf", helix);
    ASSERT_EQ(wanted_helices.size(), 18u);
    const auto strands = cif_rows(theirs, "_struct_sheet_range", strand);
    const std::set<std::vector<std::string>> wanted_strands(strands.begin(), strands.end());
    ASSERT_EQ(wanted_strands.size(), 6u);
    std::map<std::string, std::string> polymer_label; // author chain -> label id of its polymer
    for (const auto& row :
         cif_rows(theirs, "_atom_site", {"group_PDB", "auth_asym_id", "label_asym_id"})) {
        if (row[0] == "ATOM") polymer_label[row[1]] = row[2];
    }
    ASSERT_EQ(polymer_label.size(), 12u);

    for (const std::string source : {"cif", "oechem"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load_insulin(source, mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "3");
        gemmi::cif::Document doc = parse_cif(written_cif(result));
        gemmi::cif::Block& ours = doc.blocks.at(0);
        EXPECT_EQ(cif_rows(ours, "_struct_conf", helix), wanted_helices);
        const auto our_strands = cif_rows(ours, "_struct_sheet_range", strand);
        EXPECT_EQ(std::set<std::vector<std::string>>(our_strands.begin(), our_strands.end()),
                  wanted_strands);
        std::size_t disulfides = 0;
        for (const auto& row :
             cif_rows(ours, "_struct_conn",
                      {"conn_type_id", "ptnr1_auth_asym_id", "ptnr1_label_asym_id",
                       "ptnr2_auth_asym_id", "ptnr2_label_asym_id"})) {
            if (row[0] != "disulf") continue;
            ++disulfides;
            EXPECT_EQ(row[2], polymer_label[row[1]]) << row[1];
            EXPECT_EQ(row[4], polymer_label[row[3]]) << row[3];
        }
        EXPECT_EQ(disulfides, 18u);
    }
}

/// \p text, a wwPDB entry whose one assembly is made by operator 1 alone, with a second operator,
/// a translation by 60 along x, that the assembly applies to the same chains.
std::string with_second_operator(const std::string& text) {
    std::string out = text;
    const std::size_t opers = out.find("_pdbx_struct_oper_list.id");
    const std::size_t opers_end = out.find("\n#", opers);
    EXPECT_NE(opers_end, std::string::npos);
    out.replace(
        opers, opers_end + 3 - opers,
        oper_list(oper_row("1", 0.0, {0.0, 0.0, 0.0}) + oper_row("2", 0.0, {60.0, 0.0, 0.0})));
    const std::size_t gen = out.find("_pdbx_struct_assembly_gen.oper_expression");
    const std::size_t gen_end = out.find('\n', gen);
    EXPECT_NE(gen_end, std::string::npos);
    out.replace(gen, gen_end - gen, "_pdbx_struct_assembly_gen.oper_expression '1,2'");
    return out;
}

/// Checks that each row of `_struct_ref_seq_dif` names by its align_id a row of `_struct_ref_seq`
/// of its own chain. Returns, for each chain, the reference sequences (accession and first
/// position) of the alignments its rows name, and how many rows it has.
std::map<std::string, std::pair<std::set<std::vector<std::string>>, std::size_t>>
expect_own_alignments(gemmi::cif::Block& block) {
    std::map<std::string, std::vector<std::string>> alignments;
    for (const auto& row :
         cif_rows(block, "_struct_ref_seq",
                  {"align_id", "pdbx_strand_id", "pdbx_db_accession", "db_align_beg"})) {
        alignments[row[0]] = {row[1], row[2], row[3]};
    }
    std::map<std::string, std::pair<std::set<std::vector<std::string>>, std::size_t>> out;
    for (const auto& row :
         cif_rows(block, "_struct_ref_seq_dif", {"align_id", "pdbx_pdb_strand_id"})) {
        const auto alignment = alignments.find(row[0]);
        if (alignment == alignments.end()) {
            ADD_FAILURE() << "no alignment " << row[0] << " for a difference of " << row[1];
            continue;
        }
        EXPECT_EQ(alignment->second[0], row[1]) << "alignment " << row[0];
        auto& [references, count] = out[row[1]];
        references.insert({alignment->second[1], alignment->second[2]});
        ++count;
    }
    return out;
}

TEST(ExpandAssembly, DifferencesPointAtTheirOwnAlignment) {
    // 2rh1 has three alignments of chain A, and its differences name the first; the copy's
    // differences name the copy of that one, and read again they still do.
    for (const std::string name : {"2rh1.cif.gz", "3htb.cif.gz"}) {
        SCOPED_TRACE(name);
        OEChem::OEGraphMol mol;
        load_cif(with_second_operator(structure::read_text_file(fixture_path(name))), mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "1");
        const std::string text = written_cif(result);
        std::ostringstream again;
        structure::write_mmcif_block(read_cif_text(text), again);
        for (const std::string& written : {text, again.str()}) {
            gemmi::cif::Document doc = parse_cif(written);
            gemmi::cif::Block& block = doc.blocks.at(0);
            expect_unique_keys(block);
            const auto named = expect_own_alignments(block);
            ASSERT_EQ(named.count("A"), 1u);
            ASSERT_EQ(named.count("A-2"), 1u);
            EXPECT_EQ(named.at("A-2"), named.at("A"));
            EXPECT_GT(named.at("A").second, 0u);
        }
    }
}

// --- stereo and the data of atoms and bonds
// --------------------------------------------------------

/// A ligand in chain A, C1/C2=C3\[C4@@](O5)(N6)CL, with a cis bond C2=C3 and a centre C4 whose
/// chlorine is in chain B, so that copying chain A alone takes a neighbour from the centre. Every
/// bond has a type and an integer of its own.
void make_stereo_ligand(OEChem::OEGraphMol& mol) {
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "C/C=C\\[C@@](O)(N)Cl"));
    const std::vector<std::string> names = {"C1", "C2", "C3", "C4", "O5", "N6", "CL"};
    int i = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a, ++i) {
        const bool chlorine = a->GetAtomicNum() == OEChem::OEElemNo::Cl;
        OEChem::OEResidue residue;
        residue.SetName(chlorine ? "CL" : "LIG");
        residue.SetChainID(chlorine ? 'B' : 'A');
        residue.SetExtChainID(chlorine ? "B" : "A");
        residue.SetResidueNumber(chlorine ? 2 : 1);
        residue.SetHetAtom(true);
        residue.SetSerialNumber(i + 1);
        OEChem::OEAtomSetResidue(a, residue);
        a->SetName(names.at(static_cast<std::size_t>(i)).c_str());
        const std::array<float, 3> xyz = {static_cast<float>(i), static_cast<float>(i % 2),
                                          0.5F * static_cast<float>(i % 3)};
        mol.SetCoords(a, xyz.data());
    }
    mol.SetDimension(3);
    OEChem::OEFindRingAtomsAndBonds(mol);
    OEChem::OEPerceiveChiral(mol);
    for (OESystem::OEIter<OEChem::OEBondBase> b = mol.GetBonds(); b; ++b) {
        b->SetType("probe");
        b->SetIntData("probe", 7);
    }
}

OEChem::OEAtomBase* atom_named(const OEChem::OEMolBase& mol, const std::string& chain,
                               const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (chain_of(*a) == chain && name_of(*a) == name) return a;
    }
    ADD_FAILURE() << "no atom " << name << " in chain " << chain;
    return nullptr;
}

/// The stereo of the centre C4 of the ligand copy in \p chain seen from the atoms \p around, with
/// the chain of each, or 0 when it has none.
unsigned int centre_stereo(const OEChem::OEMolBase& mol, const std::string& chain,
                           const std::vector<std::pair<std::string, std::string>>& around) {
    OEChem::OEAtomBase* centre = atom_named(mol, chain, "C4");
    if (centre == nullptr || !centre->HasStereoSpecified(OEChem::OEAtomStereo::Tetrahedral))
        return 0;
    std::vector<OEChem::OEAtomBase*> neighbours;
    neighbours.reserve(around.size());
    for (const auto& [in, name] : around) neighbours.push_back(atom_named(mol, in, name));
    return centre->GetStereo(neighbours, OEChem::OEAtomStereo::Tetrahedral);
}

/// The stereo of the bond C2=C3 of the ligand copy in \p chain seen from C1 and C4, or 0 when it
/// has none.
unsigned int bond_stereo(const OEChem::OEMolBase& mol, const std::string& chain) {
    OEChem::OEAtomBase* c2 = atom_named(mol, chain, "C2");
    OEChem::OEAtomBase* c3 = atom_named(mol, chain, "C3");
    const OEChem::OEBondBase* bond = c2 != nullptr ? c2->GetBond(c3) : nullptr;
    if (bond == nullptr || !bond->HasStereoSpecified(OEChem::OEBondStereo::CisTrans)) return 0;
    return bond->GetStereo({atom_named(mol, chain, "C1"), atom_named(mol, chain, "C4")},
                           OEChem::OEBondStereo::CisTrans);
}

TEST(CopyChains, CopiesKeepStereoAndBondData) {
    OEChem::OEGraphMol mol;
    make_stereo_ligand(mol);
    const std::vector<std::pair<std::string, std::string>> heavy = {
        {"A", "C3"}, {"A", "O5"}, {"A", "N6"}};
    const unsigned int centre = centre_stereo(mol, "A", heavy);
    ASSERT_NE(centre, 0u);
    ASSERT_EQ(bond_stereo(mol, "A"), OEChem::OEBondStereo::Cis);
    vallis::chem::geometry::RigidTransform turn;
    turn.rotation = {{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}}};
    turn.translation = {20, 0, 0};
    const auto in = [](const std::string& chain,
                       std::vector<std::pair<std::string, std::string>> atoms) {
        for (auto& atom : atoms) atom.first = chain;
        return atoms;
    };

    // Both chains by two operations: every copy has the stereo of the source, seen from its own
    // neighbours, and the bonds keep their data and the flags OEChem perceived.
    OEChem::OEGraphMol result;
    io::copy_chains(mol, result,
                    {{"1", vallis::chem::geometry::RigidTransform(), true, {"A", "B"}},
                     {"2", turn, false, {"A", "B"}}},
                    io::CopyNames::NUMBERED);
    ASSERT_EQ(result.NumBonds(), 2 * mol.NumBonds());
    for (const std::string chain : {"A", "A-2"}) {
        SCOPED_TRACE(chain);
        const std::string mate = chain == "A" ? "B" : "B-2";
        EXPECT_EQ(bond_stereo(result, chain), OEChem::OEBondStereo::Cis);
        EXPECT_EQ(centre_stereo(result, chain, {{chain, "C3"}, {chain, "O5"}, {chain, "N6"}}),
                  centre);
        EXPECT_EQ(centre_stereo(result, chain, {{chain, "C3"}, {chain, "O5"}, {mate, "CL"}}),
                  centre_stereo(mol, "A", {{"A", "C3"}, {"A", "O5"}, {"B", "CL"}}));
    }
    std::map<std::string, std::pair<bool, bool>> flags; // bond by atom names -> in ring, chiral
    for (OESystem::OEIter<const OEChem::OEBondBase> b = mol.GetBonds(); b; ++b)
        flags[name_of(*b->GetBgn()) + name_of(*b->GetEnd())] = {b->IsInRing(), b->IsChiral()};
    for (OESystem::OEIter<const OEChem::OEBondBase> b = result.GetBonds(); b; ++b) {
        const std::string name = name_of(*b->GetBgn()) + name_of(*b->GetEnd());
        EXPECT_STREQ(b->GetType(), "probe") << name;
        EXPECT_EQ(b->GetIntData("probe"), 7) << name;
        EXPECT_EQ(std::make_pair(b->IsInRing(), b->IsChiral()), flags.at(name)) << name;
    }

    // Chain A alone: the centre keeps its stereo with the three neighbours it has left.
    OEChem::OEGraphMol alone;
    io::copy_chains(
        mol, alone,
        {{"1", vallis::chem::geometry::RigidTransform(), true, {"A"}}, {"2", turn, false, {"A"}}},
        io::CopyNames::NUMBERED);
    for (const std::string chain : {"A", "A-2"}) {
        SCOPED_TRACE(chain + " alone");
        EXPECT_EQ(centre_stereo(alone, chain, in(chain, heavy)), centre);
        EXPECT_EQ(bond_stereo(alone, chain), OEChem::OEBondStereo::Cis);
    }
}

// --- rows of categories kept whole
// -----------------------------------------------------------------

/// Rows of \p category as maps from item to value, nulls as "?".
std::vector<std::map<std::string, std::string>> cif_maps(gemmi::cif::Block& block,
                                                         const std::string& category) {
    std::vector<std::map<std::string, std::string>> out;
    gemmi::cif::Table table = block.find_mmcif_category(category + ".");
    std::vector<std::string> items;
    for (const std::string& tag : table.tags()) items.push_back(tag.substr(category.size() + 1));
    for (const std::vector<std::string>& row : cif_rows(block, category, items)) {
        std::map<std::string, std::string> values;
        for (std::size_t i = 0; i < items.size(); ++i) values[items[i]] = row[i];
        out.push_back(std::move(values));
    }
    return out;
}

/// Expects the values of \p item in \p rows to be different.
void expect_unique(const std::vector<std::map<std::string, std::string>>& rows,
                   const std::string& item) {
    std::set<std::string> seen;
    for (const auto& row : rows) EXPECT_TRUE(seen.insert(row.at(item)).second) << row.at(item);
}

TEST(ExpandAssembly, KeptRowsNamingChainsAreRepeated) {
    // 2rh1 with a second operator: its TLS groups, close contacts and modification features name
    // chain A and its label ids, so each is there for A and for A-2, with ids of its own. The TLS
    // parameters name no chain and are there once.
    OEChem::OEGraphMol mol;
    load_cif(with_second_operator(structure::read_text_file(fixture_path("2rh1.cif.gz"))), mol);
    OEChem::OEGraphMol result;
    io::expand_assembly(mol, result, "1");
    const std::string text = written_cif(result);
    std::ostringstream again;
    structure::write_mmcif_block(read_cif_text(text), again);
    for (const std::string& written : {text, again.str()}) {
        gemmi::cif::Document doc = parse_cif(written);
        gemmi::cif::Block& block = doc.blocks.at(0);
        const std::map<std::string, Chains> labels = atom_labels(block);
        const auto groups = cif_maps(block, "_pdbx_refine_tls_group");
        ASSERT_EQ(groups.size(), 10u);
        expect_unique(groups, "id");
        std::map<std::string, std::vector<std::string>> parameters; // chain -> refine_tls_id
        for (const auto& group : groups) {
            const std::string& chain = group.at("beg_auth_asym_id");
            EXPECT_EQ(group.at("end_auth_asym_id"), chain);
            EXPECT_EQ(labels.at(chain).count(group.at("beg_label_asym_id")), 1u) << chain;
            EXPECT_EQ(labels.at(chain).count(group.at("end_label_asym_id")), 1u) << chain;
            parameters[chain].push_back(group.at("refine_tls_id"));
        }
        ASSERT_EQ(parameters.size(), 2u);
        EXPECT_EQ(parameters.at("A-2"), parameters.at("A"));
        EXPECT_EQ(cif_maps(block, "_pdbx_refine_tls").size(), 3u);

        const auto contacts = cif_maps(block, "_pdbx_validate_close_contact");
        ASSERT_EQ(contacts.size(), 2u);
        expect_unique(contacts, "id");
        EXPECT_EQ((Chains{contacts[0].at("auth_asym_id_1"), contacts[1].at("auth_asym_id_1")}),
                  (Chains{"A", "A-2"}));
        const auto features = cif_maps(block, "_pdbx_modification_feature");
        ASSERT_EQ(features.size(), 8u);
        expect_unique(features, "ordinal");
        for (const auto& feature : features) {
            const std::string& chain = feature.at("modified_residue_auth_asym_id");
            EXPECT_EQ(labels.at(chain).count(feature.at("modified_residue_label_asym_id")), 1u)
                << chain;
        }
    }
}

TEST(ExpandAssembly, KeptRowsOfInsulin) {
    // The angles at the zinc ions of 4INS: those within the asymmetric unit are there for each of
    // the three operations of assembly 3, and those that reach a symmetry mate are left out, as
    // links to mates are.
    const std::string source_text = structure::read_text_file(fixture_path("4INS.cif"));
    gemmi::cif::Document source_doc = parse_cif(source_text);
    std::size_t within = 0;
    for (const auto& angle : cif_maps(source_doc.blocks.at(0), "_pdbx_struct_conn_angle")) {
        within += angle.at("ptnr1_symmetry") == "1_555" && angle.at("ptnr2_symmetry") == "1_555" &&
                  angle.at("ptnr3_symmetry") == "1_555";
    }
    ASSERT_GT(within, 0u);
    for (const std::string source : {"cif", "oechem"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        load_insulin(source, mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "3");
        gemmi::cif::Document doc = parse_cif(written_cif(result));
        const auto angles = cif_maps(doc.blocks.at(0), "_pdbx_struct_conn_angle");
        EXPECT_EQ(angles.size(), 3 * within);
        expect_unique(angles, "id");
        std::map<std::string, std::size_t> by_chain;
        for (const auto& angle : angles) {
            for (const char* partner : {"ptnr1", "ptnr2", "ptnr3"}) {
                EXPECT_EQ(angle.at(std::string(partner) + "_symmetry"), "1_555");
            }
            ++by_chain[angle.at("ptnr2_auth_asym_id")];
        }
        EXPECT_GT(by_chain["B"] + by_chain["D"], 0u);
        for (const std::string chain : {"B", "D"}) {
            EXPECT_EQ(by_chain[chain + "-2"], by_chain[chain]) << chain;
            EXPECT_EQ(by_chain[chain + "-3"], by_chain[chain]) << chain;
        }
    }
}

TEST(ExpandAssembly, KeptRowsNamingAtoms) {
    // Rows that name atoms by `_atom_site.id` get the ids of the copy's atoms; one that names a
    // symmetry mate is left out, those that name no chain are there once, and anisotropic factors,
    // which hold for the frame of the input, stay with the copy that does not move.
    const std::string opers = oper_row("1", 0, {0, 0, 0}) + oper_row("2", 0, {30, 0, 0});
    std::string text = assembly_cif({"A", "B"}, opers, {{"1,2", "L1,L2"}});
    text +=
        "loop_\n_geom_bond.atom_site_id_1\n_geom_bond.atom_site_auth_asym_id_1\n"
        "_geom_bond.atom_site_label_asym_id_1\n_geom_bond.atom_site_id_2\n"
        "_geom_bond.atom_site_auth_asym_id_2\n_geom_bond.atom_site_label_asym_id_2\n"
        "_geom_bond.site_symmetry_1\n_geom_bond.site_symmetry_2\n_geom_bond.dist\n"
        "1 A L1 2 A L1 1_555 1_555 1.46\n3 B L2 4 B L2 . . 1.47\n1 A L1 4 B L2 1_555 2_555 3.10\n"
        "#\n"
        "loop_\n_struct_site_keywords.site_id\n_struct_site_keywords.text\nAC1 'no chain'\n#\n"
        "_em_single_particle_entity.id 1\n_em_single_particle_entity.point_symmetry C2\n#\n"
        "loop_\n_atom_site_anisotrop.id\n_atom_site_anisotrop.type_symbol\n"
        "_atom_site_anisotrop.pdbx_auth_asym_id\n_atom_site_anisotrop.pdbx_label_asym_id\n"
        "_atom_site_anisotrop.U[1][1]\n2 C A L1 0.1\n#\n";
    OEChem::OEGraphMol mol;
    load_cif(text, mol);
    OEChem::OEGraphMol result;
    io::expand_assembly(mol, result, "1");
    gemmi::cif::Document doc = parse_cif(written_cif(result));
    gemmi::cif::Block& block = doc.blocks.at(0);
    std::map<std::string, std::string> atom_of; // _atom_site.id -> chain and name
    for (const auto& atom : cif_maps(block, "_atom_site"))
        atom_of[atom.at("id")] = atom.at("auth_asym_id") + " " + atom.at("auth_atom_id");
    std::set<std::vector<std::string>> bonds;
    for (const auto& bond : cif_maps(block, "_geom_bond")) {
        bonds.insert({atom_of[bond.at("atom_site_id_1")], atom_of[bond.at("atom_site_id_2")],
                      bond.at("atom_site_label_asym_id_1"), bond.at("dist")});
    }
    EXPECT_EQ(bonds, (std::set<std::vector<std::string>>{{"A N", "A CA", "L1", "1.46"},
                                                         {"B N", "B CA", "L2", "1.47"},
                                                         {"A-2 N", "A-2 CA", "L1-2", "1.46"},
                                                         {"B-2 N", "B-2 CA", "L2-2", "1.47"}}));
    EXPECT_EQ(cif_maps(block, "_struct_site_keywords").size(), 1u);
    // A symmetry of a row that names no chain is no mate.
    EXPECT_EQ(cif_maps(block, "_em_single_particle_entity").size(), 1u);
    const auto factors = cif_maps(block, "_atom_site_anisotrop");
    ASSERT_EQ(factors.size(), 1u);
    EXPECT_EQ(atom_of[factors[0].at("id")], "A CA");
}

// --- the order of the assemblies
// ------------------------------------------------------------------

/// \p text with its line that starts with \p first moved before the one that starts with
/// \p second, which comes before it.
std::string with_line_first(const std::string& text, const std::string& first,
                            const std::string& second) {
    const std::size_t at = text.find("\n" + second) + 1;
    const std::size_t from = text.find("\n" + first) + 1;
    EXPECT_LT(at, from);
    const std::size_t end = text.find('\n', from) + 1;
    std::string out = text;
    const std::string line = out.substr(from, end - from);
    out.erase(from, end - from);
    out.insert(at, line);
    return out;
}

/// 4INS.pdb with its BIOMOLECULE 2 before BIOMOLECULE 1.
std::string insulin_pdb_two_first() {
    const std::string text =
        structure::read_text_file(std::string(VALLIS_IO_TEST_DATA_DIR) + "/4INS.pdb");
    const std::size_t one = text.find("REMARK 350 BIOMOLECULE: 1 ");
    const std::size_t two = text.find("REMARK 350 BIOMOLECULE: 2 ");
    const std::size_t three = text.find("REMARK 350 BIOMOLECULE: 3 ");
    EXPECT_LT(one, two);
    EXPECT_LT(two, three);
    return text.substr(0, one) + text.substr(two, three - two) + text.substr(one, two - one) +
           text.substr(three);
}

/// 4INS.cif with the row of assembly 2 before that of assembly 1; with \p product, assembly 2 is
/// made by a product of operators, which REMARK 350 cannot express. Listing does not need X0
/// to be defined.
std::string insulin_cif_two_first(bool product) {
    std::string text = structure::read_text_file(fixture_path("4INS.cif"));
    text = with_line_first(text, "2 author_and_software_defined_assembly",
                           "1 author_and_software_defined_assembly");
    if (product) {
        const std::string row = "\n2 1     C,D,F,I,J";
        const std::size_t at = text.find(row);
        EXPECT_NE(at, std::string::npos);
        text.replace(at, row.size(), "\n2 '(X0)(1)' C,D,F,I,J");
    }
    return text;
}

std::vector<std::string> assembly_ids(const OEChem::OEMolBase& mol) {
    std::vector<std::string> out;
    for (const io::AssemblyInfo& a : io::list_assemblies(mol)) out.push_back(a.id);
    return out;
}

void read_with_oechem(const std::string& text, unsigned int format, OEChem::OEMolBase& mol) {
    OEChem::oemolistream ifs;
    ifs.SetFormat(format);
    ASSERT_TRUE(ifs.openstring(text));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
}

TEST(ListAssemblies, FileOrder) {
    const std::vector<std::string> two_first = {"2", "1", "3", "4", "5", "6", "7"};
    OEChem::OEGraphMol pdb;
    read_with_oechem(insulin_pdb_two_first(), OEChem::OEFormat::PDB, pdb);
    EXPECT_EQ(assembly_ids(pdb), two_first);
    for (const bool product : {false, true}) {
        SCOPED_TRACE(product ? "mixed" : "mmCIF");
        const std::string text = insulin_cif_two_first(product);
        OEChem::OEGraphMol read_by_oechem;
        read_with_oechem(text, OEChem::OEFormat::MMCIF, read_by_oechem);
        EXPECT_EQ(assembly_ids(read_by_oechem), two_first);
        OEChem::OEGraphMol converted;
        load_cif(text, converted);
        // The mmCIF reader of this library keeps an assembly that REMARK 350 cannot express apart
        // from the others, so the order of a file that mixes them is not known after it; the ids
        // are sorted then.
        const std::vector<std::string> sorted = {"1", "2", "3", "4", "5", "6", "7"};
        EXPECT_EQ(assembly_ids(converted), product ? sorted : two_first);
    }
}

// --- rows that name no chain, whatever the order of the generators
// --------------------------------

/// \p text with \p from, which it has once, replaced by \p to.
std::string with_replaced(const std::string& text, const std::string& from, const std::string& to) {
    const std::size_t at = text.find(from);
    EXPECT_NE(at, std::string::npos) << from;
    if (at == std::string::npos) return text;
    std::string out = text;
    out.replace(at, from.size(), to);
    return out;
}

/// The rows of \p category as a set, nulls as "?".
std::set<std::map<std::string, std::string>> cif_row_set(gemmi::cif::Block& block,
                                                         const std::string& category) {
    const auto rows = cif_maps(block, category);
    return {rows.begin(), rows.end()};
}

/// Reads \p text with OEChem's reader ("oechem") or with this library's.
void load_cif_with(const std::string& reader, const std::string& text, OEChem::OEMolBase& mol) {
    if (reader == "oechem") {
        read_with_oechem(text, OEChem::OEFormat::MMCIF, mol);
    } else {
        load_cif(text, mol);
    }
}

const std::vector<std::string>& entity_categories() {
    static const std::vector<std::string> categories = {
        "_pdbx_entity_nonpoly", "_pdbx_entity_branch", "_pdbx_entity_branch_descriptor",
        "_pdbx_entity_branch_list", "_pdbx_entity_branch_link"};
    return categories;
}

TEST(ExpandAssembly, ChainlessRowsOfEveryCopy) {
    // 1a14 with its assembly as two generators: operator 1 on the Fab (author H and L) and
    // operator 2 on the neuraminidase with its sugars and its calcium (author N and A). The rows
    // of the sugar and the ligand entities name no chain; they are written whichever generator
    // comes first, though the header of the Fab's copies has lost them.
    const std::string source_text = structure::read_text_file(fixture_path("1a14.cif.gz"));
    const std::string one =
        "_pdbx_struct_assembly_gen.assembly_id       1 \n"
        "_pdbx_struct_assembly_gen.oper_expression   1,2,3,4 \n"
        "_pdbx_struct_assembly_gen.asym_id_list      A,B,C,D,E,F,G,H \n";
    const std::string loop =
        "loop_\n_pdbx_struct_assembly_gen.assembly_id\n"
        "_pdbx_struct_assembly_gen.oper_expression\n"
        "_pdbx_struct_assembly_gen.asym_id_list\n";
    const std::string fab = "1 1 B,C\n";
    const std::string rest = "1 2 A,D,E,F,G,H\n";
    gemmi::cif::Document source_doc = parse_cif(source_text);
    for (const std::string& category : entity_categories())
        ASSERT_FALSE(cif_row_set(source_doc.blocks.at(0), category).empty()) << category;
    for (const std::string reader : {"cif", "oechem"}) {
        SCOPED_TRACE(reader);
        for (const std::string& gens : {fab + rest, rest + fab}) {
            SCOPED_TRACE(gens);
            OEChem::OEGraphMol mol;
            load_cif_with(reader, with_replaced(source_text, one, loop + gens), mol);
            OEChem::OEGraphMol result;
            ASSERT_EQ(io::expand_assembly(mol, result, "1").size(), 4u);
            gemmi::cif::Document doc = parse_cif(written_cif(result));
            for (const std::string& category : entity_categories()) {
                EXPECT_EQ(cif_row_set(doc.blocks.at(0), category),
                          cif_row_set(source_doc.blocks.at(0), category))
                    << category;
                EXPECT_EQ(cif_maps(doc.blocks.at(0), category).size(),
                          cif_maps(source_doc.blocks.at(0), category).size())
                    << category;
            }
        }
    }
}

TEST(ExpandAssembly, ChainlessRowsOfTheCopiesOnly) {
    // Insulin's chain A with its water by the identity and chain B with its zinc and water by a
    // crystal operator: the zinc's entity row, which only the moved copy has, is written, in
    // either order of the generators. With chain A alone no copy has the zinc, and its row is
    // left out, as remove_chains leaves it out.
    const std::string source_text = structure::read_text_file(fixture_path("4INS.cif"));
    const std::string one = "1 1     A,B,E,G,H           \n";
    const std::string a = "1 1 A,G\n";
    const std::string b = "1 2 B,E,H\n";
    using Rows = std::set<std::vector<std::string>>;
    for (const std::string reader : {"cif", "oechem"}) {
        SCOPED_TRACE(reader);
        for (const std::string& gens : {a + b, b + a, a}) {
            SCOPED_TRACE(gens);
            OEChem::OEGraphMol mol;
            load_cif_with(reader, with_replaced(source_text, one, gens), mol);
            OEChem::OEGraphMol result;
            const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result, "1");
            ASSERT_EQ(copies.size(), gens == a ? 1u : 2u);
            gemmi::cif::Document doc = parse_cif(written_cif(result));
            const auto rows =
                cif_rows(doc.blocks.at(0), "_pdbx_entity_nonpoly", {"entity_id", "comp_id"});
            EXPECT_EQ(rows.size(), gens == a ? 1u : 2u);
            EXPECT_EQ(Rows(rows.begin(), rows.end()),
                      gens == a ? (Rows{{"4", "HOH"}}) : (Rows{{"3", "ZN"}, {"4", "HOH"}}));
        }
    }
}

TEST(ExpandAssembly, ChainlessRowsAreThereOnce) {
    // A row that names no chain is there once also when every generator's copies keep it, and a
    // row without an entity is kept whichever copies there are.
    const std::string opers = oper_row("1", 0, {0, 0, 0}) + oper_row("2", 0, {30, 0, 0});
    const std::string kept =
        "loop_\n_pdbx_entity_nonpoly.entity_id\n_pdbx_entity_nonpoly.name\n"
        "_pdbx_entity_nonpoly.comp_id\n1 glycine GLY\n1 glycine GLY\n#\n"
        "loop_\n_struct_site_keywords.site_id\n_struct_site_keywords.text\nAC1 'no chain'\n#\n";
    using Gens = std::vector<std::pair<std::string, std::string>>;
    for (const Gens& gens : {Gens{{"1", "L1"}, {"2", "L2"}}, Gens{{"2", "L2"}, {"1", "L1"}},
                             Gens{{"1,2", "L1,L2"}}, Gens{{"2,1", "L1"}, {"2", "L1,L2"}}}) {
        SCOPED_TRACE(gens.front().first + " " + gens.front().second);
        OEChem::OEGraphMol mol;
        load_cif(assembly_cif({"A", "B"}, opers, gens) + kept, mol);
        OEChem::OEGraphMol result;
        io::expand_assembly(mol, result, "1");
        gemmi::cif::Document doc = parse_cif(written_cif(result));
        // The two rows of the input are the same; both stay, and no copy adds a third.
        EXPECT_EQ(cif_maps(doc.blocks.at(0), "_pdbx_entity_nonpoly").size(), 2u);
        EXPECT_EQ(cif_maps(doc.blocks.at(0), "_struct_site_keywords").size(), 1u);
    }
}

TEST(ExpandAssembly, MovedCopyBeforeTheUnmovedOne) {
    // 1aho has a disulfide with two alternate locations, which SSBOND lists once. With the moved
    // copy first, the records of the unmoved one are still numbered as the result's mmCIF rows
    // count them, so the header is read from the result as it was made: the links of both copies
    // and the authors as the file spells them.
    const std::string source_text = structure::read_text_file(fixture_path("1aho.cif.gz"));
    gemmi::cif::Document source_doc = parse_cif(source_text);
    const auto authors = cif_row_set(source_doc.blocks.at(0), "_audit_author");
    const std::size_t links = cif_maps(source_doc.blocks.at(0), "_struct_conn").size();
    ASSERT_EQ(links, 5u);
    for (const std::string expression : {"'1,2'", "'2,1'"}) {
        SCOPED_TRACE(expression);
        OEChem::OEGraphMol mol;
        load_cif(with_replaced(with_second_operator(source_text), "'1,2'", expression), mol);
        OEChem::OEGraphMol result;
        const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result, "1");
        ASSERT_EQ(copies.size(), 2u);
        EXPECT_EQ(copies[0].chain, expression == "'1,2'" ? "A" : "A-2");
        gemmi::cif::Document doc = parse_cif(written_cif(result));
        gemmi::cif::Block& block = doc.blocks.at(0);
        std::map<std::string, std::size_t> by_chain;
        for (const auto& link : cif_maps(block, "_struct_conn")) {
            EXPECT_EQ(link.at("ptnr2_auth_asym_id"), link.at("ptnr1_auth_asym_id"));
            ++by_chain[link.at("ptnr1_auth_asym_id")];
        }
        EXPECT_EQ(by_chain, (std::map<std::string, std::size_t>{{"A", links}, {"A-2", links}}));
        EXPECT_EQ(cif_row_set(block, "_audit_author"), authors);
    }
}

TEST(ExpandAssembly, MoleculeCountsOfEveryCopy) {
    // The number of molecules of an entity counts those of every copy, also when the first
    // generator copies only some of the entity's chains: insulin's chain A with its 31 waters and
    // chain B with its zinc and its 49 waters, by one operator each or with a second copy of A.
    const std::string source_text = structure::read_text_file(fixture_path("4INS.cif"));
    const std::string one = "1 1     A,B,E,G,H           \n";
    const std::string a = "1 1 A,G\n";
    const std::string b = "1 2 B,E,H\n";
    const std::string both = "1 2 A,B,E,G,H\n";
    using Counts = std::map<std::string, std::string>;
    const std::vector<std::pair<std::string, Counts>> cases = {
        {a + b, {{"1", "1"}, {"2", "1"}, {"3", "1"}, {"4", "80"}}},
        {b + a, {{"1", "1"}, {"2", "1"}, {"3", "1"}, {"4", "80"}}},
        {a + both, {{"1", "2"}, {"2", "1"}, {"3", "1"}, {"4", "111"}}},
        {both + a, {{"1", "2"}, {"2", "1"}, {"3", "1"}, {"4", "111"}}},
    };
    for (const std::string reader : {"cif", "oechem"}) {
        SCOPED_TRACE(reader);
        for (const auto& [gens, expected] : cases) {
            SCOPED_TRACE(gens);
            OEChem::OEGraphMol mol;
            load_cif_with(reader, with_replaced(source_text, one, gens), mol);
            OEChem::OEGraphMol result;
            io::expand_assembly(mol, result, "1");
            gemmi::cif::Document doc = parse_cif(written_cif(result));
            Counts counts;
            for (const auto& entity : cif_maps(doc.blocks.at(0), "_entity"))
                counts[entity.at("id")] = entity.at("pdbx_number_of_molecules");
            EXPECT_EQ(counts, expected);
        }
    }
}

// --- the schemes of copies of a molecule read from a PDB file
// --------------------------------------

/// \p text, a PDB file, with a translation by 60 along x as operator 9 of its biomolecule 1,
/// before the operators of the first group of chains or after them.
std::string with_translation(const std::string& text, bool before) {
    std::string added;
    for (int k = 1; k <= 3; ++k) {
        const auto one = [k](int axis) { return k == axis ? "1.000000" : "0.000000"; };
        added += "REMARK 350   BIOMT" + std::to_string(k) + "   9  " + one(1) + "  " + one(2) +
                 "  " + one(3) + (k == 1 ? "       60.00000" : "        0.00000") +
                 "            \n";
    }
    const std::size_t biomolecule = text.find("REMARK 350 BIOMOLECULE: 1");
    std::size_t at = text.find("REMARK 350   BIOMT1", biomolecule);
    EXPECT_NE(at, std::string::npos);
    if (at == std::string::npos) return text;
    const std::string biomt = "REMARK 350   BIOMT";
    while (!before && text.compare(at, biomt.size(), biomt) == 0) at = text.find('\n', at) + 1;
    return text.substr(0, at) + added + text.substr(at);
}

/// Checks that each row of a scheme names, as its strand, the author chain of the atoms that have
/// the row's label id. Returns how many rows of the sequence scheme are of copies (author chains
/// with a "-").
std::size_t expect_strands_of_atoms(gemmi::cif::Block& block) {
    std::map<std::string, Chains> chains; // label id -> author chains of its atoms
    for (const auto& row : cif_rows(block, "_atom_site", {"label_asym_id", "auth_asym_id"}))
        chains[row[0]].insert(row[1]);
    std::size_t of_copies = 0;
    const std::vector<std::array<std::string, 2>> schemes = {
        {"_pdbx_poly_seq_scheme", "pdb_strand_id"},
        {"_pdbx_nonpoly_scheme", "pdb_strand_id"},
        {"_pdbx_branch_scheme", "pdb_asym_id"},
    };
    for (const auto& [category, strand] : schemes) {
        std::size_t wrong = 0;
        std::string first;
        for (const auto& row : cif_rows(block, category, {"asym_id", strand})) {
            if (row[1] == "?") continue;
            const auto atoms = chains.find(row[0]);
            if (atoms == chains.end() || atoms->second != Chains{row[1]}) {
                if (wrong++ == 0) first = row[0] + " with strand " + row[1];
                continue;
            }
            if (category == "_pdbx_poly_seq_scheme" && row[1].find('-') != std::string::npos)
                ++of_copies;
        }
        EXPECT_EQ(wrong, 0u) << category << ": the first is " << first;
    }
    return of_copies;
}

/// Expects the schemes of \p result to name the chains of its atoms, as written and after the
/// text is read and written again. \p copy_rows is the number of rows of the sequence scheme
/// that copies have.
void expect_strands_written_and_read_again(const OEChem::OEMolBase& result, std::size_t copy_rows) {
    const std::string written = written_cif(result);
    gemmi::cif::Document doc = parse_cif(written);
    {
        SCOPED_TRACE("written");
        EXPECT_EQ(expect_strands_of_atoms(doc.blocks.at(0)), copy_rows);
    }
    std::ostringstream again;
    structure::write_mmcif_block(read_cif_text(written), again);
    gemmi::cif::Document read = parse_cif(again.str());
    SCOPED_TRACE("read and written again");
    EXPECT_EQ(expect_strands_of_atoms(read.blocks.at(0)), copy_rows);
    // Through a molecule too, which is how a caller reads the file.
    OEChem::OEGraphMol mol;
    structure::to_oemol(read_cif_text(written), 0, mol);
    gemmi::cif::Document converted = parse_cif(written_cif(mol));
    EXPECT_EQ(expect_strands_of_atoms(converted.blocks.at(0)), copy_rows);
}

TEST(ExpandAssembly, StrandsOfCopiesOfPdbMolecule) {
    // A molecule read from a PDB file has no label ids on its atoms; the reader derives them from
    // the order of the chains. The header of the result has the label ids of that order, also
    // with the moved copy first: every row of a scheme then names the chain of its own atoms,
    // whichever operator comes first.
    const std::vector<std::pair<std::string, std::size_t>> files = {
        {fixture_path("1crn.pdb.gz"), 46}, // residues of the one moved copy
        {std::string(VALLIS_IO_TEST_DATA_DIR) + "/4INS.pdb", 51},
    };
    for (const auto& [path, copy_rows] : files) {
        SCOPED_TRACE(path);
        const std::string text = structure::read_text_file(path);
        for (const bool before : {false, true}) {
            SCOPED_TRACE(before ? "moved copy first" : "unmoved copy first");
            OEChem::OEGraphMol mol;
            read_with_oechem(with_translation(text, before), OEChem::OEFormat::PDB, mol);
            OEChem::OEGraphMol result;
            const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result, "1");
            ASSERT_FALSE(copies.empty());
            EXPECT_EQ(copies.front().operation, before ? "9" : "1");
            EXPECT_EQ(copies.front().chain, before ? "A-2" : "A");
            expect_strands_written_and_read_again(result, copy_rows);
        }
    }
}

TEST(ExpandAssembly, StrandsOfCopiesOfMmcifMolecule) {
    // The same for mmCIF input, whose atoms have label ids: 1crn by '1,2' and '2,1', and insulin's
    // assembly 5 with the identity first and second.
    const std::string crambin =
        with_second_operator(structure::read_text_file(fixture_path("1crn.cif.gz")));
    const std::string insulin = structure::read_text_file(fixture_path("4INS.cif"));
    const std::string five = "5 1,2,3 A,B,E,G,H";
    const std::vector<std::array<std::string, 3>> cases = {
        {crambin, "1", "46"},
        {with_replaced(crambin, "'1,2'", "'2,1'"), "1", "46"},
        {insulin, "5", "102"},
        {with_replaced(insulin, five, "5 2,1,3 A,B,E,G,H"), "5", "102"},
    };
    for (const std::string reader : {"cif", "oechem"}) {
        SCOPED_TRACE(reader);
        for (std::size_t i = 0; i < cases.size(); ++i) {
            SCOPED_TRACE(i);
            OEChem::OEGraphMol mol;
            load_cif_with(reader, cases[i][0], mol);
            OEChem::OEGraphMol result;
            io::expand_assembly(mol, result, cases[i][1]);
            expect_strands_written_and_read_again(
                result, static_cast<std::size_t>(std::stoul(cases[i][2])));
        }
    }
}

// --- annotation of copies of a molecule read from a PDB file
// ---------------------------------------

/// What annotate_from_header says of one chain, with the chain's name left out.
struct ChainAnnotation {
    /// Of each sequence map: the reference, the construct, and for each position the residue
    /// ("-" when unobserved) and whether it is of an expression tag.
    std::vector<std::string> maps;
    /// Of each missing-residue annotation: the reference ranges, as "begin-end".
    std::vector<std::string> missing;

    bool operator==(const ChainAnnotation& other) const {
        return maps == other.maps && missing == other.missing;
    }
};

std::map<std::string, ChainAnnotation> annotated(const OEChem::OEMolBase& mol) {
    namespace annotation = vallis::chem::annotation;
    annotation::AnnotationSet set;
    annotation::annotate_from_header(mol, set);
    std::map<std::string, ChainAnnotation> out;
    for (const annotation::SequenceMap& map : set.SequenceMaps()) {
        std::string text = map.GetReferenceId() + " " + map.ConstructSequence();
        for (const annotation::ConstructResidue& residue : map.GetResidues()) {
            text += residue.expression_tag ? " tag:" : " ";
            text += !residue.observed ? "-"
                                      : residue.key.name + std::to_string(residue.key.number) +
                                            residue.key.insertion_code;
        }
        out[map.GetChain()].maps.push_back(std::move(text));
    }
    for (const annotation::Annotation& missing :
         set.OfKind(annotation::KIND_MISSING, annotation::MISSING_RESIDUES)) {
        std::string chain;
        std::string ranges;
        for (const annotation::Target& target : missing.GetTargets()) {
            if (target.form == annotation::TargetForm::ATOM) chain = target.atom.residue.chain;
            if (target.form == annotation::TargetForm::REFERENCE_RANGE) {
                chain = target.chain.empty() ? chain : target.chain;
                ranges += target.reference_id + ":" + std::to_string(target.begin) + "-" +
                          std::to_string(target.end) + " ";
            }
        }
        out[chain].missing.push_back(std::move(ranges));
    }
    return out;
}

TEST(ExpandAssembly, CopiesOfPdbMoleculeAnnotateLikeTheirSources) {
    // The label_seq_id of a molecule read from a PDB file is derived, and annotation places the
    // residues by alignment instead: ASP 29 of 2rh1 is position 36 of its construct, after the
    // expression tag, though the derived id is 1. The atoms of the copies carry no label ids
    // either, so what is read from the result is derived too, and a copy is annotated as its
    // source is, whichever operator comes first. 1bna, a nucleic acid, gets no map.
    const std::vector<std::pair<std::string, std::size_t>> files = {
        {fixture_path("2rh1.pdb.gz"), 1},
        {std::string(VALLIS_IO_TEST_DATA_DIR) + "/4INS.pdb", 4},
        {fixture_path("1bna.pdb.gz"), 0},
    };
    for (const auto& [path, mapped] : files) {
        SCOPED_TRACE(path);
        const std::string text = structure::read_text_file(path);
        for (const bool before : {false, true}) {
            SCOPED_TRACE(before ? "moved copy first" : "unmoved copy first");
            OEChem::OEGraphMol mol;
            read_with_oechem(with_translation(text, before), OEChem::OEFormat::PDB, mol);
            OEChem::OEGraphMol result;
            const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result, "1");
            ASSERT_FALSE(copies.empty());
            EXPECT_EQ(copies.front().operation, before ? "9" : "1");
            std::size_t labelled = 0;
            for (OESystem::OEIter<OEChem::OEAtomBase> a = result.GetAtoms(); a; ++a) {
                const std::string entity = OEChem::OEAtomGetResidue(a).GetEntityID();
                if (entity.find_first_not_of(' ') != std::string::npos) ++labelled;
            }
            EXPECT_EQ(labelled, 0u);
            EXPECT_FALSE(structure::from_oemol(result).meta.labels_derived.empty());

            const std::map<std::string, ChainAnnotation> of_source = annotated(mol);
            std::size_t with_map = 0;
            for (const auto& [chain, found] : of_source) with_map += found.maps.empty() ? 0 : 1;
            EXPECT_EQ(with_map, mapped);
            if (path.find("2rh1") != std::string::npos) {
                ASSERT_EQ(of_source.at("A").maps.size(), 1u);
                EXPECT_NE(of_source.at("A").maps[0].find(" tag:- - "), std::string::npos);
                EXPECT_NE(of_source.at("A").maps[0].find(" - ASP29  GLU30 "), std::string::npos);
                EXPECT_EQ(of_source.at("A").missing.front(), "entity:1:1-35 ");
            }
            // Through the mmCIF text too, which is how a caller reads the file.
            OEChem::OEGraphMol read;
            structure::to_oemol(read_cif_text(written_cif(result)), 0, read);
            for (const OEChem::OEMolBase* expansion : {&result.SCMol(), &read.SCMol()}) {
                SCOPED_TRACE(expansion == &result.SCMol() ? "the result" : "read again");
                const std::map<std::string, ChainAnnotation> of_copies = annotated(*expansion);
                std::size_t compared = 0;
                for (const io::ChainCopy& copy : copies) {
                    SCOPED_TRACE(copy.chain);
                    const auto source = of_source.find(copy.source);
                    const auto found = of_copies.find(copy.chain);
                    EXPECT_EQ(source == of_source.end(), found == of_copies.end());
                    if (source == of_source.end() || found == of_copies.end()) continue;
                    EXPECT_EQ(found->second.maps, source->second.maps);
                    EXPECT_EQ(found->second.missing, source->second.missing);
                    ++compared;
                }
                EXPECT_EQ(compared, of_copies.size());
            }
        }
    }
}

// --- operator expressions beyond the operators of the file
// ---------------------------------------

/// 4INS.cif, which defines operators 1 to 3, with assembly 2 made by \p expression.
std::string insulin_cif_with_expression(const std::string& expression) {
    return with_replaced(structure::read_text_file(fixture_path("4INS.cif")), "\n2 1     C,D,F,I,J",
                         "\n2 '" + expression + "' C,D,F,I,J");
}

/// That list_assemblies and expand_assembly refuse \p mol, whatever the assembly asked for, with
/// a message that names assembly \p id, \p expression and \p reason.
void expect_refused(const OEChem::OEMolBase& mol, const std::string& id,
                    const std::string& expression, const std::string& reason) {
    const std::string listed = message_of([&mol] { io::list_assemblies(mol); });
    ASSERT_FALSE(listed.empty());
    for (const std::string& part : {std::string("io: list_assemblies"), "assembly '" + id + "'",
                                    "'" + expression + "'", reason}) {
        EXPECT_NE(listed.find(part), std::string::npos) << listed;
    }
    for (const std::string& asked : {id, std::string("1")}) {
        OEChem::OEGraphMol result;
        OEChem::OESmilesToMol(result, "CCO");
        const std::string expanded =
            message_of([&mol, &result, &asked] { io::expand_assembly(mol, result, asked); });
        for (const std::string& part : {std::string("io: expand_assembly"), "assembly '" + id + "'",
                                        "'" + expression + "'", reason}) {
            EXPECT_NE(expanded.find(part), std::string::npos) << expanded;
        }
        EXPECT_EQ(result.NumAtoms(), 3u);
    }
}

TEST(ListAssemblies, RangeBeyondTheOperatorsIsRefused) {
    // Each integer of a range would be an operation: a range can name only operators the file
    // defines, and one longer than their number is refused before it is spelled out. OEChem's
    // mmCIF reader spells out a range itself, before this library sees the molecule, so the huge
    // one is read by this library's reader only.
    for (const std::string expression : {"(1-999999999)", "(1-400)(1-400)", "1,2,1-4"}) {
        SCOPED_TRACE(expression);
        for (const std::string reader : {"cif", "oechem"}) {
            if (reader == "oechem" && expression == "(1-999999999)") continue;
            SCOPED_TRACE(reader);
            OEChem::OEGraphMol mol;
            load_cif_with(reader, insulin_cif_with_expression(expression), mol);
            expect_refused(mol, "2", expression, "the file defines 3");
        }
    }
}

TEST(ListAssemblies, TooManyOperationsAreRefused) {
    // Ranges within the operators, but a product of more than 100000 operations; also one whose
    // count does not fit a number.
    for (const int factors : {11, 64}) {
        std::string expression;
        for (int i = 0; i < factors; ++i) expression += "(1-3)";
        SCOPED_TRACE(expression);
        for (const std::string reader : {"cif", "oechem"}) {
            SCOPED_TRACE(reader);
            OEChem::OEGraphMol mol;
            load_cif_with(reader, insulin_cif_with_expression(expression), mol);
            expect_refused(mol, "2", expression, "more than 100000 operations");
        }
    }
}

TEST(ListAssemblies, OperationsUpToTheLimit) {
    std::string opers;
    for (int i = 1; i <= 400; ++i) opers += oper_row(std::to_string(i), i, {0, 0, 0});
    OEChem::OEGraphMol at_limit;
    load_cif(assembly_cif({"A"}, opers, {{"(1-400)(1-250)", "L1"}}), at_limit);
    const std::vector<io::AssemblyInfo> assemblies = io::list_assemblies(at_limit);
    ASSERT_EQ(assemblies.size(), 1u);
    ASSERT_EQ(assemblies[0].parts.size(), 1u);
    ASSERT_EQ(assemblies[0].parts[0].operations.size(), 100000u);
    EXPECT_EQ(assemblies[0].parts[0].operations.front(), "1-1");
    EXPECT_EQ(assemblies[0].parts[0].operations.back(), "400-250");
    for (const std::string expression : {"(1-400)(1-251)", "(1-400)(1-400)"}) {
        SCOPED_TRACE(expression);
        OEChem::OEGraphMol beyond;
        load_cif(assembly_cif({"A"}, opers, {{expression, "L1"}}), beyond);
        expect_refused(beyond, "1", expression, "more than 100000 operations");
    }
}

TEST(ExpandAssembly, ProductOfRanges) {
    const std::string opers = oper_row("1", 0, {0, 0, 0}) + oper_row("2", 90, {0, 0, 0}) +
                              oper_row("3", 0, {10, 0, 0}) + oper_row("4", 0, {0, 10, 0});
    OEChem::OEGraphMol mol;
    load_cif(assembly_cif({"A"}, opers, {{"(1-2)(3-4)", "L1"}}), mol);
    const std::vector<std::string> operations = {"1-3", "1-4", "2-3", "2-4"};
    EXPECT_EQ(io::list_assemblies(mol).at(0).parts.at(0).operations, operations);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::expand_assembly(mol, result);
    ASSERT_EQ(copies.size(), 4u);
    for (std::size_t i = 0; i < copies.size(); ++i) EXPECT_EQ(copies[i].operation, operations[i]);
    // 2-4: operator 4 first, then the rotation of 2.
    expect_near(copies[3].transform.Apply({1, 0, 0}), {-10, 1, 0});
    EXPECT_EQ(result.NumAtoms(), 4 * mol.NumAtoms());
}

} // namespace
