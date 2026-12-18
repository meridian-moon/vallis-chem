/// \file test_cif_table.cpp
/// \brief Table and find_table: category lookup and typed cell access.

#include <gtest/gtest.h>

#include <optional>
#include <sstream>
#include <string>

#include "../../../../src/io/structure/cif_table.h"
#include "gemmi/cif.hpp"
#include "vallis/chem/io/structure/mmcif.h"

using namespace vallis::chem::io::structure;

namespace {

gemmi::cif::Document parse(const std::string& text) {
    return gemmi::cif::read_memory(text.data(), text.size(), "t");
}

} // namespace

TEST(CifTable, FindTableMatchesTagsWhateverTheirCase) {
    const gemmi::cif::Document doc =
        parse("data_t\n_Struct.Title 'A'\n_STRUCT.pdbx_Descriptor B\n");
    const Table t = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(t.category, "_struct");
    EXPECT_EQ(t.Rows(), 1u);
    EXPECT_EQ(t.columns.size(), 2u);
    EXPECT_EQ(t.columns.count("title"), 1u);
    EXPECT_EQ(t.columns.count("pdbx_descriptor"), 1u);
    EXPECT_EQ(t.Str(0, "title", ""), "A");
    EXPECT_EQ(t.Str(0, "pdbx_descriptor", ""), "B");
    // An upper-case category name finds the same columns.
    EXPECT_EQ(find_table(doc.blocks.at(0), "_STRUCT").columns.size(), 2u);
}

TEST(CifTable, FindTableLeavesALongerCategoryAlone) {
    const gemmi::cif::Document doc = parse(
        "data_t\n_struct.title A\nloop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
        "covale1 covale\ndisulf1 disulf\n");
    const Table s = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(s.columns.size(), 1u);
    EXPECT_EQ(s.Rows(), 1u);
    const Table c = find_table(doc.blocks.at(0), "_struct_conn");
    EXPECT_EQ(c.columns.size(), 2u);
    EXPECT_EQ(c.Rows(), 2u);
    EXPECT_EQ(c.Str(1, "conn_type_id", ""), "disulf");
}

TEST(CifTable, FindTableKeepsATagWithNoItem) {
    // `_struct.` is the prefix itself: kept, as before, as an empty item name.
    // `_struct` without the dot is shorter than the prefix and is not taken.
    const gemmi::cif::Document doc = parse("data_t\n_struct. A\n_struct B\n_struct.title C\n");
    const Table t = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(t.columns.size(), 2u);
    ASSERT_EQ(t.columns.count(""), 1u);
    EXPECT_EQ(t.Str(0, "", "none"), "A");
    EXPECT_EQ(t.Str(0, "title", ""), "C");
}

TEST(CifTable, FindTableOfAnAbsentCategoryIsEmpty) {
    const gemmi::cif::Document doc = parse("data_t\n_struct.title A\n");
    const Table t = find_table(doc.blocks.at(0), "_entity");
    EXPECT_TRUE(t.columns.empty());
    EXPECT_EQ(t.Rows(), 0u);
}

namespace {

/// Bare, quoted, double-quoted, text-field, null and malformed cells.
const char* const CELLS = R"(data_t
loop_
_t.id
_t.v
_t.s
1 1.5 bare
2 '2.5' 'quoted text'
3 "3.5" "double"
4
;4.5
;
;text
field
;
5 ? ?
6 . .
7 '?' '?'
8 abc x
_w.n '12'
_w.big 99999999999
_w.sq '42'
_w.dq "7"
_u.a 1
loop_
_u.b
5
6
)";

/// The value, "null", or "error: <message>" of a lookup.
template <class F>
std::string outcome(F f) {
    try {
        const auto v = f();
        if (!v) return "null";
        std::ostringstream out;
        out << *v;
        return out.str();
    } catch (const BlockError& e) {
        return std::string("error: ") + e.what();
    }
}

} // namespace

TEST(CifTable, NumberCellsParseTheTextTheyStandFor) {
    const gemmi::cif::Document doc = parse(CELLS);
    const Table t = find_table(doc.blocks.at(0), "_t");
    EXPECT_EQ(outcome([&] { return t.Num(0, "v"); }), "1.5");
    EXPECT_EQ(outcome([&] { return t.Num(1, "v"); }), "2.5");
    EXPECT_EQ(outcome([&] { return t.Num(2, "v"); }), "3.5");
    EXPECT_EQ(outcome([&] { return t.Num(3, "v"); }), "4.5");
    EXPECT_EQ(outcome([&] { return t.Num(4, "v"); }), "null");
    EXPECT_EQ(outcome([&] { return t.Num(5, "v"); }), "null");
    EXPECT_EQ(outcome([&] { return t.Num(6, "v"); }), "error: MolIO: _t.v row 7: not a number: ?");
    EXPECT_EQ(outcome([&] { return t.Num(7, "v"); }),
              "error: MolIO: _t.v row 8: not a number: abc");
    EXPECT_EQ(outcome([&] { return t.Num(0, "missing"); }), "null");
    EXPECT_EQ(outcome([&] { return t.Integer(0, "id"); }), "1");
    EXPECT_EQ(outcome([&] { return t.Integer(0, "v"); }),
              "error: MolIO: _t.v row 1: not an integer: 1.5");
    const Table w = find_table(doc.blocks.at(0), "_w");
    EXPECT_EQ(outcome([&] { return w.Integer(0, "n"); }), "12");
    EXPECT_EQ(outcome([&] { return w.Integer(0, "big"); }),
              "error: MolIO: _w.big row 1: not an integer: 99999999999");
    EXPECT_EQ(outcome([&] { return w.Integer(0, "sq"); }), "42");
    EXPECT_EQ(outcome([&] { return w.Integer(0, "dq"); }), "7");
}

TEST(CifTable, StringCellsAreUnquoted) {
    const gemmi::cif::Document doc = parse(CELLS);
    const Table t = find_table(doc.blocks.at(0), "_t");
    EXPECT_EQ(t.Str(0, "s", "d"), "bare");
    EXPECT_EQ(t.Str(1, "s", "d"), "quoted text");
    EXPECT_EQ(t.Str(2, "s", "d"), "double");
    EXPECT_EQ(t.Str(3, "s", "d"), "text\nfield");
    EXPECT_EQ(t.Str(4, "s", "d"), "d");
    EXPECT_EQ(t.Str(5, "s", "d"), "d");
    EXPECT_EQ(t.Str(6, "s", "d"), "?");
    EXPECT_EQ(t.Str(0, "missing", "d"), "d");
}

TEST(CifTable, ColumnHandlesGiveWhatItemNamesGive) {
    const gemmi::cif::Document doc = parse(CELLS);
    for (const char* category : {"_t", "_u", "_w"}) {
        const Table t = find_table(doc.blocks.at(0), category);
        for (const char* item : {"id", "v", "s", "a", "b", "n", "big", "missing"}) {
            const Table::Column c = t.ResolveColumn(item);
            EXPECT_EQ(c.name, item);
            for (std::size_t row = 0; row < 9; ++row) {
                const std::string where =
                    std::string(category) + "." + item + " row " + std::to_string(row);
                EXPECT_EQ(outcome([&] { return t.Raw(row, c); }),
                          outcome([&] { return t.Raw(row, item); }))
                    << where;
                EXPECT_EQ(t.Str(row, c, "d"), t.Str(row, item, "d")) << where;
                EXPECT_EQ(outcome([&] { return t.Num(row, c); }),
                          outcome([&] { return t.Num(row, item); }))
                    << where;
                EXPECT_EQ(outcome([&] { return t.Integer(row, c); }),
                          outcome([&] { return t.Integer(row, item); }))
                    << where;
            }
        }
    }
    // `_u.a` is a pair beside the two-row `_u.b` loop: row 1 has no `a`.
    const Table u = find_table(doc.blocks.at(0), "_u");
    ASSERT_EQ(u.Rows(), 2u);
    EXPECT_EQ(outcome([&] { return u.Num(1, u.ResolveColumn("a")); }), "null");
    EXPECT_EQ(u.ResolveColumn("missing").item, nullptr);
}
