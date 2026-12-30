#include <gtest/gtest.h>

#include "arrow_test_support.h"
#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/detail/batch_columns.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/detail/lazy_cache.h"
#include "vallis/chem/io/arrow_stream.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <functional>
#include <latch>
#include <map>
#include <memory>
#include <new>
#include <numeric>
#include <optional>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace vallis::chem::descriptor::test {
namespace {

using namespace ::vallis::chem::test::arrow;

std::shared_ptr<const descriptor::Schema> scalar_schema() {
    SchemaBuilder builder;
    descriptor::Definition mw{"MW", ValueKind::FLOAT, "constitutional"};
    mw.canonical_id = "quantity:exact_molecular_weight";
    mw.units = "Da";
    builder.Add(mw);
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "counts"});
    descriptor::Definition lipinski{"Lipinski", ValueKind::BOOL, "filters"};
    lipinski.prerequisites = PREREQUISITE_COORDINATES_3D;
    builder.Add(lipinski);
    builder.Add(descriptor::Definition{"Class", ValueKind::STRING, "manual"});
    return builder.Build();
}

/// Rows 0 and 2 are complete; row 1 has only MW and Class. Nine rows make the bool and
/// validity bitmaps span more than one byte.
Batch scalar_batch() {
    const auto schema = scalar_schema();
    auto batch = Batch::Empty(schema);
    for (std::uint64_t row = 0; row < 9; ++row) {
        RowBuilder builder(schema);
        builder.Set("MW", Value::Float(46.069 + static_cast<double>(row)));
        builder.Set("Class", Value::String(row % 2 == 0 ? "alcohol" : ""));
        if (row != 1) {
            builder.Set("nAtom", Value::Int(static_cast<std::int64_t>(row) - 4));
            builder.Set("Lipinski", Value::Bool(row % 3 == 0));
        }
        batch.Append(builder.Build(), row == 4 ? "" : "mol-" + std::to_string(row), row * 10);
    }
    return batch;
}

std::shared_ptr<const descriptor::Schema> segment_schema() {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"charge", ValueKind::FLOAT, "atom"});
    builder.Add(descriptor::Definition{"radius", ValueKind::FLOAT, "atom"});
    return builder.Build();
}

AtomBatch atom_batch() {
    const auto schema = segment_schema();
    auto batch = AtomBatch::Empty(schema);
    batch.Append(AtomRow(schema, {0u, 1u, 2u}, {{0.1, std::nullopt, -0.3}, {1.5, 1.6, 1.7}}),
                 "first", 3);
    batch.Append(AtomRow::Empty(schema), "empty", 4);
    batch.Append(AtomRow(schema, {7u}, {{std::nullopt}, {2.0}}), "", 9);
    return batch;
}

BondBatch bond_batch() {
    const auto schema = segment_schema();
    auto batch = BondBatch::Empty(schema);
    batch.Append(BondRow(schema, {{0u, 1u}, {1u, 2u}}, {{0.5, 0.25}, {std::nullopt, 3.0}}), "a", 0);
    batch.Append(BondRow::Empty(schema), "b", 1);
    batch.Append(BondRow(schema, {{4u, 2u}}, {{1.0}, {2.0}}), "c", 2);
    return batch;
}

Batch legacy_batch() {
    descriptor::Spec spec;
    spec.value_type = ValueType::STRING;
    return Batch::FromDescriptorSets({Row::FromStringCounts(spec, {"a", "b"}, {2u, 1u})});
}

struct ExportedTable {
    SchemaHolder schema;
    ArrayHolder array;
};

/// Read \p stream's schema and its single record batch.
void read_export(io::ArrowStream& stream, ExportedTable& out) {
    ArrowArrayStream* raw = stream.Get();
    ASSERT_EQ(raw->get_schema(raw, &out.schema.schema), 0);
    ASSERT_EQ(raw->get_next(raw, &out.array.array), 0);
    ASSERT_NE(out.array.array.release, nullptr);
}

bool nullable(const ArrowSchema& field) {
    return (static_cast<std::uint64_t>(field.flags) &
            static_cast<std::uint64_t>(ARROW_FLAG_NULLABLE)) != 0;
}

bool bit(const void* bitmap, std::int64_t index) {
    const auto* bytes = static_cast<const std::uint8_t*>(bitmap);
    return ((static_cast<unsigned>(bytes[index / 8]) >> static_cast<unsigned>(index % 8)) & 1U) !=
           0U;
}

/// Expect FromArrow of \p batch's export, damaged by the mutations, to be rejected with a
/// message containing \p expected.
template <typename BatchType>
void expect_rejected(const BatchType& batch, std::function<void(ArrowArray&)> mutate_array,
                     const std::string& expected,
                     std::function<void(ArrowSchema&)> mutate_schema = {}) {
    expect_invalid(
        [&] {
            (void)BatchType::FromArrow(MutatingStream::Wrap(
                batch.ToArrow(), std::move(mutate_schema), std::move(mutate_array)));
        },
        expected);
}

/// Expect FromArrow of \p batch's schema, changed by \p mutate_schema and followed by no
/// record batch, to be rejected with a message containing \p expected.
template <typename BatchType>
void expect_rejected_without_batches(const BatchType& batch,
                                     std::function<void(ArrowSchema&)> mutate_schema,
                                     const std::string& expected) {
    expect_invalid(
        [&] {
            (void)BatchType::FromArrow(without_batches(batch.ToArrow(), std::move(mutate_schema)));
        },
        expected);
}

constexpr std::int64_t MW = 2;
constexpr std::int64_t N_ATOM = 3;
constexpr std::int64_t LIPINSKI = 4;
constexpr std::int64_t CLASS = 5;

} // namespace

// ============================================================================
// descriptor::Batch
// ============================================================================

TEST(DescriptorArrow, ExportLayoutAndMetadata) {
    const Batch batch = scalar_batch();
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    const ArrowSchema& schema = table.schema.schema;

    EXPECT_STREQ(schema.format, "+s");
    ASSERT_EQ(schema.n_children, 6);
    const std::vector<std::pair<std::string, std::string>> fields = {
        {"record_index", "L"}, {"title", "U"},    {"MW", "g"},
        {"nAtom", "l"},        {"Lipinski", "b"}, {"Class", "U"}};
    for (std::size_t i = 0; i < fields.size(); ++i) {
        EXPECT_EQ(schema.children[i]->name, fields[i].first);
        EXPECT_EQ(schema.children[i]->format, fields[i].second) << fields[i].first;
        // Identity columns are never null; descriptor values may be.
        EXPECT_EQ(nullable(*schema.children[i]), i >= 2) << fields[i].first;
    }

    const auto metadata = decode_metadata(schema.metadata);
    EXPECT_EQ(metadata.at("vallis.format_version"), "1");
    EXPECT_EQ(metadata.at("vallis.schema_id"), batch.Schema().SchemaId());
    EXPECT_NE(metadata.at("vallis.descriptor_schema_json").find("quantity:exact_molecular_weight"),
              std::string::npos);
    EXPECT_EQ(table.array.array.length, 9);
}

TEST(DescriptorArrow, ExportSharesTheBatchStorage) {
    const Batch batch = scalar_batch();
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    const ArrowArray& array = table.array.array;

    EXPECT_EQ(array.children[0]->buffers[1], batch.RecordIndices().data());
    EXPECT_EQ(array.children[1]->buffers[1], batch.Identity().title_offsets.data());
    EXPECT_EQ(array.children[1]->buffers[2], batch.Identity().title_data.data());
    EXPECT_EQ(array.children[MW]->buffers[1], detail::float_column_values(batch, "MW").data());
    EXPECT_EQ(array.children[N_ATOM]->buffers[1], detail::int_column_values(batch, "nAtom").data());
}

TEST(DescriptorArrow, MissingValuesArePackedIntoValidityBitmaps) {
    const Batch batch = scalar_batch();
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    const ArrowArray& array = table.array.array;

    // MW and Class are present in every row, so they need no bitmap.
    EXPECT_EQ(array.children[MW]->null_count, 0);
    EXPECT_EQ(array.children[MW]->buffers[0], nullptr);
    EXPECT_EQ(array.children[CLASS]->null_count, 0);
    for (const std::int64_t column : {N_ATOM, LIPINSKI}) {
        const ArrowArray& child = *array.children[column];
        EXPECT_EQ(child.null_count, 1);
        ASSERT_NE(child.buffers[0], nullptr);
        for (std::int64_t row = 0; row < 9; ++row) {
            EXPECT_EQ(bit(child.buffers[0], row), row != 1) << column << " row " << row;
        }
    }
    // Bool values are packed too.
    const ArrowArray& lipinski = *array.children[LIPINSKI];
    for (std::int64_t row = 0; row < 9; ++row) {
        if (row != 1) {
            EXPECT_EQ(bit(lipinski.buffers[1], row), row % 3 == 0) << row;
        }
    }
    // Strings are large_string: int64 offsets and the characters.
    const ArrowArray& strings = *array.children[CLASS];
    const auto* offsets = static_cast<const std::int64_t*>(strings.buffers[1]);
    const auto* chars = static_cast<const char*>(strings.buffers[2]);
    EXPECT_EQ(std::string(chars + offsets[0], chars + offsets[1]), "alcohol");
    EXPECT_EQ(offsets[2], offsets[1]);
}

TEST(DescriptorArrow, RoundTripsEveryScalarKind) {
    const Batch batch = scalar_batch();
    const Batch back = Batch::FromArrow(batch.ToArrow());
    EXPECT_EQ(back, batch);
    EXPECT_EQ(back.Titles(), batch.Titles());
    EXPECT_EQ(back.RecordIndices(), batch.RecordIndices());
    EXPECT_EQ(back.Schema().SchemaId(), batch.Schema().SchemaId());
    EXPECT_EQ(back.Schema().Definition(0).units, "Da");
    EXPECT_EQ(back.Schema().Definition(2).prerequisites, PREREQUISITE_COORDINATES_3D);
}

TEST(DescriptorArrow, EmptyBatchesAndEmptySchemasRoundTrip) {
    const Batch empty = Batch::Empty(scalar_schema());
    const Batch back = Batch::FromArrow(empty.ToArrow());
    EXPECT_EQ(back, empty);
    EXPECT_EQ(back.Size(), 0u);

    // No descriptor columns, but three rows: the identity columns carry the row count.
    const auto no_columns = SchemaBuilder().Build();
    auto rows = Batch::Empty(no_columns);
    for (std::uint64_t row = 0; row < 3; ++row) {
        rows.Append(RowBuilder(no_columns).Build(), "t" + std::to_string(row), row);
    }
    const Batch rows_back = Batch::FromArrow(rows.ToArrow());
    EXPECT_EQ(rows_back.Size(), 3u);
    EXPECT_EQ(rows_back, rows);
}

TEST(DescriptorArrow, ExportOutlivesTheBatchAndIgnoresLaterAppends) {
    std::optional<Batch> batch = scalar_batch();
    const Batch expected = *batch;
    io::ArrowStream before_append = batch->ToArrow();
    const auto schema = scalar_schema();
    RowBuilder row(schema);
    row.Set("MW", Value::Float(1.0));
    batch->Append(row.Build(), "late", 99);
    io::ArrowStream after_append = batch->ToArrow();
    batch.reset();

    EXPECT_EQ(Batch::FromArrow(std::move(before_append)), expected);
    EXPECT_EQ(Batch::FromArrow(std::move(after_append)).Size(), 10u);
}

TEST(DescriptorArrow, ToArrowRejectsLegacyCountedKeyBatches) {
    expect_invalid([] { (void)legacy_batch().ToArrow(); }, "counted-key");
}

TEST(DescriptorArrow, ToArrowRejectsDescriptorsNamedLikeIdentityColumns) {
    for (const std::string name : {"record_index", "title"}) {
        SchemaBuilder builder;
        builder.Add(descriptor::Definition{name, ValueKind::FLOAT, ""});
        const auto batch = Batch::Empty(builder.Build());
        expect_invalid([&] { (void)batch.ToArrow(); }, "'" + name + "'");
    }
}

TEST(DescriptorArrow, ToArrowRejectsSchemaStringsThatAreNotUtf8) {
    SchemaBuilder builder;
    descriptor::Definition definition{"MW", ValueKind::FLOAT, ""};
    definition.description = "bad\xff\xfe";
    builder.Add(definition);
    const auto batch = Batch::Empty(builder.Build());
    expect_invalid([&] { (void)batch.ToArrow(); }, "description");
}

TEST(DescriptorArrow, FromArrowRejectsMissingOrUnsupportedMetadata) {
    const Batch batch = scalar_batch();
    expect_invalid([&] { (void)Batch::FromArrow(without_metadata(batch.ToArrow())); },
                   "missing vallis.descriptor_schema_json metadata");
    expect_invalid(
        [&] {
            (void)Batch::FromArrow(with_metadata(
                batch.ToArrow(), [](auto& entries) { entries.erase("vallis.format_version"); }));
        },
        "missing vallis.format_version metadata");
    expect_invalid(
        [&] {
            (void)Batch::FromArrow(with_metadata(
                batch.ToArrow(), [](auto& entries) { entries["vallis.format_version"] = "2"; }));
        },
        "unsupported vallis.format_version '2'");
    expect_invalid(
        [&] {
            (void)Batch::FromArrow(with_metadata(
                batch.ToArrow(), [](auto& entries) { entries.erase("vallis.schema_id"); }));
        },
        "missing vallis.schema_id metadata");
    expect_invalid(
        [&] {
            (void)Batch::FromArrow(with_metadata(
                batch.ToArrow(), [](auto& entries) { entries["vallis.schema_id"] = "bogus"; }));
        },
        "vallis.schema_id");
}

TEST(DescriptorArrow, FromArrowRejectsMalformedSchemaJson) {
    const Batch batch = scalar_batch();
    for (const std::string json :
         {"not json", "{}", "[1]", R"([{"name": "MW"}])",
          R"([{"name": "MW", "value_kind": "complex", "group": "", "source_name": "",
               "source_type": "", "source_version": "", "parameters": "", "units": "",
               "description": "", "prerequisites": 0, "shape": null, "canonical_id": ""}])",
          R"([{"name": 3, "value_kind": "float", "group": "", "source_name": "",
               "source_type": "", "source_version": "", "parameters": "", "units": "",
               "description": "", "prerequisites": 0, "shape": null, "canonical_id": ""}])"}) {
        expect_invalid(
            [&] {
                (void)Batch::FromArrow(with_metadata(batch.ToArrow(), [&](auto& entries) {
                    entries["vallis.descriptor_schema_json"] = json;
                }));
            },
            "vallis.descriptor_schema_json");
    }
}

TEST(DescriptorArrow, FromArrowRejectsMistypedColumns) {
    const Batch batch = scalar_batch();
    const std::vector<std::pair<std::int64_t, const char*>> cases = {
        {0, "l"}, {1, "u"}, {MW, "f"}, {N_ATOM, "L"}, {LIPINSKI, "c"}, {CLASS, "u"}};
    for (const auto& [column, format] : cases) {
        expect_rejected(batch, {}, "has Arrow format",
                        [column = column, format = format](ArrowSchema& s) {
                            s.children[column]->format = format;
                        });
    }
}

TEST(DescriptorArrow, FromArrowRejectsDictionaryEncodedColumns) {
    static ArrowSchema dictionary_schema{};
    static ArrowArray dictionary_array{};
    const Batch batch = scalar_batch();
    for (const std::int64_t column :
         {std::int64_t{0}, std::int64_t{1}, MW, N_ATOM, LIPINSKI, CLASS}) {
        expect_rejected(
            batch, [column](ArrowArray& a) { a.children[column]->dictionary = &dictionary_array; },
            "dictionary");
        expect_rejected(batch, {}, "dictionary", [column](ArrowSchema& s) {
            s.children[column]->dictionary = &dictionary_schema;
        });
    }
}

TEST(DescriptorArrow, FromArrowRejectsMissingColumnsAndNullIdentity) {
    const Batch batch = scalar_batch();
    expect_rejected(batch, {}, "no 'nAtom' column",
                    [](ArrowSchema& s) { s.children[N_ATOM]->name = "renamed"; });
    expect_rejected(batch, {}, "appears more than once",
                    [](ArrowSchema& s) { s.children[LIPINSKI]->name = "MW"; });
    // A null count without a bitmap contradicts itself; identity columns may not be null.
    expect_rejected(batch, [](ArrowArray& a) { a.children[0]->null_count = 1; }, "record_index");
    static const std::array<std::uint8_t, 2> no_rows_valid = {0, 0};
    expect_rejected(
        batch,
        [](ArrowArray& a) {
            a.children[1]->buffers[0] = no_rows_valid.data();
            a.children[1]->null_count = 9;
        },
        "'title' holds a null value");
}

TEST(DescriptorArrow, FromArrowRejectsMalformedArrays) {
    const Batch batch = scalar_batch();
    expect_rejected(batch, [](ArrowArray& a) { a.children[MW]->n_buffers = 1; }, "'MW' has 1");
    expect_rejected(
        batch, [](ArrowArray& a) { a.children[MW]->buffers[1] = nullptr; },
        "'MW' has no data buffer");
    expect_rejected(
        batch, [](ArrowArray& a) { a.children[CLASS]->buffers[1] = nullptr; },
        "'Class' has no offsets buffer");
    expect_rejected(
        batch, [](ArrowArray& a) { a.children[N_ATOM]->length = 3; },
        "'nAtom' is shorter than its record batch");
    expect_rejected(
        batch, [](ArrowArray& a) { a.children[LIPINSKI]->offset = -1; },
        "'Lipinski' has a negative offset");
    static const std::array<std::int64_t, 10> decreasing = {0, 7, 3, 3, 3, 3, 3, 3, 3, 3};
    expect_rejected(
        batch, [](ArrowArray& a) { a.children[CLASS]->buffers[1] = decreasing.data(); },
        "'Class' has decreasing offsets");
}

TEST(DescriptorArrow, FromArrowHonoursColumnOffsets) {
    // Slicing the struct by two rows must skip the first two rows of every column, the
    // bit-packed ones included.
    const Batch batch = scalar_batch();
    const Batch back =
        Batch::FromArrow(MutatingStream::Wrap(batch.ToArrow(), {}, [](ArrowArray& a) {
            a.offset = 2;
            a.length = 7;
        }));
    ASSERT_EQ(back.Size(), 7u);
    EXPECT_EQ(back.RecordIndices().front(), 20u);
    EXPECT_EQ(back.FloatColumn("MW").front(), batch.FloatColumn("MW")[2]);
    const std::vector<std::uint8_t> lipinski = batch.BoolColumn("Lipinski");
    EXPECT_EQ(back.BoolColumn("Lipinski"),
              std::vector<std::uint8_t>(lipinski.begin() + 2, lipinski.end()));
    EXPECT_EQ(back.ColumnValidity("nAtom"), std::vector<std::uint8_t>(7, 1u));
    EXPECT_EQ(back.StringColumn("Class").front(), "alcohol");
}

// ============================================================================
// AtomBatch and BondBatch
// ============================================================================

TEST(DescriptorAtomArrow, ExportLayoutAndMetadata) {
    const AtomBatch batch = atom_batch();
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    const ArrowSchema& schema = table.schema.schema;

    ASSERT_EQ(schema.n_children, 5);
    const std::vector<std::pair<std::string, std::string>> fields = {{"record_index", "L"},
                                                                     {"title", "U"},
                                                                     {"atom_index", "+L"},
                                                                     {"charge", "+L"},
                                                                     {"radius", "+L"}};
    for (std::size_t i = 0; i < fields.size(); ++i) {
        EXPECT_EQ(schema.children[i]->name, fields[i].first);
        EXPECT_EQ(schema.children[i]->format, fields[i].second) << fields[i].first;
    }
    EXPECT_STREQ(schema.children[2]->children[0]->format, "I");
    EXPECT_STREQ(schema.children[3]->children[0]->format, "g");
    EXPECT_TRUE(nullable(*schema.children[3]->children[0]));
    const auto metadata = decode_metadata(schema.metadata);
    EXPECT_EQ(metadata.at("vallis.format_version"), "1");
    EXPECT_EQ(metadata.at("vallis.schema_id"), batch.Schema().SchemaId());
    EXPECT_EQ(metadata.count("vallis.descriptor_schema_json"), 1u);
    EXPECT_EQ(table.array.array.length, 3);

    // The charge values hold one missing entry in each non-empty segment.
    const ArrowArray& charge = *table.array.array.children[3]->children[0];
    EXPECT_EQ(charge.null_count, 2);
    EXPECT_FALSE(bit(charge.buffers[0], 1));
    EXPECT_FALSE(bit(charge.buffers[0], 3));
    EXPECT_TRUE(bit(charge.buffers[0], 0));
}

// The spec assumes the segment offsets are one contiguous uint64 array starting at 0, so
// they serve as Arrow's int64 list offsets as they are.
TEST(DescriptorAtomArrow, ExportSharesTheSegmentOffsetsAndValues) {
    const AtomBatch batch = atom_batch();
    ASSERT_EQ(batch.RowOffsets().front(), 0u);
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    const ArrowArray& array = table.array.array;

    EXPECT_EQ(array.children[0]->buffers[1], batch.RecordIndices().data());
    for (std::int64_t column = 2; column < 5; ++column) {
        EXPECT_EQ(array.children[column]->buffers[1], batch.RowOffsets().data()) << column;
    }
    EXPECT_EQ(array.children[2]->children[0]->buffers[1], batch.AtomIndices().data());
    EXPECT_EQ(array.children[3]->children[0]->buffers[1], batch.ColumnValues(0).data());
    EXPECT_EQ(array.children[4]->children[0]->buffers[1], batch.ColumnValues(1).data());
}

TEST(DescriptorAtomArrow, RoundTripsWithEmptySegmentsAndIdentity) {
    const AtomBatch batch = atom_batch();
    const AtomBatch back = AtomBatch::FromArrow(batch.ToArrow());
    EXPECT_EQ(back, batch);
    EXPECT_EQ(back.Titles(), batch.Titles());
    EXPECT_EQ(back.RecordIndices(), batch.RecordIndices());
    EXPECT_EQ(back.SegmentAtomCount(1), 0u);

    const AtomBatch empty = AtomBatch::Empty(segment_schema());
    EXPECT_EQ(AtomBatch::FromArrow(empty.ToArrow()), empty);
}

TEST(DescriptorAtomArrow, FromArrowRejectsListsOfDifferentLengths) {
    const AtomBatch batch = atom_batch();
    // radius claims two values for the first molecule, which has three atoms.
    static const std::array<std::int64_t, 4> offsets = {0, 2, 2, 3};
    expect_rejected(
        batch, [](ArrowArray& a) { a.children[4]->buffers[1] = offsets.data(); }, "Arrow row 0");
}

TEST(DescriptorAtomArrow, FromArrowRejectsAMissingSchemaOrAnotherBatchType) {
    const AtomBatch atoms = atom_batch();
    expect_invalid([&] { (void)AtomBatch::FromArrow(without_metadata(atoms.ToArrow())); },
                   "missing vallis.descriptor_schema_json metadata");
    // A bond table has no atom_index column.
    expect_invalid([] { (void)AtomBatch::FromArrow(bond_batch().ToArrow()); },
                   "no 'atom_index' column");
    expect_invalid([] { (void)BondBatch::FromArrow(atom_batch().ToArrow()); }, "no 'begin' column");
    // A descriptor batch's columns are not lists.
    expect_invalid(
        [] {
            const auto schema = segment_schema();
            auto batch = Batch::Empty(schema);
            batch.Append(RowBuilder(schema).Build());
            (void)AtomBatch::FromArrow(batch.ToArrow());
        },
        "no 'atom_index' column");
}

TEST(DescriptorAtomArrow, FromArrowRejectsNullListsAndDictionaries) {
    static ArrowArray dictionary_array{};
    const AtomBatch batch = atom_batch();
    expect_rejected(batch, [](ArrowArray& a) { a.children[2]->null_count = 1; }, "atom_index");
    expect_rejected(
        batch, [](ArrowArray& a) { a.children[2]->children[0]->dictionary = &dictionary_array; },
        "dictionary");
    expect_rejected(batch, {}, "has Arrow format",
                    [](ArrowSchema& s) { s.children[3]->children[0]->format = "f"; });
}

TEST(DescriptorBondArrow, ExportLayoutSharingAndRoundTrip) {
    const BondBatch batch = bond_batch();
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    const ArrowSchema& schema = table.schema.schema;
    ASSERT_EQ(schema.n_children, 6);
    EXPECT_STREQ(schema.children[2]->name, "begin");
    EXPECT_STREQ(schema.children[3]->name, "end");
    EXPECT_STREQ(schema.children[2]->format, "+L");
    EXPECT_STREQ(schema.children[2]->children[0]->format, "I");
    EXPECT_STREQ(schema.children[4]->name, "charge");

    const ArrowArray& array = table.array.array;
    EXPECT_EQ(array.children[2]->buffers[1], batch.RowOffsets().data());
    EXPECT_EQ(array.children[2]->children[0]->buffers[1], batch.BondBegin().data());
    EXPECT_EQ(array.children[3]->children[0]->buffers[1], batch.BondEnd().data());
    EXPECT_EQ(array.children[5]->children[0]->buffers[1], batch.ColumnValues(1).data());

    const BondBatch back = BondBatch::FromArrow(batch.ToArrow());
    EXPECT_EQ(back, batch);
    EXPECT_EQ(back.Titles(), batch.Titles());
}

// ============================================================================
// The export cache
// ============================================================================

namespace {

/// The validity bitmap of a top-level column's values: the list's child in a segment batch.
const void* bitmap_of(const ExportedTable& table, std::int64_t column) {
    const ArrowArray* array = table.array.array.children[column];
    return (array->n_children > 0 ? array->children[0] : array)->buffers[0];
}

/// Append the bytes of every buffer of \p array and its children to \p out, each
/// preceded by whether it is there.
void append_buffer_bytes(const ArrowSchema& schema, const ArrowArray& array, std::string& out) {
    const auto add = [&out](const void* buffer, std::int64_t bytes) {
        out += buffer != nullptr ? 'b' : '-';
        if (buffer != nullptr) {
            out.append(static_cast<const char*>(buffer), static_cast<std::size_t>(bytes));
        }
    };
    const std::string format = schema.format;
    const std::int64_t bitmap_bytes = (array.length + 7) / 8;
    add(array.buffers[0], bitmap_bytes);
    if (format == "b") {
        add(array.buffers[1], bitmap_bytes);
    } else if (format == "I") {
        add(array.buffers[1], array.length * 4);
    } else if (format == "U" || format == "+L") {
        add(array.buffers[1], (array.length + 1) * 8);
        if (format == "U") {
            add(array.buffers[2], static_cast<const std::int64_t*>(array.buffers[1])[array.length]);
        }
    } else if (format != "+s") {
        add(array.buffers[1], array.length * 8);
    }
    for (std::int64_t child = 0; child < array.n_children; ++child) {
        append_buffer_bytes(*schema.children[child], *array.children[child], out);
    }
}

std::string buffer_bytes(const ExportedTable& table) {
    std::string bytes;
    append_buffer_bytes(table.schema.schema, table.array.array, bytes);
    return bytes;
}

/// The bytes a first export of \p batch hands out.
template <typename BatchType>
std::string exported_bytes(const BatchType& batch) {
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    return buffer_bytes(table);
}

template <typename BatchType>
void expect_repeated_exports_share(const BatchType& batch, std::int64_t column) {
    io::ArrowStream first_stream = batch.ToArrow();
    io::ArrowStream second_stream = batch.ToArrow();
    ExportedTable first;
    ExportedTable second;
    read_export(first_stream, first);
    read_export(second_stream, second);
    ASSERT_NE(bitmap_of(first, column), nullptr);
    EXPECT_EQ(bitmap_of(first, column), bitmap_of(second, column));
}

/// Export \p batch, which nothing has exported yet, from 8 threads at once.
template <typename BatchType>
void expect_concurrent_exports_share(const BatchType& batch, const std::string& expected,
                                     std::int64_t column) {
    constexpr std::size_t THREADS = 8;
    std::array<ExportedTable, THREADS> tables;
    std::latch start(THREADS);
    std::vector<std::thread> threads;
    threads.reserve(THREADS);
    for (ExportedTable& table : tables) {
        threads.emplace_back([&batch, &start, &table] {
            start.arrive_and_wait();
            io::ArrowStream stream = batch.ToArrow();
            read_export(stream, table);
        });
    }
    for (std::thread& thread : threads) {
        thread.join();
    }
    ASSERT_NE(bitmap_of(tables[0], column), nullptr);
    for (const ExportedTable& table : tables) {
        EXPECT_EQ(bitmap_of(table, column), bitmap_of(tables[0], column));
        EXPECT_EQ(buffer_bytes(table), expected);
    }
}

/// Export \p batch, append to it with \p append, and export it again.
///
/// Done with the first stream still held, when the append copies the storage, and with it
/// released, when the append changes the storage in place. \p expected is the bytes of an
/// equal batch that was never exported before the append.
template <typename BatchType, typename Append>
void expect_append_rebuilds_the_cache(const BatchType& batch, Append append,
                                      const std::string& expected, std::int64_t column) {
    const std::string before = exported_bytes(BatchType::FromArrow(batch.ToArrow()));
    for (const bool hold_first : {true, false}) {
        SCOPED_TRACE(hold_first ? "first stream held" : "first stream released");
        BatchType changed = BatchType::FromArrow(batch.ToArrow());
        std::optional<io::ArrowStream> first_stream = changed.ToArrow();
        std::optional<ExportedTable> first(std::in_place);
        read_export(*first_stream, *first);
        const void* first_bitmap = bitmap_of(*first, column);
        if (!hold_first) {
            first.reset();
            first_stream.reset();
        }

        append(changed);
        EXPECT_EQ(exported_bytes(changed), expected);

        if (hold_first) {
            EXPECT_EQ(first->array.array.length, static_cast<std::int64_t>(batch.Size()));
            EXPECT_EQ(bitmap_of(*first, column), first_bitmap);
            EXPECT_EQ(buffer_bytes(*first), before);
        }
    }

    // A copy that is appended to has its own cache, and the batch it came from keeps its
    // own.
    BatchType original = BatchType::FromArrow(batch.ToArrow());
    EXPECT_EQ(exported_bytes(original), before);
    BatchType copy = original;
    append(copy);
    EXPECT_EQ(exported_bytes(copy), expected);
    EXPECT_EQ(exported_bytes(original), before);
}

/// Export \p batch on one thread while another appends to copies of it and exports them.
template <typename BatchType, typename Append>
void expect_exports_beside_changed_copies(const BatchType& batch, Append append,
                                          const std::string& expected,
                                          const std::string& expected_after_append) {
    constexpr int ROUNDS = 50;
    for (int round = 0; round < ROUNDS; ++round) {
        // A fresh batch each round, so that its first export races with the copy.
        const BatchType shared = BatchType::FromArrow(batch.ToArrow());
        std::latch start(2);
        std::string exported;
        std::thread exporter([&] {
            start.arrive_and_wait();
            exported = exported_bytes(shared);
        });
        start.arrive_and_wait();
        BatchType copy = shared;
        append(copy);
        EXPECT_EQ(exported_bytes(copy), expected_after_append);
        exporter.join();
        EXPECT_EQ(exported, expected);
    }
}

/// Append a row that has only MW, so nAtom, Lipinski and Class gain a missing value.
void append_scalar_row(Batch& batch) {
    const auto schema = scalar_schema();
    RowBuilder row(schema);
    row.Set("MW", Value::Float(1.0));
    batch.Append(row.Build(), "late", 99);
}

void append_atoms(AtomBatch& batch) {
    batch.Append(AtomRow(segment_schema(), {5u, 6u}, {{0.5, std::nullopt}, {std::nullopt, 2.5}}),
                 "late", 99);
}

void append_bonds(BondBatch& batch) {
    batch.Append(BondRow(segment_schema(), {{5u, 6u}}, {{std::nullopt}, {std::nullopt}}), "late",
                 99);
}

/// A batch that \p append has changed before any export.
template <typename BatchType, typename Append>
BatchType appended(BatchType batch, Append append) {
    append(batch);
    return batch;
}

/// \p flags as a bitmap, packed one flag at a time.
std::vector<std::uint8_t> bytewise_bitmap(const std::vector<std::uint8_t>& flags) {
    std::vector<std::uint8_t> bitmap((flags.size() + 7u) / 8u, 0u);
    for (std::size_t index = 0; index < flags.size(); ++index) {
        if (flags[index] != 0u) {
            bitmap[index / 8u] =
                static_cast<std::uint8_t>(bitmap[index / 8u] | (1U << (index % 8U)));
        }
    }
    return bitmap;
}

std::vector<std::uint8_t> copied_bitmap(const void* bitmap, std::size_t rows) {
    const auto* bytes = static_cast<const std::uint8_t*>(bitmap);
    return {bytes, bytes + ((rows + 7u) / 8u)};
}

} // namespace

TEST(DescriptorArrowCache, AFailedFillLeavesTheCacheEmptyAndUsable) {
    const chem::detail::LazyCache<int> cache;
    EXPECT_THROW((void)cache.Get([]() -> int { throw std::bad_alloc(); }), std::bad_alloc);
    int fills = 0;
    const auto fill = [&fills] { return ++fills; };
    EXPECT_EQ(*cache.Get(fill), 1);
    EXPECT_EQ(cache.Get(fill), cache.Get(fill));
    EXPECT_EQ(fills, 1);
}

TEST(DescriptorArrowCache, ACopyStartsEmptyAndClearKeepsWhatIsHeld) {
    chem::detail::LazyCache<int> cache;
    const std::shared_ptr<const int> held = cache.Get([] { return 1; });
    const chem::detail::LazyCache<int> copy(
        cache); // NOLINT(performance-unnecessary-copy-initialization)
    EXPECT_EQ(*copy.Get([] { return 2; }), 2);
    EXPECT_EQ(cache.Get([] { return 3; }), held);

    const chem::detail::LazyCache<int> moved(std::move(cache));
    EXPECT_EQ(moved.Get([] { return 4; }), held);

    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_EQ(*cache.Get([] { return 5; }), 5);
    cache.Clear();
    EXPECT_EQ(*cache.Get([] { return 6; }), 6);
    EXPECT_EQ(*held, 1);
}

TEST(DescriptorArrow, RepeatedExportsShareTheirBitmaps) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"x", ValueKind::FLOAT, ""});
    const auto schema = builder.Build();
    auto batch = Batch::Empty(schema);
    batch.Append(RowBuilder(schema).Build());
    RowBuilder present(schema);
    present.Set("x", Value::Float(1.0));
    batch.Append(present.Build());
    expect_repeated_exports_share(batch, MW);

    // The packed bools and strings are shared as well.
    const Batch scalars = scalar_batch();
    io::ArrowStream first_stream = scalars.ToArrow();
    io::ArrowStream second_stream = scalars.ToArrow();
    ExportedTable first;
    ExportedTable second;
    read_export(first_stream, first);
    read_export(second_stream, second);
    const ArrowArray* const* first_columns = first.array.array.children;
    const ArrowArray* const* second_columns = second.array.array.children;
    EXPECT_EQ(first_columns[LIPINSKI]->buffers[1], second_columns[LIPINSKI]->buffers[1]);
    EXPECT_EQ(first_columns[CLASS]->buffers[1], second_columns[CLASS]->buffers[1]);
    EXPECT_EQ(first_columns[CLASS]->buffers[2], second_columns[CLASS]->buffers[2]);
}

TEST(DescriptorArrow, ConcurrentExportsShareOneCache) {
    expect_concurrent_exports_share(scalar_batch(), exported_bytes(scalar_batch()), N_ATOM);
}

TEST(DescriptorArrow, AppendAfterExportRebuildsTheCache) {
    expect_append_rebuilds_the_cache(scalar_batch(), append_scalar_row,
                                     exported_bytes(appended(scalar_batch(), append_scalar_row)),
                                     N_ATOM);

    // The new row's missing values are in the second export's bitmap.
    Batch batch = scalar_batch();
    {
        const io::ArrowStream released = batch.ToArrow();
    }
    append_scalar_row(batch);
    io::ArrowStream stream = batch.ToArrow();
    ExportedTable table;
    read_export(stream, table);
    ASSERT_EQ(table.array.array.length, 10);
    EXPECT_EQ(table.array.array.children[N_ATOM]->null_count, 2);
    EXPECT_FALSE(bit(bitmap_of(table, N_ATOM), 1));
    EXPECT_TRUE(bit(bitmap_of(table, N_ATOM), 8));
    EXPECT_FALSE(bit(bitmap_of(table, N_ATOM), 9));
}

TEST(DescriptorArrow, ARejectedRowAfterAnExportLeavesTheExportUnchanged) {
    Batch batch = scalar_batch();
    const std::string expected = exported_bytes(batch);
    EXPECT_THROW(batch.Append(RowBuilder(segment_schema()).Build()), std::invalid_argument);
    EXPECT_EQ(exported_bytes(batch), expected);
}

TEST(DescriptorArrow, ExportsRunBesideAppendsToACopy) {
    expect_exports_beside_changed_copies(
        scalar_batch(), append_scalar_row, exported_bytes(scalar_batch()),
        exported_bytes(appended(scalar_batch(), append_scalar_row)));
}

TEST(DescriptorArrow, PackedValidityMatchesBytewisePacking) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"flag", ValueKind::BOOL, ""});
    const auto schema = builder.Build();
    std::vector<std::size_t> lengths(18);
    std::iota(lengths.begin(), lengths.end(), std::size_t{0});
    lengths.push_back(1000);
    std::mt19937 random(20261222); // NOLINT(bugprone-random-generator-seed): repeatable
    for (const std::size_t length : lengths) {
        SCOPED_TRACE(length);
        auto batch = Batch::Empty(schema);
        std::vector<std::uint8_t> validity;
        std::vector<std::uint8_t> values;
        for (std::size_t row = 0; row < length; ++row) {
            validity.push_back(random() % 2u == 0u ? 1u : 0u);
            values.push_back(validity.back() != 0u && random() % 2u == 0u ? 1u : 0u);
            RowBuilder builder_row(schema);
            if (validity.back() != 0u) {
                builder_row.Set("flag", Value::Bool(values.back() != 0u));
            }
            batch.Append(builder_row.Build());
        }
        io::ArrowStream stream = batch.ToArrow();
        ExportedTable table;
        read_export(stream, table);
        const ArrowArray& column = *table.array.array.children[2];
        const auto nulls = std::count(validity.begin(), validity.end(), std::uint8_t{0});
        EXPECT_EQ(column.null_count, nulls);
        if (nulls == 0) {
            EXPECT_EQ(column.buffers[0], nullptr);
        } else {
            EXPECT_EQ(copied_bitmap(column.buffers[0], length), bytewise_bitmap(validity));
        }
        EXPECT_EQ(copied_bitmap(column.buffers[1], length), bytewise_bitmap(values));
    }
}

TEST(DescriptorAtomArrow, RepeatedExportsShareTheirBitmaps) {
    expect_repeated_exports_share(atom_batch(), 3);
}

TEST(DescriptorAtomArrow, ConcurrentExportsShareOneCache) {
    expect_concurrent_exports_share(atom_batch(), exported_bytes(atom_batch()), 3);
}

TEST(DescriptorAtomArrow, AppendAfterExportRebuildsTheCache) {
    expect_append_rebuilds_the_cache(atom_batch(), append_atoms,
                                     exported_bytes(appended(atom_batch(), append_atoms)), 3);
}

TEST(DescriptorAtomArrow, ExportsRunBesideAppendsToACopy) {
    expect_exports_beside_changed_copies(atom_batch(), append_atoms, exported_bytes(atom_batch()),
                                         exported_bytes(appended(atom_batch(), append_atoms)));
}

TEST(DescriptorBondArrow, RepeatedExportsShareTheirBitmaps) {
    expect_repeated_exports_share(bond_batch(), 5);
}

TEST(DescriptorBondArrow, ConcurrentExportsShareOneCache) {
    expect_concurrent_exports_share(bond_batch(), exported_bytes(bond_batch()), 5);
}

TEST(DescriptorBondArrow, AppendAfterExportRebuildsTheCache) {
    expect_append_rebuilds_the_cache(bond_batch(), append_bonds,
                                     exported_bytes(appended(bond_batch(), append_bonds)), 5);
}

// ============================================================================
// Streams with no record batch
// ============================================================================

// A producer may end a stream before its first record batch, as for an empty table. The
// columns must then be checked against the schema alone.

TEST(DescriptorArrowWithoutBatches, AValidSchemaReadsAsAnEmptyBatch) {
    const Batch scalar = scalar_batch();
    const Batch scalar_back = Batch::FromArrow(without_batches(scalar.ToArrow()));
    EXPECT_EQ(scalar_back, Batch::Empty(scalar_schema()));
    EXPECT_EQ(scalar_back.Schema().SchemaId(), scalar.Schema().SchemaId());

    const AtomBatch atoms = atom_batch();
    const AtomBatch atoms_back = AtomBatch::FromArrow(without_batches(atoms.ToArrow()));
    EXPECT_EQ(atoms_back, AtomBatch::Empty(segment_schema()));
    EXPECT_EQ(atoms_back.Schema().SchemaId(), atoms.Schema().SchemaId());

    const BondBatch bonds = bond_batch();
    const BondBatch bonds_back = BondBatch::FromArrow(without_batches(bonds.ToArrow()));
    EXPECT_EQ(bonds_back, BondBatch::Empty(segment_schema()));
    EXPECT_EQ(bonds_back.Schema().SchemaId(), bonds.Schema().SchemaId());
}

TEST(DescriptorArrowWithoutBatches, ScalarColumnsAreCheckedAgainstTheSchema) {
    static ArrowSchema dictionary_schema{};
    const Batch batch = scalar_batch();
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[N_ATOM]->name = "renamed"; }, "no 'nAtom' column");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[0]->name = "other"; }, "no 'record_index' column");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[LIPINSKI]->name = "MW"; },
        "'MW' appears more than once");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[MW]->format = "f"; }, "'MW' has Arrow format");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[1]->format = "u"; }, "'title' has Arrow format");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[CLASS]->dictionary = &dictionary_schema; },
        "'Class' is dictionary-encoded");
}

TEST(DescriptorArrowWithoutBatches, AtomColumnsAreCheckedAgainstTheSchema) {
    static ArrowSchema dictionary_schema{};
    const AtomBatch batch = atom_batch();
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[2]->name = "renamed"; }, "no 'atom_index' column");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[4]->name = "charge"; },
        "'charge' appears more than once");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[4]->children[0]->format = "f"; },
        "'radius' has Arrow format");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[2]->format = "+l"; },
        "'atom_index' has Arrow format");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[3]->dictionary = &dictionary_schema; },
        "'charge' is dictionary-encoded");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[2]->children[0]->dictionary = &dictionary_schema; },
        "'atom_index' is dictionary-encoded");
}

TEST(DescriptorArrowWithoutBatches, BondColumnsAreCheckedAgainstTheSchema) {
    static ArrowSchema dictionary_schema{};
    const BondBatch batch = bond_batch();
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[3]->name = "renamed"; }, "no 'end' column");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[3]->name = "begin"; },
        "'begin' appears more than once");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[3]->children[0]->format = "i"; },
        "'end' has Arrow format");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[5]->format = "+w:1"; }, "'radius' has Arrow format");
    expect_rejected_without_batches(
        batch, [](ArrowSchema& s) { s.children[5]->children[0]->dictionary = &dictionary_schema; },
        "'radius' is dictionary-encoded");
    // A list type has exactly one child type.
    expect_rejected_without_batches(
        batch,
        [](ArrowSchema& s) {
            s.children[4]->n_children = 2;
            s.children[4]->children = s.children;
        },
        "'charge' has 2 child types");
}

// ============================================================================
// Descriptors named like a column of the layout
// ============================================================================

namespace {

using SegmentColumns = std::vector<std::vector<std::optional<double>>>;

/// A schema with one definition, named \c placeholder, of kind \p kind.
std::shared_ptr<const descriptor::Schema> placeholder_schema(ValueKind kind) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"placeholder", kind, ""});
    return builder.Build();
}

/// \p batch's export, with its metadata describing \p batch's schema with definition
/// \p from renamed \p to, and with no record batch when \p drop_batches.
///
/// ToArrow refuses a descriptor named like a column the export adds, so this is how a
/// producer other than vallis-chem is imitated. The table keeps the column of \p from,
/// which FromArrow then ignores as an extra column.
template <typename BatchType>
io::ArrowStream with_renamed_definition(const BatchType& batch, const std::string& from,
                                        const std::string& to, bool drop_batches) {
    io::ArrowStream stream = batch.ToArrow();
    auto entries = metadata_of(stream);
    std::string& json = entries["vallis.descriptor_schema_json"];
    const std::string old_name = R"("name":")" + from + "\"";
    const auto at = json.find(old_name);
    EXPECT_NE(at, std::string::npos) << json;
    if (at != std::string::npos) {
        json.replace(at, old_name.size(), R"("name":")" + to + "\"");
    }
    std::vector<descriptor::Definition> definitions = batch.Schema().Definitions();
    std::set<std::string> names;
    bool unique = true;
    for (auto& definition : definitions) {
        if (definition.name == from) {
            definition.name = to;
        }
        unique = names.insert(definition.name).second && unique;
    }
    // Definitions that repeat a name make no schema, so they have no id to match; FromArrow
    // rejects their JSON before it compares ids.
    if (unique) {
        entries["vallis.schema_id"] = descriptor::Schema(definitions).SchemaId();
    }
    auto encoded = std::make_shared<std::string>(encode_metadata(entries));
    return MutatingStream::Wrap(
        std::move(stream), [encoded](ArrowSchema& schema) { schema.metadata = encoded->data(); },
        {}, drop_batches);
}

/// Expect FromArrow to reject \p batch read as if definition \c placeholder were named
/// \p name, both with the batch's one record batch and with none.
template <typename BatchType>
void expect_reserved_rejected(const BatchType& batch, const std::string& name) {
    for (const bool drop_batches : {false, true}) {
        SCOPED_TRACE(drop_batches ? "without record batches" : "with one record batch");
        expect_invalid(
            [&] {
                (void)BatchType::FromArrow(
                    with_renamed_definition(batch, "placeholder", name, drop_batches));
            },
            "'" + name + "' is required twice");
    }
}

} // namespace

// The finding this guards: a string descriptor named "title" resolved to the identity
// column, so each title was read again as the descriptor's value.
TEST(DescriptorArrowReservedNames, AScalarDescriptorCannotBeNamedLikeAnIdentityColumn) {
    const auto strings = placeholder_schema(ValueKind::STRING);
    auto titled = Batch::Empty(strings);
    RowBuilder string_row(strings);
    string_row.Set("placeholder", Value::String("descriptor"));
    titled.Append(string_row.Build(), "identity", 0);
    expect_reserved_rejected(titled, "title");

    const auto integers = placeholder_schema(ValueKind::INT);
    auto indexed = Batch::Empty(integers);
    RowBuilder integer_row(integers);
    integer_row.Set("placeholder", Value::Int(7));
    indexed.Append(integer_row.Build(), "identity", 0);
    expect_reserved_rejected(indexed, "record_index");
}

TEST(DescriptorArrowReservedNames, AnAtomDescriptorCannotBeNamedAtomIndex) {
    const auto schema = placeholder_schema(ValueKind::FLOAT);
    auto batch = AtomBatch::Empty(schema);
    batch.Append(AtomRow(schema, {0u}, SegmentColumns{{1.0}}), "identity", 0);
    expect_reserved_rejected(batch, "atom_index");
}

TEST(DescriptorArrowReservedNames, ABondDescriptorCannotBeNamedBeginOrEnd) {
    const auto schema = placeholder_schema(ValueKind::FLOAT);
    auto batch = BondBatch::Empty(schema);
    batch.Append(BondRow(schema, {{0u, 1u}}, SegmentColumns{{1.0}}), "identity", 0);
    expect_reserved_rejected(batch, "begin");
    expect_reserved_rejected(batch, "end");
}

TEST(DescriptorArrowReservedNames, SchemaJsonWithARepeatedNameIsRejected) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, ""});
    builder.Add(descriptor::Definition{"placeholder", ValueKind::FLOAT, ""});
    const auto schema = builder.Build();
    auto batch = Batch::Empty(schema);
    RowBuilder row(schema);
    row.Set("MW", Value::Float(1.0));
    row.Set("placeholder", Value::Float(2.0));
    batch.Append(row.Build(), "identity", 0);
    for (const bool drop_batches : {false, true}) {
        SCOPED_TRACE(drop_batches ? "without record batches" : "with one record batch");
        expect_invalid(
            [&] {
                (void)Batch::FromArrow(
                    with_renamed_definition(batch, "placeholder", "MW", drop_batches));
            },
            "names must be unique");
    }
}

// ============================================================================
// Copy-on-write storage
// ============================================================================

TEST(DescriptorBatchStorage, CopiesShareStorageUntilOneIsAppendedTo) {
    const Batch original = scalar_batch();
    Batch copy = original;
    EXPECT_EQ(detail::float_column_values(copy, "MW").data(),
              detail::float_column_values(original, "MW").data());

    const auto schema = scalar_schema();
    RowBuilder row(schema);
    row.Set("MW", Value::Float(1.0));
    copy.Append(row.Build(), "new", 100);
    EXPECT_NE(detail::float_column_values(copy, "MW").data(),
              detail::float_column_values(original, "MW").data());
    EXPECT_EQ(original.Size(), 9u);
    EXPECT_EQ(copy.Size(), 10u);
    EXPECT_EQ(original.Titles().size(), 9u);
    EXPECT_EQ(original, scalar_batch());
}

TEST(DescriptorBatchStorage, LegacyCopiesShareStorageUntilOneIsAppendedTo) {
    const Batch original = legacy_batch();
    Batch copy = original;
    EXPECT_EQ(copy.Counts().data(), original.Counts().data());
    descriptor::Spec spec;
    spec.value_type = ValueType::STRING;
    copy.Append(Row::FromStringCounts(spec, {"c"}, {4u}));
    EXPECT_EQ(original.Size(), 1u);
    EXPECT_EQ(original.Counts(), (std::vector<std::uint32_t>{2u, 1u}));
    EXPECT_EQ(copy.Size(), 2u);
}

TEST(DescriptorBatchStorage, SegmentBatchCopiesShareStorageUntilOneIsAppendedTo) {
    const AtomBatch atoms = atom_batch();
    AtomBatch atom_copy = atoms;
    EXPECT_EQ(atom_copy.ColumnValues(0).data(), atoms.ColumnValues(0).data());
    atom_copy.Append(AtomRow::Empty(segment_schema()), "x", 50);
    EXPECT_EQ(atoms.Size(), 3u);
    EXPECT_EQ(atom_copy.Size(), 4u);
    EXPECT_EQ(atoms, atom_batch());

    const BondBatch bonds = bond_batch();
    BondBatch bond_copy = bonds;
    EXPECT_EQ(bond_copy.BondBegin().data(), bonds.BondBegin().data());
    bond_copy.Append(BondRow::Empty(segment_schema()));
    EXPECT_EQ(bonds.Size(), 3u);
    EXPECT_EQ(bonds, bond_batch());
}

TEST(DescriptorBatchStorage, MovedFromBatchesStayUsable) {
    Batch batch = scalar_batch();
    Batch moved = std::move(batch);
    EXPECT_EQ(moved.Size(), 9u);
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_EQ(batch.Size(), 0u);
    AtomBatch atoms = atom_batch();
    AtomBatch moved_atoms = std::move(atoms);
    EXPECT_EQ(moved_atoms.Size(), 3u);
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_EQ(atoms.Size(), 0u);
    BondBatch bonds = bond_batch();
    BondBatch moved_bonds = std::move(bonds);
    EXPECT_EQ(moved_bonds.Size(), 3u);
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_EQ(bonds.Size(), 0u);
}

TEST(DescriptorBatchStorage, MovedFromBatchesExportNothingUntilTheyAreAppendedTo) {
    Batch batch = scalar_batch();
    const std::string expected = exported_bytes(batch);
    const Batch moved = std::move(batch);
    // The cache moved with the storage.
    EXPECT_EQ(exported_bytes(moved), expected);
    // A moved-from batch has no schema, so nothing to export.
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_THROW((void)batch.ToArrow(), std::invalid_argument);
    append_scalar_row(batch);
    EXPECT_EQ(Batch::FromArrow(batch.ToArrow()).Size(), 1u);
    append_scalar_row(batch);
    EXPECT_EQ(Batch::FromArrow(batch.ToArrow()).Size(), 2u);
    EXPECT_EQ(exported_bytes(moved), expected);

    AtomBatch atoms = atom_batch();
    const AtomBatch moved_atoms = std::move(atoms);
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_THROW((void)atoms.ToArrow(), std::invalid_argument);
    BondBatch bonds = bond_batch();
    const BondBatch moved_bonds = std::move(bonds);
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_THROW((void)bonds.ToArrow(), std::invalid_argument);
}

} // namespace vallis::chem::descriptor::test
