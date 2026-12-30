// oefp's descriptor Arrow tests, ported from its ToArrowRecordBatch/FromArrowRecordBatch
// and Write/Read*Ipc/Parquet functions to Batch::ToArrow and Batch::FromArrow, and to
// io::write_table and io::read_table for files.

#include "arrow_test_support.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/io/table.h"

#include <gtest/gtest.h>

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::descriptor::test {

namespace {

using namespace ::vallis::chem::test::arrow;

class TempDescriptorFile {
public:
    explicit TempDescriptorFile(const std::string& extension) {
        const auto* info = testing::UnitTest::GetInstance()->current_test_info();
        const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
        path_ = std::filesystem::temp_directory_path() /
                ("vallis_" + std::string(info->test_suite_name()) + "_" + info->name() + "_" +
                 std::to_string(now) + extension);
    }

    ~TempDescriptorFile() {
        std::error_code error;
        std::filesystem::remove(path_, error);
    }

    TempDescriptorFile(const TempDescriptorFile&) = delete;
    TempDescriptorFile& operator=(const TempDescriptorFile&) = delete;
    TempDescriptorFile(TempDescriptorFile&&) = delete;
    TempDescriptorFile& operator=(TempDescriptorFile&&) = delete;

    std::string String() const { return path_.string(); }

private:
    std::filesystem::path path_;
};

std::shared_ptr<const descriptor::Schema> scalar_schema() {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "mordred:constitutional"});
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:atom_count"});
    descriptor::Definition lipinski{"Lipinski", ValueKind::BOOL, "mordred:filter"};
    lipinski.prerequisites = PREREQUISITE_COORDINATES_3D;
    builder.Add(lipinski);
    builder.Add(descriptor::Definition{"Class", ValueKind::STRING, "manual:category"});
    return builder.Build();
}

Batch scalar_batch_with_missing_values() {
    const auto schema = scalar_schema();

    RowBuilder complete(schema);
    complete.Set("MW", descriptor::Value::Float(46.069));
    complete.Set("nAtom", descriptor::Value::Int(9));
    complete.Set("Lipinski", descriptor::Value::Bool(true));
    complete.Set("Class", descriptor::Value::String("alcohol"));

    RowBuilder partial(schema);
    partial.Set("MW", descriptor::Value::Float(78.114));
    partial.Set("Class", descriptor::Value::String("aromatic"));

    auto batch = Batch::Empty(schema);
    batch.Append(complete.Build(), "CCO", 0);
    batch.Append(partial.Build(), "benzene", 1);
    return batch;
}

void expect_scalar_batch_equal(const Batch& restored, const Batch& batch) {
    EXPECT_EQ(restored.Size(), batch.Size());
    EXPECT_EQ(restored.Titles(), batch.Titles());
    EXPECT_EQ(restored.RecordIndices(), batch.RecordIndices());
    EXPECT_EQ(restored.Schema().SchemaId(), batch.Schema().SchemaId());
    EXPECT_EQ(restored.Schema().Definition(restored.Schema().IndexOf("Lipinski")).prerequisites,
              PREREQUISITE_COORDINATES_3D);

    const auto restored_mw = restored.FloatColumn("MW");
    const auto batch_mw = batch.FloatColumn("MW");
    ASSERT_EQ(restored_mw.size(), batch_mw.size());
    for (std::size_t index = 0; index < batch_mw.size(); ++index) {
        EXPECT_DOUBLE_EQ(restored_mw[index], batch_mw[index]);
    }

    EXPECT_EQ(restored.IntColumn("nAtom"), batch.IntColumn("nAtom"));
    EXPECT_EQ(restored.BoolColumn("Lipinski"), batch.BoolColumn("Lipinski"));
    EXPECT_EQ(restored.StringColumn("Class"), batch.StringColumn("Class"));
    EXPECT_EQ(restored.ColumnValidity("MW"), batch.ColumnValidity("MW"));
    EXPECT_EQ(restored.ColumnValidity("nAtom"), batch.ColumnValidity("nAtom"));
    EXPECT_EQ(restored.ColumnValidity("Lipinski"), batch.ColumnValidity("Lipinski"));
    EXPECT_EQ(restored.ColumnValidity("Class"), batch.ColumnValidity("Class"));
    EXPECT_EQ(restored, batch);
}

/// Read \p stream's schema and its single record batch.
void read_export(io::ArrowStream& stream, SchemaHolder& schema, ArrayHolder& array) {
    ArrowArrayStream* raw = stream.Get();
    ASSERT_EQ(raw->get_schema(raw, &schema.schema), 0);
    ASSERT_EQ(raw->get_next(raw, &array.array), 0);
}

bool is_null(const ArrowArray& array, std::int64_t row) {
    if (array.buffers[0] == nullptr) {
        return false;
    }
    const auto* bytes = static_cast<const std::uint8_t*>(array.buffers[0]);
    return ((static_cast<unsigned>(bytes[row / 8]) >> static_cast<unsigned>(row % 8)) & 1U) == 0U;
}

} // namespace

TEST(DescriptorArrowTest, RoundTripsScalarBatchThroughRecordBatch) {
    SchemaBuilder builder;
    builder.Add(descriptor::Definition{"MW", ValueKind::FLOAT, "mordred:constitutional"});
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:atom_count"});
    const auto schema = builder.Build();

    RowBuilder row(schema);
    row.Set("MW", descriptor::Value::Float(46.069));
    row.Set("nAtom", descriptor::Value::Int(9));
    const auto batch = Batch::FromDescriptorSets({row.Build()});

    const auto restored = Batch::FromArrow(batch.ToArrow());

    EXPECT_EQ(restored.Size(), 1u);
    EXPECT_EQ(restored.Schema().Definition(0).name, "MW");
    EXPECT_DOUBLE_EQ(restored.FloatColumn("MW")[0], 46.069);
    EXPECT_EQ(restored.IntColumn("nAtom")[0], 9);
}

TEST(DescriptorArrowTest, MapsBoolStringAndMetadataToRecordBatch) {
    const auto batch = scalar_batch_with_missing_values();

    io::ArrowStream stream = batch.ToArrow();
    SchemaHolder schema;
    ArrayHolder array;
    read_export(stream, schema, array);
    const auto metadata = decode_metadata(schema.schema.metadata);

    EXPECT_EQ(metadata.count("vallis.schema_id"), 1u);
    EXPECT_EQ(metadata.count("vallis.descriptor_schema_json"), 1u);
    EXPECT_EQ(metadata.count("vallis.format_version"), 1u);
    // The descriptors follow record_index and title: bool is "b", string large_string.
    EXPECT_STREQ(schema.schema.children[4]->format, "b");
    EXPECT_STREQ(schema.schema.children[5]->format, "U");
}

// oefp kept row ids in oefp.row_ids_json metadata; the title and record_index columns
// replace them, so a batch's row ids are not exported.
TEST(DescriptorArrowTest, ReplacesRowIdsWithTitlesAndRecordIndices) {
    const auto schema = scalar_schema();
    auto batch = Batch::Empty(schema);
    batch.Append(RowBuilder(schema).Build("row-id"), "title", 7);

    io::ArrowStream stream = batch.ToArrow();
    const auto metadata = metadata_of(stream);
    EXPECT_EQ(metadata.count("vallis.row_ids_json"), 0u);
    EXPECT_EQ(metadata.count("oefp.row_ids_json"), 0u);

    const auto restored = Batch::FromArrow(std::move(stream));
    EXPECT_EQ(restored.RowIds(), std::vector<std::string>({""}));
    EXPECT_EQ(restored.Titles(), std::vector<std::string>({"title"}));
    EXPECT_EQ(restored.RecordIndices(), std::vector<std::uint64_t>({7u}));
}

TEST(DescriptorArrowTest, PreservesMissingValuesAsArrowNulls) {
    const auto batch = scalar_batch_with_missing_values();

    io::ArrowStream stream = batch.ToArrow();
    SchemaHolder schema;
    ArrayHolder array;
    read_export(stream, schema, array);
    const ArrowArray& n_atom = *array.array.children[3];
    const ArrowArray& lipinski = *array.array.children[4];

    EXPECT_FALSE(is_null(n_atom, 0));
    EXPECT_TRUE(is_null(n_atom, 1));
    EXPECT_FALSE(is_null(lipinski, 0));
    EXPECT_TRUE(is_null(lipinski, 1));

    const auto restored = Batch::FromArrow(batch.ToArrow());
    EXPECT_EQ(restored.ColumnValidity("nAtom"), std::vector<std::uint8_t>({1u, 0u}));
    EXPECT_EQ(restored.ColumnValidity("Lipinski"), std::vector<std::uint8_t>({1u, 0u}));
}

TEST(DescriptorArrowTest, RejectsAllNullColumnWithWrongArrowType) {
    // An all-null column still has to have its definition's type: nAtom as a string
    // column is refused even though no value would be read.
    const auto schema = scalar_schema();
    auto batch = Batch::Empty(schema);
    batch.Append(RowBuilder(schema).Build());
    batch.Append(RowBuilder(schema).Build());

    expect_invalid(
        [&] {
            (void)Batch::FromArrow(MutatingStream::Wrap(
                batch.ToArrow(), [](ArrowSchema& s) { s.children[3]->format = "u"; }, {}));
        },
        "'nAtom' has Arrow format 'u'");
}

TEST(DescriptorArrowTest, PreservesSchemaForZeroRowBatches) {
    const auto empty = Batch::Empty(scalar_schema());

    io::ArrowStream stream = empty.ToArrow();
    SchemaHolder schema;
    ArrayHolder array;
    read_export(stream, schema, array);
    EXPECT_EQ(array.array.length, 0);

    const auto restored = Batch::FromArrow(empty.ToArrow());
    EXPECT_EQ(restored.Size(), 0u);
    EXPECT_EQ(restored.Schema().SchemaId(), empty.Schema().SchemaId());
    EXPECT_EQ(restored.Schema().Definition(3).name, "Class");
}

TEST(DescriptorArrowTest, PreservesCanonicalIdThroughRecordBatch) {
    SchemaBuilder builder;
    descriptor::Definition mw{"MW", ValueKind::FLOAT, "mordred:constitutional"};
    mw.canonical_id = "quantity:exact_molecular_weight";
    builder.Add(mw);
    builder.Add(descriptor::Definition{"nAtom", ValueKind::INT, "mordred:atom_count"});
    const auto schema = builder.Build();

    RowBuilder row(schema);
    row.Set("MW", descriptor::Value::Float(46.069));
    row.Set("nAtom", descriptor::Value::Int(9));
    const auto batch = Batch::FromDescriptorSets({row.Build()});

    Batch restored = Batch::Empty(schema);
    ASSERT_NO_THROW(restored = Batch::FromArrow(batch.ToArrow()));

    const auto index = restored.Schema().IndexOf("MW");
    EXPECT_EQ(restored.Schema().Definition(index).canonical_id, "quantity:exact_molecular_weight");
    EXPECT_EQ(restored.Schema().SchemaId(), batch.Schema().SchemaId());
}

TEST(DescriptorArrowTest, RoundTripsThroughIpcFile) {
    const TempDescriptorFile path(".arrow");
    const auto batch = scalar_batch_with_missing_values();

    io::write_table(path.String(), batch.ToArrow());
    const auto restored = Batch::FromArrow(io::read_table(path.String()));

    expect_scalar_batch_equal(restored, batch);
}

TEST(DescriptorArrowTest, RoundTripsThroughParquetFile) {
    const TempDescriptorFile path(".parquet");
    const auto batch = scalar_batch_with_missing_values();

    io::write_table(path.String(), batch.ToArrow());
    const auto restored = Batch::FromArrow(io::read_table(path.String()));

    expect_scalar_batch_equal(restored, batch);
}

} // namespace vallis::chem::descriptor::test
