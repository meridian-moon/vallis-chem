// oefp's kallisto batch Arrow tests, ported from its long layout (one row per atom or
// bond, a molecule_id column and oefp.kallisto.molecule_count metadata) to
// AtomBatch/BondBatch::ToArrow and FromArrow: one row per molecule, record_index and title
// in place of molecule_id, and atom_index, begin, end and every descriptor as large_list
// columns. Damaged tables are made by altering the exported C structs, as a hostile
// producer could.

#include "arrow_test_support.h"
#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/kallisto.h"
#include "vallis/chem/io/table.h"

#include <gtest/gtest.h>
#include <oechem.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace vallis::chem::descriptor {
namespace {

using ::vallis::chem::test::arrow::expect_invalid;
using ::vallis::chem::test::arrow::MutatingStream;
using ::vallis::chem::test::arrow::with_metadata;
using ::vallis::chem::test::arrow::without_metadata;

// Helper: build a 3D ethane molecule
OEChem::OEGraphMol make_ethane() {
    OEChem::OEGraphMol mol;
    auto* c1 = mol.NewAtom(6); // Carbon
    auto* c2 = mol.NewAtom(6);
    auto* h1 = mol.NewAtom(1); // Hydrogen
    auto* h2 = mol.NewAtom(1);
    auto* h3 = mol.NewAtom(1);
    auto* h4 = mol.NewAtom(1);
    auto* h5 = mol.NewAtom(1);
    auto* h6 = mol.NewAtom(1);

    mol.NewBond(c1, c2, 1);
    mol.NewBond(c1, h1, 1);
    mol.NewBond(c1, h2, 1);
    mol.NewBond(c1, h3, 1);
    mol.NewBond(c2, h4, 1);
    mol.NewBond(c2, h5, 1);
    mol.NewBond(c2, h6, 1);

    constexpr double bohr_to_angstrom = 0.5291772105437147;
    const double cc_dist = 1.54 / bohr_to_angstrom; // C-C in Bohr
    const double ch_dist = 1.09 / bohr_to_angstrom; // C-H in Bohr

    const std::array<double, 3> coords_c1 = {-cc_dist * 0.5, 0.0, 0.0};
    const std::array<double, 3> coords_c2 = {cc_dist * 0.5, 0.0, 0.0};
    const std::array<double, 3> coords_h1 = {-cc_dist * 0.5 - ch_dist, 0.0, 0.0};
    const std::array<double, 3> coords_h2 = {-cc_dist * 0.5, ch_dist * 0.866, ch_dist * 0.5};
    const std::array<double, 3> coords_h3 = {-cc_dist * 0.5, -ch_dist * 0.866, ch_dist * 0.5};
    const std::array<double, 3> coords_h4 = {cc_dist * 0.5 + ch_dist, 0.0, 0.0};
    const std::array<double, 3> coords_h5 = {cc_dist * 0.5, ch_dist * 0.866, -ch_dist * 0.5};
    const std::array<double, 3> coords_h6 = {cc_dist * 0.5, -ch_dist * 0.866, -ch_dist * 0.5};

    mol.SetCoords(c1, coords_c1.data());
    mol.SetCoords(c2, coords_c2.data());
    mol.SetCoords(h1, coords_h1.data());
    mol.SetCoords(h2, coords_h2.data());
    mol.SetCoords(h3, coords_h3.data());
    mol.SetCoords(h4, coords_h4.data());
    mol.SetCoords(h5, coords_h5.data());
    mol.SetCoords(h6, coords_h6.data());

    mol.SetDimension(3);
    return mol;
}

// Helper: build a 2D molecule (ineligible)
OEChem::OEGraphMol make_2d_molecule() {
    OEChem::OEGraphMol mol;
    mol.NewAtom(6); // Carbon
    mol.SetDimension(2);
    return mol;
}

// Helper: build a molecule with Z > 86 (ineligible)
OEChem::OEGraphMol make_heavy_molecule() {
    OEChem::OEGraphMol mol;
    auto* atom = mol.NewAtom(92); // Uranium (Z=92 > 86)
    const std::array<double, 3> coords = {0.0, 0.0, 0.0};
    mol.SetCoords(atom, coords.data());
    mol.SetDimension(3);
    return mol;
}

AtomBatch ethane_atoms() {
    auto mol = make_ethane();
    const OEChem::OEMolBase& base = mol;
    std::vector<const OEChem::OEMolBase*> mols{&base};
    return KallistoAtomSource().CalculateBatch(mols);
}

BondBatch ethane_bonds() {
    auto mol = make_ethane();
    const OEChem::OEMolBase& base = mol;
    std::vector<const OEChem::OEMolBase*> mols{&base};
    return KallistoBondSource().CalculateBatch(mols);
}

/// [valid, skipped, valid]: the middle molecule is ineligible, so its segment is empty.
template <typename Source>
auto batch_with_empty_segment(const OEChem::OEGraphMol& skipped) {
    auto mol1 = make_ethane();
    auto mol3 = make_ethane();
    const OEChem::OEMolBase& base1 = mol1;
    const OEChem::OEMolBase& base2 = skipped;
    const OEChem::OEMolBase& base3 = mol3;
    std::vector<const OEChem::OEMolBase*> mols{&base1, &base2, &base3};
    return Source().CalculateBatch(mols);
}

/// FromArrow of \p batch's export after \p mutate_array and \p mutate_schema, expecting
/// std::invalid_argument naming \p expected.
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

/// A list-of-uint32 column's first list entry made null through a validity bitmap with
/// only bit 0 cleared.
void null_first_list(ArrowArray& column) {
    static const std::array<std::uint8_t, 8> first_null = {0xfe, 0xff, 0xff, 0xff,
                                                           0xff, 0xff, 0xff, 0xff};
    column.buffers[0] = first_null.data();
    column.null_count = 1;
}

/// The same for the list's first value.
void null_first_value(ArrowArray& column) { null_first_list(*column.children[0]); }

std::string temp_path(const std::string& name) {
    return (std::filesystem::temp_directory_path() / name).string();
}

void expect_atoms_equal(const AtomBatch& restored, const AtomBatch& original) {
    ASSERT_EQ(restored.Size(), original.Size());
    EXPECT_EQ(restored.AtomCount(), original.AtomCount());
    for (std::size_t mol = 0; mol < original.Size(); ++mol) {
        EXPECT_EQ(restored.SegmentAtomCount(mol), original.SegmentAtomCount(mol)) << mol;
    }
    EXPECT_EQ(restored.AtomIndices(), original.AtomIndices());
    for (std::size_t col = 0; col < original.Schema().Size(); ++col) {
        EXPECT_EQ(restored.ColumnValidity(col), original.ColumnValidity(col)) << col;
        for (std::size_t i = 0; i < original.AtomCount(); ++i) {
            if (original.ColumnValidity(col)[i] != 0u) {
                EXPECT_DOUBLE_EQ(restored.ColumnValues(col)[i], original.ColumnValues(col)[i]);
            }
        }
    }
    EXPECT_EQ(restored.Schema().SchemaId(), original.Schema().SchemaId());
    EXPECT_EQ(restored, original);
}

void expect_bonds_equal(const BondBatch& restored, const BondBatch& original) {
    ASSERT_EQ(restored.Size(), original.Size());
    EXPECT_EQ(restored.BondCount(), original.BondCount());
    for (std::size_t mol = 0; mol < original.Size(); ++mol) {
        EXPECT_EQ(restored.SegmentBondCount(mol), original.SegmentBondCount(mol)) << mol;
    }
    EXPECT_EQ(restored.BondBegin(), original.BondBegin());
    EXPECT_EQ(restored.BondEnd(), original.BondEnd());
    for (std::size_t col = 0; col < original.Schema().Size(); ++col) {
        EXPECT_EQ(restored.ColumnValidity(col), original.ColumnValidity(col)) << col;
        for (std::size_t i = 0; i < original.BondCount(); ++i) {
            if (original.ColumnValidity(col)[i] != 0u) {
                EXPECT_DOUBLE_EQ(restored.ColumnValues(col)[i], original.ColumnValues(col)[i]);
            }
        }
    }
    EXPECT_EQ(restored.Schema().SchemaId(), original.Schema().SchemaId());
    EXPECT_EQ(restored, original);
}

// Column positions in the exported tables.
constexpr std::int64_t RECORD_INDEX = 0;
constexpr std::int64_t ATOM_INDEX = 2;
constexpr std::int64_t BEGIN = 2;
constexpr std::int64_t END = 3;
constexpr std::int64_t FIRST_ATOM_DESCRIPTOR = 3;
constexpr std::int64_t FIRST_BOND_DESCRIPTOR = 4;

} // namespace

TEST(KallistoBatchArrow, AtomDescriptorRoundTripWithEmptySegments) {
    const auto original = batch_with_empty_segment<KallistoAtomSource>(make_2d_molecule());
    ASSERT_EQ(original.Size(), 3u);
    EXPECT_GT(original.SegmentAtomCount(0), 0u);
    EXPECT_EQ(original.SegmentAtomCount(1), 0u);
    EXPECT_GT(original.SegmentAtomCount(2), 0u);

    const auto restored = AtomBatch::FromArrow(original.ToArrow());
    expect_atoms_equal(restored, original);
    EXPECT_EQ(restored.Schema().SchemaId(), kallisto_atom_schema()->SchemaId())
        << "Round-tripped batch must preserve native schema identity";

    // A fresh native-schema batch accepts every round-tripped segment.
    auto native_batch = AtomBatch::Empty(kallisto_atom_schema());
    EXPECT_NO_THROW(native_batch.Append(AtomRow::Empty(kallisto_atom_schema())));
}

TEST(KallistoBatchArrow, BondDescriptorRoundTripWithEmptySegments) {
    const auto original = batch_with_empty_segment<KallistoBondSource>(make_heavy_molecule());
    ASSERT_EQ(original.Size(), 3u);
    EXPECT_GT(original.SegmentBondCount(0), 0u);
    EXPECT_EQ(original.SegmentBondCount(1), 0u);
    EXPECT_GT(original.SegmentBondCount(2), 0u);

    const auto restored = BondBatch::FromArrow(original.ToArrow());
    expect_bonds_equal(restored, original);
    EXPECT_EQ(restored.Schema().SchemaId(), kallisto_bond_schema()->SchemaId())
        << "Round-tripped batch must preserve native schema identity";

    auto native_batch = BondBatch::Empty(kallisto_bond_schema());
    EXPECT_NO_THROW(native_batch.Append(BondRow::Empty(kallisto_bond_schema())));
}

TEST(KallistoBatchArrow, AtomDescriptorIpcRoundTrip) {
    const auto original = batch_with_empty_segment<KallistoAtomSource>(make_2d_molecule());
    const auto path = temp_path("vallis_kallisto_atom_ipc_test.arrow");
    io::write_table(path, original.ToArrow());
    expect_atoms_equal(AtomBatch::FromArrow(io::read_table(path)), original);
    std::filesystem::remove(path);
}

TEST(KallistoBatchArrow, BondDescriptorIpcRoundTrip) {
    const auto original = batch_with_empty_segment<KallistoBondSource>(make_heavy_molecule());
    const auto path = temp_path("vallis_kallisto_bond_ipc_test.arrow");
    io::write_table(path, original.ToArrow());
    expect_bonds_equal(BondBatch::FromArrow(io::read_table(path)), original);
    std::filesystem::remove(path);
}

// oefp's long layout found columns by position; columns are now found by name, so a
// table whose descriptor columns are in another order reads the same.
TEST(KallistoBatchArrow, AtomDescriptorReadsReorderedColumnsByName) {
    const auto batch = ethane_atoms();
    auto swap = [](auto& node) {
        std::swap(node.children[FIRST_ATOM_DESCRIPTOR], node.children[FIRST_ATOM_DESCRIPTOR + 1]);
    };
    const auto restored = AtomBatch::FromArrow(MutatingStream::Wrap(
        batch.ToArrow(), [&](ArrowSchema& s) { swap(s); }, [&](ArrowArray& a) { swap(a); }));
    EXPECT_EQ(restored, batch);
}

TEST(KallistoBatchArrow, AtomDescriptorRejectsRenamedColumn) {
    const auto batch = ethane_atoms();
    const std::string name = batch.Schema().Definition(0).name;
    expect_rejected(batch, {}, "no '" + name + "' column", [](ArrowSchema& s) {
        s.children[FIRST_ATOM_DESCRIPTOR]->name = "bogus_column";
    });
}

// molecule_id became record_index (uint64).
TEST(KallistoBatchArrow, AtomDescriptorRejectsWrongIdColumnType) {
    expect_rejected(ethane_atoms(), {}, "'record_index' has Arrow format 'l'",
                    [](ArrowSchema& s) { s.children[RECORD_INDEX]->format = "l"; });
}

TEST(KallistoBatchArrow, BondDescriptorReadsReorderedColumnsByName) {
    const auto batch = ethane_bonds();
    auto swap = [](auto& node) {
        std::swap(node.children[FIRST_BOND_DESCRIPTOR], node.children[FIRST_BOND_DESCRIPTOR + 1]);
    };
    const auto restored = BondBatch::FromArrow(MutatingStream::Wrap(
        batch.ToArrow(), [&](ArrowSchema& s) { swap(s); }, [&](ArrowArray& a) { swap(a); }));
    EXPECT_EQ(restored, batch);
}

TEST(KallistoBatchArrow, BondDescriptorRejectsRenamedColumn) {
    const auto batch = ethane_bonds();
    const std::string name = batch.Schema().Definition(0).name;
    expect_rejected(batch, {}, "no '" + name + "' column", [](ArrowSchema& s) {
        s.children[FIRST_BOND_DESCRIPTOR]->name = "bogus_column";
    });
}

TEST(KallistoBatchArrow, BondDescriptorRejectsWrongIdColumnName) {
    expect_rejected(ethane_bonds(), {}, "no 'begin' column",
                    [](ArrowSchema& s) { s.children[BEGIN]->name = "start"; });
}

TEST(KallistoBatchArrow, AtomDescriptorRejectsNullMoleculeId) {
    expect_rejected(
        ethane_atoms(), [](ArrowArray& a) { null_first_list(*a.children[RECORD_INDEX]); },
        "'record_index' holds a null value");
}

TEST(KallistoBatchArrow, AtomDescriptorRejectsNullAtomIndex) {
    const auto batch = ethane_atoms();
    expect_rejected(
        batch, [](ArrowArray& a) { null_first_list(*a.children[ATOM_INDEX]); },
        "'atom_index' holds a null value");
    expect_rejected(
        batch, [](ArrowArray& a) { null_first_value(*a.children[ATOM_INDEX]); },
        "'atom_index' holds a null value");
}

TEST(KallistoBatchArrow, BondDescriptorRejectsNullMoleculeId) {
    expect_rejected(
        ethane_bonds(), [](ArrowArray& a) { null_first_list(*a.children[RECORD_INDEX]); },
        "'record_index' holds a null value");
}

TEST(KallistoBatchArrow, BondDescriptorRejectsNullBegin) {
    expect_rejected(
        ethane_bonds(), [](ArrowArray& a) { null_first_value(*a.children[BEGIN]); },
        "'begin' holds a null value");
}

TEST(KallistoBatchArrow, BondDescriptorRejectsNullEnd) {
    expect_rejected(
        ethane_bonds(), [](ArrowArray& a) { null_first_value(*a.children[END]); },
        "'end' holds a null value");
}

TEST(KallistoBatchArrow, AtomDescriptorParquetRoundTrip) {
    const auto original = batch_with_empty_segment<KallistoAtomSource>(make_2d_molecule());
    const auto path = temp_path("vallis_kallisto_atom_parquet_test.parquet");
    io::write_table(path, original.ToArrow());
    expect_atoms_equal(AtomBatch::FromArrow(io::read_table(path)), original);
    std::filesystem::remove(path);
}

TEST(KallistoBatchArrow, BondDescriptorParquetRoundTrip) {
    const auto original = batch_with_empty_segment<KallistoBondSource>(make_heavy_molecule());
    const auto path = temp_path("vallis_kallisto_bond_parquet_test.parquet");
    io::write_table(path, original.ToArrow());
    expect_bonds_equal(BondBatch::FromArrow(io::read_table(path)), original);
    std::filesystem::remove(path);
}

TEST(KallistoBatchArrow, AtomDescriptorRejectsMissingSchemaMetadata) {
    expect_invalid(
        [] {
            (void)AtomBatch::FromArrow(with_metadata(ethane_atoms().ToArrow(), [](auto& entries) {
                entries.erase("vallis.descriptor_schema_json");
            }));
        },
        "missing vallis.descriptor_schema_json metadata");
}

TEST(KallistoBatchArrow, AtomDescriptorRejectsNoMetadata) {
    expect_invalid([] { (void)AtomBatch::FromArrow(without_metadata(ethane_atoms().ToArrow())); },
                   "missing vallis.descriptor_schema_json metadata");
}

TEST(KallistoBatchArrow, BondDescriptorRejectsMissingSchemaMetadata) {
    expect_invalid(
        [] {
            (void)BondBatch::FromArrow(with_metadata(ethane_bonds().ToArrow(), [](auto& entries) {
                entries.erase("vallis.descriptor_schema_json");
            }));
        },
        "missing vallis.descriptor_schema_json metadata");
}

TEST(KallistoBatchArrow, BondDescriptorRejectsNoMetadata) {
    expect_invalid([] { (void)BondBatch::FromArrow(without_metadata(ethane_bonds().ToArrow())); },
                   "missing vallis.descriptor_schema_json metadata");
}

TEST(KallistoBatchArrow, AtomDescriptorRejectsTamperedSchemaId) {
    expect_invalid(
        [] {
            (void)AtomBatch::FromArrow(with_metadata(ethane_atoms().ToArrow(), [](auto& entries) {
                entries["vallis.schema_id"] = "bogus_schema_id_xyz";
            }));
        },
        "vallis.schema_id");
}

TEST(KallistoBatchArrow, AtomDescriptorRejectsMissingSchemaId) {
    expect_invalid(
        [] {
            (void)AtomBatch::FromArrow(with_metadata(ethane_atoms().ToArrow(), [](auto& entries) {
                entries.erase("vallis.schema_id");
            }));
        },
        "missing vallis.schema_id metadata");
}

TEST(KallistoBatchArrow, BondDescriptorRejectsTamperedSchemaId) {
    expect_invalid(
        [] {
            (void)BondBatch::FromArrow(with_metadata(ethane_bonds().ToArrow(), [](auto& entries) {
                entries["vallis.schema_id"] = "bogus_schema_id_xyz";
            }));
        },
        "vallis.schema_id");
}

TEST(KallistoBatchArrow, BondDescriptorRejectsMissingSchemaId) {
    expect_invalid(
        [] {
            (void)BondBatch::FromArrow(with_metadata(ethane_bonds().ToArrow(), [](auto& entries) {
                entries.erase("vallis.schema_id");
            }));
        },
        "missing vallis.schema_id metadata");
}

} // namespace vallis::chem::descriptor
