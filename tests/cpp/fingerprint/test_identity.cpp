#include <gtest/gtest.h>

#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/calculator.h"
#include "vallis/chem/descriptor/kallisto.h"
#include "vallis/chem/descriptor/properties.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/morgan.h"
#include "vallis/chem/fingerprint/sparse_batch.h"

#include <oechem.h>

#include <array>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::test {
namespace {

OEChem::OEGraphMol molecule(const std::string& smiles, const std::string& title) {
    OEChem::OEGraphMol mol;
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("cannot parse " + smiles);
    }
    mol.SetTitle(title);
    return mol;
}

// Kallisto skips molecules without 3D coordinates, so the non-empty segments need
// some: explicit hydrogens on a zigzag are enough for it to compute values.
OEChem::OEGraphMol molecule_3d(const std::string& smiles, const std::string& title) {
    auto mol = molecule(smiles, title);
    OEChem::OEAddExplicitHydrogens(mol);
    double offset = 0.0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const std::array<double, 3> coords{offset, (atom->GetIdx() % 2 == 0) ? 0.0 : 0.9, 0.0};
        mol.SetCoords(atom, coords.data());
        offset += 1.1;
    }
    mol.SetDimension(3);
    return mol;
}

std::vector<const OEChem::OEMolBase*> pointers(const std::vector<OEChem::OEGraphMol>& mols) {
    std::vector<const OEChem::OEMolBase*> result;
    for (const auto& mol : mols) {
        // OEGraphMol converts to the OEMolBase it wraps rather than deriving from it.
        const OEChem::OEMolBase& base = mol;
        result.push_back(&base);
    }
    return result;
}

std::vector<std::string> panel_titles() { return {"ethanol", "", "acetic acid", "ethanol"}; }

std::vector<OEChem::OEGraphMol> panel() {
    return {molecule("CCO", "ethanol"), molecule("c1ccccc1", ""),
            molecule("CC(=O)O", "acetic acid"), molecule("CCO", "ethanol")};
}

fingerprint::MorganOptions small_morgan() {
    fingerprint::MorganOptions options;
    options.num_bits = 256;
    return options;
}

} // namespace

TEST(IdentityColumns, StartsEmptyWithOneOffset) {
    const chem::detail::IdentityColumns identity;

    EXPECT_EQ(identity.Size(), 0u);
    EXPECT_EQ(identity.title_offsets, (std::vector<std::int64_t>{0}));
    EXPECT_TRUE(identity.title_data.empty());
    EXPECT_TRUE(identity.record_indices.empty());
}

TEST(IdentityColumns, EmptyAndRepeatedTitlesAreKept) {
    chem::detail::IdentityColumns identity;
    identity.Append("", 0);
    identity.Append("x", 1);
    identity.Append("x", 2);

    ASSERT_EQ(identity.Size(), 3u);
    EXPECT_EQ(identity.Title(0), "");
    EXPECT_EQ(identity.Title(1), "x");
    EXPECT_EQ(identity.Title(2), "x");
    // Arrow's large_string layout: one character buffer and n + 1 int64 offsets.
    EXPECT_EQ(identity.title_offsets, (std::vector<std::int64_t>{0, 0, 1, 2}));
    EXPECT_EQ(identity.title_data, "xx");
    EXPECT_EQ(identity.record_indices, (std::vector<std::uint64_t>{0, 1, 2}));
    EXPECT_THROW((void)identity.Title(3), std::out_of_range);

    // The same titles through a batch's accessors.
    const auto mols = std::vector<OEChem::OEGraphMol>{molecule("CCO", ""), molecule("CCN", "x"),
                                                      molecule("CCC", "x")};
    fingerprint::Batch batch;
    for (std::size_t index = 0; index < mols.size(); ++index) {
        const auto fp = fingerprint::morgan(mols[index], small_morgan());
        if (index == 0) {
            batch = fingerprint::Batch(fp.Spec());
        }
        batch.Append(fp, mols[index].GetTitle(), index);
    }
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"", "x", "x"}));
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2}));
}

TEST(IdentityColumns, TitlesKeepEmbeddedNulBytes) {
    chem::detail::IdentityColumns identity;
    const std::string title("a\0b", 3);
    identity.Append(title, 7);

    EXPECT_EQ(identity.Title(0), title);
    EXPECT_EQ(identity.record_indices, (std::vector<std::uint64_t>{7}));
}

TEST(FingerprintBatchIdentity, FromMoleculesUsesTitlesAndPositions) {
    const auto mols = panel();
    fingerprint::Batch dense;
    fingerprint::SparseBatch sparse;
    fingerprint::CountBatch count;
    for (std::size_t index = 0; index < mols.size(); ++index) {
        const auto& mol = mols[index];
        const auto dense_fp = fingerprint::morgan(mol, small_morgan());
        const auto sparse_fp = fingerprint::morgan_sparse(mol, small_morgan());
        const auto count_fp = fingerprint::morgan_count(mol, small_morgan());
        if (index == 0) {
            dense = fingerprint::Batch(dense_fp.Spec());
            sparse = fingerprint::SparseBatch(sparse_fp.Spec());
            count = fingerprint::CountBatch(count_fp.Spec());
        }
        dense.Append(dense_fp, mol.GetTitle(), index);
        sparse.Append(sparse_fp, mol.GetTitle(), index);
        count.Append(count_fp, mol.GetTitle(), index);
    }

    const std::vector<std::uint64_t> positions{0, 1, 2, 3};
    EXPECT_EQ(dense.Titles(), panel_titles());
    EXPECT_EQ(dense.RecordIndices(), positions);
    EXPECT_EQ(sparse.Titles(), panel_titles());
    EXPECT_EQ(sparse.RecordIndices(), positions);
    EXPECT_EQ(count.Titles(), panel_titles());
    EXPECT_EQ(count.RecordIndices(), positions);
    EXPECT_EQ(dense.Identity().Size(), dense.Size());
    EXPECT_EQ(dense.Identity().Title(2), "acetic acid");
}

TEST(FingerprintBatchIdentity, FromFingerprintsGetsEmptyTitlesAndPositions) {
    const auto mols = panel();
    std::vector<fingerprint::Fingerprint> dense;
    std::vector<fingerprint::SparseFingerprint> sparse;
    std::vector<fingerprint::CountFingerprint> count;
    for (const auto& mol : mols) {
        dense.push_back(fingerprint::morgan(mol, small_morgan()));
        sparse.push_back(fingerprint::morgan_sparse(mol, small_morgan()));
        count.push_back(fingerprint::morgan_count(mol, small_morgan()));
    }

    const std::vector<std::string> empty_titles(mols.size());
    const std::vector<std::uint64_t> positions{0, 1, 2, 3};
    const auto dense_batch = fingerprint::Batch::FromFingerprints(dense);
    const auto sparse_batch = fingerprint::SparseBatch::FromFingerprints(sparse);
    const auto count_batch = fingerprint::CountBatch::FromFingerprints(count);
    EXPECT_EQ(dense_batch.Titles(), empty_titles);
    EXPECT_EQ(dense_batch.RecordIndices(), positions);
    EXPECT_EQ(sparse_batch.Titles(), empty_titles);
    EXPECT_EQ(sparse_batch.RecordIndices(), positions);
    EXPECT_EQ(count_batch.Titles(), empty_titles);
    EXPECT_EQ(count_batch.RecordIndices(), positions);
    EXPECT_TRUE(fingerprint::Batch().Titles().empty());
}

TEST(FingerprintBatchIdentity, RejectedAppendLeavesIdentityUnchanged) {
    const auto mol = molecule("CCO", "ethanol");
    auto batch =
        fingerprint::CountBatch::FromFingerprints({fingerprint::morgan_count(mol, small_morgan())});
    auto other_options = small_morgan();
    other_options.num_bits = 512;
    const auto mismatched = fingerprint::morgan_count(mol, other_options);

    EXPECT_THROW(batch.Append(mismatched, "bad", 1), std::invalid_argument);
    EXPECT_EQ(batch.Size(), 1u);
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{""}));
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0}));
}

TEST(FingerprintBatchIdentity, EqualityComparesIdentity) {
    const auto mol = molecule("CCO", "ethanol");
    const auto sparse_fp = fingerprint::morgan_sparse(mol, small_morgan());
    const auto count_fp = fingerprint::morgan_count(mol, small_morgan());

    fingerprint::SparseBatch sparse_a(sparse_fp.Spec());
    fingerprint::SparseBatch sparse_b(sparse_fp.Spec());
    sparse_a.Append(sparse_fp, "ethanol", 0);
    sparse_b.Append(sparse_fp, "ethanol", 0);
    EXPECT_EQ(sparse_a, sparse_b);
    fingerprint::SparseBatch sparse_retitled(sparse_fp.Spec());
    sparse_retitled.Append(sparse_fp, "other", 0);
    EXPECT_NE(sparse_a, sparse_retitled);
    fingerprint::SparseBatch sparse_renumbered(sparse_fp.Spec());
    sparse_renumbered.Append(sparse_fp, "ethanol", 5);
    EXPECT_NE(sparse_a, sparse_renumbered);

    fingerprint::CountBatch count_a(count_fp.Spec());
    fingerprint::CountBatch count_b(count_fp.Spec());
    count_a.Append(count_fp, "ethanol", 0);
    count_b.Append(count_fp);
    EXPECT_NE(count_a, count_b);
    EXPECT_EQ(count_b, fingerprint::CountBatch::FromFingerprints({count_fp}));
}

TEST(DescriptorBatchIdentity, CalculateBatchUsesTitlesAndPositions) {
    const auto mols = panel();
    const descriptor::Calculator calculator(
        {descriptor::SourceEntry(std::make_shared<descriptor::PropertySource>())});

    const auto batch = calculator.CalculateBatch(pointers(mols));

    EXPECT_EQ(batch.Titles(), panel_titles());
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2, 3}));
    // A column projection keeps the rows, so it keeps their identity.
    const auto subset =
        batch.Subset(descriptor::Selection::Names({batch.Schema().Definition(0).name}));
    EXPECT_EQ(subset.Titles(), panel_titles());
    EXPECT_EQ(subset.RecordIndices(), batch.RecordIndices());
}

TEST(DescriptorBatchIdentity, FromDescriptorSetsGetsEmptyTitlesAndPositions) {
    const auto mols = panel();
    const descriptor::Calculator calculator(
        {descriptor::SourceEntry(std::make_shared<descriptor::PropertySource>())});
    std::vector<descriptor::Row> rows;
    rows.reserve(mols.size());
    for (const auto& mol : mols) {
        rows.push_back(calculator.Compute(mol));
    }

    const auto batch = descriptor::Batch::FromDescriptorSets(rows);

    EXPECT_EQ(batch.Titles(), std::vector<std::string>(mols.size()));
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2, 3}));
    // Equality now sees identity: the same rows with titles are a different batch.
    EXPECT_NE(batch, calculator.CalculateBatch(pointers(mols)));
    EXPECT_EQ(batch, descriptor::Batch::FromDescriptorSets(rows));
}

TEST(DescriptorBatchIdentity, LegacyRowsTakeTitlesThroughAppend) {
    descriptor::Spec spec;
    spec.value_type = descriptor::ValueType::STRING;
    spec.source_name = "unit-test";
    auto batch = descriptor::Batch(spec);
    batch.Append(descriptor::Row::FromStrings(spec, {"a"}), "first", 4);
    batch.Append(descriptor::Row::FromStrings(spec, {"b"}));

    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"first", ""}));
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{4, 1}));
}

TEST(AtomBatchIdentity, EmptySegmentKeepsItsTitle) {
    std::vector<OEChem::OEGraphMol> mols;
    mols.push_back(molecule_3d("CCO", "ethanol"));
    OEChem::OEGraphMol empty;
    empty.SetTitle("empty");
    mols.push_back(empty);
    mols.push_back(molecule_3d("CO", "methanol"));

    const auto batch = descriptor::KallistoAtomSource().CalculateBatch(pointers(mols));

    ASSERT_EQ(batch.Size(), 3u);
    EXPECT_GT(batch.SegmentAtomCount(0), 0u);
    EXPECT_EQ(batch.SegmentAtomCount(1), 0u);
    EXPECT_GT(batch.SegmentAtomCount(2), 0u);
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"ethanol", "empty", "methanol"}));
    EXPECT_EQ(batch.Titles()[1], "empty");
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2}));

    const auto single = descriptor::kallisto_atom_batch(mols[2], std::nullopt);
    EXPECT_EQ(single.Titles(), (std::vector<std::string>{"methanol"}));
    EXPECT_EQ(single.RecordIndices(), (std::vector<std::uint64_t>{0}));
}

TEST(BondBatchIdentity, EmptySegmentKeepsItsTitle) {
    std::vector<OEChem::OEGraphMol> mols;
    mols.push_back(molecule_3d("CCO", "ethanol"));
    OEChem::OEGraphMol empty;
    empty.SetTitle("empty");
    mols.push_back(empty);
    mols.push_back(molecule_3d("CO", "methanol"));

    const auto batch = descriptor::kallisto_bond_batch(pointers(mols));

    ASSERT_EQ(batch.Size(), 3u);
    EXPECT_EQ(batch.SegmentBondCount(1), 0u);
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"ethanol", "empty", "methanol"}));
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2}));

    auto appended = descriptor::BondBatch::Empty(descriptor::kallisto_bond_schema());
    appended.Append(descriptor::BondRow::Empty(descriptor::kallisto_bond_schema()));
    EXPECT_EQ(appended.Titles(), (std::vector<std::string>{""}));
    EXPECT_EQ(appended.RecordIndices(), (std::vector<std::uint64_t>{0}));
}

} // namespace vallis::chem::test
