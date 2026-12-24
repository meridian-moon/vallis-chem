#include <gtest/gtest.h>

#include "vallis/chem/io.h"

#include <oechem.h>

#include <cstdint>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace vallis::chem::io::test {

class ReaderTest : public ::testing::Test {
protected:
    void SetUp() override {
        tmpdir_ =
            std::filesystem::temp_directory_path() / ("oeio_test_" + std::to_string(getpid()));
        std::filesystem::create_directories(tmpdir_);
    }

    void TearDown() override { std::filesystem::remove_all(tmpdir_); }

    std::string WriteTempFile(int num_mols) {
        std::string path = (tmpdir_ / "test_mols.smi").string();
        OEChem::oemolostream ofs;
        if (!ofs.open(path)) {
            throw std::runtime_error("Failed to open " + path + " for writing");
        }
        ofs.SetFormat(OEChem::OEFormat::SMI);

        for (int i = 0; i < num_mols; i++) {
            OEChem::OEGraphMol mol;
            OEChem::OESmilesToMol(mol, "CCO");
            mol.SetTitle("mol_" + std::to_string(i));
            OEChem::OEWriteMolecule(ofs, mol);
        }

        ofs.close();
        return path;
    }

    std::filesystem::path tmpdir_;
};

TEST_F(ReaderTest, IterateProducesCorrectCount) {
    std::string path = WriteTempFile(2);

    auto range = vallis::chem::io::read(path);
    int count = 0;

    for (auto& mol : range) {
        count++;
    }

    EXPECT_EQ(count, 2);
}

TEST_F(ReaderTest, EmptyFile) {
    std::string path = WriteTempFile(0);

    auto range = vallis::chem::io::read(path);
    int count = 0;

    for (auto& mol : range) {
        count++;
    }

    EXPECT_EQ(count, 0);
}

TEST_F(ReaderTest, MoveSemantics) {
    std::string path = WriteTempFile(2);

    // Test move construction
    Reader range = vallis::chem::io::read(path);
    int count = 0;

    for (auto& mol : range) {
        count++;
    }

    EXPECT_EQ(count, 2);
}

TEST_F(ReaderTest, MoleculeDataPreserved) {
    std::string path = (tmpdir_ / "test_data.smi").string();

    // Write molecules with specific titles and structures
    OEChem::oemolostream ofs;
    ASSERT_TRUE(ofs.open(path));
    ofs.SetFormat(OEChem::OEFormat::SMI);

    OEChem::OEGraphMol mol1;
    OEChem::OESmilesToMol(mol1, "CCO");
    mol1.SetTitle("ethanol");
    OEChem::OEWriteMolecule(ofs, mol1);

    OEChem::OEGraphMol mol2;
    OEChem::OESmilesToMol(mol2, "c1ccccc1");
    mol2.SetTitle("benzene");
    OEChem::OEWriteMolecule(ofs, mol2);

    ofs.close();

    // Read back and verify
    auto range = vallis::chem::io::read(path);
    std::vector<std::string> titles;
    std::vector<unsigned int> atom_counts;

    for (auto& mol : range) {
        titles.emplace_back(mol.GetTitle());
        atom_counts.push_back(mol.NumAtoms());
    }

    ASSERT_EQ(titles.size(), 2);
    EXPECT_EQ(titles[0], "ethanol");
    EXPECT_EQ(titles[1], "benzene");

    ASSERT_EQ(atom_counts.size(), 2);
    EXPECT_EQ(atom_counts[0], 3); // C-C-O
    EXPECT_EQ(atom_counts[1], 6); // benzene ring
}

TEST_F(ReaderTest, DefaultIterationYieldsOEMol) {
    std::string path = WriteTempFile(2);
    auto range = vallis::chem::io::read(path);
    auto it = range.begin();
    ASSERT_NE(it, range.end());
    // Compile-time proof: operator*() returns OEMol&, not OEGraphMol&
    OEChem::OEMol& mol = *it;
    EXPECT_GT(mol.NumAtoms(), 0u);
}

TEST_F(ReaderTest, DefaultIterationPreservesConformers) {
    std::string path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(3UL * mc.NumAtoms());
        mc.GetCoords(c.data());
        mc.NewConf(c.data());         // 2 confs total
        ASSERT_EQ(mc.NumConfs(), 2u); // confirm multi-conformer write before testing read
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto range = vallis::chem::io::read(path);
    auto it = range.begin();
    ASSERT_NE(it, range.end());
    EXPECT_EQ(it->NumConfs(), 2u);
}

TEST_F(ReaderTest, ReadIntoStreamsIntoCallerMolecule) {
    std::string path = WriteTempFile(3);
    auto range = vallis::chem::io::read(path);

    OEChem::OEMol mol;
    int count = 0;
    while (range.ReadInto(mol)) {
        EXPECT_GT(mol.NumAtoms(), 0u);
        ++count;
    }
    EXPECT_EQ(count, 3);
    // Exhausted range returns false again.
    EXPECT_FALSE(range.ReadInto(mol));
}

TEST_F(ReaderTest, ReadIntoOEMolPreservesConformers) {
    std::string path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(3UL * mc.NumAtoms());
        mc.GetCoords(c.data());
        mc.NewConf(c.data()); // 2 confs
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto range = vallis::chem::io::read(path);
    OEChem::OEMol mol;
    ASSERT_TRUE(range.ReadInto(mol));
    EXPECT_EQ(mol.NumConfs(), 2u);
}

TEST_F(ReaderTest, AsOEGraphMolYieldsGraphMol) {
    std::string path = WriteTempFile(2);
    int count = 0;
    for (auto& mol : vallis::chem::io::read(path).As<OEChem::OEGraphMol>()) {
        // Binds to OEGraphMol& only if value_type is OEGraphMol.
        OEChem::OEGraphMol& g = mol;
        EXPECT_GT(g.NumAtoms(), 0u);
        ++count;
    }
    EXPECT_EQ(count, 2);
}

TEST_F(ReaderTest, AsOEMolPreservesConformers) {
    std::string path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(3UL * mc.NumAtoms());
        mc.GetCoords(c.data());
        mc.NewConf(c.data()); // 2 confs
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto typed = vallis::chem::io::read(path).As<OEChem::OEMol>();
    auto it = typed.begin();
    ASSERT_NE(it, typed.end());
    EXPECT_EQ((*it).NumConfs(), 2u);
}

TEST_F(ReaderTest, AsOEQMolReads) {
    std::string path = WriteTempFile(2); // 2 single-conf mols
    int count = 0;
    for (auto& mol : vallis::chem::io::read(path).As<OEChem::OEQMol>()) {
        OEChem::OEQMol& q = mol; // binds only if value_type is OEQMol
        EXPECT_GT(q.NumAtoms(), 0u);
        ++count;
    }
    EXPECT_EQ(count, 2);
}

TEST_F(ReaderTest, AsTypeConstraintTraits) {
    EXPECT_TRUE((std::is_convertible_v<OEChem::OEMol&, OEChem::OEMolBase&>));
    EXPECT_TRUE((std::is_convertible_v<OEChem::OEGraphMol&, OEChem::OEMolBase&>));
    EXPECT_TRUE((std::is_convertible_v<OEChem::OEQMol&, OEChem::OEMolBase&>));
    EXPECT_FALSE((std::is_convertible_v<int&, OEChem::OEMolBase&>));
}

// ============================================================================
// Record indices
// ============================================================================

namespace {

/// Replays a fixed list of read results, so a RECORD_ERROR is reachable without
/// depending on how strict OEChem happens to be.
class ScriptedSource : public Source {
public:
    explicit ScriptedSource(std::vector<ReadResult> script) : script_(std::move(script)) {}

    bool Next(OEChem::OEGraphMol&) override { return false; }

    ReadResult TryNext(OEChem::OEMolBase& mol) override {
        mol.Clear();
        return next_ < script_.size() ? script_[next_++] : read_end();
    }

private:
    std::vector<ReadResult> script_;
    std::size_t next_ = 0;
};

std::string data_file(const char* name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/" + name;
}

} // namespace

TEST(ReaderRecordIndex, CountsReturnedRecords) {
    Reader reader = read(data_file("two_molecules.sdf"));
    std::vector<std::uint64_t> indices;
    for (auto& mol : reader) {
        (void)mol;
        indices.push_back(reader.RecordIndex());
    }
    EXPECT_EQ(indices, (std::vector<std::uint64_t>{0, 1}));
    EXPECT_EQ(reader.RecordsReported(), 2u);
}

TEST(ReaderRecordIndex, CountsEveryReadEntryPoint) {
    Reader reader = read(data_file("two_molecules.sdf"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(reader.ReadInto(mol));
    EXPECT_EQ(reader.RecordIndex(), 0u);
    ASSERT_EQ(reader.TryReadInto(mol).status, ReadStatus::OK);
    EXPECT_EQ(reader.RecordIndex(), 1u);
    // End of stream takes no index.
    EXPECT_FALSE(reader.ReadInto(mol));
    EXPECT_EQ(reader.RecordIndex(), 1u);
    EXPECT_EQ(reader.RecordsReported(), 2u);
}

TEST(ReaderRecordIndex, LenientSdfCountsOnlyWhatOEChemReturns) {
    // OEChem skips the malformed middle record silently, so the reader sees
    // two records and numbers them 0 and 1.
    Reader reader = read(data_file("corrupt_middle_record.sdf"));
    std::vector<std::string> titles;
    std::vector<std::uint64_t> indices;
    for (auto& mol : reader) {
        titles.emplace_back(mol.GetTitle());
        indices.push_back(reader.RecordIndex());
    }
    EXPECT_EQ(titles, (std::vector<std::string>{"ethanol", "methanol"}));
    EXPECT_EQ(indices, (std::vector<std::uint64_t>{0, 1}));
}

TEST(ReaderRecordIndex, RecordErrorTakesAnIndex) {
    Reader reader(std::make_unique<ScriptedSource>(
        std::vector<ReadResult>{read_ok(), read_error("bad record", true), read_ok()}));
    OEChem::OEGraphMol mol;
    std::vector<std::uint64_t> indices;
    for (int i = 0; i < 3; ++i) {
        reader.TryReadInto(mol);
        indices.push_back(reader.RecordIndex());
    }
    EXPECT_EQ(indices, (std::vector<std::uint64_t>{0, 1, 2}));
    EXPECT_EQ(reader.TryReadInto(mol).status, ReadStatus::END_OF_STREAM);
    EXPECT_EQ(reader.RecordIndex(), 2u);
    EXPECT_EQ(reader.RecordsReported(), 3u);
}

TEST(ReaderRecordIndex, ThrowsBeforeTheFirstRecord) {
    Reader reader = read(data_file("two_molecules.sdf"));
    EXPECT_THROW((void)reader.RecordIndex(), std::logic_error);
    EXPECT_EQ(reader.RecordsReported(), 0u);
}

TEST(ReaderRecordIndex, EndOfStreamAloneLeavesNoIndex) {
    Reader reader(std::make_unique<ScriptedSource>(std::vector<ReadResult>{}));
    OEChem::OEGraphMol mol;
    EXPECT_EQ(reader.TryReadInto(mol).status, ReadStatus::END_OF_STREAM);
    EXPECT_THROW((void)reader.RecordIndex(), std::logic_error);
    EXPECT_EQ(reader.RecordsReported(), 0u);
}

TEST(ReaderRecordIndex, SurvivesMove) {
    Reader first = read(data_file("two_molecules.sdf"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(first.ReadInto(mol));
    Reader second = std::move(first);
    ASSERT_TRUE(second.ReadInto(mol));
    EXPECT_EQ(second.RecordIndex(), 1u);
}

TEST(ReaderRecordIndex, GridReadIntoCountsRecords) {
    Reader reader = read(data_file("single_grid.cube"));
    OEChem::OEMol mol;
    OESystem::OEScalarGrid grid;
    int n = -1;
    ASSERT_TRUE(reader.ReadInto(mol, {&grid}, &n));
    EXPECT_EQ(n, 1);
    EXPECT_EQ(reader.RecordIndex(), 0u);
    // End of stream takes no index.
    EXPECT_FALSE(reader.ReadInto(mol, {&grid}, &n));
    EXPECT_EQ(reader.RecordIndex(), 0u);
    EXPECT_EQ(reader.RecordsReported(), 1u);
}

// The index is the source position, so a failure in a step after the Source
// reported a record does not give it back: the next record keeps its own.
TEST(ReaderRecordIndex, LaterStepFailureKeepsSourcePositions) {
    Reader reader(
        std::make_unique<ScriptedSource>(std::vector<ReadResult>{read_ok(), read_ok(), read_ok()}));
    OEChem::OEGraphMol mol;
    std::vector<std::uint64_t> converted;
    for (int i = 0; i < 3; ++i) {
        ASSERT_EQ(reader.TryReadInto(mol).status, ReadStatus::OK);
        try {
            // Stands in for a conversion step that fails on the second record.
            if (i == 1) throw std::runtime_error("conversion failed");
            converted.push_back(reader.RecordIndex());
        } catch (const std::runtime_error&) {
            EXPECT_EQ(reader.RecordsReported(), 2u);
        }
    }
    EXPECT_EQ(converted, (std::vector<std::uint64_t>{0, 2}));
    EXPECT_EQ(reader.RecordsReported(), 3u);
}

} // namespace vallis::chem::io::test
