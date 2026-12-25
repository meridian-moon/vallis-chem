#include <gtest/gtest.h>

#include <any>
#include <cstddef>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <oechem.h>
#include <oesystem.h>

#include "maestro_test_support.h"
#include "support/fixtures.h"
#include "vallis/chem/io.h"
#include "vallis/chem/io/maestro_handler.h"

namespace vallis::chem::io {
void force_link_maestro_handler();

namespace maestro::test {

namespace {

using vallis::chem::io::test::CapturedWarnings;
using vallis::chem::io::test::count_of;

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

/// Title and atom count of one molecule, enough to tell molecules apart in these fixtures.
struct Summary {
    std::string title;
    unsigned int num_atoms = 0;
    unsigned int num_confs = 0;
    bool operator==(const Summary& other) const {
        return title == other.title && num_atoms == other.num_atoms && num_confs == other.num_confs;
    }
};

std::vector<Summary> read_oemols(const std::string& path, const std::any& config = {}) {
    std::vector<Summary> out;
    for (auto& mol : io::read(path, config))
        out.push_back({mol.GetTitle(), mol.NumAtoms(), mol.NumConfs()});
    return out;
}

std::vector<Summary> read_graph_mols(const std::string& path, const std::any& config = {}) {
    std::vector<Summary> out;
    for (auto& mol : io::read(path, config).As<OEChem::OEGraphMol>())
        out.push_back({mol.GetTitle(), mol.NumAtoms(), 1U});
    return out;
}

std::unique_ptr<Source> make_source(const std::string& path, const std::any& config = {}) {
    const FormatHandler* handler = FormatRegistry::Instance().Lookup(path);
    if (handler == nullptr) return nullptr;
    return handler->MakeReader(path, config);
}

} // namespace

class MaestroHandlerTest : public ::testing::Test {
protected:
    void SetUp() override { force_link_maestro_handler(); }

    ScopedTestDir tmp_{"vallis_maestro_handler_"};
};

TEST_F(MaestroHandlerTest, RegisteredForTheThreeExtensions) {
    const FormatInfo info = builtin::MaestroHandler().Info();
    EXPECT_EQ(info.name, "Maestro");
    EXPECT_EQ(info.extensions, (std::vector<std::string>{".mae.gz", ".maegz", ".mae"}));
    EXPECT_EQ(info.description, "Schrodinger Maestro format");
    EXPECT_TRUE(info.supports_read);
    EXPECT_TRUE(info.supports_write);
    EXPECT_FALSE(info.supports_threaded_read);
    EXPECT_FALSE(info.supports_threaded_write);

    for (const char* name : {"a.mae", "a.mae.gz", "a.maegz", "A.MAE.GZ"}) {
        const FormatHandler* handler = FormatRegistry::Instance().Lookup(name);
        ASSERT_NE(handler, nullptr) << name;
        EXPECT_EQ(handler->Info().name, "Maestro") << name;
    }
}

TEST_F(MaestroHandlerTest, RoundTripsEachExtensionThroughRegistry) {
    const auto expected = read_oemols(data_path("simple.mae"));
    ASSERT_FALSE(expected.empty());
    for (const char* name : {"out.mae", "out.mae.gz", "out.maegz", "OUT.MAE.GZ"}) {
        SCOPED_TRACE(name);
        const auto path = tmp_.File(name);
        {
            auto writer = io::write(path);
            for (auto& mol : io::read(data_path("simple.mae"))) ASSERT_TRUE(writer.Append(mol));
            writer.Close();
        }
        EXPECT_EQ(read_oemols(path), expected);
    }
}

TEST_F(MaestroHandlerTest, NextStopsAtCorruptRecordWithOneWarning) {
    auto source = make_source(data_path("corrupt_second_ct.mae"));
    ASSERT_NE(source, nullptr);
    OEChem::OEGraphMol mol;
    std::string warnings;
    {
        CapturedWarnings captured;
        EXPECT_TRUE(source->Next(mol));
        EXPECT_FALSE(source->Next(mol));
        EXPECT_EQ(mol.NumAtoms(), 0U);
        EXPECT_FALSE(source->Next(mol));
        warnings = captured.Str();
    }
    EXPECT_EQ(count_of(warnings, "Warning"), 1U) << warnings;
    EXPECT_NE(warnings.find("io: Maestro record 1 in " + data_path("corrupt_second_ct.mae") +
                            " could not be read: "),
              std::string::npos)
        << warnings;
}

TEST_F(MaestroHandlerTest, GroupingNextStopsAtCorruptRecord) {
    // With a grouping conf_test, block 1 fails while the reader looks ahead from block 0.
    // Block 0 is still returned, and the warning names the bad block, not block 0.
    oechem::ReaderConfig cfg;
    cfg.conf_test = oechem::CONF_TEST_ISOMERIC;
    const std::string path = data_path("corrupt_second_ct.mae");
    auto reader = io::read(path, cfg);
    OEChem::OEMol mol;
    std::string warnings;
    {
        CapturedWarnings captured;
        EXPECT_TRUE(reader.ReadInto(mol));
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
        EXPECT_FALSE(reader.ReadInto(mol));
        EXPECT_EQ(mol.NumAtoms(), 0U);
        EXPECT_FALSE(reader.ReadInto(mol));
        warnings = captured.Str();
    }
    EXPECT_EQ(count_of(warnings, "Warning"), 1U) << warnings;
    EXPECT_NE(warnings.find("io: Maestro record 1 in " + path + " could not be read: "),
              std::string::npos)
        << warnings;
}

TEST_F(MaestroHandlerTest, TryNextReportsRecordErrorThenEnd) {
    // The OEGraphMol path and the OEMol path report the error the same way. The default
    // config does not group, so the OEMol path reads one CT block per record here;
    // GroupingNextStopsAtCorruptRecord covers a grouping conf_test.
    for (const bool grouping : {false, true}) {
        SCOPED_TRACE(grouping ? "OEMol" : "OEGraphMol");
        auto source = make_source(data_path("corrupt_second_ct.mae"));
        ASSERT_NE(source, nullptr);
        EXPECT_FALSE(source->CanResynchronize());
        EXPECT_FALSE(source->Position().has_value());

        OEChem::OEMol oemol;
        OEChem::OEGraphMol graph_mol;
        OEChem::OEMolBase& mol = grouping ? static_cast<OEChem::OEMolBase&>(oemol)
                                          : static_cast<OEChem::OEMolBase&>(graph_mol);
        EXPECT_EQ(source->TryNext(mol).status, ReadStatus::OK);
        const ReadResult error = source->TryNext(mol);
        EXPECT_EQ(error.status, ReadStatus::RECORD_ERROR);
        EXPECT_FALSE(error.resynchronized);
        EXPECT_FALSE(error.message.empty());
        EXPECT_EQ(mol.NumAtoms(), 0U);
        EXPECT_EQ(source->TryNext(mol).status, ReadStatus::END_OF_STREAM);
        EXPECT_FALSE(source->Position().has_value());
    }
}

TEST_F(MaestroHandlerTest, GroupsIntoOEMolAndNotIntoGraphMol) {
    oechem::ReaderConfig cfg;
    cfg.conf_test = oechem::CONF_TEST_ISOMERIC;
    const std::string path = data_path("conformers.mae");

    // MaestroReaderTest.GroupsConformersFromConfig: one molecule with two conformers.
    const auto grouped = read_oemols(path, cfg);
    ASSERT_EQ(grouped.size(), 1U);
    EXPECT_EQ(grouped[0].num_confs, 2U);

    // conf_test is ignored for single-conformer molecules: one per CT block.
    const auto blocks = read_graph_mols(path, cfg);
    ASSERT_EQ(blocks.size(), 2U);
    EXPECT_EQ(blocks[0].num_atoms, grouped[0].num_atoms);
    EXPECT_EQ(blocks[1].num_atoms, grouped[0].num_atoms);
}

TEST_F(MaestroHandlerTest, LastGroupAtEndOfFileIsReturned) {
    // Two groups, so the final one is the group held back while the reader looked
    // ahead for a CT block that ends it and found end of file instead.
    std::vector<OEChem::OEGraphMol> mols;
    for (auto& mol : io::read(data_path("multi.mae")).As<OEChem::OEGraphMol>())
        mols.emplace_back(mol);
    ASSERT_EQ(mols.size(), 2U);
    const auto path = tmp_.File("two_groups.mae");
    {
        auto writer = io::write(path);
        for (const auto& mol : mols) {
            ASSERT_TRUE(writer.Append(mol));
            ASSERT_TRUE(writer.Append(mol));
        }
    }

    // The oechem config reads with the Maestro default thread count; the Maestro
    // configs pin one and four threads.
    oechem::ReaderConfig oechem_cfg;
    oechem_cfg.conf_test = oechem::CONF_TEST_ISOMERIC;
    std::vector<std::pair<std::string, std::any>> configs{{"oechem", oechem_cfg}};
    for (const unsigned int num_threads : {1U, 4U}) {
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
        configs.emplace_back("maestro num_threads " + std::to_string(num_threads), cfg);
    }
    for (const auto& [label, cfg] : configs) {
        SCOPED_TRACE(label);
        const auto grouped = read_oemols(path, cfg);
        ASSERT_EQ(grouped.size(), 2U);
        EXPECT_EQ(grouped[0].title, mols[0].GetTitle());
        EXPECT_EQ(grouped[0].num_confs, 2U);
        EXPECT_EQ(grouped[1].title, mols[1].GetTitle());
        EXPECT_EQ(grouped[1].num_confs, 2U);
    }
}

TEST_F(MaestroHandlerTest, HonorsMaestroReaderConfig) {
    OEChem::OEGraphMol mol;
    {
        auto reader = io::read(data_path("simple.mae"));
        ASSERT_TRUE(reader.ReadInto(mol));
    }
    OEChem::OESetSDData(mol, "r_m_pdb_tfactor", "20.0");
    const auto path = tmp_.File("tagged.mae");
    {
        auto writer = io::write(path);
        ASSERT_TRUE(writer.Append(mol));
    }

    OEChem::OEGraphMol full;
    {
        auto reader = io::read(path);
        ASSERT_TRUE(reader.ReadInto(full));
    }
    EXPECT_TRUE(full.HasData("r_m_pdb_tfactor"));

    ReaderConfig cfg;
    cfg.SetTags(TAG_NAME);
    OEChem::OEGraphMol named;
    {
        auto reader = io::read(path, cfg);
        ASSERT_TRUE(reader.ReadInto(named));
    }
    EXPECT_TRUE(named.HasData("pdb_tfactor"));
    EXPECT_FALSE(named.HasData("r_m_pdb_tfactor"));
}

TEST_F(MaestroHandlerTest, HonorsMaestroWriterConfig) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C");
    OEChem::OESetSDData(mol, "foo", "bar");
    const std::string path = tmp_.File("owner.mae");
    {
        auto writer = io::write(path, WriterConfig(TAG_ALL, WRITE_CREATE, "acme"));
        writer.Append(mol);
        writer.Close();
    }
    std::ifstream in(path);
    const std::string text{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    EXPECT_NE(text.find("s_acme_foo"), std::string::npos) << text;
    EXPECT_EQ(text.find("s_user_foo"), std::string::npos) << text;
}

TEST_F(MaestroHandlerTest, WarnsOnUnexpectedConfigType) {
    const auto expected = read_oemols(data_path("simple.mae"));
    std::string warnings;
    {
        CapturedWarnings captured;
        EXPECT_EQ(read_oemols(data_path("simple.mae"), std::any(42)), expected);
        warnings = captured.Str();
    }
    EXPECT_EQ(count_of(warnings, "Warning"), 1U) << warnings;
    EXPECT_NE(
        warnings.find("io: Maestro reader received an unexpected config type; using defaults"),
        std::string::npos)
        << warnings;

    const auto path = tmp_.File("out.mae");
    {
        CapturedWarnings captured;
        {
            auto writer = io::write(path, std::any(42));
            for (auto& mol : io::read(data_path("simple.mae"))) ASSERT_TRUE(writer.Append(mol));
        }
        warnings = captured.Str();
    }
    EXPECT_EQ(count_of(warnings, "Warning"), 1U) << warnings;
    EXPECT_NE(
        warnings.find("io: Maestro writer received an unexpected config type; using defaults"),
        std::string::npos)
        << warnings;
    EXPECT_EQ(read_oemols(path), expected);
}

TEST_F(MaestroHandlerTest, HeaderOnlyFileYieldsNothing) {
    const auto path = tmp_.File("empty.mae");
    std::string warnings;
    {
        CapturedWarnings captured;
        io::write(path).Close();
        EXPECT_TRUE(read_oemols(path).empty());
        EXPECT_TRUE(read_graph_mols(path).empty());
        warnings = captured.Str();
    }
    EXPECT_TRUE(warnings.empty()) << warnings;
}

TEST_F(MaestroHandlerTest, CloseFailureWarnsNamingTheFile) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("unflushed");
    const auto path = tmp_.File("full.mae.gz");
    auto writer = io::write(path);
    std::string warnings;
    {
        CapturedWarnings captured;
        const NoFileGrowth no_growth;
        if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
        // zlib holds a small block in memory, so only closing the gzip file writes it.
        EXPECT_TRUE(writer.Append(mol));
        EXPECT_NO_THROW(writer.Close());
        warnings = captured.Str();
    }
    EXPECT_EQ(count_of(warnings, "Warning"), 1U) << warnings;
    EXPECT_NE(warnings.find(path), std::string::npos) << warnings;
#endif
}

} // namespace maestro::test
} // namespace vallis::chem::io
