#include <gtest/gtest.h>

#include <filesystem>
#include <string>
#include <utility>

#include <oebio.h>
#include <oechem.h>

#include "maestro_test_support.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro_design_unit_reader.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/maestro_writer.h"
#include "vallis/chem/io/oechem_config.h"
#include "vallis/chem/io/read_status.h"

namespace vallis::chem::io::maestro::test {

namespace {

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

// Reads the first molecule of a fixture as one CT block.
OEChem::OEGraphMol read_first(const std::string& path) {
    MaestroReader reader(path);
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(mol)));
    return mol;
}

} // namespace

TEST(MaestroReaderTest, ReadSingleMolecule) {
    MaestroReader reader(data_path("simple.mae"));
    OEChem::OEMol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.NumAtoms(), 9);
    EXPECT_STREQ(mol.GetTitle(), "Ethanol");
    ASSERT_FALSE(reader.Read(mol)); // EOF
}

TEST(MaestroReaderTest, ReadMultipleMolecules) {
    MaestroReader reader(data_path("multi.mae"));
    OEChem::OEMol mol;
    int count = 0;
    while (reader.Read(mol)) count++;
    EXPECT_EQ(count, 2);
}

TEST(MaestroReaderTest, DefaultConfTestNoGrouping) {
    // With default conf test, conformers.mae should yield 2 separate molecules
    MaestroReader reader(data_path("conformers.mae"));
    OEChem::OEMol mol;
    int count = 0;
    while (reader.Read(mol)) {
        EXPECT_EQ(mol.NumConfs(), 1);
        count++;
    }
    EXPECT_EQ(count, 2);
}

TEST(MaestroReaderTest, IsomericConfTestGrouping) {
    // With the isomeric conformer test, conformers.mae should yield 1 mol with 2 confs
    ReaderConfig cfg;
    cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
    MaestroReader reader(data_path("conformers.mae"), cfg);
    OEChem::OEMol mol;
    int count = 0;
    while (reader.Read(mol)) count++;
    EXPECT_EQ(count, 1);
    EXPECT_EQ(mol.NumConfs(), 2);
}

TEST(MaestroReaderTest, PerceptionViaConfig) {
    ReaderConfig cfg;
    cfg.SetPerception(PERCEPTION_NONE);
    MaestroReader reader(data_path("simple.mae"), cfg);
    EXPECT_EQ(reader.GetPerception(), PERCEPTION_NONE);
    OEChem::OEMol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.NumAtoms(), 9);
}

TEST(MaestroReaderTest, TagFormatViaConfig) {
    ReaderConfig cfg;
    cfg.SetTags(TAG_NAME);
    MaestroReader reader(data_path("simple.mae"), cfg);
    EXPECT_EQ(reader.GetTagFormat(), TAG_NAME);
}

TEST(MaestroReaderTest, GetConfig) {
    ReaderConfig cfg;
    cfg.SetTags(TAG_NAME);
    cfg.SetPerception(PERCEPTION_NONE);
    MaestroReader reader(data_path("simple.mae"), cfg);
    auto config = reader.GetConfig();
    EXPECT_EQ(config.GetTags(), TAG_NAME);
    EXPECT_EQ(config.GetPerception(), PERCEPTION_NONE);
}

TEST(MaestroReaderTest, GzipFile) {
    MaestroReader reader(data_path("simple.mae.gz"));
    OEChem::OEMol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.NumAtoms(), 9);
}

TEST(MaestroReaderTest, MoveConstruct) {
    MaestroReader reader1(data_path("simple.mae"));
    MaestroReader reader2(std::move(reader1));
    OEChem::OEMol mol;
    ASSERT_TRUE(reader2.Read(mol));
    EXPECT_EQ(mol.NumAtoms(), 9);
}

// read_maestro free function tests
TEST(ReadMaestroTest, SingleMolOverload) {
    OEChem::OEGraphMol mol;
    bool ok = read_maestro(data_path("simple.mae"), mol);
    ASSERT_TRUE(ok);
    EXPECT_EQ(mol.NumAtoms(), 9);
    EXPECT_STREQ(mol.GetTitle(), "Ethanol");
}

TEST(ReadMaestroTest, IteratorOverload) {
    auto reader = read_maestro(data_path("multi.mae"));
    int count = 0;
    OEChem::OEMol mol;
    while (reader.Read(mol)) count++;
    EXPECT_EQ(count, 2);
}

TEST(ReadMaestroTest, SingleMolEOF) {
    OEChem::OEGraphMol mol;
    // Reading from a file that doesn't exist
    bool ok = false;
    try {
        ok = read_maestro("/nonexistent.mae", mol);
    } catch (...) {
        ok = false;
    }
    EXPECT_FALSE(ok);
}

TEST(MaestroReaderTest, ConfigNumThreadsDefault) {
    ReaderConfig cfg;
    EXPECT_EQ(cfg.GetNumThreads(), detail::default_num_threads());
}

TEST(MaestroReaderTest, ConfigNumThreadsZeroTreatedAsOne) {
    ReaderConfig cfg;
    cfg.SetNumThreads(0);
    MaestroReader reader(data_path("simple.mae"), cfg);
    auto config = reader.GetConfig();
    EXPECT_EQ(config.GetNumThreads(), 1U);
}

TEST(MaestroReaderTest, DefaultPerceptionIsReduced) {
    ReaderConfig cfg;
    EXPECT_EQ(cfg.GetPerception(), PERCEPTION_DEFAULT);
    EXPECT_TRUE(cfg.GetPerception() & PERCEPTION_RINGS);
    EXPECT_TRUE(cfg.GetPerception() & PERCEPTION_IMPLICIT_HYDROGENS);
    EXPECT_TRUE(cfg.GetPerception() & PERCEPTION_FORMAL_CHARGES);
    EXPECT_FALSE(cfg.GetPerception() & PERCEPTION_CONNECTIVITY);
    EXPECT_FALSE(cfg.GetPerception() & PERCEPTION_BOND_ORDERS);
}

TEST(MaestroReaderTest, GroupsConformersFromConfig) {
    // oemaestro's IsomericConfTestGrouping at 8410083: conformers.mae groups into one
    // molecule with two conformers. The sequential and threaded paths group separately.
    for (const unsigned int num_threads : {1U, 4U}) {
        SCOPED_TRACE("num_threads " + std::to_string(num_threads));
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
        MaestroReader reader(data_path("conformers.mae"), cfg);
        EXPECT_EQ(reader.GetConfig().GetConfTest(), oechem::CONF_TEST_ISOMERIC);
        OEChem::OEMol mol;
        int count = 0;
        while (reader.Read(mol)) {
            EXPECT_EQ(mol.NumConfs(), 2U);
            count++;
        }
        EXPECT_EQ(count, 1);
    }
}

TEST(MaestroReaderTest, LastGroupAtEndOfFileIsReturned) {
    // Two groups, so the final one is the group held back while the reader looked
    // ahead for a CT block that ends the group, and found end of file instead.
    const ScopedTestDir tmp("vallis_maestro_reader_");
    const auto ethanol = read_first(data_path("multi.mae"));
    OEChem::OEGraphMol methane;
    {
        MaestroReader reader(data_path("multi.mae"));
        ASSERT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(methane)));
        ASSERT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(methane)));
    }
    ASSERT_STREQ(methane.GetTitle(), "Methane");
    const auto path = tmp.File("two_groups.mae");
    {
        MaestroWriter writer(path);
        ASSERT_TRUE(writer.Write(ethanol));
        ASSERT_TRUE(writer.Write(ethanol));
        ASSERT_TRUE(writer.Write(methane));
        ASSERT_TRUE(writer.Write(methane));
        writer.Close();
    }

    for (const unsigned int num_threads : {1U, 4U}) {
        SCOPED_TRACE("num_threads " + std::to_string(num_threads));
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);

        MaestroReader reader(path, cfg);
        OEChem::OEMol mol;
        ASSERT_TRUE(reader.Read(mol));
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
        EXPECT_EQ(mol.NumConfs(), 2U);
        ASSERT_TRUE(reader.Read(mol));
        EXPECT_STREQ(mol.GetTitle(), "Methane");
        EXPECT_EQ(mol.NumConfs(), 2U);
        EXPECT_FALSE(reader.Read(mol));

        // A file that holds one group, which therefore also ends at end of file.
        MaestroReader single(data_path("conformers.mae"), cfg);
        ASSERT_TRUE(single.Read(mol));
        EXPECT_EQ(mol.NumConfs(), 2U);
        EXPECT_FALSE(single.Read(mol));
    }
}

TEST(MaestroReaderTest, GroupingKeepsGroupBeforeCorruptBlock) {
    // Block 1 fails to parse while the reader looks ahead from block 0 (Ethanol) for a
    // block that ends its group. The group is complete, so it is returned, and the
    // error is reported by the next read.
    for (const unsigned int num_threads : {1U, 4U}) {
        SCOPED_TRACE("num_threads " + std::to_string(num_threads));
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);

        MaestroReader trying(data_path("corrupt_second_ct.mae"), cfg);
        OEChem::OEMol mol;
        ASSERT_EQ(trying.TryRead(mol).status, ReadStatus::OK);
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
        EXPECT_EQ(mol.NumAtoms(), 3U);
        EXPECT_EQ(mol.NumConfs(), 1U);
        const ReadResult error = trying.TryRead(mol);
        EXPECT_EQ(error.status, ReadStatus::RECORD_ERROR);
        EXPECT_FALSE(error.message.empty());
        EXPECT_EQ(trying.TryRead(mol).status, ReadStatus::END_OF_STREAM);

        MaestroReader throwing(data_path("corrupt_second_ct.mae"), cfg);
        ASSERT_TRUE(throwing.Read(mol));
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
        EXPECT_THROW(throwing.Read(mol), io::FormatError);
    }
}

TEST(MaestroReaderTest, HeaderOnlyFileReadsNothing) {
    const ScopedTestDir tmp("vallis_maestro_reader_");
    const auto path = tmp.File("empty.mae");
    {
        MaestroWriter writer(path);
        writer.Close();
    }
    // The header block is there, so this is a header-only file, not an empty one.
    ASSERT_GT(std::filesystem::file_size(path), 0U);

    for (const unsigned int num_threads : {1U, 4U}) {
        SCOPED_TRACE("num_threads " + std::to_string(num_threads));
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        OEChem::OEMol mol;
        MaestroReader reader(path, cfg);
        EXPECT_FALSE(reader.Read(mol));
        MaestroReader trying(path, cfg);
        EXPECT_EQ(trying.TryRead(mol).status, ReadStatus::END_OF_STREAM);
    }
}

TEST(MaestroReaderTest, AbandonedThreadedReaderShutsDown) {
    // The queues hold 2 * num_threads = 8 items, so with 100 CT blocks the producer
    // and workers are blocked mid-file when the reader is destroyed. A missed wake-up
    // hangs here, and ctest's TIMEOUT turns the hang into a failure.
    const ScopedTestDir tmp("vallis_maestro_reader_");
    const auto ethanol = read_first(data_path("simple.mae"));
    const auto path = tmp.File("many.mae");
    {
        MaestroWriter writer(path);
        for (int i = 0; i < 100; ++i) {
            ASSERT_TRUE(writer.Write(ethanol));
        }
        writer.Close();
    }

    ReaderConfig cfg;
    cfg.SetNumThreads(4);
    ReaderConfig sequential;
    sequential.SetNumThreads(1);
    // Abandon at once (threads still starting), after one molecule (threads busy), and
    // after one molecule and a sequential pass over the whole file. That pass takes far
    // longer than filling 16 queue slots, so by its end the producer waits on a full
    // input queue and each worker on a full output queue.
    for (int round = 0; round < 9; ++round) {
        MaestroReader reader(path, cfg);
        if (round % 3 == 0) continue;
        OEChem::OEMol mol;
        ASSERT_TRUE(reader.Read(mol));
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
        if (round % 3 == 2) {
            MaestroReader pass(path, sequential);
            int count = 0;
            while (pass.Read(mol)) count++;
            EXPECT_EQ(count, 100);
        }
    }
}

TEST(MaestroReaderTest, CloseMidThreadedReadShutsDown) {
    // As in AbandonedThreadedReaderShutsDown, the producer and workers are blocked on
    // full queues when Close runs. A missed wake-up hangs here.
    const ScopedTestDir tmp("vallis_maestro_reader_");
    const auto ethanol = read_first(data_path("simple.mae"));
    const auto path = tmp.File("many.mae");
    {
        MaestroWriter writer(path);
        for (int i = 0; i < 100; ++i) {
            ASSERT_TRUE(writer.Write(ethanol));
        }
        writer.Close();
    }

    ReaderConfig cfg;
    cfg.SetNumThreads(4);
    ReaderConfig sequential;
    sequential.SetNumThreads(1);
    for (int round = 0; round < 3; ++round) {
        MaestroReader reader(path, cfg);
        OEChem::OEMol mol;
        if (round > 0) {
            ASSERT_TRUE(reader.Read(mol));
        }
        if (round == 2) {
            MaestroReader pass(path, sequential);
            while (pass.Read(mol)) {
            }
        }
        reader.Close();
        EXPECT_FALSE(reader.Read(mol));
        EXPECT_EQ(reader.GetConfig().GetNumThreads(), 4U);
    }
}

TEST(MaestroReaderTest, CloseTwiceIsHarmless) {
    for (const unsigned int num_threads : {1U, 4U}) {
        SCOPED_TRACE("num_threads " + std::to_string(num_threads));
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        MaestroReader reader(data_path("multi.mae"), cfg);
        reader.Close();
        reader.Close();
        OEChem::OEMol mol;
        EXPECT_FALSE(reader.Read(mol));
    }
}

TEST(MaestroReaderTest, ReadAfterCloseReportsEndOfInput) {
    for (const unsigned int num_threads : {1U, 4U}) {
        SCOPED_TRACE("num_threads " + std::to_string(num_threads));
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
        MaestroReader reader(data_path("multi.mae"), cfg);
        OEChem::OEMol mol;
        ASSERT_TRUE(reader.Read(mol));
        reader.Close();
        EXPECT_FALSE(reader.Read(mol));
        OEChem::OEGraphMol graph;
        EXPECT_FALSE(reader.Read(static_cast<OEChem::OEMolBase&>(graph)));
        EXPECT_EQ(reader.TryRead(mol).status, ReadStatus::END_OF_STREAM);
        EXPECT_EQ(reader.TryRead(static_cast<OEChem::OEMolBase&>(graph)).status,
                  ReadStatus::END_OF_STREAM);
    }
}

TEST(MaestroReaderTest, CloseDropsHeldReadAheadError) {
    // The grouped read holds block 1's parse error for the next read; Close discards it.
    for (const unsigned int num_threads : {1U, 4U}) {
        SCOPED_TRACE("num_threads " + std::to_string(num_threads));
        ReaderConfig cfg;
        cfg.SetNumThreads(num_threads);
        cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
        MaestroReader reader(data_path("corrupt_second_ct.mae"), cfg);
        OEChem::OEMol mol;
        ASSERT_TRUE(reader.Read(mol));
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
        reader.Close();
        EXPECT_NO_THROW(EXPECT_FALSE(reader.Read(mol)));
        EXPECT_EQ(reader.TryRead(mol).status, ReadStatus::END_OF_STREAM);
    }
}

TEST(MaestroReaderTest, EveryOneCallOverloadCompilesAndWorks) {
    const ScopedTestDir tmp("vallis_maestro_reader_");
    const std::string simple = data_path("simple.mae");
    const std::string multi = data_path("multi.mae");
    ReaderConfig name_tags;
    name_tags.SetTags(TAG_NAME);

    // read_maestro: the two reader overloads.
    {
        auto reader = read_maestro(multi);
        OEChem::OEMol mol;
        int count = 0;
        while (reader.Read(mol)) count++;
        EXPECT_EQ(count, 2);
    }
    {
        OEPlatform::oeifstream ifs(multi);
        auto reader = read_maestro(ifs, name_tags);
        EXPECT_EQ(reader.GetTagFormat(), TAG_NAME);
        OEChem::OEMol mol;
        int count = 0;
        while (reader.Read(mol)) count++;
        EXPECT_EQ(count, 2);
    }
    // read_maestro: the two single-molecule overloads.
    {
        OEChem::OEGraphMol mol;
        EXPECT_TRUE(read_maestro(simple, mol, name_tags));
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
    }
    {
        OEPlatform::oeifstream ifs(simple);
        OEChem::OEGraphMol mol;
        EXPECT_TRUE(read_maestro(ifs, mol));
        EXPECT_EQ(mol.NumAtoms(), 9U);
    }

    // write_maestro: path and oeofstream, with and without a config.
    const auto ethanol = read_first(simple);
    const WriterConfig wcfg(TAG_ALL, WRITE_CREATE);
    const auto by_path = tmp.File("by_path.mae");
    const auto by_path_cfg = tmp.File("by_path_cfg.mae");
    const auto by_stream = tmp.File("by_stream.mae");
    const auto by_stream_cfg = tmp.File("by_stream_cfg.mae");
    EXPECT_TRUE(write_maestro(by_path, ethanol));
    EXPECT_TRUE(write_maestro(by_path_cfg, ethanol, wcfg));
    {
        OEPlatform::oeofstream ofs(by_stream);
        EXPECT_TRUE(write_maestro(ofs, ethanol));
    }
    {
        OEPlatform::oeofstream ofs(by_stream_cfg);
        EXPECT_TRUE(write_maestro(ofs, ethanol, wcfg));
    }
    for (const auto& written : {by_path, by_path_cfg, by_stream, by_stream_cfg}) {
        SCOPED_TRACE(written);
        OEChem::OEGraphMol mol;
        ASSERT_TRUE(read_maestro(written, mol));
        EXPECT_STREQ(mol.GetTitle(), "Ethanol");
        EXPECT_EQ(mol.NumAtoms(), 9U);
    }

    // read_maestro_design_unit: the two reader overloads and the two single-unit ones.
    {
        auto reader = read_maestro_design_unit(multi);
        OEBio::OEDesignUnit du;
        int count = 0;
        while (reader.Read(du)) count++;
        EXPECT_EQ(count, 2);
    }
    {
        OEPlatform::oeifstream ifs(multi);
        auto reader = read_maestro_design_unit(ifs, name_tags);
        EXPECT_EQ(reader.GetTagFormat(), TAG_NAME);
        OEBio::OEDesignUnit du;
        int count = 0;
        while (reader.Read(du)) count++;
        EXPECT_EQ(count, 2);
    }
    {
        OEBio::OEDesignUnit du;
        EXPECT_TRUE(read_maestro_design_unit(simple, du));
        EXPECT_TRUE(du.HasProtein());
    }
    {
        OEPlatform::oeifstream ifs(simple);
        OEBio::OEDesignUnit du;
        EXPECT_TRUE(read_maestro_design_unit(ifs, du, name_tags));
        EXPECT_TRUE(du.HasProtein());
    }
}

TEST(MaestroReaderTest, MissingFileThrowsFileError) {
    EXPECT_THROW(MaestroReader("does_not_exist.mae"), io::FileError);
    // A stream that was never opened is refused the same way, rather than read as empty.
    OEPlatform::oeifstream unopened;
    EXPECT_THROW(MaestroReader{unopened}, io::FileError);
}

} // namespace vallis::chem::io::maestro::test
