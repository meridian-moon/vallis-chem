#include <gtest/gtest.h>

#include <cstddef>
#include <string>
#include <vector>

#include <oechem.h>

#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/oechem_config.h"

namespace vallis::chem::io::maestro::test {

namespace {

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

std::vector<std::string> read_all_titles(const std::string& path, const ReaderConfig& cfg) {
    MaestroReader reader(path, cfg);
    OEChem::OEMol mol;
    std::vector<std::string> titles;
    while (reader.Read(mol)) {
        titles.emplace_back(mol.GetTitle());
    }
    return titles;
}

std::vector<unsigned int> read_all_atom_counts(const std::string& path, const ReaderConfig& cfg) {
    MaestroReader reader(path, cfg);
    OEChem::OEMol mol;
    std::vector<unsigned int> counts;
    while (reader.Read(mol)) {
        counts.push_back(mol.NumAtoms());
    }
    return counts;
}

} // namespace

TEST(ThreadedReaderTest, IdenticalResultsMultiFile) {
    std::string path = data_path("multi.mae");
    ReaderConfig cfg1;
    cfg1.SetNumThreads(1);
    ReaderConfig cfg4;
    cfg4.SetNumThreads(4);

    auto titles1 = read_all_titles(path, cfg1);
    auto titles4 = read_all_titles(path, cfg4);
    ASSERT_EQ(titles1.size(), titles4.size());
    for (std::size_t i = 0; i < titles1.size(); i++) {
        EXPECT_EQ(titles1[i], titles4[i]) << "Mismatch at index " << i;
    }

    auto counts1 = read_all_atom_counts(path, cfg1);
    auto counts4 = read_all_atom_counts(path, cfg4);
    ASSERT_EQ(counts1.size(), counts4.size());
    for (std::size_t i = 0; i < counts1.size(); i++) {
        EXPECT_EQ(counts1[i], counts4[i]) << "Mismatch at index " << i;
    }
}

TEST(ThreadedReaderTest, IdenticalResultsProtein) {
    std::string path = data_path("protein.mae");
    ReaderConfig cfg1;
    cfg1.SetNumThreads(1);
    ReaderConfig cfg4;
    cfg4.SetNumThreads(4);

    auto titles1 = read_all_titles(path, cfg1);
    auto titles4 = read_all_titles(path, cfg4);
    EXPECT_EQ(titles1, titles4);
}

TEST(ThreadedReaderTest, OrderPreserved) {
    std::string path = data_path("multi.mae");
    ReaderConfig cfg;
    cfg.SetNumThreads(4);

    auto titles = read_all_titles(path, cfg);
    ASSERT_EQ(titles.size(), 2U);
    ReaderConfig cfg1;
    cfg1.SetNumThreads(1);
    auto titles1 = read_all_titles(path, cfg1);
    EXPECT_EQ(titles[0], titles1[0]);
    EXPECT_EQ(titles[1], titles1[1]);
}

TEST(ThreadedReaderTest, ReadMolBase) {
    std::string path = data_path("multi.mae");
    ReaderConfig cfg;
    cfg.SetNumThreads(4);
    MaestroReader reader(path, cfg);
    OEChem::OEGraphMol mol;
    int count = 0;
    while (reader.Read(static_cast<OEChem::OEMolBase&>(mol))) count++;
    EXPECT_EQ(count, 2);
}

TEST(ThreadedReaderTest, MoreThreadsThanCTs) {
    std::string path = data_path("simple.mae");
    ReaderConfig cfg;
    cfg.SetNumThreads(8);
    MaestroReader reader(path, cfg);
    OEChem::OEMol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.NumAtoms(), 9U);
    ASSERT_FALSE(reader.Read(mol));
}

TEST(ThreadedReaderTest, EarlyDestruction) {
    std::string path = data_path("multi.mae");
    ReaderConfig cfg;
    cfg.SetNumThreads(4);
    {
        MaestroReader reader(path, cfg);
        OEChem::OEMol mol;
        reader.Read(mol);
    }
    SUCCEED();
}

TEST(ThreadedReaderTest, SingleThreadUnchanged) {
    std::string path = data_path("simple.mae");
    ReaderConfig cfg;
    cfg.SetNumThreads(1);
    MaestroReader reader(path, cfg);
    OEChem::OEMol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.NumAtoms(), 9U);
    EXPECT_STREQ(mol.GetTitle(), "Ethanol");
}

TEST(ThreadedReaderTest, ConformerGroupingThreaded) {
    std::string path = data_path("conformers.mae");
    ReaderConfig cfg;
    cfg.SetNumThreads(4);
    cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
    MaestroReader reader(path, cfg);
    OEChem::OEMol mol;
    int count = 0;
    while (reader.Read(mol)) count++;
    EXPECT_EQ(count, 1);
    EXPECT_EQ(mol.NumConfs(), 2);
}

} // namespace vallis::chem::io::maestro::test
