#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <system_error>
#include <tuple>
#include <vector>

#include "../../../../src/io/maestro/ct_reader.h"
#include "../../../../src/io/maestro/mol.h"
#include "../../../../src/io/maestro/streams.h"
#include "vallis/chem/io/exceptions.h"

namespace vallis::chem::io::maestro::test {

namespace {

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

// A directory named after the running test, removed when the test ends even if an
// assertion returns early. ctest runs each test in its own process, in parallel
// under -j, so the name keeps tests apart, as CtWriterTest's fixture does.
class ScopedTestDir {
public:
    ScopedTestDir()
        : path_(std::filesystem::temp_directory_path() /
                (std::string("vallis_maestro_ct_reader_") +
                 ::testing::UnitTest::GetInstance()->current_test_info()->name())) {
        std::filesystem::remove_all(path_);
        std::filesystem::create_directories(path_);
    }
    ~ScopedTestDir() {
        std::error_code ec;
        std::filesystem::remove_all(path_, ec);
    }
    ScopedTestDir(const ScopedTestDir&) = delete;
    ScopedTestDir& operator=(const ScopedTestDir&) = delete;
    ScopedTestDir(ScopedTestDir&&) = delete;
    ScopedTestDir& operator=(ScopedTestDir&&) = delete;

    const std::filesystem::path& path() const { return path_; }

private:
    std::filesystem::path path_;
};

// A two-atom CT block whose atom block carries the given partial-charge columns, each
// a "<key> <charge of atom 1> <charge of atom 2>" triple.
std::shared_ptr<std::istream> charged_ct(
    const std::vector<std::tuple<std::string, double, double>>& columns) {
    std::ostringstream text;
    text << "{\n  s_m_m2io_version\n  :::\n  2.0.0\n}\n\nf_m_ct {\n  s_m_title\n  :::\n"
         << "  charged\n  m_atom[2] {\n    i_m_atomic_number\n    r_m_x_coord\n"
         << "    r_m_y_coord\n    r_m_z_coord\n";
    for (const auto& column : columns) text << "    " << std::get<0>(column) << "\n";
    text << "    :::\n";
    for (int atom = 0; atom < 2; ++atom) {
        text << "    " << atom + 1 << (atom == 0 ? " 6 0.0" : " 8 1.2") << " 0.0 0.0";
        for (const auto& column : columns) {
            text << " " << (atom == 0 ? std::get<1>(column) : std::get<2>(column));
        }
        text << "\n";
    }
    text << "    :::\n  }\n}\n";
    return std::make_shared<std::istringstream>(text.str());
}

} // namespace

TEST(CtReaderTest, ReadSimpleMolecule) {
    detail::CtReader reader(data_path("simple.mae"));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.title, "Ethanol");
    EXPECT_EQ(mol.NumAtoms(), 9u);
    EXPECT_EQ(mol.NumBonds(), 8u);
    // Verify first atom is carbon (Z=6)
    EXPECT_EQ(mol.atoms[0].atomic_number, 6);
    EXPECT_NEAR(mol.atoms[0].x, 1.2, 0.001);
    EXPECT_NEAR(mol.atoms[0].y, 0.0, 0.001);
    EXPECT_NEAR(mol.atoms[0].z, 0.0, 0.001);
    // Verify bond indices are 0-based
    EXPECT_EQ(mol.bonds[0].atom1_index, 0);
    EXPECT_EQ(mol.bonds[0].atom2_index, 1);
    EXPECT_EQ(mol.bonds[0].order, 1);
}

TEST(CtReaderTest, ReadMultipleCTs) {
    detail::CtReader reader(data_path("multi.mae"));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol)); // First molecule (Ethanol)
    EXPECT_EQ(mol.title, "Ethanol");
    EXPECT_EQ(mol.NumAtoms(), 9u);
    ASSERT_TRUE(reader.Read(mol)); // Second molecule (Methane)
    EXPECT_EQ(mol.title, "Methane");
    EXPECT_EQ(mol.NumAtoms(), 5u);
    EXPECT_EQ(mol.NumBonds(), 4u);
    ASSERT_FALSE(reader.Read(mol)); // End of file
}

TEST(CtReaderTest, ReadProteinWithResidueInfo) {
    detail::CtReader reader(data_path("protein.mae"));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.title, "Ala-Gly Dipeptide");
    EXPECT_EQ(mol.NumAtoms(), 13u);
    EXPECT_EQ(mol.NumBonds(), 12u);
    bool found_ala = false;
    for (const auto& atom : mol.atoms) {
        if (atom.residue_name.find("ALA") != std::string::npos) {
            found_ala = true;
            EXPECT_EQ(atom.chain_id, "A");
            EXPECT_GT(atom.residue_number, 0);
            break;
        }
    }
    EXPECT_TRUE(found_ala);
    // Verify structural props NOT in properties map
    for (const auto& atom : mol.atoms) {
        EXPECT_EQ(atom.properties.count("i_m_atomic_number"), 0u);
        EXPECT_EQ(atom.properties.count("r_m_x_coord"), 0u);
        EXPECT_EQ(atom.properties.count("s_m_pdb_atom_name"), 0u);
    }
}

TEST(CtReaderTest, ReadsGzipFilename) {
    detail::CtReader reader(data_path("simple.mae.gz"));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.title, "Ethanol");
    EXPECT_EQ(mol.NumAtoms(), 9u);
}

TEST(CtReaderTest, NonExistentFileThrows) {
    EXPECT_THROW(detail::CtReader("/nonexistent/file.mae"), io::FileError);
}

TEST(CtReaderTest, NonExistentGzipFileThrows) {
    EXPECT_THROW(detail::CtReader(data_path("does_not_exist.mae.gz")), io::FileError);
}

TEST(CtReaderTest, EndOfFileReturnsFalse) {
    detail::CtReader reader(data_path("simple.mae"));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    ASSERT_FALSE(reader.Read(mol));
}

TEST(CtReaderTest, StreamConstructor) {
    auto* fs = new std::ifstream(data_path("simple.mae"), std::ios::binary);
    ASSERT_TRUE(fs->is_open());
    std::shared_ptr<std::istream> stream(fs);
    detail::CtReader reader(stream);
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.title, "Ethanol");
    EXPECT_EQ(mol.NumAtoms(), 9u);
}

TEST(CtReaderTest, ProteinBfactorAndOccupancy) {
    detail::CtReader reader(data_path("protein.mae"));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    // First atom (N of ALA) should have bfactor=20.0 and occupancy=1.0
    EXPECT_NEAR(mol.atoms[0].bfactor, 20.0, 0.01);
    EXPECT_NEAR(mol.atoms[0].occupancy, 1.0, 0.01);
}

TEST(CtReaderTest, MoveConstructor) {
    detail::CtReader reader1(data_path("simple.mae"));
    detail::CtReader reader2(std::move(reader1));
    detail::Mol mol;
    ASSERT_TRUE(reader2.Read(mol));
    EXPECT_EQ(mol.title, "Ethanol");
}

TEST(StreamsTest, IsGzipFilename) {
    EXPECT_TRUE(detail::is_gzip_filename("x.mae.gz"));
    EXPECT_TRUE(detail::is_gzip_filename("x.maegz"));
    EXPECT_FALSE(detail::is_gzip_filename("x.mae"));
    EXPECT_FALSE(detail::is_gzip_filename("x.gz"));
    EXPECT_FALSE(detail::is_gzip_filename(""));
}

TEST(StreamsTest, GzipNameIsCaseInsensitive) {
    EXPECT_TRUE(detail::is_gzip_filename("X.MAE.GZ"));
    EXPECT_TRUE(detail::is_gzip_filename("x.MaeGz"));
    EXPECT_FALSE(detail::is_gzip_filename("x.mae"));
}

TEST(CtReaderTest, UpperCaseGzipNameReadsAsGzip) {
    // io's registry matches extensions case-insensitively, so an upper-case name
    // reaches this reader and must not be parsed as plain text.
    namespace fs = std::filesystem;
    const ScopedTestDir tmp_dir;
    const fs::path upper = tmp_dir.path() / "SIMPLE.MAE.GZ";
    fs::copy_file(data_path("simple.mae.gz"), upper, fs::copy_options::overwrite_existing);

    detail::Mol expected;
    detail::CtReader plain(data_path("simple.mae"));
    ASSERT_TRUE(plain.Read(expected));

    detail::Mol mol;
    detail::CtReader reader(upper.string());
    ASSERT_TRUE(reader.Read(mol));
    EXPECT_EQ(mol.NumAtoms(), expected.NumAtoms());
}

TEST(CtReaderTest, MissingFileThrowsFileError) {
    EXPECT_THROW(detail::CtReader("does_not_exist.mae"), io::FileError);
}

TEST(CtReaderTest, NullStreamThrowsFileError) {
    EXPECT_THROW(detail::CtReader(std::shared_ptr<std::istream>()), io::FileError);
}

TEST(CtReaderTest, FailedStreamThrowsFileError) {
    // An unopened file must not read as an empty Maestro file.
    auto stream = std::make_shared<std::ifstream>("does_not_exist.mae", std::ios::binary);
    ASSERT_TRUE(stream->fail());
    EXPECT_THROW(detail::CtReader(std::shared_ptr<std::istream>(stream)), io::FileError);
}

TEST(CtReaderTest, ReadsMaestroPartialChargeFromCharge1) {
    // r_m_charge1, the key Schrodinger's files and CtWriter use, wins over the older
    // r_m_partial_charge, and neither is repeated as an atom property.
    detail::CtReader reader(
        charged_ct({{"r_m_charge1", 0.25, -0.25}, {"r_m_partial_charge", 0.5, -0.5}}));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    ASSERT_EQ(mol.NumAtoms(), 2U);
    EXPECT_NEAR(mol.atoms[0].partial_charge, 0.25, 1e-9);
    EXPECT_NEAR(mol.atoms[1].partial_charge, -0.25, 1e-9);
    for (const auto& atom : mol.atoms) {
        EXPECT_EQ(atom.properties.count("r_m_charge1"), 0U);
        EXPECT_EQ(atom.properties.count("r_m_partial_charge"), 0U);
    }
}

TEST(CtReaderTest, ReadsMaestroPartialChargeFromLegacyKey) {
    detail::CtReader reader(charged_ct({{"r_m_partial_charge", 0.5, -0.5}}));
    detail::Mol mol;
    ASSERT_TRUE(reader.Read(mol));
    ASSERT_EQ(mol.NumAtoms(), 2U);
    EXPECT_NEAR(mol.atoms[0].partial_charge, 0.5, 1e-9);
    EXPECT_NEAR(mol.atoms[1].partial_charge, -0.5, 1e-9);
    for (const auto& atom : mol.atoms) {
        EXPECT_EQ(atom.properties.count("r_m_partial_charge"), 0U);
    }
}

} // namespace vallis::chem::io::maestro::test
