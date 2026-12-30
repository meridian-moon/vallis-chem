#include <gtest/gtest.h>

#include <array>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>

#include "../../../../src/io/maestro/ct_reader.h"
#include "../../../../src/io/maestro/ct_writer.h"
#include "../../../../src/io/maestro/mol.h"
#include "maestro_test_support.h"
#include "vallis/chem/io/exceptions.h"

namespace vallis::chem::io::maestro::test {

using detail::Atom;
using detail::Bond;
using detail::CtReader;
using detail::CtWriter;
using detail::Mol;
namespace fs = std::filesystem;

namespace {

Mol make_simple_maestro_mol() {
    Mol mol;
    mol.title = "test_mol";

    Atom c;
    c.atomic_number = 6;
    c.x = 0.0;
    c.y = 0.0;
    c.z = 0.0;
    mol.atoms.push_back(c);

    Atom o;
    o.atomic_number = 8;
    o.x = 1.2;
    o.y = 0.0;
    o.z = 0.0;
    o.formal_charge = -1;
    mol.atoms.push_back(o);

    Bond bond;
    bond.atom1_index = 0;
    bond.atom2_index = 1;
    bond.order = 2;
    mol.bonds.push_back(bond);

    mol.ct_properties["r_m_mol_weight"] = "28.01";
    return mol;
}

// An output stream that accepts every character but fails every flush, as a device
// that rejects buffered data on close would.
class FailingFlushStream : public std::ostream {
public:
    FailingFlushStream() : std::ostream(nullptr) { rdbuf(&buf_); }

private:
    class Buf : public std::streambuf {
    protected:
        int overflow(int ch) override { return traits_type::not_eof(ch); }
        int sync() override { return -1; }
    };
    Buf buf_;
};

class CtWriterTest : public ::testing::Test {
protected:
    fs::path tmp_dir_;
    void SetUp() override {
        // One directory per test: ctest runs each test in its own process, in parallel
        // under -j, and TearDown removes the directory.
        tmp_dir_ = fs::temp_directory_path() /
                   (std::string("vallis_maestro_ct_writer_") +
                    ::testing::UnitTest::GetInstance()->current_test_info()->name());
        fs::create_directories(tmp_dir_);
    }
    void TearDown() override { fs::remove_all(tmp_dir_); }
};

} // namespace

TEST_F(CtWriterTest, WriteAndReadBack) {
    auto path = (tmp_dir_ / "test.mae").string();
    auto mol = make_simple_maestro_mol();

    {
        CtWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    CtReader reader(path);
    Mol read_mol;
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(read_mol.title, "test_mol");
    EXPECT_EQ(read_mol.NumAtoms(), 2u);
    EXPECT_EQ(read_mol.NumBonds(), 1u);
    EXPECT_EQ(read_mol.atoms[0].atomic_number, 6);
    EXPECT_EQ(read_mol.atoms[1].atomic_number, 8);
    EXPECT_EQ(read_mol.atoms[1].formal_charge, -1);
    EXPECT_EQ(read_mol.bonds[0].order, 2);
}

TEST_F(CtWriterTest, NormalizesReversedBondEndpoints) {
    // Regression: the legacy MMCT m2io reader (structconvert, Maestro import)
    // requires i_m_from < i_m_to. A Bond whose atom1_index exceeds its
    // atom2_index must still be emitted with from < to.
    auto path = (tmp_dir_ / "revbond.mae").string();
    Mol mol;
    mol.title = "revbond";

    Atom a;
    a.atomic_number = 6;
    a.x = 0.0;
    a.y = 0.0;
    a.z = 0.0;
    mol.atoms.push_back(a);

    Atom b;
    b.atomic_number = 6;
    b.x = 1.5;
    b.y = 0.0;
    b.z = 0.0;
    mol.atoms.push_back(b);

    Bond bond;
    bond.atom1_index = 1; // reversed: from-atom index > to-atom index
    bond.atom2_index = 0;
    bond.order = 1;
    mol.bonds.push_back(bond);

    {
        CtWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    // CtReader copies the emitted i_m_from / i_m_to directly into
    // atom1_index / atom2_index, so this asserts on the emitted ordering.
    CtReader reader(path);
    Mol read_mol;
    ASSERT_TRUE(reader.Read(read_mol));
    ASSERT_EQ(read_mol.NumBonds(), 1u);
    EXPECT_LT(read_mol.bonds[0].atom1_index, read_mol.bonds[0].atom2_index);
}

TEST_F(CtWriterTest, SanitizesWhitespaceInPropertyKeys) {
    // Regression: Maestro/m2io property keys are whitespace-delimited tokens.
    // A key containing a space (e.g. a POSIT SD tag "POSIT receptor filename")
    // is rejected by both the legacy MMCT reader and by maeparser, so the
    // writer must emit a whitespace-free key.
    auto path = (tmp_dir_ / "spacedkey.mae").string();
    Mol mol;
    mol.title = "spacedkey";

    Atom a;
    a.atomic_number = 6;
    a.x = 0.0;
    a.y = 0.0;
    a.z = 0.0;
    mol.atoms.push_back(a);

    mol.ct_properties["s_user_POSIT receptor filename"] = "receptor.oedu";

    {
        CtWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    // Before the fix, the emitted key contains a space and maeparser rejects
    // the block, so Read throws. After the fix the key is whitespace-free.
    CtReader reader(path);
    Mol read_mol;
    ASSERT_TRUE(reader.Read(read_mol));

    bool found_value = false;
    for (const auto& [k, v] : read_mol.ct_properties) {
        EXPECT_EQ(k.find(' '), std::string::npos)
            << "emitted property key contains whitespace: " << k;
        if (v == "receptor.oedu") found_value = true;
    }
    EXPECT_TRUE(found_value) << "property value did not survive round-trip";
}

TEST_F(CtWriterTest, WriteMultiple) {
    auto path = (tmp_dir_ / "multi.mae").string();
    auto mol1 = make_simple_maestro_mol();
    mol1.title = "mol1";
    auto mol2 = make_simple_maestro_mol();
    mol2.title = "mol2";

    {
        CtWriter writer(path);
        EXPECT_TRUE(writer.Write(mol1));
        EXPECT_TRUE(writer.Write(mol2));
        writer.Close();
    }

    CtReader reader(path);
    Mol read_mol;
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(read_mol.title, "mol1");
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(read_mol.title, "mol2");
    EXPECT_FALSE(reader.Read(read_mol));
}

TEST_F(CtWriterTest, AppendMode) {
    auto path = (tmp_dir_ / "append.mae").string();
    auto mol1 = make_simple_maestro_mol();
    mol1.title = "first";

    {
        CtWriter writer(path, WRITE_CREATE);
        writer.Write(mol1);
        writer.Close();
    }

    auto mol2 = make_simple_maestro_mol();
    mol2.title = "second";
    {
        CtWriter writer(path, WRITE_APPEND);
        writer.Write(mol2);
        writer.Close();
    }

    CtReader reader(path);
    Mol read_mol;
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(read_mol.title, "first");
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(read_mol.title, "second");
}

TEST_F(CtWriterTest, WritesGzipFilenameRoundTrip) {
    std::string path = (tmp_dir_ / "test.mae.gz").string();
    auto mol = make_simple_maestro_mol();
    mol.title = "gztest";
    {
        CtWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }
    // The file must be genuinely gzip-compressed (magic bytes 0x1f 0x8b).
    {
        std::ifstream raw(path, std::ios::binary);
        std::array<char, 2> magic{};
        raw.read(magic.data(), magic.size());
        EXPECT_EQ(static_cast<unsigned char>(magic[0]), 0x1fU);
        EXPECT_EQ(static_cast<unsigned char>(magic[1]), 0x8bU);
    }
    CtReader reader(path);
    Mol read_mol;
    ASSERT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(read_mol.title, "gztest");
    EXPECT_EQ(read_mol.NumAtoms(), mol.NumAtoms());
}

TEST_F(CtWriterTest, UnwritableGzipPathThrows) {
    std::string path = (tmp_dir_ / "no_such_subdir" / "x.mae.gz").string();
    EXPECT_THROW(CtWriter(path, WRITE_CREATE), io::FileError);
}

TEST_F(CtWriterTest, WriteToClosedThrows) {
    auto path = (tmp_dir_ / "closed.mae").string();
    CtWriter writer(path);
    writer.Close();

    auto mol = make_simple_maestro_mol();
    EXPECT_THROW(writer.Write(mol), io::Error);
}

TEST_F(CtWriterTest, EmptyMolecule) {
    auto path = (tmp_dir_ / "empty.mae").string();
    Mol mol;
    mol.title = "empty";

    {
        CtWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    CtReader reader(path);
    Mol read_mol;
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(read_mol.title, "empty");
    EXPECT_EQ(read_mol.NumAtoms(), 0u);
}

TEST_F(CtWriterTest, AppendGzipThrows) {
    auto path = (tmp_dir_ / "test.mae.gz").string();
    EXPECT_THROW(CtWriter(path, WRITE_APPEND), io::Error);
}

TEST_F(CtWriterTest, NullStreamThrowsFileError) {
    EXPECT_THROW(CtWriter(std::shared_ptr<std::ostream>(), WRITE_CREATE), io::FileError);
    EXPECT_THROW(CtWriter(std::shared_ptr<std::ostream>(), WRITE_APPEND), io::FileError);
}

TEST_F(CtWriterTest, FailedStreamThrowsFileError) {
    for (WriteMode mode : {WRITE_CREATE, WRITE_APPEND}) {
        auto stream = std::make_shared<std::ofstream>();
        stream->setstate(std::ios::failbit);
        EXPECT_THROW(CtWriter(std::shared_ptr<std::ostream>(stream), mode), io::FileError)
            << "mode " << mode;
    }
}

TEST_F(CtWriterTest, StreamFailureDuringWriteReturnsFalse) {
    for (WriteMode mode : {WRITE_CREATE, WRITE_APPEND}) {
        auto stream = std::make_shared<std::ostringstream>();
        CtWriter writer(std::shared_ptr<std::ostream>(stream), mode);
        // Stands in for a device error (disk full, closed pipe) after the writer opened.
        stream->setstate(std::ios::badbit);
        EXPECT_FALSE(writer.Write(make_simple_maestro_mol())) << "mode " << mode;
    }
}

TEST_F(CtWriterTest, CloseReportsFlushFailure) {
    for (WriteMode mode : {WRITE_CREATE, WRITE_APPEND}) {
        CtWriter writer(std::make_shared<FailingFlushStream>(), mode);
        EXPECT_FALSE(writer.Close()) << "mode " << mode;
    }
}

TEST_F(CtWriterTest, CloseReturnsTrueAfterSuccessfulWrite) {
    auto stream = std::make_shared<std::ostringstream>();
    CtWriter writer{std::shared_ptr<std::ostream>(stream)};
    EXPECT_TRUE(writer.Write(make_simple_maestro_mol()));
    EXPECT_TRUE(writer.Close());
    EXPECT_TRUE(writer.Close());
    EXPECT_NE(stream->str().find("f_m_ct"), std::string::npos);
}

TEST_F(CtWriterTest, GzipCloseReportsFailure) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    CtWriter writer((tmp_dir_ / "full.mae.gz").string());
    const NoFileGrowth no_growth;
    if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
    // zlib keeps a small block in memory, so the failure appears when Close ends the file.
    EXPECT_TRUE(writer.Write(make_simple_maestro_mol()));
    EXPECT_FALSE(writer.Close());
#endif
}

} // namespace vallis::chem::io::maestro::test
