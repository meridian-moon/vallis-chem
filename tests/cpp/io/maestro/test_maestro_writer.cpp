#include <gtest/gtest.h>

#include <array>
#include <fstream>
#include <memory>
#include <string>

#include <oechem.h>

#include "../../../../src/io/maestro/ct_reader.h"
#include "../../../../src/io/maestro/mol.h"
#include "maestro_test_support.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/maestro_writer.h"

namespace vallis::chem::io::maestro::test {

namespace {

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

class MaestroWriterTest : public ::testing::Test {
protected:
    ScopedTestDir tmp_dir_{"vallis_maestro_writer_"};
};

} // namespace

TEST_F(MaestroWriterTest, WriteGraphMol) {
    OEChem::OEGraphMol mol;
    auto* c = mol.NewAtom(6);
    auto* o = mol.NewAtom(8);
    mol.NewBond(c, o, 2);
    const std::array<float, 6> coords = {0.0F, 0.0F, 0.0F, 1.2F, 0.0F, 0.0F};
    mol.SetCoords(coords.data());
    mol.SetTitle("C=O");

    auto path = tmp_dir_.File("graphmol.mae");
    {
        MaestroWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    MaestroReader reader(path);
    OEChem::OEGraphMol read_mol;
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(std::string(read_mol.GetTitle()), "C=O");
    EXPECT_EQ(read_mol.NumAtoms(), 2U);
    EXPECT_EQ(read_mol.NumBonds(), 1U);
}

TEST_F(MaestroWriterTest, NormalizesReversedBondEndpoints) {
    // Regression: a bond whose begin-atom index exceeds its end-atom index
    // (common for PDB/protein-derived molecules) must still be written with
    // i_m_from < i_m_to, or the legacy MMCT m2io reader (structconvert,
    // Maestro import) rejects the file.
    OEChem::OEGraphMol mol;
    auto* a = mol.NewAtom(6); // atom index 0
    auto* b = mol.NewAtom(6); // atom index 1
    mol.NewBond(b, a, 1);     // begin=idx1, end=idx0 -> reversed order
    const std::array<float, 6> coords = {0.0F, 0.0F, 0.0F, 1.5F, 0.0F, 0.0F};
    mol.SetCoords(coords.data());
    mol.SetTitle("revbond");

    auto path = tmp_dir_.File("revbond.mae");
    {
        MaestroWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    // CtReader copies the emitted i_m_from / i_m_to directly into
    // atom1_index / atom2_index, so this asserts on the emitted ordering.
    detail::CtReader reader(path);
    detail::Mol read_mol;
    ASSERT_TRUE(reader.Read(read_mol));
    ASSERT_EQ(read_mol.NumBonds(), 1U);
    EXPECT_LT(read_mol.bonds[0].atom1_index, read_mol.bonds[0].atom2_index);
}

TEST_F(MaestroWriterTest, SanitizesWhitespaceInSDDataKeys) {
    // Regression: SD-data tags with spaces (e.g. POSIT's "POSIT receptor
    // filename") become Maestro property keys. Whitespace is invalid in a
    // Maestro key, so the emitted file must be readable back.
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    const std::array<float, 3> coords = {0.0F, 0.0F, 0.0F};
    mol.SetCoords(coords.data());
    mol.SetTitle("posit");
    OEChem::OESetSDData(mol, "POSIT receptor filename", "receptor.oedu");

    auto path = tmp_dir_.File("posit.mae");
    {
        MaestroWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    // Before the fix maeparser rejects the spaced key and Read throws.
    detail::CtReader reader(path);
    detail::Mol read_mol;
    ASSERT_TRUE(reader.Read(read_mol));
    for (const auto& [k, v] : read_mol.ct_properties) {
        EXPECT_EQ(k.find(' '), std::string::npos)
            << "emitted property key contains whitespace: " << k;
    }
}

TEST_F(MaestroWriterTest, WriteMultiConformer) {
    OEChem::OEMol mol;
    auto* c = mol.NewAtom(6);
    auto* o = mol.NewAtom(8);
    mol.NewBond(c, o, 2);
    mol.SetTitle("conformers");

    const std::array<float, 6> coords1 = {0.0F, 0.0F, 0.0F, 1.2F, 0.0F, 0.0F};
    mol.SetCoords(coords1.data());
    const std::array<float, 6> coords2 = {0.0F, 0.0F, 0.0F, 0.0F, 1.2F, 0.0F};
    mol.NewConf(coords2.data());

    auto path = tmp_dir_.File("multiconf.mae");
    {
        MaestroWriter writer(path);
        EXPECT_TRUE(writer.Write(mol));
        writer.Close();
    }

    detail::CtReader reader(path);
    detail::Mol mmol;
    int ct_count = 0;
    while (reader.Read(mmol)) ct_count++;
    EXPECT_EQ(ct_count, 2);
}

TEST_F(MaestroWriterTest, GzipWrite) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("gzip_test");

    auto path = tmp_dir_.File("test.mae.gz");
    {
        MaestroWriter writer(path);
        writer.Write(mol);
        writer.Close();
    }

    MaestroReader reader(path);
    OEChem::OEGraphMol read_mol;
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(std::string(read_mol.GetTitle()), "gzip_test");
}

TEST_F(MaestroWriterTest, WithConfig) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("config_test");
    OEChem::OESetSDData(mol, "r_m_mol_weight", "12.01");

    WriterConfig config;
    config.SetTags(TAG_ALL);

    auto path = tmp_dir_.File("config.mae");
    {
        MaestroWriter writer(path, config);
        writer.Write(mol);
        writer.Close();
    }

    MaestroReader reader(path);
    OEChem::OEGraphMol read_mol;
    EXPECT_TRUE(reader.Read(read_mol));
    EXPECT_EQ(std::string(read_mol.GetTitle()), "config_test");
}

TEST_F(MaestroWriterTest, AppendToGzipNameThrowsError) {
    EXPECT_THROW(MaestroWriter(tmp_dir_.File("x.maegz"), WRITE_APPEND), io::Error);
}

TEST_F(MaestroWriterTest, UpperCaseGzipNameWritesGzip) {
    OEChem::OEGraphMol ethanol;
    {
        MaestroReader reader(data_path("simple.mae"));
        ASSERT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(ethanol)));
    }
    const auto path = tmp_dir_.File("OUT.MAEGZ");
    {
        MaestroWriter writer(path);
        ASSERT_TRUE(writer.Write(ethanol));
        writer.Close();
    }

    std::ifstream in(path, std::ios::binary);
    std::array<char, 2> magic{};
    ASSERT_TRUE(in.read(magic.data(), magic.size()));
    EXPECT_EQ(static_cast<unsigned char>(magic[0]), 0x1fU);
    EXPECT_EQ(static_cast<unsigned char>(magic[1]), 0x8bU);

    MaestroReader reader(path);
    OEChem::OEGraphMol read_mol;
    ASSERT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(read_mol)));
    EXPECT_STREQ(read_mol.GetTitle(), "Ethanol");
    EXPECT_EQ(read_mol.NumAtoms(), ethanol.NumAtoms());
}

TEST_F(MaestroWriterTest, CloseReportsFlushFailure) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("unflushed");
    const auto path = tmp_dir_.File("full.mae");

    MaestroWriter writer(path);
    {
        const NoFileGrowth no_growth;
        if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
        // Write may already see the failure if the stream flushes as it goes; Close
        // must report it either way, since the stream stays failed.
        (void)writer.Write(mol);
        try {
            writer.Close();
            ADD_FAILURE() << "Close did not report the failed flush";
        } catch (const io::Error& e) {
            EXPECT_NE(std::string(e.what()).find(path), std::string::npos) << e.what();
        }
    }
    // Close is idempotent: the failure is reported once.
    EXPECT_NO_THROW(writer.Close());
#endif
}

TEST_F(MaestroWriterTest, DestructorClosesTheFile) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("unclosed");
    const auto path = tmp_dir_.File("unclosed.mae.gz");
    {
        MaestroWriter writer(path);
        ASSERT_TRUE(writer.Write(mol));
    }

    MaestroReader reader(path);
    OEChem::OEGraphMol read_mol;
    ASSERT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(read_mol)));
    EXPECT_STREQ(read_mol.GetTitle(), "unclosed");
}

} // namespace vallis::chem::io::maestro::test
