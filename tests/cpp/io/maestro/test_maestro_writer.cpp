#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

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

// A molecule whose CT block is megabytes of text, so writing it overruns every buffer
// between the writer and the file (the adapter's, oeofstream's and zlib's) and the
// failure surfaces during Write, not only at Close. Pseudo-random coordinates keep
// gzip from compressing it below those buffers' sizes.
OEChem::OEGraphMol make_large_mol() {
    constexpr std::size_t ATOM_COUNT = 20000;
    OEChem::OEGraphMol mol;
    std::vector<float> coords;
    coords.reserve(3 * ATOM_COUNT);
    std::uint32_t state = 12345U;
    for (std::size_t i = 0; i < ATOM_COUNT; ++i) {
        mol.NewAtom(6);
        for (int axis = 0; axis < 3; ++axis) {
            state = state * 1664525U + 1013904223U;
            coords.push_back(static_cast<float>(state % 1000000U) / 1000.0F);
        }
    }
    mol.SetCoords(coords.data());
    mol.SetTitle("large");
    return mol;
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

TEST_F(MaestroWriterTest, ConfigDefaultOwnerQualifiesUnqualifiedTags) {
    // An SD tag without a Maestro type and owner takes the config's default owner,
    // whichever way the writer is opened.
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("owner_test");
    OEChem::OESetSDData(mol, "foo", "bar");
    const WriterConfig config(TAG_ALL, WRITE_CREATE, "owner");

    const auto by_path = tmp_dir_.File("by_path.mae");
    {
        MaestroWriter writer(by_path, config);
        ASSERT_TRUE(writer.Write(mol));
        writer.Close();
    }
    const auto by_stream = tmp_dir_.File("by_stream.mae");
    {
        OEPlatform::oeofstream ofs(by_stream);
        MaestroWriter writer(ofs, config);
        ASSERT_TRUE(writer.Write(mol));
        writer.Close();
    }
    const auto by_one_call = tmp_dir_.File("by_one_call.mae");
    ASSERT_TRUE(write_maestro(by_one_call, mol, config));

    for (const auto& path : {by_path, by_stream, by_one_call}) {
        detail::CtReader reader(path);
        detail::Mol read_mol;
        ASSERT_TRUE(reader.Read(read_mol)) << path;
        const auto it = read_mol.ct_properties.find("s_owner_foo");
        ASSERT_NE(it, read_mol.ct_properties.end()) << path;
        EXPECT_EQ(it->second, "bar") << path;
        EXPECT_EQ(read_mol.ct_properties.count("s_user_foo"), 0U) << path;
    }
}

TEST_F(MaestroWriterTest, PartialChargesRoundTrip) {
    // The writer stores partial charges as r_m_charge1, as Schrodinger's own files do,
    // so the reader must take them from there and not repeat them as atom data.
    OEChem::OEGraphMol mol;
    auto* c = mol.NewAtom(6);
    auto* o = mol.NewAtom(8);
    mol.NewBond(c, o, 2);
    const std::array<float, 6> coords = {0.0F, 0.0F, 0.0F, 1.2F, 0.0F, 0.0F};
    mol.SetCoords(coords.data());
    mol.SetTitle("charges");
    c->SetPartialCharge(0.375);
    o->SetPartialCharge(-0.375);

    const auto path = tmp_dir_.File("charges.mae");
    {
        MaestroWriter writer(path);
        ASSERT_TRUE(writer.Write(mol));
        writer.Close();
    }

    ReaderConfig config;
    config.SetTags(TAG_ALL);
    config.SetPerception(PERCEPTION_NONE);
    MaestroReader reader(path, config);
    OEChem::OEGraphMol read_mol;
    ASSERT_TRUE(reader.Read(read_mol));
    ASSERT_EQ(read_mol.NumAtoms(), 2U);
    const std::array<double, 2> expected = {0.375, -0.375};
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = read_mol.GetAtoms(); atom; ++atom) {
        EXPECT_NEAR(atom->GetPartialCharge(), expected.at(atom->GetIdx()), 1e-6);
        for (OESystem::OEIter<OESystem::OEBaseData> data = atom->GetDataIter(); data; ++data) {
            EXPECT_NE(std::string(OESystem::OEGetTag(data->GetTag())), "r_m_charge1");
        }
    }
    for (OESystem::OEIter<OEChem::OESDDataPair> pair = OEChem::OEGetSDDataPairs(read_mol); pair;
         ++pair) {
        EXPECT_NE(std::string(pair->GetTag()), "r_m_charge1");
    }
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

TEST_F(MaestroWriterTest, UnopenedStreamThrowsFileError) {
    // A stream that was never opened would swallow everything written to it.
    OEPlatform::oeofstream unopened;
    EXPECT_THROW(MaestroWriter{unopened}, io::FileError);
}

TEST_F(MaestroWriterTest, CloseReportsGzipFlushFailure) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("unflushed");
    const auto path = tmp_dir_.File("full.maegz");

    MaestroWriter writer(path);
    {
        const NoFileGrowth no_growth;
        if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
        // zlib holds a small block in memory, so only closing the gzip file writes it.
        EXPECT_TRUE(writer.Write(mol));
        try {
            writer.Close();
            ADD_FAILURE() << "Close did not report the failed gzip close";
        } catch (const io::Error& e) {
            EXPECT_NE(std::string(e.what()).find(path), std::string::npos) << e.what();
        }
    }
    EXPECT_NO_THROW(writer.Close());
#endif
}

TEST_F(MaestroWriterTest, WriteReportsGzipWriteFailure) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    const auto mol = make_large_mol();
    const auto path = tmp_dir_.File("full.mae.gz");

    MaestroWriter writer(path);
    {
        const NoFileGrowth no_growth;
        if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
        EXPECT_FALSE(writer.Write(mol));
        EXPECT_THROW(writer.Close(), io::Error);
    }
#endif
}

TEST_F(MaestroWriterTest, CloseReportsOeofstreamFlushFailure) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("unflushed");
    OEPlatform::oeofstream ofs(tmp_dir_.File("full.mae"));
    ASSERT_GE(ofs.fd(), 0);

    MaestroWriter writer(ofs);
    {
        const NoFileGrowth no_growth;
        if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
        // oeofstream buffers a small block, so only Close's flush writes it.
        EXPECT_TRUE(writer.Write(mol));
        try {
            writer.Close();
            ADD_FAILURE() << "Close did not report the failed oeofstream flush";
        } catch (const io::Error& e) {
            EXPECT_NE(std::string(e.what()).find("stream"), std::string::npos) << e.what();
        }
    }
    EXPECT_NO_THROW(writer.Close());
#endif
}

TEST_F(MaestroWriterTest, WriteReportsOeofstreamWriteFailure) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    const auto mol = make_large_mol();
    OEPlatform::oeofstream ofs(tmp_dir_.File("full.mae"));
    ASSERT_GE(ofs.fd(), 0);

    MaestroWriter writer(ofs);
    {
        const NoFileGrowth no_growth;
        if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
        EXPECT_FALSE(writer.Write(mol));
        EXPECT_THROW(writer.Close(), io::Error);
    }
#endif
}

TEST_F(MaestroWriterTest, LargeMoleculeRoundTripsThroughGzipAndOeofstream) {
    // The failure tests' molecule, written without a limit, guards the success path of
    // the same buffer boundaries.
    const auto mol = make_large_mol();
    const auto gz_path = tmp_dir_.File("large.maegz");
    const auto oe_path = tmp_dir_.File("large.mae");
    {
        MaestroWriter writer(gz_path);
        ASSERT_TRUE(writer.Write(mol));
        writer.Close();
    }
    {
        OEPlatform::oeofstream ofs(oe_path);
        MaestroWriter writer(ofs);
        ASSERT_TRUE(writer.Write(mol));
        writer.Close();
    }
    for (const auto& path : {gz_path, oe_path}) {
        MaestroReader reader(path);
        OEChem::OEGraphMol read_mol;
        ASSERT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(read_mol))) << path;
        EXPECT_EQ(read_mol.NumAtoms(), mol.NumAtoms()) << path;
    }
}

} // namespace vallis::chem::io::maestro::test
