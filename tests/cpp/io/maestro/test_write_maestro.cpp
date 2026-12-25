#include <gtest/gtest.h>

#include <fstream>
#include <iterator>
#include <string>

#include <oechem.h>

#include "maestro_test_support.h"
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/maestro_writer.h"

namespace vallis::chem::io::maestro::test {

namespace {

class WriteMaestroTest : public ::testing::Test {
protected:
    ScopedTestDir tmp_dir_{"vallis_maestro_write_fn_"};
};

} // namespace

TEST_F(WriteMaestroTest, SingleMolWrite) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("free_fn_test");

    auto path = tmp_dir_.File("free_fn.mae");
    EXPECT_TRUE(write_maestro(path, mol));

    OEChem::OEGraphMol read_mol;
    EXPECT_TRUE(read_maestro(path, read_mol));
    EXPECT_EQ(std::string(read_mol.GetTitle()), "free_fn_test");
}

TEST_F(WriteMaestroTest, WritesElementColorRGB) {
    // Regression: without per-atom color, Maestro displays all atoms magenta.
    // The written .mae must carry s_m_color_rgb with element colors.
    OEChem::OEGraphMol mol;
    mol.NewAtom(6); // carbon
    mol.NewAtom(8); // oxygen
    mol.SetTitle("colored");

    auto path = tmp_dir_.File("colored.mae");
    ASSERT_TRUE(write_maestro(path, mol));

    std::ifstream in(path);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    EXPECT_NE(text.find("s_m_color_rgb"), std::string::npos);
    EXPECT_NE(text.find("808080"), std::string::npos); // carbon gray
    EXPECT_NE(text.find("FF2E2E"), std::string::npos); // oxygen red
}

TEST_F(WriteMaestroTest, WithConfig) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("config_test");

    WriterConfig config;
    config.SetTags(TAG_ALL);

    auto path = tmp_dir_.File("config.mae");
    EXPECT_TRUE(write_maestro(path, mol, config));

    OEChem::OEGraphMol read_mol;
    EXPECT_TRUE(read_maestro(path, read_mol));
    EXPECT_EQ(std::string(read_mol.GetTitle()), "config_test");
}

TEST_F(WriteMaestroTest, ReturnsFalseWhenTheFileCannotGrow) {
#if defined(_WIN32)
    GTEST_SKIP() << "forces the failure with RLIMIT_FSIZE, which Windows lacks";
#else
    OEChem::OEGraphMol mol;
    mol.NewAtom(6);
    mol.SetTitle("unflushed");

    const NoFileGrowth no_growth;
    if (!no_growth.Active()) GTEST_SKIP() << "could not lower RLIMIT_FSIZE";
    // The failed flush in Close is reported as false, not as an exception.
    bool ok = true;
    EXPECT_NO_THROW(ok = write_maestro(tmp_dir_.File("full.mae"), mol));
    EXPECT_FALSE(ok);
#endif
}

} // namespace vallis::chem::io::maestro::test
