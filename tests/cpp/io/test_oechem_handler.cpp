#include <gtest/gtest.h>

#include "support/fixtures.h"
#include "vallis/chem/io.h"

#include <oechem.h>

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::io::test {

template <class Config>
concept ListInitializableFromFourValues = requires { Config{0u, 0u, 0u, 4u}; };

// The fourth value was once num_threads and would now land in conf_test.
static_assert(!ListInitializableFromFourValues<oechem::ReaderConfig>);
static_assert(!ListInitializableFromFourValues<oechem::WriterConfig>);
static_assert(requires { oechem::ReaderConfig{}; });

class HandlerTest : public ::testing::Test {
protected:
    void SetUp() override {
        tmpdir_ =
            std::filesystem::temp_directory_path() / ("oeio_test_" + std::to_string(getpid()));
        std::filesystem::create_directories(tmpdir_);
    }

    void TearDown() override { std::filesystem::remove_all(tmpdir_); }

    std::string WriteTempSmi() {
        std::string path = (tmpdir_ / "test_mols.smi").string();
        OEChem::oemolostream ofs;
        if (!ofs.open(path)) {
            throw std::runtime_error("Failed to open " + path + " for writing");
        }
        ofs.SetFormat(OEChem::OEFormat::SMI);

        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CCO");
        mol.SetTitle("ethanol");
        OEChem::OEWriteMolecule(ofs, mol);

        mol.Clear();
        OEChem::OESmilesToMol(mol, "CC(=O)O");
        mol.SetTitle("acetic_acid");
        OEChem::OEWriteMolecule(ofs, mol);

        ofs.close();
        return path;
    }

    std::string WriteTempSdf() {
        std::string path = (tmpdir_ / "test_mols.sdf").string();
        OEChem::oemolostream ofs;
        if (!ofs.open(path)) {
            throw std::runtime_error("Failed to open " + path + " for writing");
        }
        ofs.SetFormat(OEChem::OEFormat::SDF);

        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CCO");
        mol.SetTitle("ethanol");
        OEChem::OEWriteMolecule(ofs, mol);

        mol.Clear();
        OEChem::OESmilesToMol(mol, "CC(=O)O");
        mol.SetTitle("acetic_acid");
        OEChem::OEWriteMolecule(ofs, mol);

        mol.Clear();
        OEChem::OESmilesToMol(mol, "c1ccccc1");
        mol.SetTitle("benzene");
        OEChem::OEWriteMolecule(ofs, mol);

        ofs.close();
        return path;
    }

    std::filesystem::path tmpdir_;
};

TEST_F(HandlerTest, ReadSMILES) {
    std::string path = WriteTempSmi();

    auto range = vallis::chem::io::read(path);
    int count = 0;
    std::vector<std::string> titles;

    for (auto& mol : range) {
        count++;
        titles.emplace_back(mol.GetTitle());
    }

    EXPECT_EQ(count, 2);
    ASSERT_EQ(titles.size(), 2);
    EXPECT_EQ(titles[0], "ethanol");
    EXPECT_EQ(titles[1], "acetic_acid");
}

TEST_F(HandlerTest, ReadSDF) {
    std::string path = WriteTempSdf();

    auto range = vallis::chem::io::read(path);
    int count = 0;

    for (auto& mol : range) {
        count++;
    }

    EXPECT_EQ(count, 3);
}

TEST_F(HandlerTest, WriteSDF) {
    std::string out_path = (tmpdir_ / "written.sdf").string();

    auto writer = vallis::chem::io::write(out_path);

    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    mol.SetTitle("ethanol");
    writer.Append(mol);

    mol.Clear();
    OEChem::OESmilesToMol(mol, "CC(=O)O");
    mol.SetTitle("acetic_acid");
    writer.Append(mol);

    writer.Close();

    // Read back with OEChem to verify
    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(out_path));

    int count = 0;
    OEChem::OEGraphMol read_mol;
    while (OEChem::OEReadMolecule(ifs, read_mol)) {
        count++;
    }

    EXPECT_EQ(count, 2);
}

TEST_F(HandlerTest, RoundTrip) {
    std::string in_path = WriteTempSdf();
    std::string out_path = (tmpdir_ / "roundtrip.sdf").string();

    // Read molecules and collect their properties
    std::vector<std::string> original_titles;
    std::vector<unsigned int> original_atom_counts;

    {
        auto range = vallis::chem::io::read(in_path);
        for (auto& mol : range) {
            original_titles.emplace_back(mol.GetTitle());
            original_atom_counts.push_back(mol.NumAtoms());
        }
    }

    // Write molecules
    {
        auto range = vallis::chem::io::read(in_path);
        auto writer = vallis::chem::io::write(out_path);
        for (auto& mol : range) {
            writer.Append(mol);
        }
        writer.Close();
    }

    // Read back and verify
    std::vector<std::string> roundtrip_titles;
    std::vector<unsigned int> roundtrip_atom_counts;

    {
        auto range = vallis::chem::io::read(out_path);
        for (auto& mol : range) {
            roundtrip_titles.emplace_back(mol.GetTitle());
            roundtrip_atom_counts.push_back(mol.NumAtoms());
        }
    }

    ASSERT_EQ(original_titles.size(), roundtrip_titles.size());
    ASSERT_EQ(original_atom_counts.size(), roundtrip_atom_counts.size());

    for (size_t i = 0; i < original_titles.size(); i++) {
        EXPECT_EQ(original_titles[i], roundtrip_titles[i]);
        EXPECT_EQ(original_atom_counts[i], roundtrip_atom_counts[i]);
    }
}

TEST_F(HandlerTest, ReadIntoOEMolBase) {
    std::string path = WriteTempSmi();

    auto* handler = vallis::chem::io::FormatRegistry::Instance().Lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->MakeReader(path, std::any{});
    ASSERT_NE(source, nullptr);

    // Read into OEMolBase& (the new virtual overload)
    OEChem::OEGraphMol container;
    OEChem::OEMolBase& mol_base = container;
    int count = 0;
    while (source->Next(mol_base)) {
        EXPECT_GT(mol_base.NumAtoms(), 0);
        ++count;
        container.Clear();
    }
    EXPECT_EQ(count, 2);
}

TEST_F(HandlerTest, NextOEMolReadsMultiConformer) {
    // Write a genuine 3-conformer molecule to an OEB file.
    std::string path = (tmpdir_ / "multiconf.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        mc.SetTitle("ethanol_mc");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> coords(3UL * mc.NumAtoms());
        mc.GetCoords(coords.data());
        mc.NewConf(coords.data());
        mc.NewConf(coords.data());
        ASSERT_EQ(mc.NumConfs(), 3u);
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }

    auto* handler = vallis::chem::io::FormatRegistry::Instance().Lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->MakeReader(path, std::any{});
    ASSERT_NE(source, nullptr);

    // Read into an OEMol bound as OEMolBase& — must preserve all 3 conformers.
    OEChem::OEMol mol;
    OEChem::OEMolBase& ref = mol;
    ASSERT_TRUE(source->Next(ref));
    EXPECT_EQ(mol.NumConfs(), 3u);
}

TEST_F(HandlerTest, NextOEGraphMolFlattensMultiConformer) {
    // Same 3-conformer OEB as above: through an OEGraphMol path each conformer
    // surfaces as its own single-conformer record (3 records), confirming the
    // dispatch does NOT route OEGraphMol through the multi-conformer overload.
    std::string path = (tmpdir_ / "multiconf.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        mc.SetTitle("ethanol_mc");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> coords(3UL * mc.NumAtoms());
        mc.GetCoords(coords.data());
        mc.NewConf(coords.data());
        mc.NewConf(coords.data());
        ASSERT_EQ(mc.NumConfs(), 3u);
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto* handler = vallis::chem::io::FormatRegistry::Instance().Lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->MakeReader(path, std::any{});
    ASSERT_NE(source, nullptr);

    OEChem::OEGraphMol mol;
    OEChem::OEMolBase& ref = mol;
    int count = 0;
    while (source->Next(ref)) {
        ++count;
    }
    EXPECT_EQ(count, 3); // one single-conformer record per conformer
}

TEST_F(HandlerTest, AppendReturnsTrueOnSuccess) {
    auto writer = vallis::chem::io::write((tmpdir_ / "ok.sdf").string());
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    EXPECT_TRUE(writer.Append(mol));
}

TEST_F(HandlerTest, WriteSingleConformerOEMolKeepsConformerData) {
    // Reading an SDF record into an OEMol puts its SD tags on the conformer.
    std::string in_path = (tmpdir_ / "tagged.sdf").string();
    {
        OEChem::OEGraphMol src;
        OEChem::OESmilesToMol(src, "CCO");
        src.SetTitle("ethanol");
        OEChem::OESetSDData(src, "foo", "bar");
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(in_path));
        OEChem::OEWriteMolecule(ofs, src);
    }
    OEChem::OEMol mol;
    {
        OEChem::oemolistream ifs;
        ASSERT_TRUE(ifs.open(in_path));
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    }
    ASSERT_EQ(mol.NumConfs(), 1u);

    std::string out_path = (tmpdir_ / "out.sdf").string();
    {
        auto writer = vallis::chem::io::write(out_path);
        EXPECT_TRUE(writer.Append(mol));
    }

    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(out_path));
    OEChem::OEGraphMol back;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, back));
    EXPECT_EQ(std::string(back.GetTitle()), "ethanol");
    EXPECT_EQ(OEChem::OEGetSDData(back, "foo"), "bar");
}

TEST_F(HandlerTest, PositionAdvancesWithEachRecord) {
    std::string path = WriteTempSdf();
    auto* handler = vallis::chem::io::FormatRegistry::Instance().Lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->MakeReader(path, std::any{});

    auto start = source->Position();
    ASSERT_TRUE(start.has_value());
    EXPECT_EQ(start, std::optional<std::uint64_t>{0});

    OEChem::OEGraphMol mol;
    ASSERT_TRUE(source->Next(mol));
    auto first = source->Position();
    ASSERT_TRUE(first.has_value());
    EXPECT_GT(first, start);

    ASSERT_TRUE(source->Next(mol));
    auto second = source->Position();
    ASSERT_TRUE(second.has_value());
    EXPECT_GT(second, first);
}

namespace {
class NoPositionSource : public Source {
public:
    bool Next(OEChem::OEGraphMol&) override { return false; }
};
} // namespace

TEST(SourceTest, PositionDefaultsToNullopt) {
    NoPositionSource source;
    EXPECT_FALSE(source.Position().has_value());
}

namespace {
// Two SDF records of one ethanol (same title) followed by methane.
std::string write_two_conformer_sdf(const std::filesystem::path& dir) {
    std::string path = (dir / "confs.sdf").string();
    OEChem::OEMol ethanol;
    OEChem::OESmilesToMol(ethanol, "CCO");
    ethanol.SetTitle("ethanol");
    std::vector<float> coords(3UL * ethanol.NumAtoms());
    ethanol.GetCoords(coords.data());
    ethanol.NewConf(coords.data());
    OEChem::OEGraphMol methane;
    OEChem::OESmilesToMol(methane, "C");
    methane.SetTitle("methane");
    OEChem::oemolostream ofs;
    if (!ofs.open(path)) throw std::runtime_error("cannot open " + path);
    OEChem::OEWriteMolecule(ofs, ethanol); // SDF writes one record per conformer
    OEChem::OEWriteMolecule(ofs, methane);
    ofs.close();
    return path;
}
} // namespace

TEST_F(HandlerTest, ConfTestMergesConsecutiveRecords) {
    std::string path = write_two_conformer_sdf(tmpdir_);
    oechem::ReaderConfig cfg;
    cfg.conf_test = oechem::CONF_TEST_OMEGA;
    auto source = FormatRegistry::Instance().Lookup(path)->MakeReader(path, std::any{cfg});

    OEChem::OEMol mol;
    OEChem::OEMolBase& ref = mol;
    ASSERT_TRUE(source->Next(ref));
    EXPECT_EQ(std::string(mol.GetTitle()), "ethanol");
    EXPECT_EQ(mol.NumConfs(), 2u);
    ASSERT_TRUE(source->Next(ref));
    EXPECT_EQ(std::string(mol.GetTitle()), "methane");
    EXPECT_EQ(mol.NumConfs(), 1u);
    EXPECT_FALSE(source->Next(ref));
}

TEST_F(HandlerTest, DefaultConfTestKeepsRecordsSeparate) {
    std::string path = write_two_conformer_sdf(tmpdir_);
    auto source =
        FormatRegistry::Instance().Lookup(path)->MakeReader(path, std::any{oechem::ReaderConfig{}});

    OEChem::OEMol mol;
    OEChem::OEMolBase& ref = mol;
    int count = 0;
    while (source->Next(ref)) {
        EXPECT_EQ(mol.NumConfs(), 1u);
        ++count;
    }
    EXPECT_EQ(count, 3);
}

TEST_F(HandlerTest, UnknownConfTestThrowsFormatError) {
    std::string path = write_two_conformer_sdf(tmpdir_);
    oechem::ReaderConfig cfg;
    cfg.conf_test = 99;
    const auto* handler = FormatRegistry::Instance().Lookup(path);
    EXPECT_THROW(handler->MakeReader(path, std::any{cfg}), FormatError);
}

TEST_F(HandlerTest, WriteToReadOnlyExtensionThrowsFormatError) {
    // OEChem reads RDF and ISIS sketch files but cannot write them. Without a
    // guard, oemolostream falls back to SMILES and writes into the file.
    for (const char* name : {"out.rdf", "out.rd", "out.skc", "OUT.RDF.gz"}) {
        const auto path = tmpdir_ / name;
        EXPECT_THROW(vallis::chem::io::write(path.string()), FormatError) << name;
        EXPECT_FALSE(std::filesystem::exists(path)) << name;
    }
}

TEST_F(HandlerTest, ReadFromWriteOnlyExtensionThrowsFormatError) {
    // OEChem writes these formats but cannot read them. Without a guard,
    // oemolistream falls back to SMILES and parses the file as SMILES.
    for (const char* name : {"in.inchikey", "in.mf", "in.sln", "in.mf.gz"}) {
        const auto path = tmpdir_ / name;
        std::ofstream(path) << "CCO ethanol\n";
        EXPECT_THROW(vallis::chem::io::read(path.string()), FormatError) << name;
    }
}

TEST_F(HandlerTest, ConfiguredFormatMustSupportTheDirection) {
    oechem::WriterConfig wcfg;
    wcfg.format = OEChem::OEFormat::RDF;
    EXPECT_THROW(vallis::chem::io::write((tmpdir_ / "out.sdf").string(), std::any{wcfg}),
                 FormatError);

    oechem::ReaderConfig rcfg;
    rcfg.format = OEChem::OEFormat::MF;
    EXPECT_THROW(vallis::chem::io::read(WriteTempSdf(), std::any{rcfg}), FormatError);
}

TEST_F(HandlerTest, ExplicitFormatDoesNotSilenceOEChemOpenWarnings) {
    // Only MmcifHandler's delegation opens quietly, for ".mmcif", an
    // extension OEChem's table lacks. A caller of oechem::Handler itself with
    // an extension OEChem does not know still hears about it.
    const auto* handler = FormatRegistry::Instance().Lookup("x.sdf");
    ASSERT_NE(handler, nullptr);
    ASSERT_EQ(handler->Info().name, "OEChem");
    const std::string sdf = WriteTempSdf();
    const std::string odd_in = (tmpdir_ / "mols.oeioodd").string();
    std::filesystem::copy_file(sdf, odd_in);

    oechem::ReaderConfig rcfg;
    rcfg.format = OEChem::OEFormat::SDF;
    {
        CapturedWarnings warnings;
        auto src = handler->MakeReader(odd_in, std::any{rcfg});
        OEChem::OEGraphMol mol;
        EXPECT_TRUE(src->Next(mol));
        EXPECT_NE(warnings.Str().find("Unable to set unknown read format"), std::string::npos)
            << warnings.Str();
    }

    oechem::WriterConfig wcfg;
    wcfg.format = OEChem::OEFormat::SDF;
    {
        CapturedWarnings warnings;
        auto sink = handler->MakeWriter((tmpdir_ / "out.oeioodd").string(), std::any{wcfg});
        sink->Close();
        EXPECT_NE(warnings.Str().find("Unable to set unknown write format"), std::string::npos)
            << warnings.Str();
    }
}

} // namespace vallis::chem::io::test
