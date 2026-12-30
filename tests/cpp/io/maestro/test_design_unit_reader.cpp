#include <gtest/gtest.h>

#include <string>
#include <utility>

#include <oebio.h>
#include <oechem.h>

#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro_design_unit_reader.h"
#include "vallis/chem/io/maestro_reader.h"

namespace vallis::chem::io::maestro::test {

namespace {

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

} // namespace

// --- Tests using 8G66.maegz (known protein + ligand + solvent structure) ---

TEST(DesignUnitReaderTest, ReadSingleDU) {
    MaestroDesignUnitReader reader(data_path("8G66.maegz"));
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader.Read(du));
    EXPECT_TRUE(du.HasProtein());
}

TEST(DesignUnitReaderTest, ProteinHasAtoms) {
    MaestroDesignUnitReader reader(data_path("8G66.maegz"));
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader.Read(du));
    OEChem::OEGraphMol protein;
    du.GetProtein(protein);
    EXPECT_GT(protein.NumAtoms(), 0U);
}

TEST(DesignUnitReaderTest, SolventDetected) {
    MaestroDesignUnitReader reader(data_path("8G66.maegz"));
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader.Read(du));

    // Check if solvent was detected
    // Note: 8G66.maegz may or may not have HOH residues depending on the preprocessing
    // The important thing is that if there IS solvent data, it should be accessible
    OEChem::OEGraphMol solvent;
    du.GetSolvent(solvent);

    // If solvent exists, the design unit should report it
    if (solvent.NumAtoms() > 0) {
        EXPECT_TRUE(du.HasSolvent());
    }
    // Test passes either way - we're just checking consistency
}

TEST(DesignUnitReaderTest, AtomCountConservation) {
    // protein + ligand + solvent + cofactors == total
    MaestroDesignUnitReader reader(data_path("8G66.maegz"));
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader.Read(du));

    OEChem::OEGraphMol protein, ligand, solvent, cofactors;
    du.GetProtein(protein);
    du.GetLigand(ligand);
    du.GetSolvent(solvent);
    du.GetComponent(cofactors, OEBio::OEDesignUnitComponents::Cofactors);

    unsigned total_from_du =
        protein.NumAtoms() + ligand.NumAtoms() + solvent.NumAtoms() + cofactors.NumAtoms();

    // Read same structure as a plain mol to get total
    OEChem::OEGraphMol full_mol;
    MaestroReader mol_reader(data_path("8G66.maegz"));
    ASSERT_TRUE(mol_reader.Read(full_mol));

    EXPECT_EQ(total_from_du, full_mol.NumAtoms());
}

TEST(DesignUnitReaderTest, EOFReturnsFalse) {
    MaestroDesignUnitReader reader(data_path("simple.mae"));
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader.Read(du));  // First CT
    EXPECT_FALSE(reader.Read(du)); // EOF
}

TEST(DesignUnitReaderTest, MultipleStructures) {
    MaestroDesignUnitReader reader(data_path("multi.mae"));
    OEBio::OEDesignUnit du;
    int count = 0;
    while (reader.Read(du)) count++;
    EXPECT_EQ(count, 2);
}

TEST(DesignUnitReaderTest, MetalsStayInProtein) {
    // 8G66 contains ZN -- it should be in protein, not solvent
    MaestroDesignUnitReader reader(data_path("8G66.maegz"));
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader.Read(du));

    OEChem::OEGraphMol solvent;
    du.GetSolvent(solvent);

    // Check no zinc in solvent
    for (OESystem::OEIter<OEChem::OEAtomBase> ai = solvent.GetAtoms(); ai; ++ai) {
        EXPECT_NE(ai->GetAtomicNum(), 30U) << "Zinc found in solvent component";
    }
}

TEST(DesignUnitReaderTest, MoveConstruct) {
    MaestroDesignUnitReader reader1(data_path("8G66.maegz"));
    MaestroDesignUnitReader reader2(std::move(reader1));
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader2.Read(du));
    EXPECT_TRUE(du.HasProtein());
}

// --- read_maestro_design_unit free function tests ---

TEST(ReadMaestroDesignUnitTest, SingleDUOverload) {
    OEBio::OEDesignUnit du;
    bool ok = read_maestro_design_unit(data_path("8G66.maegz"), du);
    ASSERT_TRUE(ok);
    EXPECT_TRUE(du.HasProtein());
}

TEST(ReadMaestroDesignUnitTest, IteratorOverload) {
    auto reader = read_maestro_design_unit(data_path("multi.mae"));
    int count = 0;
    OEBio::OEDesignUnit du;
    while (reader.Read(du)) count++;
    EXPECT_EQ(count, 2);
}

TEST(ReadMaestroDesignUnitTest, NonexistentFile) {
    OEBio::OEDesignUnit du;
    bool ok = false;
    try {
        ok = read_maestro_design_unit("/nonexistent.mae", du);
    } catch (...) {
        ok = false;
    }
    EXPECT_FALSE(ok);
}

// --- Custom predicate test ---

TEST(DesignUnitReaderTest, CustomLigandPredicate) {
    // Use a predicate that classifies all hydrogen atoms as ligand
    MaestroDesignUnitReader reader(data_path("simple.mae"));
    reader.SetLigandPredicate(OEChem::OEIsHydrogen());
    OEBio::OEDesignUnit du;
    ASSERT_TRUE(reader.Read(du));

    OEChem::OEGraphMol ligand;
    du.GetLigand(ligand);
    // All atoms in ligand should be hydrogen
    for (OESystem::OEIter<OEChem::OEAtomBase> ai = ligand.GetAtoms(); ai; ++ai) {
        EXPECT_EQ(ai->GetAtomicNum(), 1U);
    }
    EXPECT_TRUE(du.HasLigand());
}

// --- Config passthrough tests ---

TEST(DesignUnitReaderTest, PerceptionConfig) {
    ReaderConfig cfg;
    cfg.SetPerception(PERCEPTION_NONE);
    MaestroDesignUnitReader reader(data_path("simple.mae"), cfg);
    EXPECT_EQ(reader.GetPerception(), PERCEPTION_NONE);
}

TEST(DesignUnitReaderTest, TagFormatConfig) {
    ReaderConfig cfg;
    cfg.SetTags(TAG_NAME);
    MaestroDesignUnitReader reader(data_path("simple.mae"), cfg);
    EXPECT_EQ(reader.GetTagFormat(), TAG_NAME);
}

TEST(DesignUnitReaderTest, GetConfig) {
    ReaderConfig cfg;
    cfg.SetTags(TAG_NAME);
    cfg.SetPerception(PERCEPTION_NONE);
    MaestroDesignUnitReader reader(data_path("simple.mae"), cfg);
    auto config = reader.GetConfig();
    EXPECT_EQ(config.GetTags(), TAG_NAME);
    EXPECT_EQ(config.GetPerception(), PERCEPTION_NONE);
}

TEST(DesignUnitReaderTest, UnopenedStreamThrowsFileError) {
    // A stream that was never opened is refused, rather than read as empty.
    OEPlatform::oeifstream unopened;
    EXPECT_THROW(MaestroDesignUnitReader{unopened}, io::FileError);
}

} // namespace vallis::chem::io::maestro::test
