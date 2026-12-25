#include <gtest/gtest.h>

#include "../../../../src/io/maestro/residue_classifier.h"

namespace vallis::chem::io::maestro::test {

TEST(ResidueClassifierTest, WaterIsSolvent) {
    EXPECT_TRUE(detail::is_solvent_residue("HOH"));
    EXPECT_TRUE(detail::is_solvent_residue("DOD"));
}

TEST(ResidueClassifierTest, OrganicSolventsAreSolvent) {
    EXPECT_TRUE(detail::is_solvent_residue("GOL"));
    EXPECT_TRUE(detail::is_solvent_residue("DMS"));
    EXPECT_TRUE(detail::is_solvent_residue("EDO"));
}

TEST(ResidueClassifierTest, BuffersAreSolvent) {
    EXPECT_TRUE(detail::is_solvent_residue("TRS"));
    EXPECT_TRUE(detail::is_solvent_residue("MES"));
    EXPECT_TRUE(detail::is_solvent_residue("EPE"));
}

TEST(ResidueClassifierTest, DetergentsAreSolvent) {
    EXPECT_TRUE(detail::is_solvent_residue("BME"));
    EXPECT_TRUE(detail::is_solvent_residue("DTT"));
}

TEST(ResidueClassifierTest, MetalCationsAreNotSolvent) {
    EXPECT_FALSE(detail::is_solvent_residue("ZN"));
    EXPECT_FALSE(detail::is_solvent_residue("MG"));
    EXPECT_FALSE(detail::is_solvent_residue("CA"));
    EXPECT_FALSE(detail::is_solvent_residue("FE"));
    EXPECT_FALSE(detail::is_solvent_residue("NA"));
    EXPECT_FALSE(detail::is_solvent_residue("K"));
    EXPECT_FALSE(detail::is_solvent_residue("MN"));
}

TEST(ResidueClassifierTest, AnionsAreNotSolvent) {
    EXPECT_FALSE(detail::is_solvent_residue("CL"));
    EXPECT_FALSE(detail::is_solvent_residue("SO4"));
    EXPECT_FALSE(detail::is_solvent_residue("PO4"));
}

TEST(ResidueClassifierTest, NucleotideCofactors) {
    EXPECT_TRUE(detail::is_cofactor_residue("NAD"));
    EXPECT_TRUE(detail::is_cofactor_residue("FAD"));
    EXPECT_TRUE(detail::is_cofactor_residue("ATP"));
    EXPECT_TRUE(detail::is_cofactor_residue("ADP"));
}

TEST(ResidueClassifierTest, HemeCofactors) {
    EXPECT_TRUE(detail::is_cofactor_residue("HEM"));
    EXPECT_TRUE(detail::is_cofactor_residue("HEC"));
}

TEST(ResidueClassifierTest, CoenzymeCofactors) {
    EXPECT_TRUE(detail::is_cofactor_residue("COA"));
    EXPECT_TRUE(detail::is_cofactor_residue("SAM"));
    EXPECT_TRUE(detail::is_cofactor_residue("PLP"));
}

TEST(ResidueClassifierTest, StandardAminoAcidsNotClassified) {
    EXPECT_FALSE(detail::is_solvent_residue("ALA"));
    EXPECT_FALSE(detail::is_cofactor_residue("ALA"));
    EXPECT_FALSE(detail::is_solvent_residue("GLY"));
    EXPECT_FALSE(detail::is_cofactor_residue("GLY"));
}

TEST(ResidueClassifierTest, WhitespaceStripping) {
    EXPECT_TRUE(detail::is_solvent_residue("HOH "));
    EXPECT_TRUE(detail::is_solvent_residue(" HOH"));
    EXPECT_TRUE(detail::is_solvent_residue(" HOH "));
    EXPECT_TRUE(detail::is_cofactor_residue("HEM "));
    EXPECT_TRUE(detail::is_cofactor_residue(" HEM"));
}

TEST(ResidueClassifierTest, CITIsCofactorOnly) {
    EXPECT_FALSE(detail::is_solvent_residue("CIT"));
    EXPECT_TRUE(detail::is_cofactor_residue("CIT"));
}

TEST(ResidueClassifierTest, GetSolventCodesNonEmpty) {
    const auto& codes = detail::solvent_codes();
    EXPECT_GT(codes.size(), 40u);
    EXPECT_TRUE(codes.count("HOH"));
    EXPECT_FALSE(codes.count("ZN"));
}

TEST(ResidueClassifierTest, GetCofactorCodesNonEmpty) {
    const auto& codes = detail::cofactor_codes();
    EXPECT_GT(codes.size(), 50u);
    EXPECT_TRUE(codes.count("HEM"));
}

} // namespace vallis::chem::io::maestro::test
