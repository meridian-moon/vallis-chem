#include <gtest/gtest.h>

#include "vallis/chem/detail/sequence/residue_codes.h"

#include <cstddef>
#include <string>
#include <tuple>
#include <vector>

using namespace vallis::chem::detail::sequence;

TEST(ResidueCodes, StandardModresAndTableParents) {
    EXPECT_EQ(one_letter_code("CYS", {}), 'C');
    EXPECT_EQ(one_letter_code("MSE", {}), 'M');
    EXPECT_EQ(one_letter_code("XYZ", {{"XYZ", "TRP"}}), 'W');
    EXPECT_EQ(one_letter_code("UNK", {}), 'X');
}

TEST(ResidueCodes, ModresOverridesTableAndUnknownParentIsX) {
    EXPECT_EQ(one_letter_code("MSE", {{"MSE", "LEU"}}), 'L');
    EXPECT_EQ(one_letter_code("XYZ", {{"XYZ", "HOH"}}), 'X');
    EXPECT_EQ(one_letter_code("HOH", {}), 'X');
}

TEST(ResidueCodes, VariantNamesMapToStandard) {
    for (const auto* name : {"HID", "HIE", "HIP", "HSD", "HSE", "HSP"}) {
        EXPECT_EQ(standard_residue_name(name), "HIS") << name;
        EXPECT_EQ(one_letter_code(name, {}), 'H') << name;
    }
    const std::vector<std::tuple<std::string, std::string, char>> variants = {
        {"CYX", "CYS", 'C'}, {"CYM", "CYS", 'C'}, {"ASH", "ASP", 'D'}, {"AS4", "ASP", 'D'},
        {"GLH", "GLU", 'E'}, {"GL4", "GLU", 'E'}, {"LYN", "LYS", 'K'}, {"TYM", "TYR", 'Y'},
    };
    for (const auto& [name, standard, letter] : variants) {
        EXPECT_EQ(standard_residue_name(name), standard) << name;
        EXPECT_EQ(one_letter_code(name, {}), letter) << name;
    }
    EXPECT_EQ(standard_residue_name("MSE"), "MSE");
    EXPECT_EQ(standard_residue_name("HIS"), "HIS");
    EXPECT_EQ(standard_residue_name(""), "");
}

TEST(ResidueCodes, NamesAreTrimmed) {
    EXPECT_EQ(standard_residue_name(" HSD "), "HIS");
    EXPECT_EQ(standard_residue_name(" DA"), "DA");
    EXPECT_EQ(standard_residue_name("   "), "");
    EXPECT_EQ(one_letter_code("ALA ", {}), 'A');
    EXPECT_EQ(one_letter_code(" GL4 ", {}), 'E');
    EXPECT_EQ(one_letter_code(" MSE", {}), 'M');
    EXPECT_EQ(one_letter_code("XYZ ", {{"XYZ", "TRP"}}), 'W');
}

TEST(ResidueCodes, ModresWinsOverVariantName) {
    EXPECT_EQ(one_letter_code("HSE", {{"HSE", "SER"}}), 'S');
    EXPECT_EQ(one_letter_code("HSE", {}), 'H');
    EXPECT_EQ(one_letter_code(" HSE ", {{"HSE", "SER"}}), 'S');
    EXPECT_EQ(one_letter_code("HSE", {{"HSE", "HOH"}}), 'X');
    // OEChem knows CYX as a standard residue, so MODRES does not change it.
    EXPECT_EQ(one_letter_code("CYX", {{"CYX", "ALA"}}), 'C');
}

TEST(ResidueCodes, ModifiedResidueParentsTable) {
    const auto& parents = modified_residue_parents();
    EXPECT_EQ(parents.size(), 15U);
    EXPECT_EQ(parents.at("MSE"), "MET");
    EXPECT_EQ(parents.at("NEP"), "HIS");
    EXPECT_EQ(&parents, &modified_residue_parents());
}

TEST(ResidueCodes, ThreeLetter) {
    const std::string letters = "ACDEFGHIKLMNPQRSTVWY";
    const std::vector<std::string> names = {"ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS",
                                            "ILE", "LYS", "LEU", "MET", "ASN", "PRO", "GLN",
                                            "ARG", "SER", "THR", "VAL", "TRP", "TYR"};
    ASSERT_EQ(letters.size(), names.size());
    for (std::size_t i = 0; i < letters.size(); ++i) {
        const char lower = static_cast<char>(letters[i] - 'A' + 'a');
        EXPECT_EQ(three_letter_code(letters[i]), names[i]) << letters[i];
        EXPECT_EQ(three_letter_code(lower), names[i]) << lower;
    }
    for (const char other : {'B', 'J', 'O', 'U', 'X', 'Z', 'x', '-', ' ', '\0', '\xe9'}) {
        EXPECT_FALSE(three_letter_code(other)) << static_cast<int>(other);
    }
}
