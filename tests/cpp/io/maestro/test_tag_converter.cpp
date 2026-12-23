#include <gtest/gtest.h>

#include <stdexcept>

#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro/tag_converter.h"
#include "vallis/chem/io/oechem_config.h"

namespace vallis::chem::io::maestro::test {

// --- IsFullMaestroKey ---

TEST(TagConverterTest, IsFullMaestroKey_FullKey) {
    EXPECT_TRUE(TagConverter::IsFullMaestroKey("r_m_x_coord"));
    EXPECT_TRUE(TagConverter::IsFullMaestroKey("i_m_atomic_number"));
    EXPECT_TRUE(TagConverter::IsFullMaestroKey("s_m_pdb_atom_name"));
    EXPECT_TRUE(TagConverter::IsFullMaestroKey("b_m_is_aromatic"));
    EXPECT_TRUE(TagConverter::IsFullMaestroKey("r_user_myenergy"));
    EXPECT_TRUE(TagConverter::IsFullMaestroKey("r_i_glide_gscore"));
}

TEST(TagConverterTest, IsFullMaestroKey_NotFull) {
    EXPECT_FALSE(TagConverter::IsFullMaestroKey("x_coord"));
    EXPECT_FALSE(TagConverter::IsFullMaestroKey("m_x_coord"));
    EXPECT_FALSE(TagConverter::IsFullMaestroKey(""));
    EXPECT_FALSE(TagConverter::IsFullMaestroKey("ab"));
    EXPECT_FALSE(TagConverter::IsFullMaestroKey("x_"));
    // 'z' is not a valid type prefix
    EXPECT_FALSE(TagConverter::IsFullMaestroKey("z_m_foo"));
}

// --- ToFormatted ---

TEST(TagConverterTest, ToFormatted_TagAll) {
    TagConverter conv(TAG_ALL);
    EXPECT_EQ(conv.ToFormatted("r_m_pdb_tfactor"), "r_m_pdb_tfactor");
}

TEST(TagConverterTest, ToFormatted_TagName) {
    TagConverter conv(TAG_NAME);
    EXPECT_EQ(conv.ToFormatted("r_m_pdb_tfactor"), "pdb_tfactor");
}

TEST(TagConverterTest, ToFormatted_TagTypeAndName) {
    TagConverter conv(TAG_TYPE | TAG_NAME);
    EXPECT_EQ(conv.ToFormatted("r_m_pdb_tfactor"), "r_pdb_tfactor");
}

TEST(TagConverterTest, ToFormatted_TagOwnerAndName) {
    TagConverter conv(TAG_OWNER | TAG_NAME);
    EXPECT_EQ(conv.ToFormatted("r_m_pdb_tfactor"), "m_pdb_tfactor");
}

TEST(TagConverterTest, ToFormatted_TagTypeAndOwner) {
    TagConverter conv(TAG_TYPE | TAG_OWNER);
    EXPECT_EQ(conv.ToFormatted("r_m_pdb_tfactor"), "r_m");
}

TEST(TagConverterTest, ToFormatted_TagNone) {
    TagConverter conv(TAG_NONE);
    EXPECT_EQ(conv.ToFormatted("r_m_pdb_tfactor"), "");
}

TEST(TagConverterTest, ToFormatted_NonMaestroKey) {
    TagConverter conv(TAG_NAME);
    // Keys that don't match t_o_d pattern are returned as-is
    EXPECT_EQ(conv.ToFormatted("custom_key"), "custom_key");
}

// --- ToMaestroTag ---

TEST(TagConverterTest, ToMaestroTag_AlreadyFull) {
    TagConverter conv;
    EXPECT_EQ(conv.ToMaestroTag("r_m_pdb_tfactor"), "r_m_pdb_tfactor");
}

TEST(TagConverterTest, ToMaestroTag_NameOnly_WithTypeHint) {
    TagConverter conv(TAG_ALL, "user");
    EXPECT_EQ(conv.ToMaestroTag("pdb_tfactor", 'r'), "r_user_pdb_tfactor");
}

TEST(TagConverterTest, ToMaestroTag_OwnerAndName_WithTypeHint) {
    TagConverter conv;
    EXPECT_EQ(conv.ToMaestroTag("m_pdb_tfactor", 'r'), "r_m_pdb_tfactor");
}

TEST(TagConverterTest, ToMaestroTag_NameOnly_NoTypeHint) {
    TagConverter conv(TAG_ALL, "user");
    // No type hint → defaults to 's' (string)
    EXPECT_EQ(conv.ToMaestroTag("myfield"), "s_user_myfield");
}

TEST(TagConverterTest, ToMaestroTag_CustomDefaultOwner) {
    TagConverter conv(TAG_ALL, "glide");
    EXPECT_EQ(conv.ToMaestroTag("gscore", 'r'), "r_glide_gscore");
}

TEST(ReaderConfigTest, ConfTestDefaultsAndValidates) {
    maestro::ReaderConfig cfg;
    EXPECT_EQ(cfg.GetConfTest(), oechem::CONF_TEST_DEFAULT);
    cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
    EXPECT_EQ(cfg.GetConfTest(), oechem::CONF_TEST_ISOMERIC);
    EXPECT_THROW(cfg.SetConfTest(5), std::invalid_argument);
}

} // namespace vallis::chem::io::maestro::test
