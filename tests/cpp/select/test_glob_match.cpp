// tests/cpp/select/test_glob_match.cpp
// Unit tests for the portable glob_match helper used by Name/Resn predicates.

#include <gtest/gtest.h>

#include <vallis/chem/select/detail/glob_match.h>

using vallis::chem::select::detail::glob_match;

TEST(GlobMatch, ExactStringMatches) {
    EXPECT_TRUE(glob_match("CA", "CA"));
    EXPECT_FALSE(glob_match("CA", "CB"));
    EXPECT_FALSE(glob_match("CA", "CAB"));
    EXPECT_FALSE(glob_match("CA", ""));
    EXPECT_FALSE(glob_match("", "CA"));
    EXPECT_TRUE(glob_match("", ""));
}

TEST(GlobMatch, StarMatchesZeroOrMoreChars) {
    EXPECT_TRUE(glob_match("*", ""));
    EXPECT_TRUE(glob_match("*", "anything"));
    EXPECT_TRUE(glob_match("CA*", "CA"));
    EXPECT_TRUE(glob_match("CA*", "CAB"));
    EXPECT_TRUE(glob_match("CA*", "CAlpha"));
    EXPECT_FALSE(glob_match("CA*", "C"));
    EXPECT_FALSE(glob_match("CA*", "XCA"));
    EXPECT_TRUE(glob_match("*CA", "CA"));
    EXPECT_TRUE(glob_match("*CA", "NCA"));
    EXPECT_TRUE(glob_match("*CA", "XXCA"));
    EXPECT_FALSE(glob_match("*CA", "CAX"));
}

TEST(GlobMatch, QuestionMarkMatchesExactlyOneChar) {
    EXPECT_TRUE(glob_match("H?", "H1"));
    EXPECT_TRUE(glob_match("H?", "HA"));
    EXPECT_FALSE(glob_match("H?", "H"));
    EXPECT_FALSE(glob_match("H?", "HAB"));
    EXPECT_TRUE(glob_match("?", "A"));
    EXPECT_FALSE(glob_match("?", ""));
    EXPECT_FALSE(glob_match("?", "AB"));
}

TEST(GlobMatch, MixedStarAndQuestion) {
    EXPECT_TRUE(glob_match("C*A", "CA"));
    EXPECT_TRUE(glob_match("C*A", "CBA"));
    EXPECT_TRUE(glob_match("C*A", "ChainA"));
    EXPECT_FALSE(glob_match("C*A", "CB"));
    EXPECT_TRUE(glob_match("?*", "A"));
    EXPECT_TRUE(glob_match("?*", "ABC"));
    EXPECT_FALSE(glob_match("?*", ""));
}

TEST(GlobMatch, BiologicalAtomNames) {
    // Real-world patterns the parser sees for PDB atom names.
    EXPECT_TRUE(glob_match("CA", "CA"));
    EXPECT_TRUE(glob_match("H*", "HA"));
    EXPECT_TRUE(glob_match("H*", "HB1"));
    EXPECT_TRUE(glob_match("HD?", "HD1"));
    EXPECT_TRUE(glob_match("HD?", "HD2"));
    EXPECT_FALSE(glob_match("HD?", "HE1"));
}
