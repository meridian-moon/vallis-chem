#include <gtest/gtest.h>

#include "vallis/chem/MolAnnotation/value.h"

#include <string>

namespace Vallis::MolAnnotation {

TEST(Point3, DefaultsToOriginAndCompares) {
    EXPECT_EQ(Point3{}, (Point3{0.0, 0.0, 0.0}));
    EXPECT_FALSE((Point3{1.0, 2.0, 3.0}) == (Point3{1.0, 2.0, 3.5}));
}

TEST(Blob, KeepsBinaryBytesAndMimeType) {
    Blob b{std::string("\x00\xff\x10", 3), "image/png"};
    EXPECT_EQ(b.bytes.size(), 3u);
    EXPECT_EQ(b, (Blob{std::string("\x00\xff\x10", 3), "image/png"}));
}

TEST(Blob, OmittedParticipatesInEquality) {
    Blob a{"", "image/png", true};
    Blob b{"", "image/png", false};
    EXPECT_FALSE(a == b);
}

} // namespace Vallis::MolAnnotation
