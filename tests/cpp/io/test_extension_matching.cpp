#include <gtest/gtest.h>

#include "vallis/chem/io.h"

#include <oechem.h>

#include <sstream>
#include <string>
#include <vector>

namespace vallis::chem::io::test {

namespace {
std::vector<std::string> split_extensions(const char* list) {
    std::vector<std::string> out;
    std::stringstream ss(list ? list : "");
    std::string ext;
    while (std::getline(ss, ext, ',')) {
        if (!ext.empty()) out.push_back(ext);
    }
    return out;
}
} // namespace

TEST(ExtensionMatchingTest, EveryOEChemExtensionResolvesToOEChem) {
    const auto& registry = FormatRegistry::Instance();
    for (unsigned int fmt = 1; fmt < OEChem::OEFormat::MAXFORMAT; ++fmt) {
        for (const auto& ext : split_extensions(OEChem::OEGetFormatExtension(fmt))) {
            // ".cif" (OEChem's CIF and MMCIF) belongs to io's mmCIF
            // handler, which hands small-molecule CIF back to OEChem.
            const std::string expected = ext == "cif" ? "mmCIF" : "OEChem";
            for (const std::string& path : {"x." + ext, "x." + ext + ".gz"}) {
                const auto* handler = registry.Lookup(path);
                ASSERT_NE(handler, nullptr) << path;
                EXPECT_EQ(handler->Info().name, expected) << path;
            }
        }
    }
}

TEST(ExtensionMatchingTest, LookupIsCaseInsensitive) {
    const auto& registry = FormatRegistry::Instance();
    for (const std::string path : {"x.SDF", "x.Sdf.GZ", "DIR/X.OEB.GZ"}) {
        const auto* handler = registry.Lookup(path);
        ASSERT_NE(handler, nullptr) << path;
        EXPECT_EQ(handler->Info().name, "OEChem") << path;
    }
}

TEST(ExtensionMatchingTest, LookupExtIsCaseInsensitive) {
    EXPECT_NE(FormatRegistry::Instance().LookupExt(".SDF"), nullptr);
}

TEST(ExtensionMatchingTest, CubeAndFchkKeepTheirHandlers) {
    const auto& registry = FormatRegistry::Instance();
    EXPECT_EQ(registry.Lookup("x.cube")->Info().name, "CUBE");
    EXPECT_EQ(registry.Lookup("x.fchk")->Info().name, "FCHK");
}

TEST(ExtensionMatchingTest, SimpleExtension) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.Lookup("test.sdf");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->Info().name, "OEChem");
}

TEST(ExtensionMatchingTest, CompoundExtension) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.Lookup("test.sdf.gz");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->Info().name, "OEChem");
}

TEST(ExtensionMatchingTest, PathWithDirectories) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.Lookup("/some/path/to/file.sdf");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->Info().name, "OEChem");
}

TEST(ExtensionMatchingTest, LookupExtDirect) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.LookupExt(".sdf");
    EXPECT_NE(handler, nullptr);
}

TEST(ExtensionMatchingTest, LookupExtUnknown) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.LookupExt(".unknown");
    EXPECT_EQ(handler, nullptr);
}

TEST(ExtensionMatchingTest, OebGzExtension) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.Lookup("test.oeb.gz");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->Info().name, "OEChem");
}

} // namespace vallis::chem::io::test
