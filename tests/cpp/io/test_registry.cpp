#include <gtest/gtest.h>

#include "vallis/chem/io.h"

// Force-link the OEChem handler when using static libraries
namespace vallis::chem::io {
extern void oeio_force_link_oechem_handler();
}

namespace {
struct ForceLink {
    ForceLink() { vallis::chem::io::oeio_force_link_oechem_handler(); }
};
// Static initialization is the design: the object exists only to reference the
// handler's translation unit so a static library keeps its registration.
// NOLINTNEXTLINE(bugprone-throwing-static-initialization)
const ForceLink force_link_instance;
} // namespace

namespace vallis::chem::io::test {

TEST(FormatRegistryTest, SingletonReturnsConsistentInstance) {
    const auto& instance1 = FormatRegistry::Instance();
    const auto& instance2 = FormatRegistry::Instance();
    EXPECT_EQ(&instance1, &instance2);
}

TEST(FormatRegistryTest, OEChemHandlerRegisteredByDefault) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.Lookup("test.sdf");
    EXPECT_NE(handler, nullptr);
}

TEST(FormatRegistryTest, LookupReturnsNullForUnknownExtension) {
    const auto& registry = FormatRegistry::Instance();
    const auto* handler = registry.Lookup("test.xyz123");
    EXPECT_EQ(handler, nullptr);
}

TEST(FormatRegistryTest, FormatsReturnsNonEmpty) {
    const auto& registry = FormatRegistry::Instance();
    auto formats = registry.Formats();
    EXPECT_GT(formats.size(), 0);
}

TEST(FormatRegistryTest, FormatsContainsOEChem) {
    const auto& registry = FormatRegistry::Instance();
    auto formats = registry.Formats();
    bool found_oechem = false;
    for (const auto& fmt : formats) {
        if (fmt.name == "OEChem") {
            found_oechem = true;
            break;
        }
    }
    EXPECT_TRUE(found_oechem);
}

} // namespace vallis::chem::io::test
