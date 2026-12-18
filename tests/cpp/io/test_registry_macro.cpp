#include <gtest/gtest.h>

#include "vallis/chem/io.h"

namespace {

// Minimal handlers: only registration is under test, so the factories are never called.
class TestHandlerA : public vallis::chem::io::FormatHandler {
public:
    using FormatHandler::MakeReader;

    vallis::chem::io::FormatInfo Info() const override {
        vallis::chem::io::FormatInfo fi;
        fi.name = "vallis-test-a";
        fi.extensions = {".vallistesta"};
        return fi;
    }
    std::unique_ptr<vallis::chem::io::Source> MakeReader(
        const std::string& /*path*/, const std::any& /*config*/) const override {
        return nullptr;
    }
    std::unique_ptr<vallis::chem::io::Sink> MakeWriter(const std::string& /*path*/,
                                                       const std::any& /*config*/) const override {
        return nullptr;
    }
};

class TestHandlerB : public vallis::chem::io::FormatHandler {
public:
    using FormatHandler::MakeReader;

    vallis::chem::io::FormatInfo Info() const override {
        vallis::chem::io::FormatInfo fi;
        fi.name = "vallis-test-b";
        fi.extensions = {".vallistestb"};
        return fi;
    }
    std::unique_ptr<vallis::chem::io::Source> MakeReader(
        const std::string& /*path*/, const std::any& /*config*/) const override {
        return nullptr;
    }
    std::unique_ptr<vallis::chem::io::Sink> MakeWriter(const std::string& /*path*/,
                                                       const std::any& /*config*/) const override {
        return nullptr;
    }
};

} // namespace

// Two invocations in one translation unit: a regression guard for the
// __COUNTER__ expansion in the macro (a direct ## paste would redefine the symbol).
VALLIS_IO_REGISTER_FORMAT(TestHandlerA)
VALLIS_IO_REGISTER_FORMAT(TestHandlerB)

namespace vallis::chem::io::test {

TEST(RegistryMacro, TwoRegistrationsInOneFileBothRegister) {
    const auto& registry = FormatRegistry::Instance();
    const auto* a = registry.Lookup("x.vallistesta");
    const auto* b = registry.Lookup("x.vallistestb");
    ASSERT_NE(a, nullptr);
    ASSERT_NE(b, nullptr);
    EXPECT_EQ(a->Info().name, "vallis-test-a");
    EXPECT_EQ(b->Info().name, "vallis-test-b");
}

} // namespace vallis::chem::io::test
