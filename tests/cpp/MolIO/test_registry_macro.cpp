#include <gtest/gtest.h>

#include "vallis/chem/MolIO/MolIO.h"

namespace {

// Minimal handlers: only registration is under test, so the factories are never called.
class TestHandlerA : public Vallis::MolIO::FormatHandler {
public:
    using FormatHandler::make_reader;

    Vallis::MolIO::FormatInfo info() const override {
        Vallis::MolIO::FormatInfo fi;
        fi.name = "vallis-test-a";
        fi.extensions = {".vallistesta"};
        return fi;
    }
    std::unique_ptr<Vallis::MolIO::MolSource> make_reader(
        const std::string& /*path*/, const std::any& /*config*/) const override {
        return nullptr;
    }
    std::unique_ptr<Vallis::MolIO::MolSink> make_writer(const std::string& /*path*/,
                                                        const std::any& /*config*/) const override {
        return nullptr;
    }
};

class TestHandlerB : public Vallis::MolIO::FormatHandler {
public:
    using FormatHandler::make_reader;

    Vallis::MolIO::FormatInfo info() const override {
        Vallis::MolIO::FormatInfo fi;
        fi.name = "vallis-test-b";
        fi.extensions = {".vallistestb"};
        return fi;
    }
    std::unique_ptr<Vallis::MolIO::MolSource> make_reader(
        const std::string& /*path*/, const std::any& /*config*/) const override {
        return nullptr;
    }
    std::unique_ptr<Vallis::MolIO::MolSink> make_writer(const std::string& /*path*/,
                                                        const std::any& /*config*/) const override {
        return nullptr;
    }
};

} // namespace

// Two invocations in one translation unit: a regression guard for the
// __COUNTER__ expansion in the macro (a direct ## paste would redefine the symbol).
VALLIS_MOLIO_REGISTER_FORMAT(TestHandlerA)
VALLIS_MOLIO_REGISTER_FORMAT(TestHandlerB)

namespace Vallis::MolIO::test {

TEST(RegistryMacro, TwoRegistrationsInOneFileBothRegister) {
    const auto& registry = FormatRegistry::instance();
    const auto* a = registry.lookup("x.vallistesta");
    const auto* b = registry.lookup("x.vallistestb");
    ASSERT_NE(a, nullptr);
    ASSERT_NE(b, nullptr);
    EXPECT_EQ(a->info().name, "vallis-test-a");
    EXPECT_EQ(b->info().name, "vallis-test-b");
}

} // namespace Vallis::MolIO::test
