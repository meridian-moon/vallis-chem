#include <gtest/gtest.h>

#include "support/fixtures.h"
#include "vallis/chem/io.h"
#include "vallis/chem/io/mmcif_handler.h"
#include "vallis/chem/io/structure/mmcif.h"

#include <oechem.h>
#include <oeplatform.h>
#include <oesystem.h>

#include <sys/resource.h>
#include <unistd.h>

#include <array>
#include <cerrno>
#include <csignal>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::io {
void io_force_link_mmcif_handler();

namespace test {

namespace {

using vallis::chem::io::structure::read_text_file;

/// Caps the size of files this process writes, so a write past the cap
/// fails with EFBIG the way a full disk fails with ENOSPC.
///
/// RLIMIT_FSIZE is per process and ignores pipes and terminals, so test
/// output is unaffected; SIGXFSZ is ignored so the write fails instead of
/// killing the process. Both are restored on destruction.
///
/// A sandbox or hard limit can refuse either change. Without the cap the
/// writes succeed and the test would fail for the wrong reason, so callers
/// check Error() and skip instead.
class FileSizeLimit {
public:
    explicit FileSizeLimit(rlim_t bytes) {
        if (getrlimit(RLIMIT_FSIZE, &saved_) != 0) {
            error_ = std::string("getrlimit(RLIMIT_FSIZE) failed: ") + std::strerror(errno);
            return;
        }
        saved_handler_ = std::signal(SIGXFSZ, SIG_IGN);
        if (saved_handler_ == SIG_ERR) {
            error_ = std::string("signal(SIGXFSZ, SIG_IGN) failed: ") + std::strerror(errno);
            return;
        }
        rlimit capped = saved_;
        capped.rlim_cur = bytes;
        if (setrlimit(RLIMIT_FSIZE, &capped) != 0) {
            error_ = std::string("setrlimit(RLIMIT_FSIZE) failed: ") + std::strerror(errno);
            std::signal(SIGXFSZ, saved_handler_);
            saved_handler_ = SIG_ERR;
            return;
        }
        capped_ = true;
    }
    ~FileSizeLimit() {
        if (capped_) setrlimit(RLIMIT_FSIZE, &saved_);
        if (saved_handler_ != SIG_ERR) std::signal(SIGXFSZ, saved_handler_);
    }
    FileSizeLimit(const FileSizeLimit&) = delete;
    FileSizeLimit& operator=(const FileSizeLimit&) = delete;

    /// Empty when the cap is in place; otherwise why it is not.
    const std::string& Error() const { return error_; }

private:
    rlimit saved_{};
    void (*saved_handler_)(int) = SIG_ERR;
    bool capped_ = false;
    std::string error_;
};

/// An OEThrow handler that counts warnings and throws on each, as a caller's
/// handler may.
class ThrowingWarningHandler final : public OESystem::OEErrorHandlerImplBase {
public:
    explicit ThrowingWarningHandler(int* calls) : calls_(calls) {}
    void Msg(unsigned int level, const std::string&) override {
        if (level != OESystem::OEErrorLevel::Warning) return;
        ++*calls_;
        throw std::runtime_error("handler refuses warnings");
    }
    OESystem::OEErrorHandlerImplBase* CreateCopy() const override {
        return new ThrowingWarningHandler(calls_);
    }

private:
    int* calls_;
};

/// Installs a handler on OEThrow for one scope and puts back a copy of the one it
/// replaced, even when an assertion fails. A copy, because OEThrow deletes the
/// handler it owned when it is given a new one.
class ScopedErrorHandler {
public:
    explicit ScopedErrorHandler(OESystem::OEErrorHandlerImplBase& handler)
        : previous_(OESystem::OEThrow.GetHandlerImpl()->CreateCopy()) {
        OESystem::OEThrow.SetHandlerImpl(&handler, false);
    }
    ~ScopedErrorHandler() { OESystem::OEThrow.SetHandlerImpl(previous_.release(), true); }
    ScopedErrorHandler(const ScopedErrorHandler&) = delete;
    ScopedErrorHandler& operator=(const ScopedErrorHandler&) = delete;

private:
    std::unique_ptr<OESystem::OEErrorHandlerImplBase> previous_;
};

} // namespace

class MmcifHandlerTest : public ::testing::Test {
protected:
    void SetUp() override {
        vallis::chem::io::io_force_link_mmcif_handler();
        tmpdir_ = std::filesystem::temp_directory_path() /
                  ("oeio_mmcif_test_" + std::to_string(getpid()));
        std::filesystem::create_directories(tmpdir_);
    }

    void TearDown() override { std::filesystem::remove_all(tmpdir_); }

    static void WriteText(const std::filesystem::path& path, const std::string& text) {
        std::ofstream out(path, std::ios::binary);
        out << text;
    }

    static std::string GoodBlockText() { return std::string("data_good\n") + MINIMAL_ATOMS; }

    /// A small-molecule CIF (no `_atom_site.` items, so no mmCIF block).
    ///
    /// Written by hand: OEChem's CIF writer refuses a molecule built from
    /// SMILES ("Unable to write ... to a Crystallographic Information File").
    static void WriteSmallMoleculeCif(const std::filesystem::path& path) {
        WriteText(path, R"(data_nacl
_cell_length_a 5.64
_cell_length_b 5.64
_cell_length_c 5.64
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0.0 0.0 0.0
Cl1 Cl 0.5 0.5 0.5
)");
    }

    std::filesystem::path tmpdir_;
};

TEST_F(MmcifHandlerTest, CifAndMmcifRouteToNewHandler) {
    for (const char* ext : {"x.cif", "x.mmcif", "x.cif.gz", "X.MMCIF.GZ"})
        EXPECT_EQ(vallis::chem::io::FormatRegistry::Instance().Lookup(ext)->Info().name, "mmCIF")
            << ext;
}

TEST_F(MmcifHandlerTest, ReadsSchrodingerFileThroughRegistry) {
    std::size_t n = 0;
    for (auto& mol :
         vallis::chem::io::read(vallis::chem::io::test::fixture_path("schrodinger_style.cif"))) {
        ++n;
        EXPECT_TRUE(OEChem::OEHasPDBData(mol, "SEQRES"));
    }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, MultiModelYieldsOneRecordPerModel) {
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(vallis::chem::io::test::fixture_path("1l2y.cif.gz"))) {
        (void)mol;
        ++n;
    }
    EXPECT_EQ(n, 38u);
}

TEST_F(MmcifHandlerTest, ReadsIntoDefaultTypeAndGraphMol) {
    const std::string path = vallis::chem::io::test::fixture_path("1crn.cif.gz");
    // The default range yields OEMol, which Next(OEMolBase&) fills.
    std::vector<unsigned> default_atoms;
    for (auto& mol : vallis::chem::io::read(path)) {
        EXPECT_EQ(mol.NumConfs(), 1u);
        EXPECT_TRUE(OEChem::OEHasPDBData(mol));
        default_atoms.push_back(mol.NumAtoms());
    }
    std::vector<unsigned> graph_atoms;
    for (auto& mol : vallis::chem::io::read(path).As<OEChem::OEGraphMol>()) {
        EXPECT_TRUE(OEChem::OEHasPDBData(mol));
        graph_atoms.push_back(mol.NumAtoms());
    }
    ASSERT_EQ(default_atoms.size(), 1u);
    EXPECT_EQ(default_atoms, graph_atoms);
    EXPECT_EQ(default_atoms[0], 327u);
}

TEST_F(MmcifHandlerTest, SmallMoleculeCifDelegatesToOEChem) {
    // write a small-molecule CIF, read it back through io
    const auto path = tmpdir_ / "nacl.cif";
    WriteSmallMoleculeCif(path);
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(path.string())) {
        EXPECT_GT(mol.NumAtoms(), 0u);
        ++n;
    }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, ExplicitFormatUsesOEChem) {
    vallis::chem::io::oechem::ReaderConfig cfg;
    cfg.format = OEChem::OEFormat::MMCIF;
    auto src = vallis::chem::io::FormatRegistry::Instance().Lookup("x.cif")->MakeReader(
        vallis::chem::io::test::fixture_path("1crn.cif.gz"), cfg);
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(src->Next(mol));
    EXPECT_FALSE(OEChem::OEHasPDBData(mol)); // OEChem's own reader attaches no PDB pairs
}

TEST_F(MmcifHandlerTest, ExplicitFormatOnMmcifExtensionIsQuiet) {
    // ".mmcif" is not in OEChem's table; the delegated open must not warn
    // about the extension it is about to override.
    const auto copy = tmpdir_ / "crambin.mmcif.gz";
    std::filesystem::copy_file(vallis::chem::io::test::fixture_path("1crn.cif.gz"), copy);
    vallis::chem::io::oechem::ReaderConfig cfg;
    cfg.format = OEChem::OEFormat::MMCIF;
    CapturedWarnings warnings;
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(copy.string(), std::any{cfg})) {
        EXPECT_GT(mol.NumAtoms(), 0u);
        ++n;
    }
    EXPECT_EQ(n, 1u);
    EXPECT_EQ(warnings.Str(), "");
}

TEST_F(MmcifHandlerTest, BadBlockResynchronizes) {
    const auto path = tmpdir_ / "two.cif";
    WriteText(path,
              "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n" + GoodBlockText());
    auto src = vallis::chem::io::FormatRegistry::Instance()
                   .Lookup(path.string())
                   ->MakeReader(path.string(), {});
    EXPECT_TRUE(src->CanResynchronize());
    EXPECT_FALSE(src->Position().has_value());
    OEChem::OEGraphMol mol;
    auto r1 = src->TryNext(mol);
    EXPECT_EQ(r1.status, vallis::chem::io::ReadStatus::RECORD_ERROR);
    EXPECT_TRUE(r1.resynchronized);
    EXPECT_EQ(src->TryNext(mol).status, vallis::chem::io::ReadStatus::OK);
    EXPECT_EQ(src->TryNext(mol).status, vallis::chem::io::ReadStatus::END_OF_STREAM);
}

TEST_F(MmcifHandlerTest, BooleanNextStopsAtBadBlockWithWarning) {
    // Spec 5.6: Next() returns false at a failing block, as other io
    // readers do; only TryNext() resynchronizes past it.
    const auto path = tmpdir_ / "three.cif";
    WriteText(path, GoodBlockText() +
                        "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n" +
                        "data_after\n" + MINIMAL_ATOMS);
    CapturedWarnings warnings;
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(path.string())) {
        EXPECT_EQ(mol.NumAtoms(), 3u);
        ++n;
    }
    EXPECT_EQ(n, 1u);
    EXPECT_NE(warnings.Str().find("bad"), std::string::npos) << warnings.Str();
}

TEST_F(MmcifHandlerTest, BooleanNextStaysFalseAfterBadBlock) {
    const auto path = tmpdir_ / "two.cif";
    WriteText(path,
              "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n" + GoodBlockText());
    CapturedWarnings warnings;
    auto src = vallis::chem::io::FormatRegistry::Instance()
                   .Lookup(path.string())
                   ->MakeReader(path.string(), {});
    OEChem::OEGraphMol mol;
    EXPECT_FALSE(src->Next(mol));
    EXPECT_EQ(mol.NumAtoms(), 0u);
    // A stream that has reported its end does not resume at the next block.
    EXPECT_FALSE(src->Next(mol));
    EXPECT_EQ(count_of(warnings.Str(), "bad"), 1u) << warnings.Str();
}

TEST_F(MmcifHandlerTest, AltLocOnlyModelIsSkippedAndCountedOnce) {
    // Every atom of block "alt" has alt loc B, so without the ALTLOC flavor
    // it converts to an empty molecule; OEChem's PDB reader yields nothing.
    // The first " . " of each atom row is its label_alt_id.
    std::string alt = std::string("data_alt\n") + MINIMAL_ATOMS;
    for (std::size_t line = 0; line < alt.size(); line = alt.find('\n', line) + 1) {
        const std::size_t end = alt.find('\n', line);
        const std::size_t at = alt.find(" . ", line);
        if (at != std::string::npos && at < end) alt.replace(at, 3, " B ");
        if (end == std::string::npos) break;
    }
    const auto path = tmpdir_ / "alt.cif";
    WriteText(path, "data_meta\n_entry.id META\n" + alt + GoodBlockText());
    CapturedWarnings warnings;
    std::size_t n = 0;
    {
        for (auto& mol : vallis::chem::io::read(path.string())) {
            EXPECT_EQ(mol.NumAtoms(), 3u);
            ++n;
        }
    }
    EXPECT_EQ(n, 1u);
    const std::string text = warnings.Str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find("meta"), std::string::npos) << text;
    EXPECT_NE(text.find("1 model"), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, DroppingAReaderEarlyWithAThrowingHandlerDoesNotTerminate) {
    // Block "alt" is skipped while the first record is read, so the destructor owes
    // the skip warning; the handler throws on it. A destructor is noexcept, so the
    // exception must not escape.
    std::string alt = std::string("data_alt\n") + MINIMAL_ATOMS;
    for (std::size_t line = 0; line < alt.size(); line = alt.find('\n', line) + 1) {
        const std::size_t end = alt.find('\n', line);
        const std::size_t at = alt.find(" . ", line);
        if (at != std::string::npos && at < end) alt.replace(at, 3, " B ");
        if (end == std::string::npos) break;
    }
    const auto path = tmpdir_ / "alt_early.cif";
    WriteText(path, alt + GoodBlockText() + "data_more\n" + MINIMAL_ATOMS);
    int calls = 0;
    ThrowingWarningHandler handler(&calls);
    {
        const ScopedErrorHandler scope(handler);
        auto src = vallis::chem::io::FormatRegistry::Instance()
                       .Lookup(path.string())
                       ->MakeReader(path.string(), {});
        OEChem::OEGraphMol mol;
        EXPECT_TRUE(src->Next(mol));
        EXPECT_EQ(calls, 0);
    }
    EXPECT_EQ(calls, 1);
}

TEST_F(MmcifHandlerTest, FormatDescriptionNamesVallisChem) {
    const auto path = tmpdir_ / "any.cif";
    EXPECT_EQ(
        vallis::chem::io::FormatRegistry::Instance().Lookup(path.string())->Info().description,
        "Macromolecular CIF (vallis-chem native)");
}

TEST_F(MmcifHandlerTest, ConfigWarningsAreIssuedOncePerReader) {
    vallis::chem::io::oechem::ReaderConfig cfg;
    cfg.conf_test = vallis::chem::io::oechem::CONF_TEST_OMEGA;
    cfg.iflavor_format = OEChem::OEFormat::PDB;
    cfg.iflavor = OEChem::OEIFlavor::PDB::DEFAULT;
    CapturedWarnings warnings;
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(vallis::chem::io::test::fixture_path("1l2y.cif.gz"),
                                            std::any{cfg})) {
        (void)mol;
        ++n;
    }
    EXPECT_EQ(n, 38u);
    const std::string text = warnings.Str();
    EXPECT_EQ(count_of(text, "conf_test"), 1u) << text;
    EXPECT_EQ(count_of(text, "iflavor_format"), 1u) << text;
}

TEST_F(MmcifHandlerTest, SyntaxErrorAtOpenIsFormatError) {
    const auto path = tmpdir_ / "syntax.cif";
    WriteText(path, "data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1\n");
    EXPECT_THROW(vallis::chem::io::read(path.string()), vallis::chem::io::FormatError);
}

namespace {

std::string read_bytes(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

/// ISIZE of the last gzip member: the uncompressed length mod 2^32,
/// little-endian in the final four bytes (RFC 1952).
std::uint32_t gzip_isize(const std::string& bytes) {
    std::uint32_t v = 0;
    for (std::size_t i = 1; i <= 4; ++i)
        v = (v << 8U) |
            static_cast<std::uint32_t>(static_cast<unsigned char>(bytes[bytes.size() - i]));
    return v;
}

} // namespace

TEST_F(MmcifHandlerTest, IntactGzipFixturesReadInFull) {
    for (const char* id : {"1aho", "1bna", "1crn", "1l2y", "2buk", "3htb"}) {
        const std::string path = vallis::chem::io::test::fixture_path(std::string(id) + ".cif.gz");
        EXPECT_EQ(read_text_file(path).size(), gzip_isize(read_bytes(path))) << id;
        std::size_t n = 0;
        for (auto& mol : vallis::chem::io::read(path)) {
            EXPECT_GT(mol.NumAtoms(), 0u) << id;
            ++n;
        }
        EXPECT_EQ(n, std::string(id) == "1l2y" ? 38u : 1u) << id;
    }
}

TEST_F(MmcifHandlerTest, TruncatedOrCorruptGzipIsFormatErrorAtOpen) {
    const std::string whole = read_bytes(vallis::chem::io::test::fixture_path("1crn.cif.gz"));
    std::string bad_crc = whole;
    bad_crc[bad_crc.size() - 6] =
        static_cast<char>(static_cast<unsigned char>(bad_crc[bad_crc.size() - 6]) ^ 0xffU);
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"half", whole.substr(0, whole.size() / 2)},
        {"last_block", whole.substr(0, whole.size() - 100)},
        {"no_trailer", whole.substr(0, whole.size() - 8)},
        {"no_isize", whole.substr(0, whole.size() - 4)},
        {"bad_crc", bad_crc},
    };
    for (const auto& [name, bytes] : cases) {
        const std::string path = (tmpdir_ / (name + ".cif.gz")).string();
        WriteText(path, bytes);
        try {
            vallis::chem::io::read(path);
            ADD_FAILURE() << name << ": no exception";
        } catch (const vallis::chem::io::FormatError& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find("gzip"), std::string::npos) << name << ": " << what;
            EXPECT_NE(what.find(path), std::string::npos) << name << ": " << what;
        }
    }
}

TEST_F(MmcifHandlerTest, GzipCutAtBlockBoundaryIsFormatErrorAtOpen) {
    // One gzip member per block, cut just after the second member's header:
    // the surviving text is a complete, valid one-block document, so only
    // the gzip framing can tell that the second block is missing.
    std::string first, second;
    ASSERT_TRUE(OEPlatform::OECompress(first, GoodBlockText(), "gz"));
    ASSERT_TRUE(OEPlatform::OECompress(second, std::string("data_second\n") + MINIMAL_ATOMS, "gz"));
    ASSERT_EQ(first.substr(0, 2), "\x1f\x8b");

    const std::string whole = (tmpdir_ / "whole.cif.gz").string();
    WriteText(whole, first + second);
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(whole)) {
        (void)mol;
        ++n;
    }
    ASSERT_EQ(n, 2u);

    const std::string cut = (tmpdir_ / "cut.cif.gz").string();
    WriteText(cut, first + second.substr(0, 10));
    {
        // Context, not a requirement: with the OpenEye release this was
        // written against, OEPlatform's own gzip stream reads the cut file as
        // the whole first block and reports no error, which is why io
        // checks the framing itself. A release that starts reporting the cut
        // changes this property, not the outcome below.
        OEPlatform::oeifstream file(cut.c_str());
        OEPlatform::oeigzstream gz(&file, false);
        std::string text(4096, '\0');
        text.resize(gz.read(text.data(), text.size()));
        RecordProperty("oeplatform_reads_cut_gzip_silently",
                       text == GoodBlockText() ? "true" : "false");
    }
    EXPECT_THROW(vallis::chem::io::read(cut), vallis::chem::io::FormatError);
}

TEST_F(MmcifHandlerTest, ExplicitFormatTruncatedGzipIsFormatErrorAtOpen) {
    // OEChem reads gzip through OEPlatform, which reads a truncated stream as
    // a clean, shorter text, so the delegated path checks the framing first.
    const std::string whole = read_bytes(vallis::chem::io::test::fixture_path("1crn.cif.gz"));
    const std::string cut = (tmpdir_ / "cut.cif.gz").string();
    WriteText(cut, whole.substr(0, whole.size() - 4));
    vallis::chem::io::oechem::ReaderConfig cfg;
    cfg.format = OEChem::OEFormat::MMCIF;
    try {
        vallis::chem::io::read(cut, std::any{cfg});
        ADD_FAILURE() << "no exception";
    } catch (const vallis::chem::io::FormatError& e) {
        const std::string what = e.what();
        EXPECT_NE(what.find("gzip"), std::string::npos) << what;
        EXPECT_NE(what.find(cut), std::string::npos) << what;
    }
    // The intact file still reads through OEChem.
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(vallis::chem::io::test::fixture_path("1crn.cif.gz"),
                                            std::any{cfg})) {
        EXPECT_GT(mol.NumAtoms(), 0u);
        ++n;
    }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, GzSuffixWithoutGzipMagicIsFormatErrorAtOpen) {
    // A damaged magic number must not let a .gz file bypass the gzip checks,
    // on either the native or the explicit-format (OEChem) path.
    std::string bad_magic = read_bytes(vallis::chem::io::test::fixture_path("1crn.cif.gz"));
    bad_magic[0] = static_cast<char>(static_cast<unsigned char>(bad_magic[0]) ^ 0xffU);
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"bad_magic", bad_magic},
        {"plain_text", GoodBlockText()},
    };
    vallis::chem::io::oechem::ReaderConfig explicit_cfg;
    explicit_cfg.format = OEChem::OEFormat::MMCIF;
    for (const auto& [name, bytes] : cases) {
        const std::string path = (tmpdir_ / (name + ".cif.gz")).string();
        WriteText(path, bytes);
        for (const bool explicit_format : {false, true}) {
            const std::string label = name + (explicit_format ? " (explicit)" : " (native)");
            try {
                if (explicit_format)
                    vallis::chem::io::read(path, std::any{explicit_cfg});
                else
                    vallis::chem::io::read(path);
                ADD_FAILURE() << label << ": no exception";
            } catch (const vallis::chem::io::FormatError& e) {
                const std::string what = e.what();
                EXPECT_NE(what.find("gzip"), std::string::npos) << label << ": " << what;
                EXPECT_NE(what.find(path), std::string::npos) << label << ": " << what;
            }
        }
    }
}

TEST_F(MmcifHandlerTest, ReadTextGzHelperDecompresses) {
    const std::string path = vallis::chem::io::test::fixture_path("1crn.cif.gz");
    const std::string text = read_text_gz(path);
    EXPECT_EQ(text.rfind("data_", 0), 0u) << text.substr(0, 16);
    EXPECT_EQ(text.size(), gzip_isize(read_bytes(path)));
}

TEST_F(MmcifHandlerTest, MultiMemberGzipReadsEveryMember) {
    // bgzip and `cat a.gz b.gz` both produce several gzip members in one file.
    const std::string one = read_bytes(vallis::chem::io::test::fixture_path("1crn.cif.gz"));
    const std::string path = (tmpdir_ / "two_members.cif.gz").string();
    WriteText(path, one + one);
    EXPECT_EQ(read_text_file(path).size(), 2u * gzip_isize(one));
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(path)) {
        EXPECT_EQ(mol.NumAtoms(), 327u);
        ++n;
    }
    EXPECT_EQ(n, 2u);
}

TEST_F(MmcifHandlerTest, ZeroPaddingAfterGzipIsIgnored) {
    // Tape and block-device copies pad the file with zero bytes after the
    // last member; gzip itself accepts that.
    const std::string path = (tmpdir_ / "padded.cif.gz").string();
    WriteText(path, read_bytes(vallis::chem::io::test::fixture_path("1crn.cif.gz")) +
                        std::string(512, '\0'));
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(path)) {
        (void)mol;
        ++n;
    }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, WritesMmcifThatOEChemReads) {
    for (const char* name : {"out.cif", "out.mmcif", "out.mmcif.gz"}) {
        const std::string path = (tmpdir_ / name).string();
        {
            auto w = vallis::chem::io::write(path);
            OEChem::OEGraphMol m;
            OEChem::OESmilesToMol(m, "CCO");
            m.SetTitle("ethanol");
            EXPECT_TRUE(w.Append(m));
        }
        OEChem::oemolistream ifs;
        {
            OESystem::OEScopedErrorLevelOverride quiet(OESystem::OEErrorLevel::Error);
            ASSERT_TRUE(ifs.open(path));
        }
        ifs.SetFormat(OEChem::OEFormat::MMCIF);
        OEChem::OEGraphMol back;
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, back)) << name;
        EXPECT_EQ(back.NumAtoms(), 3u) << name;
        if (std::string(name).size() > 3 &&
            std::string(name).substr(std::string(name).size() - 3) == ".gz") {
            std::ifstream raw(path, std::ios::binary);
            std::array<unsigned char, 2> magic = {0, 0};
            raw.read(reinterpret_cast<char*>(magic.data()), 2);
            EXPECT_TRUE(magic[0] == 0x1f && magic[1] == 0x8b) << name;
        }
    }
}

TEST_F(MmcifHandlerTest, ExplicitFormatWritesThroughOEChem) {
    const std::string path = (tmpdir_ / "out.mmcif").string();
    vallis::chem::io::oechem::WriterConfig cfg;
    cfg.format = OEChem::OEFormat::MMCIF;
    {
        CapturedWarnings warnings;
        auto w = vallis::chem::io::write(path, std::any{cfg});
        OEChem::OEGraphMol m;
        OEChem::OESmilesToMol(m, "CCO");
        m.SetTitle("ethanol");
        EXPECT_TRUE(w.Append(m));
        w.Close();
        EXPECT_EQ(warnings.Str(), "");
    }
    // io's own writer always emits _vallis_bond; OEChem's does not.
    const std::string text = read_text_file(path);
    EXPECT_NE(text.find("data_ethanol"), std::string::npos) << text;
    EXPECT_EQ(text.find("_vallis_bond"), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, MultiConformerMoleculeWritesOneModelPerConformer) {
    const std::string path = (tmpdir_ / "confs.cif").string();
    OEChem::OEMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    mol.SetTitle("ethanol");
    {
        std::array<float, 9> xyz = {0, 0, 0, 1.5f, 0, 0, 2.0f, 1.4f, 0};
        mol.GetActive()->SetCoords(xyz.data());
        OEChem::OEConfBase* second = mol.NewConf(mol.GetActive());
        std::array<float, 9> moved = {0, 0, 1, 1.5f, 0, 1, 2.0f, 1.4f, 1};
        second->SetCoords(moved.data());
    }
    ASSERT_EQ(mol.NumConfs(), 2u);
    {
        auto w = vallis::chem::io::write(path);
        EXPECT_TRUE(w.Append(mol));
    }
    const std::string text = read_text_file(path);
    EXPECT_EQ(count_of(text, "data_ethanol"), 1u) << text; // one block, two models
    std::vector<double> z;
    for (auto& back : vallis::chem::io::read(path)) {
        ASSERT_EQ(back.NumAtoms(), 3u);
        std::array<float, 3> c;
        OESystem::OEIter<OEChem::OEAtomBase> first = back.GetAtoms();
        back.GetCoords(static_cast<const OEChem::OEAtomBase*>(first), c.data());
        z.push_back(c[2]);
    }
    ASSERT_EQ(z.size(), 2u);
    EXPECT_NEAR(z[0], 0.0, 1e-3);
    EXPECT_NEAR(z[1], 1.0, 1e-3);
}

TEST_F(MmcifHandlerTest, FailedWriteFailsEveryLaterAppendAndWarnsOnce) {
    OEChem::OEMol crn;
    {
        auto range = vallis::chem::io::read(vallis::chem::io::test::fixture_path("1crn.cif.gz"));
        ASSERT_TRUE(range.ReadInto(crn));
    }
    OEChem::OEGraphMol after;
    OEChem::OESmilesToMol(after, "CCO");
    after.SetTitle("after");
    const std::string path = (tmpdir_ / "full.cif").string();
    CapturedWarnings warnings;
    {
        // 1crn's block is several times this cap, but smaller than the
        // stream's buffer, so only a flush can reveal the failure.
        FileSizeLimit cap(4096);
        if (!cap.Error().empty()) GTEST_SKIP() << "file size cap unavailable: " << cap.Error();
        auto w = vallis::chem::io::write(path);
        EXPECT_FALSE(w.Append(crn));
        EXPECT_FALSE(w.Append(after));
        w.Close();
    }
    const std::string text = warnings.Str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find(path), std::string::npos) << text;
    const std::string written = read_text_file(path);
    EXPECT_LE(written.size(), 4096u);
    EXPECT_EQ(written.find("data_after"), std::string::npos);
}

TEST_F(MmcifHandlerTest, GzipFailureAtCloseIsReported) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    mol.SetTitle("ethanol");
    const std::string path = (tmpdir_ / "full.cif.gz").string();
    CapturedWarnings warnings;
    {
        FileSizeLimit cap(16);
        if (!cap.Error().empty()) GTEST_SKIP() << "file size cap unavailable: " << cap.Error();
        auto w = vallis::chem::io::write(path);
        // The compressed bytes are still buffered when append returns; the
        // failure surfaces only when close pushes them and the trailer out.
        EXPECT_TRUE(w.Append(mol));
        w.Close();
    }
    const std::string text = warnings.Str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find(path), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, GzipFailureBeforeCloseIsReported) {
    OEChem::OEMol crn;
    {
        auto range = vallis::chem::io::read(vallis::chem::io::test::fixture_path("1crn.cif.gz"));
        ASSERT_TRUE(range.ReadInto(crn));
    }
    const std::string path = (tmpdir_ / "big.cif.gz").string();
    CapturedWarnings warnings;
    {
        // Enough compressed output to overflow the file stream's buffer, so
        // the failure happens inside an earlier flush, not the final one.
        FileSizeLimit cap(16);
        if (!cap.Error().empty()) GTEST_SKIP() << "file size cap unavailable: " << cap.Error();
        auto w = vallis::chem::io::write(path);
        for (int i = 0; i < 40; ++i) w.Append(crn);
        w.Close();
    }
    const std::string text = warnings.Str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find(path), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, SuccessfulCloseIsSilent) {
    for (const char* name : {"ok.cif", "ok.cif.gz"}) {
        const std::string path = (tmpdir_ / name).string();
        CapturedWarnings warnings;
        {
            auto w = vallis::chem::io::write(path);
            OEChem::OEGraphMol m;
            OEChem::OESmilesToMol(m, "CCO");
            m.SetTitle("ethanol");
            EXPECT_TRUE(w.Append(m));
            w.Close();
        }
        EXPECT_EQ(warnings.Str(), "") << name;
        std::size_t n = 0;
        for (auto& mol : vallis::chem::io::read(path)) {
            (void)mol;
            ++n;
        }
        EXPECT_EQ(n, 1u) << name;
    }
}

TEST_F(MmcifHandlerTest, UnrepresentableRecordWritesNothingAndKeepsEarlierBlocks) {
    const std::string path = (tmpdir_ / "partial.cif").string();
    {
        auto w = vallis::chem::io::write(path);
        OEChem::OEGraphMol good;
        OEChem::OESmilesToMol(good, "CCO");
        good.SetTitle("good");
        EXPECT_TRUE(w.Append(good));
        OEChem::OEGraphMol bad;
        OEChem::OESmilesToMol(bad, "CC");
        bad.SetTitle("bad");
        OEChem::OEAddPDBData(bad, "USER  ",
                             "line one\n;line two"); // passthrough value CIF cannot hold
        CapturedWarnings warnings;
        EXPECT_FALSE(w.Append(bad));
        EXPECT_NE(warnings.Str().find("'bad' not written as mmCIF"), std::string::npos)
            << warnings.Str();
    }
    const std::string text = read_text_file(path);
    EXPECT_NE(text.find("data_good"), std::string::npos);
    EXPECT_EQ(text.find("data_bad"), std::string::npos);
    std::size_t n = 0;
    for (auto& mol : vallis::chem::io::read(path)) {
        (void)mol;
        ++n;
    }
    EXPECT_EQ(n, 1u);
}

} // namespace test
} // namespace vallis::chem::io
