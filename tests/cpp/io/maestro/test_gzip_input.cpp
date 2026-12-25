#include <gtest/gtest.h>

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

#include <oebio.h>
#include <oechem.h>

#include "maestro_test_support.h"
#include "support/fixtures.h"
#include "vallis/chem/io.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro_design_unit_reader.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/maestro_writer.h"
#include "vallis/chem/io/read_status.h"

namespace vallis::chem::io {
void force_link_maestro_handler();

namespace maestro::test {

namespace {

using vallis::chem::io::test::CapturedWarnings;
using vallis::chem::io::test::count_of;

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

// Enough CT blocks that the decompressed file is several times zlib's 16 KiB output
// buffer, so the blocks before the damage reach the reader before zlib reports it.
constexpr std::size_t NUM_COPIES = 30;
constexpr std::size_t NUM_MOLECULES = 2 * NUM_COPIES;

std::vector<char> read_bytes(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

void write_bytes(const std::string& path, const std::vector<char>& bytes) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

// Writes copies of multi.mae's two molecules to a gzip Maestro file.
std::vector<char> good_gzip_bytes(const ScopedTestDir& tmp, std::size_t num_copies) {
    std::vector<OEChem::OEGraphMol> mols;
    {
        MaestroReader reader(data_path("multi.mae"));
        OEChem::OEGraphMol mol;
        while (reader.Read(static_cast<OEChem::OEMolBase&>(mol))) mols.push_back(mol);
    }
    const std::string path = tmp.File("good.mae.gz");
    {
        MaestroWriter writer(path);
        for (std::size_t i = 0; i < num_copies; ++i) {
            for (const auto& mol : mols) EXPECT_TRUE(writer.Write(mol));
        }
        writer.Close();
    }
    return read_bytes(path);
}

// The gzip trailer (CRC-32 and length) zeroed: zlib reports "incorrect data check".
// With one copy, zlib finds that before it hands over any data, so the file used to
// read as empty.
std::string damaged_trailer(const ScopedTestDir& tmp, std::size_t num_copies = NUM_COPIES) {
    std::vector<char> bytes = good_gzip_bytes(tmp, num_copies);
    for (std::size_t i = bytes.size() - 8; i < bytes.size(); ++i) bytes[i] = 0;
    const std::string path = tmp.File("damaged.mae.gz");
    write_bytes(path, bytes);
    return path;
}

// The file cut at three quarters of its length: zlib reports "unexpected end of file".
std::string truncated(const ScopedTestDir& tmp) {
    std::vector<char> bytes = good_gzip_bytes(tmp, NUM_COPIES);
    bytes.resize(bytes.size() * 3 / 4);
    const std::string path = tmp.File("truncated.maegz");
    write_bytes(path, bytes);
    return path;
}

// The file without its 8-byte trailer: every CT block decompresses, then zlib reports
// "unexpected end of file" where the file used to end without an error.
std::string trailer_cut_off(const ScopedTestDir& tmp) {
    std::vector<char> bytes = good_gzip_bytes(tmp, NUM_COPIES);
    bytes.resize(bytes.size() - 8);
    const std::string path = tmp.File("no_trailer.mae.gz");
    write_bytes(path, bytes);
    return path;
}

// Reads with Read until it throws; returns the molecules read first, or fails the test
// if the reader reports end of file instead.
std::size_t molecules_before_error(MaestroReader& reader, std::string& message) {
    std::size_t count = 0;
    OEChem::OEGraphMol mol;
    try {
        while (reader.Read(static_cast<OEChem::OEMolBase&>(mol))) ++count;
        ADD_FAILURE() << "end of file after " << count << " molecules, no FormatError";
    } catch (const io::FormatError& e) {
        message = e.what();
    }
    return count;
}

} // namespace

class MaestroGzipInputTest : public ::testing::TestWithParam<unsigned int> {
protected:
    ScopedTestDir tmp_{"vallis_maestro_gzip_"};

    [[nodiscard]] ReaderConfig Config() const {
        ReaderConfig cfg;
        cfg.SetNumThreads(GetParam());
        return cfg;
    }
};

TEST_P(MaestroGzipInputTest, DamagedTrailerRaisesFormatErrorAfterEarlierMolecules) {
    const std::string path = damaged_trailer(tmp_);
    MaestroReader reader(path, Config());
    std::string message;
    const std::size_t count = molecules_before_error(reader, message);
    EXPECT_GT(count, 0U);
    EXPECT_LT(count, NUM_MOLECULES);
    EXPECT_NE(message.find("gzip"), std::string::npos) << message;
    EXPECT_NE(message.find(path), std::string::npos) << message;
    EXPECT_NE(message.find("incorrect data check"), std::string::npos) << message;
}

TEST_P(MaestroGzipInputTest, SmallDamagedFileRaisesFormatErrorInsteadOfReadingNothing) {
    const std::string path = damaged_trailer(tmp_, 1);
    MaestroReader reader(path, Config());
    std::string message;
    EXPECT_EQ(molecules_before_error(reader, message), 0U);
    EXPECT_NE(message.find("incorrect data check"), std::string::npos) << message;
}

TEST_P(MaestroGzipInputTest, TruncatedFileRaisesFormatErrorAfterEarlierMolecules) {
    const std::string path = truncated(tmp_);
    MaestroReader reader(path, Config());
    std::string message;
    const std::size_t count = molecules_before_error(reader, message);
    EXPECT_GT(count, 0U);
    EXPECT_LT(count, NUM_MOLECULES);
    EXPECT_NE(message.find("unexpected end of file"), std::string::npos) << message;
}

TEST_P(MaestroGzipInputTest, MissingTrailerRaisesFormatErrorAfterEveryMolecule) {
    MaestroReader reader(trailer_cut_off(tmp_), Config());
    std::string message;
    EXPECT_EQ(molecules_before_error(reader, message), NUM_MOLECULES);
    EXPECT_NE(message.find("unexpected end of file"), std::string::npos) << message;
}

TEST_P(MaestroGzipInputTest, TryReadReportsRecordErrorThenEnd) {
    for (const bool damaged : {true, false}) {
        SCOPED_TRACE(damaged ? "damaged trailer" : "truncated");
        const std::string path = damaged ? damaged_trailer(tmp_) : truncated(tmp_);
        MaestroReader reader(path, Config());
        OEChem::OEMol mol;
        ReadResult result = reader.TryRead(mol);
        std::size_t count = 0;
        while (result.status == ReadStatus::OK) {
            ++count;
            result = reader.TryRead(mol);
        }
        EXPECT_GT(count, 0U);
        EXPECT_EQ(result.status, ReadStatus::RECORD_ERROR);
        EXPECT_FALSE(result.resynchronized);
        EXPECT_NE(result.message.find("gzip"), std::string::npos) << result.message;
        EXPECT_EQ(reader.TryRead(mol).status, ReadStatus::END_OF_STREAM);
    }
}

INSTANTIATE_TEST_SUITE_P(Threads, MaestroGzipInputTest, ::testing::Values(1U, 4U),
                         [](const ::testing::TestParamInfo<unsigned int>& info) {
                             return "Threads" + std::to_string(info.param);
                         });

TEST(MaestroGzipInputDesignUnitTest, DamagedOrTruncatedFileRaisesFormatError) {
    const ScopedTestDir tmp("vallis_maestro_gzip_");
    for (const std::string& path : {damaged_trailer(tmp, 1), truncated(tmp)}) {
        SCOPED_TRACE(path);
        MaestroDesignUnitReader reader(path);
        OEBio::OEDesignUnit du;
        EXPECT_THROW(
            {
                while (reader.Read(du)) {
                }
            },
            io::FormatError);
    }
}

TEST(MaestroGzipInputHandlerTest, ReadReportsTheGzipErrorAsARecordError) {
    force_link_maestro_handler();
    const ScopedTestDir tmp("vallis_maestro_gzip_");
    // damaged_trailer reuses its file name, so the small file is moved aside first.
    const std::string small = tmp.File("small.mae.gz");
    std::filesystem::rename(damaged_trailer(tmp, 1), small);
    const std::string path = damaged_trailer(tmp);

    // TryNext: the molecules before the damage, then a record error naming it.
    {
        const FormatHandler* handler = FormatRegistry::Instance().Lookup(path);
        ASSERT_NE(handler, nullptr);
        auto source = handler->MakeReader(path, {});
        OEChem::OEGraphMol mol;
        ReadResult result = source->TryNext(mol);
        std::size_t count = 0;
        while (result.status == ReadStatus::OK) {
            ++count;
            result = source->TryNext(mol);
        }
        EXPECT_GT(count, 0U);
        EXPECT_EQ(result.status, ReadStatus::RECORD_ERROR);
        EXPECT_NE(result.message.find("incorrect data check"), std::string::npos)
            << result.message;
        EXPECT_EQ(source->TryNext(mol).status, ReadStatus::END_OF_STREAM);
    }

    // io::read: the same molecules, then one warning in place of a silent end of file.
    std::string warnings;
    std::size_t count = 0;
    {
        CapturedWarnings captured;
        for (auto& mol : io::read(path)) {
            (void)mol;
            ++count;
        }
        warnings = captured.Str();
    }
    EXPECT_GT(count, 0U);
    EXPECT_LT(count, NUM_MOLECULES);
    EXPECT_EQ(count_of(warnings, "Warning"), 1U) << warnings;
    EXPECT_NE(warnings.find("incorrect data check"), std::string::npos) << warnings;

    // A file zlib rejects before handing over any data warns too, rather than reading as
    // an empty file.
    count = 0;
    {
        CapturedWarnings captured;
        for (auto& mol : io::read(small)) {
            (void)mol;
            ++count;
        }
        warnings = captured.Str();
    }
    EXPECT_EQ(count, 0U);
    EXPECT_NE(warnings.find("incorrect data check"), std::string::npos) << warnings;
}

} // namespace maestro::test
} // namespace vallis::chem::io
