#include <gtest/gtest.h>

#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/input_files.h"
#include "vallis/chem/mmpa/load_report.h"

#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <system_error>
#include <vector>

namespace vallis::chem::mmpa::test {
namespace {

/// \brief A file under the temporary directory, removed when the test ends.
///
/// The name carries the test's name, because ctest runs each test in its own
/// process and several can run at once.
class TemporaryFile {
public:
    TemporaryFile(const std::string& extension, const std::string& contents) {
        const ::testing::TestInfo* info = ::testing::UnitTest::GetInstance()->current_test_info();
        path_ = std::filesystem::temp_directory_path() /
                ("mmpa_input_files_" + std::string(info->name()) + extension);
        // Binary mode, so the bytes the test wrote, CRs included, are the file.
        std::ofstream output(path_, std::ios::binary);
        output << contents;
    }

    TemporaryFile(const TemporaryFile&) = delete;
    TemporaryFile& operator=(const TemporaryFile&) = delete;

    ~TemporaryFile() {
        std::error_code ignored;
        std::filesystem::remove(path_, ignored);
    }

    std::string Path() const { return path_.string(); }

private:
    std::filesystem::path path_;
};

TEST(InputFiles, CrlfAndBom) {
    const TemporaryFile file(".smi",
                             "\xEF\xBB\xBF"
                             "CCO ethanol\r\nCCN amine\r\n");
    LoadReport report;

    const std::vector<SmilesRecord> records = read_smiles_file(file.Path(), report);

    ASSERT_EQ(records.size(), 2U);
    EXPECT_EQ(records[0].smiles, "CCO");
    EXPECT_EQ(records[0].id, "ethanol");
    EXPECT_EQ(records[0].line, 1U);
    EXPECT_EQ(records[1].smiles, "CCN");
    EXPECT_EQ(records[1].id, "amine");
    EXPECT_EQ(records[1].line, 2U);
    for (const SmilesRecord& record : records) {
        EXPECT_EQ(record.smiles.find('\r'), std::string::npos);
        EXPECT_EQ(record.id.find('\r'), std::string::npos);
    }
    EXPECT_TRUE(report.GetErrors().empty());
}

TEST(InputFiles, SmilesSkipsBlankAndCommentLinesButCountsThem) {
    const TemporaryFile file(".smi",
                             "\n"
                             "# comment\n"
                             "   # indented comment\n"
                             "\tOc1ccccc1\tphenol extra\n"
                             "Nc1ccccc1\n"
                             "\v\n");
    LoadReport report;

    const std::vector<SmilesRecord> records = read_smiles_file(file.Path(), report);

    ASSERT_EQ(records.size(), 3U);
    EXPECT_EQ(records[0].smiles, "Oc1ccccc1");
    EXPECT_EQ(records[0].id, "phenol");
    EXPECT_EQ(records[0].line, 4U);
    // No second column: the caller names the molecule.
    EXPECT_EQ(records[1].smiles, "Nc1ccccc1");
    EXPECT_EQ(records[1].id, "");
    EXPECT_EQ(records[1].line, 5U);
    // The store's trim keeps a vertical tab, so the line is a row whose empty
    // SMILES the molecule parser rejects, as it always did.
    EXPECT_EQ(records[2].smiles, "");
    EXPECT_EQ(records[2].line, 6U);
    EXPECT_TRUE(report.GetErrors().empty());
}

TEST(InputFiles, NonAsciiIdsAndProperties) {
    // "molécule" and "pIC₅₀" in UTF-8. The ID is split so that its last hex
    // escape does not swallow the "c" after it.
    const std::string id =
        "mol\xC3\xA9"
        "cule";
    const std::string property = "pIC\xE2\x82\x85\xE2\x82\x80";
    const TemporaryFile smiles_file(".smi", "CCBr " + id + "\n");
    const TemporaryFile csv_file(".csv", "id," + property + "\n" + id + ",7.25\n");
    LoadReport report;

    const std::vector<SmilesRecord> records = read_smiles_file(smiles_file.Path(), report);
    const PropertyTable table = read_property_csv(csv_file.Path(), "id", {}, report);

    ASSERT_EQ(records.size(), 1U);
    EXPECT_EQ(records[0].id, id);
    EXPECT_EQ(table.properties, std::vector<std::string>{property});
    ASSERT_EQ(table.rows.size(), 1U);
    EXPECT_EQ(table.rows[0].id, id);
    EXPECT_EQ(table.rows[0].values, std::vector<std::optional<double>>{7.25});
    EXPECT_TRUE(report.GetErrors().empty());
}

TEST(InputFiles, CsvErrorsKeepLineNumbers) {
    const TemporaryFile file(".csv",
                             "id,pIC50,logD\n"
                             "tol,6.5,2.1\n"
                             "phenol,not-numeric,0.9\n"
                             "aniline,7.0,1.1\n");
    LoadReport report;

    const PropertyTable table = read_property_csv(file.Path(), "id", {}, report);

    ASSERT_EQ(report.GetErrors().size(), 1U);
    EXPECT_EQ(report.GetErrors()[0].row, 3U);
    EXPECT_EQ(report.GetErrors()[0].message,
              "property pIC50 value not-numeric cannot be converted to a number");
    ASSERT_EQ(table.rows.size(), 2U);
    EXPECT_EQ(table.rows[0].line, 2U);
    EXPECT_EQ(table.rows[1].id, "aniline");
    EXPECT_EQ(table.rows[1].line, 4U);
}

TEST(InputFiles, CsvKeepsColumnOrderAndMarksMissingValues) {
    // Header order is not alphabetical, so a reader that sorted the names
    // would give the store different property ids.
    const TemporaryFile file(".csv",
                             "id,pIC50,logD\r\n"
                             "tol,*,2.1\r\n"
                             "phenol,8.0,\r\n");
    LoadReport report;

    const PropertyTable inferred = read_property_csv(file.Path(), "id", {}, report);
    const PropertyTable requested = read_property_csv(file.Path(), "id", {"logD", "pIC50"}, report);

    EXPECT_EQ(inferred.properties, (std::vector<std::string>{"pIC50", "logD"}));
    ASSERT_EQ(inferred.rows.size(), 2U);
    EXPECT_EQ(inferred.rows[0].values, (std::vector<std::optional<double>>{std::nullopt, 2.1}));
    EXPECT_EQ(inferred.rows[1].values, (std::vector<std::optional<double>>{8.0, std::nullopt}));
    EXPECT_EQ(requested.properties, (std::vector<std::string>{"logD", "pIC50"}));
    ASSERT_EQ(requested.rows.size(), 2U);
    EXPECT_EQ(requested.rows[0].values, (std::vector<std::optional<double>>{2.1, std::nullopt}));
    EXPECT_TRUE(report.GetErrors().empty());
}

TEST(InputFiles, CsvAcceptsBomAndIdColumnFallback) {
    const TemporaryFile file(".csv",
                             "\xEF\xBB\xBF"
                             "ID,p\n"
                             "toluene,1\n");
    LoadReport report;

    const PropertyTable table = read_property_csv(file.Path(), "id", {}, report);

    EXPECT_EQ(table.properties, std::vector<std::string>{"p"});
    ASSERT_EQ(table.rows.size(), 1U);
    EXPECT_EQ(table.rows[0].id, "toluene");
}

TEST(InputFiles, MissingFilesThrow) {
    LoadReport report;
    const std::string missing =
        (std::filesystem::temp_directory_path() / "mmpa_input_files_missing.smi").string();

    EXPECT_THROW(read_smiles_file(missing, report), StorageError);
    EXPECT_THROW(read_property_csv(missing, "id", {}, report), StorageError);
}

} // namespace
} // namespace vallis::chem::mmpa::test
