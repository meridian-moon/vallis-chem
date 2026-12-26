#include <gtest/gtest.h>

#include "temporary_file_support.h"
#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/input_files.h"
#include "vallis/chem/mmpa/load_report.h"

#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace vallis::chem::mmpa::test {
namespace {

using Row = std::tuple<std::size_t, std::string, std::string>;
using Error = std::pair<unsigned int, std::string>;

/// \brief Line, SMILES and ID of each record, for whole-list comparisons.
std::vector<Row> rows_of(const std::vector<SmilesRecord>& records) {
    std::vector<Row> rows;
    rows.reserve(records.size());
    for (const SmilesRecord& record : records) {
        rows.emplace_back(record.line, record.smiles, record.id);
    }
    return rows;
}

std::vector<Error> errors_of(const LoadReport& report) {
    std::vector<Error> errors;
    for (const LoadError& error : report.GetErrors()) {
        errors.emplace_back(error.row, error.message);
    }
    return errors;
}

std::string read_bytes(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

std::string fragment_file(const std::string& name) {
    return std::string(VALLIS_MMPA_TEST_DATA_DIR) + "/mmpdb/fragment/" + name;
}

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

// The expected rows and messages are what oemmpa 6.0.0's iter_smiles_file
// gave for the same bytes, run with each delimiter.
TEST(InputFiles, DelimitedSmilesRowsFollowOemmpa) {
    struct Case {
        SmilesDelimiter delimiter;
        std::string contents;
        std::vector<Row> rows;
        std::vector<Error> errors;
    };
    const std::string space_error = "row must contain at least two space-delimited fields";
    const std::string tab_error = "row must contain at least two tab-delimited fields";
    const std::string comma_error = "row must contain at least two comma-delimited fields";
    const std::string eol_error = "row must contain a whitespace to delimit the to-eol fields";
    const std::vector<Case> cases = {
        {SmilesDelimiter::SPACE,
         "CCO  ethanol\n CCN amine\nCCC\nCCCl chloro extra\r\n#c x\n\v\nCBr\tbromo x\n",
         {{1, "CCO", ""}, {4, "CCCl", "chloro"}, {5, "#c", "x"}, {7, "CBr\tbromo", "x"}},
         {{2, space_error}, {3, space_error}}},
        {SmilesDelimiter::TAB,
         "CCO\tethyl alcohol\textra\nCCN\t\nCCC propane\n CCBr \t bromo \r\n",
         {{1, "CCO", "ethyl alcohol"}, {2, "CCN", ""}, {4, "CCBr", "bromo"}},
         {{3, tab_error}}},
        {SmilesDelimiter::COMMA,
         " CCO , ethanol \nCCN,\n,CCC\nCCBr,b,c\n",
         {{1, "CCO", "ethanol"}, {2, "CCN", ""}, {4, "CCBr", "b"}},
         {{3, comma_error}}},
        {SmilesDelimiter::TO_EOL,
         "CCO  ethanol  \nCCN\tethyl\t1\n CCC x\nCCBr\nCCl\vchloro\n",
         {{1, "CCO", "ethanol"}, {2, "CCN", "ethyl\t1"}, {5, "CCl", "chloro"}},
         {{3, eol_error}, {4, eol_error}}},
    };

    for (const Case& test_case : cases) {
        SCOPED_TRACE(static_cast<int>(test_case.delimiter));
        const TemporaryFile file(".smi", test_case.contents);
        LoadReport report;

        const std::vector<SmilesRecord> records =
            read_smiles_file(file.Path(), report, {test_case.delimiter, false});

        EXPECT_EQ(rows_of(records), test_case.rows);
        EXPECT_EQ(errors_of(report), test_case.errors);
    }
}

TEST(InputFiles, HeaderSkipsTheFirstPhysicalLineForEveryDelimiter) {
    // The header is the first physical line, not the first non-blank one,
    // so a blank first line is the header and the row after it is read.
    const TemporaryFile file(".smi", "\nCCO,ethanol\n");
    for (const SmilesDelimiter delimiter :
         {SmilesDelimiter::WHITESPACE, SmilesDelimiter::SPACE, SmilesDelimiter::TAB,
          SmilesDelimiter::COMMA, SmilesDelimiter::TO_EOL}) {
        SCOPED_TRACE(static_cast<int>(delimiter));
        LoadReport with_header;
        LoadReport without_header;

        const std::vector<SmilesRecord> skipped =
            read_smiles_file(file.Path(), with_header, {delimiter, true});
        const std::vector<SmilesRecord> kept =
            read_smiles_file(file.Path(), without_header, {delimiter, false});

        EXPECT_EQ(rows_of(skipped), rows_of(kept));
        EXPECT_EQ(errors_of(with_header), errors_of(without_header));
    }

    const TemporaryFile named(".smi", "smiles,id\nCCO,ethanol\n");
    LoadReport report;
    const std::vector<SmilesRecord> records =
        read_smiles_file(named.Path(), report, {SmilesDelimiter::COMMA, true});
    EXPECT_EQ(rows_of(records), (std::vector<Row>{{2, "CCO", "ethanol"}}));
    EXPECT_TRUE(report.GetErrors().empty());
}

TEST(InputFiles, GzipSmilesFileGivesTheSameRowsAsItsPlainCopy) {
    // An upper-case suffix is gzip too, as in the io module's readers.
    const TemporaryFile upper_case(".SMI.GZ", read_bytes(fragment_file("space.smi.gz")));
    for (const SmilesFileOptions& options :
         {SmilesFileOptions{}, SmilesFileOptions{SmilesDelimiter::SPACE, true}}) {
        LoadReport plain_report;
        LoadReport gzip_report;
        LoadReport upper_case_report;

        const std::vector<SmilesRecord> plain =
            read_smiles_file(fragment_file("space.smi"), plain_report, options);
        const std::vector<SmilesRecord> gzip =
            read_smiles_file(fragment_file("space.smi.gz"), gzip_report, options);
        const std::vector<SmilesRecord> upper =
            read_smiles_file(upper_case.Path(), upper_case_report, options);

        EXPECT_FALSE(plain.empty());
        EXPECT_EQ(rows_of(gzip), rows_of(plain));
        EXPECT_EQ(rows_of(upper), rows_of(plain));
        EXPECT_EQ(errors_of(gzip_report), errors_of(plain_report));
    }
}

TEST(InputFiles, CorruptGzipSmilesFileThrows) {
    const TemporaryFile file(".smi.gz", "CCO ethanol\n");
    LoadReport report;

    EXPECT_THROW(read_smiles_file(file.Path(), report), StorageError);
}

} // namespace
} // namespace vallis::chem::mmpa::test
