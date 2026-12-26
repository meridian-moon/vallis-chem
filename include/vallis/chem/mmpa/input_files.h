#ifndef VALLIS_MMPA_INPUT_FILES_H
#define VALLIS_MMPA_INPUT_FILES_H

#include "vallis/chem/mmpa/load_report.h"

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace vallis::chem::mmpa {

/// \brief One molecule row of a SMILES file.
struct SmilesRecord {
    std::string smiles;
    /// The row's second column, or empty when it has none. The caller names
    /// such a molecule, because only the caller knows which IDs are taken.
    std::string id;
    /// 1-based physical line, counting blank and comment lines.
    std::size_t line = 0;
};

/// \brief One data row of a property CSV file.
struct PropertyRow {
    std::string id;
    /// ``values[k]`` belongs to ``PropertyTable::properties[k]``; a blank or
    /// ``*`` cell is std::nullopt.
    std::vector<std::optional<double>> values;
    /// 1-based physical line; the header is line 1.
    std::size_t line = 0;
};

/// \brief The rows of a property CSV file, aligned to its property names.
///
/// The names are held once, in the order the store numbers them: the
/// caller's order when it named the properties, else the header's.
struct PropertyTable {
    std::vector<std::string> properties;
    std::vector<PropertyRow> rows;
};

/// \brief Read a whitespace-delimited SMILES file, the DuckDB store's format.
///
/// Each line is trimmed of spaces, tabs, CRs and LFs. A line that is then
/// empty or starts with ``#`` is skipped but still counted. The first
/// whitespace-separated token is the SMILES and the optional second one the
/// ID; further columns are ignored. A UTF-8 byte order mark before the first
/// line is dropped. A row's SMILES is not parsed here, so an invalid one is
/// left for the caller to reject at the row's line.
///
/// \param path File to read.
/// \param report Receives the rows the reader itself rejects, by line. This
///   format has none, but the delimited formats oemmpa also read will.
/// \returns The rows in file order.
/// \throws StorageError When the file cannot be opened.
std::vector<SmilesRecord> read_smiles_file(const std::string& path, LoadReport& report);

/// \brief Read numeric molecule properties from a comma-separated file.
///
/// The header names the columns. ``id_column`` selects the ID column; when
/// it is ``"id"`` and absent, ``ID``, ``Name`` and then ``name`` are tried.
/// With ``properties`` empty, every other column is a property. Fields may
/// be double-quoted with ``""`` as an escaped quote, and are trimmed of
/// spaces, tabs, CRs and LFs. Blank lines are skipped but counted. A UTF-8
/// byte order mark before the header is dropped.
///
/// A row with a quoting or field-count error, a blank ID or a value that is
/// not a number is recorded in ``report`` at its line and left out of the
/// table. The reader does not know which IDs exist; the caller checks them.
///
/// \param path File to read.
/// \param id_column Header of the ID column.
/// \param properties Property columns to read, in the order wanted; empty
///   for every column except the ID.
/// \param report Receives the rejected rows, by line.
/// \returns The property names and the accepted rows in file order.
/// \throws StorageError When the file cannot be opened, has no header, or the
///   header or the requested columns are invalid.
PropertyTable read_property_csv(const std::string& path, const std::string& id_column,
                                const std::vector<std::string>& properties, LoadReport& report);

/// \brief Visit a reader's rows with its rejected rows merged in, in file order.
///
/// A caller rejects some rows the reader returned (an unknown ID, a SMILES
/// that does not parse). Calling ``visit`` for each row while copying the
/// reader's own errors from ``reader_report`` into ``report`` in between
/// leaves ``report`` with every error in line order, as when one loop read
/// and stored each row.
///
/// \param rows Rows from read_smiles_file or read_property_csv.
/// \param reader_report The report that reader filled.
/// \param report The report the caller returns; ``visit`` records its own
///   outcomes there.
/// \param visit Called with each row in order.
template <typename Row, typename Visitor>
void for_each_row_in_file_order(const std::vector<Row>& rows, const LoadReport& reader_report,
                                LoadReport& report, Visitor&& visit) {
    const std::vector<LoadError>& reader_errors = reader_report.GetErrors();
    auto next_error = reader_errors.begin();
    for (const Row& row : rows) {
        for (; next_error != reader_errors.end() && next_error->row < row.line; ++next_error) {
            report.RecordRejected(next_error->row, next_error->message);
        }
        visit(row);
    }
    for (; next_error != reader_errors.end(); ++next_error) {
        report.RecordRejected(next_error->row, next_error->message);
    }
}

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_INPUT_FILES_H
