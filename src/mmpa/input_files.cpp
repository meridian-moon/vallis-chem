#include "vallis/chem/mmpa/input_files.h"

#include "vallis/chem/mmpa/error.h"

#include <exception>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <utility>

namespace vallis::chem::mmpa {
namespace {

constexpr std::string_view UTF8_BOM = "\xEF\xBB\xBF";

// Trimmed from lines and CSV fields, as oemmpa's store trimmed them. A
// vertical tab or form feed is not in it, so a line holding only one is a row.
constexpr std::string_view LINE_PADDING = " \t\r\n";

// What std::istream's >> skipped between SMILES columns in the classic locale.
constexpr std::string_view TOKEN_SEPARATORS = " \t\n\v\f\r";

std::string_view trim(std::string_view text) {
    const std::string_view::size_type first = text.find_first_not_of(LINE_PADDING);
    if (first == std::string_view::npos) {
        return {};
    }
    const std::string_view::size_type last = text.find_last_not_of(LINE_PADDING);
    return text.substr(first, last - first + 1);
}

/// \brief Remove and return the next whitespace-separated token of ``text``.
///
/// Returns an empty view, and empties ``text``, when no token is left.
std::string_view take_token(std::string_view& text) {
    const std::string_view::size_type start = text.find_first_not_of(TOKEN_SEPARATORS);
    if (start == std::string_view::npos) {
        text = {};
        return {};
    }
    const std::string_view::size_type end = text.find_first_of(TOKEN_SEPARATORS, start);
    const std::string_view token = text.substr(start, end - start);
    text.remove_prefix(end == std::string_view::npos ? text.size() : end);
    return token;
}

std::string_view without_bom(std::string_view text) {
    if (text.starts_with(UTF8_BOM)) {
        text.remove_prefix(UTF8_BOM.size());
    }
    return text;
}

std::vector<std::string> parse_csv_line(std::string_view line) {
    std::vector<std::string> fields;
    std::string field;
    bool in_quotes = false;

    for (std::size_t index = 0; index < line.size(); ++index) {
        const char ch = line[index];
        if (ch == '"') {
            if (in_quotes && index + 1 < line.size() && line[index + 1] == '"') {
                field.push_back('"');
                ++index;
            } else {
                in_quotes = !in_quotes;
            }
        } else if (ch == ',' && !in_quotes) {
            fields.emplace_back(trim(field));
            field.clear();
        } else {
            field.push_back(ch);
        }
    }

    if (in_quotes) {
        throw StorageError("unterminated quoted CSV field");
    }

    fields.emplace_back(trim(field));
    return fields;
}

std::unordered_map<std::string, std::size_t> build_header_index(
    const std::vector<std::string>& header) {
    if (header.empty()) {
        throw StorageError("CSV file must contain a header row");
    }

    std::unordered_map<std::string, std::size_t> index_by_name;
    for (std::size_t index = 0; index < header.size(); ++index) {
        const std::string& name = header[index];
        if (name.empty()) {
            throw StorageError("CSV header names must not be blank");
        }
        if (!index_by_name.emplace(name, index).second) {
            throw StorageError("duplicate CSV header: " + name);
        }
    }
    return index_by_name;
}

std::string resolve_id_column(const std::unordered_map<std::string, std::size_t>& header_index,
                              const std::string& requested_id_column) {
    if (requested_id_column.empty()) {
        throw StorageError("CSV id column must not be blank");
    }

    if (header_index.find(requested_id_column) != header_index.end()) {
        return requested_id_column;
    }

    if (requested_id_column == "id") {
        for (const std::string& candidate : {"ID", "Name", "name"}) {
            if (header_index.find(candidate) != header_index.end()) {
                return candidate;
            }
        }
    }

    throw StorageError("CSV id column not found: " + requested_id_column);
}

std::vector<std::string> resolve_property_columns(
    const std::vector<std::string>& header,
    const std::unordered_map<std::string, std::size_t>& header_index, const std::string& id_column,
    const std::vector<std::string>& requested_property_columns) {
    std::vector<std::string> property_columns;
    if (requested_property_columns.empty()) {
        for (const std::string& name : header) {
            if (name != id_column) {
                property_columns.push_back(name);
            }
        }
    } else {
        property_columns = requested_property_columns;
    }

    if (property_columns.empty()) {
        throw StorageError("CSV file must contain at least one property column");
    }

    std::set<std::string> seen;
    for (const std::string& name : property_columns) {
        if (name.empty()) {
            throw StorageError("CSV property column names must not be blank");
        }
        if (name == id_column) {
            throw StorageError("CSV id column cannot also be a property column: " + name);
        }
        if (header_index.find(name) == header_index.end()) {
            throw StorageError("CSV property column not found: " + name);
        }
        if (!seen.insert(name).second) {
            throw StorageError("duplicate CSV property column: " + name);
        }
    }
    return property_columns;
}

double parse_property_value(const std::string& property_name, const std::string& text) {
    std::size_t consumed = 0;
    try {
        const double value = std::stod(text, &consumed);
        if (consumed != text.size()) {
            throw std::invalid_argument("trailing characters");
        }
        return value;
    } catch (const std::exception&) {
        throw StorageError("property " + property_name + " value " + text +
                           " cannot be converted to a number");
    }
}

/// \brief Parse one data line of a property CSV into a row.
///
/// The checks run in the order the store ran them, so a row with several
/// faults reports the first: quoting, field count, blank ID, values.
PropertyRow parse_property_row(std::string_view line, std::size_t line_number,
                               std::size_t header_size, std::size_t id_index,
                               const std::vector<std::size_t>& value_columns,
                               const std::vector<std::string>& properties) {
    std::vector<std::string> fields = parse_csv_line(line);
    if (fields.size() != header_size) {
        throw StorageError("CSV row has " + std::to_string(fields.size()) +
                           " fields but header has " + std::to_string(header_size));
    }
    if (fields[id_index].empty()) {
        throw StorageError("CSV id value must not be blank");
    }

    PropertyRow row;
    row.values.reserve(value_columns.size());
    for (std::size_t k = 0; k < value_columns.size(); ++k) {
        const std::string& text = fields[value_columns[k]];
        if (text.empty() || text == "*") {
            row.values.emplace_back(std::nullopt);
        } else {
            row.values.emplace_back(parse_property_value(properties[k], text));
        }
    }
    row.id = std::move(fields[id_index]);
    row.line = line_number;
    return row;
}

} // namespace

// The whitespace format rejects no row itself, so report stays untouched.
std::vector<SmilesRecord> read_smiles_file(const std::string& path, LoadReport& /*report*/) {
    std::ifstream input(path);
    if (!input) {
        throw StorageError("failed to open SMILES file: " + path);
    }

    std::vector<SmilesRecord> records;
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        std::string_view text = line;
        if (line_number == 1) {
            text = without_bom(text);
        }
        text = trim(text);
        if (text.empty() || text.front() == '#') {
            continue;
        }

        // A line of only vertical tabs or form feeds gives an empty SMILES,
        // which the caller's SMILES parser rejects at this line.
        const std::string_view smiles = take_token(text);
        const std::string_view id = take_token(text);
        records.push_back({std::string(smiles), std::string(id), line_number});
    }
    return records;
}

PropertyTable read_property_csv(const std::string& path, const std::string& id_column,
                                const std::vector<std::string>& properties, LoadReport& report) {
    std::ifstream input(path);
    if (!input) {
        throw StorageError("failed to open property CSV file: " + path);
    }

    std::string line;
    if (!std::getline(input, line)) {
        throw StorageError("property CSV file must contain a header row: " + path);
    }

    const std::vector<std::string> header = parse_csv_line(without_bom(line));
    const std::unordered_map<std::string, std::size_t> header_index = build_header_index(header);
    const std::string resolved_id_column = resolve_id_column(header_index, id_column);

    PropertyTable table;
    table.properties =
        resolve_property_columns(header, header_index, resolved_id_column, properties);
    const std::size_t id_index = header_index.at(resolved_id_column);
    std::vector<std::size_t> value_columns;
    value_columns.reserve(table.properties.size());
    for (const std::string& name : table.properties) {
        value_columns.push_back(header_index.at(name));
    }

    std::size_t line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty()) {
            continue;
        }
        try {
            table.rows.push_back(parse_property_row(line, line_number, header.size(), id_index,
                                                    value_columns, table.properties));
        } catch (const StorageError& exc) {
            report.RecordRejected(static_cast<unsigned int>(line_number), exc.what());
        }
    }
    return table;
}

} // namespace vallis::chem::mmpa
