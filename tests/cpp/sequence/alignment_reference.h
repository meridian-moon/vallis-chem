/// \file alignment_reference.h
/// \brief Reading tests/data/sequence/alignment_reference.tsv, alignments made by Biopython.
#pragma once

#include "vallis/chem/detail/sequence/align.h"
#include "vallis/chem/detail/sequence/matrices.h"

#include <cstddef>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace vallis::chem::detail::sequence {

inline char run_letter(RunKind kind) {
    switch (kind) {
        case RunKind::MATCH:
            return 'M';
        case RunKind::A_ONLY:
            return 'A';
        default:
            return 'B';
    }
}

/// An alignment as `a_begin:a_end:b_begin:b_end:runs`, the form of the reference table.
inline std::string text(const Alignment& alignment) {
    std::ostringstream out;
    out << alignment.a_begin << ':' << alignment.a_end << ':' << alignment.b_begin << ':'
        << alignment.b_end << ':';
    for (const Run& run : alignment.runs) {
        out << run_letter(run.kind) << run.length;
    }
    return out.str();
}

inline std::vector<std::string> split(const std::string& line, char separator) {
    std::vector<std::string> fields;
    std::istringstream in(line);
    for (std::string field; std::getline(in, field, separator);) {
        fields.push_back(field);
    }
    return fields;
}

/// One row of alignment_reference.tsv.
struct ReferenceRow {
    std::string case_id;
    AlignOptions options;
    std::string a;
    std::string b;
    double score = 0.0;
    std::size_t n_optimal = 0;
    std::vector<std::string> alignments;
};

inline ReferenceRow parse_reference_row(const std::map<std::string, std::string>& fields) {
    const std::map<std::string, Matrix> matrices = {{"BLOSUM62", Matrix::BLOSUM62},
                                                    {"BLOSUM80", Matrix::BLOSUM80},
                                                    {"PAM30", Matrix::PAM30},
                                                    {"PAM70", Matrix::PAM70},
                                                    {"MATCH_MISMATCH", Matrix::MATCH_MISMATCH}};
    const std::map<std::string, AlignMode> modes = {{"GLOBAL", AlignMode::GLOBAL},
                                                    {"LOCAL", AlignMode::LOCAL}};
    ReferenceRow row;
    row.case_id = fields.at("case_id");
    row.options.mode = modes.at(fields.at("mode"));
    row.options.matrix = matrices.at(fields.at("matrix"));
    row.options.match = std::stod(fields.at("match"));
    row.options.mismatch = std::stod(fields.at("mismatch"));
    row.options.internal = {std::stod(fields.at("open")), std::stod(fields.at("extend"))};
    if (fields.at("end_gaps") != "none") {
        std::vector<double> costs;
        for (const std::string& cost : split(fields.at("end_gaps"), ',')) {
            costs.push_back(std::stod(cost));
        }
        row.options.end_gaps = EndGapCosts{{costs.at(0), costs.at(1)},
                                           {costs.at(2), costs.at(3)},
                                           {costs.at(4), costs.at(5)},
                                           {costs.at(6), costs.at(7)}};
    }
    if (fields.at("wildcard") != "none") {
        row.options.wildcard = fields.at("wildcard").at(0);
    }
    row.a = fields.at("a");
    row.b = fields.at("b");
    row.score = std::stod(fields.at("score"));
    row.n_optimal = std::stoul(fields.at("n_optimal"));
    if (fields.at("alignments") != "none") {
        row.alignments = split(fields.at("alignments"), '|');
    }
    return row;
}

inline std::vector<ReferenceRow> read_reference() {
    std::ifstream in(std::string(VALLIS_SEQUENCE_TEST_DATA_DIR) +
                     "/sequence/alignment_reference.tsv");
    std::vector<std::string> columns;
    std::vector<ReferenceRow> rows;
    for (std::string line; std::getline(in, line);) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        const std::vector<std::string> cells = split(line, '\t');
        if (columns.empty()) {
            columns = cells;
            continue;
        }
        std::map<std::string, std::string> fields;
        for (std::size_t k = 0; k < columns.size(); ++k) {
            fields[columns[k]] = cells.at(k);
        }
        rows.push_back(parse_reference_row(fields));
    }
    return rows;
}

} // namespace vallis::chem::detail::sequence
