/**
 * @file cross_matrix.cpp
 * @brief Implementation of the matrix between two sets of items.
 */

#include "vallis/chem/distance/cross_matrix.h"

#include <stdexcept>
#include <utility>

namespace vallis::chem::distance {

namespace {

// Divides instead of multiplying: rows * columns can wrap to exactly the number
// of values there are, and Get would then read far past them.
bool holds_shape(std::size_t size, std::size_t rows, std::size_t columns) {
    if (rows == 0 || columns == 0) {
        return size == 0;
    }
    return size % columns == 0 && size / columns == rows;
}

void check_label_count(const std::vector<std::string>& labels, std::size_t expected,
                       const char* name, const char* side) {
    if (!labels.empty() && labels.size() != expected) {
        throw std::invalid_argument("CrossMatrix has " + std::to_string(expected) + " " + side +
                                    " but " + name + " holds " + std::to_string(labels.size()) +
                                    " labels");
    }
}

[[noreturn]] void report_index_out_of_range(const char* axis, std::size_t index,
                                            std::size_t count) {
    throw std::out_of_range("CrossMatrix " + std::string(axis) + " index " + std::to_string(index) +
                            " is out of range for " + std::to_string(count) + " " + axis + "s");
}

} // namespace

CrossMatrix::CrossMatrix(std::shared_ptr<std::vector<double>> values, std::size_t rows,
                         std::size_t columns, std::string comparison_name,
                         std::vector<std::string> labels_a, std::vector<std::string> labels_b,
                         std::string params_json, MatrixFacts facts)
    : values_(std::move(values)),
      rows_(rows),
      columns_(columns),
      comparison_name_(std::move(comparison_name)),
      labels_a_(std::move(labels_a)),
      labels_b_(std::move(labels_b)),
      params_json_(std::move(params_json)),
      facts_(facts) {
    if (!values_) {
        throw std::invalid_argument("CrossMatrix needs a vector of values, not a null pointer");
    }
    if (!holds_shape(values_->size(), rows_, columns_)) {
        throw std::invalid_argument("CrossMatrix of " + std::to_string(rows_) + " x " +
                                    std::to_string(columns_) + " cannot hold " +
                                    std::to_string(values_->size()) + " values");
    }
    check_label_count(labels_a_, rows_, "labels_a", "rows");
    check_label_count(labels_b_, columns_, "labels_b", "columns");
}

const std::shared_ptr<std::vector<double>>& CrossMatrix::SharedValues() const { return values_; }

const double* CrossMatrix::Data() const { return values_->data(); }

double* CrossMatrix::Data() { return values_->data(); }

std::size_t CrossMatrix::NumRows() const { return rows_; }

std::size_t CrossMatrix::NumColumns() const { return columns_; }

double CrossMatrix::Get(std::size_t row, std::size_t column) const {
    if (row >= rows_) {
        report_index_out_of_range("row", row, rows_);
    }
    if (column >= columns_) {
        report_index_out_of_range("column", column, columns_);
    }
    return (*values_)[row * columns_ + column];
}

const std::string& CrossMatrix::ComparisonName() const { return comparison_name_; }

const std::vector<std::string>& CrossMatrix::LabelsA() const { return labels_a_; }

const std::vector<std::string>& CrossMatrix::LabelsB() const { return labels_b_; }

const std::string& CrossMatrix::ParamsJson() const { return params_json_; }

const MatrixFacts& CrossMatrix::Facts() const { return facts_; }

void CrossMatrix::SetFacts(const MatrixFacts& facts) { facts_ = facts; }

} // namespace vallis::chem::distance
