/**
 * @file cross_matrix.h
 * @brief Matrix of the distances between two sets of items.
 */

#ifndef VALLIS_DISTANCE_CROSS_MATRIX_H
#define VALLIS_DISTANCE_CROSS_MATRIX_H

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "vallis/chem/distance/facts.h"

namespace vallis::chem::distance {

/**
 * @brief Container for a cross-distance matrix with metadata.
 *
 * Row ``i`` is item ``i`` of set A and column ``j`` item ``j`` of set B. The
 * values are one row-major block, as cdist() writes it. Either set may be
 * empty, which gives a matrix without values.
 */
class CrossMatrix {
public:
    /**
     * @brief Construct a CrossMatrix.
     *
     * :param values: The ``rows * columns`` values, row by row. The vector is
     *     shared: whoever else holds the pointer, such as a view of the values,
     *     keeps it alive after the matrix is gone. It must keep its size.
     * :param rows: Number of items in set A.
     * :param columns: Number of items in set B.
     * :param comparison_name: Name of the comparison used to compute distances.
     * :param labels_a: One label for each row, or none at all.
     * :param labels_b: One label for each column, or none at all.
     * :param params_json: The comparison's parameters as a JSON object. It is
     *     kept as it is given, without being parsed.
     * :param facts: What is known about the values.
     * :raises std::invalid_argument: If ``values`` is null or holds another
     *     number of values than ``rows * columns``, or if a label list that is
     *     not empty has another length than its side of the matrix.
     */
    CrossMatrix(std::shared_ptr<std::vector<double>> values, std::size_t rows, std::size_t columns,
                std::string comparison_name, std::vector<std::string> labels_a = {},
                std::vector<std::string> labels_b = {}, std::string params_json = "{}",
                MatrixFacts facts = {});

    /**
     * @brief Get the owner of the values.
     *
     * :returns: The shared pointer the matrix holds; never null.
     */
    const std::shared_ptr<std::vector<double>>& SharedValues() const;

    /**
     * @brief Get a const pointer to the values, row by row.
     *
     * :returns: Pointer to ``NumRows() * NumColumns()`` values. It may be null
     *     when there are none.
     */
    const double* Data() const;

    /**
     * @brief Get a pointer to the values, row by row.
     *
     * :returns: As the const overload.
     */
    double* Data();

    /**
     * @brief Get the number of items in set A.
     *
     * :returns: Number of rows.
     */
    std::size_t NumRows() const;

    /**
     * @brief Get the number of items in set B.
     *
     * :returns: Number of columns.
     */
    std::size_t NumColumns() const;

    /**
     * @brief Retrieve one value.
     *
     * :param row: Index of the item in set A.
     * :param column: Index of the item in set B.
     * :returns: The value for that pair.
     * :raises std::out_of_range: If an index is outside its side of the matrix.
     *     The message names the index.
     */
    double Get(std::size_t row, std::size_t column) const;

    /**
     * @brief Get the comparison name.
     *
     * :returns: Name of the comparison.
     */
    const std::string& ComparisonName() const;

    /**
     * @brief Get the labels of the rows.
     *
     * :returns: Vector of labels (may be empty).
     */
    const std::vector<std::string>& LabelsA() const;

    /**
     * @brief Get the labels of the columns.
     *
     * :returns: Vector of labels (may be empty).
     */
    const std::vector<std::string>& LabelsB() const;

    /**
     * @brief Get the comparison's parameters.
     *
     * :returns: The JSON object given to the constructor.
     */
    const std::string& ParamsJson() const;

    /**
     * @brief Get what is known about the values.
     *
     * :returns: The facts.
     */
    const MatrixFacts& Facts() const;

    /**
     * @brief Replace what is known about the values.
     *
     * :param facts: The new facts.
     */
    void SetFacts(const MatrixFacts& facts);

private:
    std::shared_ptr<std::vector<double>> values_;
    std::size_t rows_;
    std::size_t columns_;
    std::string comparison_name_;
    std::vector<std::string> labels_a_;
    std::vector<std::string> labels_b_;
    std::string params_json_;
    MatrixFacts facts_;
};

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_CROSS_MATRIX_H
