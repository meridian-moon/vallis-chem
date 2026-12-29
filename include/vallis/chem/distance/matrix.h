/**
 * @file matrix.h
 * @brief Matrix of the distances among one set of items.
 */

#ifndef VALLIS_DISTANCE_MATRIX_H
#define VALLIS_DISTANCE_MATRIX_H

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "vallis/chem/distance/facts.h"

namespace vallis::chem::distance {

class StorageBackend;

/**
 * @brief Container for a distance matrix with metadata.
 *
 * Wraps a StorageBackend and associates it with a comparison name, optional
 * item labels, the comparison's parameters and what is known about the values.
 */
class Matrix {
public:
    /**
     * @brief Construct a Matrix.
     *
     * :param storage: Storage backend containing the distances. It is shared:
     *     whoever else holds the pointer, such as a view of its values, keeps
     *     it alive after the matrix is gone.
     * :param comparison_name: Name of the comparison used to compute distances.
     * :param labels: Optional labels for each item.
     * :param params_json: The comparison's parameters as a JSON object. It is
     *     kept as it is given, without being parsed; one read from an
     *     oecluster file may hold ``NaN`` or ``Infinity``, which strict JSON lacks.
     * :param facts: What is known about the values.
     * :raises std::invalid_argument: If ``storage`` is null.
     */
    Matrix(std::shared_ptr<StorageBackend> storage, std::string comparison_name,
           std::vector<std::string> labels = {}, std::string params_json = "{}",
           MatrixFacts facts = {});

    /**
     * @brief Access the underlying storage backend.
     *
     * :returns: Reference to the storage backend.
     */
    StorageBackend& Storage();

    /**
     * @brief Access the underlying storage backend (const).
     *
     * :returns: Const reference to the storage backend.
     */
    const StorageBackend& Storage() const;

    /**
     * @brief Get the owner of the underlying storage backend.
     *
     * :returns: The shared pointer the matrix holds; never null.
     */
    const std::shared_ptr<StorageBackend>& SharedStorage() const;

    /**
     * @brief Get the comparison name.
     *
     * :returns: Name of the comparison.
     */
    const std::string& ComparisonName() const;

    /**
     * @brief Get the item labels.
     *
     * :returns: Vector of labels (may be empty).
     */
    const std::vector<std::string>& Labels() const;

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

    /**
     * @brief Get the number of items.
     *
     * :returns: Number of items N.
     */
    std::size_t NumSamples() const;

    /**
     * @brief Get the number of pairwise distances.
     *
     * :returns: Number of pairs N*(N-1)/2.
     */
    std::size_t NumPairs() const;

private:
    std::shared_ptr<StorageBackend> storage_;
    std::string comparison_name_;
    std::vector<std::string> labels_;
    std::string params_json_;
    MatrixFacts facts_;
};

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_MATRIX_H
