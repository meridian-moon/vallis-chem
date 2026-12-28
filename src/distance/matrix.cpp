/**
 * @file matrix.cpp
 * @brief Implementation of the matrix of one set of items.
 */

#include "vallis/chem/distance/matrix.h"

#include "vallis/chem/distance/storage.h"

#include <stdexcept>
#include <utility>

namespace vallis::chem::distance {

Matrix::Matrix(std::shared_ptr<StorageBackend> storage, std::string comparison_name,
               std::vector<std::string> labels, std::string params_json, MatrixFacts facts)
    : storage_(std::move(storage)),
      comparison_name_(std::move(comparison_name)),
      labels_(std::move(labels)),
      params_json_(std::move(params_json)),
      facts_(facts) {
    if (!storage_) {
        throw std::invalid_argument("Matrix needs a storage, not a null pointer");
    }
}

StorageBackend& Matrix::Storage() { return *storage_; }

const StorageBackend& Matrix::Storage() const { return *storage_; }

const std::shared_ptr<StorageBackend>& Matrix::SharedStorage() const { return storage_; }

const std::string& Matrix::ComparisonName() const { return comparison_name_; }

const std::vector<std::string>& Matrix::Labels() const { return labels_; }

const std::string& Matrix::ParamsJson() const { return params_json_; }

const MatrixFacts& Matrix::Facts() const { return facts_; }

void Matrix::SetFacts(const MatrixFacts& facts) { facts_ = facts; }

std::size_t Matrix::NumSamples() const { return storage_->NumSamples(); }

std::size_t Matrix::NumPairs() const { return storage_->NumPairs(); }

} // namespace vallis::chem::distance
