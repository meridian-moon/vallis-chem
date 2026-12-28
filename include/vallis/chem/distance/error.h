/**
 * @file error.h
 * @brief Exception hierarchy of the distance and cluster modules.
 */

#ifndef VALLIS_DISTANCE_ERROR_H
#define VALLIS_DISTANCE_ERROR_H

#include <stdexcept>
#include <string>

namespace vallis::chem::distance {

/**
 * @brief Base exception for all errors of the distance and cluster modules.
 */
class DistanceError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

/**
 * @brief Exception for comparison-related failures (Compare, Clone).
 */
class ComparisonError : public DistanceError {
public:
    using DistanceError::DistanceError;
};

/**
 * @brief Exception for storage-related failures (memory mapping, file I/O).
 */
class StorageError : public DistanceError {
public:
    using DistanceError::DistanceError;
};

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_ERROR_H
