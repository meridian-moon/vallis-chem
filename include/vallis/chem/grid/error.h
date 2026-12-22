/**
 * @file error.h
 * @brief Exception types for grid operations.
 */

#ifndef VALLIS_GRID_ERROR_H
#define VALLIS_GRID_ERROR_H

#include <stdexcept>
#include <string>

namespace vallis::chem::grid {

/**
 * @brief Exception thrown when grid operations encounter invalid state.
 */
class GridError : public std::runtime_error {
public:
    explicit GridError(const std::string& message)
        : std::runtime_error(message) {}
};

/**
 * @brief Exception thrown when symmetry operator parsing fails.
 */
class SymOpError : public std::runtime_error {
public:
    explicit SymOpError(const std::string& message)
        : std::runtime_error(message) {}
};

/// Thrown when unit-cell parameters are geometrically invalid or describe a
/// lattice this library does not support.
class CellError : public std::runtime_error {
public:
    explicit CellError(const std::string& message) : std::runtime_error(message) {}
};

}  // namespace vallis::chem::grid

#endif  // VALLIS_GRID_ERROR_H
