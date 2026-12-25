/**
 * @file error.h
 * @brief Exception types for desalting.
 */

#ifndef VALLIS_DESALT_ERROR_H
#define VALLIS_DESALT_ERROR_H

#include <stdexcept>
#include <string>

namespace vallis::chem::desalt {

/// \brief Base class for all desalt errors.
class DesaltError : public std::runtime_error {
public:
    explicit DesaltError(const std::string& message) : std::runtime_error(message) {}
};

/// \brief Raised when a salt/solvent pattern file cannot be opened.
class PatternFileError : public DesaltError {
public:
    explicit PatternFileError(const std::string& message) : DesaltError(message) {}
};

/// \brief Raised when a SMARTS line fails to parse. The message names the
/// source (file path or embedded label) and the offending line number.
class InvalidPatternError : public DesaltError {
public:
    explicit InvalidPatternError(const std::string& message) : DesaltError(message) {}
};

} // namespace vallis::chem::desalt

#endif // VALLIS_DESALT_ERROR_H
