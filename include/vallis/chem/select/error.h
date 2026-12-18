/**
 * @file error.h
 * @brief Exception types for selection parsing and evaluation errors.
 */

#ifndef VALLIS_SELECT_ERROR_H
#define VALLIS_SELECT_ERROR_H

#include <stdexcept>
#include <string>

namespace vallis::chem::select {

/**
 * @brief Exception thrown when selection parsing or validation fails.
 *
 * This exception is thrown by Selection::Parse() when the input string
 * contains invalid syntax. The optional Position() method indicates where
 * in the input string the error occurred.
 *
 * @code
 * try {
 *     auto sele = Selection::Parse("invalid_keyword foo");
 * } catch (const SelectionError& e) {
 *     std::cerr << "Parse error at position " << e.Position()
 *               << ": " << e.what() << "\n";
 * }
 * @endcode
 */
class SelectionError : public std::runtime_error {
public:
    /**
     * @brief Construct error with message only.
     * @param message Descriptive error message.
     */
    explicit SelectionError(const std::string& message)
        : std::runtime_error(message) {}

    /**
     * @brief Construct error with message and position.
     * @param message Descriptive error message.
     * @param position Character offset in input where error occurred.
     */
    SelectionError(const std::string& message, const size_t position)
        : std::runtime_error(message), position_(position) {}

    /**
     * @brief Get the position in the input string where parsing failed.
     * @return Zero-based character offset, or 0 if not applicable.
     */
    [[nodiscard]] size_t Position() const { return position_; }

private:
    size_t position_ = 0;  ///< Character offset of error in input
};

}  // namespace vallis::chem::select

#endif  // VALLIS_SELECT_ERROR_H
