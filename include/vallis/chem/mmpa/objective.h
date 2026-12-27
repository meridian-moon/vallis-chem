#ifndef VALLIS_MMPA_OBJECTIVE_H
#define VALLIS_MMPA_OBJECTIVE_H

#include <stdexcept>
#include <string>

#include "vallis/chem/mmpa/statistics.h"

namespace vallis::chem::mmpa {

/// \brief Which way a property should move.
///
/// oemmpa's direction strings and their aliases (``"higher"``,
/// ``"maximize"``, ``"lower"``, ``"minimize"`` and so on) are Python's to
/// convert; C++ has the two outcomes they normalize to.
enum class Direction {
    INCREASE,
    DECREASE,
};

/// \brief A property optimization objective.
struct Objective {
    /// Property to optimize.
    std::string property_name;
    Direction direction = Direction::INCREASE;
    /// Statistic a predicted delta is read from.
    Aggregation aggregation = Aggregation::AVG;

    /// \brief Whether a larger property value is an improvement.
    bool HigherIsBetter() const { return direction == Direction::INCREASE; }

    /// \brief Check the enumerators.
    ///
    /// oemmpa refused an unknown direction or aggregation string; the C++
    /// equivalent is an enumerator cast from an out-of-range integer.
    ///
    /// \throws std::invalid_argument On an unknown direction or aggregation,
    ///     with oemmpa's message and the integer value.
    void Validate() const {
        switch (direction) {
            case Direction::INCREASE:
            case Direction::DECREASE:
                break;
            default:
                throw std::invalid_argument("unsupported objective direction: " +
                                            std::to_string(static_cast<int>(direction)));
        }
        switch (aggregation) {
            case Aggregation::AVG:
            case Aggregation::MEDIAN:
                break;
            default:
                throw std::invalid_argument("unsupported aggregation: " +
                                            std::to_string(static_cast<int>(aggregation)));
        }
    }
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_OBJECTIVE_H
