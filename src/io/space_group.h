#pragma once

/// \file space_group.h
/// \brief The operations of a space group by gemmi's tables, behind a header without gemmi.
///
/// space_group.cpp and gemmi's src/symmetry.cpp are built into a static library that
/// libvallis_chem links with its symbols hidden, so no gemmi symbol is exported. This header is
/// all that the rest of the library sees of them.

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace vallis::chem::io {

/// \brief A symmetry operation in fractional coordinates, in units of 1/SYMMETRY_DENOMINATOR.
struct IntegerOperation {
    std::array<std::array<int, 3>, 3> rotation{}; ///< [row][column]
    std::array<int, 3> translation{};
};

/// The denominator of IntegerOperation, gemmi's Op::DEN.
inline constexpr int SYMMETRY_DENOMINATOR = 24;

/// \brief Every operation of the space group \p symbol, those of the centering included, the
/// identity first, with translations in [0, 1).
///
/// An R group is read as hexagonal or rhombohedral by the angles \p alpha and \p gamma of the
/// cell, as gemmi reads it; "H" stands for "R" in its hexagonal setting.
///
/// \returns Nothing when gemmi's tables do not know \p symbol.
std::optional<std::vector<IntegerOperation>> space_group_operations(const std::string& symbol,
                                                                    double alpha, double gamma);

/// \brief The triplet of \p operation as gemmi writes it, such as ``-y+1,x-y,z``; its translation
/// can lie outside [0, 1).
std::string operation_triplet(const IntegerOperation& operation);

} // namespace vallis::chem::io
