/// \file space_group.cpp
/// \brief space_group_operations and operation_triplet, by gemmi's space-group tables.

#include "space_group.h"

#include <gemmi/symmetry.hpp>

#include <cstddef>

namespace vallis::chem::io {

namespace {

IntegerOperation from_gemmi(const gemmi::Op& op) {
    IntegerOperation out;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) out.rotation[i][j] = op.rot[i][j];
        out.translation[i] = op.tran[i];
    }
    return out;
}

} // namespace

std::optional<std::vector<IntegerOperation>> space_group_operations(const std::string& symbol,
                                                                    double alpha, double gamma) {
    const gemmi::SpaceGroup* group = gemmi::find_spacegroup_by_name(symbol, alpha, gamma);
    if (group == nullptr) return std::nullopt;
    std::vector<IntegerOperation> out;
    // gemmi keeps the identity first among the rotations and the zero vector first among the
    // centering vectors, and its iteration runs over the rotations for each centering vector.
    for (const gemmi::Op op : group->operations()) out.push_back(from_gemmi(op));
    return out;
}

std::string operation_triplet(const IntegerOperation& operation) {
    gemmi::Op op;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) op.rot[i][j] = operation.rotation[i][j];
        op.tran[i] = operation.translation[i];
    }
    op.notation = 'x';
    return op.triplet();
}

} // namespace vallis::chem::io
