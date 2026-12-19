#ifndef VALLIS_DESCRIPTOR_DETAIL_BATCH_ADDRESSES_H
#define VALLIS_DESCRIPTOR_DETAIL_BATCH_ADDRESSES_H

#include "vallis/chem/descriptor/batch.h"

#include <cstdint>
#include <string>

/// \file
/// Raw addresses of a schema-backed descriptor batch's column storage.
///
/// These serve the SWIG layer, whose numpy views pair each address with an export token
/// that makes \c Append and destruction refuse while a view is alive. A bare address has
/// no such guard, so these are not part of the public API.

namespace vallis::chem::descriptor::detail {

/// \brief Return the address of a float column's stored values.
///
/// The column holds \c Size() contiguous \c double values, read in place; nothing is
/// copied. A missing entry holds an unspecified placeholder, so
/// \c column_validity_address is authoritative for which entries are present. The address
/// is invalidated by \c Batch::Append and by destroying the batch.
///
/// \param batch Schema-backed batch.
/// \param name Name of a \c Float column.
/// \returns The address as an integer, or ``0`` when the batch has no rows.
/// \throws std::invalid_argument: When the batch is not schema-backed or the column is
///         not \c Float.
/// \throws std::out_of_range: When the name is not in the schema.
std::uint64_t float_column_data_address(const Batch& batch, const std::string& name);

/// \brief Return the address of a scalar column's validity flags.
///
/// The column holds \c Size() contiguous bytes, each exactly ``1`` for a present value or
/// ``0`` for a missing one, read in place. The address is invalidated by
/// \c Batch::Append and by destroying the batch.
///
/// \param batch Schema-backed batch.
/// \param name Name of a scalar column.
/// \returns The address as an integer, or ``0`` when the batch has no rows.
/// \throws std::invalid_argument: When the batch is not schema-backed.
/// \throws std::out_of_range: When the name is not in the schema.
std::uint64_t column_validity_address(const Batch& batch, const std::string& name);

} // namespace vallis::chem::descriptor::detail

#endif // VALLIS_DESCRIPTOR_DETAIL_BATCH_ADDRESSES_H
