#ifndef VALLIS_DESCRIPTOR_DETAIL_BATCH_COLUMNS_H
#define VALLIS_DESCRIPTOR_DETAIL_BATCH_COLUMNS_H

#include "vallis/chem/descriptor/batch.h"

#include <cstdint>
#include <string>
#include <vector>

/// \file
/// The stored columns of a schema-backed descriptor batch, read in place.
///
/// The Arrow export and the SWIG layer's numpy views read these without copying. A
/// reference is invalidated by \c Batch::Append and by destroying the batch; the
/// storage behind it is copy-on-write, so whoever keeps it longer holds a copy of the
/// batch instead. These are not part of the public API.

namespace vallis::chem::descriptor::detail {

/// \brief Return a float column's stored values.
///
/// The column holds \c Size() values. A missing entry holds an unspecified placeholder,
/// so \c column_validity_values is authoritative for which entries are present.
///
/// \param batch Schema-backed batch.
/// \param name Name of a \c Float column.
/// \throws std::invalid_argument: When the batch is not schema-backed or the column is
///         not \c Float.
/// \throws std::out_of_range: When the name is not in the schema.
const std::vector<double>& float_column_values(const Batch& batch, const std::string& name);

/// \brief Return an int column's stored values.
///
/// As \c float_column_values, for an \c Int column.
const std::vector<std::int64_t>& int_column_values(const Batch& batch, const std::string& name);

/// \brief Return a scalar column's validity flags.
///
/// The column holds \c Size() bytes, each exactly ``1`` for a present value or ``0``
/// for a missing one.
///
/// \param batch Schema-backed batch.
/// \param name Name of a scalar column.
/// \throws std::invalid_argument: When the batch is not schema-backed.
/// \throws std::out_of_range: When the name is not in the schema.
const std::vector<std::uint8_t>& column_validity_values(const Batch& batch,
                                                        const std::string& name);

} // namespace vallis::chem::descriptor::detail

#endif // VALLIS_DESCRIPTOR_DETAIL_BATCH_COLUMNS_H
