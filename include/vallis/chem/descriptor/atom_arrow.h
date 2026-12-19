// Arrow serialization for kallisto atom and bond descriptor batches.
//
// Long-table format: one row per atom (or bond) across all molecules.
// Empty segments (skipped molecules) are preserved via molecule_count metadata.

#ifndef VALLIS_DESCRIPTOR_ATOM_ARROW_H
#define VALLIS_DESCRIPTOR_ATOM_ARROW_H

#include "vallis/chem/descriptor/atom_batch.h"

#include <memory>
#include <string>

namespace arrow {
class RecordBatch;
}

namespace vallis::chem::descriptor {

/// \brief Convert an atom descriptor batch to a long-table Arrow record batch.
///
/// Schema: molecule_id (uint32), atom_index (uint32), then one Float64 column
/// per descriptor. molecule_id encodes the 0-based segment index each atom
/// belongs to. Metadata stores oefp.kallisto.molecule_count to preserve empty
/// segments on round-trip.
///
/// \param batch Atom descriptor batch to convert.
/// \returns Arrow record batch containing one row per atom across all segments.
std::shared_ptr<arrow::RecordBatch> AtomDescriptorBatchToArrow(const AtomBatch& batch);

/// \brief Convert an Arrow record batch to an atom descriptor batch.
///
/// Reconstructs molecule segments from molecule_id groupings.
/// oefp.kallisto.molecule_count metadata (required) determines the number of
/// segments; segments with no rows become AtomRow::Empty.
///
/// \param rb Arrow record batch produced by AtomDescriptorBatchToArrow.
/// \returns Atom descriptor batch with Size() == molecule_count.
/// \throws std::invalid_argument: When required metadata or column types are invalid.
AtomBatch AtomDescriptorBatchFromArrow(const std::shared_ptr<arrow::RecordBatch>& rb);

/// \brief Convert a bond descriptor batch to a long-table Arrow record batch.
///
/// Schema: molecule_id (uint32), begin (uint32), end (uint32), then one Float64
/// column per descriptor. Metadata stores oefp.kallisto.molecule_count to
/// preserve empty segments.
///
/// \param batch Bond descriptor batch to convert.
/// \returns Arrow record batch containing one row per bond across all segments.
std::shared_ptr<arrow::RecordBatch> BondDescriptorBatchToArrow(const BondBatch& batch);

/// \brief Convert an Arrow record batch to a bond descriptor batch.
///
/// Reconstructs bond segments from molecule_id groupings.
///
/// \param rb Arrow record batch produced by BondDescriptorBatchToArrow.
/// \returns Bond descriptor batch with Size() == molecule_count.
/// \throws std::invalid_argument: When required metadata or column types are invalid.
BondBatch BondDescriptorBatchFromArrow(const std::shared_ptr<arrow::RecordBatch>& rb);

/// \brief Write an atom descriptor batch to an Arrow IPC file.
///
/// \param batch Atom descriptor batch to write.
/// \param path Destination file path.
/// \throws std::runtime_error: When Arrow cannot write the file.
void WriteKallistoAtomIpc(const AtomBatch& batch, const std::string& path);

/// \brief Read an atom descriptor batch from an Arrow IPC file.
///
/// \param path Source file path.
/// \returns Atom descriptor batch reconstructed from Arrow IPC data.
/// \throws std::invalid_argument: When required metadata or column types are invalid.
/// \throws std::runtime_error: When Arrow cannot read the file.
AtomBatch ReadKallistoAtomIpc(const std::string& path);

/// \brief Write a bond descriptor batch to an Arrow IPC file.
///
/// \param batch Bond descriptor batch to write.
/// \param path Destination file path.
/// \throws std::runtime_error: When Arrow cannot write the file.
void WriteKallistoBondIpc(const BondBatch& batch, const std::string& path);

/// \brief Read a bond descriptor batch from an Arrow IPC file.
///
/// \param path Source file path.
/// \returns Bond descriptor batch reconstructed from Arrow IPC data.
/// \throws std::invalid_argument: When required metadata or column types are invalid.
/// \throws std::runtime_error: When Arrow cannot read the file.
BondBatch ReadKallistoBondIpc(const std::string& path);

/// \brief Write an atom descriptor batch to a Parquet file.
///
/// \param batch Atom descriptor batch to write.
/// \param path Destination file path.
/// \throws std::runtime_error: When Arrow cannot write the file.
void WriteKallistoAtomParquet(const AtomBatch& batch, const std::string& path);

/// \brief Read an atom descriptor batch from a Parquet file.
///
/// \param path Source file path.
/// \returns Atom descriptor batch reconstructed from Parquet data.
/// \throws std::invalid_argument: When required metadata or column types are invalid.
/// \throws std::runtime_error: When Arrow cannot read the file.
AtomBatch ReadKallistoAtomParquet(const std::string& path);

/// \brief Write a bond descriptor batch to a Parquet file.
///
/// \param batch Bond descriptor batch to write.
/// \param path Destination file path.
/// \throws std::runtime_error: When Arrow cannot write the file.
void WriteKallistoBondParquet(const BondBatch& batch, const std::string& path);

/// \brief Read a bond descriptor batch from a Parquet file.
///
/// \param path Source file path.
/// \returns Bond descriptor batch reconstructed from Parquet data.
/// \throws std::invalid_argument: When required metadata or column types are invalid.
/// \throws std::runtime_error: When Arrow cannot read the file.
BondBatch ReadKallistoBondParquet(const std::string& path);

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_ATOM_ARROW_H
