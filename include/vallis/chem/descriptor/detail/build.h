#ifndef VALLIS_DESCRIPTOR_DETAIL_BUILD_H
#define VALLIS_DESCRIPTOR_DETAIL_BUILD_H

#include "vallis/chem/build.h"
#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/calculator.h"
#include "vallis/chem/descriptor/kallisto.h"
#include "vallis/chem/detail/record_producer.h"

/// \file
/// The producer forms of the descriptor batch builds, behind
/// \c Calculator::CalculateBatch(io::Reader&&) and the kallisto equivalents. Not a stable
/// API: the Python layer calls these with its own producer and checkpoint.

namespace vallis::chem::descriptor::detail {

/// \brief Build a descriptor batch from \p producer with \c Calculator::Compute.
///
/// \throws BuildError: Under \c OnError::RAISE, for the failing record with the lowest
///     index.
/// \throws Anything \p producer or \p checkpoint throws, unchanged.
Batch calculate_from_producer(const Calculator& calculator, chem::detail::RecordProducer& producer,
                              const BuildOptions& options,
                              const chem::detail::Checkpoint& checkpoint);

/// \brief Build an atom batch from \p producer with \c KallistoAtomSource::Compute.
///
/// \throws As \c calculate_from_producer.
AtomBatch kallisto_atoms_from_producer(const KallistoAtomSource& source,
                                       chem::detail::RecordProducer& producer,
                                       const BuildOptions& options,
                                       const chem::detail::Checkpoint& checkpoint);

/// \brief Build a bond batch from \p producer with \c KallistoBondSource::Compute.
///
/// \throws As \c calculate_from_producer.
BondBatch kallisto_bonds_from_producer(const KallistoBondSource& source,
                                       chem::detail::RecordProducer& producer,
                                       const BuildOptions& options,
                                       const chem::detail::Checkpoint& checkpoint);

} // namespace vallis::chem::descriptor::detail

#endif // VALLIS_DESCRIPTOR_DETAIL_BUILD_H
