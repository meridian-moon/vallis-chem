#ifndef VALLIS_FINGERPRINT_DETAIL_BUILD_H
#define VALLIS_FINGERPRINT_DETAIL_BUILD_H

#include "vallis/chem/build.h"
#include "vallis/chem/detail/record_producer.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/count_batch64.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/sparse_batch.h"

#include <oesystem.h>

/// \file
/// The producer forms of the fingerprint batch builds, behind \c Batch::FromReader and
/// the others. Not a stable API: the Python layer calls these with its own producer and
/// checkpoint.

namespace vallis::chem::fingerprint::detail {

/// \brief Whether the builds below do all their work on the calling thread, whatever
/// \c BuildOptions::threads asks for.
///
/// They do when \p generator runs OpenEye code and the memory pool is not thread-safe. The
/// Python layer then keeps the GIL for the build, so that no other Python thread uses
/// OpenEye meanwhile.
///
/// \param generator The generator of the build.
/// \param pool_mode The \c OESystem::OEMemPoolMode word in force.
bool build_stays_on_calling_thread(const Generator& generator,
                                   unsigned int pool_mode = OESystem::OEGetMemPoolMode());

/// \brief Build a dense batch from \p producer with \c Generator::Fingerprint.
///
/// \throws BuildError: Under \c OnError::RAISE, for the failing record with the lowest
///     index.
/// \throws Anything \p producer or \p checkpoint throws, unchanged.
Batch dense_batch_from_producer(chem::detail::RecordProducer& producer, const Generator& generator,
                                const BuildOptions& options,
                                const chem::detail::Checkpoint& checkpoint);

/// \brief Build a sparse batch from \p producer with \c Generator::Sparse.
///
/// \throws As \c dense_batch_from_producer.
SparseBatch sparse_batch_from_producer(chem::detail::RecordProducer& producer,
                                       const Generator& generator, const BuildOptions& options,
                                       const chem::detail::Checkpoint& checkpoint);

/// \brief Build a count batch from \p producer with \c Generator::Count, or with
/// \c Generator::SparseCount when \p form is \c CountForm::UNFOLDED.
///
/// The spec is taken from the generator before \p producer is asked for a record.
///
/// \throws std::logic_error: When the generator has no count form, or \p form is
///     \c CountForm::UNFOLDED and it has no 32-bit unfolded one.
/// \throws As \c dense_batch_from_producer.
CountBatch count_batch_from_producer(chem::detail::RecordProducer& producer,
                                     const Generator& generator, const BuildOptions& options,
                                     const chem::detail::Checkpoint& checkpoint,
                                     CountForm form = CountForm::FOLDED);

/// \brief Build a 64-bit count batch from \p producer with \c Generator::SparseCount64.
///
/// The spec is taken from the generator before \p producer is asked for a record.
///
/// \throws std::logic_error: When the generator has no 64-bit unfolded count form.
/// \throws As \c dense_batch_from_producer.
CountBatch64 count_batch64_from_producer(chem::detail::RecordProducer& producer,
                                         const Generator& generator, const BuildOptions& options,
                                         const chem::detail::Checkpoint& checkpoint);

} // namespace vallis::chem::fingerprint::detail

#endif // VALLIS_FINGERPRINT_DETAIL_BUILD_H
