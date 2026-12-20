#ifndef VALLIS_CHEM_SRC_DETAIL_COPY_ON_WRITE_H
#define VALLIS_CHEM_SRC_DETAIL_COPY_ON_WRITE_H

#include <atomic>
#include <memory>

namespace vallis::chem::detail {

/// \brief Return storage that \p shared alone owns, copying it first when it is shared.
///
/// Batches share their storage with their copies, the numpy views over them and their
/// Arrow exports, none of which may see it change. A batch calls this before every
/// write: shared storage is replaced by a private copy, and storage it already owns
/// alone, or a null pointer (a moved-from batch), is used in place or freshly made.
///
/// \c use_count is a relaxed load, so seeing 1 does not by itself order this write
/// after the reads another owner made before it released the storage on another
/// thread. The acquire fence pairs with the release half of that owner's decrement.
///
/// \throws std::bad_alloc: When the copy cannot be allocated; \p shared is unchanged.
template <typename T>
T& detach(std::shared_ptr<T>& shared) {
    if (!shared) {
        shared = std::make_shared<T>();
    } else if (shared.use_count() > 1) {
        shared = std::make_shared<T>(*shared);
    } else {
        std::atomic_thread_fence(std::memory_order_acquire);
    }
    return *shared;
}

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_COPY_ON_WRITE_H
