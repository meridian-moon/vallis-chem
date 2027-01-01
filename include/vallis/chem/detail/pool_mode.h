#ifndef VALLIS_CHEM_DETAIL_POOL_MODE_H
#define VALLIS_CHEM_DETAIL_POOL_MODE_H

#include <oesystem.h>

/// \file
/// Which modes of OpenEye's memory pool permit OpenEye work on several threads.
///
/// The application chooses the mode with \c OESystem::OESetMemPoolMode, which may be called
/// once in a process, so code that needs a thread-safe pool asks for the mode and stays on
/// one thread when it is not; it never sets another.

namespace vallis::chem::detail {

/// \brief Whether a memory-pool mode permits driving OpenEye from several threads.
///
/// \param mode An \c OESystem::OEMemPoolMode word, such as \c OESystem::OEGetMemPoolMode()
///     returns.
/// \returns True when the \c Mutexed or the \c ThreadLocal bit is set.
constexpr bool pool_is_thread_safe(unsigned int mode) {
    return (mode & (OESystem::OEMemPoolMode::Mutexed | OESystem::OEMemPoolMode::ThreadLocal)) != 0u;
}

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_DETAIL_POOL_MODE_H
