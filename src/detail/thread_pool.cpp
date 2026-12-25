#include "thread_pool.h"

#include <oesystem.h>

#include <mutex>

namespace vallis::chem::detail {

void ensure_thread_safe_mempool() {
    static std::once_flag flag;
    std::call_once(flag, []() { OESystem::OESetMemPoolMode(OESystem::OEMemPoolMode::System); });
}

} // namespace vallis::chem::detail
