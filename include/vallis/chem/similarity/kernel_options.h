#ifndef VALLIS_SIMILARITY_KERNEL_OPTIONS_H
#define VALLIS_SIMILARITY_KERNEL_OPTIONS_H

#include <cstddef>

namespace vallis::chem::similarity {

/// \brief Execution options reserved for dense batch comparison kernels.
struct KernelOptions {
    std::size_t num_threads = 0;
    std::size_t chunk_size = 256;
};

} // namespace vallis::chem::similarity

#endif // VALLIS_SIMILARITY_KERNEL_OPTIONS_H
