/**
 * @file kernel_options.h
 * @brief Translation of the distance module's threading options into similarity's kernel options.
 *
 * Private to the comparison implementations: not installed, not exposed through SWIG.
 */

#ifndef VALLIS_DISTANCE_SRC_KERNEL_OPTIONS_H
#define VALLIS_DISTANCE_SRC_KERNEL_OPTIONS_H

#include <cstddef>

#include "vallis/chem/similarity/kernel_options.h"

namespace vallis::chem::distance {

/**
 * @brief Build similarity's kernel options from the distance module's threading options.
 *
 * :param num_threads: Worker count; 0 lets the kernel choose.
 * :param chunk_size: Pairs per work unit; 0 selects the 256-pair default.
 * :returns: Populated kernel options.
 */
inline similarity::KernelOptions make_kernel_options(std::size_t num_threads,
                                                     std::size_t chunk_size) {
    similarity::KernelOptions options;
    options.num_threads = num_threads;
    options.chunk_size = chunk_size > 0 ? chunk_size : 256;
    return options;
}

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_SRC_KERNEL_OPTIONS_H
