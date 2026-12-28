/**
 * @file distance.h
 * @brief Umbrella header for vallis-chem's distance module.
 *
 * Include this header to compute distances among one set of items (pdist) or
 * between two (cdist) with any Comparison, and to store them: dense, sparse or
 * in a memory-mapped file.
 *
 * @code
 * #include <vallis/chem/distance.h>
 *
 * namespace distance = vallis::chem::distance;
 *
 * auto storage = std::make_shared<distance::DenseStorage>(comparison.Size());
 * distance::pdist(comparison, *storage);
 * distance::Matrix matrix(storage, comparison.ComparisonName());
 * @endcode
 */

#ifndef VALLIS_DISTANCE_H
#define VALLIS_DISTANCE_H

// Every module builds into one library with one version, so the version
// macros live in a single header that each umbrella includes.
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::distance
 * @brief Comparisons, pairwise and cross distances, and the matrices that hold them.
 */

/**
 * @namespace vallis::chem::distance::detail
 * @brief Implementation helpers; not stable API.
 */

#include "vallis/chem/distance/cdist.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/condensed_index.h"
#include "vallis/chem/distance/cross_matrix.h"
#include "vallis/chem/distance/descriptor_comparison.h"
#include "vallis/chem/distance/descriptor_statistics.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/facts.h"
#include "vallis/chem/distance/fingerprint_comparison.h"
#include "vallis/chem/distance/matrix.h"
#include "vallis/chem/distance/mcs_comparison.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/rmsd_comparison.h"
#include "vallis/chem/distance/rocs_comparison.h"
#include "vallis/chem/distance/storage.h"
#include "vallis/chem/distance/subset.h"

#endif // VALLIS_DISTANCE_H
