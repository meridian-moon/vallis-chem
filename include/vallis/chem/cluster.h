/**
 * @file cluster.h
 * @brief Umbrella header for vallis-chem's cluster module.
 *
 * Include this header to cluster items from a distance matrix or straight
 * from a Comparison, without storing a matrix.
 *
 * @code
 * #include <vallis/chem/cluster.h>
 *
 * namespace cluster = vallis::chem::cluster;
 *
 * cluster::ButinaOptions options;
 * options.distance_threshold = 0.4;
 * const cluster::ButinaResult result = cluster::butina(storage, options);
 * @endcode
 */

#ifndef VALLIS_CLUSTER_H
#define VALLIS_CLUSTER_H

// Every module builds into one library with one version, so the version
// macros live in a single header that each umbrella includes.
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::cluster
 * @brief Clustering algorithms over distance matrices and comparisons.
 */

/**
 * @namespace vallis::chem::cluster::detail
 * @brief Implementation helpers; not stable API.
 */

#include "vallis/chem/cluster/agglomerative.h"
#include "vallis/chem/cluster/bitbirch.h"
#include "vallis/chem/cluster/butina.h"
#include "vallis/chem/cluster/consensus.h"
#include "vallis/chem/cluster/dbscan.h"
#include "vallis/chem/cluster/diversity_selection.h"
#include "vallis/chem/cluster/hdbscan.h"
#include "vallis/chem/cluster/isim_report.h"
#include "vallis/chem/cluster/jarvis_patrick.h"
#include "vallis/chem/cluster/k_medoids.h"
#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/cluster/leiden.h"
#include "vallis/chem/cluster/murcko_scaffold.h"
#include "vallis/chem/cluster/partition_agreement.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/cluster/representative.h"
#include "vallis/chem/cluster/sar_coherence.h"
#include "vallis/chem/cluster/set_diversity.h"
#include "vallis/chem/cluster/sphere_exclusion.h"
#include "vallis/chem/cluster/types.h"

#endif // VALLIS_CLUSTER_H
