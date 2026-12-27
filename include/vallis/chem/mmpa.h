/**
 * @file mmpa.h
 * @brief Umbrella header for vallis-chem's mmpa module.
 *
 * Include this header to access matched molecular pair analysis: molecule
 * records, fragmentation, the analysis methods, pair and transform queries,
 * statistics and series. The DuckDB store is a separate library
 * (libvallis_chem_mmpa_store) and its header is not included here.
 *
 * @code
 * #include <vallis/chem/mmpa.h>
 *
 * vallis::chem::mmpa::Analyzer analyzer;
 * analyzer.AddMolecule("Cc1ccccc1", "toluene");
 * analyzer.AddMolecule("Oc1ccccc1", "phenol");
 * analyzer.Analyze();
 * @endcode
 */

#ifndef VALLIS_MMPA_H
#define VALLIS_MMPA_H

// mmpa shares libvallis_chem's version macros (VALLIS_CHEM_VERSION_*).
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::mmpa
 * @brief Matched molecular pair analysis.
 */

/**
 * @namespace vallis::chem::mmpa::detail
 * @brief Implementation helpers; shipped in the SDK but not stable API.
 */

#include "vallis/chem/mmpa/analysis_method.h"
#include "vallis/chem/mmpa/analyzer.h"
#include "vallis/chem/mmpa/database_summary.h"
#include "vallis/chem/mmpa/delta_statistics.h"
#include "vallis/chem/mmpa/dmcss_method.h"
#include "vallis/chem/mmpa/environment_fingerprint.h"
#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/fragment_smiles.h"
#include "vallis/chem/mmpa/fragmentation.h"
#include "vallis/chem/mmpa/fragmentation_method.h"
#include "vallis/chem/mmpa/fragmentation_settings.h"
#include "vallis/chem/mmpa/fragmentation_strategy.h"
#include "vallis/chem/mmpa/fragmenter.h"
#include "vallis/chem/mmpa/input_files.h"
#include "vallis/chem/mmpa/kramer.h"
#include "vallis/chem/mmpa/load_report.h"
#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/memory_index.h"
#include "vallis/chem/mmpa/molecule_record.h"
#include "vallis/chem/mmpa/objective.h"
#include "vallis/chem/mmpa/oe_med_chem_method.h"
#include "vallis/chem/mmpa/pair_query.h"
#include "vallis/chem/mmpa/pair_scoring.h"
#include "vallis/chem/mmpa/query_environment.h"
#include "vallis/chem/mmpa/query_options.h"
#include "vallis/chem/mmpa/ring_perception.h"
#include "vallis/chem/mmpa/rule_environment_statistics.h"
#include "vallis/chem/mmpa/rule_selection.h"
#include "vallis/chem/mmpa/series.h"
#include "vallis/chem/mmpa/series_query.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/transform.h"
#include "vallis/chem/mmpa/transform_application.h"
#include "vallis/chem/mmpa/transform_query.h"
#include "vallis/chem/mmpa/uncertainty.h"
#include "vallis/chem/mmpa/wize_pair_z_method.h"

#endif // VALLIS_MMPA_H
