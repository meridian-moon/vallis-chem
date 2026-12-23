/**
 * @file desalt.h
 * @brief Umbrella header for vallis-chem's desalt module.
 *
 * Include this header to access all desalting functionality: salt and solvent
 * pattern loading, the bundled pattern sets and the Desalter.
 *
 * @code
 * #include <vallis/chem/desalt.h>
 *
 * auto desalter = vallis::chem::desalt::Desalter::WithBundledPatterns();
 * vallis::chem::desalt::DesaltResult result = desalter.Desalt(mol);
 * @endcode
 */

#ifndef VALLIS_DESALT_H
#define VALLIS_DESALT_H

// desalt shares libvallis_chem's version macros (VALLIS_CHEM_VERSION_*).
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::desalt
 * @brief Removal of salt and solvent components from molecules.
 */

/**
 * @namespace vallis::chem::desalt::detail
 * @brief Implementation helpers; not stable API.
 */

#include "vallis/chem/desalt/desalter.h"
#include "vallis/chem/desalt/error.h"

#endif // VALLIS_DESALT_H
