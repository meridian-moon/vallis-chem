/**
 * @file select.h
 * @brief Umbrella header for vallis-chem's atom selection module.
 *
 * Include this header to access all selection functionality. It provides
 * PyMOL-style atom selection for OpenEye Toolkit molecules.
 * Select shows how to use a selection as an atom predicate.
 */

#ifndef VALLIS_SELECT_H
#define VALLIS_SELECT_H

// select shares libvallis_chem's version macros (VALLIS_CHEM_VERSION_*).
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::select
 * @brief Atom selection classes and utilities.
 */
namespace vallis::chem::select {

// Forward declarations
class Selection;
class Select;
class Predicate;
class Tagger;

/**
 * @namespace vallis::chem::select::detail
 * @brief Evaluation internals; shipped in the SDK but not stable API.
 */
namespace detail {
class Context;
} // namespace detail

} // namespace vallis::chem::select

#include "vallis/chem/select/atom_bond_set.h"
#include "vallis/chem/select/custom_predicates.h"
#include "vallis/chem/select/detail/context.h"
#include "vallis/chem/select/detail/parser.h"
#include "vallis/chem/select/error.h"
#include "vallis/chem/select/predicate.h"
#include "vallis/chem/select/residue_selector.h"
#include "vallis/chem/select/select.h"
#include "vallis/chem/select/selection.h"
#include "vallis/chem/select/tagger.h"

#endif // VALLIS_SELECT_H
