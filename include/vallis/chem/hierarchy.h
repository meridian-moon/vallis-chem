/**
 * @file hierarchy.h
 * @brief Umbrella header for vallis-chem's hierarchy module.
 *
 * Include this header to access all hierarchy functionality: residue keys, the
 * table of a molecule's residues, the search of that table by residue selector or
 * by distance, and the map from old to new residue numbers.
 *
 * @code
 * #include <vallis/chem/hierarchy.h>
 *
 * const vallis::chem::hierarchy::ResidueTable table(mol);
 * for (const vallis::chem::hierarchy::Residue& residue : table.Residues()) {
 *     // residue.key, residue.atom_indices
 * }
 * @endcode
 */

#ifndef VALLIS_HIERARCHY_H
#define VALLIS_HIERARCHY_H

// hierarchy shares libvallis_chem's version macros (VALLIS_CHEM_VERSION_*).
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::hierarchy
 * @brief Residues and chains of a molecule.
 */

#include "vallis/chem/hierarchy/near.h"
#include "vallis/chem/hierarchy/residue_key.h"
#include "vallis/chem/hierarchy/residue_renumbering.h"
#include "vallis/chem/hierarchy/residue_table.h"
#include "vallis/chem/hierarchy/select_residues.h"

#endif // VALLIS_HIERARCHY_H
