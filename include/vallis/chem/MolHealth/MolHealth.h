#ifndef VALLIS_MOLHEALTH_H
#define VALLIS_MOLHEALTH_H

// MolHealth and MolIO build into one library with one version, so the
// version macros live in a single header that both umbrellas include.
#include "vallis/chem/MolIO/version.h"

#include "vallis/chem/MolHealth/assessment.h"
#include "vallis/chem/MolHealth/assessments/atom_integrity.h"
#include "vallis/chem/MolHealth/assessments/clashes.h"
#include "vallis/chem/MolHealth/assessments/ligand_bond_lengths.h"
#include "vallis/chem/MolHealth/assessments/ligand_planarity.h"
#include "vallis/chem/MolHealth/assessments/valence.h"
#include "vallis/chem/MolHealth/context.h"
#include "vallis/chem/MolHealth/index.h"
#include "vallis/chem/MolHealth/json.h"
#include "vallis/chem/MolHealth/result.h"
#include "vallis/chem/MolHealth/suite.h"

#endif // VALLIS_MOLHEALTH_H
