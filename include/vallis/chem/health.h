#ifndef VALLIS_HEALTH_H
#define VALLIS_HEALTH_H

// The health and io modules build into one library with one version, so the
// version macros live in a single header that both umbrellas include.
#include "vallis/chem/io/version.h"

#include "vallis/chem/health/assessment.h"
#include "vallis/chem/health/assessments/atom_integrity.h"
#include "vallis/chem/health/assessments/clashes.h"
#include "vallis/chem/health/assessments/ligand_bond_lengths.h"
#include "vallis/chem/health/assessments/ligand_planarity.h"
#include "vallis/chem/health/assessments/valence.h"
#include "vallis/chem/health/context.h"
#include "vallis/chem/health/index.h"
#include "vallis/chem/health/json.h"
#include "vallis/chem/health/result.h"
#include "vallis/chem/health/suite.h"

#endif // VALLIS_HEALTH_H
