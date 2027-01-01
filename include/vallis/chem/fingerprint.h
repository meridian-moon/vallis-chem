#ifndef VALLIS_FINGERPRINT_H
#define VALLIS_FINGERPRINT_H

// Every module builds into one library with one version, so the version
// macros live in a single header that each umbrella includes.
#include "vallis/chem/io/version.h"

#include "vallis/chem/fingerprint/atom_pair.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/bit_mapping.h"
#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/count_batch64.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/morgan.h"
#include "vallis/chem/fingerprint/openeye.h"
#include "vallis/chem/fingerprint/openeye_generator.h"
#include "vallis/chem/fingerprint/sparse.h"
#include "vallis/chem/fingerprint/sparse_batch.h"
#include "vallis/chem/fingerprint/topological_torsion.h"

#endif // VALLIS_FINGERPRINT_H
