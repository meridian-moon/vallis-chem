#ifndef VALLIS_DESCRIPTOR_H
#define VALLIS_DESCRIPTOR_H

// Every module builds into one library with one version, so the version
// macros live in a single header that each umbrella includes.
#include "vallis/chem/io/version.h"

// arrow.h and atom_arrow.h are left out: they declare arrow:: types, and the
// SDK ships no Arrow headers.
#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/calculator.h"
#include "vallis/chem/descriptor/column_request.h"
#include "vallis/chem/descriptor/compute_context.h"
#include "vallis/chem/descriptor/counted_keys.h"
#include "vallis/chem/descriptor/kallisto.h"
#include "vallis/chem/descriptor/kallisto_geometry.h"
#include "vallis/chem/descriptor/mordred.h"
#include "vallis/chem/descriptor/properties.h"
#include "vallis/chem/descriptor/rdkit.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/descriptor/selection.h"
#include "vallis/chem/descriptor/source.h"
#include "vallis/chem/descriptor/statistics.h"
#include "vallis/chem/descriptor/value.h"

#endif // VALLIS_DESCRIPTOR_H
