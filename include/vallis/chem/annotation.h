/// \file annotation.h
/// \brief Umbrella header for the annotation module.
#pragma once

// annotation builds into libvallis_chem with the other modules, so the
// version macros come from the one header that defines them.
#include "vallis/chem/io/version.h"

#include "vallis/chem/annotation/annotation.h"
#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/attach.h"
#include "vallis/chem/annotation/differences.h"
#include "vallis/chem/annotation/header.h"
#include "vallis/chem/annotation/interactions.h"
#include "vallis/chem/annotation/json.h"
#include "vallis/chem/annotation/kinds.h"
#include "vallis/chem/annotation/mime.h"
#include "vallis/chem/annotation/motifs.h"
#include "vallis/chem/annotation/provenance.h"
#include "vallis/chem/annotation/query.h"
#include "vallis/chem/annotation/registry.h"
#include "vallis/chem/annotation/renumber.h"
#include "vallis/chem/annotation/resolve.h"
#include "vallis/chem/annotation/sequence.h"
#include "vallis/chem/annotation/target.h"
#include "vallis/chem/annotation/value.h"
