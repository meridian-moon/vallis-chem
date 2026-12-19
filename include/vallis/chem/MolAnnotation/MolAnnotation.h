/// \file MolAnnotation.h
/// \brief Umbrella header for the MolAnnotation module.
#pragma once

// MolAnnotation builds into libvallis_chem with the other modules, so the
// version macros come from the one header that defines them.
#include "vallis/chem/MolIO/version.h"

#include "vallis/chem/MolAnnotation/annotation.h"
#include "vallis/chem/MolAnnotation/annotation_set.h"
#include "vallis/chem/MolAnnotation/attach.h"
#include "vallis/chem/MolAnnotation/differences.h"
#include "vallis/chem/MolAnnotation/header.h"
#include "vallis/chem/MolAnnotation/interactions.h"
#include "vallis/chem/MolAnnotation/json.h"
#include "vallis/chem/MolAnnotation/kinds.h"
#include "vallis/chem/MolAnnotation/mime.h"
#include "vallis/chem/MolAnnotation/motifs.h"
#include "vallis/chem/MolAnnotation/provenance.h"
#include "vallis/chem/MolAnnotation/query.h"
#include "vallis/chem/MolAnnotation/registry.h"
#include "vallis/chem/MolAnnotation/resolve.h"
#include "vallis/chem/MolAnnotation/sequence.h"
#include "vallis/chem/MolAnnotation/target.h"
#include "vallis/chem/MolAnnotation/value.h"
