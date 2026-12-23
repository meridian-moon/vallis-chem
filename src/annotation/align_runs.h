/// \file align_runs.h
/// \brief The internal sequence aligner with annotation's settings and run type.
#pragma once

#include "vallis/chem/annotation/sequence.h"

#include <string>
#include <vector>

namespace vallis::chem::annotation {

/// \brief Align a construct to a reference with BLOSUM62 and return annotation's runs.
///
/// Ties are broken as in `vallis::chem::detail::sequence::align`. In SEMI_GLOBAL mode the
/// alignment ends at the first reference residue that reaches the best score; when both gap
/// costs are 0, the tie order alone decides, so the last construct residue is matched if it can
/// be. An empty construct gives one REFERENCE_ONLY run, an empty reference one CONSTRUCT_ONLY run.
///
/// \throws std::invalid_argument for a negative gap cost.
std::vector<Run> align_runs(const std::string& reference, const std::string& construct,
                            AlignmentMode mode, int gap_open, int gap_extend);

} // namespace vallis::chem::annotation
