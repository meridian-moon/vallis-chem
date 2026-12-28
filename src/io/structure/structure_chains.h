#pragma once

/// \file structure_chains.h
/// \brief The chains that rename_chains and remove_chains know.

#include <set>
#include <string>

#include "vallis/chem/io/structure/structure.h"

namespace vallis::chem::io::structure {

/// \brief Every chain id of \p s: those of its atoms and those a header record names.
std::set<std::string> structure_chains(const Structure& s);

} // namespace vallis::chem::io::structure
