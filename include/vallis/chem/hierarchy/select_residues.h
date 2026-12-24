/// \file select_residues.h
/// \brief Residues of a table picked by the select module's residue selectors.
#pragma once

#include "vallis/chem/hierarchy/residue_key.h"
#include "vallis/chem/hierarchy/residue_table.h"
#include "vallis/chem/select/residue_selector.h"

#include <cstddef>
#include <set>
#include <vector>

namespace vallis::chem::hierarchy {

/// \brief The selector that names a key's residue.
///
/// A blank chain and a blank insertion code become one space, because an empty field of a selector
/// is a wildcard. The insertion code goes through ``normalize_insertion_code``. The component is
/// ignored. A key without a name gives a selector that matches any name.
select::Selector selector_of(const ResidueKey& key);

/// \brief The indices of the residues a selector matches, in table order.
///
/// Wildcards apply as in ``select::Selector::Matches``. The selector's insertion code goes through
/// ``normalize_insertion_code`` first, as the table's keys do, so ``GLY:52:a:A`` finds residue 52A;
/// ``select::ResidueSelector`` compares the code as it is.
///
/// The atoms without residue data form a residue with an empty key here, but
/// ``select::Selector::FromAtom`` names OEChem's stand-in residue ``UNL 1`` for them.
std::vector<std::size_t> select_residues(const ResidueTable& table,
                                         const select::Selector& selector);

/// \brief The indices of the residues that any of the selectors matches, in table order and without
/// duplicates; empty for an empty set.
std::vector<std::size_t> select_residues(const ResidueTable& table,
                                         const std::set<select::Selector>& selectors);

} // namespace vallis::chem::hierarchy
