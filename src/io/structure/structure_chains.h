#pragma once

/// \file structure_chains.h
/// \brief The chains a Structure names, and what the records mean that cannot hold a chain id.
///
/// The lists of chain ids in old PDB files (COMPND CHAIN, REMARK 350) say NULL for the blank chain.
/// The readers make it a blank id in Entity::strand_ids and AssemblyGen::chains, and the writers
/// make a blank id NULL again, so code that reads those lists needs no rule of its own. Only the
/// COMPND token itself keeps its text.

#include <map>
#include <set>
#include <string>
#include <vector>

#include "vallis/chem/io/structure/structure.h"

namespace vallis::chem::io::structure {

/// \brief The chains that rename_chains and remove_chains know.
struct ChainNames {
    /// Every chain id: those of the atoms and those a header record names.
    std::set<std::string> ids;
    /// True when NULL in a list of chains means the blank chain: an atom or a record has a blank
    /// chain, and none has a chain called NULL.
    bool null_is_blank = false;
    /// What the chain column of a HET record kept verbatim can stand for, where no chain has that
    /// id: the longer ids that start with it. rename_chains leaves such a record behind when it
    /// gives the chain a longer name.
    std::map<std::string, std::vector<std::string>> cut;
};

/// \brief The chains of \p s.
ChainNames chain_names(const Structure& s);

/// \brief Makes NULL a blank id in the lists of chains of \p s, where it means the blank chain.
void read_blank_chains(Structure& s);

/// \brief Refuses the new name NULL beside a blank chain, which the lists of chains call that.
///
/// \param changed The new ids by old ones.
/// \param known Every chain id in use.
/// \param function The start of the message.
/// \throws std::invalid_argument
void check_null_name(const std::map<std::string, std::string>& changed,
                     const std::set<std::string>& known, const std::string& function);

} // namespace vallis::chem::io::structure
