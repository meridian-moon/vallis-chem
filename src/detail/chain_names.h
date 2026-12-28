#pragma once

/// \file chain_names.h
/// \brief The check of new chain ids shared by the functions that rename chains.

#include <map>
#include <set>
#include <string>

namespace vallis::chem::detail {

/// \brief The entries of \p names that change a chain, checked against the chains there are.
///
/// \param names New chain ids by old ones.
/// \param known Every chain id in use.
/// \param function The start of a message: "io: rename_chains".
/// \throws std::invalid_argument when a new id is empty or has a comma, a colon, a semicolon, a
///     quotation mark, white space or a control character (NUL among them), or when two chains
///     would have one id. An old id that \p known
///     lacks is ignored; its new id can still meet that of another chain.
std::map<std::string, std::string> changed_chain_names(
    const std::map<std::string, std::string>& names, const std::set<std::string>& known,
    const std::string& function);

/// \brief Refuses ids of chains there are not.
/// \param chain The id to look for.
/// \param known Every chain id in use.
/// \param function The start of a message.
/// \throws std::invalid_argument when \p known lacks \p chain.
void check_chain_is_known(const std::string& chain, const std::set<std::string>& known,
                          const std::string& function);

} // namespace vallis::chem::detail
