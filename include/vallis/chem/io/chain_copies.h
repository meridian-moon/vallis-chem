#pragma once

/// \file chain_copies.h
/// \brief The names and the record of chains copied into a new molecule, such as the chains of a
/// biological assembly.

#include <string>

#include "vallis/chem/geometry/superpose.h"

namespace vallis::chem::io {

/// \brief How the copies of a chain are named.
enum class CopyNames {
    /// The first copy of a chain keeps its id and the next ones are ``A-2``, ``A-3`` and so on, as
    /// in the assembly files of wwPDB. The copy by the identity is the first wherever its operator
    /// stands. A name that is taken is passed over, so a molecule with the chains ``A`` and ``A-2``
    /// gets ``A-3`` for the second copy of ``A`` and ``A-2-2`` for that of ``A-2``.
    NUMBERED,
    /// Every chain has one character: a chain keeps its id when that has one character, and the
    /// others get the free ones from A to Z, a to z and 0 to 9, in the order of the result. More
    /// than 62 chains cannot be named.
    ///
    /// PDB and Maestro files hold one character for a chain. OEChem's PDB writer gives a chain
    /// with a longer id a free character of its own choosing, without a word, and then writes
    /// hardly any header; a Maestro file keeps the first character, so ``A`` and ``A-2`` become
    /// one chain. These names are for those formats.
    SHORT
};

/// \brief One chain of a molecule made of copies of chains.
struct ChainCopy {
    std::string chain;     ///< The id of the chain in the new molecule.
    std::string source;    ///< The id of the chain it is a copy of.
    std::string operation; ///< The name of the operation that made it, such as ``2`` or ``X0-1``.
    geometry::RigidTransform transform; ///< What moved the atoms of the source to the copy.
};

} // namespace vallis::chem::io
