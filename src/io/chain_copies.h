#pragma once

/// \file chain_copies.h
/// \brief Copies of chains with their header records, which expand_assembly and symmetry_mates
/// build.

#include <string>
#include <vector>

#include "vallis/chem/geometry/superpose.h"
#include "vallis/chem/io/chain_copies.h"

namespace OEChem {
class OEMolBase;
class OEGraphMol;
} // namespace OEChem

namespace vallis::chem::io {

/// \brief One operation applied to some chains of a molecule.
struct ChainApplication {
    std::string operation;              ///< ChainCopy::operation of its copies.
    geometry::RigidTransform transform; ///< What moves the atoms.
    bool identity = false;              ///< True when the operation moves nothing.
    /// The chains it copies; those the molecule lacks are passed over.
    std::vector<std::string> chains;
};

/// \brief True when \p a and \p b are one molecule, or a multi-conformer molecule and a conformer
/// of it, or two conformers of one.
bool shares_atoms(const OEChem::OEMolBase& a, const OEChem::OEMolBase& b);

/// \brief \p mol as one conformer, with the coordinates it shows and its header: that of the
/// molecule of a conformer without one.
void take_snapshot(const OEChem::OEMolBase& mol, OEChem::OEGraphMol& single);

/// \brief Fills \p result with copies of chains of \p mol, the atoms and the header together.
///
/// The rules are those of expand_assembly: the copies of an application come together, in the
/// order of the chains in \p mol, and the applications in their order. With CopyNames::NUMBERED the
/// copy by an identity application is the first copy of its chain, and otherwise the copy of the
/// first application that copies the chain is. A chain that two applications copy by one name of
/// operation is not told apart; callers give each operation one application.
///
/// The header is built from one Structure for each application: that of \p mol without the other
/// chains and with the new names, appended to those before it. Where the label ids of \p mol are
/// derived (a molecule read from a PDB file, whose atoms carry none), those of the header become
/// the ones that from_oemol derives from \p result, and the atoms of \p result carry none
/// either. Only where from_oemol would not derive the ids of the header, as for a molecule with
/// label ids on some of its atoms, do the atoms without label ids get them in \p result.
///
/// \throws std::invalid_argument, with \p result unchanged, if \p result is \p mol or shares its
///     atoms, if no application copies a chain of \p mol, or if CopyNames::SHORT runs out of
///     names; std::invalid_argument for a value of \p names that CopyNames does not have.
/// \throws Error if the header of \p mol cannot be read or that of \p result cannot be written.
std::vector<ChainCopy> copy_chains(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                                   const std::vector<ChainApplication>& applications,
                                   CopyNames names);

} // namespace vallis::chem::io
