#pragma once

/// \file assembly.h
/// \brief The biological assemblies of a molecule's header, and the molecules they describe.

#include <string>
#include <vector>

#include "vallis/chem/io/chain_copies.h"

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::io {

/// \brief Chains of an assembly and the operations applied to each of them.
struct AssemblyPart {
    /// Author chains (``auth_asym_id``), as REMARK 350 names them; "" for the chain without an id.
    std::vector<std::string> chains;
    /// The names of the operations, in the order of the file. A product of mmCIF such as
    /// ``(X0)(1-60)`` gives ``X0-1`` to ``X0-60``; its right factor is applied first.
    std::vector<std::string> operations;
};

/// \brief A biological assembly of a molecule's header.
struct AssemblyInfo {
    /// ``1``, ``2``, ... as BIOMOLECULE and ``_pdbx_struct_assembly.id``.
    std::string id;
    /// What the authors call it, such as ``DIMERIC``; empty when not said.
    std::string author_unit;
    /// What software calls it; empty when not said.
    std::string software_unit;
    /// The chains and the operations applied to them.
    std::vector<AssemblyPart> parts;
};

/// \brief The biological assemblies of a molecule, in the order of the file.
///
/// They are read from REMARK 350 of the PDB data pairs, or from the assembly categories of the
/// MMCIF block (``_pdbx_struct_assembly``, ``_pdbx_struct_assembly_gen`` and
/// ``_pdbx_struct_oper_list``). The chains of mmCIF are label ids, and a part names the author
/// chains of their atoms. Where the file gives only some subchains of an author chain to an
/// assembly, such as the protein without its ligand, the whole chain counts. Sub-assemblies of
/// point, helical and icosahedral entries, such as "icosahedral pentamer", are left out, as REMARK
/// 350 leaves them out.
///
/// The order is that of REMARK 350 or of the rows of ``_pdbx_struct_assembly``, also where the ids
/// do not ascend. One case is not known: a file that mixes assemblies REMARK 350 can express with
/// ones that have a product of operators, read by the mmCIF reader of this library, which keeps the
/// two kinds apart. Their numeric ids are sorted then. Read by OEChem's mmCIF reader, which keeps
/// the file in the MMCIF block, the same file gives its own order.
///
/// A range of operators, such as ``(1-60)``, holds no more integers than the file defines
/// operators, and an expression gives at most 100000 operations (2BUK gives 60). A file with an
/// expression beyond either is refused whole, before its operations are spelled out, as
/// expand_assembly refuses it.
/// These limits guard a file that the mmCIF reader of this library reads. OEChem's mmCIF reader
/// spells out the ranges of an oper_expression itself while it reads the file, before this
/// library sees it, so there a range such as ``(1-20000000)`` takes some 1.3 GB.
///
/// \param mol A molecule with a header, or a multi-conformer molecule.
/// \returns Nothing for a molecule without assemblies.
/// \throws std::invalid_argument if an oper_expression of an assembly has a range of more
///     integers than the file defines operators, or gives more than 100000 operations; the message
///     names the assembly and the expression.
/// \throws Error if the molecule carries an MMCIF block that cannot be parsed.
std::vector<AssemblyInfo> list_assemblies(const OEChem::OEMolBase& mol);

/// \brief Builds an assembly: a molecule with a copy of each chain of the assembly for each
/// operation applied to it.
///
/// A chain is copied once for each different operation, also when two parts repeat it, and chains
/// that the molecule lacks are passed over. The copies of one operation come together, in the order
/// of the chains in \p mol, and the operations come in the order the parts give them first.
///
/// A copy has the atoms, bonds, charges, residue data, occupancies, B-factors and anisotropic
/// B-factors of its source, the last rotated with it, and the data of its atoms and bonds. Its
/// stereo, of centres and of double bonds, is that of the source, seen from its own neighbours. A
/// bond between two chains is copied when one operation copies both. Atom serial numbers are
/// counted anew. Atoms on a symmetry axis are copied like all others, so copies can lie on each
/// other: assembly 3 of 4INS has three zinc ions at each of two places, each with an occupancy of
/// 0.33, as the assembly file of wwPDB has them.
///
/// The header of \p result describes \p result. Each record that names chains is there once for
/// every operation that copied all of them, with the new names: SEQRES, DBREF, SEQADV, MODRES, HET,
/// HELIX, SHEET, SSBOND, LINK, CISPEP, SITE, REMARK 465 and 470, and the mmCIF items kept beside
/// them. The copies of a chain belong to its entity. Helices get new serials, and helices, sheets
/// and sites of copies get new ids where the ones they had are taken. Label ids of copies follow
/// the rule of CopyNames::NUMBERED: ``E``, ``E-2``, ``E-3``. A molecule read from a PDB file has
/// no label ids: its atoms carry none, and readers derive them from the order of the chains. So
/// they do for \p result, whose atoms carry none either and whose header has the label ids that
/// its own order gives (``A``, ``B`` and so on), so that what is read from \p result takes them
/// for derived as it does those of \p mol; only where a reader would not derive the ids of the
/// header do the atoms of \p result carry them. Left out are a link to a symmetry mate, the
/// crystal cell, the space group, ORIGX, SCALE, MTRIX, REMARK 290 and every assembly, which are
/// true of \p mol only: a second call would copy the copies. An annotation set attached to
/// \p mol is not carried.
///
/// The rows of mmCIF categories that the library keeps whole, such as
/// ``_pdbx_refine_tls_group``, ``_pdbx_validate_close_contact`` or ``_geom_bond``, follow the same
/// rule where they name chains by an author chain or a label id: there is one for every operation
/// that copied all the chains a row names, with the new chain ids, label ids and atom serials, and
/// a row id of its own where the category has one. Rows that name a symmetry mate are left out.
/// Anisotropic displacements kept in such rows hold for the frame of \p mol, so only copies that
/// do not move have them. The ``_pdbx_refine_tls_group`` rows of a copy that moves keep their
/// ``refine_tls_id``, so the origin and tensors of their TLS group are those of the frame of
/// \p mol. Rows that name no chain, or chains in text only, are there once.
/// Those that name an entity are there when a copied chain has that entity, whichever operation
/// copied it.
///
/// With CopyNames::NUMBERED the result has chain ids longer than one character, which PDB records
/// cannot hold. Its header has an MMCIF block then, and an mmCIF file keeps every record. OEChem's
/// PDB writer gives such a chain a free character of its own choosing and writes hardly any
/// header, and a Maestro file keeps the first character only, so CopyNames::SHORT is for those
/// formats.
///
/// \param mol The molecule; it does not change. Of a multi-conformer molecule, the coordinates of
///     the active conformer are copied.
/// \param result Cleared, then given the assembly with one conformer. It must not be \p mol, nor
///     share its atoms with it.
/// \param id The id of the assembly, as list_assemblies gives it.
/// \param names How the copies are named.
/// \returns One entry for each chain of \p result, in its order.
/// \throws std::invalid_argument and leaves \p result unchanged
///
///     - if \p result is \p mol, or a conformer of it, or the molecule of which \p mol is one;
///     - if \p mol has no assemblies;
///     - if it has none with the id \p id; the message lists the ids;
///     - if an oper_expression of any assembly, not only of \p id, has a range of more integers
///       than the file defines operators, or gives more than 100000 operations, as for
///       list_assemblies; the message names that assembly and the expression;
///     - if an operation of the assembly is not defined in the file;
///     - if \p mol has none of the chains of the assembly;
///     - if \p names is CopyNames::SHORT and the result would have more than 62 chains, or \p names
///       is no value of CopyNames.
/// \throws Error if the molecule carries an MMCIF block that cannot be parsed, or the header of
///     the result cannot be written.
std::vector<ChainCopy> expand_assembly(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                                       const std::string& id = "1",
                                       CopyNames names = CopyNames::NUMBERED);

} // namespace vallis::chem::io
