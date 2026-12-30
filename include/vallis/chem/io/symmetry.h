#pragma once

/// \file symmetry.h
/// \brief The crystal symmetry of a molecule's header, the images of its atoms in the crystal,
/// and the symmetry mates around it.

#include <array>
#include <optional>
#include <string>
#include <vector>

#include "vallis/chem/grid/symop.h"
#include "vallis/chem/grid/unit_cell.h"
#include "vallis/chem/io/chain_copies.h"

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::io {

/// \brief The crystal of a molecule's header: its cell, its space group and the frame of its
/// coordinates.
struct CrystalSymmetry {
    /// The cell of CRYST1 or ``_cell``.
    grid::UnitCell cell;
    /// The symbol of the space group as the file gives it, such as ``H 3``.
    std::string space_group;
    /// Every operation of the space group, those of the centering included, the identity first,
    /// in fractional coordinates with translations in [0, 1). The order is that of gemmi's
    /// tables: the rotations for each centering vector.
    std::vector<grid::SymOp> operations;
    /// The fractional coordinates of a position x are ``to_fractional * x + origin``, the matrix
    /// row-major.
    std::array<double, 9> to_fractional{};
    /// The fractional coordinates of the Cartesian origin.
    std::array<double, 3> origin{};
};

/// \brief The crystal symmetry of a molecule's header.
///
/// The cell and the space group come from CRYST1 of the PDB data pairs or from ``_cell`` and
/// ``_symmetry`` of the MMCIF block, as from_oemol reads the header. An R group is read as
/// hexagonal or rhombohedral by the angles of the cell, as gemmi reads it: ``R 3`` with
/// 90 90 120 is the hexagonal setting, with three equal angles the rhombohedral one. ``H 3`` is
/// ``R 3`` in its hexagonal setting.
///
/// CrystalSymmetry::to_fractional and CrystalSymmetry::origin are those of the cell, in the
/// convention of PDB files (a along x, b in the xy plane), unless SCALE (``_atom_sites``) gives
/// another frame. As gemmi decides it, SCALE gives another frame when an element of its matrix
/// differs from that of the cell by more than 1e-4, or an element of its vector from 0 by more
/// than 1e-6; files often round SCALE more coarsely than the cell. A SCALE whose matrix cannot be
/// inverted is passed over.
///
/// \param mol A molecule with a header; of a conformer without one, the header of its molecule.
/// \returns Nothing for a molecule without a cell, or with the cell of 1 angstrom (a = b = c = 1)
///     that files of structures without a crystal carry.
/// \throws std::invalid_argument if gemmi's tables do not know the space group (the message names
///     the symbol, which can be empty), or if the cell is not one that a lattice can have.
/// \throws Error if the molecule carries an MMCIF block that cannot be parsed.
std::optional<CrystalSymmetry> crystal_symmetry(const OEChem::OEMolBase& mol);

/// \brief The image of an atom in the crystal.
struct SymmetryImage {
    /// The atom, by ``OEAtomBase::GetIdx``.
    unsigned int atom = 0;
    /// Where the image lies, in the frame of the molecule's coordinates.
    std::array<double, 3> position{};
    /// The operation of the space group with the translation of the cell added, in fractional
    /// coordinates: the image is at ``operation.Apply(f)`` for the fractional coordinates f of the
    /// atom.
    grid::SymOp operation;
};

/// \brief Every image of an atom in the crystal that lies within \p distance of a center.
///
/// The images are those of every operation of the space group with every translation of the
/// cell, but the identity. The translations are found from the fractional bounding boxes of the
/// atoms and of the centers, so none is missed where the distance is large or the molecule lies
/// far outside its cell. An image counts once, however many centers it is near.
///
/// The order is that of CrystalSymmetry::operations, then of the translations (ascending by their
/// number of cells along a, then along b, then along c), then of the atoms in the molecule.
/// Images that fall on their own atom, such as those of an ion on a symmetry axis, are included;
/// who counts atoms has to pass over them.
///
/// An atom, or a center, with a coordinate that is not finite has no images. The search visits
/// each operation with each translation once, moves only the atoms whose images can come near a
/// center, and keeps each image once, so its memory is that of the images it returns however many
/// centers an image is near.
///
/// The search has a fixed limit. Before it makes an image, it counts, for each operation, the
/// translations in the box that the fractional bounding box of the centers, widened by the
/// distance, and that of the images of the atoms span. When the sum over the operations exceeds
/// 100000, it refuses. A cell much smaller than the distance or the molecule calls for that many:
/// two atoms 1.7 angstroms apart in a P 1 cell of 0.1 angstroms at 2 angstroms call for about
/// 130000 with one center. Real crystals lie far below the limit, even with every atom a center:
/// 1IGT at 25 angstroms counts 45, 4INS at 5 angstroms 68, an F 4 3 2 cell of 70 angstroms at
/// 20 angstroms about 630, a small molecule in a cell of 10 angstroms at 50 angstroms 1331 in P 1
/// and 9261 in C 2/c. The count does not change where the molecule lies, so a molecule far
/// outside its cell counts the same.
///
/// It returns at most 1000000 images (some 130 MB), and refuses when there would be more. A cell
/// smaller than the molecule calls for that many: 64 atoms in a cube of 1.5 angstroms in a P 1
/// cell of 1.2 angstroms at 20 angstroms would have about 1.2 million. Real crystals have far
/// fewer, even with every atom a center: 1IGT at 25 angstroms about 33000, an F 4 3 2 cell of
/// 70 angstroms at 20 angstroms about 91000.
///
/// \param mol A molecule with a crystal in its header (crystal_symmetry). Of a multi-conformer
///     molecule, the coordinates of the active conformer count.
/// \param centers Positions in the frame of the molecule's coordinates.
/// \param distance The distance in angstroms; an image at exactly \p distance counts.
/// \throws std::invalid_argument if the molecule has no crystal, for the reasons crystal_symmetry
///     throws, if \p distance is negative or not finite, if a center lies so far from the cell
///     that its translations cannot be counted (more than 1e9 cells), or if the search exceeds
///     its limit or there would be more than 1000000 images (the message names the function, the
///     cell lengths and the distance).
std::vector<SymmetryImage> symmetry_images(const OEChem::OEMolBase& mol,
                                           const std::vector<std::array<double, 3>>& centers,
                                           double distance);

/// \brief The molecule with the symmetry mates around it: a copy of every whole chain that has an
/// atom within \p distance of an atom of the molecule.
///
/// The chains of \p mol come first and unchanged, made by the operation ``x,y,z``. Then come the
/// copies, one operation with its translation after the other, in the order of symmetry_images,
/// and within an operation in the order of the chains in \p mol. ChainCopy::operation is the
/// triplet of the operation with the translation of the cell, such as ``-y+1,x-y,z``. Every atom
/// counts, hydrogens and waters too, and so do images that fall on their own atom. A copy that
/// lies on its own chain, with every atom within 0.2 angstroms of the atom it is a copy of, is
/// left out: an ion on a symmetry axis that is a chain of its own has no copy. The atoms on an
/// axis of a larger chain are copied, and the copies lie on them.
///
/// The copies follow the rules of expand_assembly: they have the atoms, bonds, charges, residue
/// data, occupancies and B-factors of their sources, anisotropic B-factors rotated with them; a
/// bond between two chains is copied when one operation copies both; atoms on a symmetry axis are
/// copied like all others; atom serial numbers are counted anew. The header of \p result
/// describes \p result: each record that names chains is there for every operation that copied
/// all of them, with the new names. Links to a symmetry mate, the crystal cell, the space group,
/// ORIGX, SCALE, MTRIX and every assembly are left out, so a second call on \p result refuses it.
/// An annotation set attached to \p mol is not carried.
///
/// A space group with improper operations, such as P -1, makes mirror images: the
/// ChainCopy::transform of such a copy has determinant -1, and the stereo of its atoms is that of
/// the mirror image. Copies by non-crystallographic symmetry are not made; a file whose MTRIX
/// records are not marked as given lacks those chains, and expand_assembly may build them.
///
/// The search for the mates has the search limit of symmetry_images, with every atom of \p mol a
/// center; it keeps no image, for a chain is near as soon as one of its atoms is, so the limit on
/// images does not apply. Then the mates may be at most 10000 copies of chains, for the time
/// copy_chains takes grows with the square of the copies: some 600 copies of a small molecule in
/// a P 1 cell of 10 angstroms at 50 angstroms take half a second, some 4900 in C 2/c 17 seconds
/// (debug build).
/// Real crystals make far fewer: 4INS 54 copies at 5 angstroms, 1IGT 48 at 25 angstroms, an
/// F 4 3 2 cell of 70 angstroms 832 at 20 angstroms.
///
/// With CopyNames::NUMBERED the copies have chain ids such as ``A-2``, which PDB records cannot
/// hold. OEChem's PDB writer gives such a chain a free character of its own choosing and writes
/// hardly any header, and a Maestro file keeps the first character only, so CopyNames::SHORT is
/// for those formats.
///
/// \param mol The molecule; it does not change. Of a multi-conformer molecule, the coordinates of
///     the active conformer count and are copied.
/// \param result Cleared, then given the molecule and its mates with one conformer. It must not
///     be \p mol, nor share its atoms with it.
/// \param distance The distance in angstroms.
/// \param names How the copies are named.
/// \returns One entry for each chain of \p result, in its order.
/// \throws std::invalid_argument and leaves \p result unchanged
///
///     - if \p result is \p mol, or a conformer of it, or the molecule of which \p mol is one;
///     - if \p names is no value of CopyNames;
///     - if \p distance is not finite or not positive;
///     - if \p mol has no crystal (no cell, or the cell of 1 angstrom), an unknown space group or
///       a cell that a lattice cannot have;
///     - if \p mol has no atoms;
///     - if \p names is CopyNames::SHORT and the result would have more than 62 chains;
///     - if the search exceeds the limit of symmetry_images, or the mates would be more than
///       10000 copies of chains (the message names the function, the cell lengths and the
///       distance).
/// \throws Error if the molecule carries an MMCIF block that cannot be parsed, or the header of
///     the result cannot be written.
std::vector<ChainCopy> symmetry_mates(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                                      double distance, CopyNames names = CopyNames::NUMBERED);

} // namespace vallis::chem::io
