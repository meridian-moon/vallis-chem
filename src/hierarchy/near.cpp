#include "vallis/chem/hierarchy/near.h"

#include "vallis/chem/geometry/neighbor_grid.h"

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace vallis::chem::hierarchy {

namespace {

using Point = std::array<double, 3>;

double distance(const Point& a, const Point& b) {
    const double dx = a[0] - b[0];
    const double dy = a[1] - b[1];
    const double dz = a[2] - b[2];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

} // namespace

std::vector<std::size_t> residues_near(const ResidueTable& table, const OEChem::OEMolBase& mol,
                                       const std::vector<std::size_t>& atom_indices, double radius,
                                       const NearOptions& options) {
    if (!std::isfinite(radius) || radius < 0.0) {
        throw std::invalid_argument("the radius must be finite and not negative");
    }
    if (atom_indices.empty()) {
        return {};
    }

    std::vector<const OEChem::OEAtomBase*> atoms(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atoms[atom->GetIdx()] = atom;
    }
    const auto in_molecule = [&](std::size_t index) {
        return index < atoms.size() && atoms[index] != nullptr;
    };

    std::vector<bool> in_query(atoms.size(), false);
    std::vector<std::size_t> query_indices;
    for (const std::size_t index : atom_indices) {
        if (!in_molecule(index)) {
            throw std::invalid_argument("the molecule has no atom with query atom index " +
                                        std::to_string(index));
        }
        if (!in_query[index]) {
            in_query[index] = true;
            query_indices.push_back(index);
        }
    }
    for (const Residue& residue : table.Residues()) {
        for (const std::size_t index : residue.atom_indices) {
            if (!in_molecule(index)) {
                throw std::invalid_argument(
                    "the residue table does not belong to the molecule: it names atom index " +
                    std::to_string(index) + ", which the molecule does not have");
            }
        }
    }

    // GetCoords succeeds with the origin for the atoms of most molecules without coordinates, such
    // as one read from SMILES. A dimension of 0 alone does not tell, because SetCoords leaves it.
    const bool no_coordinates =
        mol.GetDimension() == 0 && OEChem::OEGetDimensionFromCoords(mol) == 0;
    const auto point_of = [&](std::size_t index) {
        Point point{};
        if (no_coordinates || !mol.GetCoords(atoms[index], point.data())) {
            throw std::invalid_argument("the molecule has no coordinates for atom index " +
                                        std::to_string(index));
        }
        return point;
    };
    std::vector<Point> query;
    query.reserve(query_indices.size());
    for (const std::size_t index : query_indices) {
        query.push_back(point_of(index));
    }

    // The grid needs a positive cell size, and cells far smaller than the spacing of atoms would
    // hold one atom each, so a small radius uses 1 angstrom cells.
    const geometry::NeighborGrid grid(query, std::max(radius, 1.0));
    const auto near_query = [&](std::size_t index) {
        if (options.heavy_atoms_only && atoms[index]->GetAtomicNum() <= 1) {
            return false;
        }
        const Point point = point_of(index);
        const std::vector<std::size_t> candidates = grid.Candidates(point, radius);
        return std::any_of(candidates.begin(), candidates.end(), [&](std::size_t candidate) {
            return distance(point, query[candidate]) <= radius;
        });
    };

    std::vector<std::size_t> indices;
    const std::vector<Residue>& residues = table.Residues();
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const std::vector<std::size_t>& members = residues[i].atom_indices;
        const bool excluded = options.exclude_residues_of_query &&
                              std::any_of(members.begin(), members.end(),
                                          [&](std::size_t index) { return in_query[index]; });
        if (!excluded && std::any_of(members.begin(), members.end(), near_query)) {
            indices.push_back(i);
        }
    }
    return indices;
}

} // namespace vallis::chem::hierarchy
