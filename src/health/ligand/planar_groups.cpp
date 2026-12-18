#include "ligand/planar_groups.h"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <set>

namespace vallis::chem::health::ligand {

namespace {

/// Planar-group atoms are heavy atoms that are not metals.
bool is_member_element(const OEChem::OEAtomBase* atom) {
    return !atom->IsHydrogen() && !atom->IsMetal();
}

/// Whether a copy atom may be a core atom: a heavy, non-metal small-molecule atom.
bool is_core_atom(const WorkingCopy& copy, const OEChem::OEAtomBase* copy_atom) {
    return is_member_element(copy_atom) &&
           copy.IsSmallMoleculeAtom(copy.GetOriginalAtom(copy_atom));
}

std::size_t heavy_degree(const OEChem::OEAtomBase* copy_atom) {
    std::size_t count = 0;
    for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = copy_atom->GetAtoms(); nbr; ++nbr) {
        count += nbr->IsHydrogen() ? 0U : 1U;
    }
    return count;
}

/// Double and triple bonds, aromatic Kekule bonds included.
std::size_t multiple_bond_count(const OEChem::OEAtomBase* copy_atom) {
    std::size_t count = 0;
    for (OESystem::OEIter<const OEChem::OEBondBase> bond = copy_atom->GetBonds(); bond; ++bond) {
        count += bond->GetOrder() >= 2 ? 1U : 0U;
    }
    return count;
}

/// An atom with two or more multiple bonds and at most two connections (allene,
/// ketene, isocyanate, azide N=N#N, diazo). Two multiple bonds on a two-connected
/// atom make it linear, so the bonds cannot share one plane. A three-connected N
/// with two double bonds is a nitro, nitrate, nitrone or azoxy N (or a pyridine N-oxide N)
/// as the normalization draws them; it is planar, so it is not cumulated.
bool is_cumulated_atom(const OEChem::OEAtomBase* copy_atom) {
    return multiple_bond_count(copy_atom) >= 2 && copy_atom->GetDegree() <= 2;
}

/// C and O, N with at most three connections (heavy neighbours and hydrogens,
/// explicit and implicit; OEChem's degree counts both), and S with at most two heavy neighbours
/// (not a sulfoxide or sulfone). The normalization draws an amine N-oxide, an aminimide and an
/// ammonium ylide as N=X on a four-connected, tetrahedral N, which is not planar.
bool is_double_bond_atom(const OEChem::OEAtomBase* copy_atom) {
    switch (copy_atom->GetAtomicNum()) {
        case OEChem::OEElemNo::C:
        case OEChem::OEElemNo::O:
            return true;
        case OEChem::OEElemNo::N:
            return copy_atom->GetDegree() <= 3;
        case OEChem::OEElemNo::S:
            return heavy_degree(copy_atom) <= 2;
        default:
            return false;
    }
}

/// The group's members: core atoms first, then the other atoms in original index order.
std::vector<const OEChem::OEAtomBase*> members_of(
    const WorkingCopy& copy, const std::vector<const OEChem::OEAtomBase*>& core_copy,
    const std::vector<const OEChem::OEAtomBase*>& extra_copy) {
    std::vector<const OEChem::OEAtomBase*> members;
    std::set<unsigned int> seen;
    for (const OEChem::OEAtomBase* atom : core_copy) {
        members.push_back(copy.GetOriginalAtom(atom));
        seen.insert(atom->GetIdx());
    }
    std::vector<const OEChem::OEAtomBase*> others;
    for (const OEChem::OEAtomBase* atom : extra_copy) {
        if (is_member_element(atom) && seen.insert(atom->GetIdx()).second) {
            others.push_back(copy.GetOriginalAtom(atom));
        }
    }
    // The comparator orders by atom index, not by address, so the order is deterministic.
    // NOLINTNEXTLINE(bugprone-nondeterministic-pointer-iteration-order)
    std::sort(others.begin(), others.end(),
              [](const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b) {
                  return a->GetIdx() < b->GetIdx();
              });
    members.insert(members.end(), others.begin(), others.end());
    return members;
}

void add_neighbours(const OEChem::OEAtomBase* copy_atom,
                    std::vector<const OEChem::OEAtomBase*>& out) {
    for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = copy_atom->GetAtoms(); nbr; ++nbr) {
        out.push_back(nbr);
    }
}

/// Simple cycles of five or six core atoms joined by aromatic bonds, each once,
/// in order of their lowest copy index.
std::vector<std::vector<const OEChem::OEAtomBase*>> aromatic_cycles(const WorkingCopy& copy) {
    std::vector<std::vector<const OEChem::OEAtomBase*>> cycles;
    std::vector<const OEChem::OEAtomBase*> path;
    // Paths start at their lowest-index atom and only visit higher indices, and
    // a cycle is kept in the direction whose second atom has the lower index,
    // so each cycle is found once.
    std::function<void(const OEChem::OEAtomBase*)> extend = [&](const OEChem::OEAtomBase* atom) {
        for (OESystem::OEIter<const OEChem::OEBondBase> bond = atom->GetBonds(); bond; ++bond) {
            if (!bond->IsAromatic()) {
                continue;
            }
            const OEChem::OEAtomBase* nbr = bond->GetNbr(atom);
            if (nbr == path.front()) {
                if (path.size() >= 5 && path[1]->GetIdx() < path.back()->GetIdx()) {
                    cycles.push_back(path);
                }
                continue;
            }
            if (path.size() == 6 || nbr->GetIdx() < path.front()->GetIdx() ||
                !is_core_atom(copy, nbr) ||
                std::find(path.begin(), path.end(), nbr) != path.end()) {
                continue;
            }
            path.push_back(nbr);
            extend(nbr);
            path.pop_back();
        }
    };
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom;
         ++atom) {
        if (!atom->IsAromatic() || !is_core_atom(copy, atom)) {
            continue;
        }
        path.assign(1, atom);
        extend(atom);
    }
    return cycles;
}

} // namespace

const char* planar_group_kind_name(PlanarGroupKind kind) {
    switch (kind) {
        case PlanarGroupKind::AROMATIC_RING:
            return "aromatic_ring";
        case PlanarGroupKind::DOUBLE_BOND:
            return "double_bond";
        case PlanarGroupKind::AMIDE_LIKE:
            return "amide_like";
    }
    return "unknown";
}

std::vector<PlanarGroup> find_planar_groups(const WorkingCopy& copy) {
    std::vector<PlanarGroup> groups;
    std::set<std::vector<unsigned int>> member_sets;
    auto keep = [&](PlanarGroupKind kind, const std::vector<const OEChem::OEAtomBase*>& core_copy,
                    const std::vector<const OEChem::OEAtomBase*>& extra_copy) {
        PlanarGroup group{kind, {}, members_of(copy, core_copy, extra_copy)};
        if (group.members.size() < 4) {
            return;
        }
        std::vector<unsigned int> key;
        key.reserve(group.members.size());
        for (const OEChem::OEAtomBase* atom : group.members) {
            key.push_back(atom->GetIdx());
        }
        std::sort(key.begin(), key.end());
        if (!member_sets.insert(key).second) {
            return;
        }
        for (const OEChem::OEAtomBase* atom : core_copy) {
            group.core.push_back(copy.GetOriginalAtom(atom));
        }
        groups.push_back(std::move(group));
    };

    for (const auto& cycle : aromatic_cycles(copy)) {
        std::vector<const OEChem::OEAtomBase*> extra;
        for (const OEChem::OEAtomBase* atom : cycle) {
            add_neighbours(atom, extra);
        }
        keep(PlanarGroupKind::AROMATIC_RING, cycle, extra);
    }

    for (OESystem::OEIter<const OEChem::OEBondBase> bond = copy.GetMolecule().GetBonds(); bond;
         ++bond) {
        if (bond->GetOrder() != 2 || bond->IsAromatic()) {
            continue;
        }
        const OEChem::OEAtomBase* a = bond->GetBgn();
        const OEChem::OEAtomBase* b = bond->GetEnd();
        if (!is_core_atom(copy, a) || !is_core_atom(copy, b) || !is_double_bond_atom(a) ||
            !is_double_bond_atom(b) || is_cumulated_atom(a) || is_cumulated_atom(b)) {
            continue;
        }
        std::vector<const OEChem::OEAtomBase*> core{a, b};
        // Ordered by original atom index, so the order is deterministic.
        // NOLINTNEXTLINE(bugprone-nondeterministic-pointer-iteration-order)
        std::sort(core.begin(), core.end(),
                  [&copy](const OEChem::OEAtomBase* x, const OEChem::OEAtomBase* y) {
                      return copy.GetOriginalAtom(x)->GetIdx() < copy.GetOriginalAtom(y)->GetIdx();
                  });
        std::vector<const OEChem::OEAtomBase*> extra;
        add_neighbours(a, extra);
        add_neighbours(b, extra);
        const OEChem::OEAtomBase* carbon = a->GetAtomicNum() == OEChem::OEElemNo::C   ? a
                                           : b->GetAtomicNum() == OEChem::OEElemNo::C ? b
                                                                                      : nullptr;
        const OEChem::OEAtomBase* partner = carbon == a ? b : a;
        bool amide_like = false;
        if (carbon != nullptr && (partner->GetAtomicNum() == OEChem::OEElemNo::O ||
                                  partner->GetAtomicNum() == OEChem::OEElemNo::N ||
                                  partner->GetAtomicNum() == OEChem::OEElemNo::S)) {
            for (OESystem::OEIter<const OEChem::OEBondBase> single = carbon->GetBonds(); single;
                 ++single) {
                const OEChem::OEAtomBase* nbr = single->GetNbr(carbon);
                if (single->GetOrder() == 1 && !single->IsAromatic() &&
                    nbr->GetAtomicNum() == OEChem::OEElemNo::N) {
                    add_neighbours(nbr, extra);
                    amide_like = true;
                }
            }
        }
        keep(amide_like ? PlanarGroupKind::AMIDE_LIKE : PlanarGroupKind::DOUBLE_BOND, core, extra);
    }
    return groups;
}

} // namespace vallis::chem::health::ligand
