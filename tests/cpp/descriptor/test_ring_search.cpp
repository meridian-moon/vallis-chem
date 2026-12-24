#include "vallis/chem/build.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/calculator.h"
#include "vallis/chem/descriptor/compute_context.h"
#include "vallis/chem/descriptor/detail/mordred_intermediates.h"
#include "vallis/chem/descriptor/selection.h"
#include "vallis/chem/descriptor/source.h"

#include <gtest/gtest.h>
#include <oechem.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::descriptor::test {

std::vector<std::vector<std::size_t>> FindRingsForTesting(const OEChem::OEMolBase& mol,
                                                          std::uint64_t max_search_operations);
std::vector<std::vector<std::size_t>> FindFusedRingSystemsForTesting(
    const std::vector<std::vector<std::size_t>>& rings);

namespace {

using Cycle = std::vector<std::size_t>;
using Bond = std::pair<std::size_t, std::size_t>;
using Graph = std::vector<std::set<std::size_t>>; // The neighbors of each atom.

OEChem::OEGraphMol mol_from_smiles(const std::string& smiles) {
    OEChem::OEGraphMol mol;
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("Failed to parse test SMILES: " + smiles);
    }
    return mol;
}

Graph graph_of(const OEChem::OEMolBase& mol) {
    Graph graph(mol.GetMaxAtomIdx());
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
        graph[bond->GetBgnIdx()].insert(bond->GetEndIdx());
        graph[bond->GetEndIdx()].insert(bond->GetBgnIdx());
    }
    return graph;
}

std::vector<Bond> bonds_of(const Cycle& cycle) {
    std::vector<Bond> bonds;
    bonds.reserve(cycle.size());
    for (std::size_t i = 0u; i < cycle.size(); ++i) {
        const auto next = cycle[(i + 1u) % cycle.size()];
        bonds.emplace_back(std::min(cycle[i], next), std::max(cycle[i], next));
    }
    return bonds;
}

bool has_chord(const Graph& graph, const Cycle& cycle) {
    std::size_t bonds_between = 0u;
    for (const auto left : cycle) {
        for (const auto right : cycle) {
            bonds_between += graph[left].count(right);
        }
    }
    return bonds_between != 2u * cycle.size();
}

// Walks every simple path and keeps the closed ones without a chord: no pruning and no
// length limit.
void walk_simple_paths(const Graph& graph, Cycle& path, std::vector<Cycle>& cycles) {
    for (const auto next : graph[path.back()]) {
        if (next == path.front() && path.size() >= 3u && path[1] < path.back() &&
            !has_chord(graph, path)) {
            cycles.push_back(path);
        }
        if (next > path.front() && std::find(path.begin(), path.end(), next) == path.end()) {
            path.push_back(next);
            walk_simple_paths(graph, path, cycles);
            path.pop_back();
        }
    }
}

// RDKit's choice among all chordless cycles of a connected graph, shortest first: a cycle
// that covers a new bond is kept, taking those of its size with the largest overlap
// first; then every cycle that could replace a kept one of its size is added.
std::vector<Cycle> reference_rings(const Graph& graph) {
    std::vector<Cycle> cycles;
    for (std::size_t start = 0u; start < graph.size(); ++start) {
        Cycle path{start};
        walk_simple_paths(graph, path, cycles);
    }
    std::sort(cycles.begin(), cycles.end(), [](const Cycle& left, const Cycle& right) {
        return std::make_pair(left.size(), left) < std::make_pair(right.size(), right);
    });

    std::set<Bond> covered;
    const auto uncovered_bonds = [&covered](const Cycle& cycle) {
        const auto bonds = bonds_of(cycle);
        return std::count_if(bonds.begin(), bonds.end(),
                             [&covered](const Bond& bond) { return covered.count(bond) == 0u; });
    };
    std::vector<bool> kept(cycles.size(), false);
    for (std::size_t first = 0u; first < cycles.size(); ++first) {
        auto best = first; // Within one size the first uncovered cycle starts the choice.
        while (uncovered_bonds(cycles[best]) != 0) {
            kept[best] = true;
            const auto bonds = bonds_of(cycles[best]);
            covered.insert(bonds.begin(), bonds.end());
            for (auto other = first + 1u;
                 other < cycles.size() && cycles[other].size() == cycles[first].size(); ++other) {
                const auto uncovered = uncovered_bonds(cycles[other]);
                const auto fewest = uncovered_bonds(cycles[best]);
                if (uncovered != 0 && (fewest == 0 || uncovered < fewest)) {
                    best = other;
                }
            }
        }
    }

    std::map<Bond, int> kept_rings_at;
    std::vector<Cycle> rings;
    for (std::size_t index = 0u; index < cycles.size(); ++index) {
        if (kept[index]) {
            rings.push_back(cycles[index]);
            for (const auto& bond : bonds_of(cycles[index])) {
                ++kept_rings_at[bond];
            }
        }
    }
    const auto kept_count = rings.size();
    for (std::size_t index = 0u; index < cycles.size(); ++index) {
        if (kept[index]) {
            continue;
        }
        const auto bonds = bonds_of(cycles[index]);
        const auto replaces = [&](const Cycle& ring) {
            const auto in_extra = [&bonds](const Bond& bond) {
                return std::find(bonds.begin(), bonds.end(), bond) != bonds.end();
            };
            const auto ring_bonds = bonds_of(ring);
            return ring.size() == cycles[index].size() &&
                   std::any_of(ring_bonds.begin(), ring_bonds.end(), in_extra) &&
                   std::all_of(ring_bonds.begin(), ring_bonds.end(), [&](const Bond& bond) {
                       return kept_rings_at[bond] > 1 || in_extra(bond);
                   });
        };
        if (std::any_of(rings.begin(), rings.begin() + static_cast<std::ptrdiff_t>(kept_count),
                        replaces)) {
            rings.push_back(cycles[index]);
        }
    }
    return rings;
}

std::vector<Cycle> found_rings(const OEChem::OEMolBase& mol) {
    std::vector<Cycle> rings;
    for (const auto& ring : detail::compute_symmetrized_sssr_rings(mol)) {
        auto& atoms = rings.emplace_back();
        for (const auto* atom : ring) {
            atoms.push_back(atom->GetIdx());
        }
    }
    return rings;
}

// Fused systems by definition: compare every pair of rings, join those that share two
// atoms or more, and take the atoms of each group in the order of its first ring.
std::vector<Cycle> reference_fused_systems(const std::vector<Cycle>& rings) {
    const auto fused = [&rings](std::size_t left, std::size_t right) {
        return std::count_if(rings[left].begin(), rings[left].end(), [&](std::size_t atom) {
                   return std::find(rings[right].begin(), rings[right].end(), atom) !=
                          rings[right].end();
               }) >= 2;
    };
    std::vector<Cycle> systems;
    std::vector<bool> visited(rings.size(), false);
    for (std::size_t start = 0u; start < rings.size(); ++start) {
        if (visited[start]) {
            continue;
        }
        visited[start] = true;
        Cycle members{start};
        std::set<std::size_t> atoms;
        for (std::size_t next = 0u; next < members.size(); ++next) {
            const auto member = members[next];
            atoms.insert(rings[member].begin(), rings[member].end());
            for (std::size_t other = 0u; other < rings.size(); ++other) {
                if (!visited[other] && fused(member, other)) {
                    visited[other] = true;
                    members.push_back(other);
                }
            }
        }
        if (members.size() > 1u) {
            systems.emplace_back(atoms.begin(), atoms.end());
        }
    }
    return systems;
}

// Adds a square sheet of fused four-membered rings, or a chain of atoms, and returns the
// new atoms.
std::vector<OEChem::OEAtomBase*> add_sheet(OEChem::OEMolBase& mol, std::size_t width) {
    std::vector<OEChem::OEAtomBase*> atoms;
    for (std::size_t index = 0u; index < width * width; ++index) {
        atoms.push_back(mol.NewAtom(6u));
        if (index % width != 0u) {
            mol.NewBond(atoms[index - 1u], atoms[index], 1u);
        }
        if (index >= width) {
            mol.NewBond(atoms[index - width], atoms[index], 1u);
        }
    }
    return atoms;
}

std::vector<OEChem::OEAtomBase*> add_chain(OEChem::OEMolBase& mol, std::size_t length) {
    std::vector<OEChem::OEAtomBase*> atoms;
    for (std::size_t index = 0u; index < length; ++index) {
        atoms.push_back(mol.NewAtom(6u));
        if (index != 0u) {
            mol.NewBond(atoms[index - 1u], atoms[index], 1u);
        }
    }
    return atoms;
}

// A sheet with a bond between two opposite corners. The shortest cycle through that bond
// has 19 atoms, and the sheet has too many cycles of up to that length to search.
OEChem::OEGraphMol sheet_beyond_the_limit() {
    OEChem::OEGraphMol mol;
    const auto sheet = add_sheet(mol, 10u);
    mol.NewBond(sheet.front(), sheet.back(), 1u);
    mol.SetTitle("sheet");
    return mol;
}

} // namespace

TEST(RingSearch, MatchesAPlainEnumeration) {
    const std::vector<std::pair<std::string, std::string>> cases{
        {"no ring", "CCO"},
        {"naphthalene, fused", "c1ccc2ccccc2c1"},
        {"phenalene, fused around one atom", "C1C=Cc2cccc3cccc1c23"},
        {"spiro[2.5]octane", "C1CC12CCCCC2"},
        {"dispiro with three ring sizes", "C1CC12CCC3(CC2)CCCCCC3"},
        {"norbornane, bridged", "C1CC2CCC1C2"},
        {"bicyclo[2.2.2]octane, bridged", "C1CC2CCC1CC2"},
        {"adamantane, cage", "C1C2CC3CC1CC(C2)C3"},
        {"cubane, cage", "C12C3C4C1C5C2C3C45"},
        {"prismane, cage", "C12C3C1C4C2C34"},
        {"[2.2.2]propellane", "C1CC23CCC12CC3"},
        {"two ring systems joined by a bond", "C1CCCCCCCCCCC1C12C3C4C1C5C2C3C45"},
        {"two ring systems joined by a chain", "c1ccccc1CCC1CC1"},
        {"macrocycle fused to benzene", "C1CCCCCCCCc2ccccc2CCC1"},
        {"macrocycle across a cage", "C1CCCCCC23CC4CC(C2)CC1(C4)C3"},
        {"macrocycle across benzene", "C1CCCCCc2ccc(cc2)CCCC1"},
    };
    for (const auto& [name, smiles] : cases) {
        SCOPED_TRACE(name);
        const auto mol = mol_from_smiles(smiles);
        const auto rings = found_rings(mol);
        EXPECT_EQ(rings, reference_rings(graph_of(mol)));
        EXPECT_EQ(FindFusedRingSystemsForTesting(rings), reference_fused_systems(rings));
    }
}

TEST(RingSearch, MatchesAPlainEnumerationOnRandomGraphs) {
    std::mt19937 random(20261223u); // NOLINT(bugprone-random-generator-seed)
    const auto below = [&random](std::size_t limit) { return random() % limit; };
    std::size_t large_rings = 0u;
    for (std::size_t round = 0u; round < 400u; ++round) {
        SCOPED_TRACE(round);
        // A random tree with up to six more bonds. A small window gives long rings.
        const auto size = 6u + below(7u);
        const auto window = 1u + below(size);
        OEChem::OEGraphMol mol;
        std::vector<OEChem::OEAtomBase*> atoms{mol.NewAtom(6u)};
        for (std::size_t atom = 1u; atom < size; ++atom) {
            atoms.push_back(mol.NewAtom(6u));
            mol.NewBond(atoms[atom - 1u - below(std::min(atom, window))], atoms[atom], 1u);
        }
        for (auto extra = 1u + below(6u); extra > 0u; --extra) {
            auto* left = atoms[below(size)];
            auto* right = atoms[below(size)];
            if (left != right && left->GetBond(right) == nullptr) {
                mol.NewBond(left, right, 1u);
            }
        }

        const auto rings = found_rings(mol);
        EXPECT_EQ(rings, reference_rings(graph_of(mol)));
        EXPECT_EQ(FindFusedRingSystemsForTesting(rings), reference_fused_systems(rings));
        large_rings += static_cast<std::size_t>(std::count_if(
            rings.begin(), rings.end(), [](const Cycle& r) { return r.size() > 6u; }));
    }
    EXPECT_GT(large_rings, 0u);
}

// Many small rings on few atoms give molecules with several fused systems, rings that
// share one atom only, and rings fused to none, in a mixed order.
TEST(RingSearch, FusedSystemsMatchAPairwiseComparison) {
    std::mt19937 random(20261224u); // NOLINT(bugprone-random-generator-seed)
    const auto below = [&random](std::size_t limit) { return random() % limit; };
    std::size_t several_systems = 0u;
    std::size_t unfused_rings = 0u;
    for (std::size_t round = 0u; round < 1'000u; ++round) {
        SCOPED_TRACE(round);
        Cycle atoms(12u + below(40u));
        std::iota(atoms.begin(), atoms.end(), 0u);
        std::vector<Cycle> rings(below(16u));
        for (auto& ring : rings) {
            std::shuffle(atoms.begin(), atoms.end(), random);
            ring.assign(atoms.begin(), atoms.begin() + static_cast<std::ptrdiff_t>(3u + below(5u)));
        }

        const auto systems = FindFusedRingSystemsForTesting(rings);
        EXPECT_EQ(systems, reference_fused_systems(rings));
        several_systems += systems.size() > 1u ? 1u : 0u;
        unfused_rings += rings.size() > 1u && systems.empty() ? 1u : 0u;
    }
    EXPECT_GT(several_systems, 0u);
    EXPECT_GT(unfused_rings, 0u);
}

// RDKit takes the back edges of one depth-first search for a complete graph of five atoms
// or more. That gives rings longer than the shortest cycle through any bond, which has
// three atoms here.
TEST(RingSearch, CompleteGraphKeepsRDKitsFallback) {
    OEChem::OEGraphMol mol;
    std::vector<OEChem::OEAtomBase*> atoms;
    for (std::size_t index = 0u; index < 5u; ++index) {
        atoms.push_back(mol.NewAtom(6u));
        for (std::size_t other = 0u; other < index; ++other) {
            mol.NewBond(atoms[other], atoms[index], 1u);
        }
    }

    const std::vector<Cycle> expected{{2, 1, 0},       {3, 2, 1, 0}, {3, 2, 1},
                                      {4, 3, 2, 1, 0}, {4, 3, 2, 1}, {4, 3, 2}};
    EXPECT_EQ(found_rings(mol), expected);
}

// The length limit of one ring system does not apply to another: a sheet of four-membered
// rings needs few operations however large the ring is that it is joined to.
TEST(RingSearch, LargeRingDoesNotLengthenTheSearchOfAnotherRingSystem) {
    for (const bool spiro : {false, true}) {
        SCOPED_TRACE(spiro ? "spiro" : "joined by a bond");
        OEChem::OEGraphMol mol;
        const auto sheet = add_sheet(mol, 6u);
        const auto chain = add_chain(mol, 29u);
        auto* closing = spiro ? sheet.front() : mol.NewAtom(6u);
        mol.NewBond(chain.front(), closing, 1u);
        mol.NewBond(chain.back(), closing, 1u);
        if (!spiro) {
            mol.NewBond(closing, sheet.front(), 1u);
        }

        const auto rings = FindRingsForTesting(mol, 1'000u);
        EXPECT_EQ(rings.size(), 26u); // 25 squares and the ring of 30 atoms
        EXPECT_EQ(rings.back().size(), 30u);
    }
}

// A path that already has a chord closes no ring, so it is not followed. Without that the
// sheet, whose longest selectable ring has 11 atoms, needs 32,857 operations instead of
// 11,511.
TEST(RingSearch, PathsWithAChordAreNotFollowed) {
    OEChem::OEGraphMol mol;
    const auto sheet = add_sheet(mol, 6u);
    mol.NewBond(sheet.front(), sheet.back(), 1u);
    EXPECT_NO_THROW((void)FindRingsForTesting(mol, 20'000u));
}

TEST(RingSearch, BudgetExceededFailsTheRecord) {
    const auto mol = sheet_beyond_the_limit();
    try {
        (void)FindRingsForTesting(mol, 1'000u);
        FAIL() << "expected the ring search to stop";
    } catch (const std::runtime_error& error) {
        EXPECT_NE(std::string(error.what()).find("ring search exceeded its limit of 1000"),
                  std::string::npos)
            << error.what();
    }

    // The limit covers the whole molecule, not each of its components.
    EXPECT_EQ(FindRingsForTesting(mol_from_smiles("C1CC1"), 3u).size(), 1u);
    EXPECT_THROW((void)FindRingsForTesting(mol_from_smiles("C1CC1.C1CC1"), 5u), std::runtime_error);
}

TEST(RingSearch, BuildSkipsOnlyTheRecordOverTheLimit) {
    const std::vector<std::pair<std::shared_ptr<const Source>, std::string>> cases{
        {std::make_shared<RDKitSource>(), "RingCount"},
        {std::make_shared<MordredSource>(), "nRing"},
    };
    std::vector<OEChem::OEGraphMol> mols{mol_from_smiles("C1CC1"), sheet_beyond_the_limit(),
                                         mol_from_smiles("C1CC1C1CC1")};
    std::vector<const OEChem::OEMolBase*> pointers;
    for (auto& mol : mols) {
        const OEChem::OEMolBase& base = mol;
        pointers.push_back(&base);
    }

    for (const auto& [source, column] : cases) {
        SCOPED_TRACE(column);
        const Calculator calculator({SourceEntry(source, Selection::Names({column}))});
        BuildOptions options;
        options.on_error = OnError::SKIP;
        const auto batch = calculator.CalculateBatch(pointers, options);
        EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0u, 2u}));

        options.on_error = OnError::RAISE;
        try {
            (void)calculator.CalculateBatch(pointers, options);
            FAIL() << "expected BuildError";
        } catch (const BuildError& error) {
            EXPECT_EQ(error.RecordIndex(), 1u);
            EXPECT_NE(std::string(error.what()).find("ring search"), std::string::npos)
                << error.what();
        }
    }
}

} // namespace vallis::chem::descriptor::test
