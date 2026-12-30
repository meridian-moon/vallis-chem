// tests/cpp/select/test_tagger.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include <atomic>
#include <string>
#include <thread>
#include <vector>

#include "select_test_support.h"

using namespace vallis::chem::select;

// ============================================================================
// Tagger Tests (Task 9)
// ============================================================================

TEST(TaggerTest, TagMoleculeWater) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O"); // Water

    // Set residue name to HOH for all atoms
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::WATER));
    }
}

TEST(TaggerTest, TagMoleculeWaterVariants) {
    // Test various water residue names
    std::vector<std::string> water_names = {"HOH", "WAT", "H2O", "DOD", "TIP", "TIP3"};

    for (const auto& water_name : water_names) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "O");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(water_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::WATER))
                << "Failed for water residue name: " << water_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeProtein) {
    OEChem::OEGraphMol mol;
    // Create a simple alanine-like structure
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN));
    }
}

TEST(TaggerTest, TagMoleculeMultipleAminoAcids) {
    // Test multiple amino acid types
    std::vector<std::string> amino_acids = {"ALA", "GLY", "VAL", "LEU", "ILE", "PRO", "PHE",
                                            "TYR", "TRP", "SER", "THR", "CYS", "MET", "ASN",
                                            "GLN", "ASP", "GLU", "LYS", "ARG", "HIS"};

    for (const auto& aa_name : amino_acids) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(aa_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Failed for amino acid: " << aa_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeNucleic) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "c1nc2c(n1)nc[nH]2"); // Purine base

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("DA"); // Deoxyadenosine
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::NUCLEIC));
    }
}

TEST(TaggerTest, TagMoleculeNucleotideVariants) {
    std::vector<std::string> nucleotides = {"A", "G", "C", "T", "U", "DA", "DG", "DC", "DT"};

    for (const auto& nuc_name : nucleotides) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "c1nc2c(n1)nc[nH]2");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(nuc_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::NUCLEIC))
                << "Failed for nucleotide: " << nuc_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeCofactor) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "Nc1ncnc2c1ncn2C1OC(COP([O-])([O-])=O)C(O)C1O"); // AMP-like

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ATP");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::COFACTOR));
    }
}

TEST(TaggerTest, TagMoleculeCofactorVariants) {
    std::vector<std::string> cofactors = {"NAD", "FAD", "HEM", "ATP", "ADP", "GTP"};

    for (const auto& cof_name : cofactors) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC"); // Simple molecule

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(cof_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::COFACTOR))
                << "Failed for cofactor: " << cof_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeLigand) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin

    // Set residue name to something unknown (should default to ligand)
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("LIG");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::LIGAND));
    }
}

TEST(TaggerTest, TagMoleculeSolvent) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CS(=O)C"); // DMSO

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("DMS"); // DMSO residue name
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::SOLVENT));
    }
}

TEST(TaggerTest, TagMoleculeIdempotent) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    EXPECT_FALSE(Tagger::IsTagged(mol));
    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    // Store original flags
    std::vector<uint32_t> original_flags;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        original_flags.push_back(Tagger::GetFlags(*atom));
    }

    // Tag again - should be idempotent
    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    // Verify flags are unchanged
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(Tagger::GetFlags(*atom), original_flags[idx]);
        idx++;
    }
}

TEST(TaggerTest, MixedComponentMolecule) {
    // Create a molecule with mixed components (like a protein-ligand complex)
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O.CCO"); // Alanine, water, ethanol

    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        if (atomIdx < 7) { // First 7 atoms are alanine
            res.SetName("ALA");
        } else if (atomIdx < 8) { // Next atom is water
            res.SetName("HOH");
        } else { // Rest is ethanol (ligand)
            res.SetName("ETH");
        }
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    // Verify each atom has the correct component flag
    atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atomIdx < 7) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Atom " << atomIdx << " should be Protein";
        } else if (atomIdx < 8) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::WATER))
                << "Atom " << atomIdx << " should be Water";
        } else {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::LIGAND))
                << "Atom " << atomIdx << " should be Ligand";
        }
        atomIdx++;
    }
}

TEST(TaggerTest, GetFlagsReturnsZeroForUntaggedAtom) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C");

    // Don't tag the molecule
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(Tagger::GetFlags(*atom), 0u);
    }
}

TEST(TaggerTest, HasComponentReturnsFalseForUntaggedAtom) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C");

    // Don't tag the molecule
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_FALSE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN));
        EXPECT_FALSE(Tagger::HasComponent(*atom, ComponentFlag::WATER));
        EXPECT_FALSE(Tagger::HasComponent(*atom, ComponentFlag::LIGAND));
    }
}

TEST(TaggerTest, ProtonationStateVariants) {
    // Test common protonation state variants of amino acids
    std::vector<std::string> protonation_variants = {"HID", "HIE", "HIP", "CYX", "ASH", "GLH"};

    for (const auto& res_name : protonation_variants) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(res_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Failed for protonation variant: " << res_name;
        }
    }
}

TEST(TaggerTest, ConcurrentTaggingOfDistinctMoleculesIsConsistent) {
    // Run alone (a fresh process), the threads also race to initialize the
    // tagger's lazily created tag IDs, which is the case this test guards.
    constexpr int kThreads = 8;
    constexpr int kIterations = 50;

    struct Counts {
        int protein = 0;
        int water = 0;
        int ligand = 0;
    };
    std::vector<std::vector<Counts>> results(kThreads);
    std::atomic<bool> go{false};

    auto worker = [&](const int thread_idx) {
        while (!go.load()) {
            std::this_thread::yield();
        }
        for (int iter = 0; iter < kIterations; ++iter) {
            OEChem::OEGraphMol mol;
            OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O.CCO"); // Alanine, water, ethanol

            int atom_idx = 0;
            for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
                OEChem::OEResidue res;
                if (atom_idx < 6) {
                    res.SetName("ALA");
                } else if (atom_idx < 7) {
                    res.SetName("HOH");
                } else {
                    res.SetName("ETH");
                }
                OEChem::OEAtomSetResidue(&(*atom), res);
                ++atom_idx;
            }

            Select protein(mol, "protein");
            Select water(mol, "water");
            Select ligand(mol, "ligand");
            Counts counts;
            for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
                if (protein(*atom)) ++counts.protein;
                if (water(*atom)) ++counts.water;
                if (ligand(*atom)) ++counts.ligand;
            }
            results[thread_idx].push_back(counts);
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(kThreads);
    for (int i = 0; i < kThreads; ++i) {
        threads.emplace_back(worker, i);
    }
    go.store(true);
    for (auto& thread : threads) {
        thread.join();
    }

    // Assert on the main thread so failures report portably.
    for (int i = 0; i < kThreads; ++i) {
        ASSERT_EQ(results[i].size(), static_cast<size_t>(kIterations)) << "thread " << i;
        for (const Counts& counts : results[i]) {
            EXPECT_EQ(counts.protein, 6) << "thread " << i;
            EXPECT_EQ(counts.water, 1) << "thread " << i;
            EXPECT_EQ(counts.ligand, 3) << "thread " << i;
        }
    }
}

TEST(TaggerTest, OneParsedSelectionIsSharedAcrossThreads) {
    // Pins the README's promise that one parsed Selection may be shared across
    // threads as long as each thread builds its own Select on its own molecule.
    constexpr int kThreads = 8;
    constexpr int kIterations = 50;

    OEChem::OEGraphMol protein;
    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(VALLIS_SELECT_TEST_DATA_DIR "/1crn.pdb"));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, protein));

    const Selection sele = Selection::Parse("protein and name CA");

    unsigned int expected = 0;
    {
        OEChem::OEGraphMol mol(protein);
        Select select(mol, sele);
        expected = OEChem::OECount(mol, select);
    }
    ASSERT_GT(expected, 0U);

    // Copy on the main thread so the threads never read one molecule together.
    std::vector<OEChem::OEGraphMol> mols;
    mols.reserve(kThreads);
    for (int i = 0; i < kThreads; ++i) {
        mols.emplace_back(protein);
    }

    std::vector<std::vector<unsigned int>> results(kThreads);
    std::atomic<bool> go{false};

    auto worker = [&](const int thread_idx) {
        while (!go.load()) {
            std::this_thread::yield();
        }
        OEChem::OEGraphMol& mol = mols[thread_idx];
        for (int iter = 0; iter < kIterations; ++iter) {
            Select select(mol, sele);
            results[thread_idx].push_back(OEChem::OECount(mol, select));
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(kThreads);
    for (int i = 0; i < kThreads; ++i) {
        threads.emplace_back(worker, i);
    }
    go.store(true);
    for (auto& thread : threads) {
        thread.join();
    }

    for (int i = 0; i < kThreads; ++i) {
        ASSERT_EQ(results[i].size(), static_cast<size_t>(kIterations)) << "thread " << i;
        for (const unsigned int count : results[i]) {
            EXPECT_EQ(count, expected) << "thread " << i;
        }
    }
}

// ============================================================================
// Expanded Protein Residue Tests
// ============================================================================

TEST(TaggerTest, AdditionalAminoAcidVariants) {
    std::vector<std::string> new_variants = {"MSE", "SEC", "PYL", "ASX", "GLX",
                                             "HSD", "HSE", "HSP", "CYM", "LYN"};

    for (const auto& res_name : new_variants) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(res_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Failed for amino acid variant: " << res_name;
        }
    }
}

// ============================================================================
// Solvent Bug Fix Tests (MET -> MOH)
// ============================================================================

TEST(TaggerTest, MethanolClassifiedAsSolvent) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CO");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("MOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::SOLVENT));
    }
}

TEST(TaggerTest, MethionineStillClassifiedAsProtein) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("MET");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN));
    }
}
