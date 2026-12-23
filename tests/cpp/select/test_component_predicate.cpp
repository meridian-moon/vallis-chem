// tests/cpp/select/test_component_predicate.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include <string>
#include <vector>

#include "select_test_support.h"

using namespace vallis::chem::select;

// ============================================================================
// Component Predicate Tests (Task 10)
// ============================================================================

TEST(ComponentPredicateTest, ProteinPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "protein");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, ProteinPredicateMultipleResidues) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)NCC(=O)O"); // Ala-Gly dipeptide

    std::vector<std::string> residues = {"ALA", "GLY", "VAL", "LEU", "ILE"};
    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName(residues[atomIdx % residues.size()].c_str());
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Select sel(mol, "protein");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, LigandPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("LIG"); // Unknown residue name -> ligand
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "ligand");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, WaterPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "water");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, WaterPredicateVariants) {
    std::vector<std::string> water_names = {"HOH", "WAT", "H2O", "DOD", "TIP"};

    for (const auto& water_name : water_names) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "O");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(water_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Select sel(mol, "water");
        int count = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            if (sel(*atom)) count++;
        }
        EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()))
            << "Failed for water name: " << water_name;
    }
}

TEST(ComponentPredicateTest, SolventPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CS(=O)C"); // DMSO

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("DMS"); // DMSO residue name
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "solvent");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, SolventPredicateIncludesWater) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    // Solvent should include water
    Select sel(mol, "solvent");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, OrganicPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("LIG");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "organic");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // All atoms in aspirin should be organic (C-containing)
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, OrganicPredicateExcludesProtein) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "organic");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Protein atoms should not be organic
    EXPECT_EQ(count, 0);
}

TEST(ComponentPredicateTest, BackbonePredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine

    // Set up proper backbone atom names
    std::vector<std::string> names = {"CB", "CA", "N", "C", "O", "OXT", "HN"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    Select sel(mol, "backbone");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
            std::string name = atom->GetName();
            EXPECT_TRUE(name == "N" || name == "CA" || name == "C" || name == "O")
                << "Unexpected backbone atom: " << name;
        }
    }
    // Should match N, CA, C, O (4 backbone atoms)
    EXPECT_EQ(count, 4);
}

TEST(ComponentPredicateTest, BackbonePredicateTrimsPaddedAtomNames) {
    OEChem::OEGraphMol mol;
    auto* ca = mol.NewAtom(6);
    auto* cb = mol.NewAtom(6);

    ca->SetName(" CA ");
    cb->SetName(" CB ");

    OEChem::OEResidue res;
    res.SetName("ALA");
    res.SetResidueNumber(1);
    OEChem::OEAtomSetResidue(ca, res);
    OEChem::OEAtomSetResidue(cb, res);

    Select sel(mol, "backbone");

    EXPECT_TRUE(sel(*ca));
    EXPECT_FALSE(sel(*cb));
}

TEST(ComponentPredicateTest, BackbonePredicateAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    std::vector<std::string> names = {"CB", "CA", "N", "C", "O"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    // Test "bb" alias
    Select sel_bb(mol, "bb");
    Select sel_backbone(mol, "backbone");

    int count_bb = 0, count_backbone = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_bb(*atom)) count_bb++;
        if (sel_backbone(*atom)) count_backbone++;
    }
    EXPECT_EQ(count_bb, count_backbone);
}

TEST(ComponentPredicateTest, SidechainPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine - 6 heavy atoms

    // Assign atom names to match alanine: CB, CA, N, C, O, OXT
    std::vector<std::string> names = {"CB", "CA", "N", "C", "O", "OXT"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    Select sel(mol, "sidechain");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
            std::string name = atom->GetName();
            // Sidechain should NOT include N, CA, C, O, or OXT
            EXPECT_TRUE(name != "N" && name != "CA" && name != "C" && name != "O" && name != "OXT")
                << "Unexpected sidechain atom: " << name;
        }
    }
    // Should match CB (1 sidechain atom)
    EXPECT_EQ(count, 1);
}

TEST(ComponentPredicateTest, SidechainPredicateTrimsPaddedAtomNames) {
    OEChem::OEGraphMol mol;
    auto* ca = mol.NewAtom(6);
    auto* cb = mol.NewAtom(6);

    ca->SetName(" CA ");
    cb->SetName(" CB ");

    OEChem::OEResidue res;
    res.SetName("ALA");
    res.SetResidueNumber(1);
    OEChem::OEAtomSetResidue(ca, res);
    OEChem::OEAtomSetResidue(cb, res);

    Select sel(mol, "sidechain");

    EXPECT_FALSE(sel(*ca));
    EXPECT_TRUE(sel(*cb));
}

TEST(ComponentPredicateTest, SidechainPredicateAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    std::vector<std::string> names = {"CB", "CA", "N", "C", "O"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    // Test "sc" alias
    Select sel_sc(mol, "sc");
    Select sel_sidechain(mol, "sidechain");

    int count_sc = 0, count_sidechain = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_sc(*atom)) count_sc++;
        if (sel_sidechain(*atom)) count_sidechain++;
    }
    EXPECT_EQ(count_sc, count_sidechain);
}

TEST(ComponentPredicateTest, MetalPredicate) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(26); // Fe
    mol.NewAtom(30); // Zn
    mol.NewAtom(6);  // C (not a metal)

    Select sel(mol, "metal");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 2); // Fe and Zn
}

TEST(ComponentPredicateTest, MetalPredicateAlias) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(26); // Fe
    mol.NewAtom(30); // Zn

    // Test "metals" alias
    Select sel_metals(mol, "metals");
    Select sel_metal(mol, "metal");

    int count_metals = 0, count_metal = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_metals(*atom)) count_metals++;
        if (sel_metal(*atom)) count_metal++;
    }
    EXPECT_EQ(count_metals, count_metal);
    EXPECT_EQ(count_metals, 2);
}

TEST(ComponentPredicateTest, MetalPredicateCommonMetals) {
    // Test various metal elements
    std::vector<int> metals = {
        3,  // Li
        11, // Na
        12, // Mg
        19, // K
        20, // Ca
        25, // Mn
        26, // Fe
        27, // Co
        28, // Ni
        29, // Cu
        30, // Zn
        42  // Mo
    };

    OEChem::OEGraphMol mol;
    for (int z : metals) {
        mol.NewAtom(z);
    }

    Select sel(mol, "metal");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(metals.size()));
}

TEST(ComponentPredicateTest, NotProtein) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O"); // Alanine (6 atoms) + water (1 atom)

    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        if (atomIdx < 6) { // First 6 atoms are alanine
            res.SetName("ALA");
        } else { // Water
            res.SetName("HOH");
        }
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Select sel(mol, "not protein");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Only water atom should match "not protein"
    EXPECT_EQ(count, 1);
}

TEST(ComponentPredicateTest, ProteinAndBackbone) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine (6 heavy atoms)

    // Assign names: CB, CA, N, C, O, OXT to all 6 atoms
    std::vector<std::string> names = {"CB", "CA", "N", "C", "O", "OXT"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    Select sel(mol, "protein and backbone");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Should match N, CA, C, O (4 backbone atoms in protein - OXT and CB are not backbone)
    EXPECT_EQ(count, 4);
}

TEST(ComponentPredicateTest, ProteinOrWater) {
    OEChem::OEGraphMol mol;
    // Alanine: CC(N)C(=O)O = 6 atoms
    // Water: O = 1 atom
    // Ethanol: CCO = 3 atoms
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O.CCO");

    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        if (atomIdx < 6) { // Alanine (6 atoms)
            res.SetName("ALA");
        } else if (atomIdx < 7) { // Water (1 atom)
            res.SetName("HOH");
        } else { // Ethanol (3 atoms - ligand)
            res.SetName("ETH");
        }
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Select sel(mol, "protein or water");
    int protein_and_water_count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) protein_and_water_count++;
    }

    // Should not include ethanol atoms
    EXPECT_LT(protein_and_water_count, static_cast<int>(mol.NumAtoms()));
    // Should include all alanine and water atoms
    EXPECT_EQ(protein_and_water_count, 7); // 6 alanine + 1 water
}

TEST(ComponentPredicateTest, CaseInsensitive) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel_lower(mol, "protein");
    Select sel_upper(mol, "PROTEIN");
    Select sel_mixed(mol, "Protein");

    int count_lower = 0, count_upper = 0, count_mixed = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_lower(*atom)) count_lower++;
        if (sel_upper(*atom)) count_upper++;
        if (sel_mixed(*atom)) count_mixed++;
    }
    EXPECT_EQ(count_lower, count_upper);
    EXPECT_EQ(count_lower, count_mixed);
}
