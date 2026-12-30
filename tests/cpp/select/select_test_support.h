// tests/cpp/select/select_test_support.h
// Fixtures shared by the select tests, which are split by selection-language area.
#pragma once

#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include <array>
#include <string>
#include <vector>

using namespace vallis::chem::select;

/// A molecule with residue ALA 1, of the atoms N and CA, in each of the chains.
inline OEChem::OEGraphMol chains_molecule(const std::vector<std::string>& chains) {
    OEChem::OEGraphMol mol;
    for (const std::string& chain : chains) {
        OEChem::OEResidue residue;
        residue.SetName("ALA");
        residue.SetResidueNumber(1);
        residue.SetExtChainID(chain.c_str());
        for (const char* name : {"N", "CA"}) {
            OEChem::OEAtomBase* atom = mol.NewAtom(*name == 'N' ? 7 : 6);
            atom->SetName(name);
            OEChem::OEAtomSetResidue(atom, residue);
        }
    }
    return mol;
}

/// The atoms a selection takes, each as "chain/name".
inline std::vector<std::string> selected_atoms(OEChem::OEMolBase& mol, const std::string& text) {
    const Select selection(mol, text);
    std::vector<std::string> atoms;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (selection(*atom)) {
            const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(&*atom);
            atoms.push_back(std::string(residue.GetExtChainID()) + "/" + atom->GetName());
        }
    }
    return atoms;
}

class SelectionTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a simple molecule for testing
        OEChem::OESmilesToMol(mol_, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin
        OEChem::OEAssignAromaticFlags(mol_);
    }

    OEChem::OEGraphMol mol_;
};

// ============================================================================
// Hierarchical Macro Syntax Tests - Phase 4
// ============================================================================

class MacroSyntaxTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a protein-like structure with residue info
        OEChem::OESmilesToMol(mol_, "CC(N)C(=O)NCC(=O)O"); // Simplified peptide

        // Set up atoms with names, residues, and chains
        int atomIdx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;

            if (atomIdx < 3) {
                // First 3 atoms: ALA, residue 1, chain A, names CA, CB, N
                res.SetName("ALA");
                res.SetResidueNumber(1);
                res.SetChainID('A');
                if (atomIdx == 0)
                    atom->SetName("CA");
                else if (atomIdx == 1)
                    atom->SetName("CB");
                else
                    atom->SetName("N");
            } else if (atomIdx < 5) {
                // Next 2 atoms: ALA, residue 1, chain A, names C, O
                res.SetName("ALA");
                res.SetResidueNumber(1);
                res.SetChainID('A');
                if (atomIdx == 3)
                    atom->SetName("C");
                else
                    atom->SetName("O");
            } else {
                // Remaining atoms: GLY, residue 2, chain B
                res.SetName("GLY");
                res.SetResidueNumber(2);
                res.SetChainID('B');
                if (atomIdx == 5)
                    atom->SetName("CA");
                else if (atomIdx == 6)
                    atom->SetName("N");
                else
                    atom->SetName("C");
            }
            OEChem::OEAtomSetResidue(&(*atom), res);
            atomIdx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

// ============================================================================
// Secondary Structure Predicate Tests - Phase 4
// ============================================================================

class SecondaryStructureTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a protein-like structure with secondary structure info
        OEChem::OESmilesToMol(mol_, "CC(N)C(=O)NCC(=O)O"); // Simplified peptide

        // Set up atoms with secondary structure
        int atomIdx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName("ALA");
            res.SetResidueNumber(atomIdx / 3 + 1);
            res.SetChainID('A');

            // First 3 atoms: helix
            // Next 3 atoms: sheet
            // Remaining: loop (default/unset)
            if (atomIdx < 3) {
                res.SetSecondaryStructure(OEBio::OESecondaryStructure::Helix);
            } else if (atomIdx < 6) {
                res.SetSecondaryStructure(OEBio::OESecondaryStructure::Sheet);
            }
            // else: leave unset for loop
            OEChem::OEAtomSetResidue(&(*atom), res);
            atomIdx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

// ============================================================================
// Atom Property Predicate Tests (Task 8)
// ============================================================================

class AtomPropertyTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a small protein-like structure with residue info
        // Using a simple dipeptide structure: Ala-Gly
        OEChem::OESmilesToMol(mol_, "CC(N)C(=O)NCC(=O)O"); // Simplified peptide

        // Set up residue information manually
        int atomIdx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;

            // First 5 atoms are ALA (residue 1, chain A), rest are GLY (residue 2, chain A)
            if (atomIdx < 5) {
                res.SetName("ALA");
                res.SetResidueNumber(1);
                res.SetChainID('A');
            } else {
                res.SetName("GLY");
                res.SetResidueNumber(2);
                res.SetChainID('A');
            }
            OEChem::OEAtomSetResidue(&(*atom), res);
            atomIdx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

// Use the aspirin molecule for element tests (has C, O, and H atoms)
class ElemTest : public ::testing::Test {
protected:
    void SetUp() override {
        OEChem::OESmilesToMol(mol_, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin
    }

    OEChem::OEGraphMol mol_;
};

// ============================================================================
// Distance Predicate Tests (Task 13)
// ============================================================================

class DistancePredicateTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create atoms at known positions for distance testing
        // REF at origin (0, 0, 0)
        // NEAR at (1.5, 0, 0) - 1.5 angstroms from origin
        // MID at (4.0, 0, 0) - 4.0 angstroms from origin
        // FAR at (10.0, 0, 0) - 10.0 angstroms from origin

        mol_.NewAtom(6); // Atom 0 - REF
        mol_.NewAtom(6); // Atom 1 - NEAR
        mol_.NewAtom(6); // Atom 2 - MID
        mol_.NewAtom(6); // Atom 3 - FAR

        const std::array<std::array<float, 3>, 4> coords = {{
            {0.0f, 0.0f, 0.0f}, // REF
            {1.5f, 0.0f, 0.0f}, // NEAR
            {4.0f, 0.0f, 0.0f}, // MID
            {10.0f, 0.0f, 0.0f} // FAR
        }};

        int idx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            mol_.SetCoords(&(*atom), coords[idx].data());
            switch (idx) {
                case 0:
                    atom->SetName("REF");
                    break;
                case 1:
                    atom->SetName("NEAR");
                    break;
                case 2:
                    atom->SetName("MID");
                    break;
                case 3:
                    atom->SetName("FAR");
                    break;
                default:
                    break;
            }
            idx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

// ============================================================================
// Extended Atom Property Tests (id, alt, b, frag)
// ============================================================================

class AtomPropertyExtendedTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a small molecule with varied residue properties
        mol_.NewAtom(6); // Atom 0
        mol_.NewAtom(7); // Atom 1
        mol_.NewAtom(8); // Atom 2
        mol_.NewAtom(6); // Atom 3
        mol_.NewAtom(7); // Atom 4

        int idx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName("ALA");
            res.SetChainID('A');

            switch (idx) {
                case 0:
                    res.SetSerialNumber(1);
                    res.SetAlternateLocation('A');
                    res.SetBFactor(10.5);
                    res.SetFragmentNumber(1);
                    res.SetResidueNumber(1);
                    atom->SetName("CA");
                    break;
                case 1:
                    res.SetSerialNumber(2);
                    res.SetAlternateLocation('A');
                    res.SetBFactor(25.0);
                    res.SetFragmentNumber(1);
                    res.SetResidueNumber(1);
                    atom->SetName("N");
                    break;
                case 2:
                    res.SetSerialNumber(5);
                    res.SetAlternateLocation('B');
                    res.SetBFactor(30.5);
                    res.SetFragmentNumber(2);
                    res.SetResidueNumber(2);
                    atom->SetName("O");
                    break;
                case 3:
                    res.SetSerialNumber(10);
                    res.SetAlternateLocation('A');
                    res.SetBFactor(50.0);
                    res.SetFragmentNumber(2);
                    res.SetResidueNumber(2);
                    atom->SetName("C");
                    break;
                case 4:
                    res.SetSerialNumber(15);
                    res.SetAlternateLocation('B');
                    res.SetBFactor(75.0);
                    res.SetFragmentNumber(3);
                    res.SetResidueNumber(3);
                    atom->SetName("CB");
                    break;
                default:
                    break;
            }
            OEChem::OEAtomSetResidue(&(*atom), res);
            idx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

// ============================================================================
// atom_bond_set tests
// ============================================================================
class AtomBondSetTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Propane: atoms idx 0,1,2; bonds 0-1 and 1-2.
        OEChem::OESmilesToMol(mol_, "CCC");
    }

    OEChem::OEGraphMol mol_;
};
